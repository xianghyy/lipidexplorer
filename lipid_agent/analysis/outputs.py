"""User-selected portable result copies; internal results remain recoverable."""
import os
from pathlib import Path
import shutil
import tempfile


def copy_validated_result(source, target, expected_sha):
    """Copy a modern, validated archive exactly instead of recompressing it."""
    from ..provenance import sha256_file
    target = Path(target)
    fd, temporary = tempfile.mkstemp(prefix='.', suffix='.partial', dir=target.parent)
    try:
        with os.fdopen(fd, 'wb') as output, Path(source).open('rb') as input_stream:
            shutil.copyfileobj(input_stream, output, length=1024*1024)
            output.flush();os.fsync(output.fileno())
        if sha256_file(Path(temporary))!=expected_sha:
            raise ValueError('结果文件在加载时发生变化，请重新选择。')
        os.replace(temporary,target)
    finally:
        if os.path.exists(temporary):os.unlink(temporary)
    return target


def prepare_output_directory(value):
    if not value or not value.strip():
        return None
    directory = Path(value.strip()).expanduser()
    if not directory.is_absolute():
        raise ValueError('结果目录必须是绝对路径，请选择本地文件夹。')
    directory.mkdir(parents=True, exist_ok=True)
    directory = directory.resolve(strict=True)
    # Detect unavailable/read-only locations before an expensive analysis.
    fd, probe = tempfile.mkstemp(prefix='.lipidexplorer-write-', dir=directory)
    os.close(fd)
    os.unlink(probe)
    return directory


def publish_result(source, directory, result_id):
    if directory is None:
        return Path(source)
    source = Path(source)
    suffix = '.json.gz' if source.name.endswith('.json.gz') else '.json'
    target = directory / (source.name[:-len(suffix)] + '_' + result_id[-12:] + suffix)
    if target.exists():
        from ..provenance import sha256_file
        if sha256_file(target) == sha256_file(source):
            return target
        raise FileExistsError(f'结果文件已存在且内容不同，未覆盖：{target}')
    fd, temporary = tempfile.mkstemp(prefix='.lipidexplorer-', suffix='.partial', dir=directory)
    try:
        with os.fdopen(fd, 'wb') as output, source.open('rb') as input_stream:
            shutil.copyfileobj(input_stream, output, length=1024 * 1024)
            output.flush()
            os.fsync(output.fileno())
        # A result ID makes collisions exceptional. Windows rename is atomic
        # and refuses an existing destination. POSIX link has the same guarantee.
        if os.name == 'nt':
            os.rename(temporary, target)
        else:
            os.link(temporary, target)
    finally:
        if os.path.exists(temporary):
            os.unlink(temporary)
    return target
