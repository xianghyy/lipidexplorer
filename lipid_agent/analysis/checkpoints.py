"""Private primitive-only checkpoints, never a user-imported result format."""
import io
import os
import pickle
import tempfile
from dataclasses import fields, is_dataclass
from pathlib import Path


_NATIVE_SCALAR_TYPES = frozenset((str, bytes, bool, int, float, type(None)))


class PrimitiveReader(pickle.Unpickler):
    def find_class(self, module, name):
        raise ValueError('checkpoint contains a non-primitive object')

    def persistent_load(self, pid):
        raise ValueError('checkpoint contains an external reference')


def loads(raw):
    return PrimitiveReader(io.BytesIO(raw)).load()


def dumps(value):
    return pickle.dumps(value, protocol=5)


def native_dict(value):
    """Convert immutable native records without copying every scalar with deepcopy."""
    # EIC lists contain mostly these values. Exact types keep scalar subclasses
    # eligible for the original dataclass/container conversion below.
    if type(value) in _NATIVE_SCALAR_TYPES:
        return value
    if is_dataclass(value):
        return {field.name: native_dict(getattr(value, field.name)) for field in fields(value)}
    if isinstance(value, (list, tuple)):
        return [native_dict(item) for item in value]
    if isinstance(value, dict):
        return {key: native_dict(item) for key, item in value.items()}
    return value


def atomic_checkpoint(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, temporary = tempfile.mkstemp(prefix='.', dir=path.parent)
    try:
        with os.fdopen(fd, 'wb') as stream:
            pickle.dump(value, stream, protocol=5)
            stream.flush()
            os.fsync(stream.fileno())
        os.replace(temporary, path)
    finally:
        if os.path.exists(temporary):
            os.unlink(temporary)


def read_native(path):
    with Path(path).open('rb') as stream:
        return PrimitiveReader(stream).load()
