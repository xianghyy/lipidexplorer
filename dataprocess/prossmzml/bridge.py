"""Public mzML processing facade.

The data-processing path is native Python.  ``Msdial5Bridge`` remains as a
source-compatible name for callers that used the old facade, but it delegates
to the native implementation and never starts a .NET process.
"""

from __future__ import annotations

import os
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import TYPE_CHECKING, Sequence

from .contracts import MzmlProcessingOptions, MzmlProcessingResult

if TYPE_CHECKING:
    from ..align.contracts import MzmlAlignmentOptions, MzmlAlignmentResult


class Msdial5BridgeError(RuntimeError):
    """Raised when a deprecated backend selection is requested."""


class Msdial5Bridge:
    """Compatibility wrapper around the .NET-free native processor."""

    dotnet = None
    cli_dll = None

    def process_single(
        self,
        mzml_path: str | Path,
        options: MzmlProcessingOptions | None = None,
        *,
        timeout: float | None = None,
    ) -> MzmlProcessingResult:
        from .processor import process_mzml_native
        return process_mzml_native(mzml_path, options)

    def process_alignment(
        self,
        mzml_paths: Sequence[str | Path],
        processing_options: MzmlProcessingOptions | None = None,
        alignment_options: MzmlAlignmentOptions | None = None,
        *,
        timeout: float | None = None,
    ) -> MzmlAlignmentResult:
        from ..align.native import align_mzml_native
        return align_mzml_native(mzml_paths, processing_options, alignment_options)


def _backend_name(backend: str | None) -> str:
    return (backend or os.getenv("LIPIDEXPLORER_DATAPROCESS_BACKEND", "python")).lower()


def _reject_dotnet(backend: str) -> None:
    if backend in {"dotnet", "msdial5", "ms-dial5"}:
        raise Msdial5BridgeError(
            "The .NET MS-DIAL5 backend was removed from LipidExplorer.dataprocess; "
            "use backend='python' or LIPIDEXPLORER_DATAPROCESS_BACKEND=python."
        )
    if backend not in {"python", "native"}:
        raise ValueError(f"unknown data processing backend: {backend}")


def process_mzml(
    mzml_path: str | Path,
    options: MzmlProcessingOptions | None = None,
    *,
    timeout: float | None = None,
    bridge: Msdial5Bridge | None = None,
    backend: str | None = None,
) -> MzmlProcessingResult:
    selected = _backend_name(backend)
    _reject_dotnet(selected)
    from .processor import process_mzml_native
    return process_mzml_native(mzml_path, options)


def align_mzml(
    mzml_paths: Sequence[str | Path],
    processing_options: MzmlProcessingOptions | None = None,
    alignment_options: MzmlAlignmentOptions | None = None,
    *,
    timeout: float | None = None,
    bridge: Msdial5Bridge | None = None,
    backend: str | None = None,
) -> MzmlAlignmentResult:
    selected = _backend_name(backend)
    _reject_dotnet(selected)
    from ..align.native import align_mzml_native
    return align_mzml_native(mzml_paths, processing_options, alignment_options)


def process_many(
    mzml_paths: Sequence[str | Path],
    options: MzmlProcessingOptions | None = None,
    *,
    max_parallel_files: int = 1,
    timeout: float | None = None,
    bridge: Msdial5Bridge | None = None,
    backend: str | None = None,
) -> tuple[MzmlProcessingResult, ...]:
    selected = _backend_name(backend)
    _reject_dotnet(selected)
    if max_parallel_files < 1:
        raise ValueError("max_parallel_files must be at least one")
    paths = tuple(mzml_paths)
    if not paths:
        return ()
    from .processor import process_mzml_native
    opts = options or MzmlProcessingOptions()
    with ThreadPoolExecutor(max_workers=min(max_parallel_files, len(paths))) as pool:
        return tuple(pool.map(lambda path: process_mzml_native(path, opts), paths))


__all__ = [
    "Msdial5Bridge", "Msdial5BridgeError", "align_mzml", "process_many",
    "process_mzml",
]
