"""Public multi-file alignment facade for the native Python backend."""

from __future__ import annotations

import os
from pathlib import Path
from typing import TYPE_CHECKING, Sequence

from .contracts import MzmlAlignmentOptions, MzmlAlignmentResult

if TYPE_CHECKING:
    from ..prossmzml.bridge import Msdial5Bridge
    from ..prossmzml.contracts import MzmlProcessingOptions


def process_alignment(
    bridge: Msdial5Bridge | None,
    mzml_paths: Sequence[str | Path],
    processing_options: MzmlProcessingOptions | None = None,
    alignment_options: MzmlAlignmentOptions | None = None,
    *,
    timeout: float | None = None,
) -> MzmlAlignmentResult:
    from .native import align_mzml_native
    return align_mzml_native(mzml_paths, processing_options, alignment_options)


def align_mzml(
    mzml_paths: Sequence[str | Path],
    processing_options: MzmlProcessingOptions | None = None,
    alignment_options: MzmlAlignmentOptions | None = None,
    *,
    timeout: float | None = None,
    bridge: Msdial5Bridge | None = None,
    backend: str | None = None,
) -> MzmlAlignmentResult:
    selected = (backend or os.getenv("LIPIDEXPLORER_DATAPROCESS_BACKEND", "python")).lower()
    if selected in {"dotnet", "msdial5", "ms-dial5"}:
        raise RuntimeError(
            "The .NET MS-DIAL5 backend was removed; use backend='python'."
        )
    if selected not in {"python", "native"}:
        raise ValueError(f"unknown data processing backend: {selected}")
    from .native import align_mzml_native
    return align_mzml_native(mzml_paths, processing_options, alignment_options)


__all__ = ["align_mzml", "process_alignment"]
