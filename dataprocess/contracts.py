"""Backward-compatible contract exports.

New code should import processing contracts from ``prossmzml`` and alignment
contracts from ``align``.
"""

from .prossmzml.contracts import (
    Ms2Peak, MzmlFeature, MzmlProcessingOptions, MzmlProcessingResult,
    _get, result_from_json,
)
from .align.contracts import (
    MzmlAlignedFeature, MzmlAlignedValue, MzmlAlignmentOptions,
    MzmlAlignmentResult, MzmlAlignmentSample, alignment_from_json,
)

__all__ = [
    "Ms2Peak", "MzmlFeature", "MzmlProcessingOptions", "MzmlProcessingResult",
    "MzmlAlignedFeature", "MzmlAlignedValue", "MzmlAlignmentOptions",
    "MzmlAlignmentResult", "MzmlAlignmentSample", "alignment_from_json",
    "result_from_json",
]
