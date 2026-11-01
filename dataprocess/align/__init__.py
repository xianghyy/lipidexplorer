"""Multi-file mzML alignment and rulelib export contracts."""

from .contracts import (
    MzmlAlignedFeature, MzmlAlignedValue, MzmlAlignmentOptions,
    MzmlAlignmentResult, MzmlAlignmentSample, alignment_from_json, Ms2CollisionEnergySpectrum,
)
from .bridge import align_mzml, process_alignment
from .native import NativeAlignmentProcessor, align_mzml_native
from .msp_scoring import MatchResultContainer, MspCandidate, MspLibrary, MspMatch

__all__ = [
    "MzmlAlignedFeature", "MzmlAlignedValue", "MzmlAlignmentOptions",
    "MzmlAlignmentResult", "MzmlAlignmentSample", "align_mzml", "process_alignment",
    "NativeAlignmentProcessor", "align_mzml_native",
    "alignment_from_json", "MatchResultContainer", "MspCandidate",
    "MspLibrary", "MspMatch",
    "Ms2CollisionEnergySpectrum",
]
