"""Single-file and batch mzML preprocessing adapters."""

from .contracts import (
    Ms2Peak, MzmlFeature, MzmlProcessingOptions, MzmlProcessingResult,
    result_from_json,
    Ms2DeconvolutionCollection, Ms2DeconvolutionSpectrum,
)
from .bridge import Msdial5Bridge, Msdial5BridgeError, process_many, process_mzml
from .reader import MzmlFormatError, MzmlRun, MzmlSpectrum, iter_spectra, read_mzml
from .processor import NativeMzmlProcessor, process_many_native, process_mzml_native
from .acquisition import MissingCollisionEnergyError

__all__ = [
    "Ms2Peak", "MzmlFeature", "MzmlProcessingOptions", "MzmlProcessingResult",
    "Msdial5Bridge", "Msdial5BridgeError", "process_many", "process_mzml",
    "NativeMzmlProcessor", "process_many_native", "process_mzml_native",
    "MzmlFormatError", "MzmlRun", "MzmlSpectrum", "iter_spectra", "read_mzml",
    "result_from_json",
    "Ms2DeconvolutionCollection", "Ms2DeconvolutionSpectrum",
    "MissingCollisionEnergyError",
]
