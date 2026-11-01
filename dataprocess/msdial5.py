"""Backward-compatible MS-DIAL5 bridge exports.

Implementations now live under ``prossmzml`` and ``align``.
"""

from .prossmzml.bridge import (
    Msdial5Bridge, Msdial5BridgeError, align_mzml, process_many, process_mzml,
)

__all__ = [
    "Msdial5Bridge", "Msdial5BridgeError", "align_mzml", "process_many",
    "process_mzml",
]
