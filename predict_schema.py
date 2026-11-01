from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Optional


@dataclass(frozen=True)
class Ms2Peak:
    mz: float
    intensity: float


@dataclass(frozen=True)
class PredictInput:
    """Input for lipid identification.

    Captures full spectrometric, chromatographic, and experimental metadata:
    - precursor_mz: MS1 precursor m/z
    - adduct: optional adduct ion key (if omitted, engine will enumerate adducts from rules)
    - ms2: list of MS2 peaks
    - precursor_tol_ppm / product_tol_ppm: tolerances (default 5.0 and 8.0 ppm)
    - product_threshold: intensity threshold for MS2 peak filtering
    - rt: retention time (min)
    - area: peak area
    - charge: precursor charge (+1, -1, etc.)
    - precursor_intensity: precursor peak height / intensity
    - collision_energy: collision energy (eV)
    - sn: signal-to-noise ratio
    - source_file: original spectrum filename
    - ground_truth: reference label if known
    """

    precursor_mz: float
    precursor_tol_ppm: float = 5.0
    product_tol_ppm: float = 8.0
    product_threshold: float = 0.0
    top_n: int = 50

    adduct: Optional[str] = None
    polarity: Optional[str] = None
    ms2: tuple[Ms2Peak, ...] = ()

    # Chromatographic and spectrometric metadata
    rt: Optional[float] = None
    area: Optional[float] = None
    charge: Optional[int] = None
    precursor_intensity: Optional[float] = None
    collision_energy: Optional[Any] = None
    sn: Optional[float] = None
    source_file: Optional[str] = None
    ground_truth: Optional[dict] = None
    extra_input: Optional[dict] = None


@dataclass(frozen=True)
class CandidateResult:
    class_key: str
    name: str
    class_keyID: str
    formula: str
    subclass_key: str
    subclass_name: str
    adduct: str

    grade: str
    id_score: float

    matched_ions: int
    total_theoretical_ions: int

    # Optional precursor gating diagnostics (filled by CLI predict).
    precursor_theoretical_mz: Optional[float] = None
    precursor_ppm_error: Optional[float] = None

    # Scoring metrics.
    intensity_score: Optional[float] = None

    # Strict aggregated score integrating Category/Level groups.
    total_score: Optional[float] = None

    # Final strict score used for ranking: total_score weighted by precursor ppm.
    final_score: Optional[float] = None

    # Exact deuterium identity for labelled candidates.  Sites are reported as
    # BASE/R1/R2/... so labelled and unlabelled rules remain distinguishable.
    isotope_count: int = 0
    isotope_sites: Optional[dict[str, int]] = None

    details: Optional[dict] = None

    rank: int = 1
    csa_key: Optional[list[str]] = None
