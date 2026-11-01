"""Validated public contracts. Scores are never interpreted as probabilities."""
import re
from typing import Literal
from pydantic import BaseModel, ConfigDict, Field, model_validator

Polarity = Literal['positive', 'negative']

class Contract(BaseModel):
    model_config = ConfigDict(extra='forbid', allow_inf_nan=False)

class Ms2Peak(Contract):
    mz: float = Field(gt=0)
    intensity: float = Field(ge=0)

class SpectrumRecord(Contract):
    record_id: str = Field(min_length=1, max_length=200)
    precursor_mz: float = Field(gt=0)
    ms2: list[Ms2Peak] = Field(min_length=1, max_length=20000)
    polarity: Polarity | None = None
    charge: int | None = None
    collision_energy: float | None = Field(default=None, ge=0)
    adduct: str | None = None
    rt: float | None = Field(default=None, ge=0)
    area: float | None = Field(default=None, ge=0)
    height: float | None = Field(default=None, ge=0)
    snr: float | None = Field(default=None, ge=0)
    source_file: str | None = None
    source_scan: int | None = None
    alignment_id: str | None = None

    @model_validator(mode='after')
    def coherent_charge(self):
        if self.charge == 0:
            raise ValueError('charge cannot be zero')
        if self.charge and self.polarity:
            if (self.charge > 0) != (self.polarity == 'positive'):
                raise ValueError('charge and polarity conflict')
        return self

_ADDUCT_ALIASES = {
    "[M+H]+": "+H",
    "[M]+": "+M",
    "[M]⁺": "+M",
    "[M-H]-": "-H",
    "[M+NH4]+": "+NH4",
    "[M+Na]+": "+Na",
    "[M+Li]+": "+Li",
    "[M+K]+": "+K",
    "[M+CH3COO]-": "+CH3COO",
    "[M+HCOO]-": "+HCOO",
    "[M+2H]2+": "+2H",
    "[M-2H]2-": "-2H",
    "[M-CH3]-": "-CH3",
    "[M+2NH4]2+": "+2NH4",
    "[M+H-H2O]+": "+H-H2O",
    "[M+H-2H2O]+": "+H-2H2O",
}


def normalize_adduct(value: str | None) -> str | None:
    """Normalize display-style adducts to library ion keys.

    The XML library uses keys such as ``+H`` and ``-H`` while user-facing
    software commonly emits ``[M+H]+`` and ``[M-H]-``.  Missing values stay
    missing: this function never invents an adduct.
    """
    if value is None:
        return None
    text = re.sub(r"\s+", "", str(value))
    if not text:
        return None
    if text in _ADDUCT_ALIASES:
        return _ADDUCT_ALIASES[text]
    upper = text.upper()
    for alias, canonical in _ADDUCT_ALIASES.items():
        if upper == alias.upper():
            return canonical
    # Accept a generic [M...]charge spelling by retaining the ion expression
    # inside the brackets, e.g. [M+H]+ -> +H.
    match = re.fullmatch(r"\[M([^]]+)\](?:[0-9]*[+-])?", text, flags=re.IGNORECASE)
    if match:
        return match.group(1)
    if text[:1].upper() == "M" and text[1:2] in {"+", "-"}:
        return text[1:]
    return text


class RuleSelection(Contract):
    version: Literal[2] = 2
    library_sha256: str = Field(pattern=r'^[a-f0-9]{64}$')
    catalog_sha256: str = Field(pattern=r'^[a-f0-9]{64}$')
    ordinary_enabled: bool = True
    oxidized_enabled: bool = False
    ordinary_rule_ids: list[str] | None = Field(default=None, max_length=10000)
    oxidized_rule_ids: list[str] | None = Field(default=None, max_length=10000)
    allowed_adducts: list[str] | None = Field(default=None, max_length=200)
    adduct_overrides: dict[str, list[str]] = Field(default_factory=dict)
    oxidation_types: list[str] | None = Field(default=None, max_length=30)


class IdentificationConfig(Contract):
    model_config = ConfigDict(extra='ignore', allow_inf_nan=False)
    precursor_tol_ppm: float = Field(default=5.0, gt=0, le=1000)
    precursor_search_tol_ppm: float | None = Field(default=None,gt=0,le=1000)
    product_tol_ppm: float = Field(default=8.0, gt=0, le=5000)
    product_threshold: float = Field(default=0, ge=0)
    top_n: int = Field(default=50, ge=1, le=500)
    polarity: Polarity | None = None
    adduct: str | None = None
    include_labeled: bool = False
    enable_arbitration: bool = Field(default=True)
    rule_selection: RuleSelection | None = None

class CandidateResult(Contract):
    candidate_id: str
    rank: int = Field(ge=1)
    class_key: str
    name: str
    subclass_key: str
    subclass_name: str
    adduct: str
    formula: str | None = None
    chain_composition: str | None = None
    grade: str
    supported_level: str
    confidence: Literal['high', 'medium', 'low', 'abstain']
    precursor_theoretical_mz: float | None = None
    precursor_ppm_error: float | None = None
    matched_ions: int
    total_theoretical_ions: int
    score: float
    score_components: dict = Field(default_factory=dict)
    evidence_ids: list[str] = Field(default_factory=list)
    missing_evidence: list[str] = Field(default_factory=list)
    warnings: list[str] = Field(default_factory=list)

class ToolResult(Contract):
    run_id: str
    status: Literal['completed', 'failed', 'pending_input']
    result_ref: str
    evidence_ref: str
    candidate_count: int = Field(ge=0)
    version: str = '0.1.0'


class InputProvenance(Contract):
    """What the caller actually supplied for the current spectrum."""

    precursor_mz: float
    peak_count: int = Field(ge=0)
    polarity: Polarity | None = None
    polarity_source: Literal['provided', 'omitted']
    adduct: str | None = None
    adduct_source: Literal['provided', 'omitted']


class CandidateSummary(Contract):
    """Small, user-facing candidate row; full engine details stay on disk."""

    candidate_id: str
    rank: int = Field(ge=1)
    name: str
    class_key: str
    adduct: str | None = None
    score: float
    matched_ions: int = Field(ge=0)
    total_theoretical_ions: int = Field(ge=0)
    grade: str
    confidence: Literal['high', 'medium', 'low', 'abstain']
    precursor_ppm_error: float | None = None


class SupportItem(Contract):
    """User-facing Chinese support level; internal codes stay out of Agent text."""

    item: str
    level: str


class StructureSupport(Contract):
    """Resolution level of each scientific claim, independent of ranking."""

    items: list[SupportItem] = Field(default_factory=list)


class QualityFlag(Contract):
    code: str
    message: str
    details: dict = Field(default_factory=dict)


class IdentificationView(Contract):
    """Bounded deterministic view passed to the conversational agent."""

    schema_version: str = '1.0'
    run_id: str
    status: Literal['unique', 'ambiguous', 'no_candidate']
    ambiguity: bool
    margin: float | None = None
    candidate_count: int = Field(ge=0)
    input: InputProvenance
    candidates: list[CandidateSummary] = Field(default_factory=list)
    structure_support: StructureSupport
    quality_flags: list[QualityFlag] = Field(default_factory=list)
    evidence_ids: list[str] = Field(default_factory=list)


def normalize_payload(payload: dict) -> tuple[SpectrumRecord, IdentificationConfig]:
    """Accept project nested JSON, flat peak arrays, or the public record schema."""
    data = payload.get('input', payload.get('record', payload))
    peaks = data.get('ms2', data.get('peaks', []))
    normalized = {k: data[k] for k in SpectrumRecord.model_fields if k in data}
    normalized['record_id'] = data.get('record_id', payload.get('source_file', 'spectrum'))
    normalized['ms2'] = [p if isinstance(p, dict) else {'mz': p[0], 'intensity': p[1]} for p in peaks]
    aliases = {'+': 'positive', 'pos': 'positive', '-': 'negative', 'neg': 'negative'}
    if normalized.get('polarity'):
        normalized['polarity'] = aliases.get(str(normalized['polarity']).lower(), str(normalized['polarity']).lower())
    if normalized.get('adduct') is not None:
        normalized['adduct'] = normalize_adduct(normalized['adduct'])
    params = {k: data[k] for k in IdentificationConfig.model_fields if k in data}
    params.update(data.get('parameters', {}))
    params.update(payload.get('config', {}))
    if params.get('polarity'):
        params['polarity'] = aliases.get(str(params['polarity']).lower(), str(params['polarity']).lower())
    if params.get('adduct') is not None:
        params['adduct'] = normalize_adduct(params['adduct'])
    return SpectrumRecord.model_validate(normalized), IdentificationConfig.model_validate(params)
