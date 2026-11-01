"""Versioned public input contracts. Runtime defaults are resolved before work."""
from __future__ import annotations

from dataclasses import asdict, fields
from typing import Literal
import math

from pydantic import BaseModel, ConfigDict, Field, model_validator

class Request(BaseModel):
    model_config = ConfigDict(extra="ignore", allow_inf_nan=False)

class Sample(Request):
    file_id: str
    sample_id: str | None = None
    name: str | None = None
    group: str | None = None
    sample_type: Literal["Sample", "QC", "Blank", "Standard"] | None = None

class ExperimentalContext(Request):
    """Declared experimental context; declarations do not certify a method."""
    derivatization: Literal['performed','not_performed','unknown'] = 'unknown'
    method: str | None = Field(default=None,max_length=200)
    name: str | None = Field(default=None,max_length=200)
    source: str | None = Field(default=None,max_length=200)
    isotope_label: str | None = Field(default=None,max_length=200)
    verified_methods: list[str] = Field(default_factory=list,max_length=30)

class AnalysisRequest(Request):
    mode: Literal["ms2_direct", "mzml_independent", "mzml_alignment"]
    name: str = Field(default="Analysis", min_length=1, max_length=160)
    project_id: str | None = None
    file_ids: list[str] = Field(default_factory=list)
    samples: list[Sample] = Field(default_factory=list)
    spectrum: dict | None = None
    experimental_context: ExperimentalContext | None = None
    processing: dict = Field(default_factory=dict)
    alignment: dict = Field(default_factory=dict)
    identification: dict = Field(default_factory=dict)
    reference_sample_id: str | None = None
    msp_library_file_id: str | None = None
    idempotency_key: str | None = Field(default=None, max_length=200)
    source_selection: dict | None = None
    output_directory: str | None = Field(default=None, max_length=4096)
    result_format: Literal['gz', 'json'] = 'gz'

    @model_validator(mode="after")
    def check_mode(self):
        if self.mode == "ms2_direct":
            if not self.spectrum or self.file_ids or self.samples:
                raise ValueError("direct MS2 requires spectrum and no file inputs")
        elif not self.file_ids:
            raise ValueError("file analysis requires registered file_ids")
        if self.mode == "mzml_alignment" and len(self.file_ids) < 2:
            raise ValueError("alignment requires at least two files")
        if self.msp_library_file_id and self.mode!='mzml_alignment': raise ValueError('MSP reference applies only to alignment')
        if len(set(self.file_ids)) != len(self.file_ids):
            raise ValueError("a file can appear only once in an analysis")
        if self.samples and [s.file_id for s in self.samples] != self.file_ids:
            raise ValueError("sample metadata must preserve the exact file order")
        if len({s.sample_id for s in self.samples if s.sample_id})!=sum(bool(s.sample_id) for s in self.samples): raise ValueError('sample IDs must be unique')
        return self

class Query(Request):
    project_id: str
    job_id: str | None = None
    result_id: str | None = None
    sample_id: str | None = None
    status: Literal["no_ms2", "no_candidate", "candidate", "failed"] | None = None
    class_key: str | None = None
    adduct: str | None = None
    search_scope: Literal['ordinary','oxidized'] | None = None
    grade: Literal['A','B','C','D'] | None = None
    has_ms2: bool | None = None
    text: str | None = Field(default=None, max_length=200)
    mz_min: float | None = None
    mz_max: float | None = None
    rt_min: float | None = None
    rt_max: float | None = None
    area_min: float | None = Field(default=None,ge=0)
    area_max: float | None = Field(default=None,ge=0)
    height_min: float | None = Field(default=None,ge=0)
    height_max: float | None = Field(default=None,ge=0)
    sn_min: float | None = Field(default=None,ge=0)
    sn_max: float | None = Field(default=None,ge=0)
    score_min: float | None = None
    score_max: float | None = None
    fragment_tag: str | None = None
    fragment_tags_all: list[str] = Field(default_factory=list, max_length=30)
    fragment_tags_any: list[str] = Field(default_factory=list, max_length=30)
    fragment_tags_none: list[str] = Field(default_factory=list, max_length=30)
    reviewed_role: str | None = None
    reviewed_role_missing: str | None = None
    candidate_scope: Literal['top', 'any'] = 'any'
    evidence_scope: Literal['primary_ce', 'all_ce'] = 'primary_ce'
    class_scope: Literal['top', 'any_candidate'] = 'top'
    quant_sample_id: str | None = None
    quant_status: Literal['detected', 'gap_filled', 'missing'] | None = None
    quant_area_min: float | None = Field(default=None, ge=0)
    sort: Literal["rt", "precursor_mz", "feature_id", "peak_id", "area", "height", "score", "signal_to_noise", "name", "class_key"] = "rt"
    descending: bool = False
    limit: int = Field(default=20, ge=1, le=100)
    offset: int = Field(default=0, ge=0)

    @model_validator(mode='after')
    def ranges(self):
        for lower,upper in ((self.rt_min,self.rt_max),(self.mz_min,self.mz_max),(self.area_min,self.area_max),
            (self.height_min,self.height_max),(self.sn_min,self.sn_max),(self.score_min,self.score_max)):
            if lower is not None and upper is not None and lower>upper: raise ValueError('query range is reversed')
        return self

class ReviewRequest(Request):
    project_id: str
    result_id: str
    feature_id: str
    spectrum_id: str | None = None
    candidate_ids: list[str] = Field(default_factory=list,max_length=5)
    question: str = Field(min_length=1,max_length=4000)
    focus: list[Literal['matched_fragments','headgroup','sum_composition','chains','sn_position','double_bond_position','double_bond_geometry','candidate_comparison','mixed_spectrum','experimental_context']] = Field(default_factory=list,max_length=10)
    claims: list[dict] = Field(default_factory=list,max_length=30)
    claims_version: Literal[1,2] = 1
    structure_claims: list[dict] = Field(default_factory=list,max_length=30)
    experimental_context: ExperimentalContext | None = None
    query_ids: list[str] = Field(default_factory=list,max_length=20)
    artifact_ids: list[str] = Field(default_factory=list,max_length=20)
    model_metadata: dict = Field(default_factory=dict)

    @model_validator(mode='after')
    def distinct_references(self):
        for values in (self.candidate_ids,self.query_ids,self.artifact_ids,self.focus):
            if len(values)!=len(set(values)): raise ValueError('review references and focus must be distinct')
        if self.structure_claims and self.claims_version!=2:
            raise ValueError('specific structure claims require claims_version=2')
        return self

def resolve_options(cls, supplied: dict) -> dict:
    """Validate native dataclass fields without silently accepting misspellings."""
    allowed = {f.name for f in fields(cls)}
    unknown = set(supplied) - allowed
    if unknown:
        raise ValueError(f"unknown {cls.__name__} options: {sorted(unknown)}")
    defaults = asdict(cls())
    for key, value in supplied.items():
        old = defaults[key]
        if isinstance(old, bool) and not isinstance(value, bool):
            raise ValueError(f"{key} requires a boolean")
        if isinstance(old, int) and not isinstance(old, bool) and (not isinstance(value, int) or isinstance(value, bool)):
            raise ValueError(f"{key} requires an integer")
        if isinstance(old, float) and (not isinstance(value, (int, float)) or isinstance(value, bool) or not math.isfinite(value)):
            raise ValueError(f"{key} requires a finite number")
        if isinstance(old, str) and not isinstance(value, str):
            raise ValueError(f"{key} requires text")
        if old is None:
            if key=='do_ms2_chrom_deconvolution' and value is not None and not isinstance(value,bool): raise ValueError(f'{key} requires a boolean or null')
            if key=='msp_library_path' and value is not None and not isinstance(value,str): raise ValueError(f'{key} requires text or null')
        if isinstance(old,tuple) and (not isinstance(value,(list,tuple)) or any(not isinstance(x,str) for x in value)): raise ValueError(f'{key} requires a text list')
    defaults.update(supplied)
    for k in ("sample_classes", "sample_types"):
        if k in defaults:
            defaults[k] = tuple(defaults[k])
    return defaults

def normalize_direct(spectrum, identification):
    """Explicit method overrides work with both flat and nested spectrum input."""
    from ..schemas import normalize_payload
    payload={**spectrum,'config':{**spectrum.get('config',{}),**identification}}
    record,config=normalize_payload(payload)
    if record.polarity and config.polarity and record.polarity!=config.polarity: raise ValueError('input and method polarity disagree')
    if record.adduct and config.adduct and record.adduct!=config.adduct: raise ValueError('input and method adduct disagree')
    return record,config
