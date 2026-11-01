"""Evidence data contract between Rulelib and Neural Reranker (EvidenceSnapshot)."""
from __future__ import annotations

import hashlib
import json
import os
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any


def compute_library_sha256(path: Path | str) -> str:
    """Compute SHA256 hex digest of the XML library file."""
    h = hashlib.sha256()
    p = Path(path)
    if not p.exists():
        return ""
    with open(p, "rb") as f:
        while chunk := f.read(65536):
            h.update(chunk)
    return h.hexdigest()


def build_peak_uid(spectrum_uid: str, raw_index: int) -> str:
    """Deterministic peak UID based on spectrum UID and raw index.
    
    Never uses rounded m/z as unique ID.
    """
    token = f"{spectrum_uid}:raw_{raw_index}".encode("utf-8")
    return f"peak_{hashlib.sha256(token).hexdigest()[:16]}"


def build_fragment_uid(
    candidate_uid: str,
    product_local_index: int,
    target_ordinal: int,
    variant_id: str,
) -> str:
    """Deterministic fragment UID for each materialized target instance."""
    token = f"{candidate_uid}:{product_local_index}:{target_ordinal}:{variant_id}".encode("utf-8")
    return f"frag_{hashlib.sha256(token).hexdigest()[:16]}"


def build_candidate_uid(
    library_sha256: str,
    rule_uid: str,
    adduct: str,
    option_indices: tuple[int, ...],
    modification_state: tuple | str,
    isotope_state: str,
    composition_only: bool,
    structure_state: str = "",
) -> str:
    """Deterministic candidate UID covering all required identifying components."""
    token = (
        f"{library_sha256[:12]}|{rule_uid}|{adduct}|{option_indices}|"
        f"{modification_state}|{isotope_state}|comp={composition_only}|structure={structure_state}"
    ).encode("utf-8")
    return f"cand_{hashlib.sha256(token).hexdigest()[:20]}"


@dataclass
class PeakRecord:
    peak_uid: str
    raw_index: int
    mz: float
    intensity: float
    eligible_for_rulelib_match: bool = True

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)

    @classmethod
    def from_dict(cls, d: dict[str, Any]) -> PeakRecord:
        return cls(
            peak_uid=str(d["peak_uid"]),
            raw_index=int(d["raw_index"]),
            mz=float(d["mz"]),
            intensity=float(d["intensity"]),
            eligible_for_rulelib_match=bool(d.get("eligible_for_rulelib_match", True)),
        )


@dataclass
class SpectrumRecord:
    spectrum_uid: str
    source_file_uid: str
    record_index: int
    precursor_mz: float
    polarity: int  # -1, 0, +1
    product_tol_ppm: float
    peaks: list[PeakRecord]
    metadata: dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return {
            "spectrum_uid": self.spectrum_uid,
            "source_file_uid": self.source_file_uid,
            "record_index": self.record_index,
            "precursor_mz": self.precursor_mz,
            "polarity": self.polarity,
            "product_tol_ppm": self.product_tol_ppm,
            "peaks": [p.to_dict() for p in self.peaks],
            "metadata": self.metadata,
        }

    @classmethod
    def from_dict(cls, d: dict[str, Any]) -> SpectrumRecord:
        return cls(
            spectrum_uid=str(d["spectrum_uid"]),
            source_file_uid=str(d.get("source_file_uid", "")),
            record_index=int(d.get("record_index", 0)),
            precursor_mz=float(d["precursor_mz"]),
            polarity=int(d.get("polarity", 0)),
            product_tol_ppm=float(d.get("product_tol_ppm", 10.0)),
            peaks=[PeakRecord.from_dict(p) for p in d.get("peaks", [])],
            metadata=dict(d.get("metadata", {})),
        )


@dataclass
class FragmentRecord:
    fragment_uid: str
    candidate_uid: str
    product_local_index: int
    target_ordinal: int
    variant_id: str

    theoretical_mz: float
    charge: int

    expression_for_audit: str
    product_key_for_audit: str

    generation_status: str  # 'generated', 'not_applicable', 'failed'
    matched_peak_uid: str | None
    signed_ppm: float | None

    resolved_parent_fragment_uid: str | None
    parent_resolution_status: str  # 'resolved', 'none', 'ambiguous', 'cycle_masked'

    direct_chain_refs: tuple[str, ...]
    inherited_chain_refs: tuple[str, ...]
    modifier_chain_refs: tuple[str, ...]
    semantics: dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return {
            "fragment_uid": self.fragment_uid,
            "candidate_uid": self.candidate_uid,
            "product_local_index": self.product_local_index,
            "target_ordinal": self.target_ordinal,
            "variant_id": self.variant_id,
            "theoretical_mz": self.theoretical_mz,
            "charge": self.charge,
            "expression_for_audit": self.expression_for_audit,
            "product_key_for_audit": self.product_key_for_audit,
            "generation_status": self.generation_status,
            "matched_peak_uid": self.matched_peak_uid,
            "signed_ppm": self.signed_ppm,
            "resolved_parent_fragment_uid": self.resolved_parent_fragment_uid,
            "parent_resolution_status": self.parent_resolution_status,
            "direct_chain_refs": list(self.direct_chain_refs),
            "inherited_chain_refs": list(self.inherited_chain_refs),
            "modifier_chain_refs": list(self.modifier_chain_refs),
            "semantics": self.semantics,
        }

    @classmethod
    def from_dict(cls, d: dict[str, Any]) -> FragmentRecord:
        return cls(
            fragment_uid=str(d["fragment_uid"]),
            candidate_uid=str(d["candidate_uid"]),
            product_local_index=int(d["product_local_index"]),
            target_ordinal=int(d["target_ordinal"]),
            variant_id=str(d.get("variant_id", "")),
            theoretical_mz=float(d["theoretical_mz"]),
            charge=int(d.get("charge", 1)),
            expression_for_audit=str(d.get("expression_for_audit", "")),
            product_key_for_audit=str(d.get("product_key_for_audit", "")),
            generation_status=str(d.get("generation_status", "generated")),
            matched_peak_uid=d.get("matched_peak_uid"),
            signed_ppm=float(d["signed_ppm"]) if d.get("signed_ppm") is not None else None,
            resolved_parent_fragment_uid=d.get("resolved_parent_fragment_uid"),
            parent_resolution_status=str(d.get("parent_resolution_status", "none")),
            direct_chain_refs=tuple(d.get("direct_chain_refs", ())),
            inherited_chain_refs=tuple(d.get("inherited_chain_refs", ())),
            modifier_chain_refs=tuple(d.get("modifier_chain_refs", ())),
            semantics=dict(d.get("semantics", {})),
        )


@dataclass
class CandidateSummary:
    """Pre-diversity full candidate inventory item."""
    candidate_uid: str
    csa_key: tuple[str, str, str]  # (class, subclass, adduct)
    baseline_final_score: float
    baseline_order: int
    chain_bindings: dict[str, str] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return {
            "candidate_uid": self.candidate_uid,
            "csa_key": list(self.csa_key),
            "baseline_final_score": self.baseline_final_score,
            "baseline_order": self.baseline_order,
            "chain_bindings": self.chain_bindings,
        }

    @classmethod
    def from_dict(cls, d: dict[str, Any]) -> CandidateSummary:
        csa = d.get("csa_key", ["", "", ""])
        return cls(
            candidate_uid=str(d["candidate_uid"]),
            csa_key=(str(csa[0]), str(csa[1]), str(csa[2])),
            baseline_final_score=float(d["baseline_final_score"]),
            baseline_order=int(d["baseline_order"]),
            chain_bindings=dict(d.get("chain_bindings", {})),
        )


@dataclass
class CandidateRecord:
    candidate_uid: str
    rule_uid: str
    csa_key: tuple[str, str, str]  # (class, subclass, adduct)
    isotope_state: str
    option_indices: tuple[int, ...]
    modification_state: tuple[Any, ...]
    composition_only: bool
    baseline_final_score: float
    baseline_order: int
    fragments: list[FragmentRecord]
    chain_bindings: dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return {
            "candidate_uid": self.candidate_uid,
            "rule_uid": self.rule_uid,
            "csa_key": list(self.csa_key),
            "isotope_state": self.isotope_state,
            "option_indices": list(self.option_indices),
            "modification_state": list(self.modification_state),
            "composition_only": self.composition_only,
            "baseline_final_score": self.baseline_final_score,
            "baseline_order": self.baseline_order,
            "fragments": [f.to_dict() for f in self.fragments],
            "chain_bindings": self.chain_bindings,
        }

    @classmethod
    def from_dict(cls, d: dict[str, Any]) -> CandidateRecord:
        csa = d.get("csa_key", ["", "", ""])
        return cls(
            candidate_uid=str(d["candidate_uid"]),
            rule_uid=str(d.get("rule_uid", "")),
            csa_key=(str(csa[0]), str(csa[1]), str(csa[2])),
            isotope_state=str(d.get("isotope_state", "")),
            option_indices=tuple(d.get("option_indices", ())),
            modification_state=tuple(d.get("modification_state", ())),
            composition_only=bool(d.get("composition_only", False)),
            baseline_final_score=float(d.get("baseline_final_score", 0.0)),
            baseline_order=int(d.get("baseline_order", 0)),
            fragments=[FragmentRecord.from_dict(f) for f in d.get("fragments", [])],
            chain_bindings=dict(d.get("chain_bindings", {})),
        )


@dataclass
class EvidenceSnapshot:
    schema_version: str
    library_sha256: str
    engine_version: str
    effective_parameters: dict[str, Any]
    spectrum: SpectrumRecord
    candidate_inventory: list[CandidateSummary]
    materialized_candidates: list[CandidateRecord]
    audit: dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return {
            "schema_version": self.schema_version,
            "library_sha256": self.library_sha256,
            "engine_version": self.engine_version,
            "effective_parameters": self.effective_parameters,
            "spectrum": self.spectrum.to_dict(),
            "candidate_inventory": [c.to_dict() for c in self.candidate_inventory],
            "materialized_candidates": [c.to_dict() for c in self.materialized_candidates],
            "audit": self.audit,
        }

    @classmethod
    def from_dict(cls, d: dict[str, Any]) -> EvidenceSnapshot:
        return cls(
            schema_version=str(d.get("schema_version", "1.0.0")),
            library_sha256=str(d.get("library_sha256", "")),
            engine_version=str(d.get("engine_version", "")),
            effective_parameters=dict(d.get("effective_parameters", {})),
            spectrum=SpectrumRecord.from_dict(d["spectrum"]),
            candidate_inventory=[CandidateSummary.from_dict(c) for c in d.get("candidate_inventory", [])],
            materialized_candidates=[CandidateRecord.from_dict(c) for c in d.get("materialized_candidates", [])],
            audit=dict(d.get("audit", {})),
        )

    def save_json(self, path: Path | str) -> None:
        p = Path(path)
        p.parent.mkdir(parents=True, exist_ok=True)
        tmp = p.with_suffix(p.suffix + ".tmp")
        with open(tmp, "w", encoding="utf-8") as f:
            json.dump(self.to_dict(), f, indent=2, ensure_ascii=False)
            f.flush()
            os.fsync(f.fileno())
        tmp.replace(p)

    @classmethod
    def load_json(cls, path: Path | str) -> EvidenceSnapshot:
        with open(path, "r", encoding="utf-8") as f:
            data = json.load(f)
        return cls.from_dict(data)

    from_json = load_json

    @property
    def spectrum_id(self) -> str:
        return self.spectrum.spectrum_uid

    @property
    def ground_truth_csa(self) -> tuple[str, str, str] | None:
        meta_csa = self.spectrum.metadata.get("true_csa") or self.spectrum.metadata.get("ground_truth_csa")
        if isinstance(meta_csa, (list, tuple)) and len(meta_csa) == 3:
            return (str(meta_csa[0]), str(meta_csa[1]), str(meta_csa[2]))
        if self.materialized_candidates:
            return self.materialized_candidates[0].csa_key
        return None
