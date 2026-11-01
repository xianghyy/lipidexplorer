"""Rulelib Evidence Exporter.

Extracts candidate-local evidence, resolves parent relations, detects/masks cycles,
and builds an EvidenceSnapshot following rerankplan.md contracts.
"""
from __future__ import annotations

import hashlib
import math
import json
from dataclasses import asdict
import re
from collections import defaultdict
from typing import Any, Mapping, Sequence

# LipidExplorer is the single production rule engine.  Do not import the
# historical ``rulelib`` fork here: its model/scorer can diverge from the
# engine used by the CLI and batch exporter.
from LipidExplorer.model import DatabaseCondition, LipidIonCondition, ProductIon
from LipidExplorer.predict_schema import Ms2Peak, PredictInput
from LipidExplorer.ms2_match import score_rule_by_ms2, ppm_error

from .config import RerankConfig
from .fragment_chemistry import extract_fragment_chemistry_vector
from .provenance import engine_fingerprint, input_fingerprint
from .evidence import (
    CandidateRecord,
    CandidateSummary,
    EvidenceSnapshot,
    FragmentRecord,
    PeakRecord,
    SpectrumRecord,
    build_candidate_uid,
    build_fragment_uid,
    build_peak_uid,
)


def _rule_uid(rule):
    definition = asdict(rule)
    return "rule_" + hashlib.sha256(json.dumps(definition, sort_keys=True).encode()).hexdigest()[:24]


def _structure_state(candidate):
    bindings = {name:dict(getattr(candidate, name, {}) or {}) for name in
                ("variables_sub_key", "variables_formula", "variables_smiles", "variables_mass")}
    bindings["candidate_smiles"] = str(getattr(candidate, "smiles", "") or "")
    bindings["sum_c"] = getattr(candidate, "candidate_sum_c", None)
    bindings["sum_u"] = getattr(candidate, "candidate_sum_u", None)
    bindings["isotope_labels"] = dict(getattr(candidate, "isotope_labels", {}) or {})
    bindings["variable_modifications"] = dict(getattr(candidate, "variables_modifications", {}) or {})
    return json.dumps(bindings, sort_keys=True, allow_nan=False)


def _modification_state(candidate):
    mods = dict(getattr(candidate, "variables_modifications", {}) or {})
    if mods:
        return tuple((str(k),tuple(v)) for k,v in sorted(mods.items()))
    return tuple(getattr(candidate, "modification_state", ()) or ())


def _tarjan_scc(graph: dict[str, list[str]]) -> list[list[str]]:
    """Tarjan's algorithm to find strongly connected components."""
    index = 0
    indices: dict[str, int] = {}
    lowlinks: dict[str, int] = {}
    stack: list[str] = []
    on_stack: set[str] = set()
    sccs: list[list[str]] = []

    def strongconnect(v: str) -> None:
        nonlocal index
        indices[v] = index
        lowlinks[v] = index
        index += 1
        stack.append(v)
        on_stack.add(v)

        for w in graph.get(v, []):
            if w not in indices:
                strongconnect(w)
                lowlinks[v] = min(lowlinks[v], lowlinks[w])
            elif w in on_stack:
                lowlinks[v] = min(lowlinks[v], indices[w])

        if lowlinks[v] == indices[v]:
            scc: list[str] = []
            while True:
                w = stack.pop()
                on_stack.remove(w)
                scc.append(w)
                if w == v:
                    break
            sccs.append(scc)

    for node in graph:
        if node not in indices:
            strongconnect(node)

    return sccs


class EvidenceCollector:
    """Observer hooked into score_rule_by_ms2 to collect candidate-local fragment evidence."""

    def __init__(self, spectrum_uid: str, candidate_uid: str) -> None:
        self.spectrum_uid = spectrum_uid
        self.candidate_uid = candidate_uid
        self.targets: list[dict[str, Any]] = []
        self.targets_by_product_key: dict[str, list[dict[str, Any]]] = defaultdict(list)

    def on_target(
        self,
        pi_index: int,
        product_key: str,
        expression: str,
        target_ordinal: int,
        theoretical_mz: float,
        charge: int,
        matched_raw_index: int | None,
        signed_ppm: float | None,
        observed_mz: float | None,
        observed_intensity: float | None,
        parent_key: str | None,
        direct_chain_refs: tuple[str, ...],
        inherited_chain_refs: tuple[str, ...],
        modifier_chain_refs: tuple[str, ...],
    ) -> None:
        frag_uid = build_fragment_uid(
            self.candidate_uid, pi_index, target_ordinal, variant_id=""
        )
        t_data = {
            "fragment_uid": frag_uid,
            "candidate_uid": self.candidate_uid,
            "product_local_index": pi_index,
            "target_ordinal": target_ordinal,
            "variant_id": "",
            "theoretical_mz": float(theoretical_mz),
            "charge": int(charge),
            "expression_for_audit": str(expression or ""),
            "product_key_for_audit": str(product_key or ""),
            "generation_status": "generated" if math.isfinite(theoretical_mz) and theoretical_mz > 0 and charge != 0 else "invalid_mass",
            "matched_raw_index": matched_raw_index,
            "signed_ppm": signed_ppm,
            "parent_key": parent_key,
            "direct_chain_refs": direct_chain_refs,
            "inherited_chain_refs": inherited_chain_refs,
            "modifier_chain_refs": modifier_chain_refs,
        }
        self.targets.append(t_data)
        if product_key:
            self.targets_by_product_key[product_key].append(t_data)

    def build_fragment_records(self) -> tuple[list[FragmentRecord], dict[str, Any]]:
        """Resolve parent relationships, detect/mask cycles, and construct FragmentRecords."""
        audit_info = {"cycles_masked": 0, "ambiguous_parents": 0}

        # 1. Resolve parent relations
        # Map target_uid -> parent_target_uid
        parent_map: dict[str, str | None] = {}
        status_map: dict[str, str] = {}

        for t in self.targets:
            f_uid = t["fragment_uid"]
            p_key = t["parent_key"]
            if not p_key:
                parent_map[f_uid] = None
                status_map[f_uid] = "none"
                continue

            candidates_parents = self.targets_by_product_key.get(p_key, [])
            if len(candidates_parents) == 1:
                p_uid = candidates_parents[0]["fragment_uid"]
                if p_uid == f_uid:
                    # Self loop
                    parent_map[f_uid] = None
                    status_map[f_uid] = "cycle_masked"
                    audit_info["cycles_masked"] += 1
                else:
                    parent_map[f_uid] = p_uid
                    status_map[f_uid] = "resolved"
            elif len(candidates_parents) > 1:
                parent_map[f_uid] = None
                status_map[f_uid] = "ambiguous"
                audit_info["ambiguous_parents"] += 1
            else:
                parent_map[f_uid] = None
                status_map[f_uid] = "parent_not_generated"

        # 2. Cycle detection with Tarjan's SCC on resolved parent edges
        # Edge: child -> parent (or parent -> child)
        dep_graph: dict[str, list[str]] = {t["fragment_uid"]: [] for t in self.targets}
        for f_uid, p_uid in parent_map.items():
            if p_uid is not None:
                dep_graph[f_uid].append(p_uid)

        sccs = _tarjan_scc(dep_graph)
        cycle_nodes: set[str] = set()
        for scc in sccs:
            if len(scc) > 1:
                cycle_nodes.update(scc)

        for f_uid in cycle_nodes:
            if parent_map.get(f_uid) in cycle_nodes:
                parent_map[f_uid] = None
                status_map[f_uid] = "cycle_masked"
                audit_info["cycles_masked"] += 1

        # 3. Create FragmentRecord instances
        records: list[FragmentRecord] = []
        for t in self.targets:
            f_uid = t["fragment_uid"]
            raw_idx = t["matched_raw_index"]
            matched_p_uid = build_peak_uid(self.spectrum_uid, raw_idx) if raw_idx is not None else None

            rec = FragmentRecord(
                fragment_uid=f_uid,
                candidate_uid=self.candidate_uid,
                product_local_index=t["product_local_index"],
                target_ordinal=t["target_ordinal"],
                variant_id=t["variant_id"],
                theoretical_mz=t["theoretical_mz"],
                charge=t["charge"],
                expression_for_audit=t["expression_for_audit"],
                product_key_for_audit=t["product_key_for_audit"],
                generation_status=t["generation_status"],
                matched_peak_uid=matched_p_uid,
                signed_ppm=t["signed_ppm"],
                resolved_parent_fragment_uid=parent_map[f_uid],
                parent_resolution_status=status_map[f_uid],
                direct_chain_refs=t["direct_chain_refs"],
                inherited_chain_refs=t["inherited_chain_refs"],
                modifier_chain_refs=t["modifier_chain_refs"],
            )
            records.append(rec)

        return records, audit_info


def extract_candidate_evidence(
    db: DatabaseCondition,
    rule: LipidIonCondition,
    adduct_tok: str,
    cand_obj: Any,
    inp: PredictInput,
    spectrum_uid: str,
    library_sha256: str,
) -> CandidateRecord:
    """Materialize full candidate record and fragment evidence using Rulelib scorer."""
    adduct_ion = db.adduct_ions.get(adduct_tok)
    if adduct_ion is None:
        raise ValueError(f"Unknown adduct token: {adduct_tok}")

    composition_only = bool(getattr(cand_obj, "composition_only", False))
    option_indices = tuple(getattr(cand_obj, "option_indices", ()))
    rule_uid = _rule_uid(rule)
    csa_key = (
        str(getattr(rule, "class_key", "") or ""),
        str(getattr(rule, "subclass_key", "") or ""),
        str(adduct_tok),
    )

    cand_uid = build_candidate_uid(
        library_sha256=library_sha256,
        rule_uid=rule_uid,
        adduct=adduct_tok,
        option_indices=option_indices,
        modification_state=_modification_state(cand_obj),
        isotope_state=str(getattr(cand_obj, "isotope_state", "unspecified")),
        composition_only=composition_only,
        structure_state=_structure_state(cand_obj),
    )

    variables = dict(getattr(cand_obj, "variables_formula", {}) or {})
    variables_smiles = dict(getattr(cand_obj, "variables_smiles", {}) or {})
    variables_mass = dict(getattr(cand_obj, "variables_mass", {}) or {})
    variables_sub_key = dict(getattr(cand_obj, "variables_sub_key", {}) or {})
    candidate_sum_c = getattr(cand_obj, "candidate_sum_c", None)
    candidate_sum_u = getattr(cand_obj, "candidate_sum_u", None)

    collector = EvidenceCollector(spectrum_uid=spectrum_uid, candidate_uid=cand_uid)

    score = score_rule_by_ms2(
        rule=rule,
        ms2_peaks=inp.ms2,
        product_tol_ppm=inp.product_tol_ppm,
        product_threshold=inp.product_threshold,
        adduct_ion=adduct_ion,
        variables=(variables if variables else None),
        variables_smiles=(variables_smiles if variables_smiles else None),
        variables_mass=(variables_mass if variables_mass else None),
        variables_sub_key=(variables_sub_key if variables_sub_key else None),
        candidate_smiles=getattr(cand_obj, "smiles", None),
        sum_c=(int(candidate_sum_c) if candidate_sum_c is not None else None),
        sum_u=(int(candidate_sum_u) if candidate_sum_u is not None else None),
        composition_only=composition_only,
        evidence_observer=collector,
    )

    fragments, audit_info = collector.build_fragment_records()
    for fragment in fragments:
        product = rule.product_ions[fragment.product_local_index]
        fragment.semantics = {
            "schema": "fragment_semantics/1",
            "category": str(getattr(product, "category", "") or ""),
            "level": str(getattr(product, "level", "") or ""),
            "rule_uid": rule_uid,
            "source": "rule_metadata_and_key_v1",
            "role_is_curated": False,
        }
        # Inferred roles remain explicitly marked; XML category/level are exact
        # metadata from this rule instance, not a class-wide name lookup.
        fragment.semantics["features"] = extract_fragment_chemistry_vector(fragment, class_key=csa_key[0])
        fragment.semantics["structural_units"] = (
            ["chain_related"] if fragment.direct_chain_refs or fragment.inherited_chain_refs
            else ["headgroup_inferred"] if fragment.semantics["features"][2] else ["unknown"]
        )
    fragment_by_uid = {f.fragment_uid: f for f in fragments}
    for fragment in fragments:
        parent = fragment_by_uid.get(fragment.resolved_parent_fragment_uid)
        if parent is not None:
            same_charge = parent.charge == fragment.charge
            fragment.semantics["parent_relation"] = {
                "same_charge": same_charge,
                "mass_difference_da": (parent.theoretical_mz-fragment.theoretical_mz)*abs(fragment.charge) if same_charge else None,
                "both_endpoints_matched": parent.matched_peak_uid is not None and fragment.matched_peak_uid is not None,
                "source": "rule_dependency; not experimental proof of a reaction pathway",
            }

    return CandidateRecord(
        candidate_uid=cand_uid,
        rule_uid=rule_uid,
        csa_key=csa_key,
        isotope_state=str(getattr(cand_obj, "isotope_state", "unspecified")),
        option_indices=option_indices,
        modification_state=_modification_state(cand_obj),
        composition_only=composition_only,
        baseline_final_score=float(getattr(score, "total_score", 0.0)),
        baseline_order=0,
        fragments=fragments,
        chain_bindings=variables_sub_key,
    )


def export_spectrum_evidence(
    db: DatabaseCondition,
    scored_pairs: Sequence[tuple[str, Any, float | None, float | None, float]],
    inp: PredictInput,
    spectrum_uid: str,
    source_file_uid: str,
    library_sha256: str,
    config: RerankConfig,
) -> EvidenceSnapshot:
    """Export EvidenceSnapshot from scored pairs at position 5.1 (pre-diversity)."""
    # 1. Build SpectrumRecord
    peaks: list[PeakRecord] = []
    for idx, p in enumerate(inp.ms2):
        eligible = float(p.intensity) >= float(inp.product_threshold)
        peak_uid = build_peak_uid(spectrum_uid, idx)
        peaks.append(
            PeakRecord(
                peak_uid=peak_uid,
                raw_index=idx,
                mz=float(p.mz),
                intensity=float(p.intensity),
                eligible_for_rulelib_match=eligible,
            )
        )

    pol_val = 0
    if inp.polarity:
        p_str = inp.polarity.strip().lower()
        if p_str in ("+", "pos", "positive"):
            pol_val = 1
        elif p_str in ("-", "neg", "negative"):
            pol_val = -1

    spectrum = SpectrumRecord(
        spectrum_uid=spectrum_uid,
        source_file_uid=source_file_uid,
        record_index=0,
        precursor_mz=float(inp.precursor_mz),
        polarity=pol_val,
        product_tol_ppm=float(inp.product_tol_ppm),
        peaks=peaks,
        metadata={"top_n": inp.top_n},
    )

    # 2. Build CandidateInventory from pre-diversity scored_pairs
    inventory: list[CandidateSummary] = []
    csa_to_pairs: dict[tuple[str, str, str], list[tuple[int, tuple]]] = defaultdict(list)

    for order, pair in enumerate(scored_pairs):
        adduct_tok, s_obj, theo_p, prec_ppm, final_score = pair
        rule = getattr(s_obj, "rule", None)
        rule_uid = _rule_uid(rule)
        cand_obj = getattr(s_obj, "candidate", None)
        if cand_obj is None:
            cand_obj = s_obj
        csa_key = (
            str(getattr(rule, "class_key", "") or ""),
            str(getattr(rule, "subclass_key", "") or ""),
            str(adduct_tok or ""),
        )
        comp_only = bool(getattr(cand_obj, "composition_only", False))
        option_idx = ()
        if hasattr(s_obj, "candidate") and hasattr(s_obj.candidate, "option_indices"):
            option_idx = tuple(s_obj.candidate.option_indices)

        c_uid = build_candidate_uid(
            library_sha256=library_sha256,
            rule_uid=rule_uid,
            adduct=str(adduct_tok),
            option_indices=option_idx,
            modification_state=_modification_state(cand_obj),
            isotope_state=str(getattr(cand_obj, "isotope_state", "unspecified")),
            composition_only=comp_only,
            structure_state=_structure_state(cand_obj),
        )
        summary = CandidateSummary(
            candidate_uid=c_uid,
            csa_key=csa_key,
            baseline_final_score=float(final_score),
            baseline_order=order,
            chain_bindings=dict(getattr(cand_obj, "variables_sub_key", {}) or {}),
        )
        inventory.append(summary)
        csa_to_pairs[csa_key].append((order, pair))

    # 3. Budget selection (Section 7)
    # b_H = max_{C in C_H^full} finalScore_C
    csa_scores: list[tuple[float, int, tuple[str, str, str]]] = []
    for csa_k, items in csa_to_pairs.items():
        b_H = max(float(item[1][4]) for item in items)
        first_order = min(item[0] for item in items)
        csa_scores.append((b_H, first_order, csa_k))

    # Sort CSAs: b_H descending, tie break by first_order ascending
    csa_scores.sort(key=lambda x: (-x[0], x[1]))
    selected_csas = [x[2] for x in csa_scores[: config.budget.max_csa_per_spectrum]]

    # 4. Materialize candidates within budget
    materialized: list[CandidateRecord] = []
    total_cycles_masked = 0
    total_ambiguous_parents = 0

    for csa_k in selected_csas:
        items = csa_to_pairs[csa_k]
        # Sort candidates inside CSA by final_score descending, tie-break by order
        items_sorted = sorted(items, key=lambda x: (-float(x[1][4]), x[0]))
        selected_items = items_sorted[: config.budget.max_chain_candidates_per_csa]

        for order, pair in selected_items:
            adduct_tok, s_obj, theo_p, prec_ppm, final_score = pair
            rule = s_obj.rule
            cand_obj = getattr(s_obj, "candidate", None)
            if cand_obj is None:
                cand_obj = s_obj
            c_rec = extract_candidate_evidence(
                db=db,
                rule=rule,
                adduct_tok=adduct_tok,
                cand_obj=cand_obj,
                inp=inp,
                spectrum_uid=spectrum_uid,
                library_sha256=library_sha256,
            )
            c_rec.baseline_final_score = float(final_score)
            c_rec.baseline_order = order
            materialized.append(c_rec)
            total_cycles_masked += sum(f.parent_resolution_status == "cycle_masked" for f in c_rec.fragments)
            total_ambiguous_parents += sum(f.parent_resolution_status == "ambiguous" for f in c_rec.fragments)

    audit = {
        "num_peaks": len(peaks),
        "num_candidates_total": len(inventory),
        "num_csas_total": len(csa_to_pairs),
        "num_csas_selected": len(selected_csas),
        "num_candidates_materialized": len(materialized),
        "cycles_masked": total_cycles_masked,
        "ambiguous_parents": total_ambiguous_parents,
    }

    return EvidenceSnapshot(
        schema_version="1.1.0",
        library_sha256=library_sha256,
        engine_version=engine_fingerprint(),
        effective_parameters={
            "max_csa_per_spectrum": config.budget.max_csa_per_spectrum,
            "max_chain_candidates_per_csa": config.budget.max_chain_candidates_per_csa,
            "product_tol_ppm": inp.product_tol_ppm,
            "product_threshold": inp.product_threshold,
            "precursor_tol_ppm": inp.precursor_tol_ppm,
            "input_sha256": input_fingerprint(inp),
            "semantics_schema": "fragment_semantics/1",
        },
        spectrum=spectrum,
        candidate_inventory=inventory,
        materialized_candidates=materialized,
        audit=audit,
    )
