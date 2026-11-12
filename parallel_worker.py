from __future__ import annotations

import math
import re
from dataclasses import replace
from typing import Any, Mapping, Optional

from .model import DatabaseCondition, LipidIonCondition
from .predict_schema import Ms2Peak, PredictInput
from .ms2_match import (
    ExprContext,
    RuleMs2Score,
    _theoretical_mz_from_product_ion,
    precursor_ppm_error,
    score_rule_by_ms2,
    score_rule_candidates_by_ms2,
    theoretical_precursor_mz,
)
from .precursor_candidate import (
    enumerate_precursor_candidate_refs,
    enumerate_unresolved_total_candidates,
    filter_candidates_by_precursor,
)
from .smiles_formula import smiles_to_formula


def _ppm_weight_func(ppm_val: float | None, ppm_sigma: float) -> float:
    if ppm_val is None:
        return 1.0
    if ppm_sigma <= 0:
        return 1.0
    x = float(ppm_val) / float(ppm_sigma)
    return float(math.exp(-(x * x)))


def _fixed_rule_candidate_metadata(
    rule: LipidIonCondition,
) -> tuple[str | None, dict[str, int]]:
    """Return exact fixed SMILES and isotope labels for no-chain rules."""

    base = str(getattr(rule, "base_structure", "") or "").strip()
    base_type = str(getattr(rule, "base_structure_type", "") or "").upper()
    if base_type != "SMILES" or not base or "${" in base:
        return None, {}
    try:
        isotope_count = int(smiles_to_formula(base).atoms.get("D", 0))
    except Exception:
        isotope_count = 0
    labels = {"base": isotope_count} if isotope_count > 0 else {}
    return base, labels




def _expected_chain_evidence_count(
    rule: LipidIonCondition,
    variables_sub_key: Mapping[str, str] | None,
) -> int:
    """Estimate how many distinct chain evidences a candidate should provide.

    For TG/DG candidates with fully-resolved chain assignments, use the number
    of unique chain identities instead of fixed fa_chain. This avoids
    over-penalising symmetric species (e.g. AAB / AAB-like compositions).
    """
    _fa_chain = int(getattr(rule, "fa_chain", 0) or 0)
    if _fa_chain < 2:
        return _fa_chain

    _class_key = str(getattr(rule, "class_key", "") or "")
    if _class_key not in {"TG", "DG"}:
        return _fa_chain
    if not variables_sub_key:
        return _fa_chain

    _vals: list[str] = []
    for _k, _v in variables_sub_key.items():
        _ku = str(_k or "").upper()
        if _ku.startswith("R") and _ku[1:].isdigit() and _v:
            _vals.append(str(_v))
    if not _vals:
        return _fa_chain

    _uniq = len(set(_vals))
    return max(1, min(_fa_chain, _uniq))


def _ionfilter_match_weight(ion_filter: str | None, adduct_key: str) -> float:
    """Return match weight for an ionFilter vs the current adduct token.

    1.0  — exact match: ionFilter specifies *only* this adduct  → strong bonus
    0.4  — partial match: ionFilter lists this adduct among others → weak bonus
    0.0  — no match (or ionFilter is None / corrupted)
    """
    if not ion_filter:
        return 0.0
    tokens = [t.strip() for t in re.split(r"[;,]", ion_filter) if t.strip()]
    norm = set()
    for t in tokens:
        if '#REF' in t or '#' in t:
            continue
        if t.startswith(('+', '-')):
            norm.add(t)
        elif t:
            norm.add('+' + t)
    if adduct_key not in norm:
        return 0.0
    return 1.0 if len(norm) == 1 else 0.4


def _evidence_filter_matches(ion_filter: str | None, adduct_key: str) -> bool:
    if not ion_filter:
        return True
    tokens = [t.strip() for t in re.split(r"[;,]", ion_filter) if t.strip()]
    normalized = {t if t.startswith(("+", "-")) else "+" + t for t in tokens}
    return not normalized or adduct_key in normalized


def _candidate_passes_evidence(
    rule: LipidIonCondition,
    score: RuleMs2Score,
    inp: PredictInput,
    adduct_ion: object | None,
    theoretical_precursor_mz: float | None,
    variables: Mapping[str, str] | None = None,
    variables_smiles: Mapping[str, str] | None = None,
    variables_mass: Mapping[str, float] | None = None,
    variables_sub_key: Mapping[str, str] | None = None,
) -> bool:
    """Apply optional source-method diagnostic gates for one scored candidate."""

    conditions = tuple(
        condition
        for condition in (getattr(rule, "evidence_conditions", ()) or ())
        if _evidence_filter_matches(
            getattr(condition, "ion_filter", None),
            str(getattr(adduct_ion, "ion_key", "") or ""),
        )
    )
    if not conditions:
        return True

    matched_keys = {
        str(getattr(match, "product_key", "") or "")
        for match in (getattr(score, "matched", ()) or ())
    }
    peaks = tuple(getattr(inp, "ms2", ()) or ())
    product_tol = float(getattr(inp, "product_tol_ppm", 0.0) or 0.0)
    threshold = float(getattr(inp, "product_threshold", 0.0) or 0.0)

    def _mz_present(target: float) -> bool:
        if target == 0.0:
            return False
        for peak in peaks:
            mz = float(getattr(peak, "mz", 0.0) or 0.0)
            intensity = float(getattr(peak, "intensity", 0.0) or 0.0)
            if intensity < threshold or mz <= 0.0:
                continue
            if abs(mz - target) / target * 1_000_000.0 <= product_tol:
                return True
        return False

    for condition in conditions:
        required_all = set(getattr(condition, "required_all", ()) or ())
        if not required_all.issubset(matched_keys):
            return False

        required_any = set(getattr(condition, "required_any", ()) or ())
        if required_any:
            min_any = int(getattr(condition, "min_any", 0) or 0)
            min_any = min_any if min_any > 0 else 1
            if len(required_any.intersection(matched_keys)) < min_any:
                return False

        if any(_mz_present(float(mz)) for mz in (getattr(condition, "forbidden_mz", ()) or ())):
            return False

        if getattr(condition, "forbidden_precursor_losses", ()):
            if theoretical_precursor_mz is None:
                return False
            for loss in condition.forbidden_precursor_losses:
                target = float(theoretical_precursor_mz) - float(loss)
                if _mz_present(target):
                    return False

        # Dynamic negative evidence is deliberately evaluated outside the
        # normal score.  For example, LNAPS rejects the candidate when the
        # R1 fatty-acid ion is present; its m/z depends on the candidate's R1.
        for forbidden_product in (getattr(condition, "forbidden_products", ()) or ()):
            if not variables_smiles and not variables_mass:
                return False
            context = ExprContext(
                adduct_ion=adduct_ion,
                variables=variables,
                parent_mass_by_key={},
                variables_sub_key=variables_sub_key,
                variables_smiles=variables_smiles,
                variables_mass=variables_mass,
                substituent_targets_by_site={
                    st.site_key: st
                    for st in (getattr(rule, "substituent_targets", ()) or ())
                    if getattr(st, "site_key", None)
                },
            )
            forbidden_mzs = _theoretical_mz_from_product_ion(forbidden_product, context)
            if any(_mz_present(float(target)) for target in forbidden_mzs):
                return False

    return True


def _compute_unexplained_peak_penalty(inp: PredictInput, matched_tuple: tuple[Any, ...] | list[Any]) -> float:
    """Penalise rules that fail to explain a dominant observed peak."""
    _unexplained_peak_penalty = 1.0
    try:
        _matched_obs_mz = [float(m.observed_mz) for m in (matched_tuple or ())]
        _base_int = max((float(p.intensity) for p in (inp.ms2 or ())), default=0.0)
        _max_unexplained_rel = 0.0
        if _base_int > 0.0:
            for _pk in (inp.ms2 or ()):
                _pk_int = float(getattr(_pk, "intensity", 0.0) or 0.0)
                if _pk_int < float(inp.product_threshold):
                    continue
                _pk_mz = float(getattr(_pk, "mz", 0.0) or 0.0)
                if any(abs(_pk_mz - _mz) <= 0.02 for _mz in _matched_obs_mz):
                    continue
                _rel = _pk_int / _base_int
                if _rel > _max_unexplained_rel:
                    _max_unexplained_rel = _rel
        if _max_unexplained_rel >= 0.30:
            _scale = (_max_unexplained_rel - 0.30) / 0.70
            _unexplained_peak_penalty = max(0.65, 1.0 - 0.35 * _scale)
    except Exception:
        _unexplained_peak_penalty = 1.0
    return _unexplained_peak_penalty


def _is_negative_mode_adduct(inp: PredictInput) -> bool:
    """Best-effort check for negative/adducted negative mode markers."""
    adduct = str(getattr(getattr(inp, "ms2_spectrum", None), "adduct", "") or "")
    adduct_u = adduct.upper()
    return (
        "-H" in adduct_u
        or "CH3COO" in adduct_u
        or "HCOO" in adduct_u
        or "+FA" in adduct_u
        or "NOADDUCTFA" in adduct_u
        or "NOADDUCTFU" in adduct_u
    )


def _compute_pa_diag_penalty(rule: LipidIonCondition, inp: PredictInput) -> float:
    """Penalise PA when a strong 184.073 choline diagnostic peak is present."""
    if _is_negative_mode_adduct(inp):
        return 1.0
    _pa_diag_penalty = 1.0
    try:
            _base_int_pa = max((float(p.intensity) for p in (inp.ms2 or ())), default=0.0)
            _rel_184 = 0.0
            if _base_int_pa > 0.0:
                for _pk in (inp.ms2 or ()):
                    _mz = float(getattr(_pk, "mz", 0.0) or 0.0)
                    if abs(_mz - 184.0733) <= 0.30:
                        _rel_184 = max(
                            _rel_184,
                            float(getattr(_pk, "intensity", 0.0) or 0.0) / _base_int_pa,
                        )
            if _rel_184 >= 0.10:
                _scale_184 = (_rel_184 - 0.10) / 0.90
                _pa_diag_penalty = max(0.35, 1.0 - 0.65 * _scale_184) 
    except Exception:
        _pa_diag_penalty = 1.0
    return _pa_diag_penalty


def _compute_pc_diag_penalty(rule: LipidIonCondition, inp: PredictInput) -> float:
    if _is_negative_mode_adduct(inp):
        return 1.0
    """Penalise PC/PC-like when a strong NL[PE] diagnostic neutral loss (M-141.019 Da) is dominant.
    
    NL[PE] at m/z (M-141.019) is a hallmark of PE in positive mode. When this peak dominates
    the spectrum (>30% relative intensity), it's diagnostic for PE, and PC-like candidates
    should be heavily penalised.
    """
    _pc_diag_penalty = 1.0
    try:
        _base_int = max((float(p.intensity) for p in (inp.ms2 or ())), default=0.0)
        _rel_nl_pe = 0.0
        if _base_int > 0.0 and inp.precursor_mz is not None:
            # NL[PE] is at m/z = precursor_mz - 141.019 (head group loss in PE)
            _nl_pe_mz = float(inp.precursor_mz) - 141.019
            for _pk in (inp.ms2 or ()):
                _mz = float(getattr(_pk, "mz", 0.0) or 0.0)
                if abs(_mz - _nl_pe_mz) <= 0.50:  # generous tolerance for NL peak match
                    _rel = float(getattr(_pk, "intensity", 0.0) or 0.0) / _base_int
                    if _rel > _rel_nl_pe:
                        _rel_nl_pe = _rel
        if _rel_nl_pe >= 0.30:
            # Scale the penalty: at 30% it's just starting to penalise, at 100% it's maximum
            _scale = (_rel_nl_pe - 0.30) / 0.70
            _pc_diag_penalty = max(0.15, 1.0 - 0.85 * _scale)
    except Exception:
        _pc_diag_penalty = 1.0
    return _pc_diag_penalty


def _compute_pe_diag_reward(rule: LipidIonCondition, matched_tuple: tuple[Any, ...] | list[Any], inp: PredictInput) -> float:
    """Reward PE when its diagnostic NL[PE] neutral loss is explicitly matched.
    
    This mirrors the PC adduct-specificity bonus but applies to PE's signature NL[PE] peak.
    When PE's NL[PE] is matched with high intensity, reward the PE candidate.
    """
    if _is_negative_mode_adduct(inp):
        return 1.0
    _pe_diag_reward = 1.0
    try:
        # Check if any matched ion has product_key 'NL[PE]' or similar PE diagnostic
        _nl_pe_matched = False
        _max_nl_pe_intensity = 0.0
        _base_peak_intensity = max((float(getattr(m, "intensity", 0.0) or 0.0) for m in (matched_tuple or [])), default=0.001)
        
        for m in (matched_tuple or []):
            pk = str(getattr(m, "product_key", "") or "")
            if pk.startswith("NL[PE") or pk in ("NL[PE]", "NL[PE]_lv3", "PH(ETHANOLAMINE)-H", "PH(ETHANOLAMINE)-H_lv3"):
                _nl_pe_matched = True
                _int = float(getattr(m, "intensity", 0.0) or 0.0)
                if _int > _max_nl_pe_intensity:
                    _max_nl_pe_intensity = _int
        
        # Only apply reward if NL[PE] is matched AND it's a significant fraction of the base peak
        if _nl_pe_matched and _base_peak_intensity > 0.0:
            _rel_intensity = _max_nl_pe_intensity / _base_peak_intensity
            # Reward scaling: at 50% relative intensity, get 1.5x; at 100%, get 3.0x
            if _rel_intensity >= 0.50:
                _scale = (_rel_intensity - 0.50) / 0.50
                _pe_diag_reward = 1.5 + _scale * 1.5  # ranges from 1.5 to 3.0
            elif _rel_intensity >= 0.20:
                # Smaller reward for 20%-50% range
                _scale = (_rel_intensity - 0.20) / 0.30
                _pe_diag_reward = 1.2 + _scale * 0.3  # ranges from 1.2 to 1.5
    except Exception:
        _pe_diag_reward = 1.0
    return _pe_diag_reward


def _compute_class_prior_factor(rule: LipidIonCondition, adduct_tok: str, matched_tuple: tuple[Any, ...] | list[Any]) -> float:
    """Apply a conservative class prior for rare classes in severe isobaric collisions.

    Motivation:
    - In this dataset, BisMePA (+NH4) is a rare class and can become a frequent
      false positive against PE (+H) under exact precursor/isotopic overlap.
    - We keep this factor mild and evidence-aware (based on class-specific key hits),
      so genuine BisMePA is still allowed when support is richer.
    """
    try:
        _class_key = str(getattr(rule, "class_key", "") or "")
        if _class_key in {"PE", "LPE", "dMePE", "CerPE"} and adduct_tok == "+Na":
            _matched = matched_tuple or ()
            _base_i = max((float(getattr(m, "intensity", 0.0) or 0.0) for m in _matched), default=0.0)
            _azi_i = max(
                (
                    float(getattr(m, "intensity", 0.0) or 0.0)
                    for m in _matched
                    if str(getattr(m, "product_key", "") or "") in {"NL[NH(CH2)2]", "NL[NH(CH2)2]_lv3"}
                ),
                default=0.0,
            )
            _azi_rel = (_azi_i / _base_i) if _base_i > 0.0 else 0.0

            _na_diag_i = max(
                (
                    float(getattr(m, "intensity", 0.0) or 0.0)
                    for m in _matched
                    if str(getattr(m, "product_key", "") or "") in {"NL[PE,+Na]+H", "H3O4P1Na1", "(P-ETR)+Na"}
                ),
                default=0.0,
            )
            _h_diag_i = max(
                (
                    float(getattr(m, "intensity", 0.0) or 0.0)
                    for m in _matched
                    if str(getattr(m, "product_key", "") or "") in {
                        "NL[PE]",
                        "NL[PE]_lv3",
                        "PH(ETHANOLAMINE)-H",
                        "PH(ETHANOLAMINE)-H_lv3",
                    }
                ),
                default=0.0,
            )

            # PE(+Na) 的可信度主要由 aziridine 头基证据支撑；无证据时强降权。
            if _azi_rel <= 0.0:
                _fac = 0.15
            elif _azi_rel < 0.03:
                _fac = 0.35
            elif _azi_rel < 0.05:
                _fac = 0.65
            else:
                _fac = 1.0

            # 若 +H 头基峰显著强于 +Na 诊断峰，则降低 +Na 解释的一致性。
            if _h_diag_i > 0.0:
                if _na_diag_i <= 0.0:
                    _fac *= 0.60
                elif _h_diag_i >= 1.30 * _na_diag_i:
                    _fac *= 0.72
                elif _h_diag_i >= 1.15 * _na_diag_i:
                    _fac *= 0.86

            return _fac

        if _class_key == "BisMePA":
            _matched_keys = [str(getattr(m, "product_key", "") or "") for m in (matched_tuple or ())]
            _spec_hits = 0
            for _pk in _matched_keys:
                _u = _pk.upper()
                if "BISMEPA" in _u or "PO(OCH3)2" in _u:
                    _spec_hits += 1
            if adduct_tok == "+NH4":
                if _spec_hits <= 1:
                    return 0.78
                if _spec_hits == 2:
                    return 0.86
                return 0.93
            return 0.94
        if _class_key == "BisMePG":
            return 0.92
            
        # Universal physicochemical penalty for in-source fragmentation adducts.
        # Dehydrated/Decarboxylated adducts (e.g., +H-H2O, -H-H2O, +Na-H2O) are secondary 
        # species formed in the ion source. They frequently cause massive isobaric 
        # collisions where a heavily-hydroxylated molecule with water loss perfectly 
        # mimics an intact, less-hydroxylated molecule (e.g. t-Cer +H-H2O vs d-Cer +H).
        # By Occam's Razor, an intact primary adduct is far more chemically probable 
        # than an identically-massed molecule that underwent exact in-source loss, 
        # unless unique structural peaks definitively prove the highly-hydroxylated state.
        if "-H2O" in adduct_tok or "-CO2" in adduct_tok:
            # We assign a baseline prior of 0.65 to any adduct representing a loss event.
            # However, Sphingolipids (Cer, HexCer, SM, etc.) readily undergo in-source
            # water loss to form [M+H-H2O]+ as their base peak. Give them a mild 0.88 prior.
            if _class_key in {"Cer", "Hex1Cer", "Hex2Cer", "Hex3Cer", "SM", "CerPE"}:
                return 0.88
            return 0.65
    except Exception:
        return 1.0
    return 1.0


def process_single_rule_task(
    db: DatabaseCondition,
    rule: LipidIonCondition,
    adduct_tok: str,
    inp: PredictInput,
    wide_gate_ppm: float,
    ppm_sigma: float,
    chain_mode: str,
    exclude_labeled: bool = True,
    _spectrum_context=None,
) -> list[tuple[str, RuleMs2Score, float | None, float | None, float]]:
    """
    Worker function to process a single (rule, adduct) pair.
    Returns a list of scored candidates (usually 0 or 1, but could be multiple if enumerated).

    exclude_labeled: if True (default), skip rules whose subclass_key or class_key
    contains isotope-label markers (D5labeled, D7LCB, D9LCB, Dlabeled, d5-, AcCa-D9 etc.).
    These are internal-standard rules and should not be matched in routine identification.
    """
    results = []

    # Filter out isotope-labelled internal standard rules by default.
    if exclude_labeled:
        _label_markers = ("Dlabeled", "D5labeled", "D7LCB", "D9LCB", "d5-", "D9", "-D9")
        subclass_key = rule.subclass_key or ""
        class_key_val = rule.class_key or ""
        if any(m in subclass_key for m in _label_markers) or any(m in class_key_val for m in _label_markers):
            return results

    adduct_ion = db.adduct_ions.get(adduct_tok)
    if adduct_ion is None:
        return results

    # 1. Query the exact composition/mass index.  Full candidate SMILES are
    # materialised only after the half-combination join lands inside the real
    # precursor ppm window; no enumeration-order cap is applied.
    cands = enumerate_precursor_candidate_refs(
        db,
        rule,
        adduct_tok=adduct_tok,
        precursor_mz_obs=inp.precursor_mz,
        tolerance_ppm=float(wide_gate_ppm),
    )

    # Some reference TG entries are identified only at total-composition level
    # (for example TG(26:7)) and have no legal R1/R2/R3 split in the current
    # substituent library.  Recover their exact precursor candidate without
    # fabricating positional chains.  Other classes retain the strict resolved
    # candidate requirement.
    if not cands and str(getattr(rule, "class_key", "") or "") == "TG":
        cands = enumerate_unresolved_total_candidates(
            db,
            rule,
            adduct_tok=adduct_tok,
            precursor_mz_obs=inp.precursor_mz,
            tolerance_ppm=float(wide_gate_ppm),
        )

    if cands:
        if _spectrum_context is None:
            from .ms2_match import _prepare_score_spectrum
            _spectrum_context = _prepare_score_spectrum(inp.ms2, inp.product_threshold)
        score_peaks = _spectrum_context.ms2_peaks if _spectrum_context is not None else inp.ms2
        # Local to this rule/adduct/spectrum.  It never merges positional
        # candidates; it only reuses scalar aggregation when their complete
        # product-target -> observed-peak match layout is identical.
        _score_aggregation_cache: dict[tuple, RuleMs2Score] = {}
        _theoretical_mz_cache: dict[tuple, tuple[float, ...]] = {}
        _peak_match_cache: dict[float, Ms2Peak | None] = {}
        _post_score_factor_cache: dict[tuple, float] = {}
        _post_factor_key_cache: dict[tuple[int, int], tuple] = {}
        if cands and hasattr(cands[0], "ppm"):
            ordered_candidates = [(c, c.ppm) for c in cands]
            _cand_seq = cands
        else:
            ordered_candidates = list(
                filter_candidates_by_precursor(
                    cands,
                    precursor_mz_obs=inp.precursor_mz,
                    tol_ppm=float(wide_gate_ppm),
                )
            )
            _cand_seq = [candidate for candidate, _ in ordered_candidates]

        batch_scores = score_rule_candidates_by_ms2(
            rule,
            candidates=_cand_seq,
            ms2_peaks=score_peaks,
            product_tol_ppm=inp.product_tol_ppm,
            product_threshold=inp.product_threshold,
            adduct_ion=adduct_ion,
            chain_mode=chain_mode,
            _spectrum_context=_spectrum_context,
        )
        # If candidates found (Step 2 succeeded).  The batch result is ordered
        # exactly like ``ordered_candidates``; ``None`` retains the original
        # scalar path without changing any downstream scoring/ranking code.
        _zero_score_cap = max(int(getattr(inp, "top_n", 50)), 50)
        _zero_score_count = 0
        _layout_candidate_counts: dict[tuple, int] = {}
        _layout_cap = max(int(getattr(inp, "top_n", 50)) * 2, 100)
        _has_rule_conds = bool(getattr(rule, "evidence_conditions", None))
        _base_fa_chain = int(getattr(rule, "fa_chain", 0) or 0)

        for candidate_index, (cand, ppm) in enumerate(ordered_candidates):
            candidate_sum_c = getattr(cand, "candidate_sum_c", None)
            candidate_sum_u = getattr(cand, "candidate_sum_u", None)

            if batch_scores is not None:
                s = batch_scores[candidate_index]
                _total_score_raw = float(getattr(s, "total_score", 0.0))
                if _total_score_raw == 0.0:
                    if abs(float(ppm)) > float(inp.precursor_tol_ppm):
                        continue
                    _zero_score_count += 1
                    if _zero_score_count > _zero_score_cap:
                        continue
                if _has_rule_conds:
                    variables = getattr(cand, "variables_formula", {}) or {}
                    variables_smiles = getattr(cand, "variables_smiles", {}) or {}
                    variables_mass = getattr(cand, "variables_mass", {}) or {}
                    variables_sub_key = getattr(cand, "variables_sub_key", {}) or {}
                else:
                    variables = variables_smiles = variables_mass = variables_sub_key = None
            else:
                variables = dict(getattr(cand, "variables_formula", {}) or {})
                variables_smiles = dict(getattr(cand, "variables_smiles", {}) or {})
                variables_mass = dict(getattr(cand, "variables_mass", {}) or {})
                variables_sub_key = dict(getattr(cand, "variables_sub_key", {}) or {})
                s = score_rule_by_ms2(
                    rule,
                    ms2_peaks=score_peaks,
                    product_tol_ppm=inp.product_tol_ppm,
                    product_threshold=inp.product_threshold,
                    adduct_ion=adduct_ion,
                    variables=(variables if variables else None),
                    variables_smiles=(variables_smiles if variables_smiles else None),
                    variables_mass=(variables_mass if variables_mass else None),
                    variables_sub_key=(variables_sub_key if variables_sub_key else None),
                    candidate_smiles=getattr(cand, "smiles", None),
                    variables_modifications=getattr(cand, "variables_modifications", None),
                    sum_c=(int(candidate_sum_c) if candidate_sum_c is not None else None),
                    sum_u=(int(candidate_sum_u) if candidate_sum_u is not None else None),
                    chain_mode=chain_mode,
                    aggregation_cache=_score_aggregation_cache,
                    isotope_labels=(dict(getattr(cand, "isotope_labels", {}) or {}) or None),
                    theoretical_mz_cache=_theoretical_mz_cache,
                    peak_match_cache=_peak_match_cache,
                    _spectrum_context=_spectrum_context,
                    composition_only=bool(getattr(cand, "composition_only", False)),
                )
            if bool(getattr(cand, "composition_only", False)):
                s = replace(s, composition_only=True)
            object.__setattr__(s, "candidate", cand)

            # Some source methods use hard diagnostic conditions in addition
            # to their fragment score (for example, EtherTG +NH4 needs all
            # three chain neutral losses).  Apply only when the XML rule
            # explicitly declares such a condition; existing rules retain
            # their historical scoring behaviour.
            if _has_rule_conds and not _candidate_passes_evidence(
                rule,
                s,
                inp,
                adduct_ion,
                float(getattr(cand, "precursor_mz", 0.0) or 0.0),
                variables=variables or None,
                variables_smiles=variables_smiles or None,
                variables_mass=variables_mass or None,
                variables_sub_key=variables_sub_key or None,
            ):
                continue

            if batch_scores is None:
                _total_score_raw = float(getattr(s, "total_score", 0.0))
                if _total_score_raw == 0.0 and abs(float(ppm)) > float(inp.precursor_tol_ppm):
                    continue
                if _total_score_raw == 0.0:
                    _zero_score_count += 1
                    if _zero_score_count > _zero_score_cap:
                        continue

            # MG/DG/TG total_score is already the complete path-evidence score.
            # Do not apply the legacy FA/NL priors, adduct bonuses, class
            # multipliers or a continuous precursor-ppm weight a second time.
            if str(getattr(rule, "class_key", "") or "") in {"MG", "DG", "TG"}:
                _layout_id = (round(_total_score_raw, 6), ())
                _c_cnt = _layout_candidate_counts.get(_layout_id, 0)
                if _c_cnt >= _layout_cap:
                    continue
                _layout_candidate_counts[_layout_id] = _c_cnt + 1
                results.append(
                    (
                        adduct_tok,
                        s,
                        float(cand.precursor_mz),
                        float(ppm),
                        float(_total_score_raw),
                    )
                )
                continue

            # Every factor below (except precursor ppm) depends only on the
            # matched product keys/observed peaks and, for TG/DG symmetry, the
            # expected number of unique chain evidences.  Four-chain rules can
            # have tens of thousands of positional candidates but only a few
            # dozen such match layouts.  Cache the combined non-ppm multiplier
            # without merging or dropping any candidate.
            _matched_tuple = getattr(s, "matched", ()) or ()
            _expected_chain_evidence = _expected_chain_evidence_count(
                rule, variables_sub_key
            ) if variables_sub_key is not None else _base_fa_chain
            _matched_tuple_id = id(_matched_tuple)
            _pfk_cache_key = (_matched_tuple_id, int(_expected_chain_evidence))
            _post_factor_key = _post_factor_key_cache.get(_pfk_cache_key)
            if _post_factor_key is None:
                _post_factor_key = (
                    int(_expected_chain_evidence),
                    tuple(
                        sorted(
                            (
                                str(getattr(_m, "product_key", "") or ""),
                                float(getattr(_m, "observed_mz", 0.0) or 0.0),
                                float(getattr(_m, "intensity", 0.0) or 0.0),
                            )
                            for _m in _matched_tuple
                        )
                    ),
                )
                _post_factor_key_cache[_pfk_cache_key] = _post_factor_key
            _layout_id = (round(_total_score_raw, 6), _post_factor_key)
            _c_cnt = _layout_candidate_counts.get(_layout_id, 0)
            if _c_cnt >= _layout_cap:
                continue
            _layout_candidate_counts[_layout_id] = _c_cnt + 1

            _cached_post_factor = _post_score_factor_cache.get(_post_factor_key)
            if _cached_post_factor is not None:
                _ppm_w = _ppm_weight_func(float(ppm), ppm_sigma)
                final = _total_score_raw * _ppm_w * _cached_post_factor
                results.append(
                    (adduct_tok, s, float(cand.precursor_mz), float(ppm), float(final))
                )
                continue

            # fa_chain prior: TG (3 chains) needs more distinct MS2 peaks as evidence
            # than DG (2 chains) or MG (1 chain).  Use two complementary signals:
            # 1) Unique observed matched peaks (de-duplicated by mz)
            # 2) Matched neutral-loss product ions (NL[...] keys) — these are
            #    direct evidence for specific fatty-acyl chains and help
            #    disambiguate candidates with different fa_chain counts.
            # If either signal indicates fewer chains than the rule expects,
            # apply a gentle multiplicative penalty.
            _fa_chain = int(getattr(rule, "fa_chain", 0) or 0)
            _unique_obs_peaks = len({round(float(m.observed_mz), 4) for m in _matched_tuple})
            # Count matched neutral-loss style product keys (e.g. 'NL[R1]', 'NL[R1-H+NH4]')
            _matched_nl = 0
            for m in _matched_tuple:
                pk = str(getattr(m, "product_key", "") or "")
                if "NL[" in pk or pk.startswith("NL"):
                    _matched_nl += 1

            # Count how many distinct chain positions (R1, R2, R3 …) are covered
            # by matched product ions.  Two ions from the same chain (e.g.
            # LPEt(R1)-OH and LPEt(R1)+H) count as ONE covered chain, not two.
            _chain_vars_covered = set()
            for m in _matched_tuple:
                pk = str(getattr(m, "product_key", "") or "")
                for _cv in re.findall(r'\b(R\d+|r\d+)\b', pk):
                    _chain_vars_covered.add(_cv.upper())
            # For multi-chain lipids, chain coverage must come from explicit
            # chain-variable evidence (R1/R2/R3 ...), not merely from the count
            # of matched peaks.  Otherwise a rule with zero chain-specific ions
            # can incorrectly receive fa_prior=1.0 simply because it matched
            # many generic hydrocarbon fragments.
            #
            # Therefore:
            # - if any Ri variables are covered, use the number of DISTINCT
            #   covered chain positions as the chain-evidence coverage;
            # - if no Ri variables are covered at all, treat the chain coverage
            #   as zero for fa_chain>=2 rules.
            _effective_chain_coverage = len(_chain_vars_covered)
            _fa_prior = 1.0
            if _expected_chain_evidence >= 2 and _effective_chain_coverage < _expected_chain_evidence:
                _missing = _expected_chain_evidence - _effective_chain_coverage
                _fa_prior = max(0.05, 1.0 - 0.20 * _missing)

            # Neutral-loss prior: penalise when fewer matched NL peaks than
            # expected acyl/ether chains.  Only applied when fa_chain >= 2:
            # - Single-chain lipids (MG, WE etc.) naturally lack inter-chain NL
            #   evidence and should NOT be penalised.
            # - Multi-chain (DG/TG): NL[R1]/NL[R2] absence is informative and
            #   helps distinguish DG-at-MG-mass or TG-at-DG-mass confusion.
            _nl_prior = 1.0
            if _expected_chain_evidence >= 2 and _matched_nl < _expected_chain_evidence:
                _missing_nl = _expected_chain_evidence - _matched_nl
                _nl_prior = max(0.1, 0.85 ** _missing_nl)

            # Adduct-specificity bonus: reward matching ionFilter-specific ions.
            # Product ions with ionFilter are diagnostic for a particular adduct;
            # matching them provides strong evidence that the adduct assignment
            # is correct. This helps small rules (PA with 11 ions) compete
            # against large rules (PC with 88 ions) when the small rule has
            # adduct-specific ion matches.
            #
            # **CRITICAL MUTUAL EXCLUSION**: If PE's diagnostic NL[PE] is matched
            # (even at low intensity), it is MUTUALLY EXCLUSIVE with PC's ionFilter
            # bonus, because NL[PE] and (P-Cho)+H cannot both be dominant in the
            # same spectrum. When NL[PE] is detected, PC's ionFilter bonus is
            # disabled to prevent double-counting of incompatible evidence.
            #
            # Two-tier system (when PC's ionFilter is allowed):
            # - Exact ionFilter match (ionFilter == adduct_tok):
            #   ion is diagnostic for THIS adduct only → strong bonus (1.15^n)
            # - Partial ionFilter match (ionFilter contains adduct_tok among others):
            #   ion is useful but not exclusively diagnostic → weak bonus (1.05^n)
            #
            # Note: multi-adduct ionFilter tokens like '+H,+Na,+NH4,+Li,+K' mean the
            # ion appears under all listed adducts, so it's less selective.
            _adduct_spec_bonus = 1.0
            _product_by_key = {pi.product_key: pi for pi in (rule.product_ions or ())}

            _exact_matched = 0
            _partial_matched = 0
            _max_exact_rel_intensity = 0.0
            _matched_tuple_list = list(_matched_tuple)
            _base_peak_intensity = max((float(getattr(m, "intensity", 0.0) or 0.0) for m in _matched_tuple_list), default=0.001)
            if _base_peak_intensity <= 0.0:
                _base_peak_intensity = 1.0

            for m in _matched_tuple_list:
                pi = _product_by_key.get(str(getattr(m, "product_key", "") or ""))
                if pi is not None:
                    w = _ionfilter_match_weight(pi.ion_filter, adduct_tok)
                    if w >= 1.0:
                        _exact_matched += 1
                        _rel_i = float(getattr(m, "intensity", 0.0) or 0.0) / _base_peak_intensity
                        if _rel_i > _max_exact_rel_intensity:
                            _max_exact_rel_intensity = _rel_i
                    elif w > 0.0:
                        _partial_matched += 1

                if _exact_matched >= 1 or _partial_matched >= 1:
                    # Exact match: each contributes 1.15x bonus (strong)
                    # Partial match: each contributes 1.05x bonus (weak)
                    _adduct_spec_bonus = min(2.0, (1.15 ** _exact_matched) * (1.05 ** _partial_matched))
                    
                if _max_exact_rel_intensity >= 0.05:
                    # DO NOT completely reset _fa_prior, just apply a small gentle bonus
                    _adduct_spec_bonus = min(2.0, _adduct_spec_bonus * (1.0 + 0.2 * _max_exact_rel_intensity))

            # Unexplained-dominant-peak penalty:
            # If a rule leaves a very strong observed MS2 peak completely
            # unexplained, that is negative evidence against the rule. This is
            # especially useful when a candidate wins mainly via generic small
            # hydrocarbon fragments but misses the spectrum's dominant feature
            # (e.g. PE spectra with a dominant 184.07 peak being over-called as
            # BisMePA).
            #
            # Keep this penalty conservative:
            # - only consider peaks above the input threshold
            # - compare against matched observed peaks with a small absolute m/z
            #   tolerance to avoid duplicate-count artefacts
            # - only penalise when the strongest unexplained peak is >=30% of
            #   the base peak
            _unexplained_peak_penalty = _compute_unexplained_peak_penalty(inp, _matched_tuple)

            # PA-specific 184.073 diagnostic penalty:
            # A strong ~184.073 Da peak is classic positive-mode choline-headgroup
            # evidence and strongly favours PC/LPC-like assignments over PA.
            # PA(n)+NH4 and PC(n-5)+H can be isobaric, so precursor ppm cannot
            # separate them; use this diagnostic MS2 cue instead.
            _pa_diag_penalty = _compute_pa_diag_penalty(rule, inp)

            # PC-specific NL[PE] diagnostic penalty:
            # A strong M-141.019 Da neutral loss is classic PE head-group loss evidence
            # and strongly favours PE assignments over PC. PE and PC can have identical
            # precursor m/z when they are isobaric (e.g. PE(40:6)+Na vs PE(42:9)+H).
            # Use this diagnostic MS2 cue to suppress PC when NL[PE] dominates.
            _pc_diag_penalty = _compute_pc_diag_penalty(rule, inp)

            # PE-specific NL[PE] diagnostic reward:
            # When PE's signature neutral loss is explicitly matched in the MS2 spectrum,
            # reward the PE candidate to compete fairly with PC's ionFilter bonus.
            _pe_diag_reward = _compute_pe_diag_reward(rule, _matched_tuple, inp)

            _class_prior = _compute_class_prior_factor(rule, adduct_tok, _matched_tuple)

            _ppm_w = _ppm_weight_func(float(ppm), ppm_sigma)
            _post_factor = (
                _fa_prior
                * _nl_prior
                * _adduct_spec_bonus
                * _unexplained_peak_penalty
                * _pa_diag_penalty
                * _pc_diag_penalty          # New: Penalise PC when NL[PE] dominates
                * _pe_diag_reward           # New: Reward PE when NL[PE] is matched
                * _class_prior
            )
            _post_score_factor_cache[_post_factor_key] = float(_post_factor)
            final = _total_score_raw * _ppm_w * _post_factor
            # DEBUG: PC/PE factor breakdown (disabled by default)
            # if str(getattr(rule, 'class_key', '')) in {'PC', 'PE'}:
            #     print(f"FACTORS(Main) {getattr(rule, 'class_key', '')} {adduct_tok}: bs={base_score:.2f} ppm={_ppm_w:.2f} fa={_fa_prior:.2f} nl={_nl_prior:.2f} add={_adduct_spec_bonus:.2f} unx={_unexplained_peak_penalty:.2f} pa={_pa_diag_penalty:.2f} pc={_pc_diag_penalty:.2f} pe={_pe_diag_reward:.2f} cls={_class_prior:.2f}")
            results.append((adduct_tok, s, float(cand.precursor_mz), float(ppm), float(final)))
        return results

    # If the rule has substituent targets (i.e. it CAN enumerate candidates)
    # but enumeration returned nothing, the precursor mass is simply outside
    # this rule's reachable range.  Skip the expensive fallback scoring path
    # which would blindly re-enumerate chain compositions inside score_rule_by_ms2.
    _has_sub_targets = any(
        (st.site_key or "").startswith("R") and (st.site_key or "")[1:].isdigit()
        for st in (rule.substituent_targets or ())
    )
    if _has_sub_targets:
        return results

    # 2. Fallback if no candidates enumerated (e.g. fixed formula logic or empty candidate list)
    theo_prec = theoretical_precursor_mz(rule, adduct_ion=adduct_ion, variables=None)
    # A fixed-structure result is a precursor candidate too.  It must satisfy
    # the same exact search window as indexed variable-chain candidates even
    # when the legacy optional ``precursor_gate`` flag is disabled.  If no
    # theoretical precursor can be calculated, there is no exact candidate to
    # score from the available input (precursor m/z + MS2 only).
    if theo_prec is None:
        return results
    prec_ppm = precursor_ppm_error(inp.precursor_mz, theo_prec)
    if abs(float(prec_ppm)) > float(wide_gate_ppm):
        return results

    fixed_smiles, fixed_isotope_labels = _fixed_rule_candidate_metadata(rule)

    s = score_rule_by_ms2(
        rule,
        ms2_peaks=inp.ms2,
        product_tol_ppm=inp.product_tol_ppm,
        product_threshold=inp.product_threshold,
        adduct_ion=adduct_ion,
        candidate_smiles=fixed_smiles,
        chain_mode=chain_mode,
        isotope_labels=(fixed_isotope_labels or None),
    )

    if not _candidate_passes_evidence(
        rule,
        s,
        inp,
        adduct_ion,
        float(theo_prec) if theo_prec is not None else None,
    ):
        return results

    # Zero-MS2-score guard (fallback path): same as main path above.
    _total_score_raw_fb = float(getattr(s, "total_score", 0.0))
    if _total_score_raw_fb == 0.0 and prec_ppm is not None and abs(float(prec_ppm)) > float(inp.precursor_tol_ppm):
        return results

    _fa_chain = int(getattr(rule, "fa_chain", 0) or 0)
    _matched_tuple = getattr(s, "matched", ()) or ()
    _matched_nl = 0
    for m in _matched_tuple:
        pk = str(getattr(m, "product_key", "") or "")
        if "NL[" in pk or pk.startswith("NL"):
            _matched_nl += 1

    _chain_vars_covered2 = set()
    for m in _matched_tuple:
        pk = str(getattr(m, "product_key", "") or "")
        for _cv in re.findall(r'\b(R\d+|r\d+)\b', pk):
            _chain_vars_covered2.add(_cv.upper())
    _effective_chain_coverage2 = len(_chain_vars_covered2)

    _fa_prior = 1.0
    if _fa_chain >= 2 and _effective_chain_coverage2 < _fa_chain:
        _missing = _fa_chain - _effective_chain_coverage2
        _fa_prior = max(0.05, 1.0 - 0.20 * _missing)

    _nl_prior = 1.0
    if _fa_chain >= 2 and _matched_nl < _fa_chain:
        _missing_nl = _fa_chain - _matched_nl
        _nl_prior = max(0.1, 0.85 ** _missing_nl)

    # Adduct-specificity bonus (fallback path) — two-tier: exact vs partial multi-adduct match
    _adduct_spec_bonus = 1.0
    _product_by_key = {pi.product_key: pi for pi in (rule.product_ions or ())}
    _exact_matched_fb = 0
    _partial_matched_fb = 0
    _max_exact_rel_intensity_fb = 0.0
    _matched_tuple_list_fb = list(_matched_tuple)
    _base_peak_intensity_fb = max((float(getattr(m, "intensity", 0.0) or 0.0) for m in _matched_tuple_list_fb), default=0.001)
    if _base_peak_intensity_fb <= 0.0:
        _base_peak_intensity_fb = 1.0

    for m in _matched_tuple_list_fb:
        pi = _product_by_key.get(str(getattr(m, "product_key", "") or ""))
        if pi is not None:
            w = _ionfilter_match_weight(pi.ion_filter, adduct_tok)
            if w >= 1.0:
                _exact_matched_fb += 1
                _rel_i = float(getattr(m, "intensity", 0.0) or 0.0) / _base_peak_intensity_fb
                if _rel_i > _max_exact_rel_intensity_fb:
                    _max_exact_rel_intensity_fb = _rel_i
            elif w > 0.0:
                _partial_matched_fb += 1

    if _exact_matched_fb >= 1 or _partial_matched_fb >= 1:
        _adduct_spec_bonus = min(1.20, (1.05 ** _exact_matched_fb) * (1.02 ** _partial_matched_fb))
        
    if _max_exact_rel_intensity_fb >= 0.05:
            # DO NOT completely reset _fa_prior, just apply a small gentle bonus
            _adduct_spec_bonus = min(1.25, _adduct_spec_bonus * (1.0 + 0.2 * _max_exact_rel_intensity_fb))

    _unexplained_peak_penalty = _compute_unexplained_peak_penalty(inp, _matched_tuple)
    _pa_diag_penalty = _compute_pa_diag_penalty(rule, inp)
    _pc_diag_penalty = _compute_pc_diag_penalty(rule, inp)
    _pe_diag_reward = _compute_pe_diag_reward(rule, _matched_tuple, inp)

    _class_prior = _compute_class_prior_factor(rule, adduct_tok, _matched_tuple)

    _ppm_w = _ppm_weight_func(prec_ppm, ppm_sigma)


    base_score = float(getattr(s, "total_score", 0.0))

    final = (
        base_score
        * _ppm_w
        * _fa_prior
        * _nl_prior
        * _adduct_spec_bonus
        * _unexplained_peak_penalty
        * _pa_diag_penalty
        * _pc_diag_penalty          # New: Penalise PC when NL[PE] dominates
        * _pe_diag_reward           # New: Reward PE when NL[PE] is matched
        * _class_prior
    )
    # DEBUG: PC/PE factor breakdown (disabled by default)
    # if str(getattr(rule, 'class_key', '')) in {'PC', 'PE'}:
    #     print(f"FACTORS {getattr(rule, 'class_key', '')} {adduct_tok}: bs={base_score:.2f} ppm={_ppm_w:.2f} fa={_fa_prior:.2f} nl={_nl_prior:.2f} add={_adduct_spec_bonus:.2f} unx={_unexplained_peak_penalty:.2f} pa={_pa_diag_penalty:.2f} pc={_pc_diag_penalty:.2f} pe={_pe_diag_reward:.2f} cls={_class_prior:.2f}")
    results.append((adduct_tok, s, theo_prec, prec_ppm, float(final)))

    return results
