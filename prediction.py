"""Shared in-memory prediction path; CLI and Agent use identical ranking code."""
from __future__ import annotations
import argparse
import math
import re
import sys
from pathlib import Path
from dataclasses import asdict, replace
from concurrent.futures import ProcessPoolExecutor, as_completed
from .batch_ms2 import materialize_deferred_score
from .parallel_worker import process_single_rule_task
from .predict_schema import CandidateResult
from .precursor_candidate import get_adduct_mz_index, query_adduct_index_by_mz
from . import cli as _cli
globals().update({k: v for k, v in vars(_cli).items() if not k.startswith("__")})
from .ms2_match import ms2_evidence_scope, ms2_structural_resolution, _prepare_score_spectrum


class _LazyCandidateSortKey:
    __slots__ = ("numeric_key", "pair", "_identity")

    def __init__(self, numeric_key: tuple, pair: tuple):
        self.numeric_key = numeric_key
        self.pair = pair
        self._identity = None

    def _get_identity(self):
        if self._identity is None:
            self._identity = _stable_candidate_identity(self.pair)
        return self._identity

    def __lt__(self, other: "_LazyCandidateSortKey") -> bool:
        if self.numeric_key < other.numeric_key:
            return True
        if self.numeric_key > other.numeric_key:
            return False
        return self._get_identity() < other._get_identity()

    def __le__(self, other: "_LazyCandidateSortKey") -> bool:
        if self.numeric_key < other.numeric_key:
            return True
        if self.numeric_key > other.numeric_key:
            return False
        return self._get_identity() <= other._get_identity()

    def __gt__(self, other: "_LazyCandidateSortKey") -> bool:
        if self.numeric_key > other.numeric_key:
            return True
        if self.numeric_key < other.numeric_key:
            return False
        return self._get_identity() > other._get_identity()

    def __ge__(self, other: "_LazyCandidateSortKey") -> bool:
        if self.numeric_key > other.numeric_key:
            return True
        if self.numeric_key < other.numeric_key:
            return False
        return self._get_identity() >= other._get_identity()

    def __eq__(self, other: "_LazyCandidateSortKey") -> bool:
        return self.numeric_key == other.numeric_key and self._get_identity() == other._get_identity()




def identify_record(payload, args, db, mz_ranges):
    # Formatting helpers remain shared with the legacy CLI.
    _mz_ranges = mz_ranges
    inp = _parse_predict_input(payload, args=args)

    # Two-stage precursor handling (strict ranking, less false negative):
    # - We use a wider window when enumerating candidates from SMILES because our
    #   lightweight SMILES->formula may introduce tens of ppm error for some classes.
    # - The *ranking* sigma for the Gaussian ppm weight is intentionally tighter
    #   than the search tolerance.  precursor_tol_ppm (default 10) is the search
    #   gate; ppm_sigma controls how steeply the Gaussian penalises ppm error in
    #   final_score = total_score * exp(-(ppm/sigma)²).
    #   Evaluation on 971 samples showed sigma=5 corrects 72 polarity-flip and
    #   adduct errors (+51 net) compared to sigma=10, because candidates with
    #   good MS2 but wrong adduct (ppm ≈ 3-5) get a meaningful penalty.
    # Wide gate: after smiles_to_formula fixes, P99 of precursor ppm error is
    #   <5 ppm. 100 ppm was needed before to compensate for formula errors; now
    #   15 ppm is more than sufficient and dramatically reduces false positives
    #   from isobaric lipid classes (e.g. TG/alkyl-acyl matching DG mass space).
    wide_gate_ppm = float(getattr(args, "precursor_wide_tol_ppm", inp.precursor_tol_ppm))
    _default_sigma = min(float(inp.precursor_tol_ppm), 5.0)
    _sigma_arg = getattr(args, "precursor_sigma_ppm", None)
    ppm_sigma = float(_sigma_arg) if _sigma_arg is not None else _default_sigma

    def _ppm_weight(prec_ppm: float | None) -> float:
        if prec_ppm is None:
            # If no precursor theory is available, don't boost or punish.
            return 1.0
        if ppm_sigma <= 0:
            return 1.0
        x = float(prec_ppm) / float(ppm_sigma)
        return float(math.exp(-(x * x)))

    # Predict mode now supports omitting adduct in input:
    # - If inp.adduct is provided, score only that adduct.
    # - Otherwise, enumerate each rule's allowed adduct tokens and score (rule, adduct) pairs.

    # Candidate rule pre-filter by class_key only (sum_c/sum_u removed).
    if args.class_key is not None:
        rules = [r for r in db.lipid_ion_conditions if r.class_key == args.class_key]
    else:
        rules = list(db.lipid_ion_conditions)

    if getattr(db, 'enabled_rule_indices', None) is not None:
        rules = [r for r in rules if db.rule_index_by_identity[id(r)] in db.enabled_rule_indices]

    scored_pairs: list[tuple[str, object, float | None, float | None, float]] = []
    # Each element: (adduct_token, RuleMs2Score, theo_precursor_mz, precursor_ppm, final_score)

    chain_mode = getattr(args, "chain_mode", "auto")
    exclude_labeled = not bool(getattr(args, "include_labeled", False))

    def _is_positive_adduct(tok: str) -> bool:
        """Return True if the adduct carries positive charge."""
        ai = db.adduct_ions.get(tok)
        if ai is not None:
            return ai.charge > 0
        # Fallback for unknown tokens: treat as positive if starts with '+'
        return tok.startswith("+")

    _target_polarity = None
    # Batch v3 currently defines its input contract as precursor m/z + MS2
    # only.  ``ignore_input_polarity`` makes that explicit even when an old JSON
    # happens to contain a polarity field; the general CLI can still opt in.
    _ignore_input_polarity = bool(getattr(args, "ignore_input_polarity", False))
    _user_polarity = None if _ignore_input_polarity else (
        getattr(args, "polarity", None) or getattr(inp, "polarity", None)
    )
    if _user_polarity is not None:
        _up_low = _user_polarity.lower()
        if _up_low in ("+", "pos", "positive"):
            _target_polarity = "pos"
        elif _up_low in ("-", "neg", "negative"):
            _target_polarity = "neg"

    tasks = []
    _obs_mz = float(inp.precursor_mz)
    if inp.adduct is not None:
        for r in rules:
            if inp.adduct in _adduct_tokens(r.adduct_ion_conditions):
                if _target_polarity == "pos" and not _is_positive_adduct(inp.adduct):
                    continue
                if _target_polarity == "neg" and _is_positive_adduct(inp.adduct):
                    continue
                # Apply m/z range pre-filter even when adduct is known.
                _rng = _mz_ranges.get((id(r), inp.adduct))
                if _rng is not None:
                    _lo, _hi = _rng
                    if _obs_mz < _lo or _obs_mz > _hi:
                        continue
                tasks.append((r, inp.adduct))
    else:
        # Exact adduct-indexed interval query.  The old 0.01-Da task cache reused
        # one point's interval hits for an entire bucket and could miss a rule at
        # a bucket boundary.  This lookup is cheap enough to run exactly per m/z.
        _adduct_index = get_adduct_mz_index()
        _rules_by_id = {id(r): r for r in rules}

        for adduct_tok in sorted(_adduct_index.keys()):
            if _target_polarity == "pos" and not _is_positive_adduct(adduct_tok):
                continue
            if _target_polarity == "neg" and _is_positive_adduct(adduct_tok):
                continue

            for rule_id, _lo_mz, _hi_mz in query_adduct_index_by_mz(adduct_tok, _obs_mz):
                r = _rules_by_id.get(rule_id)
                if r is not None:
                    tasks.append((r, adduct_tok))

    if args.n_workers > 1:
        with ProcessPoolExecutor(max_workers=args.n_workers) as executor:
            future_to_idx = {
                executor.submit(
                    process_single_rule_task,
                    db,
                    t[0],
                    t[1],
                    inp,
                    wide_gate_ppm,
                    ppm_sigma,
                    chain_mode,
                    exclude_labeled,
                ): i
                for i, t in enumerate(tasks)
            }
            # Futures finish in scheduler-dependent order.  Extending
            # ``scored_pairs`` directly from ``as_completed`` therefore made
            # exact-score ties depend on worker timing.  Preserve parallel
            # execution, but flatten results in the original rule/adduct task
            # order so repeated runs have identical ranking semantics.
            task_results = [None] * len(tasks)
            for future in as_completed(future_to_idx):
                task_idx = future_to_idx[future]
                try:
                    task_results[task_idx] = future.result()
                except Exception as exc:
                    print(f"Task {task_idx} generated an exception: {exc}", file=sys.stderr)
            for res in task_results:
                if res:
                    scored_pairs.extend(res)
    else:
        # Serial execution for debugging or single-core usage
        _spectrum_context = _prepare_score_spectrum(inp.ms2, inp.product_threshold) if tasks else None
        for r, adduct_tok in tasks:
            res = process_single_rule_task(
                db,
                r,
                adduct_tok,
                inp,
                wide_gate_ppm,
                ppm_sigma,
                chain_mode,
                exclude_labeled,
                _spectrum_context=_spectrum_context,
            )
            scored_pairs.extend(res)


    # Unresolved total-composition candidates are useful for recall and for a
    # later family-evidence layer, but sparse generic fragments are not enough
    # to let them displace a resolved candidate at Top-1.  Keep them outside
    # all legacy competition/reranking stages and append them only after the
    # ordinary Top-N selection has been completed.
    _composition_only_pairs = [
        _pair
        for _pair in scored_pairs
        if bool(getattr(_pair[1], "composition_only", False))
    ]
    scored_pairs = [
        _pair
        for _pair in scored_pairs
        if not bool(getattr(_pair[1], "composition_only", False))
    ]


    def _class_diag_weight(_cls: str, _sub: str, _adduct_tok: str, _pk: str) -> float:
        _u = (_pk or "").upper()

        if _cls in {"PE", "LPE", "dMePE", "CerPE"}:
            if "NL[PE]" in _u or "PH(ETHANOLAMINE)-H" in _u:
                return 1.0
            if "NH(CH2)2" in _u:
                return 0.8
            if _adduct_tok == "+Na" and ("(P-ETR)+Na" in _u or "H3O4P1Na1" in _u or "NL[PE,+Na]+H" in _u):
                return 0.7

        if _cls == "PG":
            if "NL[PG,+NH4]+H" in _u or "NL[PG,+Na]+H" in _u or "(PH-GRO)+NA" in _u:
                return 1.0
            if "NL[PG]" in _u or "M-CH2CH(OH)CH(OH)" in _u or "GP-H3O" in _u or "PO3" in _u:
                return 0.75
            if "LPG(" in _u or "LPA(" in _u or "PA(" in _u:
                return 0.45

        if _cls in {"PC", "LPC", "SM"}:
            if "(P-CHO)+H" in _u:
                return 1.0
            if "C5H14N1O1" in _u or "C5H12N" in _u or "C2H6O4P" in _u:
                return 0.45
            if "NL[PC" in _u or "N(CH3)3" in _u:
                return 0.65

        if _cls in {"PS", "LPS"}:
            if "NL[PS]" in _u or "M-NHCH(CO2H)CH2" in _u or "M-SERINE" in _u:
                return 1.0
            if "NL[PS,+Na]+H" in _u or "(PH-SER)+NA" in _u:
                return 1.0
            if "GP-H3O" in _u:
                return 0.75

        if _cls == "Hex1Cer":
            if "SPH" in _u and "H2O" in _u:
                return 1.0
            if "NL[G1,H2O]" in _u or "NL[G1]" in _u or "M-1GLCB" in _u:
                return 1.0
            if "NL[G,HCOOH]" in _u or "NL[G,CH3COOH]" in _u:
                return 0.8
            if "NL[R2]" in _u:
                return 0.45

        if _cls == "Cer":
            if "SPH(" in _u or "CH(NH3)=CHOH" in _u:
                return 1.0
            if "FAMIDE(" in _u or "NL[R1" in _u or "NL[DFA1" in _u or "FRAG[R1" in _u or "FRAG[DFA1" in _u or "R2-OH" in _u or "FA2-OH" in _u:
                return 0.8
            if "M-H2O" in _u or "M-2H2O" in _u or "M-H3O" in _u or "NL[H2O]" in _u or "NL[2H2O]" in _u or "NL[CH2O" in _u:
                return 0.65

        if _cls == "BisMePA":
            if "PO(OCH3)2" in _u:
                return 1.0

        if _cls == "CL":
            if "C3H10NAO9P2" in _u or "PA(" in _u or "NL[DG(" in _u:
                return 1.0

        return 0.0

    _pair_diag_cache: dict[tuple[int, str, int], tuple[float, ...]] = {}

    def _pair_diag_evidence(
        pair: tuple[str, object, float | None, float | None, float]
    ) -> tuple[float, float, float, float, float, float, float, float, float, float, float, float, float, float, float, float, float]:
        _adduct_tok, _s_obj, _tp, _pp, _fs = pair
        _cls = str(getattr(_s_obj.rule, "class_key", "") or "")
        _sub = str(getattr(_s_obj.rule, "subclass_key", "") or "")
        _matched = getattr(_s_obj, "matched", ()) or ()
        # Batch candidates with an identical target->peak layout deliberately
        # share the same immutable matched tuple.  Every diagnostic below is a
        # pure function of rule/adduct and that tuple, so compute it once per
        # layout instead of creating seventeen floats for every CL/TG
        # positional candidate.
        _cache_key = (id(_s_obj.rule), str(_adduct_tok), id(_matched))
        _cached_diag = _pair_diag_cache.get(_cache_key)
        if _cached_diag is not None:
            return _cached_diag  # type: ignore[return-value]
        if not _matched:
            _empty_diag = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
            _pair_diag_cache[_cache_key] = _empty_diag
            return _empty_diag

        _base_i = max((float(getattr(_m, "intensity", 0.0) or 0.0) for _m in _matched), default=0.0)
        if _base_i <= 0.0:
            _empty_diag = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
            _pair_diag_cache[_cache_key] = _empty_diag
            return _empty_diag

        _uniq_diag: dict[float, float] = {}
        _alkenyl_marker_rel = 0.0
        _pe_aziridine_rel = 0.0
        _pc_r1_rel = 0.0
        _pc_r2_rel = 0.0
        _pc_minus_ch3_rel = 0.0
        _pc_h_cho_rel = 0.0
        _pc_na_diag_rel = 0.0
        _sm_sph_rel = 0.0
        _sm_chain_rel = 0.0
        _pg_core_rel = 0.0
        _pg_nh4_rel = 0.0
        _pg_na_rel = 0.0
        _pg_h_rel = 0.0
        _lpc_h_rel = 0.0
        _lpc_na_rel = 0.0
        _lpe_head_rel = 0.0
        for _m in _matched:
            _pk = str(getattr(_m, "product_key", "") or "")
            _pk_u = _pk.upper()
            _obs = round(float(getattr(_m, "observed_mz", 0.0) or 0.0), 4)
            _rel = float(getattr(_m, "intensity", 0.0) or 0.0) / _base_i
            _w = _class_diag_weight(_cls, _sub, _adduct_tok, _pk)
            if _w > 0.0:
                _uniq_diag[_obs] = max(float(_uniq_diag.get(_obs, 0.0)), _rel * _w)
            # PE alkenyl-acyl subclass marker (plasmalogen-like)
            if _cls == "PE" and "M-R2-(CH2=COHCH2OH)" in _pk:
                _alkenyl_marker_rel = max(_alkenyl_marker_rel, _rel)
            # PE(+Na) adduct marker confidence.
            if _cls == "PE" and "NH(CH2)2" in _pk:
                _pe_aziridine_rel = max(_pe_aziridine_rel, _rel)

            if _cls in {"PC", "LPC"}:
                if "(P-CHO)+H" in _pk_u:
                    _pc_h_cho_rel = max(_pc_h_cho_rel, _rel)
                if _adduct_tok == "+Na" and (
                    "NL[PC,+Na]+H" in _pk_u
                    or "M+Na-N(CH3)3" in _pk_u
                    or "C2H5O4NaP" in _pk_u
                ):
                    _pc_na_diag_rel = max(_pc_na_diag_rel, _rel)
                if (
                    "R1" in _pk_u
                    or "FA1" in _pk_u
                    or "NL[R1" in _pk_u
                    or "M-R1" in _pk_u
                ):
                    _pc_r1_rel = max(_pc_r1_rel, _rel)
                if (
                    "R2" in _pk_u
                    or "FA2" in _pk_u
                    or "NL[R2" in _pk_u
                    or "M-R2" in _pk_u
                ):
                    _pc_r2_rel = max(_pc_r2_rel, _rel)
                if "-CH3" in _pk_u or "(P-CHO)-CH3" in _pk_u:
                    _pc_minus_ch3_rel = max(_pc_minus_ch3_rel, _rel)

            if _cls == "SM":
                if "SPH(R1)" in _pk_u:
                    _sm_sph_rel = max(_sm_sph_rel, _rel)
                if "M-FA" in _pk_u or "NL[R2" in _pk_u:
                    _sm_chain_rel = max(_sm_chain_rel, _rel)

            if _cls == "PG":
                if "NL[PG,+NH4]+H" in _pk_u:
                    _pg_nh4_rel = max(_pg_nh4_rel, _rel)
                if "NL[PG,+Na]+H" in _pk_u or "(PH-GRO)+NA" in _pk_u:
                    _pg_na_rel = max(_pg_na_rel, _rel)
                if (
                    "NL[PG]" in _pk_u
                    or "M-CH2CH(OH)CH(OH)" in _pk_u
                    or "GP-H3O" in _pk_u
                    or "PO3" in _pk_u
                ):
                    _pg_core_rel = max(_pg_core_rel, _rel)
                if "LPG(" in _pk_u or "MG(R1)-OH" in _pk_u or "MG(R2)-OH" in _pk_u:
                    _pg_h_rel = max(_pg_h_rel, _rel)

            if _cls == "LPC":
                if "NL[PC,+H,H2O]" in _pk_u or "M+H-PC" in _pk_u or "(P-CHO)+H" in _pk_u:
                    _lpc_h_rel = max(_lpc_h_rel, _rel)
                if "NL[LPC,+Na]+H" in _pk_u or "M+Na-PC" in _pk_u or "C2H5O4NaP" in _pk_u:
                    _lpc_na_rel = max(_lpc_na_rel, _rel)

            if _cls == "LPE":
                if "NL[PE]" in _pk_u or "NL[NH(CH2)2]" in _pk_u or "PH(ETHANOLAMINE)-H" in _pk_u:
                    _lpe_head_rel = max(_lpe_head_rel, _rel)

        _result = (
            float(sum(_uniq_diag.values())),
            float(_alkenyl_marker_rel),
            float(_pe_aziridine_rel),
            float(_pc_r1_rel),
            float(_pc_r2_rel),
            float(_pc_minus_ch3_rel),
            float(_pc_h_cho_rel),
            float(_pc_na_diag_rel),
            float(_sm_sph_rel),
            float(_sm_chain_rel),
            float(_pg_core_rel),
            float(_pg_nh4_rel),
            float(_pg_na_rel),
            float(_pg_h_rel),
            float(_lpc_h_rel),
            float(_lpc_na_rel),
            float(_lpe_head_rel),
        )
        _pair_diag_cache[_cache_key] = _result
        return _result

    _matched_rel_cache: dict[tuple[int, tuple[str, ...]], float] = {}

    def _matched_rel_by_tokens(s: object, tokens: tuple[str, ...]) -> float:
        """Return max relative intensity among matched ions containing any token."""
        _matched = getattr(s, "matched", ()) or ()
        if not _matched or not tokens:
            return 0.0
        _tok_u = tuple(str(_t).upper() for _t in tokens)
        _cache_key = (id(_matched), _tok_u)
        _cached_rel = _matched_rel_cache.get(_cache_key)
        if _cached_rel is not None:
            return _cached_rel
        _base_i = max((float(getattr(_m, "intensity", 0.0) or 0.0) for _m in _matched), default=0.0)
        if _base_i <= 0.0:
            _matched_rel_cache[_cache_key] = 0.0
            return 0.0
        _best = 0.0
        for _m in _matched:
            _pk_u = str(getattr(_m, "product_key", "") or "").upper()
            if any(_t in _pk_u for _t in _tok_u):
                _rel = float(getattr(_m, "intensity", 0.0) or 0.0) / _base_i
                if _rel > _best:
                    _best = _rel
        _result = float(_best)
        _matched_rel_cache[_cache_key] = _result
        return _result

    # ------------------------------------------------------------------
    # Class-first then subclass reranking (targeted for PE confusion):
    # 1) Compare class-specific diagnostic evidence (PE vs PC/LPC/SM vs BisMePA)
    # 2) If PE evidence dominates, down-weight conflicting classes
    # 3) Inside PE class, use subclass marker evidence to separate alkenyl/alkyl
    # ------------------------------------------------------------------
    _pair_diag_vals: list[tuple[float, float, float, float, float, float, float, float, float, float, float, float, float, float, float, float, float]] = [
        _pair_diag_evidence(_p) for _p in scored_pairs
    ]
    _class_diag_max: dict[str, float] = {}
    _pe_alkenyl_marker_max = 0.0
    _pe_h_diag_max = 0.0
    _pc_r1_marker_max = 0.0
    _pc_r2_marker_max = 0.0
    _pc_minus_ch3_marker_max = 0.0
    _pc_h_cho_marker_max = 0.0
    _pc_na_diag_marker_max = 0.0
    _sm_sph_marker_max = 0.0
    _sm_chain_marker_max = 0.0
    _pg_core_marker_max = 0.0
    _pg_nh4_marker_max = 0.0
    _pg_na_marker_max = 0.0
    _pg_h_marker_max = 0.0
    _lpc_h_marker_max = 0.0
    _lpc_na_marker_max = 0.0
    _lpe_head_marker_max = 0.0
    for _idx, _pair in enumerate(scored_pairs):
        _cls = str(getattr(_pair[1].rule, "class_key", "") or "")
        _ad = str(_pair[0] or "")
        (
            _diag_val,
            _alk_mark,
            _azi_rel,
            _pc_r1_rel,
            _pc_r2_rel,
            _pc_minus_ch3_rel,
            _pc_h_cho_rel,
            _pc_na_diag_rel,
            _sm_sph_rel,
            _sm_chain_rel,
            _pg_core_rel,
            _pg_nh4_rel,
            _pg_na_rel,
            _pg_h_rel,
            _lpc_h_rel,
            _lpc_na_rel,
            _lpe_head_rel,
        ) = _pair_diag_vals[_idx]
        _class_diag_max[_cls] = max(float(_class_diag_max.get(_cls, 0.0)), float(_diag_val))
        _pe_alkenyl_marker_max = max(_pe_alkenyl_marker_max, float(_alk_mark))
        if _cls == "PE" and _ad == "+H":
            _pe_h_diag_max = max(_pe_h_diag_max, float(_diag_val))
        if _cls in {"PC", "LPC"}:
            _pc_r1_marker_max = max(_pc_r1_marker_max, float(_pc_r1_rel))
            _pc_r2_marker_max = max(_pc_r2_marker_max, float(_pc_r2_rel))
            _pc_minus_ch3_marker_max = max(_pc_minus_ch3_marker_max, float(_pc_minus_ch3_rel))
            _pc_h_cho_marker_max = max(_pc_h_cho_marker_max, float(_pc_h_cho_rel))
            _pc_na_diag_marker_max = max(_pc_na_diag_marker_max, float(_pc_na_diag_rel))
        if _cls == "SM":
            _sm_sph_marker_max = max(_sm_sph_marker_max, float(_sm_sph_rel))
            _sm_chain_marker_max = max(_sm_chain_marker_max, float(_sm_chain_rel))
        if _cls == "PG":
            _pg_core_marker_max = max(_pg_core_marker_max, float(_pg_core_rel))
            _pg_nh4_marker_max = max(_pg_nh4_marker_max, float(_pg_nh4_rel))
            _pg_na_marker_max = max(_pg_na_marker_max, float(_pg_na_rel))
            _pg_h_marker_max = max(_pg_h_marker_max, float(_pg_h_rel))
        if _cls == "LPC":
            _lpc_h_marker_max = max(_lpc_h_marker_max, float(_lpc_h_rel))
            _lpc_na_marker_max = max(_lpc_na_marker_max, float(_lpc_na_rel))
        if _cls == "LPE":
            _lpe_head_marker_max = max(_lpe_head_marker_max, float(_lpe_head_rel))

    _pe_diag = max(_class_diag_max.get("PE", 0.0), _class_diag_max.get("LPE", 0.0))
    _pc_diag = max(
        _class_diag_max.get("PC", 0.0),
        _class_diag_max.get("LPC", 0.0),
    )
    _sm_diag = _class_diag_max.get("SM", 0.0)
    _pg_diag = _class_diag_max.get("PG", 0.0)
    _ps_diag = max(_class_diag_max.get("PS", 0.0), _class_diag_max.get("LPS", 0.0))
    _hex1cer_diag = _class_diag_max.get("Hex1Cer", 0.0)
    _cer_diag = _class_diag_max.get("Cer", 0.0)
    _lbpa_diag = _class_diag_max.get("LBPA", 0.0)
    _pc_family_diag = max(_pc_diag, _sm_diag)
    _bisme_diag = _class_diag_max.get("BisMePA", 0.0)
    _cl_diag = _class_diag_max.get("CL", 0.0)

    if inp.adduct is None and scored_pairs:
        _adjusted_pairs: list[tuple[str, object, float | None, float | None, float]] = []
        for _idx, _pair in enumerate(scored_pairs):
            _a, _s_obj, _tp, _pp, _fs = _pair
            _cls = str(getattr(_s_obj.rule, "class_key", "") or "")
            _sub = str(getattr(_s_obj.rule, "subclass_key", "") or "")
            _cand_sum_u = getattr(_s_obj, "candidate_sum_u", None)
            try:
                _cand_sum_u = int(_cand_sum_u) if _cand_sum_u is not None else None
            except Exception:
                _cand_sum_u = None
            (
                _diag_val,
                _alk_mark,
                _azi_rel,
                _pc_r1_rel,
                _pc_r2_rel,
                _pc_minus_ch3_rel,
                _pc_h_cho_rel,
                _pc_na_diag_rel,
                _sm_sph_rel,
                _sm_chain_rel,
                _pg_core_rel,
                _pg_nh4_rel,
                _pg_na_rel,
                _pg_h_rel,
                _lpc_h_rel,
                _lpc_na_rel,
                _lpe_head_rel,
            ) = _pair_diag_vals[_idx]
            _f = 1.0

            # Stage 1: class-level decision by diagnostic ions.
            if _cls in {"PC", "LPC", "SM"} and _a in {"+H", "+Na", "+NH4", "-CH3", "+HCOO", "+CH3COO"}:
                # If PE-class diagnostic evidence is strong, down-weight PC-family
                # candidates before subclass competition.
                if _pe_diag >= 0.25:
                    _f *= 0.88
                if _pe_diag >= 0.28:
                    _f *= 0.74
                # 当存在显著 PE alkenyl-acyl 标记时，优先抑制 PC 家族干扰。
                if _pe_alkenyl_marker_max >= 0.10:
                    _f *= 0.82
                # Additional relative-evidence rule keeps behavior stable when
                # both classes have low absolute evidence.
                if _pe_diag >= 0.18 and _pe_diag >= 1.20 * _pc_family_diag:
                    _f *= 0.90
            if _pe_diag >= 0.18 and _pe_diag >= 1.10 * _bisme_diag:
                if _cls == "BisMePA" and _a == "+NH4":
                    _f *= 0.60  # Severely heavily penalize BisMePA +NH4 if PE dominates

            # PC class-first: if PC headgroup evidence dominates, demote confounders.
            if _pc_diag >= 0.22 and _pc_diag >= 1.15 * max(_pe_diag, _sm_diag):
                if _cls in {"PE", "LPE", "BisMePA", "CerPE"} and _a in {"+H", "+Na", "+NH4"}:
                    _f *= 0.88

            # SM class-first: SPH evidence should suppress PC-like headgroup confounders.
            if _sm_diag >= 0.16 and _sm_diag >= 1.10 * max(_pe_diag, _pc_diag):
                if _cls in {"PC", "LPC"} and _a in {"+H", "+Na", "-CH3"}:
                    _f *= 0.86  

            # PS class-first: serine headgroup evidence suppresses PC/PE/PG confounders.
            if _ps_diag >= 0.16 and _ps_diag >= 1.08 * max(_pc_diag, _pe_diag, _pg_diag):
                if _cls in {"PC", "PE", "PG"} and _a in {"+H", "+Na", "-H"}:
                    _f *= 0.82
                if _cls in {"PS", "LPS"}:
                    _f *= 1.03

            # Cer class-first: sphingosine base and neutral losses suppress confounders
            if _cer_diag >= 0.16 and _cer_diag >= 1.08 * max(_pe_diag, _pc_diag, _hex1cer_diag, _sm_diag, _bisme_diag):
                if _cls in {"DG", "DAP", "WE", "MG", "PE", "PC", "CerPE", "Hex1Cer", "Hex2Cer"} and _a in {"+H", "+Na", "+NH4", "+HCOO"}:
                    _f *= 0.85
                if _cls == "Cer":
                    _f *= 1.03

            # Hex1Cer class-first: sugar loss and SPH evidence suppresses SM/PC confounders.
            if _hex1cer_diag >= 0.16 and _hex1cer_diag >= 1.08 * max(_sm_diag, _pc_diag, _pe_diag):
                if _cls in {"SM", "PC", "PE", "Hex2Cer"} and _a in {"+H", "+Na", "+HCOO", "+CH3COO"}:
                    _f *= 0.85
                if _cls == "Hex1Cer":
                    _f *= 1.03

            # PG class-first: phosphoglycerol diagnostic evidence suppresses
            # common confounders (PC/LPC/LBPA) under no-adduct mode.
            if _pg_diag >= 0.16 and _pg_diag >= 1.08 * max(_pc_diag, _pe_diag, _lbpa_diag):
                if _cls in {"PC", "LPC", "LBPA"} and _a in {"+H", "+Na", "+NH4", "-CH3", "+HCOO", "+CH3COO"}:
                    _f *= 0.82
                if _cls == "PG":
                    _f *= 1.03

            # Stage 2: PE subclass refinement by subclass marker ions.
            if _pe_alkenyl_marker_max >= 0.03 and _cls == "PE":
                if _sub == "alkenyl-acyl" and _a == "+H":
                    _f *= 1.08
                elif _sub == "alkyl-acyl":
                    _f *= (0.78 if _a == "+H" else 0.65)

            # Stage 2b: PC subclass refinement (coarse): R1+R2 chain evidence
            # favours diacyl-like subclasses over ether-like subclasses.
            if _cls == "PC":
                if _pc_r1_marker_max >= 0.03:
                    if _sub in {"diacyl", "aldehyde", "carboxylic"}:
                        _f *= 1.04
                    elif _sub in {"alkyl-acyl", "alkenyl-acyl"}:
                        _f *= 0.84
                elif _pc_r2_marker_max >= 0.03 and _pc_r1_marker_max < 0.02:
                    if _sub in {"alkyl-acyl", "alkenyl-acyl"}:
                        _f *= 1.05
                    elif _sub in {"diacyl", "aldehyde", "carboxylic"}:
                        _f *= 0.90
                if _pc_minus_ch3_marker_max >= 0.03 and _a in {"-CH3", "+CH3COO", "+HCOO"}:
                    _f *= 1.05

            # Stage 2c: SM subclass refinement by resolved chain unsaturation.
            # Library rules for acyl/sphingomyelin/dihydro often share the same
            # dominant headgroup ions, causing exact tie scores. The precursor-
            # resolved candidate sum_u provides a stable second-stage split.
            if _cls == "SM" and _cand_sum_u is not None:
                if _cand_sum_u == 0:
                    if _sub == "dihydrosphingomyelins":
                        _f *= 1.12
                    elif _sub in {"acyl", "sphingomyelin"}:
                        _f *= 0.90
                elif _cand_sum_u > 0:
                    if _sub == "dihydrosphingomyelins":
                        _f *= 0.86
                    elif _sub == "acyl":
                        _f *= 1.02

            # Stage 2d: LPC subclass refinement (+H only).
            # Empirically, LPC monoalkenyl (+H, e.g. P-16:1 / P-18:1) is often
            # ranked just below monoalkyl by a near-constant margin due shared
            # headgroup evidence. Apply a narrow subclass prior only inside LPC+H.
            if _cls == "LPC" and _a == "+H" and _lpc_h_marker_max >= 0.05:
                if _sub == "monoalkenyl":
                    _f *= 1.18
                elif _sub == "monoalkyl":
                    _f *= 0.88

            # Stage 3: within PE class, prioritize +H when PE-class evidence is
            # already established and +Na lacks strong aziridine support.
            if _cls == "PE" and _pe_h_diag_max >= 0.18:
                if _a == "+H":
                    _f *= 1.06
                elif _a == "+Na":
                    if _azi_rel <= 0.0:
                        _f *= 0.42
                    elif _azi_rel < 0.03:
                        _f *= 0.58
                    elif _azi_rel < 0.05:
                        _f *= 0.72
                    else:
                        _f *= 0.95

            # Stage 3b: within PC family, prefer +H when phosphocholine marker is
            # strong but +Na-specific markers are weak.
            if _cls == "PC" and _pc_h_cho_marker_max >= 0.08:
                if _a == "+H":
                    # 避免无条件 +H 奖励把真实 +Na 再次拉回 +H。
                    _f *= 1.00
                elif _a == "+Na":
                    if _pc_na_diag_rel < 0.05:
                        _f *= 0.78
                    elif _pc_na_diag_rel < 0.08:
                        _f *= 0.88
                    elif _pc_na_diag_rel < 0.15:
                        _f *= 0.94
                    # 统计驱动门控：当 Na 诊断峰相对 H 头基明显偏弱时，抑制 +Na 解释。
                    _na_h_ratio = _pc_na_diag_rel / max(_pc_h_cho_marker_max, 1e-6)
                    if _na_h_ratio < 0.60:
                        _f *= 0.82
                    elif _na_h_ratio < 0.80:
                        _f *= 0.90
                    elif _na_h_ratio < 1.00:
                        _f *= 0.95

            # Stage 3b2: oxidized-PC adduct prior.
            # In no-adduct mode, aldehyde/carboxylic PCs are frequently over-called
            # as +Na because shared phosphocholine ions can dominate. Keep this
            # refinement local to these subclasses to avoid side effects.
            if _cls == "PC" and _sub in {"aldehyde", "carboxylic"} and _pg_nh4_marker_max < 0.03:
                _pc_neg_ch3_rel = _matched_rel_by_tokens(_s_obj, ("NL[CHO,-CH3,H2O]", "(P-CHO)-CH3-H"))
                _pc_neg_ch3coo_rel = _matched_rel_by_tokens(_s_obj, ("NL[CHO,+CH3COO,H2O]",))
                _pc_neg_hcoo_rel = _matched_rel_by_tokens(_s_obj, ("NL[CHO,+HCOO,H2O]",))
                _pc_neg_any = max(_pc_neg_ch3_rel, _pc_neg_ch3coo_rel, _pc_neg_hcoo_rel)

                _pc_diag_min = float(getattr(args, "pc_neg_diag_min_rel", 0.02))
                _pc_diag_strong = float(getattr(args, "pc_neg_diag_strong_rel", 0.05))
                _pc_boost_weak = float(getattr(args, "pc_neg_diag_boost_weak", 1.03))
                _pc_boost_strong = float(getattr(args, "pc_neg_diag_boost_strong", 1.08))
                _pc_miss_pen = float(getattr(args, "pc_neg_diag_missing_penalty", 0.95))

                # Specificity-aware weighting: under similar intensity, more
                # adduct-specific diagnostics should contribute stronger ranking force.
                _pc_spec_ch3 = float(getattr(args, "pc_neg_spec_ch3", 1.25))
                _pc_spec_ch3coo = float(getattr(args, "pc_neg_spec_ch3coo", 1.15))
                _pc_spec_hcoo = float(getattr(args, "pc_neg_spec_hcoo", 1.05))
                _pc_spec_gamma = float(getattr(args, "pc_neg_spec_gamma", 1.20))

                _diag_span = max(1e-6, _pc_diag_strong - _pc_diag_min)

                def _pc_neg_diag_strength(_rel: float, _spec: float) -> float:
                    _norm = max(0.0, (_rel - _pc_diag_min) / _diag_span)
                    _norm = min(1.0, _norm)
                    return float((_norm ** _pc_spec_gamma) * _spec)

                _ch3_strength = _pc_neg_diag_strength(_pc_neg_ch3_rel, _pc_spec_ch3)
                _ch3coo_strength = _pc_neg_diag_strength(_pc_neg_ch3coo_rel, _pc_spec_ch3coo)
                _hcoo_strength = _pc_neg_diag_strength(_pc_neg_hcoo_rel, _pc_spec_hcoo)
                _pc_neg_strength = max(_ch3_strength, _ch3coo_strength, _hcoo_strength)

                def _pc_neg_factor(_strength: float) -> float:
                    if _strength <= 0.0:
                        return 1.0
                    if _strength >= 1.0:
                        return _pc_boost_strong
                    return 1.0 + (_pc_boost_strong - 1.0) * _strength

                if _a == "+H":
                    _f *= (1.05 + 0.03 * min(1.0, _pc_neg_strength))
                elif _a == "+Na":
                    _f *= (0.62 - 0.07 * min(1.0, _pc_neg_strength))
                elif _a == "-CH3" and _pc_h_cho_marker_max >= 0.08:
                    if _pc_neg_ch3_rel >= _pc_diag_min:
                        _f *= _pc_neg_factor(_ch3_strength)
                    else:
                        _f *= (_pc_miss_pen ** _pc_spec_ch3)
                elif _a == "+CH3COO" and _pc_h_cho_marker_max >= 0.08:
                    if _pc_neg_ch3coo_rel >= _pc_diag_min:
                        _f *= _pc_neg_factor(_ch3coo_strength)
                    else:
                        _f *= (_pc_miss_pen ** _pc_spec_ch3coo)
                elif _a == "+HCOO" and _pc_h_cho_marker_max >= 0.08:
                    if _pc_neg_hcoo_rel >= _pc_diag_min:
                        _f *= _pc_neg_factor(_hcoo_strength)
                    else:
                        _f *= (_pc_miss_pen ** _pc_spec_hcoo)
                elif _a == "-H" and _pc_h_cho_marker_max >= 0.08 and _pc_neg_any >= _pc_diag_strong:
                    # When clear negative adduct diagnostics exist, avoid -H winning by shared ions only.
                    _f *= (0.96 - 0.02 * min(1.0, _pc_neg_strength))

            if _cls == "LPC" and _pc_h_cho_marker_max >= 0.08:
                if _a == "+H":
                    _f *= 1.02
                    if _lpc_h_rel >= 0.05:
                        _f *= 1.01
                elif _a == "+Na":
                    if _lpc_na_rel < 0.05:
                        _f *= 0.76
                    elif _lpc_na_rel < 0.08:
                        _f *= 0.88
                    elif _lpc_na_rel < 0.15:
                        _f *= 0.93
                    else:
                        _f *= 0.96
                    _na_h_ratio = _lpc_na_rel / max(_pc_h_cho_marker_max, 1e-6)
                    if _na_h_ratio < 0.60:
                        _f *= 0.84
                    elif _na_h_ratio < 0.80:
                        _f *= 0.90
                    elif _na_h_ratio < 1.00:
                        _f *= 0.96

            # Stage 3c: SM adduct refinement by SPH-chain evidence.
            if _cls == "SM" and _sm_sph_marker_max >= 0.02:
                if _a == "+H":
                    _f *= 1.02
                elif _a == "+Na" and _sm_chain_rel < 0.02:
                    _f *= 0.88

            # Stage 3d: PG adduct refinement using adduct-diagnostic headgroup ions.
            if _cls == "PG" and _pg_core_marker_max >= 0.04:
                if _a == "+NH4":
                    if _pg_nh4_rel >= 0.03:
                        _f *= 1.12
                    elif _pg_nh4_rel > 0.0:
                        _f *= 1.03
                    elif _pg_nh4_marker_max >= 0.03:
                        _f *= 0.78
                elif _a == "+Na":
                    if _pg_na_rel >= 0.03:
                        _f *= 1.06
                    elif _pg_nh4_marker_max >= 0.03 and _pg_na_rel < 0.02:
                        _f *= 0.82
                elif _a == "+H":
                    if _pg_h_rel >= 0.03:
                        _f *= 1.05
                    elif _pg_nh4_marker_max >= 0.03:
                        _f *= 0.86

            # Stage 3e: LPE gentle adduct stabilization (avoid side effects).
            if _cls == "LPE" and _lpe_head_marker_max >= 0.08:
                if _a == "+H":
                    _f *= 1.02
                elif _a == "-H" and _lpe_head_rel < 0.03:
                    _f *= 0.92

            # BisMePA false positive suppression:
            if _cls == "BisMePA":
                if _pc_diag >= 0.05:  # If PC 184 peak is present, it's highly likely a PC
                    _f *= 0.1
                elif _pe_diag >= 0.10: # If PE signature is present, it's highly likely PE
                    _f *= 0.1
                elif _a == "+Na" and _bisme_diag < 0.05:
                    _f *= 0.1  # If +Na adduct, requires diagnostic peak

            # CL requires specific multiphospholipid fragments
            if _cls == "CL" and _cl_diag < 0.1:
                _f *= 0.2

            _adjusted_pairs.append((_a, _s_obj, _tp, _pp, float(_fs) * _f))

        scored_pairs = _adjusted_pairs

    def _sort_key(pair: tuple[str, object, float | None, float | None, float]):
        # pair: (adduct_tok, RuleMs2Score, theo_precursor_mz, precursor_ppm, final_score)
        _adduct_tok, s, _theo_prec, prec_ppm, final_score = pair

        matched_ions = int(getattr(s, "matched_ions", 0))
        total_score = float(getattr(s, "total_score", 0.0))

        # Treat missing ppm as very bad.
        ppm_abs = abs(float(prec_ppm)) if prec_ppm is not None else 1e12

        numeric_key = (
            round(float(final_score), 12),
            round(float(total_score), 12),
            round(float(getattr(s, "id_score", 0.0)), 12),
            round(float(getattr(s, "intensity_score", 0.0)), 12),
            matched_ions,
            round(-ppm_abs, 12),  # closer ppm ranks higher
            -int(getattr(s, "total_theoretical_ions", 0)),
        )
        return _LazyCandidateSortKey(numeric_key, pair)

    # Same class/subclass adduct arbitration:
    # if top-1 adduct has very similar final score but clearly fewer matched ions,
    # gently down-weight it to reduce +H/+Na or +NH4/+Na swap errors.
    _pairs = list(scored_pairs)
    _by_cls_sub: dict[tuple[str, str], list[tuple[int, tuple[str, object, float | None, float | None, float]]]] = {}
    for _idx, _pair in enumerate(_pairs):
        _a, _s_obj, _tp, _pp, _fs = _pair
        _k = (
            str(getattr(_s_obj.rule, "class_key", "") or ""),
            str(getattr(_s_obj.rule, "subclass_key", "") or ""),
        )
        _by_cls_sub.setdefault(_k, []).append((_idx, _pair))

    for _k, _items in _by_cls_sub.items():
        if len(_items) < 2:
            continue
        _items_sorted = sorted(_items, key=lambda x: float(x[1][4]), reverse=True)
        _top1_idx, _top1 = _items_sorted[0]
        _top1_adduct = str(_top1[0])
        _top2_idx = None
        _top2 = None
        for _idx2, _pair2 in _items_sorted[1:]:
            if str(_pair2[0]) != _top1_adduct:
                _top2_idx = _idx2
                _top2 = _pair2
                break
        if _top2 is None:
            continue

        _f1 = float(_top1[4])
        _f2 = float(_top2[4])
        if _f1 <= 0.0:
            continue
        _gap = (_f1 - _f2) / _f1
        _m1 = int(getattr(_top1[1], "matched_ions", 0))
        _m2 = int(getattr(_top2[1], "matched_ions", 0))
        _adduct_gap_thresh = float(getattr(args, "adduct_gap_threshold", 0.15))
        _adduct_min_ion_diff = int(getattr(args, "adduct_min_ion_diff", 3))
        _adduct_pen = float(getattr(args, "adduct_penalty", 0.92))
        if _gap <= _adduct_gap_thresh and (_m2 - _m1) >= _adduct_min_ion_diff:
            _a, _s_obj, _tp, _pp, _fs = _pairs[_top1_idx]
            _pairs[_top1_idx] = (_a, _s_obj, _tp, _pp, float(_fs) * _adduct_pen)

        # Targeted correction for PC negative-mode near ties.
        # Typical failure pattern: top-1 is {-H, +HCOO} while {-CH3, +CH3COO}
        # runner-up has slightly more matched ions in aldehyde/carboxylic PC.
        _pc_fix_enabled = bool(getattr(args, "pc_neg_fix_enable", True))
        if (
            _pc_fix_enabled
            and getattr(inp, "adduct", None) is None
            and _k[0] == "PC"
            and _k[1] in {"aldehyde", "carboxylic"}
        ):
            _a1 = str(_top1[0])
            _a2 = str(_top2[0])
            _pc_rival_adducts = {"-H", "+HCOO"}
            _pc_target_adducts = {"-CH3", "+CH3COO"}
            _pc_gap_thresh = float(getattr(args, "pc_neg_gap_threshold", 0.22))
            _pc_min_ion_diff = int(getattr(args, "pc_neg_min_ion_diff", 1))
            _pc_pen = float(getattr(args, "pc_neg_top1_penalty", 0.85))

            if (
                _a1 in _pc_rival_adducts
                and _a2 in _pc_target_adducts
                and _gap <= _pc_gap_thresh
                and (_m2 - _m1) >= _pc_min_ion_diff
            ):
                _a, _s_obj, _tp, _pp, _fs = _pairs[_top1_idx]
                _pairs[_top1_idx] = (_a, _s_obj, _tp, _pp, float(_fs) * _pc_pen)

    # Since the scoring engine natively evaluates the total energy coverage 
    # (intensity explained ratio), we DO NOT need external post-hoc score multipliers
    # (which inadvertently distorted scores when negative).
    scored_pairs = _pairs
    
    # Sort pairs by score; if MS2 evidence is absent, tie-break by precursor ppm closeness.
    scored_pairs.sort(key=_sort_key, reverse=True)

    # Optional read-only CSA inventory for data quality checks.  This observes
    # ordinary candidates after scoring and before display diversity caps.
    # Copy only identity/score values; callers cannot mutate scored candidates.
    _inventory_callback = getattr(args, 'csa_inventory_callback', None)
    if _inventory_callback is not None:
        _inventory_callback(tuple(
            (str(s.rule.class_key), str(s.rule.subclass_key), str(adduct), float(final_score))
            for adduct, s, _precursor, _ppm, final_score in scored_pairs
        ))

    # ------------------------------------------------------------------
    # Optional Evidence Snapshot Export for Relation Reranking
    # Captures pre-diversity scored_pairs for full CandidateInventory
    # ------------------------------------------------------------------
    evidence_dir = getattr(args, "evidence_dir", None)
    evidence_file = getattr(args, "evidence_file", None)
    if evidence_dir or evidence_file:
        try:
            from graph.rerank.config import RerankConfig
            from graph.rerank.evidence import compute_library_sha256
            from graph.rerank.exporter import export_spectrum_evidence

            _lib_path = getattr(args, "predict_library", None) or getattr(args, "library", None) or "/data/hyxiang/software/libraryadd.xml"
            lib_sha = compute_library_sha256(_lib_path)
            inp_path = getattr(args, "input", "")
            spec_uid = Path(inp_path).stem if inp_path and inp_path != "-" else "unknown_spec"
            cfg = RerankConfig()

            snapshot = export_spectrum_evidence(
                inp=inp,
                scored_pairs=scored_pairs,
                db=db,
                config=cfg,
                spectrum_uid=spec_uid,
                library_sha256=lib_sha,
                source_file_uid=str(inp_path),
            )

            if evidence_file:
                target_path = Path(evidence_file)
            else:
                target_path = Path(evidence_dir) / f"{spec_uid}.evidence.json"
            target_path.parent.mkdir(parents=True, exist_ok=True)
            snapshot.save_json(target_path)
        except Exception as _ee:
            print(f"Warning: Failed to export evidence snapshot: {_ee}", file=sys.stderr)

    # Diversity cap before final top-N truncation:
    # Large classes with many near-duplicate candidates (for example PC ether /
    # plasmalogen variants) can otherwise monopolise the top-N list and crowd
    # out chemically plausible alternatives such as LPC or PA.  We keep the
    # best-scoring representatives while preserving overall ranking order.
    _MAX_PER_CLASS = int(getattr(args, "max_per_class", 5))
    _MAX_PER_CLASS_SUBCLASS_ADDUCT = int(getattr(args, "max_per_class_subclass_adduct", 3))
    scored_pairs = _select_diverse_pairs_with_tg_backfill(
        scored_pairs,
        top_n=int(inp.top_n),
        max_per_class=_MAX_PER_CLASS,
        max_per_combo=_MAX_PER_CLASS_SUBCLASS_ADDUCT,
    )

    if _composition_only_pairs and len(scored_pairs) < int(inp.top_n):
        _selected_display = {
            (_candidate_combo(_pair), _display_candidate_identity(_pair[1]))
            for _pair in scored_pairs
        }
        for _pair in sorted(_composition_only_pairs, key=_sort_key, reverse=True):
            if len(scored_pairs) >= int(inp.top_n):
                break
            _display_key = (
                _candidate_combo(_pair),
                _display_candidate_identity(_pair[1]),
            )
            if _display_key in _selected_display:
                continue
            _selected_display.add(_display_key)
            scored_pairs.append(_pair)

    # Batch scoring shares only layout-dependent evidence while every
    # candidate competes in the unchanged ranking above.  Re-run the original
    # scalar fragment evaluator now for the small final set so displayed
    # theoretical m/z, ppm and MatchedIon ordering remain candidate-specific
    # and bit-for-bit identical to the scalar path.  The cached scalar score is
    # intentionally retained to preserve the existing first-layout-candidate
    # aggregation semantics.
    def _safe_materialize(sc):
        try:
            return materialize_deferred_score(sc)
        except Exception:
            return sc

    scored_pairs = [
        (
            adduct_tok,
            _safe_materialize(score),
            theoretical_precursor,
            precursor_ppm,
            final_score,
        )
        for (
            adduct_tok,
            score,
            theoretical_precursor,
            precursor_ppm,
            final_score,
        ) in scored_pairs
    ]

    results: list[CandidateResult] = []
    for adduct_tok, s, theo_prec, prec_ppm, final_score in scored_pairs:
        r = s.rule

        _raw_isotope_labels = getattr(s, "isotope_labels", None) or {}
        isotope_sites: dict[str, int] = {}
        for _site, _count in _raw_isotope_labels.items():
            try:
                _count_int = int(_count)
            except (TypeError, ValueError):
                continue
            if _count_int > 0:
                isotope_sites[str(_site).upper()] = _count_int
        isotope_count = sum(isotope_sites.values())
        
        c_sum = getattr(s, "candidate_sum_c", None)
        u_sum = getattr(s, "candidate_sum_u", None)

        # Exact precursor candidates already carry resolved chain compositions
        # (e.g. "18:1", "22:6"); derive totals from those authoritative values.
        _vs = getattr(s, "variables_sub_key", None)
        if _vs:
            _sc, _su = 0, 0
            _all_chains_parsed = True
            for _v in _vs.values():
                _m = _CU_PAT.search(str(_v))
                if _m:
                    _sc += int(_m.group(1))
                    _su += int(_m.group(2))
                else:
                    try:
                        from subkey_chemistry_db import lookup_subkey_chemistry
                    except ImportError:
                        try:
                            from .subkey_chemistry_db import lookup_subkey_chemistry
                        except ImportError:
                            lookup_subkey_chemistry = None
                    info = lookup_subkey_chemistry(str(_v)) if lookup_subkey_chemistry else None
                    if info is not None:
                        _sc += info[1]
                        _su += info[2]
                    else:
                        _all_chains_parsed = False
            if _all_chains_parsed and (_sc > 0 or _su > 0):
                c_sum, u_sum = _sc, _su

        # format class_keyID & chains
        chains = []
        var_sub = getattr(s, "variables_sub_key", None)
        if var_sub:
            order_keys = sorted(
                [k for k in var_sub.keys() if k.startswith("R") or k.startswith("SPB") or k.startswith("L")],
                key=lambda x: (int(x[1:]) if x[1:].isdigit() else 99) if x.startswith("R") else -1
            )
            for k in order_keys:
                chains.append(var_sub[k])

        # format name & class_keyID
        _total_composition_label = ""
        if var_sub:
            _total_composition_label = str(var_sub.get("SUM", "") or "")

        if _total_composition_label:
            name = f"{r.class_key}({_total_composition_label})"
        elif c_sum is not None and u_sum is not None:
            name = f"{r.class_key}({c_sum}:{u_sum})"
        elif chains:
            name = f"{r.class_key}({'_'.join(chains)})"
        else:
            name = r.class_key

        if chains:
            class_keyID = f"{r.class_key}({'_'.join(chains)})"
        else:
            class_keyID = name

        #                                                                                        ebug = bool(getattr(args, "debug", False))
        matched_summary = []
        for m in getattr(s, "matched", []):
            obs_mz = float(m.observed_mz)
            obs_int = float(m.intensity)
            best_idx = None
            best_diff = float("inf")
            for idx, p in enumerate(inp.ms2):
                diff = abs(p.mz - obs_mz)
                if diff < best_diff:
                    best_diff = diff
                    best_idx = idx
            peak_idx = getattr(m, "peak_index", None)
            if peak_idx is None:
                peak_idx = best_idx if best_diff == 0 else None

            matched_summary.append({
                "product_key": m.product_key,
                "product_local_index": getattr(m, "product_local_index", None),
                "target_ordinal": getattr(m, "target_ordinal", None),
                "peak_index": peak_idx,
                "theoretical_mz": m.theoretical_mz,
                "observed_mz": m.observed_mz,
                "ppm_error": m.ppm_error,
                "intensity": m.intensity,
            })

        details = {
            "adduct": adduct_tok,
            "rule_local_index": next((i for i, rule in enumerate(db.lipid_ion_conditions) if rule is r), None),
            "variables_sub_key": dict(getattr(s, "variables_sub_key", None) or {}),
            "variables_modifications": dict(getattr(s, "variables_modifications", None) or {}),
            "rule": explain_rule(r),
            "matched": matched_summary,
        }
        evidence_scope=ms2_evidence_scope(getattr(s,'matched',()),inp.precursor_mz,inp.product_tol_ppm)
        details['evidence_scope']=evidence_scope
        resolution=ms2_structural_resolution(r,getattr(s,'matched',()),inp.precursor_mz,inp.product_tol_ppm)
        details.update(resolution)
        # Grade counts structural product ions, never undissociated precursor
        # peaks. Raw matches remain in the response for traceability.
        fragment_matches=tuple(m for m in getattr(s,'matched',())
            if ms2_evidence_scope([m],inp.precursor_mz,inp.product_tol_ppm)=='fragment_supported')
        grade_score=replace(s,matched=fragment_matches)
        debug = bool(getattr(args, "debug", False))
        if debug:
            details["scoring"] = {
                "id_score": float(getattr(s, "id_score", 0.0)),
                "intensity_score": float(getattr(s, "intensity_score", 0.0)),
                "total_score": float(getattr(s, "total_score", 0.0)),
                "final_score": float(final_score),
                "precursor_sigma_ppm": float(ppm_sigma),
                "precursor_wide_tol_ppm": float(wide_gate_ppm),
                "matched_ions": int(s.matched_ions),
                "total_theoretical_ions": int(s.total_theoretical_ions),
                "precursor_theoretical_mz": (float(theo_prec) if theo_prec is not None else None),
                "precursor_ppm_error": (float(prec_ppm) if prec_ppm is not None else None),
            }
            strict = getattr(s, "strict_scoring", None)
            if strict is not None:
                details["scoring_strict"] = strict
        results.append(
            CandidateResult(
                class_key=r.class_key,
                name=name,
                class_keyID=class_keyID,
                formula=_formula_from_smiles(getattr(s, "candidate_smiles", None)),
                subclass_key=r.subclass_key,
                subclass_name=r.subclass_name,
                adduct=adduct_tok,
                grade=(_grade_lipidsearch(r, grade_score, float(final_score)) if evidence_scope=='fragment_supported' else 'D'),
                id_score=float(s.id_score),
                total_score=float(getattr(s, "total_score", 0.0)),
                final_score=float(final_score),
                intensity_score=float(getattr(s, "intensity_score", 0.0)),
                matched_ions=int(s.matched_ions),
                total_theoretical_ions=int(s.total_theoretical_ions),
                precursor_theoretical_mz=(float(theo_prec) if theo_prec is not None else None),
                precursor_ppm_error=(float(prec_ppm) if prec_ppm is not None else None),
                isotope_count=int(isotope_count),
                isotope_sites=isotope_sites,
                details=(details if debug else {"matched": matched_summary,"evidence_scope":evidence_scope,
                    "rule_local_index":details['rule_local_index'],
                    "variables_sub_key":details['variables_sub_key'],
                    "variables_modifications":details['variables_modifications'],**resolution}),
                rank=1,
                csa_key=[r.class_key, r.subclass_key, adduct_tok],
            )
        )

    base_peak_mz = None
    base_peak_intensity = None
    if inp.ms2:
        bp = max(inp.ms2, key=lambda p: p.intensity)
        base_peak_mz = bp.mz
        base_peak_intensity = bp.intensity

    peaks_array = [[round(p.mz, 6), round(p.intensity, 2)] for p in inp.ms2]

    input_dict = {
        "precursor_mz": inp.precursor_mz,
        "charge": inp.charge,
        "polarity": inp.polarity,
        "rt": inp.rt,
        "area": inp.area,
        "precursor_intensity": inp.precursor_intensity,
        "collision_energy": inp.collision_energy,
        "sn": inp.sn,
        "adduct": inp.adduct,
        "parameters": {
            "precursor_tol_ppm": inp.precursor_tol_ppm,
            "product_tol_ppm": inp.product_tol_ppm,
            "product_threshold": inp.product_threshold,
            "top_n": inp.top_n,
        },
        "peak_count": len(inp.ms2),
        "base_peak_mz": base_peak_mz,
        "base_peak_intensity": base_peak_intensity,
        "peaks": peaks_array,
    }
    if getattr(inp, "extra_input", None):
        for k, v in inp.extra_input.items():
            if k not in input_dict:
                input_dict[k] = v

    formatted_results = []
    for rank_idx, r in enumerate(results, 1):
        raw_r = asdict(r)
        r_dict = {"rank": rank_idx}
        for k, v in raw_r.items():
            if k not in ("rank", "csa_key"):
                r_dict[k] = v
        r_dict["csa_key"] = [r.class_key, r.subclass_key, r.adduct]
        formatted_results.append(r_dict)

    out = {}
    if getattr(inp, "source_file", None):
        out["source_file"] = inp.source_file
    if getattr(inp, "ground_truth", None):
        out["ground_truth"] = inp.ground_truth
    out["input"] = input_dict
    out["results"] = formatted_results
    return out
