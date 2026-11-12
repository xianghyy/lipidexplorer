from __future__ import annotations

import argparse
import json
import math
import os as _os
import re
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import asdict
from pathlib import Path

# ---------------------------------------------------------------------------
# Ensure the project root is on sys.path so that `python LipidExplorer/cli.py`
# works directly (without `pip install -e .` or `python -m LipidExplorer.cli`).
# ---------------------------------------------------------------------------
_pkg_root = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))
if _pkg_root not in sys.path:
    sys.path.insert(0, _pkg_root)
if not __package__:
    __package__ = "LipidExplorer"

try:
    from .engine import MatchInput, explain_rule, match_rules, pick_best
    from .loader import load_database_condition
    from .predict_schema import CandidateResult, Ms2Peak, PredictInput
    from .parallel_worker import process_single_rule_task
    from .batch_ms2 import materialize_deferred_score
    from .smiles_formula import SmilesParseError, smiles_to_formula
    from .precursor_candidate import (
        build_rule_mz_ranges,
        get_adduct_mz_index,
        query_adduct_index_by_mz,
    )
except ImportError:
    from LipidExplorer.engine import MatchInput, explain_rule, match_rules, pick_best
    from LipidExplorer.loader import load_database_condition
    from LipidExplorer.predict_schema import CandidateResult, Ms2Peak, PredictInput
    from LipidExplorer.parallel_worker import process_single_rule_task
    from LipidExplorer.batch_ms2 import materialize_deferred_score
    from LipidExplorer.smiles_formula import SmilesParseError, smiles_to_formula
    from LipidExplorer.precursor_candidate import (
        build_rule_mz_ranges,
        get_adduct_mz_index,
        query_adduct_index_by_mz,
    )

_CU_PAT = re.compile(r"(\d+):(\d+)$")

def _formula_from_smiles(smiles: str | None) -> str:
    if not smiles:
        return ""
    try:
        formula = smiles_to_formula(smiles).to_formula()
    except (SmilesParseError, ValueError):
        return ""
    return " ".join(
        f"{element}{count}"
        for element, count in sorted(formula.atoms.items())
        if int(count) != 0
    )


def _format_compact_json(obj: object) -> str:
    raw = json.dumps(obj, ensure_ascii=False, indent=2)
    # Compact 2D peak arrays: [ [mz, int] ] -> [mz, int]
    compact = re.sub(
        r'\[\s*([-+]?\d*\.?\d+(?:[eE][-+]?\d+)?),\s*([-+]?\d*\.?\d+(?:[eE][-+]?\d+)?)\s*\]',
        r'[\1, \2]',
        raw,
    )
    # Compact 3-element csa_key: ["PC", "diacyl", "+Na"]
    compact = re.sub(
        r'\[\s*"([^"]+)",\s*"([^"]+)",\s*"([^"]+)"\s*\]',
        r'["\1", "\2", "\3"]',
        compact,
    )
    return compact


def _write_json(obj: object, out_path: str | None) -> None:
    text = _format_compact_json(obj)
    if out_path in (None, "-"):
        print(text)
        return
    Path(out_path).write_text(text, encoding="utf-8")


def _write_txt(obj: dict, out_path: str | None) -> None:
    txt = _format_txt_output(obj)
    if out_path in (None, "-"):
        sys.stdout.write(txt)
        return
    Path(out_path).write_text(txt, encoding="utf-8")


def _write_simple_results(obj: dict, out_path: str | None) -> None:
    """Write an ultra-minimal, human-friendly table.

    Columns: lipid_type, total_score, id_score, grade, adduct
    """

    lines: list[str] = [
        "lipid_type\tfinal_score\ttotal_score\tid_score\tgrade\tadduct\tprecursor_ppm_error"
    ]
    for r in (obj.get("results") or []):
        lipid_type = f"{r.get('class_key')}/{r.get('subclass_name')}"
        final_score = r.get("final_score")
        total_score = r.get("total_score")
        score = r.get("id_score")
        grade = r.get("grade")
        adduct = r.get("adduct")
        prec_ppm = r.get("precursor_ppm_error")
        lines.append(
            f"{lipid_type}\t{final_score}\t{total_score}\t{score}\t{grade}\t{adduct}\t{prec_ppm}"
        )
    txt = "\n".join(lines).rstrip() + "\n"

    if out_path in (None, "-"):
        sys.stdout.write(txt)
        return
    Path(out_path).write_text(txt, encoding="utf-8")


def _is_homogeneous_plain_acyl_rule(rule, variables_sub_key=None):
    if not rule:
        return False
    targets = getattr(rule, "substituent_targets", None) or []
    if len(targets) <= 1:
        return False
    base_keys = [getattr(st, "base_key", "") for st in targets]
    if not all(bk in frozenset({"FA1", "FA2"}) for bk in base_keys):
        return False
    if variables_sub_key:
        for k, v in variables_sub_key.items():
            if str(k).upper().startswith("R") and str(k)[1:].isdigit():
                val = str(v).strip()
                if val.startswith(("d", "t", "O-", "P-", "m", "h-", "Ox", "IS_")):
                    return False
    return True


def _parse_chain_sort_key(chain_str: str) -> tuple[int, int, str]:
    m = re.search(r"(\d+):(\d+)", str(chain_str))
    if m:
        return (int(m.group(1)), int(m.group(2)), str(chain_str))
    return (999, 999, str(chain_str))



def _adduct_tokens(adduct_ion_conditions: tuple[str, ...]) -> set[str]:
    """Split semicolon-joined adductIonCondition strings into individual tokens."""
    out: set[str] = set()
    for cond in adduct_ion_conditions:
        for tok in (cond or "").split(";"):
            tok = tok.strip()
            if tok:
                out.add(tok)
    return out


def _display_candidate_identity(score: object) -> tuple:
    """Return a final-list identity without changing positional scoring.

    TG positional permutations are all scored because their rule fragments can
    be position-specific.  Only after the primary ranked list is fixed do we
    treat permutations of the same reported chain multiset as one display
    candidate.  Other classes stay positional because their sites can have
    chemically different roles.
    """

    rule = getattr(score, "rule", None)
    class_key = str(getattr(rule, "class_key", "") or "")
    variables_sub_key = getattr(score, "variables_sub_key", None) or {}
    positional = tuple(
        sorted((str(key), str(value)) for key, value in variables_sub_key.items())
    )
    if class_key not in {"TG", "d5-TG"}:
        return (id(rule), positional)

    def _is_chain_site(key: object) -> bool:
        text = str(key).upper()
        return text.startswith("R") and text[1:].isdigit()

    chain_values = [
        str(value)
        for key, value in variables_sub_key.items()
        if _is_chain_site(key)
    ]
    if len(chain_values) <= 1:
        return (id(rule), positional)
    non_chain = tuple(
        sorted(
            (str(key), str(value))
            for key, value in variables_sub_key.items()
            if not _is_chain_site(key)
        )
    )
    return (id(rule), tuple(sorted(chain_values)), non_chain)


def _candidate_combo(pair: tuple) -> tuple[str, str, str]:
    adduct, score = pair[0], pair[1]
    rule = getattr(score, "rule", None)
    return (
        str(getattr(rule, "class_key", "") or ""),
        str(getattr(rule, "subclass_key", "") or ""),
        str(adduct),
    )


def _stable_candidate_identity(pair: tuple) -> tuple[str, ...]:
    """Return a process-independent final tie breaker.

    ``id(rule)`` cannot be used here because address layout changes between
    worker processes.  Rule metadata plus the positional substituent mapping
    fully identify the scored candidate without depending on object identity.
    """

    adduct, score = pair[0], pair[1]
    cached = getattr(score, "_cached_stable_id", None)
    if cached is not None and len(cached) > 6 and cached[6] == str(adduct):
        return cached

    rule = getattr(score, "rule", None)
    variables_sub_key = getattr(score, "variables_sub_key", None) or {}
    positional = tuple(
        f"{str(key)}={str(value)}"
        for key, value in sorted(
            variables_sub_key.items(), key=lambda item: (str(item[0]), str(item[1]))
        )
    )
    res = (
        str(getattr(rule, "group", "") or ""),
        str(getattr(rule, "class_key", "") or ""),
        str(getattr(rule, "subclass_key", "") or ""),
        str(getattr(rule, "tname", "") or ""),
        str(getattr(rule, "base_structure_type", "") or ""),
        str(getattr(rule, "base_structure", "") or ""),
        str(adduct),
        *positional,
    )
    try:
        object.__setattr__(score, "_cached_stable_id", res)
    except Exception:
        pass
    return res


def _select_diverse_pairs_with_tg_backfill(
    scored_pairs: list[tuple],
    *,
    top_n: int,
    max_per_class: int,
    max_per_combo: int,
) -> list[tuple]:
    """Apply the legacy primary cap, then append TG display backfill.

    The primary pass is intentionally identical to the historical selection:
    positional permutations consume its quotas and therefore cannot insert a
    new score group ahead of an existing Top-K result.  Duplicate TG displays
    are removed only afterwards.  Freed slots are filled at the end, preserving
    the primary order while exposing additional unique chain combinations.
    """

    if top_n <= 0:
        return []

    primary: list[tuple] = []
    primary_class_counts: dict[str, int] = {}
    primary_combo_counts: dict[tuple[str, str, str], int] = {}
    for pair in scored_pairs:
        combo = _candidate_combo(pair)
        class_key = combo[0]
        if primary_combo_counts.get(combo, 0) >= max_per_combo:
            continue
        if primary_class_counts.get(class_key, 0) >= max_per_class:
            continue
        primary.append(pair)
        primary_combo_counts[combo] = primary_combo_counts.get(combo, 0) + 1
        primary_class_counts[class_key] = primary_class_counts.get(class_key, 0) + 1
        if len(primary) >= top_n:
            break

    if not primary:
        return list(scored_pairs[:top_n])

    selected: list[tuple] = []
    seen_display: set[tuple] = set()
    class_counts: dict[str, int] = {}
    combo_counts: dict[tuple[str, str, str], int] = {}
    for pair in primary:
        combo = _candidate_combo(pair)
        display_key = (combo, _display_candidate_identity(pair[1]))
        if display_key in seen_display:
            continue
        seen_display.add(display_key)
        selected.append(pair)
        combo_counts[combo] = combo_counts.get(combo, 0) + 1
        class_key = combo[0]
        class_counts[class_key] = class_counts.get(class_key, 0) + 1

    if len(selected) == len(primary):
        return primary

    for pair in scored_pairs:
        if len(selected) >= top_n:
            break
        combo = _candidate_combo(pair)
        class_key = combo[0]
        display_key = (combo, _display_candidate_identity(pair[1]))
        if display_key in seen_display:
            continue
        if combo_counts.get(combo, 0) >= max_per_combo:
            continue
        if class_counts.get(class_key, 0) >= max_per_class:
            continue
        seen_display.add(display_key)
        selected.append(pair)
        combo_counts[combo] = combo_counts.get(combo, 0) + 1
        class_counts[class_key] = class_counts.get(class_key, 0) + 1

    return selected


def _format_txt_output(out_obj: dict) -> str:
    """Render predict JSON output into a human-readable txt."""
    lines: list[str] = []
    inp = out_obj.get("input", {}) if isinstance(out_obj, dict) else {}
    lines.append("# LipidExplorer predict result")
    peak_count = inp.get("peak_count", len(inp.get("peaks", inp.get("ms2_peaks", []))))
    lines.append(
        f"precursor_mz={inp.get('precursor_mz')}  adduct={inp.get('adduct')}  peak_count={peak_count}  "
        f"product_tol_ppm={inp.get('parameters', {}).get('product_tol_ppm', inp.get('product_tol_ppm'))}  "
        f"threshold={inp.get('parameters', {}).get('product_threshold', inp.get('product_threshold'))}  "
        f"top_n={inp.get('parameters', {}).get('top_n', inp.get('top_n'))}"
    )
    lines.append("")

    results = out_obj.get("results", []) if isinstance(out_obj, dict) else []
    for i, r in enumerate(results, start=1):
        intensity_score = r.get("intensity_score")
        prec_ppm = r.get("precursor_ppm_error")
        extra = ""
        if intensity_score is not None:
            extra += f"  intensity_score={float(intensity_score):.6g}"
        if prec_ppm is not None:
            extra += f"  precursor_ppm={float(prec_ppm):.3f}"
        lines.append(
            f"[{i:02d}] {r.get('class_key')}/{r.get('subclass_name')}  "
            f"grade={r.get('grade')}  id_score={r.get('id_score'):.6g}  "
            f"matched={r.get('matched_ions')}/{r.get('total_theoretical_ions')}  adduct={r.get('adduct')}"
            f"{extra}"
        )
        details = r.get("details") if isinstance(r, dict) else None
        matched = (details or {}).get("matched", []) if isinstance(details, dict) else []
        if matched:
            lines.append("  matched_ions:")
            for m in matched[:10]:
                lines.append(
                    "    - "
                    f"{m.get('product_key')}  theo={m.get('theoretical_mz'):.6f}  obs={m.get('observed_mz'):.6f}  "
                    f"ppm={m.get('ppm_error'):.3f}  I={m.get('intensity'):.3f}"
                )
        lines.append("")

    return "\n".join(lines).rstrip() + "\n"


def _cmd_validate(args: argparse.Namespace) -> int:
    db = load_database_condition(args.library)
    product_ion_total = sum(len(r.product_ions) for r in db.lipid_ion_conditions)
    product_ion_with_parent = sum(
        1 for r in db.lipid_ion_conditions for pi in r.product_ions if pi.parent_key is not None
    )
    summary = {
        "adduct_ions": len(db.adduct_ions),
        "substituent_groups": len(db.substituent_groups),
        "lipid_ion_conditions": len(db.lipid_ion_conditions),
        "product_ions_total": product_ion_total,
        "product_ions_with_parentKey": product_ion_with_parent,
    }
    print(json.dumps(summary, ensure_ascii=False, indent=2))
    return 0


def _cmd_dump(args: argparse.Namespace) -> int:
    """Dump a compact JSON including stats + a few sampled rules.

    This isn't the final 'prediction' feature; it's a debug/coverage tool
    to prove we can parse the entire XML without losing fields.
    """

    db = load_database_condition(args.library)

    rules = db.lipid_ion_conditions
    sampled = rules[: args.sample]
    out = {
        "stats": {
            "adduct_ions": len(db.adduct_ions),
            "substituent_groups": len(db.substituent_groups),
            "lipid_ion_conditions": len(rules),
            "product_ions_total": sum(len(r.product_ions) for r in rules),
            "baseModification_present": sum(1 for r in rules if r.base_modification_raw_xml is not None),
            "unknown_children_present": sum(1 for r in rules if len(r.unknown_children) > 0),
        },
        "sample_rules": [
            {
                "class_key": r.class_key,
                "subclass_key": r.subclass_key,
                "subclass_name": r.subclass_name,
                "base_structure_type": r.base_structure_type,
                "min_sum_c": r.min_sum_c,
                "max_sum_c": r.max_sum_c,
                "min_sum_u": r.min_sum_u,
                "max_sum_u": r.max_sum_u,
                "adducts": list(r.adduct_ion_conditions),
                "product_ions": [
                    {
                        "product_key": pi.product_key,
                        "category": pi.category,
                        "level": pi.level,
                        "charge": pi.charge,
                        "parent_key": pi.parent_key,
                        "ion_filter": pi.ion_filter,
                        "name": pi.name,
                        "sub_mod_filter": pi.sub_mod_filter,
                        "expression": pi.expression,
                    }
                    for pi in r.product_ions[: args.sample_product_ions]
                ],
            }
            for r in sampled
        ],
    }

    print(json.dumps(out, ensure_ascii=False, indent=2))
    return 0


def _cmd_match(args: argparse.Namespace) -> int:
    db = load_database_condition(args.library)

    inp = MatchInput(
        class_key=args.class_key,
        adduct=args.adduct,
    )

    matches = match_rules(db, inp)
    if args.best:
        best = pick_best(matches)
        out = None if best is None else explain_rule(best.rule)
        print(json.dumps(out, ensure_ascii=False, indent=2))
        return 0

    out = [explain_rule(m.rule) | {"reason": m.reason, "score": m.score} for m in matches]
    print(json.dumps(out, ensure_ascii=False, indent=2))
    return 0


def _parse_predict_input(payload: dict, args: argparse.Namespace | None = None) -> PredictInput:
    if not isinstance(payload, dict):
        raise ValueError("predict input must be a JSON object")

    if "input" in payload and isinstance(payload["input"], dict):
        inner = dict(payload["input"])
        if "ground_truth" in payload and "ground_truth" not in inner:
            inner["ground_truth"] = payload["ground_truth"]
        if "source_file" in payload and "source_file" not in inner:
            inner["source_file"] = payload["source_file"]
        payload = inner

    precursor_mz = float(payload["precursor_mz"])
    adduct = payload.get("adduct")
    if adduct is not None:
        adduct = str(adduct)

    # Support both ms2 and peaks (2D array [[mz, int], ...] or list of dicts)
    ms2_payload = payload.get("ms2")
    if ms2_payload is None:
        ms2_payload = payload.get("peaks", [])
    ms2: list[Ms2Peak] = []
    if ms2_payload is not None:
        if not isinstance(ms2_payload, list):
            raise ValueError("ms2/peaks must be a JSON array")
        for p in ms2_payload:
            if isinstance(p, dict):
                ms2.append(Ms2Peak(mz=float(p["mz"]), intensity=float(p.get("intensity", 0.0))))
            elif isinstance(p, (list, tuple)) and len(p) >= 2:
                ms2.append(Ms2Peak(mz=float(p[0]), intensity=float(p[1])))
            else:
                raise ValueError("each ms2 peak must be an object or [mz, intensity] pair")

    # Parse core parameters from JSON with defaults (5.0 ppm for precursor, 8.0 ppm for product)
    params_payload = payload.get("parameters", {}) if isinstance(payload.get("parameters"), dict) else {}
    precursor_tol_ppm = float(params_payload.get("precursor_tol_ppm", payload.get("precursor_tol_ppm", 5.0)))
    product_tol_ppm = float(params_payload.get("product_tol_ppm", payload.get("product_tol_ppm", 8.0)))
    product_threshold = float(params_payload.get("product_threshold", payload.get("product_threshold", 0.0)))
    top_n = int(params_payload.get("top_n", payload.get("top_n", 50)))

    # Command-line args override JSON values if explicitly provided, but preserve JSON parameters
    if args is not None:
        if "precursor_tol_ppm" not in params_payload:
            precursor_tol_ppm = float(getattr(args, "precursor_tol_ppm", precursor_tol_ppm))
        if "product_tol_ppm" not in params_payload:
            product_tol_ppm = float(getattr(args, "product_tol_ppm", product_tol_ppm))
        if "product_threshold" not in params_payload:
            product_threshold = float(getattr(args, "product_threshold", product_threshold))
        if "top_n" not in params_payload:
            top_n = int(getattr(args, "top_n", top_n))

    # Parse LC-MS chromatographic, spectrometric and experimental metadata
    rt_raw = payload.get("rt") or payload.get("TopRT") or payload.get("retention_time")
    rt = float(rt_raw) if rt_raw is not None else None

    area_raw = payload.get("area") or payload.get("Area")
    area = float(area_raw) if area_raw is not None else None

    charge_raw = payload.get("charge") or payload.get("Charge")
    charge = int(charge_raw) if charge_raw is not None else None

    prec_int_raw = (
        payload.get("precursor_intensity")
        or payload.get("TopHeight")
        or payload.get("intensity")
        or payload.get("Intensity")
    )
    precursor_intensity = float(prec_int_raw) if prec_int_raw is not None else None

    collision_energy = payload.get("collision_energy") or payload.get("CollisionEnergy")
    sn_raw = payload.get("sn") or payload.get("S/N")
    sn = float(sn_raw) if sn_raw is not None else None

    # Source file
    source_file = payload.get("source_file")
    if not source_file and args is not None and getattr(args, "input", None) and args.input != "-":
        source_file = Path(args.input).name

    # Ground truth
    ground_truth = payload.get("ground_truth")
    if not ground_truth:
        gt_cand = {}
        if "LipidGroupKey" in payload or "lipid_group_key" in payload:
            gt_cand["lipid_group_key"] = payload.get("LipidGroupKey") or payload.get("lipid_group_key")
        if "LipidID" in payload or "lipid_id" in payload:
            gt_cand["lipid_id"] = payload.get("LipidID") or payload.get("lipid_id")
        if "Grade" in payload or "original_grade" in payload:
            gt_cand["original_grade"] = payload.get("Grade") or payload.get("original_grade")
        if not gt_cand and source_file:
            m_fn = re.match(r"^(?:.+?__)?(?:\d+_\d+_start_\d+__)?(.+?)(?:_pred)?\.json$", source_file)
            if m_fn and m_fn.group(1):
                gt_cand["lipid_group_key"] = m_fn.group(1)
        if gt_cand:
            ground_truth = gt_cand

    # Gather extra unhandled input fields for full passthrough
    known_keys = {
        "precursor_mz", "adduct", "polarity", "ms2", "peaks", "parameters",
        "precursor_tol_ppm", "product_tol_ppm", "product_threshold", "top_n",
        "rt", "TopRT", "retention_time", "area", "Area", "charge", "Charge",
        "precursor_intensity", "TopHeight", "intensity", "Intensity",
        "collision_energy", "CollisionEnergy", "sn", "S/N", "source_file",
        "ground_truth", "LipidGroupKey", "lipid_group_key", "LipidID", "lipid_id",
        "Grade", "original_grade", "precursor_gate", "peak_count",
        "base_peak_mz", "base_peak_intensity",
    }
    extra_input = {k: v for k, v in payload.items() if k not in known_keys}

    return PredictInput(
        precursor_mz=precursor_mz,
        adduct=adduct,
        polarity=payload.get("polarity"),
        ms2=tuple(ms2),
        precursor_tol_ppm=precursor_tol_ppm,
        product_tol_ppm=product_tol_ppm,
        product_threshold=product_threshold,
        top_n=top_n,
        rt=rt,
        area=area,
        charge=charge,
        precursor_intensity=precursor_intensity,
        collision_energy=collision_energy,
        sn=sn,
        source_file=source_file,
        ground_truth=ground_truth,
        extra_input=extra_input,
    )


def _grade_lipidsearch(rule, ms2_score, score: float) -> str:
    """Assign LipidSearch-style A/B/C/D from matched ProductIon categories.

    Grade is deliberately independent of candidate ranking and score magnitude.
    ``score`` is used only as the existing no-identification guard.  Structural
    sites are taken from ProductKey/parentKey annotations; variables appearing
    in a fragment expression describe its mass composition and must not be
    mistaken for substituents identified by that fragment.
    """

    matched = tuple(getattr(ms2_score, "matched", ()) or ())
    if score == 0.0 or not matched:
        return "D"

    fa_chain = int(getattr(rule, "fa_chain", 0) or 0)
    required_sites = {
        str(getattr(target, "site_key", "") or "").upper()
        for target in (getattr(rule, "substituent_targets", ()) or ())
        if str(getattr(target, "site_key", "") or "").strip()
    }
    if not required_sites and fa_chain > 0:
        required_sites = {f"R{index}" for index in range(1, fa_chain + 1)}

    # Keep the established ProductKey lookup semantics.  This Grade-only
    # change intentionally does not alter duplicate ProductKey handling.
    product_by_key = {
        str(product.product_key): product
        for product in (getattr(rule, "product_ions", ()) or ())
    }

    r_site_pattern = re.compile(r"(?<![A-Za-z0-9])R(\d+)(?!\d)", re.IGNORECASE)
    fa_site_pattern = re.compile(r"(?<![A-Za-z0-9])FA(\d+)(?!\d)", re.IGNORECASE)
    sn_site_pattern = re.compile(r"(?<![A-Za-z0-9])SN(\d+)(?!\d)", re.IGNORECASE)

    def annotated_sites(product) -> set[str]:
        """Return sites explicitly named by ProductKey or its ProductIon parents."""

        sites: set[str] = set()
        key = str(getattr(product, "product_key", "") or "")
        parent_key = str(getattr(product, "parent_key", "") or "")
        visited: set[str] = set()
        annotation_keys = [key]
        while parent_key and parent_key not in visited:
            visited.add(parent_key)
            annotation_keys.append(parent_key)
            parent = product_by_key.get(parent_key)
            parent_key = str(getattr(parent, "parent_key", "") or "") if parent else ""

        for annotation in annotation_keys:
            sites.update(f"R{value}" for value in r_site_pattern.findall(annotation))
            sites.update(f"R{value}" for value in fa_site_pattern.findall(annotation))
            sites.update(f"R{value}" for value in sn_site_pattern.findall(annotation))

        sites.intersection_update(required_sites)
        return sites

    c0_peaks: set[tuple[str, float] | tuple[str, str]] = set()
    has_c01 = False
    has_c1 = False
    c01_sites: set[str] = set()
    substituent_sites: set[str] = set()

    for match in matched:
        product_key = str(getattr(match, "product_key", "") or "")
        product = product_by_key.get(product_key)
        if product is None:
            continue

        category = str(getattr(product, "category", "") or "").upper()
        if category not in {"C0", "C01", "C1", "C2"}:
            continue

        if category == "C0":
            observed_mz = getattr(match, "observed_mz", None)
            if observed_mz is None:
                c0_peaks.add(("key", product_key))
            else:
                # LipidSearch's "more than one C0" means more than one observed
                # product ion, not multiple aliases assigned to the same peak.
                c0_peaks.add(("mz", round(float(observed_mz), 8)))
            continue

        if category == "C2":
            # C2 is explicitly unable to determine structure.
            continue

        sites = annotated_sites(product)
        # With exactly one substituent, a C01/C1 ion assigned to that lipid
        # species can only refer to the sole substituent even if the ProductKey
        # omits the literal token "R1".
        if not sites and len(required_sites) == 1:
            sites = set(required_sites)

        if category == "C01":
            has_c01 = True
            c01_sites.update(sites)
            substituent_sites.update(sites)
        elif category == "C1":
            has_c1 = True
            substituent_sites.update(sites)

    has_c0 = bool(c0_peaks)
    all_c01 = bool(required_sites) and required_sites.issubset(c01_sites)
    
    # Strict LipidSearch 5.0 Manual Definition (Section 1.2.1, Pages 13-14):
    # H1: C0和C01 (或者不止一个C0) (或者所有取代基的C01)都被指认
    has_h1 = (has_c0 and has_c01) or len(c0_peaks) >= 2 or all_c01
    
    # H2: C0或C1被指认
    has_h2 = has_c0 or has_c1

    if not required_sites:
        # No-substituent lipids have no S condition to fulfil.  Their Grade is
        # determined solely by the LipidSearch head-group conditions.
        if has_h1:
            return "A"
        if has_h2:
            return "C"
        return "D"

    has_s1 = required_sites.issubset(substituent_sites)
    has_s2 = bool(substituent_sites) and not has_s1

    if has_h1 and has_s1:
        return "A"
    if (has_h2 and has_s1) or (has_h1 and has_s2):
        return "B"
    if has_h2 or has_s1:
        return "C"
    return "D"


def _cmd_predict(args: argparse.Namespace) -> int:
    """Read input, call the shared scientific API, and serialize the result."""
    try:
        from .prediction import identify_record
    except (ImportError, ValueError):
        from prediction import identify_record
    lib_path = getattr(args, "predict_library", None) or getattr(args, "library", None)
    default_xml = Path(__file__).resolve().parent / "libraryadd.xml"
    if not lib_path or not Path(lib_path).exists():
        if default_xml.exists():
            lib_path = str(default_xml)
        else:
            raise ValueError(f"--library is required; could not find default library at {default_xml}")
    db = load_database_condition(lib_path)
    mz_ranges = build_rule_mz_ranges(
        db, gate_ppm=getattr(args, "precursor_wide_tol_ppm", 15.0), fixed_slop_da=1.0,
    )
    if getattr(args, "payload", None) is not None:
        payload = args.payload
    elif args.input == "-":
        payload = json.load(sys.stdin)
    else:
        payload = json.loads(Path(args.input).read_text(encoding="utf-8"))
    out = identify_record(payload, args, db, mz_ranges)
    if getattr(args, "arbitrate", True) and out.get("results"):
        try:
            try:
                from .universal_arbitrator import arbitrate_open_candidate_list
            except (ImportError, ValueError):
                from universal_arbitrator import arbitrate_open_candidate_list

            raw_peaks = out.get("input", {}).get("peaks", [])
            spec_dict = {
                "precursor_mz": float(out.get("input", {}).get("precursor_mz") or 0.0),
                "polarity": out.get("input", {}).get("polarity"),
                "charge": out.get("input", {}).get("charge"),
                "adduct": out.get("input", {}).get("adduct"),
                "peaks": raw_peaks,
            }
            reranked, dossiers = arbitrate_open_candidate_list(out["results"], spec_dict)
            out["results"] = reranked
            if getattr(args, "debug", False):
                out["arbitration_dossiers"] = dossiers
        except Exception as _arb_err:
            import logging
            logging.getLogger(__name__).warning("Arbitration pass skipped: %s", _arb_err)

    fmt = getattr(args, "format", "json")
    writer = {"txt": _write_txt, "simple": _write_simple_results}.get(fmt, _write_json)
    writer(out, args.output)
    return 0


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="LipidExplorer")
    p.add_argument(
        "--library",
        default=str(Path("library.xml").resolve()),
        help="Path to library.xml",
    )

    sub = p.add_subparsers(dest="cmd", required=False)

    v = sub.add_parser("validate", help="Load and validate library.xml")
    v.set_defaults(func=_cmd_validate)

    d = sub.add_parser("dump", help="Dump parsed rule library fields")
    d.add_argument("--sample", type=int, default=5)
    d.add_argument("--sample-product-ions", type=int, default=10, help="Number of product ions to sample per rule (default=10)")
    d.set_defaults(func=_cmd_dump)

    m = sub.add_parser("match", help="Match rules by simple constraints")
    m.add_argument("--class-key", required=True)
    m.add_argument("--adduct", default=None)
    m.add_argument("--best", action="store_true", help="Only output best match")
    m.set_defaults(func=_cmd_match)

    pr = sub.add_parser("predict", help="Identify lipids from a simple JSON input (WIP)")
    pr.add_argument("--input",default="/data/hyxiang/software/examples/predict_inputs_1_167_noadduct/start_005__MG(18_1)+H.json", help="Path to JSON input file, or '-' to read from stdin")
    pr.add_argument("--library",dest="predict_library",default="/data/hyxiang/software/libraryadd.xml",help="Optional: path to library.xml (overrides global --library)")
    pr.add_argument("--class-key", default=None, help="Optional: filter candidates by classKey")
    pr.add_argument("--chain-mode",choices=["auto", "library"],default="auto",help="Chain enumeration mode for ${R1}/${R2}/${R3}: library=use library min/max ranges (input mode removed)",)
    pr.add_argument(
        "--format",
        choices=["json", "txt", "simple"],
        default="json",
        help="Output format: json (default), txt, or simple (lipid_type + score table).",
    )
    pr.add_argument(
        "--output",
        default=None,
        help="Output path for JSON/txt. Use '-' for stdout.",
    )
    pr.add_argument(
        "--debug",
        action="store_true",
        help="Include verbose rule and expression details in JSON output",
    )
    pr.add_argument(
        "--include-labeled",
        action="store_true",
        dest="include_labeled",
        help="Include isotope-labelled internal standard rules (d5-TG, D7LCB, etc.) in prediction. "
             "By default these are excluded to avoid false positives.",
    )
    pr.add_argument(
        "--n-workers",
        type=int,
        default=50,
        help="Number of parallel workers for prediction (default=50)",
    )
    pr.add_argument(
        "--arbitrate",
        dest="arbitrate",
        action="store_true",
        default=True,
        help="Apply evidence-grounded multi-stage physical arbitration and hierarchical degradation (default: True)",
    )
    pr.add_argument(
        "--no-arbitrate",
        dest="arbitrate",
        action="store_false",
        help="Disable arbitration pass and output raw XML rule candidates",
    )
    pr.add_argument(
        "--precursor-wide-tol-ppm",
        type=float,
        default=10.0,
        help="MS1 precursor宽限容差(ppm)。默认10.0，若设为10导致假阴性，可在此设为更高值（如20或30）。",
    )
    pr.add_argument(
        "--polarity",
        choices=["+", "pos", "positive", "-", "neg", "negative"],
        default=None,
        help="Optional: Filter adducts by polarity (+ or -) during prediction.",
    )

    # =====================================================================
    # 核心 MS 容差参数 (Four core parameters from PredictInput)
    # =====================================================================
    pr.add_argument(
        "--precursor-tol-ppm",
        type=float,
        default=5.0,
        help="MS1 precursor m/z tolerance (ppm) for candidate filtering. Default=5.0",
    )
    pr.add_argument(
        "--product-tol-ppm",
        type=float,
        default=8.0,
        help="MS2 product m/z tolerance (ppm) for peak matching. Default=8.0",
    )
    pr.add_argument(
        "--product-threshold",
        type=float,
        default=0.0,
        help="MS2 intensity threshold (0.0-1.0 normalized). Peaks below this are ignored. Default=0.0",
    )
    pr.add_argument(
        "--top-n",
        type=int,
        default=50,
        help="Number of top results to output. Default=50",
    )

    # =====================================================================
    # MS1 前体权重和范围参数
    # =====================================================================
    pr.add_argument(
        "--precursor-sigma-ppm",
        type=float,
        default=None,
        help="Gaussian weight sigma (ppm) for precursor scoring. Default=min(precursor_tol_ppm, 5.0)",
    )

    # =====================================================================
    # 结果多样性裁剪参数 (Diversity cap for top-N results)
    # =====================================================================
    pr.add_argument(
        "--max-per-class",
        type=int,
        default=5,
        help="Max candidates per lipid class in final results. Prevents one class from dominating. Default=5",
    )
    pr.add_argument(
        "--max-per-class-subclass-adduct",
        type=int,
        default=3,
        help="Max candidates per (class, subclass, adduct) combination. Default=3",
    )

    # =====================================================================
    # 同类加合物仲裁参数 (Same-class adduct arbitration)
    # =====================================================================
    pr.add_argument(
        "--adduct-gap-threshold",
        type=float,
        default=0.15,
        help="Score gap threshold (0.0-1.0) for adduct penalty. If top1_score - top2_score <= gap*top1_score, apply penalty. Default=0.15",
    )
    pr.add_argument(
        "--adduct-min-ion-diff",
        type=int,
        default=3,
        help="Min matched ion difference to trigger adduct penalty when scores are close. Default=3",
    )
    pr.add_argument(
        "--adduct-penalty",
        type=float,
        default=0.92,
        help="Penalty multiplier for adduct conflicts when top2 has significantly more matched ions. Default=0.92",
    )

    pr.add_argument(
        "--evidence-dir",
        default=None,
        help="Optional: output directory to export EvidenceSnapshot JSON for relation reranking.",
    )
    pr.add_argument(
        "--evidence-file",
        default=None,
        help="Optional: exact output path to export EvidenceSnapshot JSON.",
    )

    pr.set_defaults(func=_cmd_predict)

    return p


def main(argv: list[str] | None = None) -> int:
    _argv = list(argv) if argv is not None else sys.argv[1:]

    # If the first non-option token is not a known subcommand, prepend "predict"
    # so that users can run `python LipidExplorer/cli.py --input foo.json` without
    # explicitly typing the subcommand.
    _subcommands = {"validate", "dump", "match", "predict"}
    _first_pos = next((a for a in _argv if not a.startswith("-")), None)
    if _first_pos not in _subcommands:
        _argv = ["predict"] + _argv

    parser = build_parser()
    args = parser.parse_args(_argv)
    return int(args.func(args))


if __name__ == "__main__":
    raise SystemExit(main())
