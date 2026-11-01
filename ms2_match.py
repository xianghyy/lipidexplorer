from __future__ import annotations

import bisect
import functools
import os
import math
import re
from dataclasses import dataclass, field, replace
from typing import Iterable, Mapping, Sequence

from .formula import Formula, ion_mz_from_neutral_mass, parse_formula
from .chain_enum import enumerate_chain_compositions, fa_neutral_formula, fa_residue_formula
from .model import AdductIon, LipidIonCondition, ProductIon
from .neutral_lipid_scorer import (
    compute_neutral_lipid_path_score,
    should_apply_neutral_lipid_rules,
)
from .predict_schema import Ms2Peak
from .smiles_formula import smiles_to_formula


_PFAA_REFERENCE_ION_WEIGHTS = {
    "NL[C4H9]": 3.0,
    "R-H2O-NH3": 2.5,
    "C10H15": 2.5,
}
_PFAA_AMIDE_ION_RE = re.compile(r"C[3-7]H\d+N(?:1)?O")
_INTACT_ION_KEY = re.compile(
    r"^M(?:\+|[+-](?:H|Na|NH4|Li|K|HCOO|CH3COO|Cl|2H|2NH4|3H|4H|CH3))$",
    re.IGNORECASE,
)


def is_intact_ion_key(product_key: str, adduct_key: str | None = None) -> bool:
    """Molecular ion aliases carry precursor evidence, not structural MS2.

    An observed dehydration is a fragment for +H but the precursor itself
    for +H-H2O. No diagnostic-peak requirement is imposed on candidates.
    """
    key = str(product_key or '').split('__variant_')[0]
    if _INTACT_ION_KEY.fullmatch(key):
        return True
    return adduct_key == '+H-H2O' and key.upper() in {
        'M-H2O', 'M+H-H2O', 'M-H2O+H',
    }


def _identity_reference_weight(
    *,
    class_key: str,
    adduct_key: str | None,
    product_key: str,
    intensity: float,
    base_peak_intensity: float,
) -> float | None:
    """Return a validated identity-ion weight, or ``None`` for legacy scoring.

    The function changes only scalar aggregation of already matched ions.  It
    never evaluates a formula, searches a peak, or changes candidate recall.
    """

    key = str(product_key or "").upper()
    if class_key == "PFAA":
        compact_key = key.replace(" ", "")
        fixed = _PFAA_REFERENCE_ION_WEIGHTS.get(compact_key)
        if fixed is not None:
            return fixed
        if _PFAA_AMIDE_ION_RE.fullmatch(compact_key):
            return 2.0
        return None

    if (
        class_key == "Cer"
        and adduct_key == "+H-H2O"
        and key == "M-H2O"
        and base_peak_intensity > 0.0
        and intensity > 0.0
    ):
        # The dehydrated-precursor hypothesis places this path at (or
        # effectively at) the observed precursor.  Keep it as supporting
        # evidence, but cap its scalar contribution at 5% of the base peak.
        return min(1.0, (0.05 * base_peak_intensity) / intensity)

    return None


def _is_key_category(cat: str | None) -> bool:
    """Heuristic for 'key/diagnostic' ion categories.

    LipidSearch uses Category/Level to express importance. The exact semantics
    vary across libraries; here we implement a conservative default:

    - C0 and C01 are treated as key (class/chain diagnostic)
    - everything else is non-key by default
    """

    c = (cat or "").strip().upper()
    # Treat C0/C01 as primary key categories. Also treat C1 as a weaker
    # diagnostic category (chain-specific fragment ions) which is useful to
    # distinguish e.g. DG vs TG alkyl-acyl. The exact penalty weighting is
    # handled in _strict_total_score.
    return c in {"C0", "C01", "C1"}


def _strict_total_score(
    *,
    id_score: float,
    intensity_score: float,
    group_stats: Mapping[tuple[int, str], dict[str, float]],
) -> tuple[float, dict[str, object]]:
    """Aggregate a strict total score and provide breakdown.

    Contract:
    - Inputs are already computed at the theoretical-target level.
    - group_stats is keyed by (level, category) with fields:
        total_targets, matched_targets, intensity_fraction

    Returns:
    - total_score in [0,1] (best-effort clamp)
    - breakdown dict suitable to embed into debug details
    """

    # Base score: id_score is now the intensity coverage, representing energy explained.
    # Original logic blended coverage and intensity_score, but now they are unified.
    base = float(id_score)

    # Evidence sufficiency penalty:
    # Rules with very few theoretical ions (e.g. OAHFA with 2 ions) can reach
    # high id_score by matching just 1 ion, unfairly outranking rules with many
    # ions that match a lower fraction but more absolute ions.
    # We apply a graduated penalty when total_theoretical_ions < 7.
    # Large-scale evaluation (971 samples) showed OAHFA(ti=2) beating TG in 18
    # cases.  Strengthened table (v2) eliminates these false positives while
    # preserving all previously-correct results.
    total_all_targets = sum(
        int(v.get("total_targets", 0)) for v in group_stats.values()
    )
    # Sparse-rule penalty: graduated reduction for rules with very few theoretical ions.
    # Motivation: rules with ≤3 ions (e.g. OAHFA with 2) can hit 100% id_score with
    # a single matched peak, unfairly outranking larger rules.  We penalise strongly.
    # Rules with 4-6 ions (e.g. SPH, FA, AEA) are legitimate and should not be
    # heavily penalised — doing so creates asymmetric bias when two rules with
    # 4-ion vs 6-ion definitions compete (the 6-ion rule gets a smaller penalty,
    # even though its base id_score is lower, and incorrectly wins).
    # v3: softened penalties for 4, 5, 6-ion rules to near-zero.
    _sparse_table = {1: 0.85, 2: 0.75, 3: 0.55, 4: 0.08, 5: 0.04, 6: 0.02}
    penalty_sparse = _sparse_table.get(total_all_targets, 0.0) if total_all_targets < 7 else 0.0

    # Key-group missing penalty.
    # Treat different key categories with different importance (C0/C01 primary,
    # C1 weaker). Compute a weighted missing ratio based on per-group coverage.
    # Key insight: C0/C01 use coverage ratio (matched/total) as the miss metric,
    # but C1 uses an absolute-count metric: 1/(1+matched_targets).
    # Rationale: DG diacyl has 16 C1 targets (many adduct-specific, no ion_filter)
    # while TG alkyl-acyl has only 3 C1 targets — using coverage ratio unfairly
    # penalises DG (which has a large C1 denominator but still matches some ions)
    # relative to TG (small C1 denominator, trivially reaches cov=1.0).
    # Switching C1 to absolute-count metric 1/(1+matched) makes the penalty
    # decrease fast with the first few matches regardless of total pool size:
    #   matched=0 → miss_factor=1.0  (maximum penalty)
    #   matched=1 → miss_factor=0.5
    #   matched=2 → miss_factor=0.33
    #   matched=3 → miss_factor=0.25
    # This lets DG with matched=1 (~0.5) fairly compete against TG with cov=1.0.
    key_groups = [k for k in group_stats.keys() if _is_key_category(k[1])]
    # Define per-category weights: C0/C01 = 1.0 (primary), C1 = 0.5 (weaker)
    def _cat_weight(cat: str | None) -> float:
        c = (cat or "").strip().upper()
        if c in {"C0", "C01"}:
            return 1.0
        if c == "C1":
            return 0.5
        return 0.0

    actionable = []
    for k in key_groups:
        tot = float(group_stats[k].get("total_targets", 0.0))
        if tot > 0.0:
            actionable.append(k)

    # Compute weighted missing fraction.
    # C0/C01: miss_factor = 1 - coverage  (ratio-based, fair when pool sizes are similar)
    # C1:     miss_factor = 1/(1+matched) (absolute-count-based, pool-size-invariant)
    weighted_missing = 0.0
    total_weight = 0.0
    missing_key = []
    for k in actionable:
        tot = float(group_stats[k].get("total_targets", 0.0))
        matched = float(group_stats[k].get("matched_targets", 0.0))
        cat = k[1]
        c = (cat or "").strip().upper()
        w = _cat_weight(cat)
        if w <= 0.0:
            continue
        if c == "C1":
            # Pool-size-invariant: penalise absence of any C1 hit, but don't
            # penalise based on how many C1 targets the rule happens to define.
            miss_factor = 1.0 / (1.0 + matched)
        else:
            cov = (matched / tot) if tot > 0 else 0.0
            miss_factor = 1.0 - min(max(cov, 0.0), 1.0)
        weighted_missing += w * miss_factor
        total_weight += w
        # record groups with zero coverage for debugging
        if matched <= 0.0:
            missing_key.append(k)

    miss_ratio = (weighted_missing / total_weight) if total_weight > 0.0 else 0.0
    penalty_key = 0.60 * miss_ratio

    # Extra: if level-2 ions exist in the rule but none matched, apply a smaller penalty.
    lvl2_groups = [k for k in group_stats.keys() if int(k[0]) == 2 and group_stats[k].get("total_targets", 0.0) > 0]
    lvl2_any_matched = any(group_stats[k].get("matched_targets", 0.0) > 0 for k in lvl2_groups)
    penalty_lvl2 = 0.15 if (lvl2_groups and not lvl2_any_matched) else 0.0

    # Low-coverage large-rule penalty ("dilute matching"):
    # A rule with many theoretical ions (e.g. PC with 88, TG with 93) can match
    # many peaks by chance alone (since it casts a wider net in m/z space).
    # When coverage is low, such matches are likely coincidental.
    # This penalty prevents large rules from systematically outranking small
    # but genuinely diagnostic rules (e.g. PA with 11 ions, BisMePA with 18).
    # Threshold lowered from 15 → 10 so that medium-size rules (e.g. PEt diacyl+Na
    # with 12 ions) are also penalised when their coverage is low (e.g. 2/12 = 16.7%).
    total_matched_targets = sum(
        float(v.get("matched_targets", 0.0)) for v in group_stats.values()
    )
    if total_all_targets >= 10:
        cov_ratio = total_matched_targets / total_all_targets
        if cov_ratio < 0.20:
            # Strong penalty for very low coverage (<20%) on large rules:
            # Scale: cov=0% → penalty=1.00, cov=10% → 0.50, cov=20% → 0.0
            # Coefficient raised from 0.70 → 1.00 so that a rule with 12 ions
            # and only 2 matched (cov=16.7%) gets penalty=0.167, which is enough
            # to prevent coincidental matches from outranking genuine small rules.
            penalty_dilute = 1.00 * (1.0 - cov_ratio / 0.20)
        else:
            penalty_dilute = 0.0
    else:
        penalty_dilute = 0.0

    total = base * (1.0 - penalty_key) * (1.0 - penalty_lvl2) * (1.0 - penalty_sparse) * (1.0 - penalty_dilute)
    if total < 0.0:
        total = 0.0
    if total > 1.0:
        total = 1.0

    breakdown: dict[str, object] = {
        "base": base,
        "penalty_key_missing_ratio": miss_ratio,
        "penalty_key": penalty_key,
        "penalty_level2": penalty_lvl2,
        "penalty_sparse": penalty_sparse,
        "penalty_dilute": penalty_dilute,
        "missing_key_groups": [f"L{lv}:{cat}" for (lv, cat) in missing_key],
        "groups": {
            f"L{lv}:{cat}": {
                "total_targets": int(group_stats[(lv, cat)].get("total_targets", 0.0)),
                "matched_targets": int(group_stats[(lv, cat)].get("matched_targets", 0.0)),
                "coverage": float(group_stats[(lv, cat)].get("coverage", 0.0)),
                "intensity_fraction": float(group_stats[(lv, cat)].get("intensity_fraction", 0.0)),
            }
            for (lv, cat) in sorted(group_stats.keys(), key=lambda x: (int(x[0]), str(x[1])))
        },
    }
    return float(total), breakdown


class ChainMode:
    AUTO = "auto"
    INPUT = "input"
    LIBRARY = "library"


def _max_total_unsaturation_upper_bound(
    *,
    n_chains: int,
    sum_c: int,
    min_c_per_chain: int = 2,
    max_db_by_c: dict[int, int] | None = None,
) -> int:
    """A fast *safe* upper bound for total unsaturation (sum_u) across n chains.

    This is used as a pruning heuristic for chain_mode=library (sc,su) scanning.
    It must never under-estimate the real maximum achievable sum_u; otherwise it
    could incorrectly prune valid candidates.

    Strategy (very conservative):
    - Allocate min_c_per_chain to (n_chains-1) chains.
    - Put all remaining carbons into the last chain.
    - Sum per-chain u upper bounds.

    Per-chain u upper bound:
    - If max_db_by_c provides a limit for this carbon count, use it.
    - Otherwise use a broad chemistry feasibility bound from our residue check:
        2*c - 1 - 2*u >= 0  =>  u <= c-1
      This is intentionally loose and therefore safe.
    """

    if n_chains <= 0:
        return 0
    if sum_c < n_chains * min_c_per_chain:
        return 0

    def u_cap(c: int) -> int:
        cap_default = max(0, c - 1)
        if max_db_by_c is not None and c in max_db_by_c:
            return max(0, min(int(max_db_by_c[c]), cap_default))
        return cap_default

    c_small = min_c_per_chain
    c_big = sum_c - (n_chains - 1) * min_c_per_chain
    return (n_chains - 1) * u_cap(c_small) + u_cap(c_big)


def _var_formula_for_expression(expr: str, var_name: str, c: int, u: int) -> str:
    """Pick a formula representation for ${Rk} based on local expression context.

    Pragmatic heuristic (v1):
    - If expression contains the bare token `${Rk}` and it is NOT immediately followed by
      an alphabetic character (e.g. `${R1}O`), treat it as neutral fatty acid (contains O2).
    - Otherwise treat it as acyl residue (no O), and let the expression add hetero atoms.
    """

    s = expr or ""
    # If variable is concatenated with explicit element(s), prefer residue form.
    if re.search(r"\$\{" + re.escape(var_name) + r"\}(Cl|Br|[CHNOPSFDIK])", s):
        return fa_residue_formula(c, u)
    if re.search(r"(Cl|Br|[CHNOPSFDIK])\$\{" + re.escape(var_name) + r"\}", s):
        return fa_residue_formula(c, u)

    # Otherwise, treat bare ${Rk} as neutral FA.
    pat = re.compile(r"\$\{" + re.escape(var_name) + r"\}(?![A-Za-z])")
    if pat.search(s):
        return fa_neutral_formula(c, u)
    # Note: for some small/odd (c,u) combinations the residue form can be invalid
    # (e.g. negative H). We intentionally let that propagate as ValueError so the
    # caller can skip this chain candidate instead of crashing the whole scoring.
    return fa_residue_formula(c, u)


_fm_pat = re.compile(r"\$FM\{([^}]*)\}")


@dataclass(frozen=True)
class ExprContext:
    """Context for evaluating productIon expressions.

    - adduct_ion: provides $AI exact mass when referenced.
    - variables: resolved placeholders like R1/R2/R3 -> formula string.
      (Phase 1: may be empty; Phase 2 will populate via chain enumeration.)
    - parent_mz_by_key: cache for parentKey resolution; stores *neutral mass*.
    """

    adduct_ion: AdductIon | None = None
    variables: Mapping[str, str] | None = None
    parent_mass_by_key: dict[str, float] | None = None

    # Optional: original substituent subKey bindings (e.g. R1 -> '18:1'),
    # used to evaluate modification keyFilter for subModFilter-triggered ions.
    variables_sub_key: Mapping[str, str] | None = None

    # Optional: original substituent SMILES bindings (e.g. R1 -> 'CCCC...'),
    # used to apply IGNORE modifications on demand for productIon with subModFilter.
    variables_smiles: Mapping[str, str] | None = None

    # Optional exact standalone masses for R1/R2/... .  Candidate enumeration
    # already knows these values, so expression evaluation need not parse the
    # same substituent SMILES thousands of times.
    variables_mass: Mapping[str, float] | None = None

    # Per-rule scope for the validated reference-expression delta cache.  None
    # disables it (used for rules with structural modification variants).
    expression_cache_scope: int | None = None

    # Optional: rule-level substituent targets, used to locate per-site modifications.
    # Passed from score_rule_by_ms2 to avoid making ProductIon carry site/mod info.
    substituent_targets_by_site: Mapping[str, object] | None = None

    # Full selected precursor plus its adduct. Fixed diagnostic ions can be
    # possible for one member of a mixed group and impossible for another.
    source_atoms: Mapping[str, int] | None = None


_exact_subkey_pat = re.compile(r"^(?:O-|P-|[dmt])?(\d+):(\d+)$")


def _subkey_carbon_unsaturation(sub_key: str) -> tuple[int, int] | None:
    """Parse exact structural chain keys without accepting modified suffixes."""

    match = _exact_subkey_pat.match((sub_key or "").strip())
    if match is None:
        return None
    return int(match.group(1)), int(match.group(2))


def _has_complete_smiles_bindings(
    needed: Sequence[str], variables_smiles: Mapping[str, str] | None
) -> bool:
    return bool(variables_smiles) and all(bool(variables_smiles.get(site)) for site in needed)


@functools.lru_cache(maxsize=8192)
def _expression_variable_coefficients(expression: str) -> tuple[tuple[str, int], ...]:
    """Return the top-level arithmetic coefficient of each ``${Rk}`` token."""

    coefficients: dict[str, int] = {}
    sign = 1
    bracket_depth = 0
    brace_depth = 0
    i = 0
    text = expression or ""
    while i < len(text):
        if text.startswith("$FM{", i):
            brace_depth += 1
            i += 4
            continue
        char = text[i]
        if brace_depth:
            if char == "}":
                brace_depth -= 1
            i += 1
            continue
        if char == "[":
            bracket_depth += 1
            i += 1
            continue
        if char == "]":
            bracket_depth = max(0, bracket_depth - 1)
            i += 1
            continue
        if bracket_depth == 0 and char in "+-":
            sign = 1 if char == "+" else -1
            i += 1
            continue
        if text.startswith("${R", i):
            end = text.find("}", i + 3)
            if end >= 0:
                name = text[i + 2 : end]
                if name[1:].isdigit():
                    coefficients[name] = coefficients.get(name, 0) + sign
                i = end + 1
                continue
        i += 1

    return tuple(
        sorted(
            ((name, coefficient) for name, coefficient in coefficients.items() if coefficient),
            key=lambda item: int(item[0][1:]),
        )
    )


class _TokKind:
    PLUS = "+"
    MINUS = "-"
    STAR = "*"
    SLASH = "/"
    LPAREN = "("
    RPAREN = ")"
    FM = "FM"  # $FM{...}
    AI = "AI"  # $AI
    VAR = "VAR"  # ${R1} etc
    NL = "NL"  # NL[...]
    TEXT = "TEXT"  # unsupported chunk
    EOF = "EOF"


@dataclass(frozen=True)
class _Token:
    kind: str
    value: str


@functools.lru_cache(maxsize=8192)
def _tokenize(expr: str) -> tuple[_Token, ...]:
    t = (expr or "").strip()
    if not t:
        return (_Token(_TokKind.EOF, ""),)

    # Pre-rewrite common LipidSearch concatenation patterns.
    #
    # The library.xml expressions combine SMILES-like fragments with $FM/$AI/$VAR tokens,
    # using implicit string concatenation (no operator between them).
    # Examples that must be handled:
    #   `${R1}O + $AI`               -> VAR(R1) + FM(O1) + AI
    #   `O${R2} + $AI`               -> FM(O1) + VAR(R2) + AI
    #   `${R1}OCC(CO)O + $FM{H-2 O-1} + $AI`  -> VAR(R1) + SMILES(OCC(CO)O) + FM{H-2 O-1} + AI
    #   `${R1}OCC(CO)O${R2} + $FM{H-1 O-1}`   -> VAR(R1) + SMILES(OCC(CO)O) + VAR(R2) + FM{H-1 O-1}
    #
    # Strategy: rewrite by splitting on ${Rk} placeholders first, then handle
    # leading/trailing SMILES fragments around each placeholder as SMILES(x) tokens.
    def _rewrite_concat(s: str) -> str:
        # We identify segments separated by $VAR / $FM / $AI / $NL tokens.
        # Any bare text segment (non-operator) between/around these is a SMILES fragment.
        #
        # Step 1: Split s into a list of raw items: [text_or_op, $VAR, text_or_op, ...]
        # using a regex that recognizes the known tokens.
        # Step 2: For each text_or_op chunk, decide if it's an operator (+-*/()[] etc.)
        # or a SMILES fragment.  SMILES fragments get rewritten to $FM{formula}.

        # Known operator characters (these are preserved as-is).
        _OP_CHARS = set("+-*/()[] \t")

        # Split into segments: recognized special tokens vs bare text.
        # Pattern: $FM{...} | $AI | ${Rk} | NL[ ... ] (outer) | operator chars | non-op chunks
        _seg_pat = re.compile(
            r"(\$FM\{[^}]*\}|\$AI|\$\{R[123]\}|NL\[)"
        )
        parts = _seg_pat.split(s)

        result_parts: list[str] = []
        for part in parts:
            if not part:
                continue
            # If it's a recognized special token, keep it unchanged.
            if _seg_pat.fullmatch(part) or part.startswith("NL["):
                result_parts.append(part)
                continue
            # Otherwise, scan for SMILES fragments (non-operator sub-segments).
            # We tokenize this sub-string manually.
            i = 0
            n = len(part)
            pending_smiles = ""
            while i < n:
                ch = part[i]
                if ch in " \t":
                    # Flush pending SMILES, then emit whitespace.
                    if pending_smiles:
                        result_parts.append(_smiles_to_fm_token(pending_smiles))
                        pending_smiles = ""
                    result_parts.append(ch)
                    i += 1
                elif ch in "+-*/[]":
                    if pending_smiles:
                        result_parts.append(_smiles_to_fm_token(pending_smiles))
                        pending_smiles = ""
                    result_parts.append(ch)
                    i += 1
                elif ch == "(":
                    # Parentheses are part of SMILES (ring closures, branches).
                    pending_smiles += ch
                    i += 1
                elif ch == ")":
                    pending_smiles += ch
                    i += 1
                else:
                    pending_smiles += ch
                    i += 1
            if pending_smiles:
                result_parts.append(_smiles_to_fm_token(pending_smiles))

        return "".join(result_parts)

    def _smiles_to_fm_token(smiles: str) -> str:
        """Convert a bare SMILES fragment to a $FM{formula} token.

        Handles:
        - Single element symbols: "O" -> "$FM{O1}", "N" -> "$FM{N1}"
        - SMILES strings with lowercase/parens: "OCC(CO)O" -> "$FM{C3 H8 O3}"
        - Formula-like strings: passed through for main tokenizer
        """
        s = smiles.strip()
        if not s:
            return ""
        # Single uppercase element symbol (possibly followed by a digit).
        # E.g. "O", "N", "C2" etc.
        _elem_only = re.match(r"^([A-Z][a-z]?)(\d*)$", s)
        if _elem_only:
            el = _elem_only.group(1)
            cnt = int(_elem_only.group(2)) if _elem_only.group(2) else 1
            return f"$FM{{{el}{cnt}}}"
        # If it contains SMILES characters (lowercase, '=', '#', rings/branches),
        # convert via smiles_to_formula.
        has_smiles_chars = any(c in s for c in "abcdefghijklmnopqrstuvwxyz=#%@")
        if has_smiles_chars or ("(" in s and ")" in s):
            try:
                f = smiles_to_formula(s)
                parts = " ".join(f"{el}{n}" for el, n in sorted(f.atoms.items()) if int(n) != 0)
                if parts:
                    return f"$FM{{{parts}}}"
            except Exception:
                pass
        return s

    t = _rewrite_concat(t)

    out: list[_Token] = []
    i = 0
    n = len(t)
    while i < n:
        ch = t[i]
        if ch.isspace():
            i += 1
            continue
        if ch in "+-*/()[]":
            out.append(_Token(ch, ch))
            i += 1
            continue

        # $FM{...}
        if t.startswith("$FM{", i):
            j = t.find("}", i + 4)
            if j == -1:
                out.append(_Token(_TokKind.TEXT, t[i:]))
                break
            out.append(_Token(_TokKind.FM, t[i + 4 : j].strip()))
            i = j + 1
            continue

        # $AI
        if t.startswith("$AI", i):
            # Ensure token boundary.
            j = i + 3
            if j == n or not (t[j].isalnum() or t[j] == "_"):
                out.append(_Token(_TokKind.AI, "AI"))
                i = j
                continue

        # ${R1} / ${R2} / ${R3}
        if t.startswith("${", i):
            j = t.find("}", i + 2)
            if j == -1:
                out.append(_Token(_TokKind.TEXT, t[i:]))
                break
            name = t[i + 2 : j].strip()
            out.append(_Token(_TokKind.VAR, name))
            i = j + 1
            continue

        # NL[...]
        if t.startswith("NL[", i):
            # token itself; parsing inner content handled by parser; keep marker.
            out.append(_Token(_TokKind.NL, "NL"))
            # Consume 'NL[' as two tokens: NL then '['.
            i += 2
            out.append(_Token("[", "["))
            i += 1
            continue

        # Unsupported chunks (e.g. residual SMILES fragments). Consume until whitespace/op.
        j = i
        while j < n and (not t[j].isspace()) and t[j] not in "+-*/()":
            # Stop before $FM/${/NL[ to allow later recognition.
            if t.startswith("$FM{", j) or t.startswith("$AI", j) or t.startswith("${", j) or t.startswith("NL[", j):
                break
            j += 1
        if j == i:
            # Fallback one char.
            out.append(_Token(_TokKind.TEXT, ch))
            i += 1
        else:
            out.append(_Token(_TokKind.TEXT, t[i:j]))
            i = j

    out.append(_Token(_TokKind.EOF, ""))

    # Post-process: insert '+' between adjacent value tokens (FM, VAR, AI) that lack
    # an explicit operator. This handles implicit concatenation in expressions like:
    #   VAR(R1) FM(C3H8O3) VAR(R2) FM(H-1 O-1)
    # which should be parsed as: VAR + FM + VAR + FM
    _VALUE_KINDS = {_TokKind.FM, _TokKind.AI, _TokKind.VAR}
    _CLOSE_KINDS = {_TokKind.RPAREN}
    _OPEN_KINDS = {_TokKind.LPAREN}
    final: list[_Token] = []
    for idx, tok in enumerate(out):
        if final:
            prev = final[-1]
            # Insert '+' if: previous is a value or ')' AND current is a value or '('
            if (prev.kind in _VALUE_KINDS or prev.kind in _CLOSE_KINDS) and \
               (tok.kind in _VALUE_KINDS or tok.kind in _OPEN_KINDS):
                final.append(_Token(_TokKind.PLUS, "+"))
        final.append(tok)
    return tuple(final)


class _ParseError(Exception):
    pass


class _Parser:
    def __init__(self, tokens: Sequence[_Token]):
        self._toks = tokens
        self._i = 0

    def _cur(self) -> _Token:
        return self._toks[self._i]

    def _eat(self, kind: str) -> _Token:
        tok = self._cur()
        if tok.kind != kind:
            raise _ParseError(f"expected {kind} got {tok.kind}")
        self._i += 1
        return tok

    def parse(self) -> "_Ast":
        node = self._expr()
        if self._cur().kind != _TokKind.EOF:
            raise _ParseError("trailing tokens")
        return node

    # expr := term (('+'|'-') term)*
    def _expr(self) -> "_Ast":
        node = self._term()
        while self._cur().kind in (_TokKind.PLUS, _TokKind.MINUS):
            op = self._cur().kind
            self._i += 1
            rhs = self._term()
            node = _Ast(op=op, args=(node, rhs))
        return node

    # term := factor (('*'|'/') factor)*
    def _term(self) -> "_Ast":
        node = self._factor()
        while self._cur().kind in (_TokKind.STAR, _TokKind.SLASH):
            op = self._cur().kind
            self._i += 1
            rhs = self._factor()
            node = _Ast(op=op, args=(node, rhs))
        return node

    # factor := ('+'|'-') factor | primary
    def _factor(self) -> "_Ast":
        if self._cur().kind in (_TokKind.PLUS, _TokKind.MINUS):
            op = self._cur().kind
            self._i += 1
            node = self._factor()
            return _Ast(op="u" + op, args=(node,))
        return self._primary()

    # primary := FM | AI | VAR | NL '[' expr ']' | '(' expr ')'
    def _primary(self) -> "_Ast":
        tok = self._cur()
        if tok.kind == _TokKind.FM:
            self._i += 1
            return _Ast(op="FM", value=tok.value)
        if tok.kind == _TokKind.AI:
            self._i += 1
            return _Ast(op="AI")
        if tok.kind == _TokKind.VAR:
            self._i += 1
            return _Ast(op="VAR", value=tok.value)
        if tok.kind == _TokKind.NL:
            self._i += 1
            self._eat("[")
            inner = self._expr()
            self._eat("]")
            return _Ast(op="NL", args=(inner,))
        if tok.kind == _TokKind.LPAREN:
            self._i += 1
            inner = self._expr()
            self._eat(_TokKind.RPAREN)
            return inner

        raise _ParseError(f"unsupported token: {tok.kind}:{tok.value}")


@dataclass(frozen=True)
class _Ast:
    op: str
    args: tuple["_Ast", ...] = ()
    value: str | None = None


def _eval_ast_to_neutral_mass(ast: _Ast, ctx: ExprContext) -> float:
    """Evaluate AST to a neutral exact mass.

    v1 behavior:
    - FM/AI/VAR are treated as exact-mass fragments (neutral)
    - NL[x] returns the mass of x (the neutral loss fragment). The *application* of
      neutral loss (parent - NL) is handled by parentKey logic in the next step.
      (This keeps semantics but avoids guessing parent context here.)
    - '*' and '/' are supported only for multiplying/dividing by a plain number token
      is NOT supported yet, so these ops will raise.
    """

    if ast.op == "FM":
        return parse_formula(ast.value or "").exact_mass()
    if ast.op == "AI":
        if ctx.adduct_ion is None or not (ctx.adduct_ion.formula or "").strip():
            raise ValueError("$AI requested but adduct_ion missing")
        return parse_formula(ctx.adduct_ion.formula).exact_mass()
    if ast.op == "VAR":
        name = (ast.value or "").strip()
        # Priority 1: reuse the exact mass supplied by candidate enumeration.
        if ctx.variables_mass:
            exact_mass = ctx.variables_mass.get(name)
            if exact_mass is not None:
                return float(exact_mass)
        # Priority 2: Use the actual substituent SMILES mass (more accurate than residue formula).
        # The SMILES (e.g. rightStructure "CCCCCCCCCCCCCC(=O)") carries the full implicit-H count,
        # whereas the residue formula "C14 H27 O1" uses a heuristic that may be off by 1 H.
        if ctx.variables_smiles:
            smi = ctx.variables_smiles.get(name)
            if smi:
                try:
                    return smiles_to_formula(smi).to_formula().exact_mass()
                except Exception:
                    pass
        # Priority 3: residue formula string stored in variables.
        val = (ctx.variables or {}).get(name)
        if not val:
            raise ValueError(f"variable not resolved: {name}")
        return parse_formula(val).exact_mass()
    if ast.op == "NL":
        return _eval_ast_to_neutral_mass(ast.args[0], ctx)

    if ast.op in ("+", "-", "*", "/"):
        a = _eval_ast_to_neutral_mass(ast.args[0], ctx)
        b = _eval_ast_to_neutral_mass(ast.args[1], ctx)
        if ast.op == "+":
            return a + b
        if ast.op == "-":
            return a - b
        # For now, we don't support numeric literals, so * and / are not meaningful.
        raise ValueError("'*' and '/' are not supported without numeric literals")

    if ast.op in ("u+", "u-"):
        a = _eval_ast_to_neutral_mass(ast.args[0], ctx)
        return a if ast.op == "u+" else -a

    raise ValueError(f"unsupported ast op: {ast.op}")


@dataclass(frozen=True)
class MatchedIon:
    product_key: str
    expression: str
    charge: int
    theoretical_mz: float
    observed_mz: float
    ppm_error: float
    intensity: float
    # Exact target identity; appended for compatibility with existing callers.
    product_local_index: int | None = None
    target_ordinal: int | None = None
    peak_index: int | None = None


@dataclass(frozen=True)
class RuleMs2Score:
    rule: LipidIonCondition
    matched_ions: int
    total_theoretical_ions: int
    id_score: float
    intensity_fraction: float = 0.0
    intensity_score: float = 0.0
    # Strict aggregated score (v2): integrates (level, category) group coverage and
    # applies penalties for missing key groups.
    total_score: float = 0.0
    # Candidate composition resolved during precursor enumeration.
    # Useful for class->subclass tie-breaking in downstream ranking.
    candidate_sum_c: int | None = None
    candidate_sum_u: int | None = None
    variables_sub_key: Mapping[str, str] | None = None
    variables_modifications: Mapping[str, tuple[str, ...]] | None = None
    candidate_smiles: str | None = None
    isotope_labels: Mapping[str, int] | None = None
    # Debug-friendly breakdown of strict scoring.
    strict_scoring: Mapping[str, object] | None = None
    matched: tuple[MatchedIon, ...] = ()
    # Total-composition-only candidates carry exact precursor composition but
    # no resolved positional chains.  They are retained for recall/family
    # evidence and must not silently compete as ordinary chain candidates.
    composition_only: bool = False
    # Internal-only lazy materialisation payload used by the batch scorer.
    # It is deliberately excluded from equality/repr: public/final results are
    # materialised with the original scalar scorer before serialisation.
    deferred_materialization: object | None = field(
        default=None,
        repr=False,
        compare=False,
    )
    _evidence_context: object | None = field(
        default=None,
        repr=False,
        compare=False,
    )



def _unique_observed_peak_count(matched: Iterable[MatchedIon]) -> int:
    """Count experimental peaks, not ProductIon aliases.

    Several library keys (most visibly ``*_lv3`` neutral-loss aliases) can
    resolve to the same experimental peak.  They remain in ``matched`` for
    explanation/debugging, but must contribute only one matched-ion count.
    """

    return len({round(float(item.observed_mz), 9) for item in matched})


def ppm_error(obs_mz: float, theo_mz: float) -> float:
    return (obs_mz - theo_mz) / theo_mz * 1e6


def precursor_ppm_error(obs_precursor_mz: float, theo_precursor_mz: float) -> float:
    """Alias of ppm_error for clarity in precursor gating."""

    return ppm_error(obs_precursor_mz, theo_precursor_mz)


def theoretical_precursor_mz(
    rule: LipidIonCondition,
    *,
    adduct_ion: AdductIon,
    variables: Mapping[str, str] | None = None,
) -> float | None:
    """Best-effort theoretical precursor m/z for a (rule, adduct, variables).

    Library.xml doesn't provide an explicit "precursor" expression per rule.
    Practically, many rules include product ions that correspond to the molecular ion
    (or very close to it), and LipidSearch-style workflows also use MS1 gating.

     Strategy (v2, strict-leaning but lightweight):
     1) If rule.base_structure is a SMILES-like string, try to estimate precursor neutral mass
         from it by substituting ${R1..R3} with representative chain SMILES and counting atoms.
         This enables MS1 precursor gating without a heavy cheminformatics dependency.
     2) Fallback to v1 heuristic only when (1) is not applicable.

     Returns None if unable to estimate.
    """

    if adduct_ion is None:
        return None

    # 1) baseStructure-based precursor estimate
    base = (rule.base_structure or "").strip() if rule.base_structure else ""
    if base:
        # Only attempt for SMILES-like base strings.
        # (We don't have the explicit 'type' here; loader stores base_structure_type,
        # but keeping this check simple and resilient.)
        if any(x in base for x in ("C", "N", "O", "P", "S", "[", ")", "=")):
            # Substitute chain variables with a representative SMILES fragment.
            # We do not yet enumerate all chains here; we just need a stable precursor mass
            # estimate for gating.
            #
            # Mapping rule: use saturated alkyl chain of length 18 as a neutral placeholder.
            # This avoids empty strings that would under-estimate precursor mass.
            chain_smiles = {
                "R1": "CCCCCCCCCCCCCCCCCC",  # C18
                "R2": "CCCCCCCCCCCCCCCCCC",
                "R3": "CCCCCCCCCCCCCCCCCC",
            }
            rep = base
            for k, v in chain_smiles.items():
                rep = rep.replace(f"${{{k}}}", v)
            # Some bases use concatenation like ${R1}O${R2}; keep as-is.
            try:
                f = smiles_to_formula(rep)
                if f.atoms:
                    # Convert element counts to exact mass (reuse Formula parser by building tokens).
                    base_mass = parse_formula(" ".join(f"{el}{n}" for el, n in f.atoms.items())).exact_mass()
                    ai_mass = parse_formula(adduct_ion.formula).exact_mass()
                    # ion_mz_from_neutral_mass expects the *ion* neutral mass (including adduct) and charge.
                    return ion_mz_from_neutral_mass(base_mass + ai_mass, adduct_ion.charge)
            except Exception:
                # Any parse failure falls back to product-ion heuristic.
                pass

    # 2) Fallback to product-ion heuristic (v1)
    ctx = ExprContext(adduct_ion=adduct_ion, variables=variables, parent_mass_by_key={})
    best: float | None = None
    for pi in rule.product_ions:
        mzs = _theoretical_mz_from_product_ion(pi, ctx)
        if not mzs:
            continue
        m = max(mzs)
        if best is None or m > best:
            best = m
    return best


def _extract_fm_fragments(expression: str) -> list[str]:
    """Extract all $FM{...} fragments from an expression.

    We intentionally only support $FM fragments for the first iteration.
    An expression may include multiple $FM blocks.
    """

    return [m.group(1).strip() for m in _fm_pat.finditer(expression or "")]


def _preprocess_smiles_expression(expr: str, ctx: ExprContext) -> str:
    """Pre-process a product ion expression by substituting SMILES variables and
    converting SMILES template regions into $FM{formula} tokens.

    The library.xml expressions mix SMILES templates with $FM/$AI tokens.
    For example: `${R1}OCC(CO)O${R2} + $FM{H-1 O-1}`

    Strategy:
    1. Find all continuous SMILES-containing segments (those with SMILES chars after
       VAR substitution or pure SMILES like `OCC(CO)O`).
    2. If variables_smiles is available, substitute the ${Rk} with the actual SMILES
       and compute the SMILES formula as a $FM{...} token.
    3. If no SMILES is available (or segment contains only formula-like content),
       keep as-is for the regular tokenizer.
    """
    if not expr:
        return expr

    variables_smiles = ctx.variables_smiles or {}
    if not variables_smiles:
        return expr  # No substitution possible; keep original.

    # We process the expression by splitting on operator tokens (+, -, spaces)
    # while recognizing $FM{...}, $AI, and ${Rk} as unit tokens.
    # We accumulate adjacent SMILES-like sub-parts into a combined SMILES string.
    #
    # Tokenize at the expression level: split by +/- operators that are NOT inside
    # $FM{...} braces.
    result_parts: list[str] = []
    pending_smiles_parts: list[str] = []  # SMILES sub-strings to combine
    pending_signs: list[int] = []  # +1 or -1 for each part
    current_sign = +1  # sign for next operand

    i = 0
    n = len(expr)

    def _flush_pending():
        """Flush accumulated SMILES parts as a $FM{formula} token."""
        if not pending_smiles_parts:
            return
        combined = "".join(pending_smiles_parts)
        try:
            f = smiles_to_formula(combined)
            mass = f.to_formula().exact_mass()
            # Apply signs
            for sign in pending_signs[1:]:  # first part already sets the base
                pass  # all parts are concatenated SMILES, signs don't apply within SMILES
            formula_str = " ".join(f"{el}{n}" for el, n in sorted(f.atoms.items()) if int(n) != 0)
            if pending_signs[0] == -1:
                result_parts.append(f"- $FM{{{formula_str}}}")
            else:
                result_parts.append(f"$FM{{{formula_str}}}")
        except Exception:
            # Can't parse as SMILES; use individual parts
            for j, part in enumerate(pending_smiles_parts):
                sign = pending_signs[j] if j < len(pending_signs) else +1
                result_parts.append(("- " if sign == -1 else "+ ") + part if result_parts or j > 0 else part)
        pending_smiles_parts.clear()
        pending_signs.clear()

    _smiles_chars = set("abcdefghijklmnopqrstuvwxyz=#%@()[]/\\")

    def _is_smiles_fragment(s: str) -> bool:
        """Check if string looks like a SMILES fragment (not a formula or operator)."""
        s = s.strip()
        if not s:
            return False
        # Has lowercase (organic subset), ring closures, branches
        if any(c in _smiles_chars for c in s):
            return True
        # Or: starts with capital letter that is SMILES (not just a formula element without number)
        # Single element symbols like "O", "N", "C" are ambiguous; treat as SMILES
        if re.match(r"^[A-Z][a-z]?$", s):
            return True
        # Ether/alkyl substituents can be pure carbon chains (for example
        # ``CCCC...``).  They are valid SMILES, but unlike ordinary SMILES
        # they contain no lowercase atom, branch, ring, or bond marker.  If
        # they are not recognised here, the expression falls back to the
        # legacy FM-only parser and produces an incomplete fragment mass.
        if re.fullmatch(r"(?:[ONSP])?C+(?:[=#/\\]C+)*(?:[ONSP])?", s):
            return True
        return False

    # Simpler approach: find all ${Rk} sites and the SMILES context around them
    # by substituting all ${Rk} with their SMILES values, then looking for contiguous
    # SMILES segments separated by explicit $FM/$AI/+/- operators.

    # Step 1: Replace all ${Rk} with their SMILES values inline
    subst = expr
    for k, smi in variables_smiles.items():
        subst = subst.replace(f"${{{k}}}", smi)

    # Step 2: Re-scan the substituted expression and identify SMILES regions
    # vs formula/operator regions. SMILES regions get converted to $FM{...}.
    # We split on explicit +/- operators (outside $FM{...} braces).

    out_parts: list[str] = []
    # Split on +/- while respecting $FM{...} and SMILES bracket [...] nesting.
    # CRITICAL: SMILES like [O-] and [N+] contain +/- inside brackets that are
    # charge annotations, NOT arithmetic operators. We must skip these.
    i = 0
    depth_smiles_bracket = 0  # inside SMILES [...] (e.g. [O-], [N+])
    chunk_start = 0
    chunks: list[tuple[str, int]] = []  # (text, sign) where sign is +1/-1 for the chunk
    running_sign = 1

    while i < len(subst):
        c = subst[i]
        # Skip $FM{...} entirely
        if subst[i:i+4] == "$FM{":
            j = subst.find("}", i + 4)
            if j >= 0:
                i = j + 1
                continue
        # Track SMILES bracket depth: [ opens, ] closes
        if c == "[":
            depth_smiles_bracket += 1
            i += 1
            continue
        if c == "]":
            depth_smiles_bracket = max(0, depth_smiles_bracket - 1)
            i += 1
            continue
        # Only treat +/- as operators when NOT inside a SMILES bracket
        if c in "+-" and depth_smiles_bracket == 0:
            chunk_text = subst[chunk_start:i].strip()
            if chunk_text:
                chunks.append((chunk_text, running_sign))
            running_sign = +1 if c == "+" else -1
            chunk_start = i + 1
        i += 1
    tail = subst[chunk_start:].strip()
    if tail:
        chunks.append((tail, running_sign))

    # Step 3: For each chunk, determine if it's a SMILES fragment or a $FM/$AI token.
    for chunk_text, sign in chunks:
        sign_str = "" if not out_parts and sign == 1 else ("- " if sign == -1 else "+ ")

        # If it's $FM{...} or $AI, keep as-is
        if chunk_text.startswith("$FM{") or chunk_text.strip() == "$AI":
            out_parts.append(f"{sign_str}{chunk_text}")
            continue

        # If it looks like a SMILES fragment (after Rk substitution), convert
        if _is_smiles_fragment(chunk_text):
            try:
                f = smiles_to_formula(chunk_text)
                formula_str = " ".join(f"{el}{cnt}" for el, cnt in sorted(f.atoms.items()) if int(cnt) != 0)
                if formula_str:
                    if sign == -1:
                        # Apply negative via H adjustment: not straightforward.
                        # Best: negate via $FM with negative counts.
                        neg_parts = " ".join(f"{el}{-int(cnt)}" for el, cnt in sorted(f.atoms.items()) if int(cnt) != 0)
                        out_parts.append(f"+ $FM{{{neg_parts}}}")
                    else:
                        out_parts.append(f"{sign_str}$FM{{{formula_str}}}")
                    continue
            except Exception:
                pass

        # Otherwise keep as-is for the regular tokenizer.
        out_parts.append(f"{sign_str}{chunk_text}")

    result = " ".join(out_parts)
    return result


_EXPR_EVAL_CACHE: dict[tuple, float | None] = {}
# (scope, expression, adduct identity) -> (reference result, Rk masses, coefficients)
_EXPR_REFERENCE_CACHE: dict[
    tuple, tuple[float, tuple[tuple[str, float], ...], tuple[tuple[str, int], ...]]
] = {}


@functools.lru_cache(maxsize=16384)
def _smiles_exact_mass(smiles: str) -> float:
    return smiles_to_formula(smiles).to_formula().exact_mass()


def _context_variable_masses(
    ctx: ExprContext, coefficients: Sequence[tuple[str, int]]
) -> tuple[tuple[str, float], ...] | None:
    masses: list[tuple[str, float]] = []
    for name, _ in coefficients:
        value: float | None = None
        if ctx.variables_mass is not None and name in ctx.variables_mass:
            value = float(ctx.variables_mass[name])
        elif ctx.variables_smiles is not None and ctx.variables_smiles.get(name):
            try:
                value = _smiles_exact_mass(ctx.variables_smiles[name])
            except Exception:
                value = None
        if value is None:
            return None
        masses.append((name, value))
    return tuple(masses)

def _try_eval_expression_to_mass(expr: str, ctx: ExprContext) -> float | None:
    """Try to evaluate a productIon expression to a single neutral mass.

    Returns None if expression is not supported by the parser.
    """
    if not expr:
        return None

    adduct_mass = None
    if ctx.adduct_ion and "$AI" in expr:
        try:
            # Recompute duct mass via formula
            adduct_mass = parse_formula(ctx.adduct_ion.formula).exact_mass() if (ctx.adduct_ion.formula or "").strip() else 0.0
        except Exception:
            pass

    adduct_identity = (
        getattr(ctx.adduct_ion, "ion_key", None),
        adduct_mass,
    )
    coefficients = _expression_variable_coefficients(expr)
    current_masses = _context_variable_masses(ctx, coefficients) if coefficients else None
    reference_key = (ctx.expression_cache_scope, expr, adduct_identity)

    # Prefer the validated linear reference relation before constructing a
    # large direct-cache key.  In a four-chain rule most exact combinations
    # are seen only once, so caching every numeric result wastes memory; the
    # reference relation needs only one entry per XML expression.
    if ctx.expression_cache_scope is not None and current_masses is not None:
        reference = _EXPR_REFERENCE_CACHE.get(reference_key)
        if reference is not None:
            reference_result, reference_masses_tuple, reference_coefficients = reference
            if reference_coefficients == coefficients:
                result = reference_result + sum(
                    coefficient * (mass - reference_mass)
                    for (_, mass), (_, reference_mass), (_, coefficient) in zip(
                        current_masses, reference_masses_tuple, coefficients
                    )
                )
                return result

    # Expressions without a usable reference relation retain a bounded exact
    # cache.  Include only variables actually referenced by this expression.
    var_deps = []
    if ctx.variables_mass:
        for k, v in sorted(ctx.variables_mass.items()):
            if f"${{{k}}}" in expr:
                var_deps.append((k, float(v)))
    if ctx.variables_smiles:
        for k, v in sorted(ctx.variables_smiles.items()):
            if f"${{{k}}}" in expr and not any(dep[0] == k for dep in var_deps):
                var_deps.append((k, v))
    if ctx.variables:
        for k, v in sorted(ctx.variables.items()):
            if f"${{{k}}}" in expr and not any(dep[0] == k for dep in var_deps):
                var_deps.append((k, v))

    cache_key = (expr, tuple(var_deps), adduct_identity)
    if cache_key in _EXPR_EVAL_CACHE:
        result = _EXPR_EVAL_CACHE[cache_key]
        # The exact evaluation cache is shared across rules. A hit can supply
        # an already evaluated expression while this rule's affine reference
        # is still absent. Previously that forced the entire candidate batch
        # back through scalar scoring. Keep the cached value unchanged and
        # retain the same reference metadata as the successful parse below.
        # Structural/modified contexts with no scope, unavailable variable
        # masses, and unsupported expressions remain on their original path.
        if result is not None and ctx.expression_cache_scope is not None and current_masses is not None:
            if len(_EXPR_REFERENCE_CACHE) >= 16384:
                _EXPR_REFERENCE_CACHE.clear()
            _EXPR_REFERENCE_CACHE.setdefault(
                reference_key,
                (float(result), current_masses, coefficients),
            )
        return result

    # Pre-process: substitute SMILES variables and convert SMILES template regions.
    preprocessed = _preprocess_smiles_expression(expr, ctx)
    toks = _tokenize(preprocessed)
    # If tokenizer produced any TEXT (unsupported) token, we still *try* parsing,
    # but it is likely to fail. Parser will raise.
    try:
        ast = _Parser(toks).parse()
        res = _eval_ast_to_neutral_mass(ast, ctx)
        if ctx.expression_cache_scope is not None and current_masses is not None:
            if len(_EXPR_REFERENCE_CACHE) >= 16384:
                _EXPR_REFERENCE_CACHE.clear()
            _EXPR_REFERENCE_CACHE.setdefault(
                reference_key,
                (float(res), current_masses, coefficients),
            )
        if len(_EXPR_EVAL_CACHE) >= 16384:
            _EXPR_EVAL_CACHE.clear()
        _EXPR_EVAL_CACHE[cache_key] = res
        return res
    except Exception:
        if len(_EXPR_EVAL_CACHE) >= 16384:
            _EXPR_EVAL_CACHE.clear()
        _EXPR_EVAL_CACHE[cache_key] = None
        return None


def _apply_single_modification_to_smiles(*, sub_key: str, smiles: str, mod) -> str:
    """Apply one library.xml subModification/modification to a substituent SMILES.

    This is used for MS2-only on-demand evaluation (modType=IGNORE). It mirrors
    Step2 behavior but applies exactly one modification under a known trigger.
    """

    if getattr(mod, "key_filter", None):
        try:
            if re.search(getattr(mod, "key_filter"), sub_key) is None:
                return smiles
        except re.error:
            return smiles
    target = getattr(mod, "target_structure", "") or ""
    if not target:
        return smiles
    repl = getattr(mod, "replace_structure", "") or ""
    try:
        return re.sub(target, repl, smiles)
    except re.error:
        return smiles


def _formula_to_string(f) -> str:
    """Convert a Formula(atoms=...) to our expression string format."""

    atoms = getattr(f, "atoms", None)
    if not isinstance(atoms, dict):
        return str(f)
    parts: list[str] = []
    # Stable ordering for readability.
    for el in sorted(atoms.keys()):
        n = int(atoms[el])
        if n == 0:
            continue
        parts.append(f"{el}{n}")
    return " ".join(parts)


@functools.lru_cache(maxsize=2048)
def _normalized_ion_filter(ion_filter: str | None) -> frozenset[str]:
    if not ion_filter:
        return frozenset()
    raw_tokens = [token.strip() for token in re.split(r"[;,]", ion_filter) if token.strip()]
    invalid = {"+#REF!", "+NH1530"}
    allowed: set[str] = set()
    for token in raw_tokens:
        if token in invalid:
            continue
        if not token.startswith(("+", "-")):
            token = "+" + token
        allowed.add(token)
    return frozenset(allowed)


@functools.lru_cache(maxsize=8192)
def _parsed_expression_ast(expression: str) -> _Ast | None:
    try:
        return _Parser(_tokenize(expression)).parse()
    except Exception:
        return None


def _find_first_nl(node: _Ast) -> _Ast | None:
    if node.op == "NL":
        return node
    for child in node.args:
        hit = _find_first_nl(child)
        if hit is not None:
            return hit
    return None


@functools.lru_cache(maxsize=8192)
def _first_nl_node(expression: str) -> _Ast | None:
    ast = _parsed_expression_ast(expression)
    return _find_first_nl(ast) if ast is not None else None


def _additive_ast_atoms(ast: _Ast, ctx: ExprContext) -> dict[str, int]:
    """Reconstruct atoms for supported direct additive expressions only."""
    if ast.op == 'FM':
        return dict(parse_formula(ast.value or '').atoms)
    if ast.op == 'AI':
        if ctx.adduct_ion is None:
            raise ValueError('Missing adduct formula')
        return dict(parse_formula(ctx.adduct_ion.formula).atoms)
    if ast.op == 'VAR':
        name = ast.value or ''
        if ctx.variables_smiles and ctx.variables_smiles.get(name):
            return dict(smiles_to_formula(ctx.variables_smiles[name]).atoms)
        if ctx.variables and ctx.variables.get(name):
            return dict(parse_formula(ctx.variables[name]).atoms)
        raise ValueError('Missing variable formula')
    if ast.op in ('u+', 'u-'):
        sign = -1 if ast.op == 'u-' else 1
        return {e:sign*n for e,n in _additive_ast_atoms(ast.args[0],ctx).items()}
    if ast.op in ('+', '-'):
        left = _additive_ast_atoms(ast.args[0],ctx)
        right = _additive_ast_atoms(ast.args[1],ctx)
        sign = -1 if ast.op == '-' else 1
        for e,n in right.items():
            left[e] = left.get(e,0) + sign*n
        return left
    # NL needs the parent's elemental formula. Multiplication/division require
    # other semantics. Leave those paths to their existing evaluator.
    raise ValueError('Not a direct additive atom expression')


@functools.lru_cache(maxsize=65536)
def _direct_expression_atom_formula(
    expression: str,
    smiles_bindings: tuple[tuple[str,str],...],
    formula_bindings: tuple[tuple[str,str],...],
    adduct_formula: str | None,
) -> tuple[tuple[str,int],...] | None:
    # This cache includes actual SMILES/formulas, rather than just chain mass.
    # Isobaric options and references reused by the affine mass cache can differ
    # in oxygen count; admissibility must be recomputed for each composition.
    ctx=ExprContext(variables_smiles=dict(smiles_bindings),variables=dict(formula_bindings),
        adduct_ion=AdductIon(ion_key='',name='',charge=1,formula=adduct_formula) if adduct_formula is not None else None)
    try:
        ast=_Parser(_tokenize(_preprocess_smiles_expression(expression,ctx))).parse()
        return tuple(sorted(_additive_ast_atoms(ast,ctx).items()))
    except Exception:
        return None


@functools.lru_cache(maxsize=8192)
def _direct_expression_dependencies(expression: str) -> frozenset[str]:
    return frozenset(re.findall(r'\$\{(R\d+)\}',expression))


def _direct_expression_has_negative_atoms(expression: str,ctx: ExprContext,mass: float) -> bool:
    # Only reject a fully reconstructed formula that agrees with the actual
    # evaluated mass. Unsupported legacy syntax is not guessed at.
    names=_direct_expression_dependencies(expression)
    smiles=tuple(sorted((k,v) for k,v in (ctx.variables_smiles or {}).items() if k in names))
    formulas=tuple(sorted((k,v) for k,v in (ctx.variables or {}).items() if k in names))
    adduct=ctx.adduct_ion.formula if ctx.adduct_ion is not None and '$AI' in expression else None
    atoms=_direct_expression_atom_formula(expression,smiles,formulas,adduct)
    if atoms is None or not any(n<0 for _,n in atoms):
        return False
    return abs(Formula(dict(atoms)).exact_mass()-mass)<=1e-7


@functools.lru_cache(maxsize=32768)
def _precursor_source_atom_tuple(smiles: str, adduct_formula: str) -> tuple[tuple[str,int],...]:
    atoms = dict(smiles_to_formula(smiles).atoms)
    for element,count in parse_formula(adduct_formula).atoms.items():
        atoms[element] = atoms.get(element,0) + count
    return tuple(sorted(atoms.items()))


def _precursor_source_atoms(smiles: str | None, adduct: AdductIon | None) -> Mapping[str,int] | None:
    if not smiles:
        return None
    try:
        return dict(_precursor_source_atom_tuple(smiles, adduct.formula if adduct else ''))
    except Exception:
        # Unsupported precursor syntax remains on the established evaluator.
        return None


def _direct_expression_is_impossible(expression: str,ctx: ExprContext,mass: float) -> bool:
    names=_direct_expression_dependencies(expression)
    smiles=tuple(sorted((k,v) for k,v in (ctx.variables_smiles or {}).items() if k in names))
    formulas=tuple(sorted((k,v) for k,v in (ctx.variables or {}).items() if k in names))
    adduct=ctx.adduct_ion.formula if ctx.adduct_ion is not None and '$AI' in expression else None
    atoms=_direct_expression_atom_formula(expression,smiles,formulas,adduct)
    if atoms is None:
        return False
    # Hydrogen transfer/exchange is deliberately outside this necessary heavy
    # element check. Isotope D is checked separately from ordinary hydrogen.
    impossible=any(n<0 for _,n in atoms) or (ctx.source_atoms is not None and any(
        element!='H' and count>ctx.source_atoms.get(element,0)
        for element,count in atoms))
    # Agreement with the established mass evaluator is needed only to reject
    # a target. Admissible formulas already return False regardless of mass.
    # Keep the original comparison (including its NaN behavior) on rejections.
    return impossible and not abs(Formula(dict(atoms)).exact_mass()-mass)>1e-7


def ms2_evidence_scope(matched, precursor_mz: float, tolerance_ppm: float) -> str:
    """Distinguish precursor agreement from actual fragmentation evidence.

    This does not change scores or ranking, or claim chain/isomer resolution.
    Intact ion aliases and adduct switches cannot establish MS2 confirmation.
    """
    if not matched:
        return 'no_ms2_match'
    tolerance = abs(float(precursor_mz))*float(tolerance_ppm)*1e-6
    for match in matched:
        key = str(getattr(match,'product_key','')).split('__variant_')[0]
        observed = getattr(match,'observed_mz',None)
        if is_intact_ion_key(key):
            continue
        if key.startswith(('R', 'FA', 'NL', 'dFA', 'SN', 'sn')):
            return 'fragment_supported'
        if observed is not None and abs(float(observed)-float(precursor_mz))<=tolerance:
            continue
        return 'fragment_supported'
    return 'precursor_only'


def ms2_structural_resolution(rule, matched, precursor_mz: float, tolerance_ppm: float) -> dict:
    """Describe observed support without treating enumerated chains as proof.

    Single-site diagnostic expressions support that constituent. Expressions
    retaining the complete backbone support composition; fixed headgroups do
    not identify individual acyl chains. This annotation never filters or
    reranks a candidate, and does not assert sn-position or isomer resolution.
    """
    scope = ms2_evidence_scope(matched, precursor_mz, tolerance_ppm)
    sites = {t.site_key for t in rule.substituent_targets}
    by_key = {p.product_key:p for p in rule.product_ions}
    evidence = {}
    for match in matched:
        if ms2_evidence_scope([match], precursor_mz, tolerance_ppm) != 'fragment_supported':
            continue
        product = by_key.get(match.product_key)
        if product is None or product.category.upper() not in {'C1','C01'}:
            continue
        refs = set(re.findall(r'\$\{(R\d+)\}', product.expression or ''))
        if not refs and product.parent_key:
            parent = by_key.get(product.parent_key)
            refs = set(re.findall(r'\$\{(R\d+)\}', parent.expression or '')) if parent else set()
        if len(refs)==1 and refs <= sites:
            evidence.setdefault(next(iter(refs)), []).append(match.product_key)
    if scope != 'fragment_supported':
        level = 'precursor_candidate'
    elif sites and set(evidence)==sites:
        level = 'molecular_species'
    elif evidence:
        level = 'partial_molecular_species'
    else:
        level = 'species'
    return {'annotation_level':level, 'chain_evidence_sites':sorted(evidence),
        'chain_evidence_product_keys':{k:sorted(set(v)) for k,v in sorted(evidence.items())},
        'candidate_chains_fully_supported':bool(sites and set(evidence)==sites),
        'sn_positions_verified':False, 'isomer_resolution':'not_established'}


def _theoretical_mz_from_product_ion(pi: ProductIon, ctx: ExprContext) -> list[float]:
    """Compute theoretical m/z values for a productIon.

    Behavior:
    - If expression can be parsed as a +/- sum of $FM / $AI (v1), return a single m/z.
    - Else fallback to legacy FM-only mode: each $FM{...} yields an m/z.
    """

    if pi.sub_key_filter:
        choices=[s.strip().rsplit('@',1) for s in pi.sub_key_filter.split(';') if s.strip()]
        if not choices or any(len(choice)!=2 or not re.fullmatch(r'R\d+',choice[1]) for choice in choices):
            return []
        if not any((ctx.variables_sub_key or {}).get(site)==key for key,site in choices):
            return []

    # ionFilter (most common semantics in library.xml): only apply this productIon
    # when the precursor adduct matches the filter token(s).
    # library.xml uses mixed delimiters: semicolons, commas, or both.
    # Examples: "+H", "+Na", ",+H;+NH4", "+CH3COO,+HCOO", ",+H;+Na;+NH4"
    # We split on both ";" and "," and strip whitespace.
    if pi.ion_filter:
        if ctx.adduct_ion is None:
            return []
        allowed = _normalized_ion_filter(pi.ion_filter)
        # If all tokens were invalid, treat as no filter (allow all adducts)
        if allowed and ctx.adduct_ion.ion_key not in allowed:
            return []

    # Two-stage evaluation with parentKey/NL:
    # - First compute loss_mass from expression if it contains NL[...].
    # - If parentKey exists and can be resolved: product_mass = parent_mass - loss_mass.
    # - Otherwise fall back to direct expression mass.

    # 1) Resolve parent neutral mass (if needed)
    parent_mass: float | None = None
    if pi.parent_key and ctx.parent_mass_by_key is not None:
        parent_mass = ctx.parent_mass_by_key.get(pi.parent_key)

    # 2) Try parse as expression; if it contains NL[...] we can extract loss mass by
    # re-parsing and searching AST.
    loss_mass: float | None = None
    nl_node = _first_nl_node(pi.expression)
    if nl_node is not None:
        try:
            # nl_node is NL(expr). We need the mass of the *inner* fragment.
            loss_mass = _eval_ast_to_neutral_mass(nl_node.args[0], ctx)
        except Exception:
            loss_mass = None

    # 3) If parent_mass is available and we have loss_mass, compute product from NL.
    if parent_mass is not None and loss_mass is not None:
        product_mass = parent_mass - loss_mass
        return [ion_mz_from_neutral_mass(product_mass, pi.charge or 1)]

    mzs: list[float] = []

    # 4) Direct evaluation fallback
    neutral = _try_eval_expression_to_mass(pi.expression, ctx)
    atom_impossible = neutral is not None and _direct_expression_is_impossible(pi.expression,ctx,neutral)
    if neutral is not None and not atom_impossible:
        mzs.append(ion_mz_from_neutral_mass(neutral, pi.charge or 1))

    # 4b) subModFilter-triggered on-demand IGNORE modification.
    # Observed format in library.xml: "+(I+OCH3)@R1"
    # Semantics: only when the modification is present/allowed for that site, use it
    # as an MS2 explanation template (do NOT create new precursor candidates).
    if pi.sub_mod_filter and ctx.variables and ctx.variables_sub_key and ctx.variables_smiles and ctx.substituent_targets_by_site:
        m = re.match(r"^\s*(?P<mod>[^@\s]+)\s*@\s*(?P<site>R[123])\s*$", pi.sub_mod_filter)
        if m:
            mod_key = m.group("mod")
            site = m.group("site")
            sub_key = ctx.variables_sub_key.get(site)
            sub_smiles = ctx.variables_smiles.get(site)
            st = ctx.substituent_targets_by_site.get(site)

            if sub_key and sub_smiles and st is not None:
                # Find a matching IGNORE modification by modKey.
                chosen = None
                for mm in (getattr(st, "modifications", ()) or ()):
                    if (getattr(mm, "mod_type", "") or "").strip().upper() != "IGNORE":
                        continue
                    if (getattr(mm, "mod_key", "") or "") != mod_key:
                        continue
                    # keyFilter must match.
                    kf = getattr(mm, "key_filter", None)
                    if kf:
                        try:
                            if re.search(kf, sub_key) is None:
                                continue
                        except re.error:
                            continue
                    chosen = mm
                    break

                if chosen is not None:
                    mod_smiles = _apply_single_modification_to_smiles(sub_key=sub_key, smiles=sub_smiles, mod=chosen)
                    if mod_smiles != sub_smiles:
                        try:
                            # Recompute formula for this variable and retry expression.
                            mod_formula = smiles_to_formula(mod_smiles).to_formula()
                            mod_vars = dict(ctx.variables)
                            mod_vars[site] = _formula_to_string(mod_formula)
                            # Also update variables_smiles so _preprocess_smiles_expression
                            # uses the modified SMILES (not the original unmodified one).
                            mod_variables_smiles = dict(ctx.variables_smiles)
                            mod_variables_smiles[site] = mod_smiles
                            modified_ctx = ExprContext(
                                adduct_ion=ctx.adduct_ion,
                                variables=mod_vars,
                                parent_mass_by_key=ctx.parent_mass_by_key,
                                variables_sub_key=ctx.variables_sub_key,
                                variables_smiles=mod_variables_smiles,
                                variables_mass=None,
                                expression_cache_scope=None,
                                substituent_targets_by_site=ctx.substituent_targets_by_site,
                                source_atoms=ctx.source_atoms,
                            )
                            neutral2 = _try_eval_expression_to_mass(pi.expression,modified_ctx)
                            if neutral2 is not None and not _direct_expression_is_impossible(pi.expression,modified_ctx,neutral2):
                                mz2 = ion_mz_from_neutral_mass(neutral2, pi.charge or 1)
                                mzs.append(mz2)
                        except Exception:
                            pass

    # If direct evaluation or triggered evaluation produced m/z values, return them (deduped).
    if mzs:
        out: list[float] = []
        for x in mzs:
            if not any(abs(x - y) <= 1e-9 for y in out):
                out.append(x)
        return out

    if atom_impossible:
        # An impossible direct ion must not reappear as individual $FM terms
        # through the legacy fallback (e.g. the negative oxygen loss token).
        return []

    # Legacy: Only $FM{...}
    frags = _extract_fm_fragments(pi.expression)
    if not frags:
        return []

    mzs: list[float] = []
    for frag in frags:
        f = parse_formula(frag)
        neutral_mass = f.exact_mass()
        mzs.append(ion_mz_from_neutral_mass(neutral_mass, pi.charge or 1))
    return mzs


@dataclass(frozen=True, slots=True)
class _PeakIndex:
    masses: tuple[float, ...]
    original_indices: tuple[int, ...]


@dataclass(frozen=True, slots=True, eq=False)
class _PreparedScoreSpectrum:
    """One immutable spectrum's exact, process-local scoring inputs."""

    ms2_peaks: tuple[Ms2Peak, ...]
    product_threshold: float
    peaks: tuple[Ms2Peak, ...]
    peak_key: tuple[tuple[float, float], ...]
    peak_index: _PeakIndex
    raw_peak_index: Mapping[int, int]
    peak_position: Mapping[int, int]
    total_intensity: float
    base_peak_intensity: float
    max_184_abs_intensity: float
    owner_pid: int

    def __reduce__(self):
        # Rebuild object-ID mappings after both local and cross-process pickles.
        return (_prepare_score_spectrum, (self.ms2_peaks, self.product_threshold))


def _prepare_score_spectrum(
    ms2_peaks: Iterable[Ms2Peak], product_threshold: float
) -> _PreparedScoreSpectrum | None:
    original = tuple(ms2_peaks)
    # Mutable or external peak providers retain the fresh preparation path.
    if (type(product_threshold) is not float or not math.isfinite(product_threshold)
            or any(type(peak) is not Ms2Peak or type(peak.mz) is not float
                   or type(peak.intensity) is not float
                   or not math.isfinite(peak.mz) or not math.isfinite(peak.intensity)
                   for peak in original)):
        return None
    peaks = tuple(peak for peak in original if peak.intensity >= product_threshold)
    peak_key = tuple((float(peak.mz), float(peak.intensity)) for peak in peaks)
    return _PreparedScoreSpectrum(
        original, product_threshold, peaks, peak_key, _build_peak_index(peak_key),
        {id(peak): index for index, peak in enumerate(original)},
        {id(peak): index for index, peak in enumerate(peaks)},
        sum(peak.intensity for peak in peaks) if peaks else 0.0,
        max((peak.intensity for peak in peaks), default=0.0),
        max((peak.intensity for peak in peaks if abs(peak.mz - 184.0739) < 0.1), default=0.0),
        os.getpid(),
    )


def _score_spectrum_is_current(prepared, ms2_peaks, product_threshold) -> bool:
    return (
        isinstance(prepared, _PreparedScoreSpectrum)
        and prepared.ms2_peaks is ms2_peaks
        and prepared.product_threshold == product_threshold
        # Raw peak mappings use object IDs, which cannot cross process pickles.
        and prepared.owner_pid == os.getpid()
    )


@functools.lru_cache(maxsize=4096)
def _build_peak_index(peak_key: tuple[tuple[float, float], ...]) -> _PeakIndex:
    ordered = sorted(enumerate(peak_key), key=lambda item: (float(item[1][0]), item[0]))
    return _PeakIndex(
        masses=tuple(float(item[1][0]) for item in ordered),
        original_indices=tuple(int(item[0]) for item in ordered),
    )


def _best_peak_match(
    theo_mz: float,
    peaks: Sequence[Ms2Peak],
    tol_ppm: float,
    peak_index: _PeakIndex | None = None,
) -> Ms2Peak | None:
    if theo_mz <= 0.0 or not peaks:
        return None
    if peak_index is None:
        peak_key = tuple((float(peak.mz), float(peak.intensity)) for peak in peaks)
        peak_index = _build_peak_index(peak_key)

    fraction = float(tol_ppm) * 1e-6
    low = float(theo_mz) * (1.0 - fraction)
    high = float(theo_mz) * (1.0 + fraction)
    left = bisect.bisect_left(peak_index.masses, low)
    right = bisect.bisect_right(peak_index.masses, high)

    best: Ms2Peak | None = None
    best_key = (float("inf"), len(peaks))
    # Preserve the old linear scan's original-input-order tie-break without
    # allocating and sorting a new slice for every theoretical target.
    for mass_position in range(left, right):
        original_idx = peak_index.original_indices[mass_position]
        p = peaks[original_idx]
        err = abs(ppm_error(p.mz, theo_mz))
        candidate_key = (err, original_idx)
        if err <= tol_ppm and candidate_key < best_key:
            best = p
            best_key = candidate_key
    return best


@dataclass(frozen=True, slots=True)
class _RuleMs2Meta:
    product_by_key: Mapping[str, ProductIon]
    needed_vars: tuple[str, ...]
    substituent_targets_by_site: Mapping[str, object]
    expression_scope: int | None
    product_variable_dependencies: tuple[tuple[str, ...], ...]
    chain_dependent_product_indices: frozenset[int]


_RULE_MS2_META_CACHE: dict[int, _RuleMs2Meta] = {}


def _product_variable_dependencies(
    product_ions: Sequence[ProductIon],
    product_by_key: Mapping[str, ProductIon],
) -> tuple[tuple[str, ...], ...]:
    """Return direct and parent-transitive R-variable dependencies per ion."""

    dependencies: list[set[str]] = []
    index_by_identity = {id(product): index for index, product in enumerate(product_ions)}
    for product in product_ions:
        direct = set(re.findall(r"\$\{(R\d+)\}", product.expression or ""))
        if product.sub_mod_filter:
            match = re.search(r"@\s*(R\d+)\b", product.sub_mod_filter)
            if match is not None:
                direct.add(match.group(1))
        if product.sub_key_filter:
            direct.update(re.findall(r'@\s*(R\d+)\b',product.sub_key_filter))
        dependencies.append(direct)

    # A child using parentKey depends on every variable used to calculate its
    # parent. Iterate to a fixed point so multi-level parent chains are covered.
    changed = True
    while changed:
        changed = False
        for index, product in enumerate(product_ions):
            parent = product_by_key.get(product.parent_key) if product.parent_key else None
            parent_index = index_by_identity.get(id(parent)) if parent is not None else None
            if parent_index is None:
                continue
            merged = dependencies[index] | dependencies[parent_index]
            if merged != dependencies[index]:
                dependencies[index] = merged
                changed = True

    return tuple(tuple(sorted(names)) for names in dependencies)


def _variable_dependency_key(
    dependencies: Sequence[str],
    variables: Mapping[str, str] | None,
    variables_smiles: Mapping[str, str] | None,
    variables_mass: Mapping[str, float] | None,
    variables_sub_key: Mapping[str, str] | None,
) -> tuple:
    """Build a conservative cache key from every binding an ion can inspect."""

    return tuple(
        (
            name,
            variables.get(name) if variables is not None else None,
            variables_smiles.get(name) if variables_smiles is not None else None,
            (
                float(variables_mass[name])
                if variables_mass is not None and name in variables_mass
                else None
            ),
            variables_sub_key.get(name) if variables_sub_key is not None else None,
        )
        for name in dependencies
    )

def score_rule_by_ms2(
    rule: LipidIonCondition,
    ms2_peaks: Iterable[Ms2Peak],
    product_tol_ppm: float,
    product_threshold: float,
    adduct_ion: AdductIon | None = None,
    variables: Mapping[str, str] | None = None,
    chain_mode: str = ChainMode.AUTO,
    sum_c: int | None = None,
    sum_u: int | None = None,
    max_chain_combinations: int = 2000,
    variables_smiles: Mapping[str, str] | None = None,
    variables_mass: Mapping[str, float] | None = None,
    variables_sub_key: Mapping[str, str] | None = None,
    candidate_smiles: str | None = None,
    aggregation_cache: dict[tuple, RuleMs2Score] | None = None,
    isotope_labels: Mapping[str, int] | None = None,
    theoretical_mz_cache: dict[tuple, tuple[float, ...]] | None = None,
    peak_match_cache: dict[float, Ms2Peak | None] | None = None,
    composition_only: bool = False,
    evidence_observer: object | None = None,
    variables_modifications: Mapping[str, tuple[str, ...]] | None = None,
    _spectrum_context: _PreparedScoreSpectrum | None = None,
) -> RuleMs2Score:
    ms2_peaks = tuple(ms2_peaks)
    if not _score_spectrum_is_current(_spectrum_context, ms2_peaks, product_threshold):
        _spectrum_context = None
    if _spectrum_context is None:
        peaks = [p for p in ms2_peaks if p.intensity >= product_threshold]
        peak_key = tuple((float(peak.mz), float(peak.intensity)) for peak in peaks)
        peak_index = _build_peak_index(peak_key)
        raw_peak_index = {id(p): idx for idx, p in enumerate(ms2_peaks)}
    else:
        peaks = _spectrum_context.peaks
        peak_key = _spectrum_context.peak_key
        peak_index = _spectrum_context.peak_index
        raw_peak_index = _spectrum_context.raw_peak_index

    rule_id = id(rule)
    if rule_id not in _RULE_MS2_META_CACHE:
        _p_by_key: dict[str, ProductIon] = {p.product_key: p for p in rule.product_ions if p.product_key}
        _n_vars = sorted({st.site_key for st in (rule.substituent_targets or ()) if st.site_key})
        _n_vars = [v for v in _n_vars if v.startswith("R") and v[1:].isdigit()]
        if not _n_vars:
            expr_text = "\n".join((pi.expression or "") for pi in (rule.product_ions or ()))
            import re as _re_ms2
            _rx_in_expr = sorted(
                set(_re_ms2.findall(r"\$\{(R\d+)\}", expr_text)),
                key=lambda v: int(v[1:]) if v[1:].isdigit() else 99,
            )
            _n_vars = _rx_in_expr
        _st_by_site = {st.site_key: st for st in (rule.substituent_targets or ()) if getattr(st, "site_key", None)}
        # IGNORE modifications do not alter precursor candidates.  They are
        # evaluated only on demand by product ions carrying subModFilter, and
        # that branch already disables the reference cache for its modified
        # context.  Treating those library annotations as structural changes
        # disabled the validated linear expression cache for large rules such
        # as CL even though none of their ordinary expressions changed.
        _has_structural_modifications = any(
            (getattr(mod, "mod_type", "") or "").strip().upper() != "IGNORE"
            for st in (rule.substituent_targets or ())
            for mod in (getattr(st, "modifications", ()) or ())
        )
        _expression_scope = None if _has_structural_modifications else rule_id
        _product_dependencies = _product_variable_dependencies(
            rule.product_ions, _p_by_key
        )
        _RULE_MS2_META_CACHE[rule_id] = _RuleMs2Meta(
            product_by_key=_p_by_key,
            needed_vars=tuple(_n_vars),
            substituent_targets_by_site=_st_by_site,
            expression_scope=_expression_scope,
            product_variable_dependencies=_product_dependencies,
            chain_dependent_product_indices=frozenset(
                index for index, names in enumerate(_product_dependencies) if names
            ),
        )

    meta = _RULE_MS2_META_CACHE[rule_id]
    product_by_key = meta.product_by_key
    needed_vars = meta.needed_vars
    pre_st_by_site = meta.substituent_targets_by_site
    expression_scope = meta.expression_scope
    source_atoms = _precursor_source_atoms(candidate_smiles,adduct_ion)
    source_key = tuple(sorted((e,n) for e,n in source_atoms.items() if e!='H')) if source_atoms is not None else None
    precursor_reference_mz = (
        ion_mz_from_neutral_mass(Formula(dict(source_atoms)).exact_mass(), adduct_ion.charge)
        if source_atoms is not None and adduct_ion is not None else None
    )

    def _score_with_vars(var_map: Mapping[str, str] | None) -> RuleMs2Score:
        # IMPORTANT: `id_score` is defined as coverage = matched_theoretical_targets / total_theoretical_targets.
        # A single ProductIon may produce multiple theoretical m/z values (e.g. multiple $FM blocks).
        # We therefore count at the *theoretical target* level, not at the ProductIon level.
        total_targets = 0
        all_theo_mz_set: set[float] = set()
        matched: list[MatchedIon] = []
        # For one fixed rule/adduct/spectrum, scalar Rulelib scoring depends on
        # which theoretical target matched which original observed peak.  The
        # exact theoretical m/z is still retained per candidate for output,
        # but does not enter any scalar aggregation below.  Large four-chain
        # rules can therefore reuse the expensive aggregation for candidates
        # with the same match layout without assuming any positional symmetry.
        match_layout: list[tuple[int, int, int, bool]] = []
        peak_position = (_spectrum_context.peak_position if _spectrum_context is not None
                         else {id(peak): idx for idx, peak in enumerate(peaks)})
        st_by_site = pre_st_by_site
        ctx = ExprContext(
            adduct_ion=adduct_ion,
            variables=var_map,
            parent_mass_by_key={},
            variables_sub_key=variables_sub_key,
            variables_smiles=variables_smiles,
            variables_mass=variables_mass,
            expression_cache_scope=expression_scope,
            substituent_targets_by_site=st_by_site,
            source_atoms=source_atoms,
        )

        # Strict scoring bookkeeping: group by (level, category).
        # Values: total_targets, matched_targets
        group_counts: dict[tuple[int, str], dict[str, float]] = {}
        dependency_keys: dict[tuple[str, ...], tuple] = {}

        def _resolve_parent_mass(product_key: str) -> float | None:
            """Resolve a product_key's neutral mass for parentKey/NL computations."""

            if ctx.parent_mass_by_key is None:
                return None
            if product_key in ctx.parent_mass_by_key:
                return ctx.parent_mass_by_key[product_key]
            pi2 = product_by_key.get(product_key)
            if pi2 is None:
                return None

            # Avoid deep recursion loops.
            if len(ctx.parent_mass_by_key) > 200:
                return None

            mass = _try_eval_expression_to_mass(pi2.expression, ctx)
            if mass is None:
                return None
            ctx.parent_mass_by_key[product_key] = mass
            return mass

        # Determine adduct polarity for ion polarity filtering.
        # Positive adducts (+H, +Na, +NH4, +K, +Li, etc.) produce positive-mode MS2,
        # so negative-charge product ions (charge=-1) cannot be observed and should be excluded.
        # Negative adducts (-H, -2H, +HCOO, +CH3COO, etc.) produce negative-mode MS2,
        # so positive-charge product ions (charge=+1) cannot be observed.
        _adduct_charge = adduct_ion.charge if adduct_ion is not None else 0
        # charge=0 means unknown polarity (e.g. some special adducts) - skip polarity filter.
        _filter_polarity = _adduct_charge != 0

        for pi_index, pi in enumerate(rule.product_ions):
            # A total-composition candidate deliberately has no positional
            # R1/R2/... identity. Chain-dependent fragments must therefore not
            # be evaluated using fabricated chain splits.
            if composition_only and pi_index in meta.chain_dependent_product_indices:
                continue

            # Polarity filtering: skip ions whose charge sign is opposite to the adduct.
            # This prevents counting negative-mode fragment ions (R1-H, PO3, etc.) as
            # scoring targets when the actual MS2 was acquired in positive mode, which
            # inflates total_targets while matched stays at zero → score=0.
            if _filter_polarity and pi.charge is not None and pi.charge != 0:
                if _adduct_charge > 0 and pi.charge < 0:
                    continue  # positive adduct, skip negative-polarity product ion
                if _adduct_charge < 0 and pi.charge > 0:
                    continue  # negative adduct, skip positive-polarity product ion

            # parentKey resolution (needs rule scope)
            if pi.parent_key and ctx.parent_mass_by_key is not None:
                # Before resolving parent mass, check if the parent ion's ion_filter
                # is compatible with the current adduct. If the parent ion is adduct-
                # specific (e.g. ion_filter='+K') and the current adduct doesn't match,
                # the child ion should be skipped — it represents a fragmentation pathway
                # that only occurs under the parent's specific adduct conditions.
                _parent_pi = product_by_key.get(pi.parent_key)
                if _parent_pi is not None and _parent_pi.ion_filter and ctx.adduct_ion is not None:
                    import re as _pif_re
                    _pif_tokens = {t.strip() for t in _pif_re.split(r"[;,]", _parent_pi.ion_filter) if t.strip()}
                    _pif_normalized: set[str] = set()
                    for _t in _pif_tokens:
                        if not _t.startswith(("+", "-")):
                            _t = "+" + _t
                        _pif_normalized.add(_t)
                    if _pif_normalized and ctx.adduct_ion.ion_key not in _pif_normalized:
                        continue  # parent ion not active for this adduct → skip child ion

            theoretical_key = None
            cached_theoretical = None
            if theoretical_mz_cache is not None:
                dependency_names = meta.product_variable_dependencies[pi_index]
                dependency_key = dependency_keys.get(dependency_names)
                if dependency_key is None:
                    dependency_key = _variable_dependency_key(
                        dependency_names,
                        var_map,
                        variables_smiles,
                        variables_mass,
                        variables_sub_key,
                    )
                    dependency_keys[dependency_names] = dependency_key
                theoretical_key = (
                    rule_id,
                    (adduct_ion.ion_key,adduct_ion.formula,adduct_ion.charge) if adduct_ion else None,
                    pi_index,
                    dependency_key,
                    source_key,
                )
                cached_theoretical = theoretical_mz_cache.get(theoretical_key)

            if cached_theoretical is None:
                if pi.parent_key and ctx.parent_mass_by_key is not None:
                    pm = _resolve_parent_mass(pi.parent_key)
                    if pm is not None:
                        ctx.parent_mass_by_key[pi.parent_key] = pm

                theo_mzs = _theoretical_mz_from_product_ion(pi, ctx)
                if theoretical_mz_cache is not None and theoretical_key is not None:
                    theoretical_mz_cache[theoretical_key] = tuple(theo_mzs)
            else:
                theo_mzs = cached_theoretical
            if not theo_mzs:
                continue

            gk = (int(pi.level or 0), str(pi.category or ""))
            if gk not in group_counts:
                group_counts[gk] = {"total_targets": 0.0, "matched_targets": 0.0, "intensity_fraction": 0.0,
                                    "_obs_mz_set": set()}

            # Each theoretical m/z is a scoring target (deduplicated by m/z to avoid inflating symmetrical lipids).
            for target_ordinal, theo in enumerate(theo_mzs):
                theo_key = round(float(theo), 4)
                if theo_key not in all_theo_mz_set:
                    all_theo_mz_set.add(theo_key)
                    total_targets += 1.0
                molecular_target = is_intact_ion_key(pi.product_key, getattr(adduct_ion, 'ion_key', None)) or (
                    precursor_reference_mz is not None and pi.charge == adduct_ion.charge
                    and abs(float(theo) - precursor_reference_mz) <= 1e-6
                )
                if not molecular_target:
                    theo_group_set = group_counts[gk].setdefault("_theo_mz_set", set())
                    if theo_key not in theo_group_set:
                        theo_group_set.add(theo_key)
                        group_counts[gk]["total_targets"] += 1.0
                if peak_match_cache is not None and theo in peak_match_cache:
                    p = peak_match_cache[theo]
                else:
                    p = _best_peak_match(theo, peaks, product_tol_ppm, peak_index)
                    if peak_match_cache is not None:
                        peak_match_cache[theo] = p
                match_layout.append(
                    (pi_index, target_ordinal, -1 if p is None else peak_position[id(p)], molecular_target)
                )
                if evidence_observer is not None:
                    _direct_refs = tuple(sorted(re.findall(r"\$\{(R\d+)\}", pi.expression or "")))
                    _all_refs = meta.product_variable_dependencies[pi_index]
                    _inherited_refs = tuple(sorted(set(_all_refs) - set(_direct_refs)))
                    _mod_refs = ()
                    if pi.sub_mod_filter:
                        _m_mod = re.search(r"@\s*(R\d+)\b", pi.sub_mod_filter)
                        if _m_mod:
                            _mod_refs = (_m_mod.group(1),)
                    _matched_raw_idx = raw_peak_index.get(id(p)) if p is not None else None
                    _p_err = ppm_error(p.mz, theo) if p is not None else None
                    _obs_mz = p.mz if p is not None else None
                    _obs_int = p.intensity if p is not None else None
                    if hasattr(evidence_observer, "on_target"):
                        evidence_observer.on_target(
                            pi_index=pi_index,
                            product_key=pi.product_key,
                            expression=pi.expression,
                            target_ordinal=target_ordinal,
                            theoretical_mz=theo,
                            charge=pi.charge or 1,
                            matched_raw_index=_matched_raw_idx,
                            signed_ppm=_p_err,
                            observed_mz=_obs_mz,
                            observed_intensity=_obs_int,
                            parent_key=pi.parent_key,
                            direct_chain_refs=_direct_refs,
                            inherited_chain_refs=_inherited_refs,
                            modifier_chain_refs=_mod_refs,
                        )
                if p is None:
                    continue
                err = ppm_error(p.mz, theo)
                # De-duplicate by observed peak within each group:
                # if this observed peak has already been counted for this group,
                # do NOT add to matched_targets again (prevents TG M-RxOH_lv3
                # getting inflated group coverage by mapping 3 product keys to
                # the same observed peak).
                obs_key = round(float(p.mz), 4)
                if obs_key not in group_counts[gk]["_obs_mz_set"]:
                    group_counts[gk]["_obs_mz_set"].add(obs_key)
                matched.append(
                    MatchedIon(
                        product_key=pi.product_key,
                        expression=pi.expression,
                        charge=pi.charge,
                        theoretical_mz=theo,
                        observed_mz=p.mz,
                        ppm_error=err,
                        intensity=p.intensity,
                        product_local_index=pi_index,
                        target_ordinal=target_ordinal,
                        peak_index=raw_peak_index.get(id(p)),
                    )
                )

        matched_cnt = _unique_observed_peak_count(matched)
        aggregation_key = None
        if aggregation_cache is not None:
            aggregation_key = (
                id(rule),
                getattr(adduct_ion, "ion_key", None),
                _spectrum_context if _spectrum_context is not None else peak_key,
                float(product_tol_ppm),
                float(product_threshold),
                tuple(match_layout),
            )
            cached_score = aggregation_cache.get(aggregation_key)
            if cached_score is not None and evidence_observer is None:
                # MatchedIon theoretical m/z/ppm and its deterministic display
                # order remain candidate-specific.  Only scalar aggregation and
                # strict group statistics are reused.
                matched_sorted = sorted(
                    matched, key=lambda item: (-item.intensity, abs(item.ppm_error))
                )
                return replace(
                    cached_score,
                    candidate_sum_c=(int(sum_c) if sum_c is not None else None),
                    candidate_sum_u=(int(sum_u) if sum_u is not None else None),
                    variables_sub_key=(dict(variables_sub_key) if variables_sub_key else None),
                    variables_modifications=(dict(variables_modifications) if variables_modifications else None),
                    candidate_smiles=candidate_smiles,
                    isotope_labels=(dict(isotope_labels) if isotope_labels else None),
                    matched=tuple(matched_sorted),
                )

        # 预先计算全局强度特征（用于判断特征峰响应）
        if _spectrum_context is None:
            total_I = sum(p.intensity for p in peaks) if peaks else 0.0
            base_peak_intensity = max((p.intensity for p in peaks), default=0.0)
            max_184_abs_int = max((p.intensity for p in peaks if abs(p.mz - 184.0739) < 0.1), default=0.0)
        else:
            total_I = _spectrum_context.total_intensity
            base_peak_intensity = _spectrum_context.base_peak_intensity
            max_184_abs_int = _spectrum_context.max_184_abs_intensity
        max_184_rel_int = (max_184_abs_int / base_peak_intensity) if base_peak_intensity > 0 else 0.0

        has_strong_184 = False
        if total_I > 0 and (max_184_abs_int / total_I > 0.02 or max_184_rel_int >= 0.05):
            has_strong_184 = True

        # 动态权重逻辑 (PE及加合区分)
        is_na = (ctx.adduct_ion is not None and ctx.adduct_ion.ion_key == "+Na")
        is_minus_h = (ctx.adduct_ion is not None and ctx.adduct_ion.ion_key == "-H")
        is_pe_class = getattr(rule, "class_key", "") in ("PE", "LPE", "dMePE", "CerPE")
        is_sm_class = getattr(rule, "class_key", "") == "SM"
        is_pc_class = getattr(rule, "class_key", "") == "PC"
        is_lpc_class = getattr(rule, "class_key", "") == "LPC"
        is_pg_class = getattr(rule, "class_key", "") == "PG"
        is_ps_class = getattr(rule, "class_key", "") in ("PS", "LPS")
        is_pfaa_class = getattr(rule, "class_key", "") == "PFAA"
        is_cer_class = getattr(rule, "class_key", "") == "Cer"
        is_hex1cer_class = getattr(rule, "class_key", "") == "Hex1Cer"
        is_cl_class = getattr(rule, "class_key", "") == "CL"
        is_bismepa_class = getattr(rule, "class_key", "") == "BisMePA"
        is_bismepg_class = getattr(rule, "class_key", "") == "BisMePG"
        is_pc_family = is_pc_class or is_lpc_class

        # CL 头基与骨架相关关键峰
        cl_core_keys = {"NL[DG(R1_R2)]", "NL[DG(R3_R4)]", "DG(R1_R2)-OH", "DG(R3_R4)-OH", "NL[R3,R4]+Na", "NL[R1,R2]+Na"}
        cl_na_keys = {"C3H10NaO9P2"}
        cl_minus_keys = {
            "PA(R1/R2)-H", "PA(R3/R4)-H",
            "LPA(R1)-H3O", "LPA(R2)-H3O", "LPA(R3)-H3O", "LPA(R4)-H3O",
            "NL[DG(R1_R2)]", "NL[DG(R3_R4)]",
            "NL[R2]-2H2", "NL[R4]-2H2",
        }

        # BisMePA & BisMePG 头基与加合相关关键峰
        bismepa_na_keys = {"HO-P(OH)(OCH3)2+Na+", "[M+Na]-NaO-PO(OCH3)2", "[M+Na]-HO-PO(OCH3)2"}
        bismepa_nh4_keys = {"[M+NH4]-NH3-HO-PO(OCH3)2-R2KETENE", "[M+NH4]-NH3-HO-PO(OCH3)2-R1KETENE"}
        bismepg_core_keys = {"[M+(CH3)2NH2]-C2H7N-C5H13O6P"}

        # PS 头基与加合相关关键峰
        ps_core_keys = {"NL[PS]", "NL[PS]_lv3", "M-NHCH(CO2H)CH2", "M-NHCH(CO2H)CH2_lv3", "M-SERINE+H2O-H", "M-SERINE+H2O-H_lv3", "GP-H3O"}
        ps_na_keys = {"NL[PS,+Na]+H", "(PH-SER)+Na"}

        # Hex1Cer 头基与骨架相关关键峰
        hex1cer_core_keys = {"NL[G1]", "NL[G1,H2O]", "M-1Glcb", "NL[G,HCOOH]", "NL[G,CH3COOH]"}
        hex1cer_sph_keys = {"SPH(R1)-H2O", "SPH(R1)-2H2O", "SPH(R1)-H2O-CH2O"}
        hex1cer_loss_keys = {"NL[R2]", "NL[R2,H2O]", "NL[R2,2H2O]", "NL[R2,H2O,CH2O]"}

        # PE 头基与加合相关关键峰。
        azi_keys = {"NL[NH(CH2)2]", "NL[NH(CH2)2]_lv3"}
        pe_core_keys = {"NL[PE]", "NL[PE]_lv3", "PH(ETHANOLAMINE)-H", "PH(ETHANOLAMINE)-H_lv3", "C2H7NO4P", "C2H5NO3P", "PO3"}
        pe_support_keys = {"NL[PE,+K]+H", "NL[PE,+Li]+H", "NH3(CH2)2OH", "NH3(CH2)2OH_lv3"}
        pe_na_diag_keys = {"NL[PE,+Na]+H", "H3O4P1NA1", "(P-ETR)+Na"}
        pe_196_keys = {"M-FA1-FA2+H2O-H", "M-FA1-FA2+H2O-H_lv3", "M-R1-H", "M-R1-H_lv3"}
        pc_na_specific_keys = {
            "NL[PC,+Na]+H",
            "M+Na-N(CH3)3",
            "M+NA-N(CH3)3",
            "M+Na-PC",
            "M+NA-PC",
            "C2H5O4NaP",
            "C2H5O4NAP",
            "NL[LPC,+Na]+H",
        }
        pg_core_keys = {
            "NL[PG]",
            "NL[PG]_lv3",
            "M-CH2CH(OH)CH(OH)",
            "M-CH2CH(OH)CH(OH)_lv3",
            "GP-H3O",
            "PO3_lv3",
        }
        pg_nh4_keys = {"NL[PG,+NH4]+H"}
        pg_na_keys = {"NL[PG,+Na]+H", "(PH-GRO)+Na"}
        pg_h_keys = {"LPG(R1)+H", "LPG(R2)+H", "LPG(R1)-OH", "LPG(R2)-OH"}

        max_aziridine_abs_int = max(
            (m.intensity for m in matched if m.product_key in azi_keys),
            default=0.0,
        )
        aziridine_rel_int = (max_aziridine_abs_int / base_peak_intensity) if base_peak_intensity > 0 else 0.0
        has_aziridine = max_aziridine_abs_int > 0.0
        has_strong_aziridine = has_aziridine and aziridine_rel_int >= 0.05
        # +Na 的 PE 若缺失/弱响应 aziridine，降低其头基相关峰贡献，减少 +H -> +Na 漂移。
        pe_na_gate = 1.0 if has_strong_aziridine else (0.22 if has_aziridine else 0.06)

        def get_tiered_weight(m, base_max: float) -> float:
            # 取消上限后，过高权重(15x)会导致假阳性暴走。
            # 将 [1.0, 15.0] 的权重区间，线性映射压缩到合理的 [1.0, 3.0] 区间。
            return 1.0 + (base_max - 1.0) / 7.0

        def get_specificity_weight(m, *, base_max: float, **_kwargs) -> float:
            return 1.0 + (base_max - 1.0) / 7.0

        def get_weight(m) -> float:
            pkey = m.product_key
            pkey_u = pkey.upper()

            # Retain these matches for precursor reporting and candidate
            # recall, but an undissociated/adduct-switched molecule cannot
            # supply fragment intensity or class/chain diagnostic coverage.
            # This classification depends only on rule/adduct/product identity
            # and is safe for scalar aggregation and vector layout caches.
            if is_intact_ion_key(
                pkey, getattr(ctx.adduct_ion, 'ion_key', None)
            ) or (
                precursor_reference_mz is not None and m.charge == adduct_ion.charge
                and abs(float(m.theoretical_mz) - precursor_reference_mz) <= 1e-6
            ):
                return 0.0

            # PFAA identity ions and the Cer dehydrated-precursor pathway.
            #
            # PFAA and 1-deoxyCer can share a precursor formula after different
            # adduct interpretations.  The old energy-coverage score therefore
            # allowed the near-base-peak ``M-H2O`` of a Cer ``+H-H2O``
            # hypothesis to overwhelm several weaker but independent PFAA
            # diagnostic ions.  Following the reference-ion idea used by
            # rule-based spectrum generators, identity information determines
            # the weight while intensity remains evidence of reliability.
            #
            # This is evaluated inside the existing matched-ion aggregation:
            # no candidate is regenerated and no peak is matched a second time.
            if is_pfaa_class or is_cer_class:
                _identity_weight = _identity_reference_weight(
                    class_key=str(getattr(rule, "class_key", "") or ""),
                    adduct_key=(
                        ctx.adduct_ion.ion_key
                        if ctx.adduct_ion is not None
                        else None
                    ),
                    product_key=pkey,
                    intensity=float(m.intensity),
                    base_peak_intensity=float(base_peak_intensity),
                )
                if _identity_weight is not None:
                    return _identity_weight

            # PC 家族特异性特征加权
            if is_pc_family:
                if "(P-Cho)+H" in pkey:
                    return get_tiered_weight(m, 15.0)
                if "C5H14N1O1" in pkey or "C5H12N" in pkey or "C2H6O4P" in pkey:
                    return get_specificity_weight(
                        m,
                        base_max=8.0,
                        low_ri=0.03,
                        high_ri=0.08,
                        mid_scale=0.60,
                        low_floor=1.0,
                    )
                if "R1" in pkey or "R2" in pkey:
                    return get_specificity_weight(
                        m,
                        base_max=10.0,
                        low_ri=0.03,
                        high_ri=0.08,
                        mid_scale=0.60,
                        low_floor=1.0,
                    )
                if is_na:
                    # +Na 下仅把真正的 +Na 诊断峰当高特异，避免 +H 谱被泛化到 +Na。
                    if pkey in pc_na_specific_keys or "NL[PC,+NA]+H" in pkey_u:
                        return get_specificity_weight(
                            m,
                            base_max=15.0,
                            low_ri=0.05,
                            high_ri=0.15,
                            mid_scale=0.35,
                            low_floor=0.8,
                        )
                    if "N(CH3)3" in pkey or "NL[PC]" in pkey or "NL[PC" in pkey or "C3H9N" in pkey:
                        return get_specificity_weight(
                            m,
                            base_max=6.0,
                            low_ri=0.02,
                            high_ri=0.05,
                            mid_scale=0.40,
                            low_floor=0.6,
                        )
                elif ctx.adduct_ion is not None and ctx.adduct_ion.ion_key == "+H":
                    if "NL[PC,+H,H2O]" in pkey or "M+H-PC" in pkey:
                        return get_tiered_weight(m, 15.0)
                elif is_minus_h or (ctx.adduct_ion is not None and ctx.adduct_ion.ion_key in {"+CH3COO", "+HCOO", "-CH3"}):
                    if "CH3" in pkey or "(P-CHO)" in pkey:
                        return get_tiered_weight(m, 15.0)
                if is_lpc_class:
                    if "H2O" in pkey or "NL[18" in pkey or pkey.startswith("M-H2O"):
                        return get_tiered_weight(m, 10.0)

            # SM特异性骨架与侧链丢失特征加权
            if is_sm_class:
                if is_na:
                    # 对于+Na，强烈依赖头基丢失和三甲胺丢失
                    if pkey.startswith("NL[C3H9N]") or pkey.startswith("NL[PC]"):
                        return get_tiered_weight(m, 15.0)
                else:
                    # 对于+H，强烈依赖184
                    if "(P-Cho)+H" in pkey:
                        return get_tiered_weight(m, 15.0)
                # 子类特异性的SPH骨架，极高权重区分d18:0, d18:1等
                if pkey.startswith("SPH(R1)"):
                    return get_tiered_weight(m, 15.0)
                if pkey.startswith("NL[R2]") or pkey.startswith("M-FA") or pkey.startswith("M-CH3-FA"):
                    return get_tiered_weight(m, 10.0)

            # PG 家族特异性：强调头基与加合诊断峰，抑制被 PC/LBPA 抢占。
            if is_pg_class:
                if is_na:
                    if pkey in pg_na_keys:
                        return get_specificity_weight(
                            m,
                            base_max=16.0,
                            low_ri=0.05,
                            high_ri=0.15,
                            mid_scale=0.50,
                            low_floor=0.8,
                        )
                    if pkey in pg_core_keys:
                        return get_specificity_weight(
                            m,
                            base_max=10.0,
                            low_ri=0.03,
                            high_ri=0.08,
                            mid_scale=0.60,
                            low_floor=1.0,
                        )
                elif ctx.adduct_ion is not None and ctx.adduct_ion.ion_key == "+NH4":
                    if pkey in pg_nh4_keys:
                        return get_specificity_weight(
                            m,
                            base_max=18.0,
                            low_ri=0.05,
                            high_ri=0.15,
                            mid_scale=0.50,
                            low_floor=0.8,
                        )
                    if pkey in pg_core_keys:
                        return get_specificity_weight(
                            m,
                            base_max=12.0,
                            low_ri=0.03,
                            high_ri=0.08,
                            mid_scale=0.60,
                            low_floor=1.0,
                        )
                elif ctx.adduct_ion is not None and ctx.adduct_ion.ion_key == "+H":
                    if pkey in pg_h_keys:
                        return get_specificity_weight(
                            m,
                            base_max=12.0,
                            low_ri=0.03,
                            high_ri=0.08,
                            mid_scale=0.60,
                            low_floor=1.0,
                        )
                    if pkey in pg_core_keys:
                        return get_specificity_weight(
                            m,
                            base_max=10.0,
                            low_ri=0.03,
                            high_ri=0.08,
                            mid_scale=0.60,
                            low_floor=1.0,
                        )
                elif is_minus_h:
                    if pkey in {"M-FA1-FA2+H2O-H", "M-FA1-FA2+H2O-H_lv3", "PA(R1/R2)-H", "PO3_lv3"}:
                        return get_tiered_weight(m, 12.0)
                # 通用保底：只要命中 PG 核心头基，也给予温和提权。
                if pkey in pg_core_keys:
                    return get_tiered_weight(m, 8.0)

            # PE 家族特异性：与 PC 的头基峰权重拉平，并对 +Na 引入证据门控。
            if is_pe_class:
                # PE(-H) 的关键阴离子峰保持增强。
                if is_minus_h and (pkey in pe_196_keys or pkey in pe_core_keys):
                    return get_tiered_weight(m, 15.0)
                if pkey.startswith("SPH(R1)"):
                    return get_tiered_weight(m, 15.0)

                if is_na:
                    if pkey in azi_keys:
                        return get_specificity_weight(
                            m,
                            base_max=15.0,
                            low_ri=0.05,
                            high_ri=0.15,
                            mid_scale=0.50,
                            low_floor=0.8,
                        )
                    if pkey in pe_na_diag_keys or pkey in pe_core_keys:
                        _w = get_specificity_weight(
                            m,
                            base_max=12.0,
                            low_ri=0.05,
                            high_ri=0.15,
                            mid_scale=0.45,
                            low_floor=0.6,
                        )
                        return max(0.2, _w * pe_na_gate)
                    if pkey in pe_support_keys:
                        _w = get_specificity_weight(
                            m,
                            base_max=10.0,
                            low_ri=0.02,
                            high_ri=0.05,
                            mid_scale=0.40,
                            low_floor=0.5,
                        )
                        return max(0.2, _w * pe_na_gate)
                else:
                    if pkey in pe_core_keys or pkey in azi_keys:
                        return get_specificity_weight(
                            m,
                            base_max=15.0,
                            low_ri=0.03,
                            high_ri=0.08,
                            mid_scale=0.60,
                            low_floor=1.0,
                        )
                    if pkey in pe_support_keys:
                        return get_specificity_weight(
                            m,
                            base_max=10.0,
                            low_ri=0.02,
                            high_ri=0.05,
                            mid_scale=0.40,
                            low_floor=0.8,
                        )

            # PS 家族特异性
            if is_ps_class:
                if is_na:
                    if pkey in ps_na_keys:
                        return get_specificity_weight(
                            m,
                            base_max=16.0,
                            low_ri=0.05,
                            high_ri=0.15,
                            mid_scale=0.50,
                            low_floor=0.8,
                        )
                    if pkey in ps_core_keys:
                        return get_specificity_weight(
                            m,
                            base_max=12.0,
                            low_ri=0.03,
                            high_ri=0.08,
                            mid_scale=0.60,
                            low_floor=1.0,
                        )
                elif is_minus_h:
                    if "M-SERINE" in pkey or "NL[R1]" in pkey or "NL[R2]" in pkey:
                        return get_tiered_weight(m, 15.0)
                    if "FA1-FA2" in pkey or pkey in ps_core_keys:
                        return get_tiered_weight(m, 12.0)
                else:
                    if pkey in ps_core_keys:
                        return get_tiered_weight(m, 15.0)
                if pkey.startswith("LPS(R") or pkey.startswith("LPA(R"):
                    return get_tiered_weight(m, 12.0)
                if "R1" in pkey or "R2" in pkey:
                    return get_tiered_weight(m, 10.0)

            # Cer 特异性：增强鞘氨醇骨架特征离子（如 m/z=264.27 的 SPH(R1) 离子），强化区分鞘氨醇与植物鞘氨醇等异构体
            if is_cer_class:
                if pkey.startswith("SPH(R1)"):
                    return get_tiered_weight(m, 15.0)
                if pkey in {"FRAG[R1]-H", "NL[R1]", "NL[R1,H2]", "NL[R1,H2O]"}:
                    return get_tiered_weight(m, 12.0)
                if "FAMIDE(R2)" in pkey or pkey.startswith("R2-"):
                    return get_tiered_weight(m, 10.0)

            # Hex1Cer 特异性
            if is_hex1cer_class:
                if pkey in hex1cer_core_keys:
                    return get_tiered_weight(m, 15.0)
                if pkey in hex1cer_sph_keys or pkey.startswith("SPH(R1)"):
                    return get_tiered_weight(m, 15.0)
                if pkey in hex1cer_loss_keys or pkey.startswith("NL[R2"):
                    return get_tiered_weight(m, 10.0)
                if "R2" in pkey:
                    return get_tiered_weight(m, 10.0)

            # CL 特异性
            if is_cl_class:
                if pkey in cl_core_keys:
                    return get_tiered_weight(m, 15.0)
                if is_na and pkey in cl_na_keys:
                    return get_tiered_weight(m, 15.0)
                if (is_minus_h or (ctx.adduct_ion is not None and ctx.adduct_ion.charge < 0)) and pkey in cl_minus_keys:
                    return get_tiered_weight(m, 15.0)

            # BisMePA 特异性
            if is_bismepa_class:
                if is_na:
                    if pkey in bismepa_na_keys:
                        return get_tiered_weight(m, 15.0)
                    if "HO-PO(OCH3)2" in pkey or "NaO-PO(OCH3)2" in pkey:
                        return get_tiered_weight(m, 12.0)
                elif ctx.adduct_ion is not None and ctx.adduct_ion.ion_key == "+NH4":
                    if pkey in bismepa_nh4_keys:
                        return get_tiered_weight(m, 15.0)
                    if "HO-PO(OCH3)2" in pkey:
                        return get_tiered_weight(m, 12.0)

            # BisMePG 特异性
            if is_bismepg_class:
                if pkey in bismepg_core_keys:
                    return get_tiered_weight(m, 15.0)

            return 1.0

        # recalculate group_counts["matched_targets"] correctly
        g2obs = {}
        for m in matched:
            pi = product_by_key.get(m.product_key)
            if pi is None: continue
            gk = (int(pi.level or 0), str(pi.category or ""))
            if gk not in g2obs:
                g2obs[gk] = {}
            obs_key = round(float(m.observed_mz), 4)
            w = get_weight(m)
            g2obs[gk][obs_key] = max(g2obs[gk].get(obs_key, 0.0), w)

        for gk, obs_dict in g2obs.items():
            if gk not in group_counts:
                group_counts[gk] = {"total_targets": 0.0, "matched_targets": 0.0, "intensity_fraction": 0.0}
            group_counts[gk]["matched_targets"] = sum(obs_dict.values())

        # Identify the true intensity covered by non-redundant peaks (strictly physical intensity, without multiplier)
        uniq: dict[float, float] = {}
        for m in matched:
            if is_intact_ion_key(m.product_key, getattr(ctx.adduct_ion, 'ion_key', None)):
                continue
            key = round(float(m.observed_mz), 9)
            uniq[key] = max(float(uniq.get(key, 0.0)), float(m.intensity))
        matched_I = min(total_I, sum(uniq.values()))
        intensity_fraction = (matched_I / total_I) if total_I > 0 else 0.0

        # id_score is now strictly the energy explained ratio (intensity_fraction), avoiding total_targets penalty
        id_score = intensity_fraction

        # intensity_score is kept for downstream API payload compatibility
        intensity_score = intensity_fraction ** 0.5

        # Add per-group intensity fraction
        if total_I > 0 and matched:
            g2peaks: dict[tuple[int, str], dict[float, float]] = {}
            for m in matched:
                pi = product_by_key.get(m.product_key)
                if pi is None: continue
                gk = (int(pi.level or 0), str(pi.category or ""))
                if gk not in g2peaks: g2peaks[gk] = {}
                key = round(float(m.observed_mz), 9)
                g2peaks[gk][key] = max(float(g2peaks[gk].get(key, 0.0)), float(m.intensity))
            for gk, mp in g2peaks.items():
                group_counts.setdefault(gk, {"total_targets": 0.0, "matched_targets": 0.0, "intensity_fraction": 0.0})
                group_counts[gk]["intensity_fraction"] = min(1.0, float(sum(mp.values()) / total_I))

        # Precompute per-group coverage; also remove internal temp fields.
        for gk, d in group_counts.items():
            d.pop("_obs_mz_set", None)  # remove temp dedup set before passing downstream
            d.pop("_theo_mz_set", None)
            tt = float(d.get("total_targets", 0.0))
            mt = float(d.get("matched_targets", 0.0))
            d["coverage"] = (mt / tt) if tt > 0 else 0.0

        total_score, strict_breakdown = _strict_total_score(
            id_score=id_score,
            intensity_score=float(intensity_score),
            group_stats=group_counts,
        )

        # MG/DG/TG use one path-aware score built from the ions already
        # matched above.  This replaces legacy per-ion weights, chained
        # multipliers and the later local reranker.
        final_total_score = float(total_score)
        if should_apply_neutral_lipid_rules(rule.class_key, rule.subclass_key):
            final_total_score, neutral_path_evidence = compute_neutral_lipid_path_score(
                rule=rule,
                matched=matched,
                variables_sub_key=variables_sub_key,
                adduct_key=(ctx.adduct_ion.ion_key if ctx.adduct_ion is not None else None),
                base_peak_intensity=float(base_peak_intensity),
                total_ms2_intensity=float(total_I),
                molecular_peak_mzs=[m.observed_mz for m in matched if get_weight(m) == 0.0],
            )
            strict_breakdown = dict(strict_breakdown)
            strict_breakdown["neutral_path_evidence"] = neutral_path_evidence.as_dict()

        matched_sorted = sorted(matched, key=lambda x: (-x.intensity, abs(x.ppm_error)))
        _ev_ctx = None
        if evidence_observer is not None:
            if hasattr(evidence_observer, "build_context"):
                _ev_ctx = evidence_observer.build_context()
            else:
                _ev_ctx = evidence_observer

        score = RuleMs2Score(
            rule=rule,
            matched_ions=matched_cnt,
            total_theoretical_ions=total_targets,
            id_score=id_score,
            intensity_fraction=float(intensity_fraction),
            intensity_score=float(intensity_score),
            total_score=final_total_score,
            candidate_sum_c=(int(sum_c) if sum_c is not None else None),
            candidate_sum_u=(int(sum_u) if sum_u is not None else None),
            variables_sub_key=(dict(variables_sub_key) if variables_sub_key else None),
            variables_modifications=(dict(variables_modifications) if variables_modifications else None),
            candidate_smiles=candidate_smiles,
            isotope_labels=(dict(isotope_labels) if isotope_labels else None),
            strict_scoring=strict_breakdown,
            matched=tuple(matched_sorted),
            _evidence_context=_ev_ctx,
        )
        if aggregation_cache is not None and aggregation_key is not None:
            aggregation_cache[aggregation_key] = score
        return score

    # If no variables needed, keep existing behavior.
    if not needed_vars:
        return _score_with_vars(variables)

    # Total-composition candidates intentionally omit R1/R2/... bindings.
    # Score their chain-independent targets once; do not enumerate arbitrary
    # positional decompositions of sum_c/sum_u.
    if composition_only:
        return _score_with_vars(variables)

    # Precursor enumeration already resolved every positional substituent for
    # exact candidates, including keys such as ``22:0CHO`` that cannot be
    # parsed by the legacy ``C:U`` converter below.  Exact masses/SMILES take
    # precedence in expression evaluation, so re-enumerating a dummy chain
    # composition is both unnecessary and very expensive for large modified
    # CL rules.
    _has_complete_masses = bool(variables_mass) and all(
        name in variables_mass for name in needed_vars
    )
    if _has_complete_masses or _has_complete_smiles_bindings(
        needed_vars, variables_smiles
    ):
        return _score_with_vars(variables)

    # OPTIMIZATION: If variables_sub_key provides all needed variables, convert to formula
    # and skip enumeration entirely.
    if variables_sub_key and all(v in variables_sub_key for v in needed_vars):
        # All needed variables are provided via sub_key (e.g., '18:1', '18:2')
        # Convert sub_key to formula format
        from .chain_enum import fa_residue_formula

        expr_joined = "\n".join((p.expression or "") for p in (rule.product_ions or ()))
        converted_vars = {}

        try:
            for var_name in needed_vars:
                sub_key = variables_sub_key[var_name]
                # Parse sub_key like "18:1" to get C and U
                parts = sub_key.split(':')
                if len(parts) == 2:
                    c = int(parts[0])
                    u = int(parts[1])
                    # Convert to formula using the same logic as enumeration
                    converted_vars[var_name] = _var_formula_for_expression(expr_joined, var_name, c, u)
        except (ValueError, KeyError, IndexError):
            # Conversion failed, fall back to normal enumeration
            pass
        else:
            # Successfully converted all variables, use them directly
            return _score_with_vars(converted_vars)

    # Merge caller-provided variables (if any) as fixed bindings.
    fixed_vars = dict(variables or {})
    expr_joined = "\n".join((p.expression or "") for p in (rule.product_ions or ()))

    # Apply rule-level doubleBondCondition constraints during chain enumeration.
    # If a chain has carbon count `c` listed in this table, then u must satisfy
    # u <= max_db_by_c[c].
    max_db_by_c: dict[int, int] | None = None
    if getattr(rule, "double_bond_limits", None):
        tmp = {int(x.c_index): int(x.max_db) for x in rule.double_bond_limits if int(x.c_index) > 0}
        if tmp:
            max_db_by_c = tmp

    # A/B strategy selection
    use_input = chain_mode in (ChainMode.AUTO, ChainMode.INPUT) and (sum_c is not None and sum_u is not None)
    use_library = chain_mode in (ChainMode.AUTO, ChainMode.LIBRARY) and not use_input

    candidates: list[Mapping[str, str]] = []
    if use_input:
        comps = enumerate_chain_compositions(
            n_chains=len(needed_vars),
            sum_c=int(sum_c),
            sum_u=int(sum_u),
            max_db_by_c=max_db_by_c,
            max_combinations=max_chain_combinations,
        )
        for tup in comps:
            vmap = dict(fixed_vars)
            try:
                for var_name, (c, u) in zip(needed_vars, tup):
                    # Use expression-aware heuristic to pick neutral vs residue formula.
                    # This helps common patterns like `${R1}O + $AI` and also bare `${R1}`.
                    vmap[var_name] = _var_formula_for_expression(expr_joined, var_name, c, u)
            except ValueError:
                # Skip invalid chain composition (e.g. negative H in formula).
                continue
            candidates.append(vmap)
    elif use_library:
        # Library-range enumeration can explode. We apply strict caps:
        # - If n_chains == 1, we don't need splits; just iterate sc/su ranges directly.
        # - Otherwise, iterate a limited number of (sc,su) pairs bounded by max_chain_combinations.

        n_needed = len(needed_vars)
        min_sc = rule.min_sum_c if rule.min_sum_c is not None else 2 * n_needed
        max_sc = rule.max_sum_c if rule.max_sum_c is not None else 30 * n_needed
        min_su = rule.min_sum_u if rule.min_sum_u is not None else 0
        max_su = rule.max_sum_u if rule.max_sum_u is not None else 12 * n_needed

        if n_needed == 1:
            # Enumerate directly; keep bounded by max_chain_combinations.
            for sc in range(min_sc, max_sc + 1):
                for su in range(min_su, max_su + 1):
                    if len(candidates) >= max_chain_combinations:
                        break
                    if sc <= 0 or su < 0:
                        continue
                    if 2 * sc - 2 * su < 0:
                        continue
                    vmap = dict(fixed_vars)
                    try:
                        vmap[needed_vars[0]] = _var_formula_for_expression(expr_joined, needed_vars[0], sc, su)
                    except ValueError:
                        continue
                    candidates.append(vmap)
                if len(candidates) >= max_chain_combinations:
                    break
        else:
            # Bound the number of (sc,su) pairs we try.
            max_pairs = max(10, max_chain_combinations // 10)
            pairs_tried = 0
            for sc in range(min_sc, max_sc + 1):
                # Upper-bound pruning: if a given (sc,su) is impossible under
                # doubleBondCondition limits, skip without calling enumerator.
                su_upper = _max_total_unsaturation_upper_bound(
                    n_chains=n_needed,
                    sum_c=sc,
                    min_c_per_chain=2,
                    max_db_by_c=max_db_by_c,
                )
                for su in range(min_su, max_su + 1):
                    if pairs_tried >= max_pairs or len(candidates) >= max_chain_combinations:
                        break
                    if su > su_upper:
                        continue
                    pairs_tried += 1
                    comps = enumerate_chain_compositions(
                        n_chains=n_needed,
                        sum_c=sc,
                        sum_u=su,
                        max_db_by_c=max_db_by_c,
                        max_combinations=max(20, max_chain_combinations // 50),
                    )
                    for tup in comps:
                        if len(candidates) >= max_chain_combinations:
                            break
                        vmap = dict(fixed_vars)
                        try:
                            for var_name, (c, u) in zip(needed_vars, tup):
                                vmap[var_name] = _var_formula_for_expression(expr_joined, var_name, c, u)
                        except ValueError:
                            continue
                        candidates.append(vmap)
                if pairs_tried >= max_pairs or len(candidates) >= max_chain_combinations:
                    break

    if not candidates:
        # Can't enumerate; fall back to fixed vars only.
        return _score_with_vars(fixed_vars)

    best: RuleMs2Score | None = None
    for vmap in candidates:
        s = _score_with_vars(vmap)
        if best is None or (s.total_score, s.id_score, s.matched_ions) > (
            best.total_score,
            best.id_score,
            best.matched_ions,
        ):
            best = s
    return best if best is not None else _score_with_vars(fixed_vars)


def score_rule_candidates_by_ms2(*args, **kwargs):
    """Lazy public bridge to the optional batch scorer.

    The implementation lives in ``batch_ms2`` to keep NumPy optional and to
    avoid mixing the vector front-end with the original scalar formulas.
    ``None`` means the caller must use :func:`score_rule_by_ms2` unchanged.
    """

    from .batch_ms2 import score_rule_candidates_by_ms2 as _batch_score

    return _batch_score(*args, **kwargs)
