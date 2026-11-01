from __future__ import annotations

from dataclasses import dataclass, asdict
from typing import Any, Iterable, Optional

from .model import DatabaseCondition, LipidIonCondition


@dataclass(frozen=True)
class MatchInput:
    """Input for matching.

    - class_key: lipid class key, e.g. "FA"
    - adduct: adduct ion key used for precursor, e.g. "-H" or "+H"
    """

    class_key: str
    adduct: Optional[str] = None


@dataclass(frozen=True)
class RuleMatch:
    rule: LipidIonCondition
    score: float = 1.0
    reason: str = ""


def match_rules(db: DatabaseCondition, inp: MatchInput) -> list[RuleMatch]:
    matches: list[RuleMatch] = []

    for rule in db.lipid_ion_conditions:
        if rule.class_key != inp.class_key:
            continue

        if inp.adduct is not None and rule.adduct_ion_conditions:
            # adduct_ion_conditions entries may be semicolon-joined (e.g. "+H;+Na").
            # Split each entry before checking membership.
            allowed: set[str] = set()
            for cond in rule.adduct_ion_conditions:
                for tok in (cond or "").split(";"):
                    tok = tok.strip()
                    if tok:
                        allowed.add(tok)
            if inp.adduct not in allowed:
                continue

        matches.append(RuleMatch(rule=rule, reason="basic constraints satisfied"))

    return matches


def explain_rule(rule: LipidIonCondition) -> dict[str, Any]:
    return {
        "class_key": rule.class_key,
        "subclass_key": rule.subclass_key,
        "subclass_name": rule.subclass_name,
        "class_name": getattr(rule, 'tname', None),
        "group": getattr(rule, 'group', None),
        "base_structure": getattr(rule, 'base_structure', None),
        "substituent_targets": [asdict(t) for t in getattr(rule, 'substituent_targets', [])],
        "evidence_conditions": [asdict(c) for c in getattr(rule, 'evidence_conditions', [])],
        "sum_c": [rule.min_sum_c, rule.max_sum_c],
        "sum_u": [rule.min_sum_u, rule.max_sum_u],
        "adducts": list(rule.adduct_ion_conditions),
        "product_ions": [
            {
                "product_key": pi.product_key,
                "category": pi.category,
                "level": pi.level,
                "charge": pi.charge,
                "expression": pi.expression,
                "name": pi.name,
                "parent_key": pi.parent_key,
                "ion_filter": pi.ion_filter,
                "sub_mod_filter": pi.sub_mod_filter,
                "sub_key_filter": pi.sub_key_filter,
            }
            for pi in rule.product_ions
        ],
    }


def pick_best(matches: Iterable[RuleMatch]) -> RuleMatch | None:
    best: RuleMatch | None = None
    for m in matches:
        if best is None or m.score > best.score:
            best = m
    return best
