"""Canonical lipid identity and CSA normalizer for LipidExplorer.

Reuses the established project canonicalization rules from LipidExplorer.eva.eval_stats_v2:
- parse_lipid_group_key
- _infer_gt_subclass
- _normalize_subclass
- CLASS_SYNONYMS
"""
from __future__ import annotations

import re
from dataclasses import dataclass
from typing import Any, Tuple

from LipidExplorer.eva.eval_stats_v2 import (
    CLASS_SYNONYMS,
    _SINGLE_SUBCLASS,
    _infer_gt_subclass,
    _normalize_subclass,
    parse_lipid_group_key,
)

# Standardize libraryadd class mappings
# In libraryadd.xml:
# AcCa -> CAR, Co -> CoQ
LIBRARY_CLASS_MAP = {
    "AcCa": "CAR",
    "AcCa-D9": "CAR[D9]",
    "Co": "CoQ",
    "Hex1Cer": "HexCer",
    "SPH": "SPB",
    "Ch": "FC",
    "ChE": "CE",
    "cPA": "CPA",
    "d5-DG": "DG[D5]",
    "d5-TG": "TG[D5]",
}


@dataclass(frozen=True)
class CanonicalTruth:
    """Standardized scientific ground-truth metadata."""

    raw_lipid_group_key: str
    raw_lipid_id: str
    raw_subclass_name: str
    original_grade: str

    parsed_class_key: str
    parsed_contents: str
    parsed_adduct: str

    truth_class_key: str          # Canonicalized for libraryadd.xml (e.g. CAR, CoQ)
    truth_subclass_key: str       # Canonicalized subclassKey (e.g. Fatty acyl carnitines)
    truth_adduct: str             # Canonicalized adduct (e.g. +H, +Na, +NH4)
    truth_csa_key: Tuple[str, str, str]  # (class_key, subclass_key, adduct)

    molecule_group_id: str        # Canonical lipid molecular identity without adduct: Class(contents)


def canonicalize_ground_truth(gt_dict: dict[str, Any]) -> CanonicalTruth:
    """Canonicalize raw ground_truth dictionary into standardized representation.
    
    Args:
        gt_dict: dictionary with keys lipid_group_key, lipid_id, subclass_name, original_grade
    Returns:
        CanonicalTruth instance
    """
    lgk = str(gt_dict.get("lipid_group_key", "") or "").strip()
    lid = str(gt_dict.get("lipid_id", "") or lgk).strip()
    sc_name = str(gt_dict.get("subclass_name", "") or "").strip()
    grade = str(gt_dict.get("original_grade", "A") or "A").strip()

    ck, contents, adduct = parse_lipid_group_key(lgk)
    if ck is None:
        raise ValueError(f"Failed to parse lipid_group_key: '{lgk}'")

    inferred_subclass = _infer_gt_subclass(ck, contents)
    if inferred_subclass is None:
        raise ValueError(f"Failed to infer subclass for class '{ck}' contents '{contents}'")

    # Canonicalize class for libraryadd.xml
    canon_class = LIBRARY_CLASS_MAP.get(ck, CLASS_SYNONYMS.get(ck, ck))

    # Canonicalize subclass (strip non-breaking space)
    canon_subclass = inferred_subclass.replace("\xa0", " ").strip()

    # Canonicalize adduct
    canon_adduct = adduct.strip() if adduct else "+H"

    # Molecule group: Class(contents)
    # E.g. CAR(15:0), PC(34:2), PE(38:1)
    mol_group = f"{canon_class}({contents})"

    csa_key = (canon_class, canon_subclass, canon_adduct)

    return CanonicalTruth(
        raw_lipid_group_key=lgk,
        raw_lipid_id=lid,
        raw_subclass_name=sc_name,
        original_grade=grade,
        parsed_class_key=ck,
        parsed_contents=contents,
        parsed_adduct=adduct,
        truth_class_key=canon_class,
        truth_subclass_key=canon_subclass,
        truth_adduct=canon_adduct,
        truth_csa_key=csa_key,
        molecule_group_id=mol_group,
    )
