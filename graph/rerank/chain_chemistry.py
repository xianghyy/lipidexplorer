"""Chain Chemistry Feature Extraction for Candidate Reranking.

Extracts chemical descriptors from lipid chain notation without assuming sn1/sn2 positions.
Guarantees permutation consistency and prevents graph isomorphism on tied candidates.
"""
from __future__ import annotations

import re
from typing import Any
import torch
from torch import Tensor

CHAIN_FEATURE_DIM = 10

# Precompiled regex for chain parsing
_C_DB_PATTERN = re.compile(r"(\d+):(\d+)")


def parse_chain_string(chain_str: str) -> dict[str, float]:
    """Parse lipid chain string into structured chemical descriptors.

    Supports:
    - Standard acyl chains: 16:0, 18:1, 20:4, etc.
    - Sphingoid bases: d18:1, t18:0, m18:1, etc.
    - Alkyl ethers: O-16:0, O-18:1, etc.
    - Plasmalogens / alkenyl ethers: P-16:0, P-18:0, etc.
    - Aldehydes: 16:0CHO, 18:1CHO, etc.
    - Dicarboxylic acids: 16:0COOH, 9:0COOH, etc.
    Unsupported named chains return parse_valid=0; their structure is not inferred.
    """
    s = str(chain_str).strip()
    if not s:
        return {
            "carbon": 0.0,
            "double_bonds": 0.0,
            "is_acyl": 0.0,
            "is_sphingoid": 0.0,
            "is_ether_alkyl": 0.0,
            "is_ether_alkenyl": 0.0,
            "is_dicarboxyl": 0.0,
            "is_aldehyde": 0.0,
            "hydroxyl_count": 0.0,
            "parse_valid": 0.0,
        }

    carbon = 0.0
    double_bonds = 0.0
    is_sphingoid = 0.0
    is_ether_alkyl = 0.0
    is_ether_alkenyl = 0.0
    is_dicarboxyl = 0.0
    is_aldehyde = 0.0
    is_acyl = 1.0  # Default ester / free fatty acyl
    hydroxyl_count = 0.0

    # 1. Ether prefixes
    if s.startswith("O-") or s.startswith("o-"):
        is_ether_alkyl = 1.0
        is_acyl = 0.0
        s = s[2:]
    elif s.startswith("P-") or s.startswith("p-"):
        is_ether_alkenyl = 1.0
        is_acyl = 0.0
        s = s[2:]

    # 2. Sphingoid prefixes: d (dihydroxy), t (trihydroxy), m (monohydroxy)
    if s.startswith(("d", "t", "m")) and len(s) > 1 and s[1].isdigit():
        hydroxyl_count = float({"m": 1, "d": 2, "t": 3}[s[0]])
        is_sphingoid = 1.0
        is_acyl = 0.0
        s = s[1:]

    # 3. Functional suffixes: COOH, CHO
    if s.endswith("COOH"):
        is_dicarboxyl = 1.0
        is_acyl = 0.0
        s = s[:-4]
    elif s.endswith("CHO"):
        is_aldehyde = 1.0
        is_acyl = 0.0
        s = s[:-3]

    if re.fullmatch(r"\d+:\d+[ep]", s):
        is_acyl = 0.0
        is_ether_alkyl = float(s.endswith("e"))
        is_ether_alkenyl = float(s.endswith("p"))
        s = s[:-1]

    # 4. Extract C:DB pattern
    m = _C_DB_PATTERN.fullmatch(s)
    if m:
        carbon = float(m.group(1))
        double_bonds = float(m.group(2))
    else:
        try:
            from .subkey_chemistry_db import lookup_subkey_chemistry
        except ImportError:
            try:
                from subkey_chemistry_db import lookup_subkey_chemistry
            except ImportError:
                lookup_subkey_chemistry = None
        if lookup_subkey_chemistry is not None:
            raw_s = str(chain_str).strip()
            info = lookup_subkey_chemistry(raw_s) or lookup_subkey_chemistry(s)
            if info is not None:
                p_lk, c_lk, db_lk, ox_lk = info
                return {
                    "carbon": float(c_lk),
                    "double_bonds": float(db_lk),
                    "is_acyl": 1.0 if not p_lk else 0.0,
                    "is_sphingoid": 1.0 if p_lk in ("d", "t", "m") else 0.0,
                    "is_ether_alkyl": 1.0 if p_lk == "O-" else 0.0,
                    "is_ether_alkenyl": 1.0 if p_lk == "P-" else 0.0,
                    "is_dicarboxyl": 1.0 if raw_s.endswith("COOH") else 0.0,
                    "is_aldehyde": 1.0 if raw_s.endswith("CHO") else 0.0,
                    "hydroxyl_count": float(ox_lk),
                    "parse_valid": 1.0,
                }
        # Never invent a carbon number for an unsupported chemical name.
        return parse_chain_string("")

    return {
        "carbon": carbon,
        "double_bonds": double_bonds,
        "is_acyl": is_acyl,
        "is_sphingoid": is_sphingoid,
        "is_ether_alkyl": is_ether_alkyl,
        "is_ether_alkenyl": is_ether_alkenyl,
        "is_dicarboxyl": is_dicarboxyl,
        "is_aldehyde": is_aldehyde,
        "hydroxyl_count": hydroxyl_count,
        "parse_valid": 1.0,
    }


def extract_chain_features(chain_str: str) -> list[float]:
    """Convert supported chain notation into ten normalized descriptors."""
    desc = parse_chain_string(chain_str)
    return [
        desc["carbon"] / 30.0,
        desc["double_bonds"] / 6.0,
        desc["is_acyl"],
        desc["is_sphingoid"],
        desc["is_ether_alkyl"],
        desc["is_ether_alkenyl"],
        desc["is_dicarboxyl"],
        desc["is_aldehyde"],
        desc["hydroxyl_count"] / 3.0,
        desc["parse_valid"],
    ]


def extract_candidate_chain_features(
    candidate_bindings: dict[str, Any] | None,
    chain_names: list[str],
) -> Tensor:
    """Extract [num_chains, 10] float32 tensor for candidate R nodes."""
    if not chain_names:
        return torch.zeros((0, CHAIN_FEATURE_DIM), dtype=torch.float32)

    bindings = candidate_bindings or {}
    features = []
    for c_name in chain_names:
        chain_val = bindings.get(c_name, "")
        features.append(extract_chain_features(str(chain_val)))

    return torch.tensor(features, dtype=torch.float32)
