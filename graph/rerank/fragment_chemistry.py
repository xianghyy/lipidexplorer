"""Fragment Chemistry Feature Extraction for Candidate Reranking.

Injects mass spectrometry chemical semantics:
- Diagnostic headgroup ions vs. chain diagnostic ions vs. neutral loss ions
- Precursor adduct derivatives
- Parent-child fragmentation relationships
- Rulelib category and level semantics
"""
from __future__ import annotations

import os
from pathlib import Path
from typing import Any
import xml.etree.ElementTree as ET
import torch
from torch import Tensor

# Cached XML product ion lookup: (class_key, product_key) -> (category, level)
_LIBRARY_LOOKUP: dict[tuple[str, str], tuple[str, str]] | None = None
_STANDALONE_LOOKUP: dict[str, tuple[str, str]] | None = None

# Known headgroup / lipid class diagnostic tokens
_HEADGROUP_TOKENS = (
    "Cho", "PC", "PE", "PI", "PG", "PS", "PA", "Sph", "Cer", "Hex",
    "diag_", "C2H6O4P", "C5H14N", "H3O4P", "C2H7NO4P", "SERINE", "INOSITOL",
    "GLYCEROL", "ETHANOLAMINE", "CHOLINE"
)

# Known neutral loss markers
_NEUTRAL_LOSS_TOKENS = (
    "NL[", "NL(", "NL_", "-H2O", "-NH3", "-CO2", "-CH3", "-HCOOH",
    "-CH3COOH", "-H3PO4", "-HPO3"
)


def load_library_product_ions(xml_path: str | Path | None = None) -> tuple[
    dict[tuple[str, str], tuple[str, str]],
    dict[str, tuple[str, str]]
]:
    """Load productIon metadata (category, level) from libraryadd.xml into memory."""
    global _LIBRARY_LOOKUP, _STANDALONE_LOOKUP
    if _LIBRARY_LOOKUP is not None and _STANDALONE_LOOKUP is not None:
        return _LIBRARY_LOOKUP, _STANDALONE_LOOKUP

    class_lookup: dict[tuple[str, str], tuple[str, str]] = {}
    standalone_lookup: dict[str, tuple[str, str]] = {}

    candidate_paths = []
    if xml_path:
        candidate_paths.append(Path(xml_path))
    candidate_paths.extend([
        Path("libraryadd.xml"),
        Path("/data1/xiahy/software/libraryadd.xml"),
        Path(__file__).resolve().parent.parent.parent / "libraryadd.xml",
    ])

    target_file = None
    for p in candidate_paths:
        if p.exists() and p.is_file():
            target_file = p
            break

    if target_file is not None:
        try:
            tree = ET.parse(target_file)
            root = tree.getroot()
            for lic in root.findall(".//lipidIonCondition"):
                cls = lic.attrib.get("classKey", "")
                for p in lic.findall(".//productIon"):
                    pk = p.attrib.get("productKey", "")
                    cat = p.attrib.get("category", "")
                    lvl = p.attrib.get("level", "")
                    if pk:
                        class_lookup[(cls, pk)] = (cat, lvl)
                        if pk not in standalone_lookup:
                            standalone_lookup[pk] = (cat, lvl)
        except Exception:
            pass

    _LIBRARY_LOOKUP = class_lookup
    _STANDALONE_LOOKUP = standalone_lookup
    return _LIBRARY_LOOKUP, _STANDALONE_LOOKUP


def extract_fragment_chemistry_vector(
    fragment: Any,
    class_key: str = "",
) -> list[float]:
    """Compute 12-dimensional semantic feature vector for a fragment.

    Features:
    0: is_chain_diagnostic (references R1/R2/etc. or acyl-specific fragment)
    1: is_neutral_loss (NL[...] or explicit small molecule loss or parent resolution)
    2: is_headgroup (chain-independent or recognized headgroup diagnostic key)
    3: is_precursor_derived (M- or M+ molecular ion adduct derivative)
    4: has_parent (child fragment derived from parent in fragmentation graph)
    5: is_level3 (level 3 diagnostic indicator)
    6: num_chains_ref / 3.0 (normalized number of chain references)
    7: cat_is_C0 (category C0)
    8: cat_is_C1 (category C1)
    9: cat_is_C2 (category C2)
    10: cat_is_C01 (category C01)
    11: cat_is_other (other / missing)
    """
    semantics = fragment.get("semantics", {}) if isinstance(fragment, dict) else getattr(fragment, "semantics", {})
    frozen = semantics.get("features")
    if frozen is not None:
        if len(frozen) != 12:
            raise ValueError("Invalid frozen fragment feature dimension")
        return [float(v) for v in frozen]
    if isinstance(fragment, dict):
        pkey = str(fragment.get("product_key_for_audit", ""))
        direct = fragment.get("direct_chain_refs", ())
        inherited = fragment.get("inherited_chain_refs", ())
        parent_uid = fragment.get("resolved_parent_fragment_uid")
        status = fragment.get("parent_resolution_status", "none")
    else:
        pkey = str(getattr(fragment, "product_key_for_audit", ""))
        direct = getattr(fragment, "direct_chain_refs", ())
        inherited = getattr(fragment, "inherited_chain_refs", ())
        parent_uid = getattr(fragment, "resolved_parent_fragment_uid", None)
        status = getattr(fragment, "parent_resolution_status", "none")

    num_chains = len(set(direct) | set(inherited))

    # 0. Chain diagnostic
    is_chain_diag = 1.0 if (num_chains > 0 or any(f"R{i}" in pkey for i in range(1, 5))) else 0.0

    # 1. Neutral loss
    is_nl = 1.0 if (
        any(token in pkey for token in _NEUTRAL_LOSS_TOKENS) or
        semantics.get("formation") == "neutral_loss"
    ) else 0.0

    # 2. Headgroup / Class diagnostic
    is_molecular = 1.0 if (pkey.startswith("M-") or pkey.startswith("M+") or pkey.startswith("M[")) else 0.0
    is_hg = 1.0 if (
        any(t in pkey for t in _HEADGROUP_TOKENS)
    ) else 0.0

    # 3. Precursor derived
    is_precursor_derived = is_molecular

    # 4. Has parent
    has_parent = 1.0 if (parent_uid is not None and status == "resolved") else 0.0

    # XML lookup for category and level
    # Snapshot metadata is authoritative. Legacy snapshots get explicit unknown
    # category/level, never metadata from whichever XML is currently on disk.
    cat, lvl = str(semantics.get("category", "")), str(semantics.get("level", ""))

    # 5. Level 3
    is_lv3 = 1.0 if ("_lv3" in pkey or lvl == "3") else 0.0

    # 6. Normalized chain references
    norm_chains = min(float(num_chains), 3.0) / 3.0

    # 7-11. Category one-hot
    cat_c0 = 1.0 if cat == "C0" else 0.0
    cat_c1 = 1.0 if cat == "C1" else 0.0
    cat_c2 = 1.0 if cat == "C2" else 0.0
    cat_c01 = 1.0 if cat in ("C01", "C02") else 0.0
    cat_other = 1.0 if (not cat_c0 and not cat_c1 and not cat_c2 and not cat_c01) else 0.0

    return [
        is_chain_diag,
        is_nl,
        is_hg,
        is_precursor_derived,
        has_parent,
        is_lv3,
        norm_chains,
        cat_c0,
        cat_c1,
        cat_c2,
        cat_c01,
        cat_other,
    ]


def extract_candidate_fragment_features(
    valid_fragments: list[Any],
    class_key: str = "",
) -> Tensor:
    """Extract [Nf, 12] float32 tensor for valid fragments in candidate graph."""
    if not valid_fragments:
        return torch.zeros((0, 12), dtype=torch.float32)

    features = [extract_fragment_chemistry_vector(f, class_key=class_key) for f in valid_fragments]
    return torch.tensor(features, dtype=torch.float32)
