"""Adapter for the versioned XML library used by LipidExplorer for Lysophospholipids.

Covers LPC, LPE, LPS, LPG, LPA, LPI monoacyl rules (ordinals 92, 102, 110, 118, 126, 134).
Exposes XML rule identities and product metadata without duplicating the engine's formula evaluator.
"""
from __future__ import annotations

from pathlib import Path
import hashlib
import xml.etree.ElementTree as ET

LYSO_CLASSES = ("LPC", "LPE", "LPS", "LPG", "LPA", "LPI")
LYSO_ORDINALS = {
    "LPC": 92,
    "LPE": 102,
    "LPS": 110,
    "LPG": 118,
    "LPA": 126,
    "LPI": 134,
}


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def load_lyso_rule(library_path: str | Path, class_key: str, subclass_key: str = "monoacyl") -> dict:
    """Load an exact lysophospholipid XML rule from libraryadd.xml.
    
    Args:
        library_path: Path to libraryadd.xml.
        class_key: One of LPC, LPE, LPS, LPG, LPA, LPI.
        subclass_key: Default 'monoacyl'.
    """
    path = Path(library_path)
    if not path.is_file():
        raise FileNotFoundError(path)
    root = ET.parse(path).getroot()
    matches = []
    for ordinal, node in enumerate(root.findall(".//lipidIonCondition"), start=1):
        if node.get("classKey") != class_key or node.get("subclassKey") != subclass_key:
            continue
        products = []
        product_parent = node.find("productIonCondition")
        for product in product_parent.findall("productIon") if product_parent is not None else []:
            products.append({
                "product_key": product.get("productKey"),
                "category": product.get("category"),
                "level": int(product.get("level", "0")),
                "charge": int(product.get("charge", "0")),
                "ion_filter": product.get("ionFilter"),
                "parent_key": product.get("parentKey"),
                "expression": product.text.strip() if product.text else "",
            })
        matches.append({
            "xml_ordinal": ordinal,
            "class_key": node.get("classKey"),
            "subclass_key": node.get("subclassKey"),
            "subclass_name": node.get("subclassName"),
            "adducts": [x for x in (node.findtext("adductIonCondition") or "").split(";") if x],
            "fa_chain_count": int(node.get("fa-chain", "0")),
            "product_count": len(products),
            "products": products,
        })
    if len(matches) != 1:
        raise ValueError(f"expected one {class_key} {subclass_key} rule, found {len(matches)}")
    rule = matches[0]
    rule["library_path"] = str(path)
    rule["library_sha256"] = _sha256(path)
    rule["rule_identity"] = {
        "xml_ordinal": rule["xml_ordinal"],
        "class_key": class_key,
        "subclass_key": subclass_key,
    }
    return rule


def load_lyso_rules(library_path: str | Path, subclass_key: str = "monoacyl") -> dict[str, dict]:
    """Load all 6 lysophospholipid monoacyl rules keyed by class_key."""
    return {cls: load_lyso_rule(library_path, cls, subclass_key) for cls in LYSO_CLASSES}


def load_lpc_rule(library_path: str | Path) -> dict:
    return load_lyso_rule(library_path, "LPC")


def load_lpe_rule(library_path: str | Path) -> dict:
    return load_lyso_rule(library_path, "LPE")


def load_lps_rule(library_path: str | Path) -> dict:
    return load_lyso_rule(library_path, "LPS")


def load_lpg_rule(library_path: str | Path) -> dict:
    return load_lyso_rule(library_path, "LPG")


def load_lpa_rule(library_path: str | Path) -> dict:
    return load_lyso_rule(library_path, "LPA")


def load_lpi_rule(library_path: str | Path) -> dict:
    return load_lyso_rule(library_path, "LPI")
