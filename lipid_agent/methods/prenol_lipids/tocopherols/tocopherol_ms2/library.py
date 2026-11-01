"""Adapter for the versioned XML library used by LipidExplorer for Tocopherols (alpha, gamma, delta).

It intentionally exposes the XML rule identity and product metadata without
trying to duplicate the engine's formula evaluator. Exact m/z evaluation stays
in the existing rule engine and its saved native matches.
"""
from __future__ import annotations

from pathlib import Path
import hashlib
import xml.etree.ElementTree as ET

TOC_CLASSES = ("alpha-Tocopherol", "gamma-Tocopherol", "delta-Tocopherol")


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def load_tocopherol_rules(library_path: str | Path) -> dict:
    """Load all 3 Tocopherol XML rules (XML ordinals 288, 289, 290)."""
    path = Path(library_path)
    if not path.is_file():
        raise FileNotFoundError(path)
    root = ET.parse(path).getroot()
    matches = {}
    for ordinal, node in enumerate(root.findall(".//lipidIonCondition"), start=1):
        ck = node.get("classKey")
        sk = node.get("subclassKey")
        if sk != "tocopherol" or ck not in TOC_CLASSES:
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
        matches[ck] = {
            "xml_ordinal": ordinal,
            "class_key": ck,
            "subclass_key": sk,
            "subclass_name": node.get("subclassName"),
            "adducts": [x for x in (node.findtext("adductIonCondition") or "").split(";") if x],
            "fa_chain_count": int(node.get("fa-chain", "0")),
            "product_count": len(products),
            "products": products,
        }
    if len(matches) != 3:
        raise ValueError(f"expected 3 Tocopherol rules, found {len(matches)}")
    return {
        "library_path": str(path),
        "library_sha256": _sha256(path),
        "rules": matches,
    }


def load_tocopherol_rule(library_path: str | Path, class_key: str = "alpha-Tocopherol") -> dict:
    """Load one specific Tocopherol XML rule."""
    all_rules = load_tocopherol_rules(library_path)
    if class_key not in all_rules["rules"]:
        raise ValueError(f"unknown Tocopherol class_key: {class_key}")
    rule = all_rules["rules"][class_key]
    rule["library_path"] = all_rules["library_path"]
    rule["library_sha256"] = all_rules["library_sha256"]
    rule["rule_identity"] = {"xml_ordinal": rule["xml_ordinal"], "class_key": class_key, "subclass_key": "tocopherol"}
    return rule
