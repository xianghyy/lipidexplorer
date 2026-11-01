"""Adapter for the versioned XML library used by LipidExplorer for MePC.

Exposes XML rule identities and product metadata for MePC (Ordinal 224).
"""
from __future__ import annotations

from pathlib import Path
import hashlib
import xml.etree.ElementTree as ET


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def load_mepc_rule(library_path: str | Path, class_key: str | None = None, subclass_key: str | None = None) -> dict:
    """Load MePC (224) XML rule from libraryadd.xml."""
    path = Path(library_path)
    if not path.is_file():
        raise FileNotFoundError(path)
    root = ET.parse(path).getroot()
    matches = []
    for ordinal, node in enumerate(root.findall(".//lipidIonCondition"), start=1):
        ck = node.get("classKey")
        if ck != "MePC":
            continue
        subclass = node.get("subclassKey")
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
            "class_key": ck,
            "subclass_key": subclass,
            "subclass_name": node.get("subclassName"),
            "adducts": [x for x in (node.findtext("adductIonCondition") or "").split(";") if x],
            "fa_chain_count": int(node.get("fa-chain", "0")),
            "product_count": len(products),
            "products": products,
        })
    if not matches:
        raise ValueError(f"expected MePC rules, found 0 in {library_path}")
    primary = matches[0]
    return {
        "rule_id": f"mepc_{primary['subclass_key']}",
        "class_key": primary["class_key"],
        "subclass_key": primary["subclass_key"],
        "subclass_name": primary["subclass_name"],
        "xml_ordinal": primary["xml_ordinal"],
        "adducts": primary["adducts"],
        "fa_chain_count": primary["fa_chain_count"],
        "library_sha256": _sha256(path),
        "product_count": primary["product_count"],
        "products": primary["products"],
    }


def load_mepc_rule_definitions(library_path: str | Path) -> dict:
    return load_mepc_rule(library_path)

