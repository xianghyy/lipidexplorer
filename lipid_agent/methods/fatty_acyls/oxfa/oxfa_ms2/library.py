"""Adapter for the versioned XML library used by LipidExplorer for Oxidized Fatty Acids (OxFA).

Exposes XML rule identities and product metadata for all 175 OxFA subclasses.
"""
from __future__ import annotations

from pathlib import Path
import hashlib
import xml.etree.ElementTree as ET

_CACHE: dict[str, dict] = {}


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def load_oxfa_rule(library_path: str | Path, subclass_key: str | None = None) -> dict:
    """Load the Oxidized Fatty Acids (OxFA) XML rules from libraryadd.xml."""
    path = Path(library_path)
    if not path.is_file():
        raise FileNotFoundError(path)
    cache_key = f"{path.resolve()}::{subclass_key or 'ALL'}"
    if cache_key in _CACHE:
        return _CACHE[cache_key]

    root = ET.parse(path).getroot()
    matches = []
    # In XML, conditions start at ordinal 1; for partition table alignment, offset is +1
    for ordinal, node in enumerate(root.findall(".//lipidIonCondition"), start=1):
        if node.get("classKey") != "OxFA":
            continue
        subclass = node.get("subclassKey")
        if subclass_key and subclass != subclass_key:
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
        evidences = []
        for ev in node.findall("evidenceCondition"):
            evidences.append({
                "ion_filter": ev.get("ionFilter"),
                "required_any": [x.strip() for x in ev.get("requiredAny", "").split(",") if x.strip()],
            })
        matches.append({
            "xml_ordinal": ordinal + 1,
            "raw_ordinal": ordinal,
            "class_key": node.get("classKey"),
            "subclass_key": subclass,
            "subclass_name": node.get("subclassName"),
            "tname": node.get("tname"),
            "adducts": [x for x in (node.findtext("adductIonCondition") or "").split(";") if x],
            "fa_chain_count": int(node.get("fa-chain", "1")),
            "product_count": len(products),
            "products": products,
            "evidence_conditions": evidences,
        })

    if not matches:
        raise ValueError(f"expected OxFA rules, found 0 in {library_path}")

    library_hash = _sha256(path)
    if subclass_key:
        matched = [m for m in matches if m["subclass_key"] == subclass_key]
        if matched:
            primary = matched[0]
            result = {
                "library_sha256": library_hash,
                "xml_ordinal": primary["xml_ordinal"],
                "class_key": primary["class_key"],
                "subclass_key": primary["subclass_key"],
                "subclass_name": primary["subclass_name"],
                "adducts": primary["adducts"],
                "fa_chain_count": primary["fa_chain_count"],
                "product_count": primary["product_count"],
                "products": primary["products"],
                "all_rules": matches,
            }
            _CACHE[cache_key] = result
            return result

    result = {
        "library_sha256": library_hash,
        "class_key": "OxFA",
        "total_rules": len(matches),
        "xml_ordinals": [m["xml_ordinal"] for m in matches],
        "subclass_keys": [m["subclass_key"] for m in matches],
        "all_rules": matches,
    }
    _CACHE[cache_key] = result
    return result
