"""Adapter for the versioned XML library used by LipidExplorer for Acyl-PIM family.

Exposes XML rule identities and product metadata for Ac2PIM1, Ac2PIM2, Ac3PIM2, and Ac4PIM2.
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


def load_pim_acyl_rule(library_path: str | Path, class_key: str = "Ac2PIM1") -> dict:
    """Load the Ac2PIM1, Ac2PIM2, Ac3PIM2, or Ac4PIM2 XML rules from libraryadd.xml."""
    path = Path(library_path)
    if not path.is_file():
        raise FileNotFoundError(path)
    root = ET.parse(path).getroot()
    matches = []
    target_ordinals = {263, 264, 265, 266}
    for ordinal, node in enumerate(root.findall(".//lipidIonCondition"), start=1):
        if ordinal not in target_ordinals:
            continue
        ck = node.get("classKey")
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
        raise ValueError(f"expected Acyl-PIM rules, found 0 in {library_path}")
    matched = [m for m in matches if m["class_key"] == class_key]
    if not matched:
        raise KeyError(f"no rule found for class_key '{class_key}' in {library_path}")
    res = dict(matched[0])
    res["all_matches"] = matches
    res["library_sha256"] = _sha256(path)
    return res
