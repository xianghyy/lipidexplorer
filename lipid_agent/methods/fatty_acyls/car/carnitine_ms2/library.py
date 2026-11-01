"""Adapter for the versioned XML library used by LipidExplorer for Acylcarnitines (CAR and CAR[D9]).

Exposes XML rule identities and product metadata for Fatty acyl carnitines (Ordinal 4) and Fatty acyl carnitines D9 (Ordinal 7).
Exact m/z evaluation stays in the existing rule engine and its saved native matches.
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


def load_car_carnitine_rule(library_path: str | Path, subclass_key: str | None = None) -> dict:
    """Load the Acylcarnitine (CAR and CAR[D9]) XML rules from libraryadd.xml."""
    path = Path(library_path)
    if not path.is_file():
        raise FileNotFoundError(path)
    root = ET.parse(path).getroot()
    matches = []
    target_classes = ("CAR", "CAR[D9]")
    target_subclasses = ("Fatty acyl carnitines", "Fatty acyl carnitines D9")
    for ordinal, node in enumerate(root.findall(".//lipidIonCondition"), start=1):
        ck = node.get("classKey")
        if ck not in target_classes:
            continue
        subclass = node.get("subclassKey")
        if subclass not in target_subclasses:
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
            "class_key": ck,
            "subclass_key": subclass,
            "subclass_name": node.get("subclassName"),
            "adducts": [x for x in (node.findtext("adductIonCondition") or "").split(";") if x],
            "fa_chain_count": int(node.get("fa-chain", "1")),
            "product_count": len(products),
            "products": products,
        })
    if not matches:
        raise ValueError(f"expected CAR rules, found 0 in {library_path}")
    if subclass_key:
        filtered = [m for m in matches if m["subclass_key"] == subclass_key]
        if not filtered:
            raise ValueError(f"no CAR rule with subclass_key={subclass_key}")
        selected = filtered[0]
    else:
        selected = matches[0]
    selected["library_sha256"] = _sha256(path)
    selected["all_matched_ordinals"] = [m["xml_ordinal"] for m in matches]
    return selected
