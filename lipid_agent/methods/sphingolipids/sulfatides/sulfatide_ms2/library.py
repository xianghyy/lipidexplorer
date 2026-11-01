"""Adapter for versioned XML library rules for Sulfatides (SHexCer, ASHexCer, Sulfonolipid)."""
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


def load_sulfatide_rule(library_path: str | Path, class_key: str | None = None, subclass_key: str | None = None) -> dict:
    """Load the Sulfatide XML rule from libraryadd.xml.
    Supported classes: SHexCer, ASHexCer, Sulfonolipid.
    """
    path = Path(library_path)
    if not path.is_file():
        raise FileNotFoundError(path)
    root = ET.parse(path).getroot()
    matches = []
    supported_classes = ("SHexCer", "ASHexCer", "Sulfonolipid")
    target_ordinals = {63, 311, 334, 527, 528}

    for ordinal, node in enumerate(root.findall(".//lipidIonCondition")):
        ck = node.get("classKey")
        if ck not in supported_classes and ordinal not in target_ordinals:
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
            "fa_chain_count": int(node.get("fa-chain", "2")),
            "product_count": len(products),
            "products": products,
        })
    if not matches:
        raise ValueError(f"No sulfatide rules found in {library_path}")

    if class_key and subclass_key:
        target = next((m for m in matches if m["class_key"] == class_key and m["subclass_key"] == subclass_key), None)
        if target is not None:
            rule = dict(target)
            rule["library_sha256"] = _sha256(path)
            return rule
    if class_key:
        target = next((m for m in matches if m["class_key"] == class_key), None)
        if target is not None:
            rule = dict(target)
            rule["library_sha256"] = _sha256(path)
            return rule
    rule = dict(matches[0])
    rule["library_sha256"] = _sha256(path)
    return rule
