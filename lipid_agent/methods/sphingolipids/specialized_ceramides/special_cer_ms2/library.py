"""Adapter for versioned XML library rules for Specialized Ceramides and Sphingomyelins."""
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


TARGET_ORDINALS = {38, 39, 40, 45, 310, 312, 331, 518, 519, 523, 524, 525}


def load_special_cer_rule(library_path: str | Path, class_key: str | None = None, subclass_key: str | None = None) -> dict:
    """Load Specialized Ceramide / Sphingomyelin XML rules from libraryadd.xml."""
    path = Path(library_path)
    if not path.is_file():
        raise FileNotFoundError(path)
    root = ET.parse(path).getroot()
    matches = []

    for ordinal, node in enumerate(root.findall(".//lipidIonCondition")):
        if ordinal not in TARGET_ORDINALS:
            continue
        ck = node.get("classKey")
        subclass = node.get("subclassKey")
        products = []
        product_parent = node.find("productIonCondition")
        for product in product_parent.findall("productIon") if product_parent is not None else []:
            products.append({
                "product_key": product.get("productKey"),
                "category": product.get("category"),
                "level": int(product.get("level", "0")) if product.get("level") is not None and product.get("level").isdigit() else 0,
                "charge": int(product.get("charge", "0")) if product.get("charge") is not None and product.get("charge").lstrip("-").isdigit() else 0,
                "ion_filter": product.get("ionFilter"),
                "parent_key": product.get("parentKey"),
                "expression": product.text.strip() if product.text else "",
            })
        matches.append({
            "xml_ordinal": ordinal,
            "class_key": ck,
            "subclass_key": subclass,
            "subclass_name": node.get("subclassName"),
            "adducts": [x.strip() for x in (node.findtext("adductIonCondition") or "").split(";") if x.strip()],
            "fa_chain_count": int(node.get("fa-chain", "2")),
            "product_count": len(products),
            "products": products,
        })
    if not matches:
        raise ValueError(f"No specialized ceramide rules found in {library_path}")

    if class_key and subclass_key:
        target = next((m for m in matches if m["class_key"] == class_key and m["subclass_key"] == subclass_key), None)
        if not target:
            raise KeyError(f"Rule for {class_key} / {subclass_key} not found")
        return {
            "library_file": str(path),
            "library_sha256": _sha256(path),
            **target
        }

    return {
        "library_file": str(path),
        "library_sha256": _sha256(path),
        "total_rules": len(matches),
        "rules": matches,
    }
