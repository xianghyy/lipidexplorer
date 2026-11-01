"""Adapter for the versioned XML library used by LipidExplorer for Free Sterols."""
from __future__ import annotations

from pathlib import Path
import hashlib
import xml.etree.ElementTree as ET

TARGET_CLASSES = {
    "FC[D7]",
    "FC",
    "Zymosterol",
    "Stigmasterol",
    "Sitosterol",
    "Campesterol",
    "Ergosterol",
    "Brassicasterol",
    "Desmosterol",
    "Dihydrocholesterol",
    "Dehydroergosterol",
    "Vitamin D",
}

TARGET_SUBCLASSES = {
    "Dlabeled Ch",
    "cholesterol",
    "sterol",
    "calciferols",
}


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def load_free_sterol_rule(
    library_path: str | Path,
    class_key: str | None = None,
    subclass_key: str | None = None,
) -> dict:
    """Load the free sterol XML rules."""
    path = Path(library_path)
    if not path.is_file():
        raise FileNotFoundError(path)
    root = ET.parse(path).getroot()
    matches = []
    for ordinal, node in enumerate(root.findall(".//lipidIonCondition"), start=1):
        c_key = node.get("classKey")
        s_key = node.get("subclassKey")
        if c_key not in TARGET_CLASSES:
            continue
        if s_key not in TARGET_SUBCLASSES:
            continue
        products = []
        product_parent = node.find("productIonCondition")
        for product in product_parent.findall("productIon") if product_parent is not None else []:
            products.append({
                "product_key": product.get("productKey"),
                "category": product.get("category"),
                "level": product.get("level"),
                "charge": product.get("charge"),
                "ion_filter": product.get("ionFilter"),
                "formula_text": (product.text or "").strip(),
            })
        matches.append({
            "class_key": c_key,
            "subclass_key": s_key,
            "subclass_name": node.get("subclassName"),
            "group": node.get("group"),
            "fa_chain_count": int(node.get("fa-chain") or 0),
            "site": int(node.get("site") or 0),
            "xml_ordinal": ordinal,
            "adducts": (node.findtext("adductIonCondition") or "").split(";"),
            "products": products,
        })
    if not matches:
        raise KeyError(f"No rule found matching {class_key} / {subclass_key} in {path}")
    if class_key:
        matches = [m for m in matches if m["class_key"] == class_key]
    if subclass_key:
        matches = [m for m in matches if m["subclass_key"] == subclass_key]
    if not matches:
        raise KeyError(f"No rule matching filter: class_key={class_key}, subclass_key={subclass_key}")
    return matches[0]
