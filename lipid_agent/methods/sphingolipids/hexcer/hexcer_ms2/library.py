"""Adapter for versioned XML library rules for Hexosylceramide (HexCer)."""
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


def load_hexcer_rule(library_path: str | Path, subclass_key: str | None = None) -> dict:
    """Load the HexCer XML rule from libraryadd.xml.
    If subclass_key is provided, loads that specific subclass rule.
    Defaults to primary 'Ceramide monosaccharides'.
    """
    path = Path(library_path)
    if not path.is_file():
        raise FileNotFoundError(path)
    root = ET.parse(path).getroot()
    matches = []
    supported_subclasses = (
        "Ceramide monosaccharides",
        "t-Ceramide monosaccharides",
        "Ceramide monosaccharides_alpha_hydroxy",
        "t-Ceramide monosaccharides_alpha_hydroxy",
        "Ceramide monosaccharides_dihydrosphingosine",
        "Ceramide monosaccharides_dihydrosphingosine_alpha_hydroxy",
        "Ceramide monosaccharides_dihydrosphingosine_beta_hydroxy",
        "Ceramide monosaccharides_beta_hydroxy",
        "Ceramide monosaccharides_dihydrosphingosine_hydroxy",
        "HexCer-EOS",
        "Ceramide disaccharides",
        "t-Ceramide disaccharides",
        "Ceramide N-acetyltrisaccharide",
        "t-Ceramide N-acetyltrisaccharide",
    )
    for ordinal, node in enumerate(root.findall(".//lipidIonCondition"), start=1):
        ck = node.get("classKey")
        if ck not in ("HexCer", "Hex2Cer", "Hex3Cer"):
            continue
        subclass = node.get("subclassKey")
        if subclass not in supported_subclasses:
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
            "fa_chain_count": int(node.get("fa-chain", "0")),
            "product_count": len(products),
            "products": products,
        })
    if not matches:
        raise ValueError(f"No HexCer rules found in {library_path}")
    if subclass_key:
        target = next((m for m in matches if m["subclass_key"] == subclass_key), None)
        if target is not None:
            rule = dict(target)
            rule["library_sha256"] = _sha256(path)
            return rule
    primary = next((m for m in matches if m["subclass_key"] == "Ceramide monosaccharides"), matches[0])
    rule = dict(primary)
    rule["library_sha256"] = _sha256(path)
    return rule
