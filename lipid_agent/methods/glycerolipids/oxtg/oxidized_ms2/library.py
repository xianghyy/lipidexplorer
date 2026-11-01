"""Adapter for the versioned XML library used by LipidExplorer for OxTG oxidized."""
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


def load_oxtg_oxidized_rule(library_path: str | Path) -> dict:
    """Load the exact OxTG oxidized XML rule (XML ordinal 310).

    ``rule_local_index`` in saved engine results is zero-based; the XML ordinal
    is retained separately so reports cannot confuse the two identities.
    """
    path = Path(library_path)
    if not path.is_file():
        raise FileNotFoundError(path)
    root = ET.parse(path).getroot()
    matches = []
    for ordinal, node in enumerate(root.findall(".//lipidIonCondition"), start=1):
        if node.get("classKey") != "OxTG" or node.get("subclassKey") != "oxidized":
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
        evidence_elem = node.find("evidenceCondition")
        evidence_condition = {}
        if evidence_elem is not None:
            evidence_condition = {
                "ion_filter": evidence_elem.get("ionFilter"),
                "required_any": [x.strip() for x in (evidence_elem.get("requiredAny") or "").split(",") if x.strip()],
                "min_any": int(evidence_elem.get("minAny", "1")),
            }
        matches.append({
            "xml_ordinal": ordinal,
            "class_key": node.get("classKey"),
            "subclass_key": node.get("subclassKey"),
            "subclass_name": node.get("subclassName"),
            "adducts": [x for x in (node.findtext("adductIonCondition") or "").split(";") if x],
            "fa_chain_count": int(node.get("fa-chain", "0")),
            "product_count": len(products),
            "products": products,
            "evidence_condition": evidence_condition,
        })
    if len(matches) != 1:
        raise ValueError(f"expected one OxTG oxidized rule, found {len(matches)}")
    rule = matches[0]
    return {
        "rule": rule,
        "library_sha256": _sha256(path),
        "xml_ordinal": rule["xml_ordinal"],
        "class_key": rule["class_key"],
        "subclass_key": rule["subclass_key"],
        "subclass_name": rule["subclass_name"],
        "adducts": rule["adducts"],
        "fa_chain_count": rule["fa_chain_count"],
        "product_count": rule["product_count"],
        "products": rule["products"],
        "evidence_condition": rule["evidence_condition"],
    }
