"""Adapter for the versioned XML library used by LipidExplorer for Bile Acids.

Exposes the XML rule identity and product metadata without trying to duplicate
the engine's formula evaluator. Exact m/z evaluation stays in the existing rule engine
and its saved native matches.
"""
from __future__ import annotations

from pathlib import Path
import hashlib
import xml.etree.ElementTree as ET

TARGET_CLASSES = {
    "CA",
    "DCA",
    "CDCA",
    "LCA",
    "UDCA",
    "TCA",
    "TDCA",
    "TCDCA",
    "TLCA",
    "TUDCA",
    "GCA",
    "GDCA",
    "GCDCA",
    "GLCA",
    "GUDCA",
    "BASulfate",
    "BAHex",
    "BA",
}

TARGET_SUBCLASSES = {
    "freeBileAcid",
    "taurineBileAcid",
    "glycineBileAcid",
    "CA_sulfate",
    "DCA_sulfate",
    "CDCA_sulfate",
    "LCA_sulfate",
    "UDCA_sulfate",
    "CA_hexoside",
    "DCA_hexoside",
    "CDCA_hexoside",
    "LCA_hexoside",
    "UDCA_hexoside",
}


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def load_bile_acid_rule(
    library_path: str | Path,
    class_key: str | None = None,
    subclass_key: str | None = None,
) -> dict:
    """Load the bile acid XML rules (free and conjugated bile acids).

    ``rule_local_index`` in saved engine results is zero-based; the XML ordinal
    is retained separately so reports cannot confuse the two identities.
    """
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
                "level": int(product.get("level", "0")),
                "charge": int(product.get("charge", "0")),
                "ion_filter": product.get("ionFilter"),
                "parent_key": product.get("parentKey"),
                "expression": product.text.strip() if product.text else "",
            })
        matches.append({
            "xml_ordinal": ordinal,
            "class_key": c_key,
            "subclass_key": s_key,
            "subclass_name": node.get("subclassName"),
            "adducts": [x for x in (node.findtext("adductIonCondition") or "").split(";") if x],
            "fa_chain_count": int(node.get("fa-chain", "0")),
            "product_count": len(products),
            "products": products,
        })
    if not matches:
        raise ValueError(f"expected Bile Acid rules, found 0 in {library_path}")

    filtered = matches
    if class_key:
        filtered = [m for m in filtered if m["class_key"] == class_key]
    if subclass_key:
        filtered = [m for m in filtered if m["subclass_key"] == subclass_key]

    selected = filtered[0] if filtered else matches[0]
    rule = dict(selected)
    rule["library_path"] = str(path)
    rule["library_sha256"] = _sha256(path)
    rule["rule_identity"] = {
        "xml_ordinal": rule["xml_ordinal"],
        "class_key": rule["class_key"],
        "subclass_key": rule["subclass_key"],
    }
    rule["all_matches"] = matches
    return rule
