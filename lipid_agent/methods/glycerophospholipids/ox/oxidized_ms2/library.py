"""Adapter for the versioned XML library used by LipidExplorer for Oxidized Glycerophospholipids.

Covers:
1. Full-length OxPL & EtherOxPL: OxPC, OxPE, OxPS, OxPG, OxPI, OxPA, EtherOxPC, EtherOxPE (ordinals 291-296, 308-309).
2. Truncated OxPL: PC/PE aldehyde and carboxylic (ordinals 89-90, 99-100).
Exposes XML rule identities and product metadata without duplicating the engine's formula evaluator.
"""
from __future__ import annotations

from pathlib import Path
import hashlib
import xml.etree.ElementTree as ET

OX_CLASSES = ("OxPC", "OxPE", "OxPS", "OxPI", "OxPG", "OxPA", "EtherOxPC", "EtherOxPE")
OX_ORDINALS = {
    "OxPC": 291,
    "OxPE": 292,
    "OxPS": 293,
    "OxPI": 294,
    "OxPG": 295,
    "OxPA": 296,
    "EtherOxPC": 308,
    "EtherOxPE": 309,
    "PC_aldehyde": 89,
    "PC_carboxylic": 90,
    "PE_aldehyde": 99,
    "PE_carboxylic": 100,
}
OX_SUBCLASSES = {
    "OxPC": "oxidized",
    "OxPE": "oxidized",
    "OxPS": "oxidized",
    "OxPI": "oxidized",
    "OxPG": "oxidized",
    "OxPA": "oxidized",
    "EtherOxPC": "alkyl-oxidized",
    "EtherOxPE": "alkyl-oxidized",
}


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def load_ox_rule(library_path: str | Path, class_key: str, subclass_key: str | None = None) -> dict:
    """Load an exact oxidized glycerophospholipid XML rule from libraryadd.xml.
    
    Args:
        library_path: Path to libraryadd.xml.
        class_key: One of OxPC, OxPE, OxPS, OxPI, OxPG, OxPA, EtherOxPC, EtherOxPE, PC, PE.
        subclass_key: Default inferred from OX_SUBCLASSES or specified (e.g. 'aldehyde', 'carboxylic').
    """
    path = Path(library_path)
    if not path.is_file():
        raise FileNotFoundError(path)
    target_subclass = subclass_key or OX_SUBCLASSES.get(class_key, "oxidized")
    root = ET.parse(path).getroot()
    matches = []
    for ordinal, node in enumerate(root.findall(".//lipidIonCondition"), start=1):
        if node.get("classKey") != class_key or node.get("subclassKey") != target_subclass:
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
            "class_key": node.get("classKey"),
            "subclass_key": node.get("subclassKey"),
            "subclass_name": node.get("subclassName"),
            "adducts": [x for x in (node.findtext("adductIonCondition") or "").split(";") if x],
            "fa_chain_count": int(node.get("fa-chain", "0")),
            "product_count": len(products),
            "products": products,
        })
    if len(matches) != 1:
        raise ValueError(f"expected one {class_key} {target_subclass} rule, found {len(matches)}")
    rule = matches[0]
    rule["library_path"] = str(path)
    rule["library_sha256"] = _sha256(path)
    rule["rule_identity"] = {
        "xml_ordinal": rule["xml_ordinal"],
        "class_key": class_key,
        "subclass_key": target_subclass,
    }
    return rule


def load_ox_rules(library_path: str | Path) -> dict[str, dict]:
    """Load all 12 oxidized glycerophospholipid rules keyed by rule key."""
    rules = {cls: load_ox_rule(library_path, cls) for cls in OX_CLASSES}
    rules["PC_aldehyde"] = load_ox_rule(library_path, "PC", "aldehyde")
    rules["PC_carboxylic"] = load_ox_rule(library_path, "PC", "carboxylic")
    rules["PE_aldehyde"] = load_ox_rule(library_path, "PE", "aldehyde")
    rules["PE_carboxylic"] = load_ox_rule(library_path, "PE", "carboxylic")
    return rules


def load_oxpc_rule(library_path: str | Path) -> dict:
    return load_ox_rule(library_path, "OxPC")


def load_oxpe_rule(library_path: str | Path) -> dict:
    return load_ox_rule(library_path, "OxPE")


def load_oxps_rule(library_path: str | Path) -> dict:
    return load_ox_rule(library_path, "OxPS")


def load_oxpi_rule(library_path: str | Path) -> dict:
    return load_ox_rule(library_path, "OxPI")


def load_oxpg_rule(library_path: str | Path) -> dict:
    return load_ox_rule(library_path, "OxPG")


def load_oxpa_rule(library_path: str | Path) -> dict:
    return load_ox_rule(library_path, "OxPA")


def load_ether_oxpc_rule(library_path: str | Path) -> dict:
    return load_ox_rule(library_path, "EtherOxPC", "alkyl-oxidized")


def load_ether_oxpe_rule(library_path: str | Path) -> dict:
    return load_ox_rule(library_path, "EtherOxPE", "alkyl-oxidized")


def load_pc_aldehyde_rule(library_path: str | Path) -> dict:
    return load_ox_rule(library_path, "PC", "aldehyde")


def load_pc_carboxylic_rule(library_path: str | Path) -> dict:
    return load_ox_rule(library_path, "PC", "carboxylic")


def load_pe_aldehyde_rule(library_path: str | Path) -> dict:
    return load_ox_rule(library_path, "PE", "aldehyde")


def load_pe_carboxylic_rule(library_path: str | Path) -> dict:
    return load_ox_rule(library_path, "PE", "carboxylic")
