"""Bounded rule interpretation: expression facts are not diagnostic certainty.

This module never calculates a new mass, changes a match, or changes a score.
Unrecognised expressions retain their exact source and stay unresolved.
"""
from __future__ import annotations

import hashlib
import re
from functools import lru_cache
from pathlib import Path
from xml.etree import ElementTree as ET

SEMANTIC_VERSION = "1.0"
_VARS = re.compile(r"\$\{(R\d+)\}")
_SITES = re.compile(r"\b(R\d+)\b")
_INTACT = re.compile(r"^M(?:[+-](?:H|NA|LI|K|NH4|HCOO|CH3COO|2H|3H|4H))?[+-]?$", re.I)
CHOLINE_FAMILY = ["PC", "LPC", "SM", "MePC", "OxPC", "PAF"]


def _integer(value, default=None):
    try:
        return int(value)
    except (TypeError, ValueError):
        return default


def _product(node):
    fields = {"productKey": "product_key", "parentKey": "parent_key", "ionFilter": "ion_filter",
              "subModFilter": "sub_mod_filter", "subKeyFilter": "sub_key_filter"}
    result = {fields.get(key, key): value for key, value in node.attrib.items()}
    result.update(expression=(node.text or "").strip(), charge=_integer(node.get("charge"), 1),
                  level=_integer(node.get("level"), 2), raw_attributes=dict(node.attrib))
    return result


@lru_cache(maxsize=4)
def _library_at_revision(path, modified_ns, size, expected_sha):
    data = Path(path).read_bytes()
    sha = hashlib.sha256(data).hexdigest()
    if not expected_sha or sha != expected_sha:
        raise ValueError("rule interpretation requires the exact saved library SHA256")
    root = ET.fromstring(data)
    rules = []
    for index, node in enumerate(root.findall("lipidIonCondition")):
        condition = node.find("substituentCondition")
        targets = [] if condition is None else [dict(n.attrib) for n in condition.findall("substituentTarget")]
        products = [_product(n) for n in node.findall("productIonCondition/productIon")]
        evidence = []
        for item in node.findall("evidenceCondition"):
            entry = dict(item.attrib)
            entry["source_xml"] = ET.tostring(item, encoding="unicode")
            evidence.append(entry)
        rules.append({"rule_local_index": index, "library_sha256": sha,
                      "class_key": node.get("classKey"), "group": node.get("group"),
                      "tname": node.get("tname"), "subclass_key": node.get("subclassKey"),
                      "subclass_name": node.get("subclassName"),
                      "substituent_targets": targets, "product_ions": products,
                      "adducts": [n.text.strip() for n in node.findall("adductIonCondition") if n.text],
                      "evidence_conditions": evidence})
    return tuple(rules)


def load_rule_metadata(library_path, expected_sha):
    """Load only a SHA-bound library; callers must not substitute the newest XML."""
    path = Path(library_path).resolve()
    stat = path.stat()
    return _library_at_revision(str(path), stat.st_mtime_ns, stat.st_size, expected_sha)


def interpret_rule_product(product, rule=None, product_local_index=None):
    """Interpret supported source patterns, leaving uncertain chemistry explicit."""
    rule = rule or {}
    expression = str(product.get("expression") or "")
    key = str(product.get("product_key") or product.get("productKey") or "")
    plain_key = re.sub(r"__variant_\d+", "", key).replace("_lv3", "")
    direct = set(_VARS.findall(expression))
    retained = set(direct)
    lost = set()
    inherited = set()
    modifiers = set(_SITES.findall(str(product.get("sub_mod_filter") or "")))
    types, notes = set(), []
    status, diagnostic = "unresolved", "unspecified"
    family = None
    contribution_kind = None
    upper = plain_key.upper()
    normalized_formula = re.sub(r"[\s{}$]", "", expression.upper())
    if expression:
        # Representation tags do not confer chemical selectivity.
        if "$FM{" in expression:
            types.add("fixed_formula")
        if _INTACT.fullmatch(plain_key):
            types.add("precursor_related")
            status = "template_supported"
        elif re.fullmatch(r"R\d+-(?:H|OH|H2O)", plain_key, re.I) and len(direct) == 1:
            key_site = _SITES.findall(plain_key)[0]
            if direct == {key_site}:
                types.update(("chain_ion", "chain_related"))
                contribution_kind = "direct_chain"
                status = "template_supported"
        # PC diacyl rules use residual backbone products such as
        # MG(R1)-OH/LPC(R2)+H. They retain exactly one variable chain and are
        # valid chain-related evidence, although they do not establish sn
        # position. Keep this template separate from generic fixed fragments.
        elif re.fullmatch(r"(?:MG|LPC)\(R\d+\)(?:[-+].*)?", plain_key, re.I) and len(direct) == 1:
            types.update(("chain_ion", "chain_related", "residual_backbone"))
            contribution_kind = "direct_chain"
            status = "template_supported"
        elif re.search(r"(?:SPH|LCB|SPB)\(R\d+\)", plain_key, re.I) and len(direct) == 1:
            types.update(("sphingoid_base", "chain_related"))
            contribution_kind = "direct_chain"
            status = "template_supported"
        elif re.fullmatch(r"FRAG\[R\d+\](?:[+-].*)?", plain_key, re.I) and len(direct) == 1:
            types.add("chain_related")
            status = "parsed"
            notes.append("FRAG 变量支持规则计算依赖；未经结构转换模板不作为完整链组成证据。")
        elif re.fullmatch(r"(?:C\d+H\d+)(?:N\d*)?", plain_key):
            types.add("generic_small_fragment")
            status = "parsed"
            diagnostic = "non_specific"

        loss_match = re.search(r"NL\[([^\]]+)\]", plain_key, re.I)
        # Library keys name the loss; their expressions can name the retained backbone.
        loss_sites = set(_SITES.findall(loss_match.group(1))) if loss_match else set()
        if not loss_sites and re.match(r"^M", plain_key):
            loss_sites = set(re.findall(r"-(R\d+)(?:OH|H|O)?", plain_key))
        if loss_match or "NL[" in expression:
            types.add("neutral_loss")
            status = "parsed" if status == "unresolved" else status
        if loss_sites:
            types.update(("chain_loss", "chain_related"))
            lost = loss_sites
            # An NL AST mentions the lost variable; exclude it from retained sites.
            if expression.strip().startswith("NL["):
                retained -= lost
                status = "template_supported"
                contribution_kind = "chain_loss"
            elif direct & lost:
                status = "unresolved"
                notes.append("产物名称的丢失链与直接表达式冲突，不推断链组成。")
            else:
                status = "template_supported"
                contribution_kind = "chain_loss"

        if re.search(r"(?:DG|MG|LPC|LPE|LPA|LPG|LPI|LPS)\(", plain_key, re.I):
            types.add("residual_backbone")
            if status == "unresolved":
                status = "parsed"

        # These patterns describe a shared choline headgroup family, never PC alone.
        choline_formula = any(value in normalized_formula for value in
                              ("C5H14N1O4P1", "C5H15N1O4P1", "C5H14NO4P", "C5H15NO4P"))
        choline_key = plain_key in {"(P-Cho)+H", "C5H14NO4P", "HO-P=O(OH)O-CH2CH2N+(CH3)3"}
        if choline_formula or choline_key:
            types.update(("headgroup_related", "phosphocholine_related"))
            status, diagnostic = "template_supported", "shared_headgroup_family"
            family = {"name": "phosphocholine", "candidate_classes": CHOLINE_FAMILY,
                      "exclusive_to_class": False}
        if plain_key == "CH2C=CH-N(CH3)3":
            types.update(("headgroup_related", "choline_related"))
            status, diagnostic = "template_supported", "shared_headgroup_family"
            family = {"name": "choline_related", "candidate_classes": CHOLINE_FAMILY,
                      "exclusive_to_class": False}
        if re.search(r"NL\[(?:PE|PC|PS|PI|PG)(?:\]|[+\-])", plain_key, re.I):
            types.update(("headgroup_related", "headgroup_loss"))
            status, diagnostic = "template_supported", "shared_headgroup_family"
            family = {"name": "rule_defined_" + loss_match.group(1), "exclusive_to_class": False}
        if "H2O" in upper:
            types.add("dehydration")

    parent_key = product.get("parent_key") or product.get("parentKey")
    if parent_key:
        parents = [p for p in rule.get("product_ions", []) if p and p.get("product_key") == parent_key]
        if len(parents) == 1:
            inherited = set(_VARS.findall(parents[0].get("expression") or "")) - direct
        elif len(parents) > 1:
            notes.append("父产物名称存在多个局部身份；父关系未唯一解析。")
        types.add("rule_multistep")
        notes.append("父产物与 level 是库路径元数据，不证明实际采集 MS3。")
    if contribution_kind:
        diagnostic = "candidate_composition_related"
        if any(operator in expression for operator in ("*", "/", "^")):
            contribution_kind, status = None, "unresolved"
            notes.append("此结构模板不覆盖乘除或未解析的立体语法，计算依赖不升级为具体链支持。")
    if status == "unresolved":
        notes.append("未覆盖的表达式保留原文；不猜测具体结构支持。")
    return {"version": SEMANTIC_VERSION, "semantic_status": status,
            "product_local_index": product_local_index, "fragment_types": sorted(types),
            "direct_calculation_sites": sorted(direct), "retained_sites": sorted(retained),
            "lost_sites": sorted(lost), "inherited_sites": sorted(inherited),
            "modifier_sites": sorted(modifiers), "diagnostic_scope": diagnostic,
            "headgroup_family": family, "contribution_kind": contribution_kind,
            "source_kind": "bounded_rule_expression_template", "expression": expression,
            "product_key": key, "parent_key": parent_key, "notes": notes}
