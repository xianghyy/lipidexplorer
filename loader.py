from __future__ import annotations

import xml.etree.ElementTree as ET

from .model import (
    AdductIon,
    DatabaseCondition,
    DoubleBondLimit,
    EvidenceCondition,
    LipidIonCondition,
    Modification,
    ProductIon,
    Substituent,
    SubstituentGroup,
    SubstituentTarget,
)


def _to_raw_xml(el: ET.Element | None) -> str | None:
    if el is None:
        return None
    return ET.tostring(el, encoding="unicode")


def _as_int(value: str | None) -> int | None:
    if value is None:
        return None
    return int(value)


def _as_csv(value: str | None) -> tuple[str, ...]:
    if not value:
        return ()
    return tuple(item.strip() for item in value.replace(";", ",").split(",") if item.strip())


def _as_float_csv(value: str | None) -> tuple[float, ...]:
    if not value:
        return ()
    return tuple(float(item.strip()) for item in value.replace(";", ",").split(",") if item.strip())


def load_database_condition(xml_path: str) -> DatabaseCondition:
    """Load `library.xml` into a strongly-typed in-memory model.

    Notes:
    - We ignore the `output/` folder entirely.
    - XML has no namespaces (besides xsi attributes), so tag names are plain.
    """

    tree = ET.parse(xml_path)
    root = tree.getroot()

    db = DatabaseCondition()

    # adductIonDefinition
    adduct_def = root.find("adductIonDefinition")
    if adduct_def is not None:
        for ion in adduct_def.findall("adductIon"):
            ion_key = ion.attrib.get("ionKey", "")
            name = ion.attrib.get("name", "")
            charge = int(ion.attrib.get("charge", "0"))
            formula = (ion.text or "").strip()
            if ion_key:
                db.adduct_ions[ion_key] = AdductIon(
                    ion_key=ion_key, name=name, charge=charge, formula=formula
                )

    # substituentDefinition
    sub_def = root.find("substituentDefinition")
    if sub_def is not None:
        for sg in sub_def.findall("substituentGroup"):
            sg_key = sg.attrib.get("sgKey", "")
            sg_type = sg.attrib.get("type", "")
            subs: list[Substituent] = []
            for sub in sg.findall("substituent"):
                sub_key = sub.attrib.get("subKey", "")
                right = (sub.findtext("rightStructure") or "").strip()
                left = (sub.findtext("leftStructure") or "").strip()
                if sub_key:
                    subs.append(Substituent(sub_key=sub_key, right_structure=right, left_structure=left))
            if sg_key:
                db.substituent_groups[sg_key] = SubstituentGroup(
                    sg_key=sg_key, type=sg_type, substituents=tuple(subs)
                )

    # lipidIonCondition (many)
    for lic in root.findall("lipidIonCondition"):
        class_key = lic.attrib.get("classKey", "")
        tname = lic.attrib.get("tname", "")
        group = lic.attrib.get("group", "")
        site = int(lic.attrib.get("site", "0"))
        fa_chain = int(lic.attrib.get("fa-chain", "0"))
        subclass_key = lic.attrib.get("subclassKey", "")
        subclass_name = lic.attrib.get("subclassName", "")

        base_struct_el = lic.find("baseStructure")
        base_structure_type = base_struct_el.attrib.get("type") if base_struct_el is not None else None
        base_structure = (base_struct_el.text or "").strip() if base_struct_el is not None else None

        base_modification_raw_xml = _to_raw_xml(lic.find("baseModification"))

        sub_cond = lic.find("substituentCondition")
        min_sum_c = max_sum_c = min_sum_u = max_sum_u = None
        substituent_targets: list[SubstituentTarget] = []
        double_bond_limits: list[DoubleBondLimit] = []

        if sub_cond is not None:
            min_sum_c = _as_int(sub_cond.attrib.get("minSumCNum"))
            max_sum_c = _as_int(sub_cond.attrib.get("maxSumCNum"))
            min_sum_u = _as_int(sub_cond.attrib.get("minSumUNum"))
            max_sum_u = _as_int(sub_cond.attrib.get("maxSumUNum"))

            for st in sub_cond.findall("substituentTarget"):
                site_key = st.attrib.get("siteKey", "")
                base_key = st.attrib.get("baseKey", "")
                direction = st.attrib.get("direction", "")
                mods: list[Modification] = []

                sub_mod = st.find("subModification")
                modification_mode = None
                if sub_mod is not None:
                    modification_mode = sub_mod.attrib.get("variantMode")
                    for m in sub_mod.findall("modification"):
                        mod_key = m.attrib.get("modKey", "")
                        mod_type = m.attrib.get("modType", "")
                        key_filter = m.attrib.get("keyFilter")
                        target = (m.findtext("targetStructure") or "").strip()
                        repl = (m.findtext("replaceStructure") or "").strip()
                        mods.append(
                            Modification(
                                mod_key=mod_key,
                                mod_type=mod_type,
                                key_filter=key_filter,
                                target_structure=target,
                                replace_structure=repl,
                            )
                        )

                substituent_targets.append(
                    SubstituentTarget(
                        site_key=site_key,
                        base_key=base_key,
                        direction=direction,
                        modification_mode=modification_mode,
                        modifications=tuple(mods),
                    )
                )

            dbl = sub_cond.find("doubleBondCondition")
            if dbl is not None:
                for db_lim in dbl.findall("doubleBond"):
                    c_index = int(db_lim.attrib.get("cIndex", "0"))
                    max_db = int(db_lim.attrib.get("maxDb", "0"))
                    double_bond_limits.append(DoubleBondLimit(c_index=c_index, max_db=max_db))

        adduct_ion_conditions: list[str] = []
        for aic in lic.findall("adductIonCondition"):
            text = (aic.text or "").strip()
            if text:
                adduct_ion_conditions.append(text)

        product_ions: list[ProductIon] = []
        pic = lic.find("productIonCondition")
        if pic is not None:
            for pi in pic.findall("productIon"):
                ion_filter_raw = pi.attrib.get("ionFilter")
                # Fix Excel-corrupted ionFilter values (e.g. "+#REF!" from Excel formula errors).
                # Heuristic: if ionFilter is "+#REF!" (or similar Excel error), infer the correct
                # adduct from the product_key name.  This covers BisMePA where 4 "+NH4"-specific
                # diagnostic ions were corrupted to "+#REF!" during library editing.
                ion_filter_fixed = ion_filter_raw
                if ion_filter_raw and "#REF" in ion_filter_raw:
                    pk_upper = pi.attrib.get("productKey", "").upper()
                    # Infer adduct from product key name
                    if "+NH4" in pk_upper or "NH4" in pk_upper:
                        ion_filter_fixed = "+NH4"
                    elif "+NA" in pk_upper or "NA+" in pk_upper:
                        ion_filter_fixed = "+Na"
                    elif "+H" in pk_upper:
                        ion_filter_fixed = "+H"
                    elif "-H" in pk_upper:
                        ion_filter_fixed = "-H"
                    else:
                        ion_filter_fixed = None  # treat as universal if can't infer
                cat_raw = pi.attrib.get("category", "")
                expr_raw = (pi.text or "").strip()
                # Guard against mislabeled fatty acid fragments:
                # If expression represents pure FA chain without polar headgroup backbone,
                # it is an acyl chain fragment (C1), NEVER headgroup (C0).
                if cat_raw == "C0":
                    if ("${R1}" in expr_raw or "${R2}" in expr_raw) and ("COP(=O)" not in expr_raw and "[N+]" not in expr_raw and "N1" not in expr_raw and "P1" not in expr_raw):
                        cat_raw = "C1"
                product_ions.append(
                    ProductIon(
                        product_key=pi.attrib.get("productKey", ""),
                        category=cat_raw,
                        level=int(pi.attrib.get("level", "0")),
                        charge=int(pi.attrib.get("charge", "0")),
                        expression=expr_raw,
                        parent_key=pi.attrib.get("parentKey"),
                        ion_filter=ion_filter_fixed,
                        name=pi.attrib.get("name"),
                        sub_mod_filter=pi.attrib.get("subModFilter"),
                        sub_key_filter=pi.attrib.get("subKeyFilter"),
                    )
                )

        evidence_conditions: list[EvidenceCondition] = []
        for ec in lic.findall("evidenceCondition"):
            forbidden_products: list[ProductIon] = []
            for fp in ec.findall("forbiddenProduct"):
                forbidden_products.append(
                    ProductIon(
                        product_key=fp.attrib.get("productKey", ""),
                        category=fp.attrib.get("category", ""),
                        level=int(fp.attrib.get("level", "0")),
                        charge=int(fp.attrib.get("charge", "0")),
                        expression=(fp.text or "").strip(),
                        parent_key=fp.attrib.get("parentKey"),
                        ion_filter=fp.attrib.get("ionFilter") or ec.attrib.get("ionFilter"),
                        name=fp.attrib.get("name"),
                        sub_mod_filter=fp.attrib.get("subModFilter"),
                        sub_key_filter=fp.attrib.get("subKeyFilter"),
                    )
                )
            evidence_conditions.append(
                EvidenceCondition(
                    ion_filter=ec.attrib.get("ionFilter"),
                    required_all=_as_csv(ec.attrib.get("requiredAll")),
                    required_any=_as_csv(ec.attrib.get("requiredAny")),
                    min_any=int(ec.attrib.get("minAny", "0")),
                    forbidden_mz=_as_float_csv(ec.attrib.get("forbiddenMz")),
                    forbidden_precursor_losses=_as_float_csv(
                        ec.attrib.get("forbiddenPrecursorLoss")
                    ),
                    forbidden_products=tuple(forbidden_products),
                )
            )

        # Unknown children capture (raw xml)
        known = {
            "baseStructure",
            "baseModification",
            "substituentCondition",
            "adductIonCondition",
            "productIonCondition",
            "evidenceCondition",
        }
        unknown_children: list[str] = []
        for ch in list(lic):
            if ch.tag not in known:
                unknown_children.append(ET.tostring(ch, encoding="unicode"))

        db.lipid_ion_conditions.append(
            LipidIonCondition(
                class_key=class_key,
                tname=tname,
                group=group,
                site=site,
                fa_chain=fa_chain,
                subclass_key=subclass_key,
                subclass_name=subclass_name,
                base_structure_type=base_structure_type,
                base_structure=base_structure,
                base_modification_raw_xml=base_modification_raw_xml,
                min_sum_c=min_sum_c,
                max_sum_c=max_sum_c,
                min_sum_u=min_sum_u,
                max_sum_u=max_sum_u,
                substituent_targets=tuple(substituent_targets),
                double_bond_limits=tuple(double_bond_limits),
                adduct_ion_conditions=tuple(adduct_ion_conditions),
                product_ions=tuple(product_ions),
                evidence_conditions=tuple(evidence_conditions),
                unknown_children=tuple(unknown_children),
            )
        )

    return db
