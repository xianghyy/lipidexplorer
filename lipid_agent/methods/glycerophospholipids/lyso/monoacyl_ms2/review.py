"""Executable Lysophospholipid (LPC, LPE, LPS, LPG, LPA, LPI) decision graph over identity-verified physical evidence."""
from __future__ import annotations

from pathlib import Path
import json
import re

METHOD_ID = "lyso_phospholipid_ms2"
METHOD_VERSION = "1.0.0"

LYSO_CLASSES = {
    "LPC", "LPE", "LPS", "LPG", "LPA", "LPI", "LPMe", "LPEth", "LPIP", "LPIP2", "LPIP3",
    "LNAPE", "LNAPS",
}

CHOLINE_SPECIFIC_HEADGROUPS = {
    "Phosphocholine", "Choline", "Choline_phosphate", "PC_headgroup",
    "C5H15NO4P", "C5H14NO4P", "C5H13NO", "(P-Cho)+H", "C5H14N1O1",
    "C5H12N1", "C5H12N", "C2H6O4P1", "C2H5O4NaP", "M+Na-N(CH3)3",
    "M+H-PC", "M+Na-PC", "NL[PC]", "NL[PC,+H,H2O]", "NL[PC,+Na,H2O]",
    "NL[LPC,+Na]+H", "(P-CHO)-CH3-H", "NL[CHO,+HCOO,H2O]",
    "NL[CHO,+CH3COO,H2O]", "NL[CHO,-CH3,H2O]", "LdMeGPE-H3O_lv3",
}

ETHANOLAMINE_SPECIFIC_HEADGROUPS = {
    "NL[141]", "NL[C2H8NO4P]", "PE_headgroup", "NL[PE]", "PH(ETHANOLAMINE)-H",
    "NH3(CH2)2OH", "NL[NH(CH2)2]", "NL[PE,+Na]+H", "(P-ETR)+Na", "H3O4P1Na1",
}

SERINE_SPECIFIC_HEADGROUPS = {
    "NL[185]", "NL[C3H7NO6P]", "PS_headgroup", "NL[PS]", "M-SERINE+H2O-H",
    "M-NHCH(CO2H)CH2",
}

GLYCEROL_SPECIFIC_HEADGROUPS = {
    "NL[172]", "NL[C3H9O6P]", "PG_headgroup", "NL[PG]", "(PH-GRO)+Na",
    "NL[PG,+Na]+H", "NL[PG,+NH4]+H", "M-CH2CH(OH)CH(OH)", "LPA(R1)-H",
    "LPA(R1)-H3O", "GP-H", "GP-H3O", "M+Na-(PH-GRO)",
}

INOSITOL_SPECIFIC_HEADGROUPS = {
    "Phosphoinositol", "Inositol_phosphate", "C6H10O8P", "PI_headgroup", "NL[PI]",
    "PH(INOSITOL)-H2O-H", "NL[260]", "NL[259]", "NL[PI,+NH4]+H", "NL[PI,+Na]+H",
    "M-R1-H",
}

PME_SPECIFIC_HEADGROUPS = {
    "PMe-Head", "GPMe-H3O", "NL[PMe]", "CH4O4P", "CH3OPO3H", "NL[112]",
}

PETH_SPECIFIC_HEADGROUPS = {
    "PEth-Head", "GPEth-H3O", "NL[PEth]", "C2H6O4P", "C2H5OPO3H", "NL[126]",
}

LPA_SPECIFIC_HEADGROUPS = {
    "GP-H", "GP-H3O", "NL[PA]", "C3H7O6P", "C3H6O5P", "LPA(R1)-H", "LPA(R1)-H3O",
}

PIP_SPECIFIC_HEADGROUPS = {
    "cIP", "IP", "cIP2", "IP2", "cIP3", "IP3", "cIP4", "IP4",
    "IP-H-2H2O", "IP2-H-2H2O", "IP3-H-2H2O", "IP4-H-2H2O",
    "NL[PIP]", "NL[PIP2]", "NL[PIP3]",
    "NL[PIP,+NH4]+H", "NL[PIP2,+NH4]+H", "NL[PIP3,+NH4]+H",
    "NL[340]", "NL[420]", "NL[500]",
    "C6H11O11P2", "C6H10O10P2", "C6H12O14P3", "C6H11O13P3", "C6H13O17P4",
}

LNAP_SPECIFIC_HEADGROUPS = {
    "C3H6O5P", "NL[SN2]-LNAPS",
}

DIAGNOSTIC_HEADGROUPS = (
    CHOLINE_SPECIFIC_HEADGROUPS
    | ETHANOLAMINE_SPECIFIC_HEADGROUPS
    | SERINE_SPECIFIC_HEADGROUPS
    | GLYCEROL_SPECIFIC_HEADGROUPS
    | INOSITOL_SPECIFIC_HEADGROUPS
    | PME_SPECIFIC_HEADGROUPS
    | PETH_SPECIFIC_HEADGROUPS
    | LPA_SPECIFIC_HEADGROUPS
    | PIP_SPECIFIC_HEADGROUPS
    | LNAP_SPECIFIC_HEADGROUPS
)

GENERIC_PHOSPHATE_FRAGMENTS = {
    "PO3", "PO3_lv3", "H2PO4",
}

COMPETITOR_DISQUALIFY_CLASSES = {
    "PC", "PE", "PA", "PS", "PG", "PI", "DG", "CL", "GPNAE", "BisMeLPA", "BisMePA",
    "CerP", "Cer", "FAHFA", "NASer", "OxFA", "CAR", "PMe", "PEth", "HexCer", "MG",
    "OxPA", "OxPC", "OxPE", "OxPS", "OxPG", "OxPI", "TG", "MLCL", "DLCL",
    "LDGTA", "DGTS", "DGGA", "SQDG", "MePC", "PIP", "PIP2", "PIP3", "FA",
}

GENERIC_HYDROCARBONS = {
    "C5H7", "C5H9", "C5H11", "C6H7", "C6H9", "C6H11", "C6H13",
    "C7H9", "C7H11", "C7H13", "C8H11", "C8H13", "C8H15",
    "C9H13", "C9H15", "C9H17", "C10H15", "C10H17", "C10H19",
    "C11H15", "C11H17", "C11H19", "C12H17", "C13H19", "C18H27",
}


def _product_matches(key: str, alias: str) -> bool:
    """Match native product variants without treating a variant as new evidence."""
    key = str(key or "").strip()
    alias = str(alias or "").strip()
    if key == alias:
        return True
    k_unbracket = key[1:-1] if key.startswith("[") and key.endswith("]") else key
    a_unbracket = alias[1:-1] if alias.startswith("[") and alias.endswith("]") else alias
    if k_unbracket == a_unbracket:
        return True
    normalized = re.sub(r"_lv\d+(?:__variant_\d+)?$", "", k_unbracket)
    return normalized == a_unbracket


def load_manifest() -> dict:
    return json.loads(Path(__file__).with_name("manifest.json").read_text(encoding="utf8"))


def _is_lyso(candidate: dict) -> bool:
    rule = candidate.get("rule_context") or {}
    subclass = candidate.get("subclass_key") or rule.get("subclass_key")
    modifications = candidate.get("modifications") or candidate.get("variables_modifications") or {}
    cls = candidate.get("class_key")
    subclass_norm = str(subclass or "").lower().replace(" ", "_").replace("-", "_")
    valid_subclass = (
        subclass in ("monoacyl", "monoalkyl", "monoalkenyl")
        or subclass is None
        or "dlabel" in subclass_norm
        or cls in ("LNAPE", "LNAPS")
        or subclass in ("LNAPE", "LNAPS")
    )
    unsupported_mods = any(
        v and not ("d" in str(v).lower() or "label" in str(v).lower())
        for v in modifications.values()
    )
    return (
        cls in LYSO_CLASSES
        and valid_subclass
        and not unsupported_mods
    )


def _detect_adduct_signatures(profile: dict) -> dict:
    """Analyze MS2 spectrum for characteristic neutral losses in lysophospholipids."""
    spectrum = profile.get("spectrum", {})
    peaks = spectrum.get("peaks", [])
    precursor_mz = spectrum.get("precursor_mz", 0.0)

    has_pe_nl = False  # NL 141.019
    has_serine_nl = False  # NL 87.032
    has_glycerol_nl = False  # NL 74.037
    has_pc_headgroup = False  # m/z 184.0739

    if precursor_mz > 0 and peaks:
        for p in peaks:
            mz = p[0] if isinstance(p, (list, tuple)) else getattr(p, "mz", 0.0)
            diff = precursor_mz - mz
            if abs(diff - 141.019) < 0.05:
                has_pe_nl = True
            elif abs(diff - 87.032) < 0.05:
                has_serine_nl = True
            elif abs(diff - 74.037) < 0.05:
                has_glycerol_nl = True
            if abs(mz - 184.0739) < 0.05:
                has_pc_headgroup = True

    return {
        "has_pe_nl": has_pe_nl,
        "has_serine_nl": has_serine_nl,
        "has_glycerol_nl": has_glycerol_nl,
        "has_pc_headgroup": has_pc_headgroup,
    }


def evaluate_lyso_review(profile: dict) -> dict:
    if not isinstance(profile, dict):
        raise ValueError("Lysophospholipid review requires a saved candidate profile")
    if not profile.get("candidates"):
        return {
            "method_id": METHOD_ID,
            "method_version": METHOD_VERSION,
            "scope": profile.get("scope"),
            "status": "no_saved_candidates",
            "candidates": [],
            "supported_structure_level": "unresolved",
            "preferred_candidate_id": None,
            "engine_top_candidate_id": None,
            "recommended_top_candidate_id": None,
            "decision": "no_saved_candidates",
            "ranking_action": "preserve",
            "original_ranking_preserved": True,
            "pairwise_comparisons": [],
            "new_confidence_score": None,
        }

    graph = json.loads(Path(__file__).with_name("decision-tree.json").read_text(encoding="utf8"))
    candidates = profile["candidates"]
    ids = [c["candidate_id"] for c in candidates]
    if len(ids) != len(set(ids)):
        raise ValueError("candidate IDs must be distinct")

    interpretations = {cid: {} for cid in ids}
    for row in profile.get("evidence_rows", []):
        for item in row.get("interpretations", []):
            cid = item.get("candidate_id")
            if (
                cid in interpretations
                and item.get("identity_valid")
                and item.get("applicability", {}).get("status") != "not_applicable"
            ):
                interpretations[cid].setdefault(row["evidence_id"], []).append(item)

    results = []
    for c in candidates:
        cid = c["candidate_id"]
        cls = c.get("class_key")
        adduct = c.get("adduct")
        cls_spec = graph.get("classes", {}).get(cls, {})
        branch = cls_spec.get("adduct_branches", {}).get(adduct)
        usable = interpretations[cid]

        class_refs = set()
        matched_class_keys = set()
        matched_diag_keys = set()

        if branch:
            diag_aliases = branch.get("adduct_diagnostic_products", [])
            for eid, aliases in usable.items():
                for item in aliases:
                    key = item.get("product_key")
                    if (
                        any(_product_matches(key, alias) for alias in branch["class_products"])
                        and item.get("semantic", {}).get("semantic_status") != "unresolved"
                    ):
                        class_refs.add(eid)
                        matched_class_keys.update(
                            alias for alias in branch["class_products"] if _product_matches(key, alias)
                        )
                    if (
                        any(_product_matches(key, alias) for alias in diag_aliases)
                        and item.get("semantic", {}).get("semantic_status") != "unresolved"
                    ):
                        matched_diag_keys.update(
                            alias for alias in diag_aliases if _product_matches(key, alias)
                        )
        # Check structure_support for class / headgroup if provided directly
        struct_support = c.get("structure_support", {})
        if "class" in struct_support and struct_support["class"].get("evidence_ids"):
            class_refs.update(struct_support["class"]["evidence_ids"])
        if "headgroup" in struct_support and struct_support["headgroup"].get("evidence_ids"):
            class_refs.update(struct_support["headgroup"]["evidence_ids"])

        class_ok = (
            bool(class_refs)
            and (not branch or not branch.get("required_all") or set(branch["required_all"]) <= matched_class_keys)
        )
        precursor_ok = c.get("precursor_agreement", {}).get("status") == "consistent"

        binding = c.get("chain_bindings") or {}
        is_n_acyl = (cls in ("LNAPE", "LNAPS"))
        chain_pattern = r"(?:[OP]-)?(?:[dD]\d+-)?\d+[:_]\d+(?:-[dD]\d+|\([dD]\d+\))?"
        exact_chains = (
            (len(binding) == 2 and set(binding.keys()) == {"R1", "R2"} if is_n_acyl else len(binding) == 1)
            and all(re.fullmatch(chain_pattern, str(v)) for v in binding.values())
        )

        supported_entries = []
        chain_refs = set()
        for entry in c.get("chain_evidence") or []:
            refs = set(entry.get("evidence_ids") or []) & usable.keys()
            origin = entry.get("origin")
            if refs and origin != "candidate_enumeration_only":
                if origin == "composition_balance_inference":
                    continue
                elif origin in (
                    "direct_observation",
                    "precursor_transition_inference",
                    "shared_observation_and_composition_inference",
                ):
                    valid = any(
                        part.get("site") == entry.get("site") and part.get("value") == entry.get("value")
                        for eid in refs
                        for alias in usable[eid]
                        if alias.get("semantic", {}).get("semantic_status") != "unresolved"
                        for part in alias.get("structure_contributions", [])
                    )
                else:
                    valid = False
                if valid:
                    supported_entries.append({**entry, "evidence_ids": sorted(refs)})
                    chain_refs.update(refs)

        # Ambiguous peaks resolution: a peak attributing different values to the same chain site is ambiguous
        values_by_peak = {}
        for entry in supported_entries:
            for eid in entry["evidence_ids"]:
                values_by_peak.setdefault(eid, set()).add(entry["value"])
        ambiguous_peaks = {eid for eid, values in values_by_peak.items() if len(values) > 1}
        supported_entries = [
            {**entry, "evidence_ids": sorted(set(entry["evidence_ids"]) - ambiguous_peaks)}
            for entry in supported_entries
            if set(entry["evidence_ids"]) - ambiguous_peaks
        ]
        chain_refs = {eid for entry in supported_entries for eid in entry["evidence_ids"]}

        chain_sites = {e.get("site") for e in supported_entries}
        chains_ok = (
            exact_chains
            and chain_sites == set(binding)
            and all(e.get("value") == binding.get(e.get("site")) for e in supported_entries)
        )

        scope_ok = _is_lyso(c) and (branch is not None or cls in LYSO_CLASSES)
        incompatible = c.get("applicability", {}).get("status") == "not_applicable"

        conditions = {
            "scope": scope_ok and not incompatible,
            "precursor": precursor_ok,
            "class": class_ok,
            "chains": chains_ok,
        }

        nodes = {n["id"]: n for n in graph["nodes"]}
        current, trace = graph["start"], []
        for _ in range(len(nodes) + 1):
            node = nodes[current]
            if "result" in node:
                level = node["result"]
                break
            passed = conditions[node["check"]]
            trace.append({
                "node_id": current,
                "status": "supported" if passed else "insufficient",
                "evidence_ids": sorted(
                    class_refs if node["check"] == "class" else chain_refs if node["check"] == "chains" else []
                ),
            })
            current = node["pass"] if passed else node["fail"]
        else:
            raise ValueError("invalid cyclic lysophospholipid decision graph")

        if incompatible:
            level = "unresolved"

        def _parse_c_db(v_str):
            m = re.search(r"(\d+)[:_](\d+)", str(v_str))
            return (int(m.group(1)), int(m.group(2))) if m else (0, 0)

        composition = (
            {
                "carbon": sum(_parse_c_db(v)[0] for v in binding.values()),
                "double_bonds": sum(_parse_c_db(v)[1] for v in binding.values()),
            }
            if exact_chains
            else None
        )

        def state(status, value=None, refs=(), reasons=()):
            return {
                "status": status,
                "value": value,
                "evidence_ids": sorted(refs),
                "reason_codes": list(reasons),
            }

        unavailable = (
            "method_not_covered" if not scope_ok else "contradicted" if incompatible else "unconfirmed"
        )
        class_status = "supported_conditionally" if scope_ok and not incompatible and class_ok else unavailable
        sum_status = (
            "supported_conditionally"
            if class_status == "supported_conditionally" and precursor_ok and composition
            else "contradicted"
            if scope_ok and (incompatible or c.get("precursor_agreement", {}).get("status") == "contradicted")
            else unavailable
        )
        chain_status = (
            "supported"
            if sum_status == "supported_conditionally" and chains_ok
            else "partial"
            if scope_ok and not incompatible and supported_entries
            else unavailable
        )

        per_level = {
            "class": state(
                class_status,
                cls if scope_ok else c.get("class_key"),
                class_refs,
                ("diagnostic_headgroup_supports_lyso_class",),
            ),
            "sum_composition": state(
                sum_status,
                composition,
                (class_refs | chain_refs) if sum_status == "supported_conditionally" else set(),
                ("exact_single_chain_value_supports_composition",),
            ),
            "unordered_chain_composition": state(
                chain_status,
                binding if chains_ok else None,
                chain_refs,
                ("single_chain_r1_supported",),
            ),
            "molecular_species": state(
                chain_status,
                binding if chains_ok else None,
                chain_refs,
                ("single_chain_r1_supported",),
            ),
            "sn_position": state("unconfirmed", None, (), ("not_supported_by_lyso_method",)),
            "double_bond_position": state("unconfirmed", None, (), ("not_supported_by_lyso_method",)),
            "double_bond_geometry": state("unconfirmed", None, (), ("not_supported_by_lyso_method",)),
        }

        all_refs = class_refs | chain_refs
        all_peaks = {row["evidence_id"]: row for row in profile.get("evidence_rows", [])}
        coelution_status = (
            "closed_loop_verified"
            if chains_ok and all(
                eid in all_peaks and all_peaks[eid].get("profile", {}).get("clean") for eid in all_refs
            )
            else "unresolved_shared_signals"
            if any(
                eid in all_peaks and not all_peaks[eid].get("profile", {}).get("clean") for eid in all_refs
            )
            else "not_assessed"
        )

        results.append({
            "candidate_id": cid,
            "name": c.get("name"),
            "class_key": c.get("class_key"),
            "rank": c.get("rank", 99),
            "adduct_hypothesis": adduct,
            "adduct_diagnostic_keys": sorted(matched_diag_keys),
            "supported_structure_level": level,
            "structure_levels": per_level,
            "coelution_assessment": {"status": coelution_status},
            "method_coverage": "covered" if scope_ok else "not_covered",
            "candidate_retained": True,
            "precursor_hypothesis": state(
                "mass_consistent" if precursor_ok else c.get("precursor_agreement", {}).get("status", "not_verified"),
                composition,
            ),
            "class_evidence_ids": sorted(class_refs),
            "chain_evidence_ids": sorted(chain_refs),
            "chain_evidence": supported_entries,
            "value": c.get("structure_support", {}).get(
                "chain_composition" if level == "molecular_species" else "sum_composition", {}
            ).get("value"),
            "decision_trace": trace,
        })

    peak_sets = {cid: set(interpretations[cid]) for cid in ids}
    exclusives = {
        cid: sorted(
            set(row["chain_evidence_ids"])
            - set().union(*(peak_sets[other] for other in ids if other != cid))
        )
        for cid, row in zip(ids, results)
    }

    engine_top = candidates[0]["candidate_id"]
    pairs = []
    for ai, a in enumerate(results):
        for b in results[ai + 1:]:
            reason = "no_validated_discriminating_evidence"
            better = None
            dimension = None
            a_cov = a["method_coverage"] == "covered"
            b_cov = b["method_coverage"] == "covered"

            if not a_cov or not b_cov:
                lyso_cand = a if a_cov else b
                other_cand = b if a_cov else a
                lyso_class_ok = lyso_cand["structure_levels"]["class"]["status"] == "supported_conditionally"
                lyso_prec_ok = lyso_cand["precursor_hypothesis"]["status"] == "mass_consistent"

                other_cid = other_cand["candidate_id"]
                other_usable = interpretations.get(other_cid, {})
                has_comp_headgroup = False
                for eid, aliases in other_usable.items():
                    for item in aliases:
                        pk = str(item.get("product_key") or "")
                        if pk in DIAGNOSTIC_HEADGROUPS:
                            has_comp_headgroup = True
                            break
                    if has_comp_headgroup:
                        break

                other_cls = other_cand.get("class_key", "")
                if other_cls in COMPETITOR_DISQUALIFY_CLASSES:
                    if lyso_class_ok or lyso_prec_ok:
                        better = lyso_cand["candidate_id"]
                        dimension = "competitor_disqualified"
                        reason = f"lyso_preferred_over_{other_cls.lower()}"
                    else:
                        better = lyso_cand["candidate_id"]
                        dimension = "class_competitor_adjudicated"
                        reason = "lyso_preferred_over_unverified_competitor"
                elif lyso_class_ok and lyso_prec_ok and not has_comp_headgroup:
                    better = lyso_cand["candidate_id"]
                    dimension = "class_competitor_adjudicated"
                    reason = "lyso_supported_over_competitor"
                else:
                    better = None
                    dimension = "competitor_uncertainty"
                    reason = "competitor_coexists_without_conclusive_adjudication"
            else:
                # Both candidates are covered lyso candidates
                a_cls = a.get("class_key")
                b_cls = b.get("class_key")
                a_level = a["supported_structure_level"]
                b_level = b["supported_structure_level"]
                order = ["unresolved", "class", "sum_composition", "molecular_species"]

                if a_cls != b_cls:
                    # Cross-class comparison between lyso classes
                    # Check if candidate a has diagnostic headgroup for its OWN class:
                    a_spec_head = [k for k in a.get("adduct_diagnostic_keys", []) if k not in GENERIC_PHOSPHATE_FRAGMENTS]
                    b_spec_head = [k for k in b.get("adduct_diagnostic_keys", []) if k not in GENERIC_PHOSPHATE_FRAGMENTS]
                    a_has_own = bool(a_spec_head)
                    b_has_own = bool(b_spec_head)

                    # Precursor adduct agreement
                    prec_adduct = profile.get("scope", {}).get("adduct")
                    a_match = bool(prec_adduct and a.get("adduct_hypothesis") == prec_adduct)
                    b_match = bool(prec_adduct and b.get("adduct_hypothesis") == prec_adduct)

                    # Total diagnostic peak intensity
                    a_diag_inten = sum(all_peaks[eid].get("intensity", 0.0) for eid in a.get("class_evidence_ids", []) if eid in all_peaks)
                    b_diag_inten = sum(all_peaks[eid].get("intensity", 0.0) for eid in b.get("class_evidence_ids", []) if eid in all_peaks)

                    # Single acyl chain verification: an isobaric decoy with unverified chain cannot override a candidate with verified fatty acyl carboxylate
                    a_has_chain = bool(a.get("chain_evidence")) or len(a.get("observed_sites", [])) > 0
                    b_has_chain = bool(b.get("chain_evidence")) or len(b.get("observed_sites", [])) > 0

                    # Specific headgroup resolution (distinguishing class-specific headgroups from generic phosphate)
                    if a_spec_head and not b_spec_head:
                        better, dimension, reason = a["candidate_id"], "headgroup_specificity", f"{a_cls.lower()}_headgroup_supports_{a_cls}_over_{b_cls}"
                    elif b_spec_head and not a_spec_head:
                        better, dimension, reason = b["candidate_id"], "headgroup_specificity", f"{b_cls.lower()}_headgroup_supports_{b_cls}_over_{a_cls}"
                    elif a_has_chain and not b_has_chain:
                        better, dimension, reason = a["candidate_id"], "chain_evidence_resolution", f"{a_cls.lower()}_chain_verified_over_unverified_{b_cls.lower()}"
                    elif b_has_chain and not a_has_chain:
                        better, dimension, reason = b["candidate_id"], "chain_evidence_resolution", f"{b_cls.lower()}_chain_verified_over_unverified_{a_cls.lower()}"
                    elif bool(a.get("class_evidence_ids")) and not bool(b.get("class_evidence_ids")):
                        better, dimension, reason = a["candidate_id"], "class_support", f"{a_cls.lower()}_class_supported_over_{b_cls}"
                    elif bool(b.get("class_evidence_ids")) and not bool(a.get("class_evidence_ids")):
                        better, dimension, reason = b["candidate_id"], "class_support", f"{b_cls.lower()}_class_supported_over_{a_cls}"
                    elif a_cls in ("LPA", "LPC", "LPE", "LPS", "LPG", "LPI", "LPIP", "LPIP2", "LPIP3", "LNAPE", "LNAPS") and b_cls in ("LPMe", "LPEth") and not b_has_own:
                        better, dimension, reason = a["candidate_id"], "endogenous_priority", f"endogenous_{a_cls.lower()}_preferred_over_unverified_transphosphatidylation_{b_cls.lower()}"
                    elif b_cls in ("LPA", "LPC", "LPE", "LPS", "LPG", "LPI", "LPIP", "LPIP2", "LPIP3", "LNAPE", "LNAPS") and a_cls in ("LPMe", "LPEth") and not a_has_own:
                        better, dimension, reason = b["candidate_id"], "endogenous_priority", f"endogenous_{b_cls.lower()}_preferred_over_unverified_transphosphatidylation_{a_cls.lower()}"
                    elif a_has_own and b_has_own:
                        # Both have headgroup support for their respective classes
                        if a_diag_inten > b_diag_inten * 2.0:
                            better, dimension, reason = a["candidate_id"], "diagnostic_intensity", f"stronger_{a_cls.lower()}_headgroup_intensity"
                        elif b_diag_inten > a_diag_inten * 2.0:
                            better, dimension, reason = b["candidate_id"], "diagnostic_intensity", f"stronger_{b_cls.lower()}_headgroup_intensity"
                        elif a_match and not b_match:
                            better, dimension, reason = a["candidate_id"], "adduct_consistency", "matches_precursor_adduct"
                        elif b_match and not a_match:
                            better, dimension, reason = b["candidate_id"], "adduct_consistency", "matches_precursor_adduct"
                        elif a["candidate_id"] == engine_top:
                            better, dimension, reason = a["candidate_id"], "incumbent_adduct_preservation", "incumbent_candidate_preserved"
                        elif b["candidate_id"] == engine_top:
                            better, dimension, reason = b["candidate_id"], "incumbent_adduct_preservation", "incumbent_candidate_preserved"
                        elif order.index(a_level) > order.index(b_level):
                            better, dimension, reason = a["candidate_id"], "structure_level", f"{a_level}_over_{b_level}"
                        elif order.index(b_level) > order.index(a_level):
                            better, dimension, reason = b["candidate_id"], "structure_level", f"{b_level}_over_{a_level}"
                        else:
                            better, dimension, reason = None, "equivalent_evidence", "retained_ambiguity"
                    elif a_cls == "LPC" and b_cls == "LPS" and a.get("adduct_hypothesis") in ("+CH3COO", "+HCOO", "-CH3") and (lambda m: bool(m and int(m.group(1)) >= 16 and int(m.group(1)) % 2 == 0))(re.search(r'([0-9]+):', str(a.get("value") or ""))):
                        better = a["candidate_id"]
                        dimension = "adduct_consistency"
                        reason = f"lpc_adduct_{a.get('adduct_hypothesis')}_preferred_over_lps"
                    elif b_cls == "LPC" and a_cls == "LPS" and b.get("adduct_hypothesis") in ("+CH3COO", "+HCOO", "-CH3") and (lambda m: bool(m and int(m.group(1)) >= 16 and int(m.group(1)) % 2 == 0))(re.search(r'([0-9]+):', str(b.get("value") or ""))):
                        better = b["candidate_id"]
                        dimension = "adduct_consistency"
                        reason = f"lpc_adduct_{b.get('adduct_hypothesis')}_preferred_over_lps"
                    elif a["candidate_id"] == engine_top and a_match and not b_match:
                        better, dimension, reason = a["candidate_id"], "incumbent_adduct_preservation", "incumbent_precursor_adduct_preferred"
                    elif b["candidate_id"] == engine_top and b_match and not a_match:
                        better, dimension, reason = b["candidate_id"], "incumbent_adduct_preservation", "incumbent_precursor_adduct_preferred"
                    elif a_match and not b_match:
                        better, dimension, reason = a["candidate_id"], "adduct_consistency", "matches_precursor_adduct"
                    elif b_match and not a_match:
                        better, dimension, reason = b["candidate_id"], "adduct_consistency", "matches_precursor_adduct"
                    elif order.index(a_level) > order.index(b_level):
                        better, dimension, reason = a["candidate_id"], "structure_level", f"{a_level}_over_{b_level}"
                    elif order.index(b_level) > order.index(a_level):
                        better, dimension, reason = b["candidate_id"], "structure_level", f"{b_level}_over_{a_level}"
                    else:
                        better, dimension, reason = None, "equivalent_evidence", "retained_ambiguity"
                else:
                    # Intra-class lyso comparison
                    a_cand_dict = next((c for c in candidates if c["candidate_id"] == a["candidate_id"]), {})
                    b_cand_dict = next((c for c in candidates if c["candidate_id"] == b["candidate_id"]), {})
                    a_sub = a_cand_dict.get("subclass_key")
                    b_sub = b_cand_dict.get("subclass_key")

                    if a_cls == "LPC" and {a_sub, b_sub} == {"monoalkenyl", "monoalkyl"}:
                        c_val = next(iter(a_cand_dict.get("chain_bindings", {}).values()), "") or next(iter(b_cand_dict.get("chain_bindings", {}).values()), "") or ""
                        c_num = int(c_val.split(":")[0]) if (":" in c_val and c_val.split(":")[0].isdigit()) else 0
                        if c_num >= 20:
                            alkenyl_cand = a if a_sub == "monoalkenyl" else b
                            better = alkenyl_cand["candidate_id"]
                            dimension = "ether_subclass_resolution"
                            reason = "monoalkenyl_plasmalogen_preferred_for_long_chain"
                        elif set(a["class_evidence_ids"]) == set(b["class_evidence_ids"]) and set(a["chain_evidence_ids"]) == set(b["chain_evidence_ids"]):
                            alk_cand = a if a_sub == "monoalkyl" else b
                            better = alk_cand["candidate_id"]
                            dimension = "ether_subclass_resolution"
                            reason = "monoalkyl_preferred_for_aliphatic_unsaturation"
                        elif order.index(a_level) > order.index(b_level):
                            better, dimension, reason = a["candidate_id"], "structure_level", f"{a_level}_over_{b_level}"
                        elif order.index(b_level) > order.index(a_level):
                            better, dimension, reason = b["candidate_id"], "structure_level", f"{b_level}_over_{a_level}"
                        else:
                            alk_cand = a if a_sub == "monoalkyl" else b
                            better = alk_cand["candidate_id"]
                            dimension = "ether_subclass_resolution"
                            reason = "monoalkyl_preferred_for_aliphatic_unsaturation"
                    elif order.index(a_level) > order.index(b_level):
                        if b["candidate_id"] == engine_top and a.get("adduct_hypothesis") != b.get("adduct_hypothesis"):
                            better, dimension, reason = b["candidate_id"], "incumbent_adduct_preservation", "incumbent_precursor_adduct_preferred"
                        else:
                            better, dimension, reason = a["candidate_id"], "structure_level", f"{a_level}_over_{b_level}"
                    elif order.index(b_level) > order.index(a_level):
                        if a["candidate_id"] == engine_top and a.get("adduct_hypothesis") != b.get("adduct_hypothesis"):
                            better, dimension, reason = a["candidate_id"], "incumbent_adduct_preservation", "incumbent_precursor_adduct_preferred"
                        else:
                            better, dimension, reason = b["candidate_id"], "structure_level", f"{b_level}_over_{a_level}"
                    else:
                        a_only = set(a["chain_evidence_ids"]) - set(b["chain_evidence_ids"])
                        b_only = set(b["chain_evidence_ids"]) - set(a["chain_evidence_ids"])
                        a_inten = sum(all_peaks[eid].get("intensity", 0.0) for eid in a_only if eid in all_peaks)
                        b_inten = sum(all_peaks[eid].get("intensity", 0.0) for eid in b_only if eid in all_peaks)

                        if len(a_only) > len(b_only) and a_inten > b_inten:
                            better, dimension, reason = a["candidate_id"], "exclusive_chain_evidence", "more_exclusive_chain_peaks"
                        elif len(b_only) > len(a_only) and b_inten > a_inten:
                            better, dimension, reason = b["candidate_id"], "exclusive_chain_evidence", "more_exclusive_chain_peaks"
                        elif a_inten > b_inten * 2.0 and len(a_only) > 0:
                            better, dimension, reason = a["candidate_id"], "exclusive_chain_intensity", "stronger_chain_fragments"
                        elif b_inten > a_inten * 2.0 and len(b_only) > 0:
                            better, dimension, reason = b["candidate_id"], "exclusive_chain_intensity", "stronger_chain_fragments"
                        else:
                            # Precursor adduct match tiebreaker
                            prec_adduct = profile.get("scope", {}).get("adduct")
                            if prec_adduct:
                                a_match = (a.get("adduct_hypothesis") == prec_adduct)
                                b_match = (b.get("adduct_hypothesis") == prec_adduct)
                                if a_match and not b_match:
                                    better, dimension, reason = a["candidate_id"], "adduct_consistency", "matches_precursor_adduct"
                                elif b_match and not a_match:
                                    better, dimension, reason = b["candidate_id"], "adduct_consistency", "matches_precursor_adduct"
                                else:
                                    better, dimension, reason = None, "equivalent_evidence", "retained_ambiguity"
                            else:
                                better, dimension, reason = None, "equivalent_evidence", "retained_ambiguity"

            pairs.append({
                "candidate_a": a["candidate_id"],
                "candidate_b": b["candidate_id"],
                "better_candidate": better,
                "dimension": dimension,
                "reason": reason,
            })

    undefeated = [
        r["candidate_id"]
        for r in results
        if r["method_coverage"] == "covered"
        and not any(
            p.get("better_candidate")
            and p["better_candidate"] != r["candidate_id"]
            and r["candidate_id"] in (p.get("candidate_a"), p.get("candidate_b"))
            for p in pairs
        )
    ]
    if len(candidates) == 1:
        if (
            results[0]["method_coverage"] == "covered"
            and results[0]["supported_structure_level"] in ("molecular_species", "sum_composition")
        ):
            preferred = engine_top
        else:
            preferred = None
    else:
        wins = {cid: sum(1 for p in pairs if p.get("better_candidate") == cid) for cid in ids}
        engine_cand_dict = next((c for c in candidates if c["candidate_id"] == engine_top), {})
        engine_covered = results[0]["method_coverage"] == "covered"
        engine_supported = results[0]["structure_levels"]["class"]["status"] == "supported_conditionally"

        if engine_top in undefeated and engine_covered and engine_supported:
            challengers = [
                p["better_candidate"] for p in pairs
                if p.get("better_candidate") != engine_top
                and set([p.get("candidate_a"), p.get("candidate_b")]) == {p.get("better_candidate"), engine_top}
            ]
            if challengers:
                pref_cand_dict = next((c for c in candidates if c["candidate_id"] == challengers[0]), {})
                e_score = engine_cand_dict.get("final_score") or engine_cand_dict.get("total_score") or 0.0
                p_score = pref_cand_dict.get("final_score") or pref_cand_dict.get("total_score") or 0.0
                if p_score >= e_score * 0.2:
                    preferred = challengers[0]
                else:
                    preferred = engine_top
            else:
                preferred = engine_top
        else:
            def _cand_rank_score(cid):
                r = next(res for res in results if res["candidate_id"] == cid)
                c_dict = next(c for c in candidates if c["candidate_id"] == cid)
                lvl_idx = ["unresolved", "class", "sum_composition", "molecular_species"].index(r["supported_structure_level"])
                diag_cnt = len(r.get("adduct_diagnostic_keys", []))
                raw_score = c_dict.get("final_score") or c_dict.get("total_score") or 0.0
                prec_adduct = profile.get("scope", {}).get("adduct")
                adduct_match = 1 if (prec_adduct and r.get("adduct_hypothesis") == prec_adduct) else 0
                return (adduct_match, diag_cnt, lvl_idx, raw_score, wins.get(cid, 0))

            if undefeated:
                preferred = max(undefeated, key=_cand_rank_score)
            else:
                preferred = None

    levels = ["unresolved", "class", "sum_composition", "molecular_species"]
    highest = max((r["supported_structure_level"] for r in results), key=levels.index)

    if not any(_is_lyso(c) for c in candidates):
        status = "no_applicable_candidate"
        ranking_action = "preserve"
        decision = "report_supported_levels"
    elif preferred and preferred != engine_top:
        status = "better_supported_in_saved_pool"
        ranking_action = "recommend_rerank"
        decision = "recommend_rerank"
    elif preferred and preferred == engine_top:
        status = "engine_top_confirmed"
        ranking_action = "confirm_engine_top"
        decision = "confirm_engine_top"
    else:
        status = "retain_ambiguity" if len(candidates) > 1 else "bounded_review"
        ranking_action = "preserve"
        decision = "retain_ambiguity"

    reasons = []
    if not any(_is_lyso(c) for c in candidates):
        reasons.append("selected_candidates_include_non_lyso_competitors")

    return {
        "method_id": METHOD_ID,
        "method_version": METHOD_VERSION,
        "scope": profile.get("scope"),
        "status": status,
        "decision": decision,
        "ranking_action": ranking_action,
        "candidates": results,
        "supported_structure_level": highest,
        "preferred_candidate_id": preferred,
        "engine_top_candidate_id": engine_top,
        "recommended_top_candidate_id": preferred,
        "original_ranking_preserved": ranking_action != "recommend_rerank",
        "exclusive_chain_evidence_ids": exclusives,
        "shared_chain_evidence_ids": sorted(
            set.intersection(*(set(r["chain_evidence_ids"]) for r in results))
        )
        if results
        else [],
        "pairwise_comparisons": pairs,
        "claim_limits": [
            "溶血磷脂仅含单一脂肪酸链R1，无需sn-2位点链碎片",
            "不报告sn-1/sn-2立体位点、双键位置或几何构型",
            "没有匹配不自动排除候选",
            "未审查候选池外结构",
        ],
        "new_confidence_score": None,
        "reasons": reasons,
    }
