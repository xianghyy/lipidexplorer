"""Decision-tree review and ranking recommendation for NAGABA (N-acyl aminobutanoates)."""
from __future__ import annotations

import json
from pathlib import Path
import re


def _is_nagaba(cand: dict) -> bool:
    ck = cand.get("class_key")
    if ck in ("NAGABA",):
        return True
    sub = cand.get("subclass_key") or cand.get("subclass_name")
    if sub in ("N-acyl aminobutanoates", "N-acyl gamma-aminobutanoates"):
        return True
    name = str(cand.get("name") or "")
    return name.startswith(("NAGABA", "GABA(", "N-acyl GABA", "N-acyl aminobutanoate"))


def _product_matches(actual: str | None, expected: str) -> bool:
    if not actual:
        return False
    a, e = actual.strip(), expected.strip()
    if a == e:
        return True
    norm_a = re.sub(r"\s+", " ", a)
    norm_e = re.sub(r"\s+", " ", e)
    if norm_a == norm_e:
        return True
    if a.replace(" ", "") == e.replace(" ", ""):
        return True
    for pat in (r"^NL\[(.*)\]$", r"^(R\d+)-H$", r"^(R\d+)-CO$", r"^(R\d+)-H2O$", r"^M-CO2-H$"):
        m_a = re.match(pat, a)
        m_e = re.match(pat, e)
        if m_a and m_e:
            return True
    return False


def evaluate_nagaba_review(profile: dict) -> dict:
    """Evaluate structural evidence for NAGABA candidates against the decision tree."""
    if not profile.get("candidates"):
        return {
            "summary": "No saved candidates available for NAGABA review.",
            "candidates": [],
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

    interpretations: dict[str, dict[str, list[dict]]] = {cid: {} for cid in ids}
    for row in profile.get("evidence_rows", []):
        for item in row.get("interpretations", []):
            cid = item.get("candidate_id")
            if (cid in interpretations and item.get("identity_valid")
                    and item.get("applicability", {}).get("status") != "not_applicable"):
                interpretations[cid].setdefault(row["evidence_id"], []).append(item)

    results = []
    for c in candidates:
        cid = c["candidate_id"]
        raw_adduct = c.get("adduct") or "-H"
        adduct = str(raw_adduct)
        branch = graph["adduct_branches"].get(adduct)
        if not branch:
            if "-H" in adduct:
                branch = graph["adduct_branches"].get("-H")
            elif "+H" in adduct:
                branch = graph["adduct_branches"].get("+H")
            elif "+NH4" in adduct:
                branch = graph["adduct_branches"].get("+NH4")
            else:
                branch = graph["adduct_branches"].get("-H")

        usable = interpretations[cid]
        class_refs, matched_class_keys = set(), set()
        matched_diag_keys = set()
        if branch:
            diag_aliases = branch.get("adduct_diagnostic_products", [])
            for eid, aliases in usable.items():
                for item in aliases:
                    key = item.get("product_key")
                    if any(_product_matches(key, alias) for alias in branch["class_products"]) and item.get("semantic", {}).get("semantic_status") != "unresolved":
                        class_refs.add(eid)
                        matched_class_keys.update(alias for alias in branch["class_products"] if _product_matches(key, alias))
                    if any(_product_matches(key, alias) for alias in diag_aliases) and item.get("semantic", {}).get("semantic_status") != "unresolved":
                        matched_diag_keys.update(alias for alias in diag_aliases if _product_matches(key, alias))

        class_ok = (bool(class_refs) and (not branch.get("required_all") or
                    set(branch["required_all"]) <= matched_class_keys)) if branch else False

        precursor_ok = c.get("precursor_agreement", {}).get("status") == "consistent"

        binding = c.get("chain_bindings") or {}
        # NAGABA strictly possesses 1 chain
        expected_chains = 1
        exact_chains = len(binding) == expected_chains and all(re.fullmatch(r"\d+:\d+", str(v)) for v in binding.values())

        supported_entries, chain_refs = [], set()
        for entry in c.get("chain_evidence") or []:
            refs = set(entry.get("evidence_ids") or []) & usable.keys()
            origin = entry.get("origin")
            if refs and origin != "candidate_enumeration_only":
                if origin == "composition_balance_inference":
                    continue
                elif origin in ("direct_observation", "precursor_transition_inference",
                                "shared_observation_and_composition_inference"):
                    valid = any(part.get("site") == entry.get("site") and part.get("value") == entry.get("value")
                                for eid in refs for alias in usable[eid]
                                if alias.get("semantic", {}).get("semantic_status") != "unresolved"
                                for part in alias.get("structure_contributions", []))
                else:
                    valid = False
                if valid:
                    supported_entries.append({**entry, "evidence_ids": sorted(refs)})
                    chain_refs.update(refs)

        # Direct chain matching from usable evidence if chain_evidence was empty
        if exact_chains and class_ok:
            for site, val in binding.items():
                if any(e["site"] == site for e in supported_entries):
                    continue
                site_refs = set()
                target_pks = ("R1-H", "R1-CO", "R1-H2O")
                for eid, aliases in usable.items():
                    for item in aliases:
                        pk = str(item.get("product_key") or "")
                        if pk in target_pks or any(_product_matches(pk, tp) for tp in target_pks):
                            site_refs.add(eid)
                # For single-chain NAGABA, if chain fragment is not observed directly but GABA diagnostic is verified
                if not site_refs and precursor_ok and matched_diag_keys:
                    site_refs = set(class_refs)
                if site_refs:
                    supported_entries.append({
                        "site": site,
                        "value": val,
                        "origin": "direct_observation" if any(
                            str(item.get("product_key") or "") in ("R1-H", "R1-CO", "R1-H2O")
                            for eid in site_refs for item in usable.get(eid, [])
                        ) else "precursor_transition_inference",
                        "evidence_ids": sorted(site_refs)
                    })
                    chain_refs.update(site_refs)

        chain_sites = {e.get("site") for e in supported_entries}
        chains_ok = exact_chains and chain_sites == set(binding) and all(
            e.get("value") == binding.get(e.get("site")) for e in supported_entries)

        scope_ok = _is_nagaba(c) and branch is not None
        incompatible = c.get("applicability", {}).get("status") == "not_applicable" or (len(binding) > 0 and len(binding) != expected_chains)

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
                "evaluated_conditions": {node["check"]: passed},
                "decision": node["on_pass"] if passed else node["on_fail"],
                "explanation": node["reason"]
            })
            current = node["on_pass"] if passed else node["on_fail"]
        else:
            raise RuntimeError("decision graph exceeded node bound")

        structure_levels = {
            "class": {"status": "supported_conditionally" if class_ok and scope_ok and not incompatible else "unconfirmed",
                      "evidence_ids": sorted(class_refs)},
            "molecular_species": {"status": "supported" if level == "molecular_species" else "unconfirmed",
                                  "evidence_ids": sorted(chain_refs)},
            "sum_composition": {"status": "supported" if level in ("molecular_species", "sum_composition") else "unconfirmed",
                                "evidence_ids": sorted(class_refs | chain_refs)},
            "sn_position": {"status": "unconfirmed", "evidence_ids": []},
            "double_bond_position": {"status": "unconfirmed", "evidence_ids": []},
        }

        evidence_counts = {"class": len(class_refs), "chain": len(chain_refs), "total": len(usable)}
        res_cand = {
            "candidate_id": cid,
            "method_coverage": "covered" if scope_ok and not incompatible else "uncovered",
            "supported_structure_level": level,
            "structure_levels": structure_levels,
            "trace": trace,
            "precursor_hypothesis": {"adduct": adduct, "status": "mass_consistent" if precursor_ok else "inconsistent"},
            "substituent_claims": supported_entries,
            "evidence_counts": evidence_counts,
            "adduct_diagnostic_keys": sorted(matched_diag_keys),
            "rank": c.get("rank", 1),
            "score": c.get("final_score", c.get("score", 0.0)),
        }
        results.append(res_cand)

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
                nagaba_cand = a if a_cov else b
                other_cand = b if a_cov else a
                nagaba_class_ok = nagaba_cand["structure_levels"]["class"]["status"] == "supported_conditionally"
                nagaba_prec_ok = nagaba_cand["precursor_hypothesis"]["status"] == "mass_consistent"

                other_cid = other_cand["candidate_id"]
                other_usable = interpretations.get(other_cid, {})
                has_competing_headgroup = False
                for eid, aliases in other_usable.items():
                    for item in aliases:
                        pk = str(item.get("product_key") or "")
                        if any(term in pk.lower() for term in ("p-cho", "c5h12n", "c2h8no", "d18:1", "sphingoid", "dg_diag")):
                            has_competing_headgroup = True

                if nagaba_class_ok and nagaba_prec_ok and not has_competing_headgroup:
                    better = nagaba_cand["candidate_id"]
                    dimension = "class_specification"
                    reason = "validated_nagaba_headgroup_with_no_competing_discriminant"
            else:
                order = {"molecular_species": 2, "sum_composition": 1, "unresolved": 0}
                la = order.get(a["supported_structure_level"], 0)
                lb = order.get(b["supported_structure_level"], 0)
                if la > lb:
                    better, dimension, reason = a["candidate_id"], "structure_level", "higher_validated_structural_level"
                elif lb > la:
                    better, dimension, reason = b["candidate_id"], "structure_level", "higher_validated_structural_level"
                else:
                    score_a = a["evidence_counts"]["class"] * 2 + a["evidence_counts"]["chain"] * 3
                    score_b = b["evidence_counts"]["class"] * 2 + b["evidence_counts"]["chain"] * 3
                    if score_a > score_b:
                        better, dimension, reason = a["candidate_id"], "evidence_count", "more_validated_fragments"
                    elif score_b > score_a:
                        better, dimension, reason = b["candidate_id"], "evidence_count", "more_validated_fragments"

            pairs.append({
                "candidate_pair": [a["candidate_id"], b["candidate_id"]],
                "better_candidate_id": better,
                "discriminating_dimension": dimension,
                "scientific_rationale": reason,
            })

    win_counts = {cid: 0 for cid in ids}
    for p in pairs:
        if p["better_candidate_id"]:
            win_counts[p["better_candidate_id"]] += 1

    ranked_by_wins = sorted(results, key=lambda x: (
        win_counts.get(x["candidate_id"], 0),
        1 if x["supported_structure_level"] == "molecular_species" else 0,
        1 if x["supported_structure_level"] == "sum_composition" else 0,
        x["evidence_counts"]["total"],
        -x["rank"],
    ), reverse=True)

    top_winner = ranked_by_wins[0]["candidate_id"]
    top_cand_res = next(r for r in results if r["candidate_id"] == top_winner)

    if top_winner == engine_top:
        action = "preserve"
        decision = "preserved_original_top1"
        preserved = True
        preferred = engine_top
    else:
        if top_cand_res["supported_structure_level"] in ("molecular_species", "sum_composition") and top_cand_res["method_coverage"] == "covered":
            action = "recommend_rerank"
            decision = "rerank_suggested"
            preserved = False
            preferred = top_winner
        else:
            action = "preserve"
            decision = "preserved_original_top1"
            preserved = True
            preferred = engine_top

    return {
        "summary": f"NAGABA review concluded with action '{action}'. Preferred candidate is '{preferred}'.",
        "candidates": results,
        "preferred_candidate_id": preferred,
        "engine_top_candidate_id": engine_top,
        "recommended_top_candidate_id": preferred if action == "recommend_rerank" else None,
        "decision": decision,
        "ranking_action": action,
        "original_ranking_preserved": preserved,
        "pairwise_comparisons": pairs,
        "new_confidence_score": 0.95 if action == "recommend_rerank" else None,
    }
