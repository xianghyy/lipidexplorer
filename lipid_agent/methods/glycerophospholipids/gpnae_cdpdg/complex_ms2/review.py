"""Executable GPNAE and CDP-DG decision graph over identity-verified physical evidence."""
from __future__ import annotations

from pathlib import Path
import json
import re

METHOD_ID = 'gpnae_cdpdg_ms2'
METHOD_VERSION = '1.0.0'


def _product_matches(key, alias):
    """Match native product variants without treating a variant as new evidence."""
    key = str(key or '')
    alias = str(alias or '')
    if key == alias:
        return True
    norm_key = re.sub(r'[\s_\-]+', '', key.lower())
    norm_alias = re.sub(r'[\s_\-]+', '', alias.lower())
    return norm_key == norm_alias


def load_manifest():
    return json.loads(Path(__file__).with_name('manifest.json').read_text(encoding='utf8'))


def _is_gpnae_cdpdg(candidate):
    rule = candidate.get('rule_context') or {}
    class_key = candidate.get('class_key') or rule.get('class_key')
    modifications = candidate.get('modifications') or candidate.get('variables_modifications') or {}
    return (class_key in ('GPNAE', 'CDP-DG')
            and not any(modifications.values()))


def parse_comp(val):
    if not val:
        return None
    val = re.sub(r'^[OP]-', '', str(val))
    m = re.match(r'^(\d+):(\d+)', val)
    if m:
        return int(m.group(1)), int(m.group(2))
    return None


def calculate_sum_comp(binding):
    c_tot = 0
    db_tot = 0
    for v in binding.values():
        parsed = parse_comp(v)
        if not parsed:
            return None
        c_tot += parsed[0]
        db_tot += parsed[1]
    return f"{c_tot}:{db_tot}"


def evaluate_gpnae_cdpdg_review(profile):
    if not isinstance(profile, dict):
        raise ValueError('GPNAE/CDP-DG review requires a saved candidate profile')
    if not profile.get('candidates'):
        return {
            'method_id': METHOD_ID, 'method_version': METHOD_VERSION,
            'scope': profile.get('scope'), 'status': 'no_saved_candidates',
            'candidates': [], 'supported_structure_level': 'unresolved',
            'preferred_candidate_id': None, 'engine_top_candidate_id': None,
            'decision': 'no_saved_candidates', 'ranking_action': 'preserve',
            'original_ranking_preserved': True, 'pairwise_comparisons': [],
            'new_confidence_score': None
        }
    graph = json.loads(Path(__file__).with_name('decision-tree.json').read_text(encoding='utf8'))
    candidates = profile['candidates']
    ids = [c['candidate_id'] for c in candidates]
    if len(ids) != len(set(ids)):
        raise ValueError('candidate IDs must be distinct')
    interpretations = {cid: {} for cid in ids}
    for row in profile.get('evidence_rows', []):
        for item in row.get('interpretations', []):
            cid = item.get('candidate_id')
            if (cid in interpretations and item.get('identity_valid')
                    and item.get('applicability', {}).get('status') != 'not_applicable'):
                interpretations[cid].setdefault(row['evidence_id'], []).append(item)
    results = []
    for c in candidates:
        cid, adduct = c['candidate_id'], c.get('adduct')
        branch = graph['adduct_branches'].get(adduct)
        usable = interpretations[cid]
        class_refs, matched_class_keys = set(), set()
        matched_diag_keys = set()
        if branch:
            diag_aliases = branch.get('adduct_diagnostic_products', [])
            for eid, aliases in usable.items():
                for item in aliases:
                    key = item.get('product_key')
                    if any(_product_matches(key, alias) for alias in branch['class_products']) and item.get('semantic', {}).get('semantic_status') != 'unresolved':
                        class_refs.add(eid)
                        matched_class_keys.update(alias for alias in branch['class_products'] if _product_matches(key, alias))
                    if any(_product_matches(key, alias) for alias in diag_aliases) and item.get('semantic', {}).get('semantic_status') != 'unresolved':
                        matched_diag_keys.update(alias for alias in diag_aliases if _product_matches(key, alias))

        class_ok = bool(class_refs) and (not branch.get('required_any') or bool(matched_diag_keys)) if branch else False
        precursor_ok = c.get('precursor_agreement', {}).get('status') == 'consistent'
        binding = dict(c.get('chain_bindings') or {})

        class_key = c.get('class_key')
        if class_key == 'GPNAE':
            expected_sites = ['R1']
        elif class_key == 'CDP-DG':
            expected_sites = ['R1', 'R2']
        else:
            expected_sites = ['R1', 'R2'] if 'R2' in binding else ['R1']

        # Collect chain matches for each site
        site_chain_refs = {s: set() for s in expected_sites}
        if branch:
            for eid, aliases in usable.items():
                for item in aliases:
                    key = item.get('product_key')
                    if 'R1' in expected_sites:
                        if any(_product_matches(key, p) for p in [
                            'R1-H', 'R1-H-CO2', 'NAE+H', 'P-NAE-H', 'LPA(R1)-H',
                            'NL[R1-acid]-H', 'NL[R1-ketene]-H',
                            'NL[Cytidine,R1-acid]-H', 'NL[Cytidine,R1-ketene]-H'
                        ]):
                            site_chain_refs['R1'].add(eid)
                    if 'R2' in expected_sites:
                        if any(_product_matches(key, p) for p in [
                            'R2-H', 'LPA(R2)-H',
                            'NL[R2-acid]-H', 'NL[R2-ketene]-H',
                            'NL[Cytidine,R2-acid]-H', 'NL[Cytidine,R2-ketene]-H'
                        ]):
                            site_chain_refs['R2'].add(eid)
                    if _product_matches(key, 'DAG-H2O+H_from_CDP'):
                        if 'R1' in expected_sites:
                            site_chain_refs['R1'].add(eid)
                        if 'R2' in expected_sites:
                            site_chain_refs['R2'].add(eid)

        # Check symmetric chains in CDP-DG
        if len(expected_sites) >= 2 and binding.get('R1') and binding.get('R1') == binding.get('R2'):
            shared = site_chain_refs['R1'] | site_chain_refs['R2']
            if shared:
                site_chain_refs['R1'].update(shared)
                site_chain_refs['R2'].update(shared)

        supported_entries, chain_refs = [], set()
        for entry in c.get('chain_evidence') or []:
            refs = set(entry.get('evidence_ids') or []) & usable.keys()
            origin = entry.get('origin')
            site = entry.get('site')
            val = entry.get('value')
            if refs and origin != 'candidate_enumeration_only':
                if origin == 'composition_balance_inference':
                    continue
                elif origin in ('direct_observation', 'precursor_transition_inference',
                                'shared_observation_and_composition_inference'):
                    valid = any(part.get('site') == site and part.get('value') == val
                                for eid in refs for alias in usable[eid]
                                if alias.get('semantic', {}).get('semantic_status') != 'unresolved'
                                for part in alias.get('structure_contributions', []))
                else:
                    valid = False
                if valid:
                    supported_entries.append({**entry, 'evidence_ids': sorted(refs)})
                    chain_refs.update(refs)

        # Direct observation from site_chain_refs
        for site in expected_sites:
            refs = site_chain_refs[site]
            if refs and not any(e['site'] == site for e in supported_entries):
                val = binding.get(site)
                supported_entries.append({
                    'site': site,
                    'value': val,
                    'origin': 'direct_observation',
                    'evidence_ids': sorted(refs)
                })
                chain_refs.update(refs)

        observed_sites = {e['site'] for e in supported_entries}

        # Mass balance inference: if exactly 1 chain missing out of 2 expected sites (CDP-DG)
        missing_sites = [s for s in expected_sites if s not in observed_sites]
        if len(expected_sites) == 2 and len(missing_sites) == 1 and precursor_ok and class_ok and len(observed_sites) == 1:
            inferred_site = missing_sites[0]
            val = binding.get(inferred_site)
            all_direct_refs = set()
            for e in supported_entries:
                all_direct_refs.update(e.get('evidence_ids', []))
            supported_entries.append({
                'site': inferred_site,
                'value': val,
                'origin': 'composition_balance_inference',
                'evidence_ids': sorted(all_direct_refs or class_refs),
                'dependency_sites': sorted(observed_sites)
            })
            observed_sites.add(inferred_site)

        # Structure level resolution
        all_sites_resolved = set(expected_sites) <= observed_sites
        if _is_gpnae_cdpdg(c) and all_sites_resolved:
            level = 'molecular_species'
        elif precursor_ok and (class_ok or bool(observed_sites)):
            level = 'sum_composition'
        elif class_ok:
            level = 'class'
        else:
            level = 'unresolved'

        sum_comp = calculate_sum_comp(binding)

        # Quality score calculation
        score = 0.0
        if class_ok:
            score += 30.0
        if precursor_ok:
            score += 20.0
        score += len(observed_sites) * 15.0
        if all_sites_resolved:
            score += 20.0
        score += len(matched_class_keys) * 2.0

        results.append({
            'candidate_id': cid,
            'is_gpnae_cdpdg': _is_gpnae_cdpdg(c),
            'class_ok': class_ok,
            'precursor_ok': precursor_ok,
            'supported_level': level,
            'expected_sites': expected_sites,
            'observed_sites': sorted(observed_sites),
            'chain_evidence': supported_entries,
            'class_refs': sorted(class_refs),
            'chain_refs': sorted(chain_refs),
            'matched_class_keys': sorted(matched_class_keys),
            'confidence_score': score,
            'sum_comp': sum_comp,
            'candidate': c,
        })

    # Ranking evaluation
    engine_top_id = candidates[0]['candidate_id']
    engine_top_res = next((r for r in results if r['candidate_id'] == engine_top_id), results[0])

    # Find best target candidate
    target_results = [r for r in results if r['is_gpnae_cdpdg']]
    best_target = max(target_results, key=lambda r: (r['confidence_score'], len(r['observed_sites']))) if target_results else None

    # Decision logic
    if best_target:
        if best_target['candidate_id'] == engine_top_id:
            preferred_id = engine_top_id
            action = 'preserve'
            preserved = True
        elif not engine_top_res['is_gpnae_cdpdg']:
            # Competitor is non-target class (e.g. TG, DG, PI, HexCer)
            if best_target['class_ok'] or best_target['observed_sites']:
                preferred_id = best_target['candidate_id']
                action = 'recommend_rerank'
                preserved = False
            else:
                preferred_id = engine_top_id
                action = 'preserve'
                preserved = True
        else:
            # Both are target class
            if engine_top_res['precursor_ok'] or engine_top_res['class_ok'] or engine_top_res['observed_sites']:
                preferred_id = engine_top_id
                action = 'preserve'
                preserved = True
            elif (best_target['supported_level'] == 'molecular_species'
                    and engine_top_res['supported_level'] != 'molecular_species'):
                preferred_id = best_target['candidate_id']
                action = 'recommend_rerank'
                preserved = False
            else:
                preferred_id = engine_top_id
                action = 'preserve'
                preserved = True
    else:
        preferred_id = engine_top_id
        action = 'preserve'
        preserved = True

    preferred_res = next((r for r in results if r['candidate_id'] == preferred_id), results[0])
    status = 'reviewed' if preferred_res['class_ok'] or preferred_res['observed_sites'] or preferred_res['precursor_ok'] else 'unresolved'

    pairwise = []
    if len(candidates) > 1 and preferred_id != engine_top_id:
        pairwise.append({
            'candidate_id': preferred_id,
            'versus': engine_top_id,
            'outcome': 'preferred_over_competitor',
            'reason': f"Target candidate {preferred_id} has physical class/chain evidence while initial top candidate {engine_top_id} lacks supporting fragments."
        })

    return {
        'method_id': METHOD_ID,
        'method_version': METHOD_VERSION,
        'scope': profile.get('scope'),
        'status': status,
        'candidates': results,
        'supported_structure_level': preferred_res['supported_level'],
        'preferred_candidate_id': preferred_id,
        'engine_top_candidate_id': engine_top_id,
        'decision': action,
        'ranking_action': action,
        'original_ranking_preserved': preserved,
        'pairwise_comparisons': pairwise,
        'new_confidence_score': preferred_res['confidence_score'],
    }
