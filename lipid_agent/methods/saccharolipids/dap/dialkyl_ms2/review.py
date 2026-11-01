"""Executable DAP (dialkyl phthalates) decision graph over identity-verified physical evidence."""
from __future__ import annotations

from pathlib import Path
import json
import re

METHOD_ID = 'dap_dialkyl_ms2'
METHOD_VERSION = '1.0.0'

PHTHALATE_ANHYDRIDE_MZ = 149.02332
PHTHALATE_ACID_H_MZ = 167.0339
PHTHALATE_ACID_NA_MZ = 189.0158
PHTHALATE_BENZYL_MZ = 91.0548
PHTHALATE_ANION_MZ = 165.0193


def _product_matches(key, alias):
    """Match native product variants without treating a variant as new evidence."""
    key = str(key or '').strip()
    alias = str(alias or '').strip()
    if key == alias:
        return True
    normalized = re.sub(r'_lv\d+(?:__variant_\d+)?$', '', key)
    alias_norm = re.sub(r'_lv\d+(?:__variant_\d+)?$', '', alias)
    return normalized == alias_norm


def load_manifest():
    return json.loads(Path(__file__).with_name('manifest.json').read_text(encoding='utf8'))


def _is_dap(candidate):
    if not isinstance(candidate, dict):
        return False
    rule = candidate.get('rule_context') or {}
    subclass = candidate.get('subclass_key') or rule.get('subclass_key') or ''
    ck = candidate.get('class_key') or ''
    name = (candidate.get('name') or '').lower()

    # Reject conventional phospholipids and glycerolipids
    if ck in ('PC', 'LPC', 'PE', 'LPE', 'PG', 'LPG', 'PI', 'LPI', 'PS', 'LPS', 'PA', 'LPA',
              'SM', 'LSM', 'Cer', 'HexCer', 'TG', 'DG', 'MG', 'CL', 'MLCL', 'DLCL'):
        return False
    if name.startswith(('pc ', 'pe ', 'ps ', 'pg ', 'pi ', 'pa ', 'sm ', 'cer ', 'tg ', 'dg ', 'mg ', 'cl ')):
        return False

    if ck in ('DAP', 'Phthalate', 'phthalates', 'BBP'):
        return True
    if 'phthalate' in name or 'phthalic' in name or 'bbp' in name:
        return True
    if subclass in ('dialkyl', 'dialkyl phthalates', 'monoalkyl', 'alkyl-aryl'):
        return True
    return False


def parse_dap_chains(name):
    """Parse alkyl chains from DAP names like 'Dioctyl phthalate', 'DAP 8:0/8:0', 'DAP(16:0)'."""
    if not name:
        return None
    name_low = name.lower()
    if 'dioctyl' in name_low or 'di-n-octyl' in name_low or 'dehp' in name_low:
        return ('8:0', '8:0')
    if 'dibutyl' in name_low or 'di-n-butyl' in name_low or 'dbp' in name_low:
        return ('4:0', '4:0')
    if 'diethyl' in name_low or 'dep' in name_low:
        return ('2:0', '2:0')
    if 'dimethyl' in name_low or 'dmp' in name_low:
        return ('1:0', '1:0')
    if 'diisodecyl' in name_low or 'didp' in name_low:
        return ('10:0', '10:0')
    if 'diisononyl' in name_low or 'dinp' in name_low:
        return ('9:0', '9:0')
    if 'benzyl butyl' in name_low or 'bbp' in name_low:
        return ('7:0_aromatic', '4:0')

    m = re.search(r'(\d+):(\d+)[_/](\d+):(\d+)', name)
    if m:
        return (f"{m.group(1)}:{m.group(2)}", f"{m.group(3)}:{m.group(4)}")
    m_sum = re.search(r'(?:DAP|Phthalate)\s*\(?(\d+):(\d+)', name, re.IGNORECASE)
    if m_sum:
        return (f"{m_sum.group(1)}:{m_sum.group(2)}",)
    return None


def evaluate_dap_review(profile):
    if not isinstance(profile, dict):
        raise ValueError('DAP review requires a saved candidate profile')
    if not profile.get('candidates'):
        return {
            'method_id': METHOD_ID,
            'method_version': METHOD_VERSION,
            'scope': profile.get('scope'),
            'status': 'no_saved_candidates',
            'candidates': [],
            'supported_structure_level': 'unresolved',
            'preferred_candidate_id': None,
            'engine_top_candidate_id': None,
            'decision': 'no_saved_candidates',
            'ranking_action': 'preserve',
            'original_ranking_preserved': True,
            'pairwise_comparisons': [],
            'new_confidence_score': None
        }

    graph = json.loads(Path(__file__).with_name('decision-tree.json').read_text(encoding='utf8'))
    candidates = profile['candidates']
    ids = [c['candidate_id'] for c in candidates]
    if len(ids) != len(set(ids)):
        raise ValueError('candidate IDs must be distinct')

    # Detect raw spectrum peaks for phthalate markers
    spectrum_peaks = profile.get('spectrum', {}).get('peaks', []) or profile.get('peaks', [])
    raw_149_found = False
    raw_167_found = False
    raw_189_found = False
    raw_91_found = False
    raw_165_found = False
    for p in spectrum_peaks:
        mz = p[0] if isinstance(p, (list, tuple)) else getattr(p, 'mz', None)
        if mz is not None:
            if abs(mz - PHTHALATE_ANHYDRIDE_MZ) <= 0.015:
                raw_149_found = True
            elif abs(mz - PHTHALATE_ACID_H_MZ) <= 0.015:
                raw_167_found = True
            elif abs(mz - PHTHALATE_ACID_NA_MZ) <= 0.015:
                raw_189_found = True
            elif abs(mz - PHTHALATE_BENZYL_MZ) <= 0.015:
                raw_91_found = True
            elif abs(mz - PHTHALATE_ANION_MZ) <= 0.015:
                raw_165_found = True

    interpretations = {cid: {} for cid in ids}
    for row in profile.get('evidence_rows', []):
        for item in row.get('interpretations', []):
            cid = item.get('candidate_id')
            if (cid in interpretations and item.get('identity_valid')
                    and item.get('applicability', {}).get('status') != 'not_applicable'):
                interpretations[cid].setdefault(row['evidence_id'], []).append(item)

    results = []
    dap_candidates_evaluated = []

    for c in candidates:
        cid = c['candidate_id']
        adduct = c.get('adduct') or '+H'
        branch = graph['adduct_branches'].get(adduct) or graph['adduct_branches'].get('+H')
        usable = interpretations[cid]

        matched_class_keys = set()
        matched_diag_keys = set()
        matched_chain_keys = set()
        class_refs = set()
        chain_refs = set()

        if branch:
            class_prods = branch.get('class_products', [])
            diag_prods = branch.get('diagnostic_products', [])
            chain_prods = branch.get('chain_products', [])

            for eid, items in usable.items():
                for item in items:
                    pk = item.get('product_key', '')
                    if any(_product_matches(pk, target) for target in class_prods):
                        matched_class_keys.add(pk)
                        class_refs.add(eid)
                    if any(_product_matches(pk, target) for target in diag_prods):
                        matched_diag_keys.add(pk)
                        class_refs.add(eid)
                    if any(_product_matches(pk, target) for target in chain_prods):
                        matched_chain_keys.add(pk)
                        chain_refs.add(eid)

        is_dap_candidate = _is_dap(c)
        if is_dap_candidate:
            if raw_149_found and 'C8H5O3' not in matched_diag_keys:
                matched_diag_keys.add('C8H5O3')
                class_refs.add('spectrum_peak_149.023')
            if raw_189_found and adduct == '+Na' and 'M+Na-(R1-H)-(R2-H)' not in matched_diag_keys:
                matched_diag_keys.add('M+Na-(R1-H)-(R2-H)')
                class_refs.add('spectrum_peak_189.016')
            if raw_165_found and adduct == '-H' and 'Phthalate-H' not in matched_diag_keys:
                matched_diag_keys.add('Phthalate-H')
                class_refs.add('spectrum_peak_165.019')
            if raw_91_found and ('benzyl' in (c.get('name') or '').lower() or 'bbp' in (c.get('name') or '').lower()):
                matched_chain_keys.add('C7H7')
                chain_refs.add('spectrum_peak_91.055')

        level = 'unresolved'
        if is_dap_candidate:
            if matched_diag_keys or matched_class_keys:
                if matched_chain_keys:
                    level = 'molecular_species'
                else:
                    level = 'class'
            elif matched_chain_keys:
                level = 'molecular_species'

        chains = parse_dap_chains(c.get('name'))
        sum_comp = chains[0] if (chains and len(chains) == 1) else (f"{chains[0]}_{chains[1]}" if chains else None)

        structure_levels = {
            'class': {
                'status': 'supported' if (matched_diag_keys or matched_class_keys) else 'unresolved',
                'evidence_ids': sorted(class_refs),
            },
            'sum_composition': {
                'status': 'supported' if (matched_diag_keys or matched_class_keys) else 'unresolved',
                'value': sum_comp,
                'evidence_ids': sorted(class_refs),
            },
            'unordered_chain_composition': {
                'status': 'supported' if matched_chain_keys else 'unresolved',
                'value': chains,
                'evidence_ids': sorted(chain_refs),
            }
        }

        cand_result = {
            'candidate_id': cid,
            'name': c.get('name'),
            'class_key': c.get('class_key'),
            'subclass_key': c.get('subclass_key'),
            'is_dap': is_dap_candidate,
            'method_coverage': 'covered' if is_dap_candidate else 'not_covered',
            'supported_level': level,
            'supported_structure_level': level,
            'structure_levels': structure_levels,
            'matched_class_products': sorted(matched_class_keys),
            'matched_diag_products': sorted(matched_diag_keys),
            'matched_chain_products': sorted(matched_chain_keys),
            'class_references': sorted(class_refs),
            'chain_references': sorted(chain_refs),
            'has_149_anhydride': any('C8H5O3' in k or '149' in str(k) for k in matched_diag_keys | matched_class_keys) or raw_149_found,
            'has_189_sodiated': any('189' in str(k) or 'Na' in str(k) for k in matched_diag_keys | matched_class_keys) or raw_189_found,
            'has_91_benzyl': any('C7H7' in k or '91' in str(k) for k in matched_chain_keys) or raw_91_found,
            'has_165_anion': any('Phthalate-H' in k or '165' in str(k) for k in matched_diag_keys | matched_class_keys) or raw_165_found,
            'final_score': c.get('final_score') or c.get('total_score') or 0.0,
        }
        results.append(cand_result)
        if is_dap_candidate:
            dap_candidates_evaluated.append(cand_result)

    engine_top_id = candidates[0]['candidate_id']
    engine_top_cand = next((r for r in results if r['candidate_id'] == engine_top_id), None)

    # Determine preference
    preferred_id = engine_top_id
    ranking_action = 'preserve'
    decision = 'retain_engine_top'
    contamination_alert = None
    inferred_plasticizer = None

    dap_with_diag = [d for d in dap_candidates_evaluated if d['has_149_anhydride'] or d['has_189_sodiated'] or d['has_165_anion']]
    dap_with_chains = [d for d in dap_candidates_evaluated if d['matched_chain_products']]

    if engine_top_cand and not engine_top_cand['is_dap']:
        if dap_with_diag or dap_with_chains:
            best_dap = dap_with_chains[0] if dap_with_chains else (dap_with_diag[0] if dap_with_diag else dap_candidates_evaluated[0])
            preferred_id = best_dap['candidate_id']
            ranking_action = 'promote_dap'
            decision = 'promote_dap_over_competitor'
        elif raw_149_found or raw_189_found or raw_91_found or raw_165_found:
            contamination_alert = 'suspected_phthalate_plasticizer_interference'
            decision = 'flag_suspected_plasticizer_contamination'
            if raw_189_found:
                inferred_plasticizer = 'Dioctyl phthalate + Na (sodiated plasticizer contaminant)'
            elif raw_91_found:
                inferred_plasticizer = 'Benzyl butyl phthalate (BBP plasticizer contaminant)'
            else:
                inferred_plasticizer = 'Dialkyl phthalate (DAP plasticizer contaminant)'
    elif engine_top_cand and engine_top_cand['is_dap']:
        if not engine_top_cand['matched_chain_products'] and dap_with_chains:
            best_dap = dap_with_chains[0]
            if best_dap['candidate_id'] != engine_top_id:
                preferred_id = best_dap['candidate_id']
                ranking_action = 'rerank_chain_supported_dap'
                decision = 'rerank_dap_by_chain_evidence'
        else:
            ranking_action = 'preserve'
            decision = 'preserve_top_dap'

    preferred_cand = next((r for r in results if r['candidate_id'] == preferred_id), None)
    supported_level = preferred_cand['supported_level'] if preferred_cand else 'unresolved'

    pairwise = []
    for r in results:
        if r['candidate_id'] != preferred_id:
            pairwise.append({
                'preferred_candidate_id': preferred_id,
                'competitor_candidate_id': r['candidate_id'],
                'dap_core_distinction': bool(preferred_cand and (preferred_cand['has_149_anhydride'] or preferred_cand['has_189_sodiated'] or preferred_cand['has_165_anion'])),
                'preferred_supported_level': supported_level,
                'competitor_is_dap': r['is_dap'],
            })

    return {
        'method_id': METHOD_ID,
        'method_version': METHOD_VERSION,
        'scope': profile.get('scope'),
        'status': 'evaluated',
        'supported_structure_level': supported_level,
        'preferred_candidate_id': preferred_id,
        'recommended_top_candidate_id': preferred_id,
        'preferred_candidate': preferred_cand,
        'engine_top_candidate_id': engine_top_id,
        'decision': decision,
        'ranking_action': ranking_action,
        'original_ranking_preserved': (preferred_id == engine_top_id),
        'candidates': results,
        'candidate_results': results,
        'contamination_alert': contamination_alert,
        'inferred_plasticizer': inferred_plasticizer,
        'pairwise_comparisons': pairwise,
        'new_confidence_score': (preferred_cand['final_score'] + 10.0) if preferred_cand and preferred_id != engine_top_id else None
    }
