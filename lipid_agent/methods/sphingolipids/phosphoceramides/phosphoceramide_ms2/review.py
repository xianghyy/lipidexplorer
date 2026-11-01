"""Executable Phosphoceramides (CerPE, CerP, IPC, CerPG, MIPC, MIP2C) decision graph over identity-verified physical evidence."""
from __future__ import annotations

from pathlib import Path
import json
import re

METHOD_ID = 'phosphoceramide_ms2'
METHOD_VERSION = '1.0.0'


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


def _is_phosphoceramide(candidate):
    rule = candidate.get('rule_context') or {}
    subclass = (candidate.get('subclass_key') or rule.get('subclass_key') or '').lower()
    ck = candidate.get('class_key') or ''
    name = (candidate.get('name') or '').lower()

    # Competitors to exclude if pure
    if ck in ('Cer', 'SM', 'HexCer', 'Hex2Cer', 'Hex3Cer', 'SPB', 'SPBP', 'WE', 'NAE', 'PC', 'PE', 'TG', 'DG', 'MG', 'LPC', 'LPE'):
        if not any(k in name for k in ('cerpe', 'cerp', 'ipc', 'cerpg', 'mipc', 'mip2c', 'pe-cer', 'pi-cer')):
            return False

    if ck in ('CerPE', 'CerP', 'IPC', 'CerPG', 'MIPC', 'MIP2C', 'PE-Cer', 'PI-Cer'):
        return True

    if any(k in name for k in ('cerpe', 'cerp', 'ipc', 'cerpg', 'mipc', 'mip2c', 'pe-cer', 'pi-cer')):
        return True

    return any(k in subclass for k in (
        'ceramide phosphoethanolamines',
        'ceramide 1-phosphate',
        'dihydroceramide 1-phosphates',
        'ceramide phosphoinositol',
        'ceramide phosphoglycerol',
        'mipc',
        'mip2c',
        'pe-cer',
        'pi-cer'
    ))


def parse_phosphoceramide_comp(name):
    if not name: return None
    s = str(name).split('|')[0].lower()
    m_chains = re.findall(r'[dt]?(\d+)[:_](\d+)', s)
    if not m_chains:
        m_chains = re.findall(r'(\d+)[:_](\d+)', str(name))
    if not m_chains: return None
    total_c = sum(int(c) for c, db in m_chains)
    total_db = sum(int(db) for c, db in m_chains)
    return f"{total_c}:{total_db}"


def get_formula_lipid_carbons(formula):
    if not formula: return None
    m = re.search(r'C(\d+)', formula)
    if m:
        return int(m.group(1))
    return None


def estimate_phosphoceramide_mz(ck, name, adduct='-H'):
    if not name: return None
    comp_str = parse_phosphoceramide_comp(name)
    if not comp_str or ':' not in comp_str: return None
    c_cer, db = [int(x) for x in comp_str.split(':')]
    m_o = re.search(r'([2-4])o', name.lower())
    num_o = int(m_o.group(1)) if m_o else 2
    ck_l = (ck or '').lower()
    if 'pe' in ck_l:
        c, h, n, o, p = c_cer + 2, 2*c_cer - 2*db + 1 + 6, 2, num_o + 3, 1
    elif 'pi' in ck_l or 'ipc' in ck_l:
        c, h, n, o, p = c_cer + 6, 2*c_cer - 2*db + 1 + 10, 1, num_o + 8, 1
    elif 'cerp' in ck_l:
        c, h, n, o, p = c_cer, 2*c_cer - 2*db + 1 + 2, 1, num_o + 3, 1
    elif 'cerpg' in ck_l:
        c, h, n, o, p = c_cer + 3, 2*c_cer - 2*db + 1 + 7, 1, num_o + 5, 1
    else:
        return None
    mass = c*12.0 + h*1.007825032 + n*14.003074 + o*15.9949146 + p*30.973761998
    if adduct == '-H': return mass - 1.007825032
    if adduct == '+H': return mass + 1.007825032
    if adduct == '+Na': return mass + 22.989769
    if adduct == '+NH4': return mass + 18.033826
    return mass



def evaluate_phosphoceramide_review(profile):
    if not isinstance(profile, dict):
        raise ValueError('Phosphoceramide review requires a saved candidate profile')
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
    phos_candidates_evaluated = []
    scope = profile.get('scope') or {}
    precursor_mz = scope.get('precursor_mz') or (profile.get('spectrum') or {}).get('precursor_mz') or (profile.get('input') or {}).get('precursor_mz')

    for c in candidates:
        cid = c['candidate_id']
        adduct = c.get('adduct', '+H')
        if adduct not in graph['adduct_branches']:
            # Normalize adduct
            if '-H' in adduct or '[M-H]' in adduct: adduct = '-H'
            elif '+Na' in adduct or '[M+Na]' in adduct: adduct = '+Na'
            elif '+NH4' in adduct or '[M+NH4]' in adduct: adduct = '+NH4'
            elif '+HCOO' in adduct or '[M+HCOO]' in adduct: adduct = '+HCOO'
            elif '+CH3COO' in adduct or '[M+CH3COO]' in adduct: adduct = '+CH3COO'
            else: adduct = '+H'

        branch = graph['adduct_branches'].get(adduct) or graph['adduct_branches']['+H']
        usable = interpretations[cid]
        class_refs, matched_class_keys = set(), set()
        matched_diag_keys = set()
        matched_lcb_keys = set()
        matched_chain_keys = set()

        diag_aliases = branch.get('adduct_diagnostic_products', [])
        lcb_aliases = branch.get('lcb_diagnostic_products', [])
        chain_aliases = branch.get('chain_diagnostic_products', [])

        for eid, aliases in usable.items():
            for item in aliases:
                key = item.get('product_key')
                if any(_product_matches(key, alias) for alias in branch['class_products']) and item.get('semantic', {}).get('semantic_status') != 'unresolved':
                    class_refs.add(eid)
                    matched_class_keys.update(alias for alias in branch['class_products'] if _product_matches(key, alias))
                if any(_product_matches(key, alias) for alias in diag_aliases) and item.get('semantic', {}).get('semantic_status') != 'unresolved':
                    matched_diag_keys.update(alias for alias in diag_aliases if _product_matches(key, alias))
                if any(_product_matches(key, alias) for alias in lcb_aliases) and item.get('semantic', {}).get('semantic_status') != 'unresolved':
                    matched_lcb_keys.update(alias for alias in lcb_aliases if _product_matches(key, alias))
                if any(_product_matches(key, alias) for alias in chain_aliases) and item.get('semantic', {}).get('semantic_status') != 'unresolved':
                    matched_chain_keys.update(alias for alias in chain_aliases if _product_matches(key, alias))

        is_phos = _is_phosphoceramide(c)
        comp = parse_phosphoceramide_comp(c.get('name'))
        has_headgroup = bool(matched_diag_keys) or (bool(matched_class_keys) and is_phos)
        has_lcb = bool(matched_lcb_keys)
        has_chain = bool(matched_chain_keys)

        # Structure level assignment
        if has_headgroup and (has_lcb or has_chain):
            supported_level = 'molecular_species'
        elif has_headgroup or has_lcb or (is_phos and len(matched_class_keys) > 0):
            supported_level = 'sum_composition'
        elif is_phos:
            supported_level = 'class'
        else:
            supported_level = 'unresolved'

        score = float(c.get('final_score') or c.get('total_score') or 0.0)
        prec_bonus = 0.0
        if precursor_mz and is_phos:
            est_mz = estimate_phosphoceramide_mz(c.get('class_key'), c.get('name'), adduct)
            if est_mz:
                err_ppm = abs(est_mz - precursor_mz) / precursor_mz * 1e6
                if err_ppm < 15.0:
                    prec_bonus = 25.0
                elif err_ppm < 50.0:
                    prec_bonus = 10.0
                elif err_ppm > 500.0:
                    prec_bonus = -50.0

        # Physics bonus
        physics_score = score + (15.0 if has_headgroup else 0.0) + (10.0 if has_lcb else 0.0) + (10.0 if has_chain else 0.0) + prec_bonus

        record = {
            'candidate_id': cid,
            'is_phosphoceramide': is_phos,
            'comp': comp,
            'supported_level': supported_level,
            'has_headgroup': has_headgroup,
            'has_lcb': has_lcb,
            'has_chain': has_chain,
            'class_refs': list(class_refs),
            'matched_diag_keys': list(matched_diag_keys),
            'matched_lcb_keys': list(matched_lcb_keys),
            'matched_chain_keys': list(matched_chain_keys),
            'physics_score': physics_score,
            'original_score': score,
            'precursor_status': (c.get('precursor_agreement') or {}).get('status', 'consistent'),
            'candidate_record': c
        }
        results.append(record)
        if is_phos:
            phos_candidates_evaluated.append(record)

    engine_top = results[0]
    preferred = engine_top
    ranking_action = 'preserve'
    decision = 'confirmed_top_candidate'

    # Group A: If engine top is already a valid phosphoceramide with valid precursor and good support, preserve!
    # If engine top has massive precursor mismatch or inferior physics score, evaluate competitors
    if engine_top['is_phosphoceramide'] and engine_top['precursor_status'] == 'consistent' and engine_top['physics_score'] > 0:
        preferred = engine_top
        ranking_action = 'preserve'
        decision = 'confirmed_top_candidate'
    else:
        # Group B: If engine top is not phosphoceramide or unsupported, check if a strong phosphoceramide exists
        if phos_candidates_evaluated:
            # Sort phosphoceramides by (supported_level rank, physics_score)
            level_rank = {'molecular_species': 3, 'sum_composition': 2, 'class': 1, 'unresolved': 0}
            sorted_phos = sorted(
                phos_candidates_evaluated,
                key=lambda x: (
                    level_rank.get(x['supported_level'], 0),
                    x['has_headgroup'],
                    x['has_lcb'] or x['has_chain'],
                    x['physics_score']
                ),
                reverse=True
            )
            best_phos = sorted_phos[0]
            if (not engine_top['is_phosphoceramide']) or (best_phos['physics_score'] > engine_top['physics_score'] and best_phos['has_headgroup']):
                preferred = best_phos
                ranking_action = 'promote_phosphoceramide'
                decision = 'promoted_verified_phosphoceramide'

    return {
        'method_id': METHOD_ID,
        'method_version': METHOD_VERSION,
        'scope': profile.get('scope'),
        'status': 'evaluated',
        'decision': decision,
        'ranking_action': ranking_action,
        'original_ranking_preserved': (preferred['candidate_id'] == engine_top['candidate_id']),
        'preferred_candidate_id': preferred['candidate_id'],
        'engine_top_candidate_id': engine_top['candidate_id'],
        'supported_structure_level': preferred['supported_level'],
        'new_confidence_score': preferred['physics_score'],
        'candidates': [
            {
                'candidate_id': r['candidate_id'],
                'method_coverage': 'covered' if r['is_phosphoceramide'] else 'not_covered',
                'supported_structure_level': r['supported_level'],
                'class_key': r['candidate_record'].get('class_key'),
                'subclass_key': r['candidate_record'].get('subclass_key'),
                'structure_levels': {
                    'unordered_chain_composition': {
                        'status': 'supported' if r['supported_level'] == 'molecular_species' else 'unsupported'
                    },
                    'sum_composition': {
                        'status': 'supported' if r['supported_level'] in ('molecular_species', 'sum_composition') else 'unsupported'
                    }
                }
            } for r in results
        ],
        'details': {
            'has_headgroup_evidence': preferred['has_headgroup'],
            'has_lcb_evidence': preferred['has_lcb'],
            'has_chain_evidence': preferred['has_chain'],
            'matched_diag_keys': preferred['matched_diag_keys'],
            'matched_lcb_keys': preferred['matched_lcb_keys'],
            'matched_chain_keys': preferred['matched_chain_keys'],
        }
    }
