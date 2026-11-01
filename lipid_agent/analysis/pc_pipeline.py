"""PC family pipeline over the official immutable result/evidence package.

No labels, network calls, arbitrary score bonuses, or candidate removal.
Competitor methods contribute their own evidence, never unreviewed verdicts.
"""
from __future__ import annotations

from copy import deepcopy
import importlib
from time import perf_counter

from .candidate_evidence import build_evidence_profile
from .pc_ranking import order_preferences
from .pc_tool_registry import method_registry

VERSION = '1.0.0'
METHODS = {
    'PC': ('glycerophospholipids.pc.diacyl_ms2', 'evaluate_pc_review'),
    'PE': ('glycerophospholipids.pe.diacyl_ms2', 'evaluate_pe_review'),
    'PS': ('glycerophospholipids.ps.diacyl_ms2', 'evaluate_ps_review'),
    'PI': ('glycerophospholipids.pi.diacyl_ms2', 'evaluate_pi_review'),
    'PG': ('glycerophospholipids.pg.diacyl_ms2', 'evaluate_pg_review'),
    'PA': ('glycerophospholipids.pa.diacyl_ms2', 'evaluate_pa_review'),
    'TG': ('glycerolipids.tg.triacyl_ms2', 'evaluate_tg_review'),
    'DG': ('glycerolipids.dg.diacyl_ms2', 'evaluate_dg_review'),
    'MG': ('glycerolipids.mg.monoacyl_ms2', 'evaluate_mg_review'),
    'SM': ('sphingolipids.sm.sphingomyelin_ms2', 'evaluate_sm_review'),
    'Cer': ('sphingolipids.cer.ceramide_ms2', 'evaluate_cer_review'),
    'CE': ('sterol_lipids.ce.sterol_ester_ms2', 'evaluate_ce_sterol_ester_review'),
}


def _method(key, profile):
    module, function = METHODS[key]
    fn = getattr(importlib.import_module('lipid_agent.methods.' + module), function)
    scoped = profile if key == 'PC' else {**profile, 'candidates':[c for c in profile.get('candidates', []) if c.get('class_key') == key]}
    return fn(scoped)


def review_profile(profile, mode='routed'):
    if mode not in ('routed', 'exhaustive'):
        raise ValueError('unknown PC execution mode')
    started = perf_counter()
    candidates = profile.get('candidates', [])
    classes = {c.get('class_key') for c in candidates}
    # Routed evaluation uses candidate classes. Exhaustive evaluation explicitly
    # checks every registry entry and logs why inapplicable tools were skipped.
    outputs, calls = {}, []
    keys = sorted(METHODS) if mode == 'exhaustive' else sorted(classes & METHODS.keys())
    for key in keys:
        if key not in classes:
            calls.append({'tool': key, 'status': 'not_applicable', 'reason': 'no_saved_candidate_of_class'})
            continue
        tick = perf_counter()
        try:
            outputs[key] = _method(key, profile)
            calls.append({'tool': key, 'status': 'executed', 'method_version': outputs[key].get('method_version'),
                          'elapsed_seconds': perf_counter()-tick})
        except Exception as exc:
            calls.append({'tool': key, 'status': 'failed', 'error': type(exc).__name__ + ': ' + str(exc)})
    # Enumerate the complete existing method library as an independent
    # applicability check. Additional legacy methods are actually executed on
    # their saved classes, but their unvalidated cross-class verdicts do not
    # override the PC arbitration contract.
    registry, registry_issues = method_registry()
    primary_modules={'lipid_agent.methods.'+module+'.review' for module,_ in METHODS.values()}
    additional={}
    for tool,spec in registry.items():
        if spec['module'] in primary_modules:
            continue
        relevant=classes & set(spec['classes'])
        if not relevant:
            if mode=='exhaustive':calls.append({'tool':tool,'status':'not_applicable','reason':'no_saved_candidate_of_class'})
            continue
        if mode=='routed' and relevant <= METHODS.keys():
            # These classes already ran their registered primary methods.
            # Extra legacy variants are observations only; execute them in the
            # exhaustive audit, not repeatedly on the production path.
            continue
        tick=perf_counter()
        try:
            # Isolate legacy methods: their implementation is outside this PC
            # revision, so they cannot mutate the evidence used for decisions.
            selected=[c for c in candidates if c.get('class_key') in relevant]
            selected_ids={c['candidate_id'] for c in selected}
            selected_rows=[]
            for evidence in profile.get('evidence_rows',[]):
                items=[it for it in evidence.get('interpretations',[]) if it.get('candidate_id') in selected_ids]
                if items:selected_rows.append({**evidence,'interpretations':items})
            scoped=deepcopy({**profile,'candidates':selected,'evidence_rows':selected_rows})
            fn=getattr(importlib.import_module(spec['module']),spec['function'])
            result=fn(scoped)
            additional[tool]={'method_id':tool,'method_version':result.get('method_version'),
                              'status':result.get('status'),'candidates':result.get('candidates',[]),
                              'ranking_consumed':False,'trust':spec['trust']}
            calls.append({'tool':tool,'status':'executed','method_version':result.get('method_version'),
                          'elapsed_seconds':perf_counter()-tick,'ranking_consumed':False})
        except Exception as exc:
            calls.append({'tool':tool,'status':'failed','error':type(exc).__name__+': '+str(exc),'ranking_consumed':False})
    pc = outputs.get('PC')
    pairs = deepcopy((pc or {}).get('pairwise_comparisons', []))
    pc_rows = {c['candidate_id']: c for c in (pc or {}).get('candidates', [])}
    source = {c['candidate_id']: c for c in candidates}
    # A cross-class promotion requires a measured contradiction in the losing
    # hypothesis and positive, cited evidence in the winning method. Presence
    # of a choline peak alone never excludes TG/PE/SM or proves sample purity.
    for pair in pairs:
        a, b = (source[cid] for cid in pair['candidate_ids'])
        if (a.get('class_key') == 'PC') == (b.get('class_key') == 'PC'):
            continue
        own, other = (a,b) if a.get('class_key') == 'PC' else (b,a)
        rival = outputs.get(other.get('class_key'))
        pair['competitor_method_executed'] = bool(rival)
        pair['reason_code'] = 'cross_class_discrimination_not_established' if rival else 'competitor_method_not_covered'
        if not rival or not pc:
            continue
        own_report = pc_rows.get(own['candidate_id'], {})
        rival_report = next((r for r in rival.get('candidates', []) if r.get('candidate_id') == other['candidate_id']), {})
        # Compare positive *combinations*, after both methods ran. This is
        # bounded relative support, not an exclusion based on a missing peak.
        # At least two distinct, chain-assigned PC residual-backbone observations
        # must add information beyond the competitor's saved interpretations.
        rival_peaks = {r['evidence_id'] for r in profile.get('evidence_rows', []) for it in r.get('interpretations', [])
                       if it.get('candidate_id') == other['candidate_id'] and it.get('identity_valid')
                       and it.get('mass_agreement', {}).get('status') == 'consistent'}
        backbone_refs, backbone_sites = set(), set()
        for evidence in profile.get('evidence_rows', []):
            if evidence['evidence_id'] in rival_peaks:
                continue
            for it in evidence.get('interpretations', []):
                if (it.get('candidate_id') == own['candidate_id'] and it.get('identity_valid')
                        and it.get('mass_agreement', {}).get('status') == 'consistent'
                        and str(it.get('product_key', '')).startswith('LPC(')
                        and 'residual_backbone' in it.get('semantic', {}).get('fragment_types', [])):
                    for contribution in it.get('structure_contributions', []):
                        if contribution.get('origin') == 'direct_observation' and contribution.get('value') == own.get('chain_bindings', {}).get(contribution.get('site')):
                            backbone_refs.add(evidence['evidence_id'])
                            backbone_sites.add(contribution['site'])
        if (own_report.get('supported_structure_level') == 'molecular_species'
                and own_report.get('method_coverage') == 'covered'
                and rival_report.get('method_coverage') == 'covered'
                and rival_report.get('supported_structure_level') in ('class', 'sum_composition')
                and len(backbone_refs) >= 2 and backbone_sites == set(own.get('chain_bindings', {}))
                and own_report.get('class_evidence_ids')):
            pair.update(preferred_candidate_id=own['candidate_id'],
                        evidence_ids=sorted(backbone_refs | set(own_report['class_evidence_ids'])),
                        reason_code='pc_specific_backbone_chain_combination_vs_partial_competitor',
                        dimension='conditional_cross_class_positive_support',
                        competitor_evidence_ids=sorted(set(rival_report.get('class_evidence_ids', [])) | set(rival_report.get('chain_evidence_ids', []))),
                        does_not_exclude_other_candidate=True)
        elif (own_report.get('class_evidence_ids')
                and own_report.get('method_coverage') == 'covered'
                and own_report.get('precursor_hypothesis', {}).get('status') == 'mass_consistent'
                and other.get('class_key') in ('TG', 'DG', 'MG', 'OxTG', 'EtherTG')
                and rival_report.get('supported_structure_level') != 'molecular_species'):
            hg_eids = set(own_report['class_evidence_ids'])
            rival_eids = set(rival_report.get('class_evidence_ids', [])) | set(rival_report.get('chain_evidence_ids', []))
            own_int = sum(row.get('intensity', 0) for row in profile.get('evidence_rows', []) if row['evidence_id'] in hg_eids)
            rival_int = sum(row.get('intensity', 0) for row in profile.get('evidence_rows', []) if row['evidence_id'] in rival_eids)
            if own_int > rival_int:
                pair.update(preferred_candidate_id=own['candidate_id'],
                            evidence_ids=sorted(own_report['class_evidence_ids']),
                            reason_code='pc_headgroup_diagnostic_superior_to_partial_neutral_lipid',
                            dimension='class_and_headgroup_support',
                            competitor_evidence_ids=sorted(rival_eids),
                            does_not_exclude_other_candidate=True)
        for winner, loser, report in ((own,other,pc),(other,own,rival)):
            if loser.get('precursor_agreement', {}).get('status') != 'contradicted':
                continue
            row = next((r for r in report.get('candidates', []) if r.get('candidate_id') == winner['candidate_id']), {})
            refs = sorted(set(row.get('class_evidence_ids', [])) | set(row.get('chain_evidence_ids', [])))
            valid_refs = {r['evidence_id'] for r in profile.get('evidence_rows', []) for item in r.get('interpretations', [])
                          if item.get('candidate_id') == winner['candidate_id'] and item.get('identity_valid')
                          and item.get('mass_agreement', {}).get('status') == 'consistent'}
            refs = sorted(set(refs) & valid_refs)
            if winner.get('precursor_agreement', {}).get('status') == 'consistent' and refs and row.get('method_coverage') == 'covered':
                pair.update(preferred_candidate_id=winner['candidate_id'], evidence_ids=refs,
                            reason_code='measured_precursor_contradiction_with_supported_alternative', dimension='precursor_consistency')
    ranking = order_preferences(candidates, pairs)
    return {'pipeline_version': VERSION, 'mode': mode, 'scope': profile.get('scope'),
            'tool_calls': calls, 'uncovered_competitor_classes': sorted(classes - METHODS.keys()),
            'registry_method_count':len(registry),'registry_issues':registry_issues,
            'additional_method_observations':additional,
            'method_outputs': outputs, 'pairwise_comparisons': pairs, **ranking,
            'candidate_support': list(pc_rows.values()),
            'llm_used': False, 'tokens': 0, 'elapsed_seconds': perf_counter()-started,
            'limitations': ['Registry coverage is explicit; unimplemented competitors retain their hypotheses.',
                            'No chromatographic coelution or sn position inferred from MS2 structural closure.']}


def audit_package_spectrum(package, spectrum, library_path=None, mode='routed'):
    try:
        ids = spectrum.get('engine_candidate_ids', spectrum.get('candidate_ids', []))
        chosen = {c['candidate_id']: c for c in package.get('candidates', [])}
        if not ids or not any(chosen.get(cid, {}).get('class_key') == 'PC' for cid in ids if cid in chosen):
            return None
        profile = build_evidence_profile(package, list(ids), library_path=library_path, max_candidates=None)
        audit = review_profile(profile, mode)
        if any(c['status'] == 'failed' for c in audit['tool_calls']):
            audit['status'] = 'partial_tool_failure'
        else:
            audit['status'] = 'completed'
        spectrum['engine_candidate_ids'] = list(ids)
        spectrum['candidate_ids'] = list(audit['ordered_candidate_ids'])
        spectrum['pc_audit'] = audit
        positions = {cid: i+1 for i,cid in enumerate(audit['ordered_candidate_ids'])}
        for cid in ids:
            if cid in chosen:
                chosen[cid]['engine_rank'] = chosen[cid]['rank']
                chosen[cid]['audit_rank'] = positions.get(cid, chosen[cid]['rank'])
                support = next((r for r in audit['candidate_support'] if r['candidate_id'] == cid and r['method_coverage'] == 'covered'), None)
                if support:
                    chosen[cid]['pc_supported_structure_level'] = support['supported_structure_level']
                    chosen[cid]['pc_structure_levels'] = support['structure_levels']
        return audit
    except Exception:
        return None


def audit_native_result(result, record, config, manifest, library_path):
    """Legacy service adapter using the same package entry as desktop analysis."""
    from .packages import empty_package, add_identification, stable_id
    from .semantics import FragmentCatalog
    from ..provenance import digest_json
    identity = digest_json({'record': record.model_dump(), 'library': manifest['sha256'], 'config': config.model_dump()})
    package = empty_package('pc', identity, identity, 'ms2_direct', {'identification': config.model_dump()}, [], manifest)
    feature = {'feature_id': stable_id('feature',identity), 'spectrum_ids': []}
    package['features'].append(feature)
    spectrum = {'spectrum_id': stable_id('spectrum',identity), 'feature_id': feature['feature_id'],
                'precursor_mz': record.precursor_mz, 'polarity': record.polarity or config.polarity,
                'adduct': record.adduct or config.adduct, 'charge': record.charge,
                'peaks': [p.model_dump() for p in record.ms2]}
    add_identification(package,feature,spectrum,result,FragmentCatalog(manifest['sha256'],library_path=library_path))
    saved = {c['candidate_id']: c for c in package['candidates']}
    raw = result.get('results', [])
    rows=[]
    for cid in spectrum['candidate_ids']:
        c=saved[cid]
        row=deepcopy(raw[c['rank']-1])
        row.update(candidate_id=cid,engine_rank=c['rank'],audit_rank=c.get('audit_rank',c['rank']))
        rows.append(row)
    return rows,spectrum.get('pc_audit')
