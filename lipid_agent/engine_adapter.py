"""Stable API over the existing LipidExplorer scientific engine."""
from argparse import Namespace
from pathlib import Path
from threading import RLock
import json
from LipidExplorer.loader import load_database_condition
from LipidExplorer.precursor_candidate import build_rule_mz_ranges, prewarm_smiles_cache
from LipidExplorer.prediction import identify_record
from LipidExplorer.model import DatabaseCondition
from LipidExplorer.rule_selection import build_catalog, resolve_selection, classify_candidate
from .provenance import digest_json
from .schemas import SpectrumRecord, IdentificationConfig
from .provenance import sha256_file, engine_manifest
from .errors import AgentError

_SCIENTIFIC_LOCK=RLock()

class LipidExplorerEngine:
    def __init__(self, library_path):
        self.library_path=Path(library_path).resolve()
        if not self.library_path.exists(): raise AgentError('LIBRARY_NOT_FOUND',str(self.library_path))
        try:
            self.db=load_database_condition(str(self.library_path))
            self.catalog=build_catalog(self.db,self.library_path)
            self._active_key=None
            self._active_db=None
            self.mz_ranges={}
        except Exception as exc: raise AgentError('LIBRARY_INVALID',str(exc))
    def validate(self):
        import LipidExplorer
        return {'library':str(self.library_path),'sha256':sha256_file(self.library_path), 'rule_count':len(self.db.lipid_ion_conditions), 'adduct_count':len(self.db.adduct_ions), 'product_ion_count':sum(len(r.product_ions) for r in self.db.lipid_ion_conditions), 'engine':engine_manifest(Path(LipidExplorer.__file__).parent)}
    def identify(self, record:SpectrumRecord, config:IdentificationConfig):
        # Rule and adduct indices in the underlying engine are process-local.
        with _SCIENTIFIC_LOCK:
            return self._identify(record,config)
    def _identify(self, record:SpectrumRecord, config:IdentificationConfig):
        selection=config.rule_selection.model_dump() if config.rule_selection else None
        policy=resolve_selection(self.catalog,selection,polarity=config.polarity or record.polarity,
            adduct=config.adduct or record.adduct,charge=record.charge,include_labeled=config.include_labeled)
        key=digest_json({'selection':selection,'rules':policy['rules'] if policy else None})
        if key!=self._active_key:
            db=DatabaseCondition(self.db.adduct_ions,self.db.substituent_groups,self.db.lipid_ion_conditions)
            if policy:
                db.search_policy=policy
                db.rule_index_by_identity={id(r):i for i,r in enumerate(db.lipid_ion_conditions)}
                db.enabled_rule_indices=frozenset(policy['rules'])
            self._active_db=db;self._active_key=key
        import LipidExplorer.precursor_candidate as candidates
        if candidates._RULE_CACHE_DATABASE is not self._active_db:
            prewarm_smiles_cache(self._active_db)
            self.mz_ranges=build_rule_mz_ranges(self._active_db,gate_ppm=15.0,fixed_slop_da=1.0)
        payload={'record_id':record.record_id,'precursor_mz':record.precursor_mz,'polarity':record.polarity,'charge':record.charge,'adduct':record.adduct,'ms2':[p.model_dump() for p in record.ms2], 'source_file':record.source_file,'rt':record.rt,'area':record.area,'parameters':config.model_dump()}
        search_ppm=config.precursor_search_tol_ppm if config.precursor_search_tol_ppm is not None else config.precursor_tol_ppm
        args=Namespace(input='-',predict_library=str(self.library_path),library=str(self.library_path),class_key=None,chain_mode='auto',format='json',output='-',debug=True,include_labeled=config.include_labeled,n_workers=1,precursor_wide_tol_ppm=search_ppm,polarity=config.polarity,ignore_input_polarity=False,precursor_tol_ppm=config.precursor_tol_ppm,product_tol_ppm=config.product_tol_ppm,product_threshold=config.product_threshold,top_n=config.top_n,precursor_sigma_ppm=None,max_per_class=5,max_per_class_subclass_adduct=3,adduct_gap_threshold=.15,adduct_min_ion_diff=3,adduct_penalty=.92,evidence_dir=None,evidence_file=None,payload=payload)
        try:
            result=identify_record(payload,args,self._active_db,self.mz_ranges)
            for row in result.get('results',[]):
                row.update(classify_candidate(row,row.get('details') or {},self.catalog))
            if result.get('results') and getattr(config, 'enable_arbitration', True):
                try:
                    from .analysis.universal_arbitrator import arbitrate_open_candidate_list
                    raw_peaks = []
                    for p in (record.ms2 or []):
                        if hasattr(p, 'mz'):
                            raw_peaks.append([float(p.mz), float(p.intensity)])
                        elif isinstance(p, dict):
                            raw_peaks.append([float(p.get('mz', 0.0)), float(p.get('intensity', 0.0))])
                        elif isinstance(p, (list, tuple)):
                            raw_peaks.append([float(p[0]), float(p[1])])
                    spec_dict = {
                        'precursor_mz': float(record.precursor_mz or 0.0),
                        'polarity': record.polarity,
                        'charge': record.charge,
                        'adduct': record.adduct,
                        'peaks': raw_peaks
                    }
                    reranked_results, dossiers = arbitrate_open_candidate_list(result['results'], spec_dict)
                    result['results'] = reranked_results
                    result['arbitration_dossiers'] = dossiers
                except Exception as arb_err:
                    import logging
                    logging.getLogger(__name__).warning('Arbitration failed, falling back: %s', arb_err)
            if policy:
                result['search_method']={'selection':policy['selection'],'selection_sha256':policy['selection_sha256'],
                    'summary':policy['summary']}
            return result
        except (KeyError,ValueError,TypeError) as exc: raise AgentError('INVALID_MS2',str(exc))
        except Exception as exc: raise AgentError('ENGINE_FAILED',str(exc),True)
    def compare(self, result, candidate_ids):
        candidates=[r for r in result.get('results',[]) if r.get('candidate_id') in candidate_ids or r.get('class_keyID') in candidate_ids or r.get('name') in candidate_ids]
        if not candidates: return {'decision':{'winner':None,'ambiguity':True},'candidates':[]}
        if result.get('pc_audit',{}).get('application') == 'shadow':
            candidates.sort(key=lambda x:x.get('rank',10**9))
            return {'candidates':candidates,'decision':{'winner':candidates[0].get('candidate_id'),
                    'ambiguity':len(candidates)>1,'basis':'legacy_arbitrator_display_order',
                    'pc_audit_proposal_is_active':False}}
        if result.get('pc_audit'):
            candidates.sort(key=lambda x:x.get('audit_rank',x.get('rank',10**9)))
            preferred = result['pc_audit'].get('unique_preferred_candidate_id')
            return {'candidates':candidates,'decision':{'winner':preferred if preferred in {c.get('candidate_id') for c in candidates} else None,
                    'ambiguity': preferred not in {c.get('candidate_id') for c in candidates}, 'basis':'pc_evidence_partial_order'}}
        candidates.sort(key=lambda x:float(x.get('final_score',x.get('score',0)) or 0),reverse=True)
        vals=[float(x.get('final_score',x.get('score',0)) or 0) for x in candidates]; margin=vals[0]-vals[1] if len(vals)>1 else vals[0]
        return {'candidates':candidates,'decision':{'winner':candidates[0].get('candidate_id') or candidates[0].get('class_keyID'),'margin':margin,'ambiguity':margin<.05}}
