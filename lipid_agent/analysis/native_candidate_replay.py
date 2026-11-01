"""Recover evidence by native calculation for explicitly named saved candidates.

Historical matches are never relabelled as verified. A unique current XML rule
and exact substituent members must resolve first. Unresolved rows are retained
without usable evidence. This is a fixed-pool replay, not candidate discovery.
"""
from __future__ import annotations

from copy import deepcopy
from functools import lru_cache
from dataclasses import asdict
from pathlib import Path
import re


class NativeCandidateReplay:
    def __init__(self, library_path, sha):
        from ..methods.glycerophospholipids.pc.diacyl_ms2.native_checks import database
        from .rule_semantics import load_rule_metadata
        self.path=str(Path(library_path).resolve()); self.sha=sha
        self.db=database(self.path,sha)
        self.metadata=load_rule_metadata(self.path,sha)
        self.rule_keys={}
        self.members={k:{s.sub_key:s for s in g.substituents} for k,g in self.db.substituent_groups.items()}
        for i,r in enumerate(self.db.lipid_ion_conditions):
            self.rule_keys.setdefault((r.class_key,r.subclass_key),[]).append(i)

    @lru_cache(maxsize=32768)
    def resolve(self, class_key, subclass, key, adduct_key):
        m=re.fullmatch(re.escape(str(class_key))+r'\((.*)\)',str(key or ''))
        if not m:return None
        tokens=re.split(r'[/_]',m.group(1))
        resolved=[]
        for ri in self.rule_keys.get((class_key,subclass),[]):
            rule=self.db.lipid_ion_conditions[ri]
            allowed={v.strip() for group in rule.adduct_ion_conditions for v in group.split(';')}
            if adduct_key not in allowed:continue
            targets=sorted(rule.substituent_targets,key=lambda t:t.site_key)
            if len(targets)!=len(tokens):continue
            bindings=dict(zip((t.site_key for t in targets),tokens));smiles={}
            for target in targets:
                member=self.members[target.base_key].get(bindings[target.site_key])
                if member is None:break
                smiles[target.site_key]=member.right_structure if target.direction=='r' else member.left_structure
            else:
                full=rule.base_structure
                if not full:continue
                for site,value in smiles.items():full=full.replace('${'+site+'}',value)
                resolved.append((ri,bindings,smiles,full))
        return resolved[0] if len(resolved)==1 else None

    def replay(self, rows, record, config):
        from LipidExplorer.ms2_match import score_rule_by_ms2,_precursor_source_atoms,_prepare_score_spectrum
        from LipidExplorer.formula import Formula,ion_mz_from_neutral_mass
        from LipidExplorer.predict_schema import Ms2Peak
        from ..engine_adapter import _SCIENTIFIC_LOCK
        peaks=tuple(Ms2Peak(p.mz,p.intensity) for p in record.ms2)
        prepared=_prepare_score_spectrum(peaks,config.product_threshold)
        output=[]; counts={}
        for original in rows:
            row=deepcopy(original)
            identity=self.resolve(row.get('class_key'),row.get('subclass_key'),row.get('class_keyID'),row.get('adduct'))
            if identity is None or any((row.get('details') or {}).get('variables_modifications',{}).values()) or row.get('isotope_count'):
                row['details']={'matched':[], 'binding_status':'unresolved_historical_identity'}
                counts['unresolved']=counts.get('unresolved',0)+1;output.append(row);continue
            ri,bindings,smiles,full=identity;rule=self.db.lipid_ion_conditions[ri];adduct=self.db.adduct_ions[row['adduct']]
            with _SCIENTIFIC_LOCK:
                atoms=_precursor_source_atoms(full,adduct)
                theoretical=ion_mz_from_neutral_mass(Formula(dict(atoms)).exact_mass(),adduct.charge) if atoms else None
                result=score_rule_by_ms2(rule,peaks,config.product_tol_ppm,config.product_threshold,
                    adduct_ion=adduct,variables_smiles=smiles,variables_sub_key=bindings,candidate_smiles=full,
                    _spectrum_context=prepared)
            matched=[asdict(m) for m in result.matched]
            ppm=(record.precursor_mz-theoretical)/theoretical*1e6 if theoretical else None
            row.update(precursor_theoretical_mz=theoretical,precursor_ppm_error=ppm)
            row['details']={'rule_local_index':ri,'rule':self.metadata[ri],
                            'variables_sub_key':bindings,'variables_modifications':{},'matched':matched,
                            'binding_status':'replayed_current_library',
                            'scoring':{'precursor_theoretical_mz':theoretical,'precursor_ppm_error':ppm},
                            'replay_provenance':{'library_sha256':self.sha,'source':'explicit_saved_candidate_not_reference',
                                                 'original_matches_reused':False,'candidate_discovery_performed':False}}
            counts['replayed']=counts.get('replayed',0)+1;output.append(row)
        return output,counts
