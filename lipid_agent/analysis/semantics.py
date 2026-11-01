"""Fragment labels and reviewed support are separate, versioned records.

Labels describe the rule expression. They never establish structural certainty.
Only an exact, library-bound review entry can grant a scientific support role.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
import re
import math

TAXONOMY_VERSION = "1.0"
ASSESSMENT_VERSION = "1.0"
SUPPORT_ROLES={'class','sum_composition','chain_composition','sn_position','double_bond_position','double_bond_geometry'}

def semantic_proposal(product, class_key=""):
    text = " ".join(str(product.get(k) or "") for k in ("product_key", "expression", "name"))
    upper = text.upper()
    tags = set()
    if re.search(r"\bM[+-](H|NA|K|LI|NH4)(?:\b|$)", upper): tags.add("precursor_related")
    if "NL[" in upper: tags.add("neutral_loss")
    if re.search(r'NL\[R[1-4]',upper): tags.add('chain_loss')
    if re.search(r'\bR[1-4]-(?:H|OH|H2O)\b',upper): tags.add('chain_ion')
    if re.search(r'\bM-(?:H2O|H3PO4|CH3|H-H2CO)',upper): tags.add('precursor_derivative')
    if any(x in upper for x in ("H2O", "2H2O")): tags.add("dehydration")
    if any(x in upper for x in ("FAMIDE", "AMIDE")): tags.add("fatty_acid_amide")
    if re.search(r"(?:\bR[1-4]|\$\{R[1-4]\})", upper): tags.add("chain_related")
    if "KETENE" in upper: tags.add("ketene_loss")
    if "MG(" in upper: tags.add("monoacylglycerol")
    if "DG(" in upper: tags.add("diacylglycerol")
    if any(x in upper for x in ("LPC(", "LPE(", "LPA(", "LPG(", "LPI(", "LPS(")): tags.add("lysophospholipid")
    if any(x in upper for x in ("SPH(", "LCB(", "SPB")): tags.add("sphingoid_base")
    if 'sphingoid_base' in tags and 'dehydration' in tags: tags.add('sphingoid_dehydration')
    if any(x in upper for x in ("HEX", "NEUAC", "NEU5AC", "GLYCAN", "NL[2G", "NL[3G")): tags.add("glycan_related")
    if 'glycan_related' in tags and 'neutral_loss' in tags: tags.add('glycan_loss')
    if any(x in upper for x in ('NL[NH3]','NL[HCOOH]','NL[CH3COOH]')): tags.add('adduct_loss_related')
    if any(x in upper for x in ("H2PO4", "H3PO4", "C3H4PO4")): tags.add("phosphate_related")
    if "SO3" in upper or "SO4" in upper: tags.add("sulfate_related")
    if re.search(r"(?:\+|\-)\s*(?:NA|LI|K|NH4)\b", upper): tags.add("adduct_related")
    if any(x in upper for x in ("CD3", "D5", "D9", "[2H]")): tags.add("isotope_label")
    if "$FM{" in upper: tags.add("fixed_formula")
    if any(x in upper for x in ("NL[PC", "NL[PE", "NL[PS", "NL[PI", "NL[PG")): tags.add("headgroup_loss")
    if 'headgroup_loss' in tags: tags.add('headgroup_related')
    # A formula describes composition, not a unique diagnostic assignment.
    formula = re.sub(r"[\s{}$]", "", upper)
    if "C5H14N1O4P1" in formula or "C5H14NO4P" in formula: tags.add("phosphocholine_related")
    if 'phosphocholine_related' in tags: tags.add('headgroup_related')
    if any(x in upper for x in ('BIOTIN','DIAZOMETH','DERIVAT')): tags.add('derivatization_rule_context')
    if product.get("parent_key") or product.get("level") == 3: tags.add("rule_multistep")
    if class_key.upper() in {"CE", "CHOL", "CHOLSTEROL", "BA"}: tags.add("sterol_rule_context")
    if class_key.upper() in {"COQ", "PRENOL", "UBIQUINONE"}: tags.add("prenol_rule_context")
    return sorted(tags)

class FragmentCatalog:
    def __init__(self, library_sha, review_path=None, library_path=None):
        self.library_sha = library_sha
        self.library_path = library_path
        self.entries = {}
        self.review_version = "unreviewed"
        self.review = {}
        self.raw_attributes = {}
        if library_path:
            from xml.etree import ElementTree as ET
            root = ET.parse(library_path).getroot()
            for rule_index, rule in enumerate(root.findall('lipidIonCondition')):
                container = rule.find('productIonCondition')
                if container is not None:
                    for product_index, product in enumerate(container.findall('productIon')):
                        self.raw_attributes[(rule_index, product_index)] = dict(product.attrib)
        if review_path and Path(review_path).is_file():
            data = json.loads(Path(review_path).read_text(encoding="utf8"))
            if data.get("library_sha256") != library_sha:
                raise ValueError("fragment review belongs to a different rule library")
            self.review_version = str(data["version"])
            self.review = data.get("entries", {})
            if not isinstance(self.review,dict): raise ValueError('fragment review entries must be an object')
            for key, entry in self.review.items():
                if not re.fullmatch(r'\d+:\d+',key) or not isinstance(entry,dict): raise ValueError('invalid fragment review identity')
                if not entry.get('reviewed'): continue
                if set(entry.get('support_roles',[]))-SUPPORT_ROLES: raise ValueError('unknown fragment support role')
                if not isinstance(entry.get('basis'),str) or not entry['basis'].strip(): raise ValueError('reviewed fragments require a scientific basis')
                conditions=entry.get('applicability',{})
                if set(conditions)-{'polarity','adduct','ce_min','ce_max','acquisition_type'}: raise ValueError('unknown fragment applicability field')
                for field in ('ce_min','ce_max'):
                    value=conditions.get(field)
                    if value is not None and (not isinstance(value,(int,float)) or not math.isfinite(value)): raise ValueError('fragment CE bound must be finite')

    def annotate(self, rule_index, product_index, product, class_key):
        identity = f"{self.library_sha}:{rule_index}:{product_index}"
        annotation_id = "fragment_" + hashlib.sha256(identity.encode()).hexdigest()[:32]
        if annotation_id not in self.entries:
            reviewed = self.review.get(f"{rule_index}:{product_index}", {})
            if not reviewed.get('reviewed'): reviewed={}
            if reviewed and reviewed.get("product_key") != product.get("product_key"):
                raise ValueError("reviewed fragment identity does not match parsed product")
            self.entries[annotation_id] = {
                "annotation_id": annotation_id, "rule_local_index": rule_index,
                "product_local_index": product_index, "class_key": class_key,
                "library_sha256": self.library_sha, "effective_attributes": product,
                "raw_attributes": self.raw_attributes.get((rule_index, product_index)),
                'calculation_chain_refs':sorted(set(re.findall(r'\$\{(R\d+)\}',product.get('expression','')))),
                'chain_ref_meaning':'计算变量；不自动等同于保留链、链组成或 sn 证据。',
                "proposed_tags": semantic_proposal(product, class_key),
                "reviewed_tags": reviewed.get("tags", []),
                "support_roles": reviewed.get("support_roles", []),
                "review_status": "reviewed" if reviewed else "unreviewed",
                "review_basis": reviewed.get("basis"),
                'applicability':reviewed.get('applicability',{}),
                "review_version": self.review_version, "taxonomy_version": TAXONOMY_VERSION,
            }
        return annotation_id

def support_applies(annotation, candidate, spectrum, method):
    conditions=annotation.get('applicability',{})
    polarity=(spectrum or {}).get('polarity')
    polarity=polarity.lower() if isinstance(polarity,str) else None
    checks={'polarity':polarity,'adduct':candidate.get('adduct'),
        'acquisition_type':(method or {}).get('processing',{}).get('acquisition_type')}
    if any(conditions.get(k) is not None and conditions[k]!=value for k,value in checks.items()): return False
    ce=(spectrum or {}).get('collision_energy')
    for key, compare in (('ce_min',lambda value:ce>=value),('ce_max',lambda value:ce<=value)):
        if conditions.get(key) is not None and (ce is None or not compare(conditions[key])): return False
    return annotation.get('review_status')=='reviewed'

def assess(candidate, matches, annotations, spectrum=None, method=None):
    matched_peaks = {m.get("peak_id") for m in matches if m.get("peak_id") is not None}
    groups = {}
    supports = {}
    for match in matches:
        annotation = annotations.get(match.get("annotation_id"), {})
        for tag in annotation.get("proposed_tags", []):
            groups.setdefault(tag, []).append(match["match_id"])
        for role in annotation.get("support_roles", []) if support_applies(annotation,candidate,spectrum,method) else []:
            supports.setdefault(role, []).append(match["match_id"])
    return {
        "assessment_id": "assessment_" + candidate["candidate_id"].removeprefix("candidate_"),
        "candidate_id": candidate["candidate_id"], "spectrum_id": candidate["spectrum_id"],
        "version": ASSESSMENT_VERSION, "match_relation_count": len(matches),
        "unique_observed_peak_count": len(matched_peaks),
        "fragment_groups": groups, "reviewed_support": supports,
        "structure_support": {level: "reviewed_support" if supports.get(level) else "not_confirmed"
            for level in ("class", "sum_composition", "chain_composition", "sn_position", "double_bond_position", "double_bond_geometry")},
        "limitations": [
            "规则枚举名称是候选名称；匹配数量与引擎分数不是结构正确率。",
            "碎片标签描述规则来源，未经审核的标签不作为诊断证据。",
            "R1/R2 与规则 level/parentKey 不分别证明 sn 位点或实际 MS3 采集。",
        ],
    }

def compare(package, candidate_ids):
    if not isinstance(candidate_ids,list) or any(not isinstance(cid,str) for cid in candidate_ids) or len(candidate_ids)!=len(set(candidate_ids)) or not 2<=len(candidate_ids)<=5:
        raise ValueError("select two to five candidates in this result")
    by_id={c['candidate_id']:c for c in package['candidates']}
    if any(cid not in by_id for cid in candidate_ids): raise ValueError('unknown comparison candidate')
    selected=[by_id[cid] for cid in candidate_ids]
    if len({c["spectrum_id"] for c in selected}) != 1:
        raise ValueError("candidate comparison requires the same saved spectrum")
    matches = {c["candidate_id"]: [m for m in package["matches"] if m["candidate_id"] == c["candidate_id"]] for c in selected}
    sets = [{m["peak_id"] for m in matches[c["candidate_id"]] if m.get("peak_id")} for c in selected]
    shared = set.intersection(*sets)
    rows=[]
    for i,c in enumerate(selected):
        others=set.union(*(sets[j] for j in range(len(sets)) if j!=i))
        exclusive=sets[i]-others
        partial=(sets[i]&others)-shared
        row={'candidate_id':c['candidate_id'],'name':c['name'],'score':c['score'],
            'unique_peak_ids':sorted(exclusive),'unique_peak_count':len(exclusive),
            'partially_shared_peak_ids':sorted(partial),'partially_shared_peak_count':len(partial),
            'assessment':next((a for a in package['assessments'] if a['candidate_id']==c['candidate_id']),None)}
        for key,peaks in (('distinct_matches',sets[i]-shared),('exclusive_matches',exclusive),('partially_shared_matches',partial)):
            relations=[m for m in matches[c['candidate_id']] if m.get('peak_id') in peaks]
            row[key]=relations[:100];row[key+'_total']=len(relations)
        row['unresolved_match_count']=sum(not m.get('peak_id') for m in matches[c['candidate_id']])
        rows.append(row)
    return {"spectrum_id": selected[0]["spectrum_id"],'feature_id':selected[0]['feature_id'], "shared_peak_ids": sorted(shared),'shared_peak_count':len(shared),
        'distinct_match_scope':'not_shared_by_all_selected_candidates',
        'exclusive_match_scope':'matched_only_by_this_candidate_among_selected_candidates',
        "candidates": rows,
        "limitations": ["区别匹配必须结合审核角色解读；共享峰不能作为独立的多份证据。", "缺失理论碎片不自动排除候选。"]}

def validate_review(package, claims):
    """Validate local role references, not a complete or unique structure claim."""
    matches = {m["match_id"]: m for m in package["matches"]}
    annotations = {a["annotation_id"]: a for a in package["fragment_annotations"]}
    candidates = {c["candidate_id"]: c for c in package["candidates"]}
    assessments={a['candidate_id']:a for a in package['assessments']}
    spectra={s['spectrum_id']:s for s in package['spectra']}
    library_sha=package.get('library',{}).get('sha256')
    results = []
    for claim in claims:
        if not isinstance(claim,dict): raise ValueError('review claims must be objects')
        candidate = candidates.get(claim.get("candidate_id")) if isinstance(claim.get('candidate_id'),str) else None
        refs = claim.get("match_ids", [])
        valid = bool(candidate and refs and isinstance(refs, list) and len(refs) <= 100
            and all(isinstance(ref,str) for ref in refs) and len(refs)==len(set(refs)))
        role = claim.get("role")
        valid=valid and isinstance(role,str) and role in SUPPORT_ROLES and not (set(claim)-{'candidate_id','role','match_ids'})
        for ref in refs if isinstance(refs, list) else []:
            match = matches.get(ref) if isinstance(ref,str) else None
            annotation=annotations.get((match or {}).get('annotation_id'),{})
            valid = valid and bool(match and match["candidate_id"] == candidate["candidate_id"]
                and match["spectrum_id"] == candidate["spectrum_id"]
                and match.get('peak_id') and match.get('identity_source')=='native_target'
                and library_sha and annotation.get('library_sha256')==library_sha
                and annotation.get('rule_local_index')==match.get('rule_local_index')==candidate.get('rule_local_index')
                and annotation.get('product_local_index')==match.get('product_local_index')
                and isinstance(annotation.get('review_basis'),str) and annotation['review_basis'].strip()
                and role in annotation.get('support_roles',[])
                and support_applies(annotation,candidate,spectra.get(candidate['spectrum_id']),package.get('method'))
                and ref in assessments.get(candidate['candidate_id'],{}).get('reviewed_support',{}).get(role,[]))
        results.append({"candidate_id": claim.get("candidate_id"), "role": role,
            "match_ids": refs, "accepted": bool(valid),
            'validation_scope':'local_reviewed_role','unique_structure_confirmed':False,
            "reason": None if valid else "当前对象的匹配及已审核证据角色不足以支持这条结构结论。"})
    return {"claims": results, "version": ASSESSMENT_VERSION,'review_validation_version':'1.1',
        'validation_scope':'local_reviewed_role',
        'interpretation':'通过表示引用匹配具有适用的已审核局部角色；不验证具体结构值、必需证据组合或唯一结构。'}

def validated_candidate_roles(package):
    """Project filters use the same local role checks as individual reviews."""
    claims=[]
    for assessment in package['assessments']:
        for role,refs in assessment.get('reviewed_support',{}).items():
            if role not in SUPPORT_ROLES: continue
            for start in range(0,len(refs),100):
                claims.append({'candidate_id':assessment['candidate_id'],'role':role,'match_ids':refs[start:start+100]})
    roles={}
    if not claims: return roles
    for claim in validate_review(package,claims)['claims']:
        if claim['accepted']:roles.setdefault(claim['candidate_id'],set()).add(claim['role'])
    return roles

def write_review_template(library_path, output):
    """Export exact parsed products for human review; every initial entry stays unreviewed."""
    from ..engine_adapter import LipidExplorerEngine
    from LipidExplorer.engine import explain_rule
    from .store import atomic_json
    engine=LipidExplorerEngine(Path(library_path));manifest=engine.validate()
    entries={}
    for ri,rule in enumerate(engine.db.lipid_ion_conditions):
        parsed=explain_rule(rule)
        for pi,product in enumerate(parsed['product_ions']):
            entries[f'{ri}:{pi}']={'product_key':product['product_key'],'class_key':parsed.get('class_key'),
                'effective_attributes':product,'proposed_tags':semantic_proposal(product,parsed.get('class_key','')),
                'reviewed':False,'tags':[],'support_roles':[],'applicability':{},'basis':''}
    atomic_json(Path(output),{'version':'1.0','library_sha256':manifest['sha256'],'entries':entries})
    return {'path':str(Path(output).resolve()),'product_count':len(entries),'reviewed_count':0,'library_sha256':manifest['sha256']}
