"""Library-derived search scopes. Selection never changes rule ordinals or scores."""
from __future__ import annotations

from dataclasses import asdict
import hashlib
import json
from pathlib import Path
import re

CATALOG_VERSION = '2.0'
OXIDATION_TYPES = {
    'hydroxy': '羟基', 'hydroperoxy': '氢过氧基', 'oxo': '氧代',
    'epoxy': '环氧', 'aldehyde': '醛基', 'carboxy': '羧基',
    'other': '其他库内氧化结构 / 氧化介质',
}
GROUP_NAMES = {
    'Fatty Acyls': '脂肪酰类', 'Glycerolipids': '甘油脂',
    'Glycerophospholipids': '甘油磷脂', 'Sphingolipids': '鞘脂',
    'Prenol Lipids': '异戊烯脂', 'Sterol Lipids': '固醇脂',
    'Saccharolipids': '糖脂', 'Retinoids': '维甲酸类', 'phthalates': '邻苯二甲酸酯',
    'Derivatized lipids (biotinylation, diazomethane)': '衍生化脂质',
}

def digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, ensure_ascii=False,
        allow_nan=False, separators=(',', ':')).encode()).hexdigest()

def tokens(rule):
    return sorted({v.strip() for text in rule.adduct_ion_conditions for v in text.split(';') if v.strip()})

def labeled(rule):
    # A catalog flag, not an inference from oxygen count. The engine retains its
    # atom-level isotope checks as well.
    return bool(re.search(r'Dlabeled|D\d+(?:labeled|LCB)|\[D\d+\]|d\d+-|D9',
        rule.class_key+' '+rule.subclass_key))

def modification_types(key):
    if key == '+OOH': return ['hydroperoxy']
    if re.fullmatch(r'\+\d*OH', key): return ['hydroxy']
    return {'+OX':['epoxy'], '+CHO':['aldehyde'], '+COOH':['carboxy']}.get(key, [])

def member_types(name):
    """Classify only members explicitly placed in an oxidation family by XML.

    Named mediators without an explicit functional-group label remain 'other';
    we do not invent a position, mechanism or diagnostic meaning from a name.
    """
    value=name.casefold(); found=[]
    if re.search(r'hpo|hpete|hpdha|ooh|hydroper',value): found.append('hydroperoxy')
    if re.search(r'hode|hete|hepe|hdha|\boh\b|\doh|hydroxy',value): found.append('hydroxy')
    if 'oxo' in value: found.append('oxo')
    if re.search(r'epom|epet|epox|\bep\b',value): found.append('epoxy')
    if 'cho' in value or 'aldehyde' in value: found.append('aldehyde')
    if 'cooh' in value or 'carboxy' in value: found.append('carboxy')
    return sorted(set(found)) or ['other']

def rule_scope(rule):
    if rule.class_key.startswith(('Ox','EtherOx')) or any(t.base_key.startswith('OxFA') for t in rule.substituent_targets): return 'oxidized'
    if rule.subclass_key in ('aldehyde','carboxlic','carboxylic') and any(
        t.base_key.startswith(('CHO-','COOH-')) for t in rule.substituent_targets): return 'oxidized'
    if any(modification_types(m.mod_key) and m.mod_type.upper()!='IGNORE'
        for t in rule.substituent_targets for m in t.modifications): return 'mixed'
    return 'ordinary'

def display_adduct(ion):
    body='M' if ion.ion_key=='+M' else 'M'+ion.ion_key
    charge=('' if abs(ion.charge)==1 else str(abs(ion.charge)))+('+' if ion.charge>0 else '-')
    return '['+body+']'+charge

def build_catalog(db, library_path, custom_identities=None):
    sha=hashlib.sha256(Path(library_path).read_bytes()).hexdigest()
    rows=[]; used=set()
    custom_set = set(custom_identities or ())
    for index,rule in enumerate(db.lipid_ion_conditions):
        scope=rule_scope(rule); ions=tokens(rule); used.update(ions)
        types=set()
        if scope=='oxidized':
            if rule.subclass_key=='aldehyde': types.add('aldehyde')
            elif rule.subclass_key in ('carboxlic','carboxylic'): types.add('carboxy')
            else:
                for t in rule.substituent_targets:
                    if t.base_key.startswith('OxFA'):
                        for member in db.substituent_groups[t.base_key].substituents:
                            types.update(member_types(member.sub_key))
        for t in rule.substituent_targets:
            for m in t.modifications:
                if m.mod_type.upper()!='IGNORE': types.update(modification_types(m.mod_key))
        rid='rule_'+digest({'library':sha,'index':index,'rule':asdict(rule)})[:32]
        is_custom = (rule.class_key, rule.subclass_key) in custom_set
        rows.append({'rule_id':rid,'source_index':index,'content_sha256':digest(asdict(rule)),
            'custom':is_custom,
            'group':rule.group,'group_name':GROUP_NAMES.get(rule.group,rule.group),
            'class_key':rule.class_key,'name':rule.tname,'subclass_key':rule.subclass_key,
            'subclass_name':rule.subclass_name,'scope':scope,'labeled':labeled(rule),
            'adducts':ions,'oxidation_types':sorted(types), 'chain_count':rule.fa_chain,
            'chain_carbon_min':rule.min_sum_c,'chain_carbon_max':rule.max_sum_c,
            'chain_unsaturation_min':rule.min_sum_u,'chain_unsaturation_max':rule.max_sum_u,
            'product_count':len(rule.product_ions),'evidence_count':len(rule.evidence_conditions),
            'classification_basis':'XML 类别 / 亚类 / 明确修饰分支；不推断形成机制',
            'details':asdict(rule)})
    payload={'version':CATALOG_VERSION,'library_sha256':sha,'rules':rows,
        'adducts':[{'key':i.ion_key,'label':display_adduct(i),'charge':i.charge,
                   'supported':i.ion_key in used,'formula':i.formula}
                   for i in db.adduct_ions.values()],
        'oxidation_types':OXIDATION_TYPES,
        'classification_note':'固有羟基不自动归入氧化范围；未能细分的库内氧化成员归入其他。',
        'counts':{'rules':len(rows),'classes':len({r['class_key'] for r in rows}),
                  'groups':len({r['group'] for r in rows}),'adduct_definitions':len(db.adduct_ions),
                  'supported_adducts':len(used)}}
    payload['catalog_sha256']=digest(payload)
    return payload

def default_selection(catalog, mode='ordinary'):
    return {'version':2,'library_sha256':catalog['library_sha256'],
        'catalog_sha256':catalog['catalog_sha256'],'ordinary_enabled':mode!='oxidized',
        'oxidized_enabled':mode!='ordinary','ordinary_rule_ids':None,'oxidized_rule_ids':None,
        'allowed_adducts':None,'adduct_overrides':{},'oxidation_types':None}

def resolve_selection(catalog, selection, *, polarity=None, adduct=None, charge=None, include_labeled=False):
    """Resolve an immutable method; None means all, [] means explicitly empty."""
    if selection is None: return None
    selected=default_selection(catalog,'all');selected.update(selection)
    if selected['library_sha256']!=catalog['library_sha256'] or selected['catalog_sha256']!=catalog['catalog_sha256']:
        raise ValueError('规则库或分类版本与方案不一致，请查看版本差异并重新保存方案。')
    if not selected['ordinary_enabled'] and not selected['oxidized_enabled']:
        raise ValueError('普通与氧化搜索均已关闭，请至少开启一个搜索范围。')
    valid={r['rule_id'] for r in catalog['rules']};known={a['key'] for a in catalog['adducts'] if a['supported']}
    for field in ('ordinary_rule_ids','oxidized_rule_ids'):
        values=selected[field]
        if values is not None and set(values)-valid: raise ValueError('方案包含不属于该版本规则库的规则。')
        if values is not None: selected[field]=sorted(set(values))
    if set(selected['adduct_overrides'])-valid: raise ValueError('加合物限制引用未知规则。')
    for values in [selected['allowed_adducts'],*selected['adduct_overrides'].values()]:
        if values is not None and set(values)-known: raise ValueError('所选加合物在当前库中没有可搜索规则。')
    types=selected['oxidation_types']
    if types is not None and set(types)-set(OXIDATION_TYPES): raise ValueError('未知氧化类型。')
    for field in ('allowed_adducts','oxidation_types'):
        if selected[field] is not None: selected[field]=sorted(set(selected[field]))
    selected['adduct_overrides']={k:sorted(set(v)) for k,v in sorted(selected['adduct_overrides'].items())}
    charges={a['key']:a['charge'] for a in catalog['adducts']}
    enabled={};skipped=[];ordinary=oxidized=0
    for row in catalog['rules']:
        rid=row['rule_id'];scope=row['scope']
        normal=selected['ordinary_enabled'] and scope!='oxidized' and (selected['ordinary_rule_ids'] is None or rid in selected['ordinary_rule_ids'])
        ox=selected['oxidized_enabled'] and scope!='ordinary' and (selected['oxidized_rule_ids'] is None or rid in selected['oxidized_rule_ids'])
        if not (normal or ox): continue
        reason=None
        if row['labeled'] and not include_labeled: reason='同位素标记规则未开启'
        ions=set(row['adducts'])
        if selected['allowed_adducts'] is not None: ions.intersection_update(selected['allowed_adducts'])
        if rid in selected['adduct_overrides']: ions.intersection_update(selected['adduct_overrides'][rid])
        if polarity:
            mode=str(polarity).lower()
            if mode not in ('positive','pos','+','negative','neg','-'): raise ValueError('请选择明确的正或负离子模式。')
            ions={a for a in ions if (charges[a]>0)==(mode in ('positive','pos','+'))}
        if charge is not None: ions={a for a in ions if charges[a]==charge}
        if adduct: ions.intersection_update([adduct])
        if not ions: reason=reason or '无兼容的允许加合物 / 极性 / 电荷'
        if ox and types is not None and not set(row['oxidation_types']).intersection(types): ox=False
        if not (normal or ox): reason=reason or '氧化类型未启用'
        if reason:
            skipped.append({'rule_id':rid,'class_key':row['class_key'],'subclass_key':row['subclass_key'],'reason':reason});continue
        enabled[row['source_index']]={'ordinary':bool(normal),'oxidized':bool(ox),'adducts':sorted(ions)}
        ordinary+=bool(normal);oxidized+=bool(ox)
    if not enabled: raise ValueError('当前选择与输入条件组合后没有有效搜索规则，请调整规则、加合物或搜索范围。')
    return {'selection':selected,'rules':enabled,'metadata':{r['source_index']:r for r in catalog['rules']},
        'summary':{'ordinary_rules':ordinary,'oxidized_rules':oxidized,'effective_rules':len(enabled),
            'rule_adduct_pairs':sum(len(r['adducts']) for r in enabled.values()),'skipped_rules':len(skipped)},
        'skipped':skipped,'selection_sha256':digest(selected)}

def allow_variant(db, rule, target, member, modification_keys):
    policy=getattr(db,'search_policy',None)
    if policy is None: return True
    index=db.rule_index_by_identity[id(rule)];path=policy['rules'].get(index)
    if not path: return False
    row=policy['metadata'][index];kind=row['scope'];types=set()
    for key in modification_keys: types.update(modification_types(key))
    if target.base_key.startswith('OxFA'): types.update(member_types(member.sub_key))
    if kind=='mixed':
        if types and not path['oxidized']: return False
        if not types and not path['ordinary']: return False
    if kind=='oxidized' and row['subclass_key'] in ('aldehyde','carboxlic','carboxylic'):
        types.add('aldehyde' if row['subclass_key']=='aldehyde' else 'carboxy')
    allowed=policy['selection']['oxidation_types']
    return not types or allowed is None or types.issubset(allowed)

def classify_candidate(row, details, catalog):
    index=details.get('rule_local_index');meta=next((r for r in catalog['rules'] if r['source_index']==index),None)
    if meta is None: return {'search_scope':'unknown'}
    types=set();scope=meta['scope']
    for keys in (details.get('variables_modifications') or {}).values():
        for key in keys: types.update(modification_types(key))
    for target in meta['details']['substituent_targets']:
        if target['base_key'].startswith('OxFA'):
            name=(details.get('variables_sub_key') or {}).get(target['site_key'])
            if name: types.update(member_types(name))
    if scope=='mixed':
        scope='oxidized' if types else 'ordinary'
    elif scope=='oxidized' and meta['subclass_key'] in ('aldehyde','carboxlic','carboxylic'):
        types.add('aldehyde' if meta['subclass_key']=='aldehyde' else 'carboxy')
    elif scope=='oxidized' and not types: types.add('other')
    return {'rule_id':meta['rule_id'],'search_scope':scope,'oxidation_types':sorted(types),
            'classification_basis':meta['classification_basis']}
