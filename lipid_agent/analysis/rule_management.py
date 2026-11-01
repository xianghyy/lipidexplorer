"""Immutable local libraries and revisioned search profiles used by every client."""
from pathlib import Path
from threading import RLock
import json
import shutil
import re
from xml.etree import ElementTree as ET

from LipidExplorer.loader import load_database_condition
from LipidExplorer.rule_selection import build_catalog, default_selection, resolve_selection, digest, modification_types
from ..schemas import RuleSelection
from ..provenance import sha256_file
from .store import atomic_json, identifier, now, encode


class RuleManagement:
    def initialize_rule_management(self):
        self._rule_lock=RLock();self._catalogs={}

    def register_rule_library(self, path=None, custom_identities=None):
        source=Path(path or self.settings.library_path).expanduser().resolve(strict=True)
        if source.suffix.lower()!='.xml' or source.stat().st_size>self.settings.max_input_bytes:
            raise ValueError('请选择大小受支持的 XML 规则库。')
        with self._rule_lock:
            sha=sha256_file(source)
            with self.store.connection() as db:
                old=db.execute('SELECT data FROM rule_libraries WHERE sha=?',(sha,)).fetchone()
            if old:
                if sha not in self._catalogs:
                    target_cat = self.store.root/'rule-libraries'/sha/'catalog.json'
                    if target_cat.exists():
                        self._catalogs[sha]=json.loads(target_cat.read_text(encoding='utf8'))
                return json.loads(old[0])
            catalog=None
            precompiled_cat=source.parent/'catalog.json'
            if precompiled_cat.exists():
                try:
                    loaded=json.loads(precompiled_cat.read_text(encoding='utf8'))
                    if loaded.get('library_sha256')==sha and loaded.get('catalog_sha256')==digest({k:v for k,v in loaded.items() if k!='catalog_sha256'}):
                        catalog=loaded
                except Exception:
                    catalog=None
            if catalog is None:
                library=load_database_condition(str(source))
                if not library.lipid_ion_conditions: raise ValueError('规则库中没有脂质鉴定规则。')
                identities=set()
                for rule in library.lipid_ion_conditions:
                    identity=(rule.class_key,rule.subclass_key)
                    if identity in identities: raise ValueError('规则类别与亚类标识重复：'+str(identity))
                    identities.add(identity)
                    if rule.unknown_children: raise ValueError('规则含有当前引擎不支持的定义：'+str(identity))
                    if rule.base_modification_raw_xml:
                        base=ET.fromstring(rule.base_modification_raw_xml)
                        if list(base) or (base.text or '').strip(): raise ValueError('当前引擎不支持非空骨架修饰定义。')
                    if not rule.base_structure or rule.base_structure_type!='SMILES': raise ValueError('规则缺少引擎支持的 SMILES 结构模板。')
                    for target in rule.substituent_targets:
                        if target.base_key not in library.substituent_groups: raise ValueError('规则引用不存在的链模板：'+target.base_key)
                        if target.modification_mode not in (None,'combined','base-and-each'): raise ValueError('未知链修饰模式。')
                        for modification in target.modifications:
                            if modification.mod_type.upper()=='IGNORE': continue
                            if not modification_types(modification.mod_key) and modification.mod_key not in ('+COOCH3','-OH') and not re.fullmatch(r'\+D\d+',modification.mod_key):
                                raise ValueError('尚未分类的有效修饰：'+modification.mod_key+'。请先为引擎补充明确的分类定义。')
                            re.compile(modification.target_structure)
                            if modification.key_filter: re.compile(modification.key_filter)
                    for value in rule.adduct_ion_conditions:
                        for key in value.split(';'):
                            if key.strip() and (key.strip() not in library.adduct_ions or not library.adduct_ions[key.strip()].charge):
                                raise ValueError('规则引用无效离子定义：'+key)
                catalog=build_catalog(library,source,custom_identities=custom_identities)
            folder=self.store.root/'rule-libraries'/sha;folder.mkdir(parents=True,exist_ok=True)
            target=folder/'library.xml';shutil.copyfile(source,target)
            if sha256_file(target)!=sha: raise ValueError('规则库复制期间发生变化，请重新导入。')
            atomic_json(folder/'catalog.json',catalog)
            data={'library_sha256':sha,'catalog_sha256':catalog['catalog_sha256'],'name':source.name,
                'path':str(target),'created':now(),'counts':catalog['counts'],'classification_version':catalog['version'],
                'classification_note':catalog['classification_note']}
            with self.store.connection() as db: db.execute('INSERT OR REPLACE INTO rule_libraries VALUES(?,?)',(sha,encode(data)))
            self._catalogs[sha]=catalog
            return data

    def active_library_sha(self):
        with self.store.connection() as db:
            row=db.execute("SELECT data FROM rule_preferences WHERE key='active_library'").fetchone()
        if row:
            try:
                pref=json.loads(row[0])
                sha=pref.get('library_sha256')
                if sha:
                    self.rule_library_path(sha)
                    return sha
            except Exception:
                pass
        return None

    def list_rule_libraries(self):
        default=self.active_library_sha() or self.register_rule_library()['library_sha256']
        with self.store.connection() as db: rows=db.execute('SELECT data FROM rule_libraries ORDER BY rowid DESC').fetchall()
        return {'libraries':[json.loads(r[0]) for r in rows],'default_library_sha256':default}

    def rule_catalog(self, library_sha256=None):
        with self._rule_lock:
            if library_sha256 is None: library_sha256=self.active_library_sha() or self.register_rule_library()['library_sha256']
            if library_sha256 not in self._catalogs:
                path=self.rule_library_path(library_sha256)
                catalog=json.loads((path.parent/'catalog.json').read_text(encoding='utf8'))
                # Pin metadata as well as XML; a changed classifier requires a new method.
                if catalog['library_sha256']!=sha256_file(path): raise ValueError('保存的规则库已变化，不能使用该版本。')
                if catalog['catalog_sha256']!=digest({k:v for k,v in catalog.items() if k!='catalog_sha256'}): raise ValueError('规则分类快照内容与指纹不一致。')
                self._catalogs[library_sha256]=catalog
            return self._catalogs[library_sha256]

    def rule_library_path(self, library_sha256):
        with self.store.connection() as db: row=db.execute('SELECT data FROM rule_libraries WHERE sha=?',(library_sha256,)).fetchone()
        if not row: raise ValueError('未知规则库版本，请先导入对应规则库。')
        path=Path(json.loads(row[0])['path'])
        if sha256_file(path)!=library_sha256: raise ValueError('保存的规则库内容与版本指纹不一致。')
        return path

    def preview_rule_selection(self, selection, polarity=None, adduct=None, charge=None, include_labeled=False):
        from ..schemas import normalize_adduct
        selected=RuleSelection.model_validate(selection).model_dump()
        self.rule_library_path(selected['library_sha256'])
        catalog=self.rule_catalog(selected['library_sha256'])
        compiled=resolve_selection(catalog,selected,polarity=polarity,adduct=normalize_adduct(adduct),charge=charge,include_labeled=include_labeled)
        return {k:compiled[k] for k in ('selection','selection_sha256','summary','skipped')}

    def freeze_rule_selection(self, identification, record=None):
        selection=identification.get('rule_selection')
        if selection is None: return identification
        selected=self.preview_rule_selection(selection,polarity=identification.get('polarity') or (record.polarity if record else None),
            adduct=identification.get('adduct') or (record.adduct if record else None),charge=record.charge if record else None,
            include_labeled=identification.get('include_labeled',False))
        return {**identification,'rule_selection':selected['selection']}

    def list_rule_profiles(self):
        with self.store.connection() as db:
            rows=db.execute('SELECT data FROM rule_profiles p WHERE revision=(SELECT MAX(revision) FROM rule_profiles q WHERE q.id=p.id) ORDER BY rowid DESC').fetchall()
            default=db.execute('SELECT data FROM rule_preferences WHERE key=?',('default',)).fetchone()
        return {'profiles':[json.loads(r[0]) for r in rows if not json.loads(r[0]).get('deleted')],
            'default_profile':json.loads(default[0]) if default else None}

    def save_rule_profile(self, name, selection, identification=None, profile_id=None, expected_revision=None, make_default=False):
        name=str(name).strip()
        if not name or len(name)>160: raise ValueError('请输入不超过 160 字的方案名称。')
        from ..schemas import IdentificationConfig
        parameters=IdentificationConfig.model_validate({**(identification or {}),'rule_selection':selection}).model_dump()
        parameters=self.freeze_rule_selection(parameters)
        profile_id=profile_id or identifier('profile')
        with self.store.connection() as db:
            db.execute('BEGIN IMMEDIATE')
            previous=db.execute('SELECT MAX(revision) FROM rule_profiles WHERE id=?',(profile_id,)).fetchone()[0] or 0
            if expected_revision is not None and previous!=expected_revision: raise ValueError('方案已被修改，请重新读取后保存。')
            data={'profile_id':profile_id,'revision':previous+1,'name':name,'identification':parameters,'created':now()}
            db.execute('INSERT INTO rule_profiles VALUES(?,?,?)',(profile_id,previous+1,encode(data)))
            if make_default: db.execute('INSERT OR REPLACE INTO rule_preferences VALUES(?,?)',('default',encode(data)))
        return data

    def delete_rule_profile(self, profile_id):
        with self.store.connection() as db:
            row=db.execute('SELECT revision,data FROM rule_profiles WHERE id=? ORDER BY revision DESC LIMIT 1',(profile_id,)).fetchone()
            if not row: raise ValueError('未知搜索方案。')
            data={**json.loads(row['data']),'revision':row['revision']+1,'deleted':True}
            db.execute('INSERT INTO rule_profiles VALUES(?,?,?)',(profile_id,data['revision'],encode(data)))
            default=db.execute('SELECT data FROM rule_preferences WHERE key=?',('default',)).fetchone()
            if default and json.loads(default[0])['profile_id']==profile_id: db.execute('DELETE FROM rule_preferences WHERE key=?',('default',))
        return {'deleted':True}

    def export_rule_profile(self, profile_id):
        with self.store.connection() as db: row=db.execute('SELECT data FROM rule_profiles WHERE id=? ORDER BY revision DESC LIMIT 1',(profile_id,)).fetchone()
        if not row: raise ValueError('未知搜索方案。')
        profile=json.loads(row[0]);catalog=self.rule_catalog(profile['identification']['rule_selection']['library_sha256'])
        return {'format':'lipidexplorer_search_profile','version':2,'profile':profile,
                'rule_map':{r['rule_id']:{'class_key':r['class_key'],'subclass_key':r['subclass_key'],'content_sha256':r['content_sha256']} for r in catalog['rules']}}

    def import_rule_profile(self, document):
        if document.get('format')!='lipidexplorer_search_profile' or document.get('version')!=2: raise ValueError('不是受支持的搜索方案文件。')
        p=document['profile'];return self.save_rule_profile(p['name'],p['identification']['rule_selection'],p['identification'])

    def compare_rule_libraries(self, old_sha256, new_sha256):
        old=self.rule_catalog(old_sha256);new=self.rule_catalog(new_sha256)
        a={(r['class_key'],r['subclass_key']):r for r in old['rules']};b={(r['class_key'],r['subclass_key']):r for r in new['rules']}
        def label(key): return {'class_key':key[0],'subclass_key':key[1]}
        return {'added':[label(k) for k in b.keys()-a.keys()], 'removed':[label(k) for k in a.keys()-b.keys()],
            'changed':[label(k) for k in a.keys()&b.keys() if a[k]['content_sha256']!=b[k]['content_sha256']]}

    def result_method(self, project_id, result_id):
        with self.store.connection() as db: row=db.execute('SELECT path FROM packages WHERE project=? AND id=?',(project_id,result_id)).fetchone()
        if not row: raise ValueError('未知结果。')
        header=json.loads(self.cached_context(result_id,project_id)['header'])
        return {'method':header.get('method',{}),'library':header.get('library',{}),'mode':header.get('mode')}

    def _user_rules_dir(self) -> Path:
        d = self.store.root / 'user_rules'
        d.mkdir(parents=True, exist_ok=True)
        return d

    def _custom_rules_file(self) -> Path:
        return self._user_rules_dir() / 'custom_rules.json'

    def list_custom_rules(self):
        file = self._custom_rules_file()
        if file.exists():
            try:
                return {'custom_rules': json.loads(file.read_text(encoding='utf-8'))}
            except Exception:
                pass
        return {'custom_rules': []}

    def _save_custom_rules(self, rules: list):
        atomic_json(self._custom_rules_file(), rules)

    def _format_ion_expression(self, text: str) -> str:
        s = str(text or '').strip()
        if not s:
            return ''
        if '$FM' in s or '${' in s:
            return s
        tokens = re.findall(r'([A-Z][a-z]?)([-+]?\d*)', s)
        if tokens and ''.join(el + (num or '') for el, num in tokens) == s.replace(' ', ''):
            parts = [f"{el}{num if num else '1'}" for el, num in tokens]
            return f"$FM{{{' '.join(parts)}}}"
        return s

    def _generate_rule_xml(self, rule: dict) -> str:
        class_key = str(rule.get('class_key', '')).strip()
        subclass_key = str(rule.get('subclass_key', '')).strip()
        if not class_key or not subclass_key:
            raise ValueError('请提供有效的类别与亚类代码。')
        subclass_name = str(rule.get('subclass_name') or f"{class_key} {subclass_key}").strip()
        tname = str(rule.get('tname') or class_key).strip()
        group = str(rule.get('group') or 'Glycerophospholipids').strip()
        fa_chain = max(1, min(4, int(rule.get('fa_chain', 2))))

        base_structure = (rule.get('base_structure') or '').strip()
        if not base_structure:
            backbone = rule.get('base_backbone', 'glycerol')
            if backbone == 'glycerol':
                if fa_chain == 1:
                    base_structure = "${R1}OCC(O)CO"
                elif fa_chain == 3:
                    base_structure = "C(O${R1})C(O${R2})CO${R3}"
                elif fa_chain == 4:
                    base_structure = "C(O${R1})C(COP(=O)(O)OCC(O)COP(=O)(O)OCC(O${R3})CO${R4})O${R2}"
                else:
                    base_structure = "${R1}OC(CO${R2})COP(=O)(O)O"
            elif backbone == 'sphingoid':
                base_structure = "${R1}C(O)C(CO)NC(=O)${R2}"
            elif backbone == 'sterol':
                base_structure = "C1CC2C3CCC4=CC(=O)CCC4(C)C3CCC2(C)C1O${R1}"
            else:
                base_structure = "${R1}O"

        min_c = int(rule.get('chain_carbon_min', 10))
        max_c = int(rule.get('chain_carbon_max', 60))
        min_u = int(rule.get('chain_unsaturation_min', 0))
        max_u = int(rule.get('chain_unsaturation_max', 12))

        targets_xml = []
        directions = ['r', 'l', 'r', 'l']
        for i in range(1, fa_chain + 1):
            d = directions[(i - 1) % 4]
            targets_xml.append(f'      <substituentTarget siteKey="R{i}" baseKey="FA{i}" direction="{d}" />')

        adducts = [a.strip() for a in rule.get('adducts', []) if a.strip()]
        if not adducts:
            adducts = ['+H']
        adducts_xml = ';'.join(adducts)

        products_xml = []
        evidence_xml = []
        mandatory_ions = []

        for pi in rule.get('diagnostic_ions', []):
            pkey = str(pi.get('name', '')).strip()
            if not pkey: continue
            cat = pi.get('category', 'C0')
            level = int(pi.get('level', 1))
            charge = int(pi.get('charge', 1))
            ion_filter = pi.get('ion_filter')
            raw_expr = pi.get('expression', '')
            expr = self._format_ion_expression(raw_expr)
            filter_attr = f' ionFilter="{ion_filter}"' if ion_filter else ''
            products_xml.append(f'      <productIon productKey="{pkey}" category="{cat}" level="{level}" charge="{charge}"{filter_attr}>{expr}</productIon>')
            if pi.get('mandatory'):
                mandatory_ions.append(pkey)

        cleavage = rule.get('chain_cleavage', {})
        if cleavage.get('carboxylate_neg'):
            for i in range(1, fa_chain + 1):
                if i % 2 == 1:
                    products_xml.append(f'      <productIon productKey="R{i}-H" category="C1" level="2" charge="-1" ionFilter="-H">${{R{i}}}O + $FM{{H-1}}</productIon>')
                else:
                    products_xml.append(f'      <productIon productKey="R{i}-H" category="C1" level="2" charge="-1" ionFilter="-H">O${{R{i}}} + $FM{{H-1}}</productIon>')
        if cleavage.get('neutral_loss_pos') and fa_chain >= 2:
            products_xml.append(f'      <productIon productKey="NL[R1]" category="C1" level="2" charge="1" ionFilter="+H,+NH4">OC(CO${{R2}})CO + $FM{{H-1 O-1}}</productIon>')
            products_xml.append(f'      <productIon productKey="NL[R2]" category="C1" level="2" charge="1" ionFilter="+H,+NH4">${{R1}}OC(CO)CO + $FM{{H-1 O-1}}</productIon>')

        if mandatory_ions:
            evidence_xml.append(f'    <evidenceCondition requiredAll="{",".join(mandatory_ions)}" />')

        return f"""<lipidIonCondition classKey="{class_key}" tname="{tname}" group="{group}" site="0" fa-chain="{fa_chain}" subclassKey="{subclass_key}" subclassName="{subclass_name}">
    <baseStructure type="SMILES">{base_structure}</baseStructure>
    <baseModification />
    <substituentCondition minSumCNum="{min_c}" maxSumCNum="{max_c}" minSumUNum="{min_u}" maxSumUNum="{max_u}">
{chr(10).join(targets_xml)}
    </substituentCondition>
    <adductIonCondition>{adducts_xml}</adductIonCondition>
    <productIonCondition>
{chr(10).join(products_xml)}
    </productIonCondition>
{chr(10).join(evidence_xml)}
  </lipidIonCondition>"""

    def _sync_custom_library(self, custom_rules: list):
        if not custom_rules:
            with self.store.connection() as db:
                db.execute("DELETE FROM rule_preferences WHERE key='active_library'")
            default = self.register_rule_library()
            catalog = self.rule_catalog(default['library_sha256'])
            return default, catalog

        tree = ET.parse(str(self.settings.library_path))
        root = tree.getroot()
        custom_ids = set()
        for r in custom_rules:
            ck = r['class_key'].strip()
            sk = r['subclass_key'].strip()
            custom_ids.add((ck, sk))

        # If a custom rule has the same (class, subclass) as a built-in rule, replace it seamlessly
        to_remove = []
        for lic in root.findall('lipidIonCondition'):
            ck = (lic.attrib.get('classKey') or '').strip()
            sk = (lic.attrib.get('subclassKey') or '').strip()
            if (ck, sk) in custom_ids:
                to_remove.append(lic)
        for lic in to_remove:
            root.remove(lic)

        for r in custom_rules:
            xml_str = self._generate_rule_xml(r)
            el = ET.fromstring(xml_str)
            root.append(el)

        merged_xml = self._user_rules_dir() / 'merged_library.xml'
        tree.write(merged_xml, encoding='utf-8', xml_declaration=True)

        data = self.register_rule_library(path=merged_xml, custom_identities=custom_ids)
        catalog = self.rule_catalog(data['library_sha256'])
        with self.store.connection() as db:
            db.execute("INSERT OR REPLACE INTO rule_preferences VALUES('active_library', ?)", (encode(data),))
        return data, catalog

    def create_custom_rule(self, **rule_data):
        class_key = str(rule_data.get('class_key', '')).strip()
        subclass_key = str(rule_data.get('subclass_key', '')).strip()
        if not class_key or not subclass_key:
            raise ValueError('规则类别（Class Key）与亚类（Subclass Key）不能为空。')
        rule_data['class_key'] = class_key
        rule_data['subclass_key'] = subclass_key
        rule_data['custom'] = True
        rule_data['created_at'] = now()

        # Validate generating XML first
        self._generate_rule_xml(rule_data)

        rules = self.list_custom_rules()['custom_rules']
        updated = [r for r in rules if not (r.get('class_key') == class_key and r.get('subclass_key') == subclass_key)]
        updated.append(rule_data)
        self._save_custom_rules(updated)

        data, catalog = self._sync_custom_library(updated)
        new_rule = next((r for r in catalog['rules'] if r['class_key'] == class_key and r['subclass_key'] == subclass_key), None)
        return {
            'success': True,
            'rule': rule_data,
            'rule_id': new_rule['rule_id'] if new_rule else None,
            'catalog': catalog,
            'library_sha256': data['library_sha256']
        }

    def delete_custom_rule(self, class_key, subclass_key):
        class_key = str(class_key).strip()
        subclass_key = str(subclass_key).strip()
        rules = self.list_custom_rules()['custom_rules']
        updated = [r for r in rules if not (r.get('class_key') == class_key and r.get('subclass_key') == subclass_key)]
        if len(updated) == len(rules):
            raise ValueError(f'未找到自定义规则：{class_key}/{subclass_key}')
        self._save_custom_rules(updated)
        data, catalog = self._sync_custom_library(updated)
        return {
            'deleted': True,
            'catalog': catalog,
            'library_sha256': data['library_sha256']
        }
