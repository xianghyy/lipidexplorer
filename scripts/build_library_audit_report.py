#!/usr/bin/env python3
"""Build a reviewable, evidence-linked report from the read-only audit outputs."""
import csv
import hashlib
import html
import json
from collections import Counter, defaultdict
from pathlib import Path
from lxml import etree as ET
from audit_library_coverage import ROOT, write_csv

OUT = ROOT / 'LipidExplorer/docs/validation/library_20260930'
LIB = ROOT / 'libraryadd.xml'
MSDIAL_REV = '9ee32dd241ebdd00f7afdc78f2aa03a3b077bd29'
MSDIAL = f'https://github.com/systemsomicslab/MsdialWorkbench/blob/{MSDIAL_REV}/src/Common/CommonStandard/'
CLASSIFICATION = 'https://www.lipidmaps.org/data/classification/LM_classification.php'
CER_NOMENCLATURE = 'https://lipidmaps.org/lipid_nomenclature/sphingolipids/ceramide'
LIPIDMS = 'https://github.com/maialba3/LipidMS/blob/main/R/idFunctionsNeg.R'

def read(name):
    return json.loads((OUT / (name + '.json')).read_text())

def save(name, rows):
    (OUT / (name + '.json')).write_text(json.dumps(rows, ensure_ascii=False, indent=2), encoding='utf-8')
    if isinstance(rows, list):
        write_csv(OUT / (name + '.csv'), rows)

root = ET.parse(str(LIB))
rules = root.findall('.//lipidIonCondition')
inventory, summary, standards = read('inventory'), read('summary'), read('standard_comparison_summary')
assert hashlib.sha256(LIB.read_bytes()).hexdigest() == summary['sha256'], 'Library changed since audit'

findings = []
def finding(code, priority, status, title, numbers, evidence, effect, action, sources='本地 XML / 实际引擎输出'):
    findings.append(dict(id=code, priority=priority, status=status, title=title,
        rule_numbers=numbers, xml_lines=[rules[n-1].sourceline for n in numbers],
        evidence=evidence, impact=effect, proposed_action=action, sources=sources))

finding('D01','P0','已确认','FAHFA 的 M+Na 表达式残缺',[5],
    '表达式为 O +；引擎生成 m/z 18.01001610。代表结构的 M+Na 应为 559.46968124。',
    '错误目标仍能被容错求值，XML 能加载不能证明碎片正确。',
    '用完整 FAHFA 结构及明确 Na 加合重建表达式；对未完成的表达式增加拒绝机制。')
finding('D02','P0','已确认','TG/carboxylic 的 M-H 表达式残缺',[25],
    '表达式以 + 结尾；代表产物 914.75801882，高于对应前体 913.75019379，差 1.00782503 Da。',
    '声明的 M-H 没有正确扣除 H，影响匹配。','补全负离子质量项并核对该氧化 TG 子类。')
finding('D03','P0','已确认','5 条糖鞘脂钠离子表达式使用未定义变量',[314,317,318,340,341],
    'LysoHexCer 引用 R2，其余四条引用 R3；这些位点未在各自规则定义。每条规则两种代表结构均未发出该目标。',
    '声明了 M+Na，实际匹配中没有该理论离子。',
    '从各自含糖完整 baseStructure 重建 M+Na；不能仅随意增加占位变量。')
finding('D04','P0','已确认','CDP-DG 的钠离子产物多一个 CH2',[300],
    '产物骨架以 R1OCC(COR2)COP 开始，前体以 R1OC(COR2)COP 开始；M+Na 差 +14.01565006 Da。',
    '前体与其声明的完整分子离子不一致。','统一前体和分子离子骨架。')
finding('D05','P0','已确认','新增 β-羟基 Cer / HexCer 使用了 α-羟基链',[519,520,521,522],
    '均使用 h-FA；该组 leftStructure 为 C(=O)C(O)...，OH 在 α 位。519/520 分别与既有 α-Cer 结构模板相同。',
    'β 类别名称已添加，但其结构并未得到表示。','单独定义正确位置的羟基链，再建立有证据支持的区分规则。',CER_NOMENCLATURE)
finding('D06','P0','已确认','Cer-EBDS/EODS/EOS 与 HexCer-EOS 的酯化位置不符合名称',[524,525,526,527],
    '前三条 R3 接在长链碱的 CO 上，HexCer-EOS 的 R3 接在糖基 CO 上；N-酰基 R2 仍为普通 FA2。Cer-EOS(d18:1/30:0/18:2) 引擎给 C66H125NO4，LMSP02040001 为 C66H125NO5，少一个 O。',
    '不仅影响位置名称，还影响分子式和前体质量；现有条目不能视为这些类别已覆盖。',
    '按 N-酰基 β/ω-OH 酯化重建结构、前体、碎片与命名；分别保留真正的 1-O-acylCer / 糖基酰化类别。',
    CER_NOMENCLATURE+' ; https://www.lipidmaps.org/databases/lmsd/LMSP02040001')
finding('D07','P0','已确认','CerP / SHexCer 的部分鞘氨醇碎片保留了错误的链',[64,72,73],
    '这些规则中 R1=FA2（N-酰基），R2=dFA1（长链碱尾部）；SPH(R1)/SPHP(R1) 表达式保留 R1、删除 R2。',
    '碎片质量随脂肪酰链变化，不能支持其标记的鞘氨醇链鉴定。',
    '先统一链角色，再重写长链碱碎片并校正 ProductKey/C01/C1 标记。')
finding('D08','P1','已确认','部分 dihydro 类别允许非饱和长链碱',[73,340,341],
    '长链碱仍使用包含 d12:0/d12:1/d12:2 等成员的 dFA1；minSumU 限制总双键数，不能限制长链碱本身。',
    'dihydro 与普通类别候选空间重叠，子类标签不可靠。',
    '对长链碱施加单独限制，使用适当的饱和组；不要把总双键限制当作链位点限制。')
finding('D09','P1','已确认不一致，需统一电荷约定','Seminolipid 的 baseStructure 已带负电荷',[32],
    'baseStructure 含 [O-]，其 M-H 直接返回该结构，而前体生成继续应用 -H；两者差 1.00782503 Da。',
    '中性结构与离子结构约定混用；不能只凭标签差异决定补减一个 H。',
    '从中性分子式核定前体与带电片段，再统一整个规则。')
finding('D10','P1','已确认标签/表达式不一致','同一 $AI 被用于不同加合物下的固定碎片',[5,199,207,221,222,250,297,311,312,336,519,520,521,522,523],
    'FAHFA 的 R-H 片段在 +HCOO 下随 $AI 多出 46.005479 Da；β-Cer 的 Sph...-H 亦受甲酸/乙酸加合影响。FC 脱水标签、ASHexCer 脱硫酸标签、Vitamin D 已脱水前体下的再次脱水存在质量命名差异。全部自动 M 标签检查见 issues.csv（37 个样本告警，16 条规则）。',
    '部分是命名错误，部分是目标质量错误，需按产物身份区分。',
    '显式指定碎片自身的加合/去质子化状态；逐项核对，避免把所有 $AI 简单替换为 H。')
finding('D11','P1','标准谱支持的修正候选','Maresin 1 的 diag_250_mar 精确质量需复核',[342],
    '现有 C15H22O3− 为 250.157444；LIPID MAPS 谱 623 的高分辨率峰为 250.1210（39.9% 基峰强度）。C14H18O4− 为 250.121058，与观测吻合，属于候选式。113.0608 与 177.1285 已被当前规则正确覆盖。',
    '现有“250”目标不能解释该标准谱中的 250.1210，差约 146 ppm。',
    '追溯碎裂式并补第二套独立高分辨率证据后再修改；保留已正确的 113/177。',
    'https://www.lipidmaps.org/databases/standardspectraDB/components/lmfa04050001')
finding('D12','P1','覆盖缺口','部分加合物仅生成前体相关离子',[],
    '13 条规则、17 个规则/加合物组合被标记；包括 DGTS/DGTA/LDGTA、NGcGM3、ASM 等的 +Na，和 BA 的 +Na/+HCOO/+CH3COO。详见 precursor_only_paths.csv。',
    '加合物出现在列表中，并不等于具备 MS2 结构鉴定能力。',
    '逐加合物补充有依据的诊断/链片段；证据不足时仅报告可支持的层级。')
finding('D13','P1','软件规则支持的补充候选','CerP 负离子仅有两种不同的磷酸头基质量',[72,73],
    '当前 4 条负离子定义实际只给 PO3−、H2PO4− 两种质量；LipidMS idCerPneg 另有 sphP_M-H 与脂肪酰胺型链片段路线。',
    '目前负离子分支无法据此区分长链碱与 N-酰基组成。',
    '修正链角色后，按来源适用条件补充 SPBP/脂肪酰胺证据；不强制每条链均出现独立峰。',LIPIDMS+'#L4797')
finding('D14','P2','需逐项审查','重复 ProductKey 与不可达定义',[],
    '184 个重复键组涉及 30 条规则；398 个从已声明加合物不可达的定义涉及 76 条规则。部分是保留的 Li/K 分支，不能全算缺陷。',
    '引擎和评级均存在按 ProductKey 建字典的流程，重复键的最后一个定义会用于父级/类别查找。',
    '以“键、加合物、层级、父级”审查冲突；不要把删掉全部重复项当作修复。')
finding('D15','P2','已确认命名歧义','两个氘标记替换基缺少同位素后缀',[481,515],
    'd_HETE_20 下 subKey=20-HETE（含 D6）；d_OxoETE 下 subKey=5-OxoETE（含 D7）。未标记对应规则 404/468 的质量正确。',
    '单靠 subKey 名称会把标记物和未标记物混配。',
    '统一同位素命名并保留结构/分子式校验；标准谱比对已排除此类错误映射。')
finding('D16','P2','结构分辨能力边界','普通 SHexCer 负离子不能凭头基判定两条链',[64],
    '主要为硫酸/硫酸糖头基；MS-DIAL 对应负模式分支也注明可能没有可定义两条链的碎片。',
    '这属于鉴定层级限制，不能据此断言缺少一定会出现的脂肪酸峰。',
    '采用类别或总组成报告；高层级结论需额外离子模式、谱图或其他证据。',MSDIAL+'Lipidomics/MsmsCharacterization.cs#L13535')
finding('D17','P2','需化学校验','醚脂的 R-H 标签可能被当作脂肪酸阴离子',[],
    '醚 MG/DG/TG 的 O-FA 烷基位点用 R1O + H-1 生成单氧片段；其组成不是双氧羧酸根。',
    '形式上的“链覆盖”不能替代对碎片化学身份的核验。',
    '按醚键/酯键分开核查路径和证据等级。')

# Explicit source-to-local name mapping; presence is not validation.
aliases = {
 'BMP':('LBPA','alias_present'), 'PMeOH':('PMe','alias_present'), 'PEtOH':('PEth','alias_present'),
 'NA5HT':('N-acyl serotonin','alias_present'), 'Sph':('SPB/Sphingosine','alias_present'),
 'DHSph':('SPB/Sphinganine','alias_present'), 'PhytoSph':('SPB/phyto-SPH','alias_present'),
 'PE_Cer':('CerPE','alias_present'), 'PI_Cer':('IPC','alias_present'),
 'Cer_ADS':('Cer/acylsphinganines_alpha_hydroxy','alias_present'),
 'Cer_AS':('Cer/acylsphingosines_alpha_hydroxy','alias_present'),
 'Cer_BDS':('Cer/acylsphinganines_beta_hydroxy','template_defect'),
 'Cer_BS':('Cer/acylsphingosines_beta_hydroxy','template_defect'),
 'Cer_NDS':('Cer/acylsphinganines','alias_present'), 'Cer_NS':('Cer/acylsphingosines','alias_present'),
 'Cer_NP':('Cer/phytoceramides','alias_present'), 'Cer_AP':('Cer/phytoceramides_alpha_hydroxy','alias_present'),
 'Cer_EODS':('Cer/Cer-EODS','template_defect'), 'Cer_EOS':('Cer/Cer-EOS','template_defect'),
 'Cer_EBDS':('Cer/Cer-EBDS','template_defect'),
 'Cer_HS':('Cer 的羟基子类；位置定义需逐项对应','partial'),
 'Cer_HDS':('Cer 的羟基子类；位置定义需逐项对应','partial'),
 'Cer_NDOS':('Cer/1-deoxyceramides；需进一步对应长链碱定义','partial'),
 'Cer_ABP':('Cer/phytoceramides_alpha_hydroxy；β-羟基维度需核定','partial'),
 'HexCer_NS':('HexCer/Ceramide monosaccharides','alias_present'),
 'HexCer_NDS':('HexCer/Ceramide monosaccharides_dihydrosphingosine','template_defect'),
 'HexCer_AP':('HexCer/t-Ceramide monosaccharides_alpha_hydroxy','alias_present'),
 'HexCer_HS':('HexCer 的羟基子类；不等于所有 OH 位置均受支持','partial'),
 'HexCer_HDS':('HexCer/Ceramide monosaccharides_dihydrosphingosine_hydroxy','partial'),
 'HexCer_EOS':('HexCer/HexCer-EOS','template_defect'),
 'Vitamin_E':('alpha/gamma/delta-Tocopherol；缺 β 及 tocotrienols','partial'),
 'Vitamin_D':('Vitamin D/calciferols；当前为单一 D3 骨架','partial'),
 'BileAcid':('BA/CA/CDCA/DCA/LCA/UDCA 等','partial'),
 'BRSE':('SE(Br)','alias_present'), 'CASE':('SE(Cm)','alias_present'),
 'SISE':('SE(Si)','alias_present'), 'STSE':('SE(St)','alias_present'),
 'EGSE':('SE(Eg)','alias_present'), 'DEGSE':('SE(DeEg)','alias_present'), 'DSMSE':('SE(Ds)','alias_present'),
 'AHexBRS':('ASG(Br)','alias_present'), 'AHexCAS':('ASG(Cm)','alias_present'),
 'AHexCS':('ASG(Ch)','alias_present'), 'AHexSIS':('ASG(Si)','alias_present'), 'AHexSTS':('ASG(St)','alias_present'),
 'SHex':('SG(Ch/Cm/Si/St/Zy)；需逐甾醇核对','partial'),
 'TG_EST':('TG/TG-EST','alias_present'), 'ST':('FC、植物甾醇等；非全部 steroid','partial'),
 'DG_d5':('DG[D5]','alias_present'), 'TG_d5':('TG[D5]','alias_present'),
 'CE_d7':('CE[D7]','alias_present'), 'Cer_NS_d7':('Cer/acylsphingosines_D7LCB','alias_present'),
}
missing = set('DMEDFA DMEDFAHFA DMEDOxFA NATryA NAAnt PT PBtOH Cer_OS Cer_AH Cer_NH SPE SPEHex SPGHex CSLPHex BRSLPHex CASLPHex SISLPHex STSLPHex CSPHex BRSPHex CASPHex SISPHex STSPHex'.split())
local_names = {r['class_key'] for r in inventory}
mapping = []
with (ROOT/'MS-dial5/src/Common/CommonStandard/Resources/LipidClassProperties.csv').open() as f:
    for row in csv.DictReader(f):
        key = row['LbmClass']
        note = '仅核查名称/结构入口；存在不代表全部链范围、加合物、碎片已验证。'
        if key in {'Undefined','Others','Unknown','SPLASH'}:
            local,status = '', 'not_a_lipid_class'
        elif key in missing:
            local,status = '', 'candidate_missing'
            note = '未发现等价结构入口；新规则需独立确认结构和适用碎片。'
            if key=='NATryA': note += ' NATrp 是 N-酰基色氨酸，不能替代 N-酰基色胺。'
        elif key in aliases:
            local,status = aliases[key]
        elif key.startswith('Ether') and key[5:] in local_names:
            local,status = key[5:]+'/alkyl 或 alkenyl 子类', 'alias_present'
        elif key in local_names:
            local,status=key,'name_present'
            if key in {'CerP','SL','LipidA'}:
                status='partial'; note += ' 见本报告结构/覆盖问题。'
                if key=='SL': note += ' SL 同时被用于 Seminolipid 与 Sulfonolipid，须结合 subclass。'
        else:
            local,status='', 'needs_mapping'
            note='需进一步核对结构或同位素标记位置；不按名称差异直接判定缺失。'
        mapping.append(dict(msdial_class=key,display_name=row['DisplayName'],local_mapping=local,status=status,note=note,
            source=MSDIAL+'Resources/LipidClassProperties.csv'))
save('msdial_class_mapping', mapping)

additions=[]
def add(priority, category, name, state, rationale, approach, source=CLASSIFICATION):
    additions.append(dict(priority=priority,lipid_category=category,candidate_family=name,current_state=state,
        rationale=rationale,evidence_needed=approach,source=source))
add('P1','GP','PT / phosphatidylthreonine','缺少规则','MS-DIAL 有明确正负模式判据。',
    '先验证头基中性丢失及链证据；源码公式对应正模式 NL C4H10NO6P（199.02457），负模式 NL C4H7NO2（101.04768）。源码正模式注释数值与计算式不一致，须重算。',MSDIAL+'Lipidomics/MsmsCharacterization.cs#L2630')
add('P1','FA','NATryA / N-acyl tryptamine','缺少等价结构','现有 NATrp 是另一种头基。',
    '参照 MS-DIAL 的正模式 144.08078 及负模式判据，另核定酰基证据。',MSDIAL+'Lipidomics/MsmsCharacterization.cs#L19516')
add('P1','FA','NAAnt / N-acyl anthranilic acid','缺少规则','MS-DIAL 有负模式识别分支。',
    '源码公式给 anthranilate 136.04040；注释写 120，不能直接复制注释。',MSDIAL+'Lipidomics/MsmsCharacterization.cs#L20084')
add('P1','ST','SPE / SPEHex / SPGHex','缺少规则','甾醇与磷酸头基/糖基的结合物未被普通 SG/ASG 代表。',
    '逐骨架验证头基及甾醇产物；SPEHex/SPGHex 已有 MS-DIAL 分支。',MSDIAL+'Lipidomics/MsmsCharacterization.cs#L20113')
add('P1','ST','甾醇糖苷-LPA / 甾醇糖苷-PA','缺少规则','对应 MS-DIAL 的 CSLPHex 等 5 个 LPA 类及 CSPHex 等 5 个 PA 类。',
    '逐一映射甾醇核心、糖基、磷脂连接和链数，避免简单复制 ASG。',MSDIAL+'Resources/LipidClassProperties.csv')
add('P1','GP','NAPE（三酰基）','当前只有 LNAPE / GPNAE','现有 LNAPE 为两条酰基，不能覆盖完整 NAPE。','核对 N-酰基和两条 O-酰基的独立证据、负模式失头基路径。')
add('P1','SP','Cer_OS / Cer_AH / Cer_NH / Cer_EOP / Cer_EOH','缺少或未见等价模板','扩展 OH 位置及长链碱类型；先修复已有 EOS/BDS。','用结构与谱图双重验证，不能只换 subclass 名称。',CER_NOMENCLATURE)
add('P1','PR','Dolichol / polyprenol 及其 P、PP','缺少规则','当前 Prenol 仅 CoQ 与三类 tocopherol。','分开醇、单磷酸与焦磷酸头基；验证链重复单元、加合物和同位素分布。')
add('P1','PR','维生素 K1 / menaquinones','缺少规则','萘醌类不能由 CoQ 苯醌模板替代。','按萘醌核心、侧链及实测碎片建立规则。')
add('P1','PR','β-tocopherol / tocotrienols','部分覆盖','已有 α/γ/δ-tocopherol。','补结构家族并控制同分异构体的报告层级。')
add('P2','FA','N-acyl homoserine lactones','缺少专属模板','属于脂肪酰基相关类别。','按内酯头基与酰基证据建规则，并核对水解产物混淆。')
add('P2','FA','rhamnolipids / sophorolipids','缺少专属模板','全生物来源覆盖需要纳入这些糖脂家族。','建立糖组成、连接和酰链范围；通过标准谱限制层级。')
add('P2','FA','脂肪醇 / 脂肪醛','需建立专门入口','通用 FA 酸性模板不能代表所有脂肪酰基官能团。','先核对未衍生化可观测离子；弱电离类可建立条件化衍生化模块。')
add('P2','GL','dialkylglycerols / archaeal ether lipids','缺少相应骨架','已有单醚 MG/DG/TG 不等于双醚或四醚结构。','独立定义支链异戊二烯链、醚连接与实测诊断证据。')
add('P2','GP','PGP / LPGP 及更多醚磷脂组合','未见对应专属规则','扩展微生物/植物磷脂空间。','从准确磷酸头基及结构入手，不按任意头基与链的笛卡尔积扩充。')
add('P2','GP','PBtOH','缺少规则','已有 PMe、PEth。','作为特定实验/外源类别条件化启用，验证丁醇头基路径。',MSDIAL+'Resources/LipidClassProperties.csv')
add('P2','SP','1-deoxymethylceramides / 3-ketoceramides / phosphonosphingolipids','缺少相应专属模板','现有 deoxyCer 和磷酸鞘脂不能代替全部相邻类别。','逐官能团确认分子式和碎片；区分磷酸与膦酸连接。')
add('P2','SP','复杂中性糖鞘脂与植物 GIPC','部分覆盖','Hex2Cer/Hex3Cer、IPC/MIPC 等已存在，但不能自动区分所有糖序列与连接。','增加糖组成/系列信息，糖连接异构体须有额外证据。',CER_NOMENCLATURE)
add('P2','ST','Vitamin D2、羟化 Vitamin D、更多 oxysterols','部分覆盖','Vitamin D 为固定 D3 骨架；广义名称不能代表所有衍生物。','分别核定结构、衍生化条件和类别特异碎片。')
add('P2','ST','甾体激素及其结合物','未见系统覆盖','Sterol 类已有甾醇、胆汁酸等，但未覆盖全部 steroid 家族。','使用针对具体核心的标准谱；不套用游离胆固醇碎片。')
add('P2','PR','游离 retinoids / carotenoids / hopanoids','部分或缺少','已有 retinyl ester，缺少更广泛的类异戊二烯骨架。','优先有稳定可测离子的子类；核对光/氧化异构体影响。')
add('P2','SL','更完整的 saccharolipids','仅一条 LipidA 入口','单一规则不能代表多种酰化数、糖核心及 acyltrehalose 类别。','依据公开分类与标准谱扩展分析覆盖；当前 -2H 分支主要为磷酸头基，链级证据不足。')
add('P2','FA/衍生化','DMEDFA / DMEDFAHFA / DMEDOxFA','缺少衍生化模块','其他衍生化与同位素条目不能替代 DMED 化学。','只在实验确有该衍生化时启用；单独核对反应基团质量与特征离子。',MSDIAL+'Resources/LipidClassProperties.csv')
add('P3','PK','Polyketides 代表性子类','整类无专属规则','八大类覆盖中最明显的空白。','先选有标准谱的结构家族；多样核心更适合谱库与明确分子式约束，不能用一条通用碎片规则覆盖全部。')
save('candidate_rule_additions', additions)

fragment_rows=[]
spectra={x['id']:x for x in read('references/lipidmaps_standards')}
comparisons=read('standard_comparison')
for name, ids, masses, note in [
 ('12-HETE',[466,1699,1700],[203.1806,135.1180,163.1130], '在多个谱图记录复现；尚未证明是位置特异碎片'),
 ('15-HETE',[490,1711],[113.0972,121.1024,203.1805], '优先使用较干净谱图；其他记录有明显非目标组成峰，不据此扩展'),
 ('Maresin 1',[623],[250.1210,246.1626,123.0815,228.1519], 'HCD stepped 20–40–60%；250.1210 需核对现有 diag_250_mar'),
 ('Resolvin D1',[685],[121.0658,135.0815], '单条高分辨率记录提供补充候选；需要独立验证'),
]:
    for mass in masses:
        occurrences=[]
        for sid in ids:
            sp=spectra[sid]; bp=max(float(x['intensity']) for x in sp['spectra'])
            hits=[p for p in sp['spectra'] if abs(float(p['mz'])-mass)<mass*8e-6]
            for hit in hits:
                occurrences.append(dict(spectrum_id=sid,mz=hit['mz'],relative_intensity=float(hit['intensity'])/bp))
        row=next(x for x in comparisons if x['name']==name)
        fragment_rows.append(dict(name=name,rule_number=row['rule_number'],adduct='-H',candidate_mz=mass,
            status='待验证候选，不自动设为 requiredAny',observations=occurrences,conditions=note,
            source='https://www.lipidmaps.org/databases/standardspectraDB/components/'+row['lm_id'].lower()))
save('fragment_candidates',fragment_rows)
save('curated_findings',findings)

paths=[]
seen=set()
for x in read('issues'):
    if x['kind']!='molecular_ions_only':continue
    key=(x['rule_number'],x['adduct'])
    if key in seen:continue
    seen.add(key)
    paths.append({k:v for k,v in x.items() if k not in ('sample','kind')})
save('precursor_only_paths',paths)

# Keep an auditable snapshot of structure identities, without suggesting that
# identical formulae prove identical positional isomers.
structure_rows=[]
for num in [315,317,339,340,341,519,520,521,522,523,524,525,526,527,64,72,73]:
    e=rules[num-1]
    structure_rows.append(dict(rule_number=num,xml_line=e.sourceline,class_key=e.get('classKey'),
        subclass_key=e.get('subclassKey'),base_structure=e.findtext('baseStructure'),
        substituents=[dict(t.attrib) for t in e.findall('.//substituentTarget')]))
save('structure_review',structure_rows)

import audit_library_coverage as audit
db=audit.load_database_condition(str(LIB))
eos_rule=db.lipid_ion_conditions[525]
prep=audit._get_rule_prep(db,eos_rule)
selection={site:next(i for i,o in enumerate(prep.options[site]) if o.sub_key==key)
           for site,key in [('R1','d18:1'),('R2','30:0'),('R3','18:2')]}
adduct=db.adduct_ions['+H']
candidate=audit._candidate_from_selection(rule=eos_rule,prep=prep,selected=selection,adduct=adduct,
    adduct_mass=audit.parse_formula(adduct.formula).exact_mass(),include_formula=True)
ref_formula='C66 H125 N1 O5'
save('critical_examples',dict(cer_eos=dict(rule_number=526,chains=dict(candidate.variables_sub_key),
    library_formula=candidate.formula,library_neutral_mass=candidate.neutral_mass,
    reference_formula=ref_formula,reference_neutral_mass=audit.parse_formula(ref_formula).exact_mass(),
    delta_neutral_mass=candidate.neutral_mass-audit.parse_formula(ref_formula).exact_mass(),
    source='https://www.lipidmaps.org/databases/lmsd/LMSP02040001'),
    h_fa_alpha_example=ET.tostring(root.find('.//substituentGroup[@sgKey="h-FA"]/substituent'),encoding='unicode')))

sources=[
 dict(name='LIPID MAPS classification',url=CLASSIFICATION,scope='分类差距；分类存在不等于已有可靠碎片规则'),
 dict(name='LIPID MAPS ceramide nomenclature',url=CER_NOMENCLATURE,scope='羟基与酯化连接位置'),
 dict(name='LIPID MAPS Standards Spectra DB',url=standards['reference_url'],scope='实际下载 1991 条记录；可用于本次匹配的数据有限',file='references/lipidmaps_standards.json'),
 dict(name='MS-DIAL class inventory',url=MSDIAL+'Resources/LipidClassProperties.csv',scope='本地提交 '+MSDIAL_REV,file=str(ROOT/'MS-dial5/src/Common/CommonStandard/Resources/LipidClassProperties.csv')),
 dict(name='MS-DIAL identification rules',url=MSDIAL+'Lipidomics/MsmsCharacterization.cs',scope='实际阅读 PT、NATryA、NAAnt、SHexCer、甾醇糖结合物等分支；非全部代码已化学校验',file=str(ROOT/'MS-dial5/src/Common/CommonStandard/Lipidomics/MsmsCharacterization.cs')),
 dict(name='LipidMS negative rules',url=LIPIDMS,scope='CerP 等负模式类/链证据路线',file='references/lipidms_idFunctionsNeg.R'),
 dict(name='LipidMS positive rules',url='https://github.com/maialba3/LipidMS/blob/main/R/idFunctionsPos.R',scope='正模式规则对照',file='references/lipidms_idFunctionsPos.R'),
 dict(name='LipidCreator',url='https://github.com/lifs-tools/lipidcreator',scope='官方项目概览，未完成其全部转换表逐条迁移'),
 dict(name='LipidMatch',url='https://secim.ufl.edu/secim-tools/lipidmatch/',scope='官方方法/资源概览，未作为每个新增碎片的直接证据'),
]
for item in sources:
    if item['name'].startswith('LipidMS'):
        item['download_url']='https://raw.githubusercontent.com/maialba3/LipidMS/master/R/'+('idFunctionsNeg.R' if 'negative' in item['name'] else 'idFunctionsPos.R')
    if item.get('file'):
        p=Path(item['file']);p=p if p.is_absolute() else OUT/p
        item['sha256']=hashlib.sha256(p.read_bytes()).hexdigest()
save('sources',sources)
engine_files=['loader.py','precursor_candidate.py','ms2_match.py','formula.py','cli.py','prediction.py']
save('provenance',dict(library_sha256=summary['sha256'],msdial_commit=MSDIAL_REV,
    engine_sha256={s:hashlib.sha256((ROOT/'LipidExplorer'/s).read_bytes()).hexdigest() for s in engine_files},
    scripts_sha256={s:hashlib.sha256((ROOT/'scripts'/s).read_bytes()).hexdigest() for s in ['audit_library_coverage.py','compare_lipidmaps_standards.py','build_library_audit_report.py']}))

def table(rows, fields):
    def cell(x):
        if isinstance(x,(list,dict)):x=json.dumps(x,ensure_ascii=False)
        return html.escape(str(x))
    return '<div class="scroll"><table><thead><tr>'+''.join('<th>'+html.escape(label)+'</th>' for key,label in fields)+'</tr></thead><tbody>'+''.join('<tr>'+''.join('<td>'+cell(row.get(key,''))+'</td>' for key,label in fields)+'</tr>' for row in rows)+'</tbody></table></div>'

group_counts=Counter(x['group'] for x in inventory)
grouptable=table([dict(group=k,count=v) for k,v in group_counts.most_common()],[('group','XML 分组'),('count','规则数')])
findtable=table(findings,[('id','编号'),('priority','优先级'),('status','结论强度'),('title','问题'),('xml_lines','XML 行号'),('evidence','证据'),('impact','影响'),('proposed_action','建议')])
addtable=table(additions,[('priority','优先级'),('lipid_category','类别'),('candidate_family','新增方向'),('current_state','当前状态'),('rationale','依据'),('evidence_needed','落实条件')])
fragtable=table(fragment_rows,[('name','化合物'),('candidate_mz','候选 m/z'),('observations','谱图证据'),('conditions','条件/限制')])
sourceshtml=''.join('<li><a href="'+html.escape(x['url'],quote=True)+'">'+html.escape(x['name'])+'</a>：'+html.escape(x['scope'])+'</li>' for x in sources)
files=['curated_findings.csv','fragment_candidates.csv','candidate_rule_additions.csv','msdial_class_mapping.csv','precursor_only_paths.csv','issues.csv','inventory.csv','paths.csv','targets.csv','standard_comparison.csv','standard_excluded.csv','standard_unmapped.csv','structure_review.json','critical_examples.json','sources.json','provenance.json']
filehtml=''.join('<li><a href="'+s+'">'+s+'</a></li>' for s in files)
doc=f'''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>libraryadd.xml 规则库审查 · 2026-09-30</title>
<style>body{{font:16px/1.65 system-ui,sans-serif;color:#182535;max-width:1280px;margin:32px auto;padding:0 24px;background:#f7f9fc}}h1,h2{{line-height:1.3}}h2{{margin-top:40px;border-bottom:2px solid #dce5ef;padding-bottom:9px}}a{{color:#155eb0}}.card{{background:white;padding:20px 24px;border:1px solid #dce5ef;border-radius:10px;margin:20px 0}}.scroll{{overflow:auto}}table{{border-collapse:collapse;width:100%;font-size:14px;background:white}}th,td{{padding:10px 12px;border:1px solid #dce5ef;text-align:left;vertical-align:top;min-width:85px}}th{{background:#eaf0f8}}td{{max-width:460px;min-width:110px}}code,pre{{background:#eaf0f8;overflow-wrap:anywhere}}pre{{padding:16px;white-space:pre-wrap}}.meta{{color:#536579;font-size:14px}}img{{max-width:100%}}@media print{{body{{max-width:none;background:white}}.scroll{{overflow:visible}}table{{font-size:10px}}td{{min-width:0}}}}</style>
<h1>libraryadd.xml 脂质规则库审查</h1>
<p class="meta">2026-09-30 · 目标：尽可能覆盖各类脂质 · 本次为审查与补全建议，生产 XML 未修改</p>
<div class="card"><strong>结论：存在可复现的结构/表达式错误，也存在碎片与类别覆盖缺口。</strong>
<p>优先修正结构与目标质量，再补充碎片，最后扩展类别。新增条目数量不能作为“全量覆盖”或“碎片闭环”的证明。</p>
<p>本轮扫描 {summary['rule_count']} 条规则、{summary['rule_adduct_pairs']} 个规则/加合物组合、{summary['fragment_definitions']} 条产物定义；用实际引擎求值 {summary['evaluated_rule_adduct_samples']} 个代表结构/加合物样本，记录 {summary['numeric_targets']} 个理论目标。</p>
<p>实验参考使用 LIPID MAPS 导出。名称初配为 478 个谱图/规则组合；经前体与同位素核对后保留 <b>{standards['exactly_mapped_comparisons']} 个组合，来自 {standards['unique_spectra_compared']} 条不同高分辨率谱图、{standards['unique_standard_names']} 个名称、{standards['rules_compared']} 条 OxFA 规则</b>。这些数字不代表鉴定准确率。</p></div>
<nav><a href="#defects">问题清单</a> · <a href="#fragments">碎片候选</a> · <a href="#classes">新增类别</a> · <a href="#limits">范围与限制</a> · <a href="#files">文件与复现</a></nav>
<h2>一、当前库的范围</h2>{grouptable}
<p>XML 的 group 并非严格的 LIPID MAPS 八大类：Retinoids 应结合 PR 理解，衍生化与 phthalates 也不是新的一级脂质类别。未发现 Polyketides 专属规则。Saccharolipids 仅一条入口；Prenol Lipids 仅四条，类别深度明显不足。</p>
<h2 id="defects">二、已确认问题与重点复核项</h2>
<p>P0：先修，影响结构或理论质量。P1：碎片补全、质量标签或较明确的缺口。P2：覆盖/分辨层级与工程一致性审查。每项状态单独标明；自动告警不等于已证明的独立缺陷。</p>{findtable}
<h2 id="fragments">三、哪些碎片值得补</h2>
<p>CerP 的负离子链证据可参考 <a href="{LIPIDMS}#L4797">LipidMS</a>。对于普通 SHexCer，<a href="{MSDIAL}Lipidomics/MsmsCharacterization.cs#L13535">MS-DIAL</a> 也说明负模式可能无法定义两条链，因此应控制报告层级。不能为了“闭环”而机械给每条链添加羧酸根。</p>
<p>以下候选来自实际标准谱与当前引擎目标的差集。12-HETE 的 203.1806/135.1180/163.1130 在三条记录出现；15-HETE 的 113.0972/121.1024/203.1805 在较干净的多条记录出现。同一数据库的多条记录不等于多个独立实验室验证。公共谱图中的杂峰、背景峰不能直接升格为类别必需峰。</p>{fragtable}
<p>Maresin 1 的 250.1210 是优先精确质量复核项；现有 113.0608 与 177.1285 匹配正确。条件见 <a href="https://www.lipidmaps.org/databases/standardspectraDB/components/lmfa04050001">LIPID MAPS 详情页</a>。其他候选的来源链接及相对强度保存在 fragment_candidates.csv。</p>
<figure><img src="standard_spectra_coverage.svg" alt="三个标准谱中已匹配和未匹配的峰"><figcaption>用于定位缺口的标准谱示例：蓝色为当前理论目标可解释峰，橙色为未解释峰。保留 m/z≥80、≥1% 基峰强度、前体±0.02 Da 以外的峰。不能把未解释强度比例当作漏鉴定率。</figcaption></figure>
<h2 id="classes">四、面向所有脂质类别的补全路线</h2>
<p>优先新增 PT、NATryA、NAAnt、甾醇磷脂/糖脂结合物及部分 PR 家族；同时修复 Cer/HexCer 的名义覆盖。MS-DIAL 类别映射逐行记录于 msdial_class_mapping.csv，BMP→LBPA、PMeOH→PMe、PE_Cer→CerPE 等已按别名处理；未将软件名称差异直接算成缺类。</p>{addtable}
<p>这些是待建立或完善的规则家族，不是可立即全部启用的已验证规则。对于结构高度多样的 PK、复杂糖脂和异构体，需要谱库、标准品或其他结构证据与规则配合。</p>
<h2>五、与鉴定程序结合时需注意</h2>
<ol><li>前体候选由结构和加合物生成；产物却单独写表达式，两者必须做独立一致性检查。</li>
<li>ProductKey/parentKey 与 C0/C01/C1/C2 会影响证据解释和评级。当前 cli.py 的评级按键中 R/FA 注释识别位点，表达式保留了哪条链并不能自动纠正写错的键。</li>
<li>重复 ProductKey 在父级和评级字典中可能发生最后项覆盖；需要检查不同加合物与不同层级定义。</li>
<li>OxFA 正模式通用脱水/脱 CO 等证据不应单独支持羟基位置、双键位置或立体异构体结论；有多个 subKey 的规则需核对固定诊断碎片是否适用于每个成员。</li>
<li>新增类别应记录来源、离子模式、加合物、碰撞方式/能量、可支持的鉴定层级。CID/HCD、OAD/EAD/EIEIO 的碎片不能混成无条件规则。</li></ol>
<h2 id="limits">六、检查范围、排除项与限制</h2>
<ul><li>每条规则最多两种合法代表结构；不是全部链长、双键、修饰组合的穷举。静态检查遍历全部产物定义。</li>
<li>标准谱筛选：Orbitrap/QTOF/Exactive 且声明分辨率≥10000；负模式 [M-H]−，FA 类；前体和产物均采用 8 ppm。不能把这部分验证外推到全库 GP/SP 等类别。</li>
<li>1991 条导出记录中 1639 条有数值峰，352 条为图像或其他表示；数值数据主要为 FA，不能因参考导出没有 GP/SP 数值谱就认为这些类不存在标准。</li>
<li>导出文件没有碰撞能量字段；部分网页详情有。Maresin 1 已核对为 stepped HCD 20–40–60%。批量比较尚未按全部仪器/能量分层。</li>
<li>8 个名称映射组合实际为未注明同位素后缀的氘标记物，已排除。另 4 个组合存在参考前体元数据冲突，保存在 standard_excluded.csv；不据此修改 XML。例：19(20)-EpDPE 的现库 C22H32O3 与 LMSD 一致，导出某条记录却写 361.2384。</li>
<li>先前代表结构检查涉及的 15-HETE / 9-HODE 前体差异源于同组其他 subKey（15-HEDE / 9-HOTrE），已排除；真正对应结构质量正确。</li>
<li>184 个重复键组、398 个不可达定义和 37 个 M 标签质量告警均为审查计数，有重叠；并非 619 个独立已证实错误。precursor-only 检查将已登记的分子加合/前体脱水形式归为前体相关离子，边界见脚本。</li>
<li>当前没有用留出标准谱、真实样本和阴性/异构体对照评估修改前后准确率、召回率或假发现率。</li></ul>
<h2>七、建议实施顺序</h2>
<ol><li><b>结构与求值修复：</b>D01–D09；特别先处理 EOS/BDS 和 CerP 链角色。以具体分子式、前体及关键目标作回归基准。</li>
<li><b>已有类别碎片补全：</b>CerP、氧脂重复未解释峰、加合物覆盖；每次补充都注明证据与可支持层级。</li>
<li><b>新增类别：</b>先有成熟参考的 P1 家族，再覆盖植物、微生物、海洋等来源相关的 P2 家族，逐步纳入 PK。</li>
<li><b>独立验证：</b>与开发规则所用谱图分离的标准谱、相近异构体和混合谱评估；依据实际仪器条件决定启用分支。</li></ol>
<h2 id="files">八、产物与复现</h2><ul>{filehtml}</ul>
<pre>cd /data1/xiahy/software
python3 -B scripts/audit_library_coverage.py
python3 -B scripts/compare_lipidmaps_standards.py
python3 -B scripts/build_library_audit_report.py</pre>
<p>原库 SHA-256：<code>{summary['sha256']}</code>。脚本、引擎文件和参考数据摘要见 provenance.json / sources.json。</p>
<h2>参考来源与实际使用深度</h2><ul>{sourceshtml}</ul>
<p class="meta">审查对象是磁盘上的当前 XML。交接文档中的“已修复/全量闭环”结论与此文件的可复现结果不完全一致，应以带哈希的文件及验证产物为准。</p></html>'''
(OUT/'REPORT.html').write_text(doc,encoding='utf-8')

# Export a standard, self-contained scientific figure, using the compared data.
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
fig,axes=plt.subplots(3,1,figsize=(11,8),layout='constrained')
for ax,sid in zip(axes,[466,490,623]):
    row=next(x for x in comparisons if x['spectrum_id']==sid)
    sp=spectra[sid]; bp=max(float(x['intensity']) for x in sp['spectra'])
    retained=[p for p in sp['spectra'] if float(p['mz'])>=80 and float(p['intensity'])>=bp*.01 and abs(float(p['mz'])-float(sp['mz']))>.02]
    matched={float(p['mz']) for p in row['explained_peaks']}
    for peak in retained:
        mz=float(peak['mz']); intensity=float(peak['intensity'])/bp*100
        ax.vlines(mz,0,intensity,color='#176fa8' if mz in matched else '#cc7421',linewidth=1.4)
    unexplained=sorted((p for p in retained if float(p['mz']) not in matched),key=lambda p:float(p['intensity']),reverse=True)[:3]
    for p in unexplained:
        ax.annotate(f"{float(p['mz']):.4f}",(float(p['mz']),float(p['intensity'])/bp*100),xytext=(0,5),textcoords='offset points',fontsize=8,ha='center')
    ax.set_title(f"{row['name']} | LIPID MAPS spectrum {sid} | [M-H]-",loc='left',fontsize=11)
    ax.set_ylabel('Relative intensity (%)');ax.set_ylim(0,max(float(p['intensity'])/bp*100 for p in retained)*1.23)
    ax.set_xlim(80,float(sp['mz'])+5);ax.spines[['top','right']].set_visible(False)
axes[-1].set_xlabel('m/z')
axes[0].legend(handles=[Line2D([0],[0],color='#176fa8',label='Explained by current rules'),Line2D([0],[0],color='#cc7421',label='Unexplained; requires review')],loc='upper right',fontsize=8)
fig.savefig(OUT/'standard_spectra_coverage.svg')
fig.savefig(OUT/'standard_spectra_coverage.pdf')
fig.savefig(OUT/'standard_spectra_coverage.png',dpi=130)
plt.close(fig)
print(json.dumps(dict(report=str(OUT/'REPORT.html'),findings=len(findings),candidate_families=len(additions),fragment_candidates=len(fragment_rows),msdial_mapping_status=dict(Counter(x['status'] for x in mapping))),ensure_ascii=False,indent=2))
