---
name: oxfa-ms2
description: Executable Oxidized Fatty Acids (OxFA) MS2 decision graph over identity-verified physical evidence.
---

# 氧化脂肪酸 (OxFA) MS2 候选复核方法规范

## 适用范围
- **脂质大类**：Fatty Acyls (脂肪酰类)
- **脂质类别**：OxFA (氧化脂肪酸谱系)
- **结构子类**：涵盖 175 个全量细分子类（Hydroxy, Epoxy, Oxo/Keto, Hydroperoxy, Dicarboxylic, Resolvin, Protectin, Maresin, Lipoxin, Prostaglandin, Thromboxane, Leukotriene 等）
- **XML 规则绑定**：XML Ordinals 343 至 517（共 175 条规则）

## 物理公理与碎裂准则
1. **单链物理公理**：氧化脂肪酸由单一脂肪链直接氧化修饰衍生而成，严格仅含一条游离/氧化主链（R1）。严禁虚构 $sn-2$ 链或多链结构；若候选物声称包含多条链直接一票否决。
2. **特征氧化中性丢失与质量位移**：
   - 羟基/过氧基诱导的特征梯级脱水：$-H_2O\ (-18.0106\ \text{Da})$、$-2H_2O\ (-36.0211\ \text{Da})$、$-3H_2O$；
   - 羧酸根特异性脱二氧化碳：$-CO_2\ (-43.9898\ \text{Da})$；
   - 复合级联丢失：$-[H_2O+CO_2]\ (-62.0004\ \text{Da})$、$-[2H_2O+CO_2]\ (-80.0110\ \text{Da})$；
   - 羰基特异性丢失：$-CO\ (-27.9949\ \text{Da})$。
3. **氧化位点特异性诊断碎片**：单链在特定羟基/羰基/环氧位置诱导的 $\alpha/\beta$ 键断裂产生高特异性烷基/烯基碎片（如 5-HETE 的 $m/z\ 115$，12-HETE 的 $m/z\ 179$，15-HETE 的 $m/z\ 219$，13-HODE 的 $m/z\ 171$，9-HODE 的 $m/z\ 203$ 等）。分子物种级（`molecular_species`）判定必须同时满足特征氧化丢失与位点诊断碎片。
4. **禁止过度声明与保留立体异构歧义**：普通高分辨 CID/HCD 二级质谱在缺乏手性色谱柱或手性同位素内标分离时，无法物理区分对映对（$R/S$ 构型）或双键几何顺反构型，结构层级严格止步于分子物种级（`molecular_species`），在 `forbidden_claims` 中明确声明禁止宣称立体化学与双键构型。
5. **跨大类闭环纠错**：当中性脂质（TG/DG/MG）或未氧化游离脂肪酸（FA）因前体质量相近误占 Top 1 时，OxFA 引擎基于特定氧化断裂碎片触发 `recommend_rerank`，纠偏重排。
