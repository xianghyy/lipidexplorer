---
name: fahfa-hydroxy-fatty-acid-ester-ms2
description: Executable FAHFA (hydroxy fatty acid esters) MS2 decision graph over identity-verified physical evidence.
---

# FAHFA 羟基脂肪酸酯 MS2 候选复核方法规范

## 适用范围
- **脂质大类**：Fatty Acyls (脂肪酰类)
- **脂质类别**：`FAHFA` (羟基脂肪酸酯 / 支链脂肪酸羟基脂肪酸酯)
- **结构子类**：`hydroxy fatty acid esters`
- **XML 规则绑定**：XML Ordinal 5 (classKey: `FAHFA`, subclassKey: `hydroxy fatty acid esters`)

## 物理公理与碎裂准则
1. **双链支链酯物理公理（Two-Chain Branched Ester Axiom）**：FAHFA（如 PAHSA、OAHSA）是由一个长链脂肪酸通过酯键连接在另一个羟基脂肪酸的羟基位置形成的内源性生物活性脂质，分子严格拥有两条酰链（R1 酯化脂肪酰基与 R2 羟基脂肪酸骨架），绝不允许解释为三链甘油酯（如 TG、TG-EST）或单链游离脂肪酸（FA/OxFA）。
2. **负离子模式与特征羧酸根断裂（ESI- 核心准则）**：在 ESI- 模式下以 $[M-H]^-$ 或 $[M+HCOO]^-$ 为主：
   - 产生酯化脂肪酸羧酸根阴离子 $[R_1COO]^-$（`R1-H`，如软脂酸根 $m/z\ 255.23$）；
   - 产生羟基脂肪酸羧酸根阴离子 $[HFA-H]^-$（`R2+O-H` / `M-H-R1`，如羟基硬脂酸根 $m/z\ 299.26$）；
   - 产生羟基脂肪酸脱水中性丢失产物 $[HFA-H_2O-H]^-$ / $[M-H-R_1COOH]^-$（`NL[R1COOH]-H`，如脱水羟基硬脂酸根 $m/z\ 281.25$）。
3. **正离子模式碎裂（ESI+ 辅助准则）**：
   - 产生酰基阳离子 $[R_1-CO]^+$（`R1-CO`）、质子化脂肪酸 $[FA(R_1)+H]^+$ 以及脱水羟基脂肪酸离子 $[HFA(R_2)-H_2O+H]^+$（加铵时生成）。
4. **跨大类排他性准则**：
   - 严禁含有磷酸胆碱（PC/SM 184）、磷酸乙醇胺（PE 140/196）、磷脂酸（PA）等极性头基，亦无鞘氨醇长链碱基（d18:1 264.27）。
   - 若候选池中存在将 FAHFA 误判为同分异构/同质量的 OxFA（氧化脂肪酸）、TG（甘油三酯）或 PEth（磷脂酰乙醇），而谱图中真实检出脂肪酸羧酸根与羟基脂肪酸羧酸根/脱水特征峰，但完全缺失 OxFA 羟基特异位置重排离子或甘油骨架中性丢失时，仲裁引擎坚决纠偏支持 FAHFA。
5. **禁止过度声明（Forbidden Claims）**：常规低能 CID 严禁武断指定羟基取代的具体碳位点（如 5-PAHSA 与 9-PAHSA 需要保留分子物种级 `FAHFA 16:0/18:0` 或 `FAHFA 16:0_18:0`，除非拥有标准品比对与保留时间校准），严禁声明顺反异构或双键位点。
