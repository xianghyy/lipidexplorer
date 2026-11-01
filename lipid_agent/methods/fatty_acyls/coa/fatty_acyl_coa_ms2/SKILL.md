---
name: coa-fatty-acyl-coa-ms2
description: Executable CoA (fatty acyl CoAs) MS2 decision graph over identity-verified physical evidence.
---

# CoA 脂酰辅酶 A MS2 候选复核方法规范

## 适用范围
- **脂质大类**：Fatty Acyls (脂肪酰类)
- **脂质类别**：`CoA` (脂酰辅酶 A / Fatty acyl CoAs)
- **结构子类**：`fattyAcylCoAs`
- **XML 规则绑定**：XML Ordinal 6 (库内 `lipidIonCondition` 序号 6，classKey: `CoA`, subclassKey: `fattyAcylCoAs`)

## 物理公理与碎裂准则
1. **单链高能硫酯物理公理（Single-Chain Thioester Axiom）**：脂酰辅酶 A 是脂肪酸活化与 $\beta$-氧化、脂质合成的核心代谢底物，分子由单一脂肪酰链通过高能硫酯键连接到辅酶 A（CoA-SH）的巯基上。分子严格拥有一条脂肪酰链（R1，`fa-chain: 1`），绝不允许解释为双链或三链结构。
2. **正离子模式与辅酶 A 骨架特征指纹峰（ESI+ 核心准则）**：在 ESI+ 模式下主要以 $[M+H]^+$ 存在：
   - **$m/z\ 428.037$ 指纹峰**：腺苷-3',5'-二磷酸去水阳离子 $[ADP - H_2O + H]^+$（`C10 H16 O10 N5 P2`），是所有脂酰辅酶 A 最典型、最通用的标志骨架碎片；
   - **$m/z\ 136.062$ 腺嘌呤峰**：质子化腺嘌呤阳离子 $[Adenine + H]^+$（`C5 H6 N5`）；
   - **泛酰巯基乙胺碎片群**：$m/z\ 261.127$（`C11 H21 O3 N2 S1`）、$m/z\ 159.059$（`C6 H11 N2 O1 S1`）、$m/z\ 177.070$（`C6 H13 O2 N2 S1`）与 $m/z\ 303.138$（`C13 H23 N2 O4 S1`）。
3. **脂肪酰链特征中性丢失（Chain Indication by Neutral Loss）**：
   - 特征性丢失脱磷酸辅酶 A 核心产生 $\Delta m = 507.039\ \text{Da}$（`NL[C16 H30 O14 N5 P3]`）中性丢失，直接生成保留脂肪酰链 R1 的特征碎片 $[M+H - 507]^+$；
   - 产生中性丢失 $\Delta m = 427.029\ \text{Da}$（`NL[C10 H16 N5 O13 P3]`）。
4. **跨大类排他性准则**：
   - 脂酰辅酶 A 分子量较大（一般在 $m/z\ 700 \sim 1200$），分子中绝不含磷脂极性头基（PC 184/86, PE 140 等）或鞘氨醇长链碱基（d18:1 264）。若竞争候选物缺失关键证据，而 CoA 候选检出 $m/z\ 428.037$ 或 $507\ \text{Da}$ 中性丢失，仲裁引擎支持 CoA。
5. **禁止过度声明（Forbidden Claims）**：常规低能 CID 严禁声明双键具体碳位点与顺反立体几何构型，严禁指定 sn 位点。
