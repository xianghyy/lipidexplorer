---
name: vae-retinyl-ester-ms2
description: Review and adjudicate VAE (Retinyl fatty acid esters) ordinary MS2 candidates, resolve retinyl cation and acylium ions, and enforce single-acyl retinoid physical axioms.
---

# VAE 视黄醇脂肪酸酯 (Retinyl Esters) 普通 MS2 复核方法

## 方法概述
本方法基于 `libraryadd.xml` 规则库（XML Ordinal 337，`VAE`，`subclassKey="retinyl_esters"`，`subclassName="Retinyl fatty acid esters"`），针对普通 CID/HCD MS2 实验谱图对视黄醇酯（维生素 A 酯）候选物进行可审计证据复核与候选排序裁决。

## 核心科学机制与判定逻辑
1. **单酰基视黄醇酯物理公理 (Single-Acyl Retinoid Physical Axiom)**:
   - 视黄醇酯分子由视黄醇骨架（$\text{C}_{20}\text{H}_{29}\text{O}-$，多烯共轭异戊二烯体系）与单个脂肪酸链（$\text{R}_1\text{COO}-$）通过羧酸酯键连接组成（`fa-chain = 1`）。
   - 分子只包含一条酰基链。**绝对禁止报告任何 sn-立体异构位点（如 sn-1/sn-2）**。支持结构水平为分子物种级（如 `VAE 16:0`、`VAE 18:1`）。
2. **视黄醇阳离子（Retinyl+）特征裂解基峰**:
   - 在低能 CID/HCD 正离子模式（ESI+，如 $[M+H]^+$）下，酯键发生极易发生的异裂，多烯醇氧键断裂产生高度共轭共振稳定的视黄醇碳正离子（Retinyl Cation）：
     - `Retinyl+`: $m/z\ 269.2264$ ($[\text{C}_{20}\text{H}_{29}]^+$)，为特征诊断基峰。
     - 中性丢失产物 `NL[FA]`（$[M+H-FA]^+$，同样对应 $m/z\ 269.2264$）。
3. **脂肪酰基碳正离子（Acylium Ion）与酰基链明确鉴定**:
   - 酯键裂解的互补产物为游离酰基碳正离子：
     - `R1-H2O`: 对应 $[\text{R}_1\text{CO}]^+$（如软脂酸酯产生 $m/z\ 239.2369$，油酸酯产生 $m/z\ 265.2526$）。
     - 该离子直接确证酯化在视黄醇上的特定脂肪酰基碳链长度与不饱和度。
4. **同分异构体仲裁与跨类竞争公理**:
   - 当视黄醇酯与同标称质量的甘油二酯 (DG)、神经酰胺 (Cer)、蜡酯 (WE) 或甾醇酯发生质量重叠与候选冲突时：
     - 检出高信噪比诊断离子 $m/z\ 269.2264$（`Retinyl+`）且无磷脂/鞘脂特征头基离子时，VAE 直接击败同质量竞争候选。
     - 若未检出特征 `Retinyl+` 碎片，系统严格禁止虚假推翻上游候选，保留不确定性（`retain_ambiguity`）。
5. **在位候选保护规则 (Incumbent Preservation)**:
   - 挑战候选必须在成对证据对抗中击败现任 Top 1（`challenger_defeated_engine == True`），才能触发重排序（`recommend_rerank`）。
   - 若引擎 Top 1 已为符合要求的真阳性 VAE 且未被击败，严格维持 100% 稳定性（Broken = 0）。
