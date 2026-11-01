---
name: tocopherol-ms2
description: Review and adjudicate Tocopherol (alpha, gamma, delta) ordinary MS2 candidates, resolve chroman ring methylation patterns, and enforce non-acyl lipid physical axioms.
---

# Tocopherol 生育酚 (VitE) 普通 MS2 复核方法

## 方法概述
本方法基于 `libraryadd.xml` 规则库（XML Ordinals 288, 289, 290，分别对应 `alpha-Tocopherol`, `gamma-Tocopherol`, `delta-Tocopherol`，subclassKey="tocopherol"），针对普通 CID/HCD MS2 实验谱图对维生素 E / 生育酚家族候选物进行可审计证据复核与候选排序裁决。

## 核心科学机制与判定逻辑
1. **非酰基脂质物理公理 (Non-Acyl Lipid Physical Axiom)**:
   - 生育酚分子由 6-羟基色原烷（Chroman）环和饱和植基（Phytyl）类异戊二烯侧链通过 C-C 键直接相连，分子内无任何羧酸酯或酰胺键（`fa-chain = 0`）。
   - **绝对禁止报告任何脂肪酰基链、sn-立体位点、双键位置或几何构型**。
2. **色原烷醇环（Chroman）特征裂解与甲基取代位移**:
   - 在低能 CID/HCD 下，色原烷芳香环发生逆 Diels-Alder 类似碎裂或杂环开裂，生成高度特征且丰度极高的 Chroman 核心碎片离子：
     - **$\alpha$-生育酚（三甲基取代，$\text{C}_{29}\text{H}_{50}\text{O}_2$）**:
       - ESI+ 模式 `Chroman+H`: $m/z\ 165.0910$ ($[\text{C}_{10}\text{H}_{13}\text{O}_2]^+$)
       - ESI- 模式 `Chroman-H`: $m/z\ 163.0764$ ($[\text{C}_{10}\text{H}_{11}\text{O}_2]^-$)
     - **$\gamma$-生育酚（二甲基取代，$\text{C}_{28}\text{H}_{48}\text{O}_2$）**:
       - ESI+ 模式 `Chroman+H`: $m/z\ 151.0754$ ($[\text{C}_9\text{H}_{11}\text{O}_2]^+$)（净少一个 $\text{CH}_2$，负位移 14.0156 Da）
       - ESI- 模式 `Chroman-H`: $m/z\ 149.0608$ ($[\text{C}_9\text{H}_9\text{O}_2]^-$)
     - **$\delta$-生育酚（单甲基取代，$\text{C}_{27}\text{H}_{46}\text{O}_2$）**:
       - ESI+ 模式 `Chroman+H`: $m/z\ 137.0597$ ($[\text{C}_8\text{H}_9\text{O}_2]^+$)（负位移 28.0313 Da）
       - ESI- 模式 `Chroman-H`: $m/z\ 135.0452$ ($[\text{C}_8\text{H}_7\text{O}_2]^-$)
3. **同分异构体仲裁与跨类竞争公理**:
   - $\alpha, \gamma, \delta$ 异构体严格依靠各自专属的 Chroman 质荷比与前体质量协同裁决。
   - 当与同标称质量的游离脂肪酸 (FA) 二聚体、蜡酯 (WE)、甘油酯 (DG) 或神经酰胺 (Cer) 发生冲突时，特异性 Chroman 碎片是驱逐竞争对手的核心判据。
   - 若未检出特征 Chroman 碎片，系统禁止无据推翻上游候选，严格保留不确定性（`retain_ambiguity`）。
4. **在位候选保护规则 (Incumbent Preservation)**:
   - 挑战候选必须在一对一直接对抗中击败第 1 候选，才能触发 `recommend_rerank`。
   - 若引擎 Top 1 为符合要求的生育酚且未被击败，严格维持 100% 稳定性（Broken = 0）。
