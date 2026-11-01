---
name: mg-monoacyl-ms2
description: Review and adjudicate monoacylglycerol (MG) ordinary MS2 candidates, distinguish from Ether-DG and Cer competitors, and establish chain-level structure support.
---

# MG 单酰基甘油普通 MS2 复核方法

## 方法概述
本方法基于 `libraryadd.xml` 规则库（XML Ordinal 12, classKey="MG", subclassKey="monoacyl"），针对普通 CID/HCD MS2 实验谱图对单酰甘油 (MG) 候选物进行可审计证据复核与候选排序裁决。

## 核心科学机制与判定逻辑
1. **类别与前体门禁 (Class & Precursor Gating)**:
   - 依赖加合物特征中性丢失（如 $[M+NH_4-NH_3]^+$, $[M+H-H_2O]^+$）。
   - 严格物理峰去重（基于 `peak_index` 或精确质荷比），杜绝同一物理信号重复计分。
2. **单酰链碎片证据**:
   - 酰基离子：`R1-OH` (Category `C1`, $[R_1CO]^+$)。
   - 羧酸根负离子：`R1-H` (Category `C1`, $[R_1COO]^-$)。
   - 特征中性丢失：`NL[R1]`, `NL[R1-H+NH4]`, `NL[R1-H+Na]`。
   - 过滤非特异性低质荷比通用烃类碎片 ($C_n H_m^+$，如 $C_5H_7, C_6H_9, C_7H_{11}$ 等 22 种烃类离子)。
3. **针对同分异构体 Ether-DG 及 Cer 等竞争类别的裁决**:
   - 实验数据中超过 84% 的 MG 假阴性/误识别归因于同标称/精确质量的醚型甘油二酯 (Ether-DG / alkyl-acyl / alkenyl-acyl DG) 干扰。
   - Ether-DG 理论上必须具备双链结构（烷基/烯基醚链 + 脂肪酸酯链）。在 MG 谱图中，虚假 Ether-DG 仅依靠共享的水脱除峰或虚假短链噪声匹配，完全缺乏真实醚链的覆盖。
   - MG 单链结构与前体/类别产物吻合，在同分异构体判定中确立压倒性结构支持。
4. **在位候选保护规则 (Incumbent Preservation)**:
   - 挑战候选必须在一对一直接对比中明确击败第 1 候选，才能触发 `recommend_rerank`。
   - 若引擎 Top1 为符合要求的 MG 且未被击败，严格维持 100% 稳定性。
