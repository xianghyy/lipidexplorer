---
name: ce-sterol-ester-ms2
description: Review and adjudicate cholesteryl ester (CE) and sterol ester (SE) ordinary MS2 candidates, verify characteristic sterol core carbocations and single-chain fatty acid mass balance, and resolve cross-class competition.
---

# CE 与 SE 甾醇酯普通 MS2 复核方法

## 方法概述
本方法基于 `libraryadd.xml` 规则库中属于甾醇酯（CE 与 SE，覆盖 11 条 XML 规则，如 CE, SE(Zy), SE(St), SE(Si), SE(Cm), CE[D7], SE(Eg), SE(Br), SE(Ds), SE(DeEg) 等），针对普通 CID/HCD MS2 实验谱图对甾醇酯候选物进行可审计证据复核与候选排序裁决。

## 核心科学机制与判定逻辑
1. **固醇核碳正离子指纹 (Sterol Core Carbocation Fingerprint)**:
   - 在正离子模式（+H, +NH4）下，甾醇酯极易脱除脂肪酸中性分子并脱水，形成强特征固醇核心碳正离子 `M-FA` ($[Sterol-H_2O]^+$)。
   - 胆固醇核 (CE): $m/z\ 369.3516$ ($C_{27}H_{45}^+$)。
   - 酵母甾醇核 (SE(Zy)): $m/z\ 367.3360$。
   - 豆甾醇核 (SE(St)): $m/z\ 395.3672$。
   - 谷甾醇核 (SE(Si)): $m/z\ 397.3829$。
   - 菜油甾醇核 (SE(Cm)): $m/z\ 383.3672$。
   - 麦角甾醇核 (SE(Eg)): $m/z\ 379.3360$。
   - 菜子甾醇核 (SE(Br)): $m/z\ 381.3516$。
   - 链甾醇核 (SE(Ds)): $m/z\ 367.3360$。
   - 脱氢麦角甾醇核 (SE(DeEg)): $m/z\ 377.3203$。
2. **单酰链物理公理 (Single-Chain Physical Axiom)**:
   - 甾醇酯分子严格仅由 1 个固醇核与 1 条脂肪酰基链构成（单酯键连接）。
   - 直接碎片证据：酰基离子 `R1-CO` ($[R_1CO]^+$)、质子化游离酸 `[FA+H]+` ($[R_1COOH+H]^+$)。
   - 质量守恒推导：若固醇核确证且前体母离子吻合，依赖单链物理守恒直接推导单酰链，支持分子物种级（`molecular_species`）。
   - 绝对禁止虚构第二条链或分配甘油磷脂二酰基结构。
3. **针对同分异构体中性脂质 (DG / TG / DAP) 竞争候选的仲裁**:
   - 实验数据中大量 CE 候选因标称前体质量重叠，被传统算法误排在甘油二酯 (DG) 或邻苯二甲酸二酯 (DAP) 之后。
   - DG/TG 属于中性甘油酯，完全无法释放 $m/z\ 369.3516$ 等特征固醇核阳离子。
   - 当检出强固醇核阳离子时，仲裁引擎触发 `recommend_rerank`，精准提升 CE 候选至 Top 1。
4. **在位候选保护规则 (Incumbent Preservation)**:
   - 若引擎原始 Top 1 已经为符合物理指纹的 CE/SE 候选，严格予以保留（100% 稳定性，Broken = 0）。
