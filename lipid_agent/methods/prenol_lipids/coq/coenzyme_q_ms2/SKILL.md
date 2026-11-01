---
name: coq-coenzyme-q-ms2
description: Review and adjudicate Coenzyme Q (CoQ) ordinary MS2 candidates, establish isoprene unit count, and resolve ambiguities against high-mass lipid competitors.
---

# CoQ 辅酶 Q 普通 MS2 复核方法

## 方法概述
本方法基于 `libraryadd.xml` 规则库（XML Ordinal 193, classKey="CoQ", subclassKey="Coenzyme Q"），针对普通 CID/HCD MS2 实验谱图对辅酶 Q (CoQ, 如 CoQ6-CoQ10) 候选物进行可审计证据复核与候选排序裁决。

## 核心科学机制与判定逻辑
1. **苯醌极性核心诊断离子 (Benzoquinone Diagnostic Fingerprint)**:
   - 核心诊断离子：`C10H13O4` ($m/z\ 197.081$, 2,3-二甲氧基-5-甲基-1,4-苯醌共振稳定碳正离子，极高丰度基峰)。
   - 延伸诊断离子：`C13H15O4` ($m/z\ 235.097$, 苯醌环连接第一个异戊二烯单元碎裂碎片)。
   - 在正离子模式（+H 或 +NH4）下，苯醌核心裂解是 CoQ 类别鉴定的必要充分证据。
2. **多聚异戊二烯链侧链证据 (Polyprenyl Chain Evidence)**:
   - 异戊二烯烃类碎片：`C8H13` ($m/z\ 109.101$) 与 `C11H17` ($m/z\ 149.132$)，表征异戊二烯五碳链重复单元断裂。
   - 苯醌环中性丢失：`M-Q` ($[M+H-Q]^+$) 与 `M-Q+NH4` ($[M+NH_4-Q]^+$)，直接确证聚异戊二烯侧链的完整分子量。
   - 加合物特征离子：`NL[NH3]` ($[M+NH_4-NH_3]^+ = [M+H]^+$)。
3. **针对高质荷比竞争类别 (TG, DG, PC, PE, Cer) 的仲裁公理**:
   - 辅酶 Q 分子量较高（如 CoQ10 MW 863.34 Da, CoQ9 MW 795.28 Da），常在未靶向脂质组学中与甘油三酯 (TG)、甘油二酯 (DG) 或高碳数磷脂发生同标称质量冲突。
   - 竞争者（TG/DG/PC/Cer）在 CoQ 谱图中缺乏多酰基中性丢失或胆碱/乙醇胺极性头基支持；而 CoQ 的 $m/z\ 197.081$ 特征峰确证其真阳性，在竞争仲裁中完胜虚假甘油酯/磷脂候选物。
4. **在位候选保护规则 (Incumbent Preservation)**:
   - 挑战候选必须在一对一直接对比中明确击败第 1 候选，才能触发 `recommend_rerank`。
   - 若引擎 Top1 为符合要求的 CoQ 且未被击败，严格维持 100% 稳定性。
