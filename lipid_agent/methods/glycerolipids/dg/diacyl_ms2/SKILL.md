---
name: dg-diacyl-ms2
description: Review and adjudicate diacylglycerol (DG) ordinary MS2 candidates, distinguish from TG competitors, and establish chain-level structure support.
---

# DG 二酰基甘油普通 MS2 复核方法

## 方法概述
本方法基于 `libraryadd.xml` 规则库（XML Ordinal 16, classKey="DG", subclassKey="diacyl"），针对普通 CID/HCD MS2 实验谱图对二酰甘油 (DG) 候选物进行可审计证据复核与候选排序裁决。

## 核心科学机制与判定逻辑
1. **类别与前体门禁 (Class & Precursor Gating)**:
   - 依赖加合物特征中性丢失（如 $[M+NH_4-NH_3]^+$, $[M+H-H_2O]^+$）。
   - 严格物理峰去重（基于 `peak_index` 或精确质荷比），杜绝同一物理信号重复计分。
2. **链特异性碎片证据**:
   - 单酰基甘油样中性丢失：`M-R1OH`, `M-R2OH` (Category `C01`, $m/z > 120$)。
   - 酰基离子：`R1-OH`, `R2-OH` (Category `C1`, $m/z > 120$)。
   - 过滤非特异性低质荷比烃类碎片 ($m/z < 150$, $C_n H_m^+$) 与通用骨架碎片。
3. **互补链推导 (Composition Balance Inference)**:
   - 对于双酰基脂质，若前体总碳/双键守恒一致，且直接观测到 1 条有效链，另一条链可通过互补平衡推导。
4. **针对三酰甘油 (TG) 等竞争类别的裁决**:
   - 实验数据中超过 90% 的 DG 假阴性/误识别归因于 TG 候选干扰。
   - TG 要求 3 条脂肪酰链完整覆盖。若竞争 TG 仅命中虚假短链或缺乏 3 链证据，而 DG 具备明确前体吻合及二酰链支持，DG 确立直接胜利。
5. **在位候选保护规则 (Incumbent Preservation)**:
   - 挑战候选必须在一对一直接对比中明确击败第 1 候选，才能触发 `recommend_rerank`。
   - 若引擎 Top1 为符合要求的 DG 且未被击败，严格维持 100% 稳定性。
