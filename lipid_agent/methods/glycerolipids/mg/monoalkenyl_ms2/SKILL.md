---
name: mg-monoalkenyl-ms2
description: Review and adjudicate monoalkenylglycerol (MG monoalkenyl / MG(P-) / Plasmenyl-MG) ordinary MS2 candidates, resolve isobaric competition against OxFA and Cer, and establish chain-level structure support.
---

# MG 单烯基甘油醚 (MG(P-) / Plasmenyl-MG) 普通 MS2 复核与裁决方法

## 方法概述
本方法基于 `libraryadd.xml` 规则库（XML Ordinal 14, classKey="MG", subclassKey="monoalkenyl"），针对普通 CID/HCD MS2 实验谱图对单烯基甘油醚 (MG(P-)) 候选物进行可审计证据复核与候选排序裁决。

## 核心科学机制与判定逻辑
1. **类别与前体门禁 (Class & Precursor Gating)**:
   - 依赖加合物特征母核脱水及脱氨：
     - 正模式：$[M+H-H_2O]^+$ (`M-OH`), $[M+NH_4-NH_3-H_2O]^+$ (`M-OH`), $[M+NH_4-NH_3]^+$ (`MG(R1)NH3`), $[M+H-2H_2O]^+$ (`M-2H2O`)。
     - 负模式：$[M-H]^-$ (`M-H`), $[M-H-H_2O]^-$ (`M-H-H2O`)。
   - 严格物理峰去重（基于 `peak_index` 或精确质荷比），杜绝同一物理信号重复计分。

2. **单烯基醚链碎片证据与物理公理**:
   - 物理公理：sn-1 烯基醚键为酸敏感乙烯醚键（Vinyl ether），非酯键，在 CID 下**不产生游离脂肪酸根 $[R_1COO]^-$**。
   - 链特征：烯氧基碎片或烯基碳正离子序列以及烃基碎片序列 ($C_5-C_{18}$)。

3. **针对同分异构体 OxFA 与 Cer 等竞争类别的裁决**:
   - **负离子模式对抗 OxFA（羟基/酮基氧化脂肪酸）**：
     - `MG(P-)` 与特定 `OxFA` 具有完全相同的同标称/精确分子式（如 `MG(P-15:2)` 与 `OxFA(13-keto-9Z-octadecenoic_acid)` 等）。
     - 物理公理：真实的氧化脂肪酸在低碰撞能 CID 下必定发生特定碳位点诱导的 $\alpha/\beta$ 键断裂，释放位置特异性醛/羧酸根碎片。
     - 若候选 OxFA 仅匹配了通用的 $[M-H]^-$ 和脱水 $[M-H-H_2O]^-$，完全缺乏位点特异性碎片，则该 OxFA 为过度注释假阳性，剥夺其 Top-1 资格并纠偏为 `MG(P-)`。
   - **正离子模式对抗 Cer（神经酰胺）/ SPB（鞘氨醇碱）/ NAGABA**：
     - 神经酰胺必须具备鞘氨醇长链碱基（LCB, 如 d18:1, d18:0, t18:0）特征碎片（$m/z$ 264.269, 282.280, 252.269 等）。
     - 若缺乏 LCB 特征碎片，则否定 Cer 假说，确立 `MG(P-)` 的单烯基醚甘油骨架归属。

4. **在位候选保护规则 (Incumbent Preservation)**:
   - 严格执行 Group A 稳定性公理：若引擎 Top1 为符合要求的 `MG(P-)` 且无反向否定证据，严格维持 Top-1 排序（100% 保持率）。
