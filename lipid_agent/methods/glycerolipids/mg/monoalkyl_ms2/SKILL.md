---
name: mg-monoalkyl-ms2
description: Review and adjudicate monoalkylglycerol (MG monoalkyl / MG(O-)) ordinary MS2 candidates, resolve isobaric competition against OxFA and Cer, and establish chain-level structure support.
---

# MG 单烷基甘油醚 (MG(O-)) 普通 MS2 复核与裁决方法

## 方法概述
本方法基于 `libraryadd.xml` 规则库（XML Ordinal 13, classKey="MG", subclassKey="monoalkyl"），针对普通 CID/HCD MS2 实验谱图对单烷基甘油醚 (MG(O-)) 候选物进行可审计证据复核与候选排序裁决。

## 核心科学机制与判定逻辑
1. **类别与前体门禁 (Class & Precursor Gating)**:
   - 依赖加合物特征母核脱水及脱氨：
     - 正模式：$[M+H-H_2O]^+$ (`M-OH`), $[M+NH_4-NH_3-H_2O]^+$ (`M-OH`), $[M+NH_4-NH_3]^+$ (`MG(R1)NH3`), $[M+H-2H_2O]^+$ (`M-2H2O`)。
     - 负模式：$[M-H]^-$ (`M-H`), $[M-H-H_2O]^-$ (`M-H-H2O`)。
   - 严格物理峰去重（基于 `peak_index` 或精确质荷比），杜绝同一物理信号重复计分。

2. **单烷基醚链碎片证据与物理公理**:
   - 物理公理：sn-1 烷基醚键为饱和醚键，非酯键，在 CID 下**不产生游离脂肪酸根 $[R_1COO]^-$**。
   - 链特征：烷氧基碎片 $[R_1O]^-$ 或烷基碳正离子序列 $[R_1]^+$ 以及烃基碎片序列 ($C_5-C_{18}$)。

3. **针对同分异构体 OxFA 与 Cer 等竞争类别的裁决**:
   - **负离子模式对抗 OxFA（羟基/酮基氧化脂肪酸）**：
     - `MG(O-)` 与 `OxFA` 具有完全相同的分子式（如 `MG(O-15:2)` 与 `OxFA(10-keto_stearic_acid)` 均为 $C_{18}H_{34}O_3$）。
     - 物理公理：真实的氧化脂肪酸在低碰撞能 CID 下必定发生特定碳位点诱导的 $\alpha/\beta$ 键断裂，释放位置特异性醛/羧酸根碎片。
     - 若候选 OxFA 仅匹配了通用的 $[M-H]^-$ 和脱水 $[M-H-H_2O]^-$，完全缺乏位点特异性碎片，则该 OxFA 为过度注释假阳性，剥夺其 Top-1 资格并纠偏为 `MG(O-)`。
   - **正离子模式对抗 Cer（神经酰胺）/ SPB（鞘氨醇碱）**：
     - 神经酰胺必须具备鞘氨醇长链碱基（LCB, 如 d18:1, d18:0, t18:0）特征碎片（$m/z$ 264.269, 282.280, 252.269 等）。
     - 若缺乏 LCB 特征碎片，则否定 Cer 假说，确立 `MG(O-)` 的单烷基醚甘油骨架归属。

4. **在位候选保护规则 (Incumbent Preservation)**:
   - 严格执行 Group A 稳定性公理：若引擎 Top1 为符合要求的 `MG(O-)` 且无反向否定证据，严格维持 Top-1 排序（100% 保持率）。
