---
name: tg-aldehyde-ms2
description: Review and adjudicate aldehyde-triradylglycerol (TG aldehyde / TG(CHO)) ordinary MS2 candidates, resolve isobaric competition against phospholipids and ceramides, and establish chain-level structure support.
---

# TG 醛基甘油三酯 (TG(CHO)) 普通 MS2 复核与裁决方法

## 方法概述
本方法基于 `libraryadd.xml` 规则库（XML Ordinal 24, classKey="TG", subclassKey="aldehyde"），针对普通 CID/HCD MS2 实验谱图对醛基三酰甘油 (TG(CHO)) 候选物进行可审计证据复核与候选排序裁决。

## 核心科学机制与判定逻辑
1. **类别与前体门禁 (Class & Precursor Gating)**:
   - 依赖加合物特征母核脱水及脱氨：
     - 正模式：$[M+NH_4-NH_3-H_2O]^+$ (`M-OH`), $[M+NH_4-NH_3]^+$ (`NL[NH3]`), $[M+H-H_2O]^+$ (`M-OH`)。
     - 负模式：$[M-H]^-$ (`M-H`), $[M-H-H_2O]^-$ (`M-H-H2O`)。
   - 严格物理峰去重（基于 `peak_index` 或精确质荷比），杜绝同一物理信号重复计分。

2. **三链碎裂机制与醛基特异性**:
   - 包含两条常规脂肪酰链（$R_1, R_2$）和一条氧化醛基截断链（$R_3$，如 9-oxononanoate 9:0-CHO）。
   - 低碰撞能量 CID 产生特征性中性丢失：
     - 单链中性丢失形成的特征二酰甘油碎片：$[M+NH_4-R_1COOH-NH_3]^+$ (`M-R1OH`), $[M+NH_4-R_2COOH-NH_3]^+$ (`M-R2OH`), $[M+NH_4-R_3(CHO)COOH-NH_3]^+$ (`M-R3OH`)。
     - 双链中性丢失形成的特征单酰甘油碎片：`MG(R1)-OH`, `MG(R2)-OH`, `MG(R3)-OH` 以及 `NL[R1-R2]`, `NL[R1-R3]`, `NL[R2-R3]`。

3. **针对同分异构体竞争类别的裁决**:
   - **对抗磷脂竞争者 (PG / PC / PE / BisMePG)**：
     - 磷脂候选若缺乏其特征极性头基离子（如 PG 的 NL 172 或 $m/z$ 173，PC 的 $m/z$ 184），则不能击败具备多酰基中性丢失支持的 `TG(CHO)`。
   - **对抗甘油二酯 (DG diacyl)**：
     - DG 仅有两条链，缺乏第三条醛基链。在三链中性丢失明显时，确立 `TG(CHO)`。
   - **对抗神经酰胺 (Cer / HexCer)**：
     - 缺乏长链碱基 LCB（$m/z$ 264.269, 282.280 等）特征的神经酰胺予以否定。

4. **在位候选保护规则 (Incumbent Preservation)**:
   - 严格执行 Group A 稳定性公理：若引擎 Top1 为符合要求的 `TG(CHO)` 且具备前体与碎片支持，维持 100% 稳定性。
