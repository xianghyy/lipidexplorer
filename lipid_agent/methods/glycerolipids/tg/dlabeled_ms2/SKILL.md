---
name: TG Dlabeled FA MS2 Identification
description: Expert verification method for Triradylglycerols Dlabeled FA (18:1(d7)) under ordinary-MS2.
---

# TG Dlabeled FA Ordinary-MS2 Method

## 1. 结构与物理碎裂公理 (Structural & Fragmentation Axioms)
`TG Dlabeled FA` 为同位素内标三酰基甘油 (Triradylglycerol Deuterium-labeled Fatty Acyl)，结构为 `${R1}OCC(CO${R2})O${R3}`，其中 R2 为末端标记 7 个重氢原子的油酸酰基 (d7, `18:1(d7)` / `18:1-d7`，化学式 $C_{18} H_{27} D_7 O_2$，中性质量 $289.2811$ Da)，R1 与 R3 为非标记脂肪酰基 (如 15:0, 16:0, 18:0, 18:1 等)。

- **母离子模式**:
  - $[M+NH4]^+$ (ESI 正离子模式下主导母离子)
  - $[M+H]^+$
  - $[M+Na]^+$
- **特征同位素位移 (+7.0439 Da) 脂酰正离子**:
  - 未标记 18:1 脂酰正离子 $[18:1\text{-CO}]^+$ 为 $m/z\ 265.2531$。
  - 重氢标记 18:1(d7) 脂酰正离子 $[18:1(d7)\text{-CO}]^+$ 精确质荷比为 $m/z\ 272.2971$。
  - 非标记 R1/R3 脂酰正离子 $[R_i\text{-CO}]^+$ (如 15:0 对应 $m/z\ 239.2375$, 16:0 对应 $m/z\ 253.2526$)。
- **特征单中性丢失 (脂肪酸中性丢失形成二酰甘油碎片)**:
  - 从 $[M+NH4]^+$ 脱氨脱水并丢失 18:1(d7) 脂肪酸 $[M+NH4 - 18:1(d7)\text{COOH} - NH3]^+$ (`NL[R2]`, `M-R2OH`)：生成未标记二酰甘油脱水离子 $[DG(R1/R3)-H_2O+H]^+$。
  - 丢失非标记脂肪酸 R1 或 R3 $[M+NH4 - R_i\text{COOH} - NH3]^+$ (`NL[R1]`, `NL[R3]`, `M-R1OH`, `M-R3OH`)：生成含 18:1(d7) 的重氢标记二酰甘油残基离子。
  - 双脂肪酸中性丢失：丢失 R1 与 R3 生成重氢标记单酰甘油核心离子 $[18:1(d7)\text{-MG}-H_2O+H]^+ = m/z\ 346.3338$。
  - 脱氨峰 $[M+NH4 - NH3]^+$ = $[M+H]^+$ (`NL[NH3]`) 与脱水峰 $[M+H - H_2O]^+$ (`M-OH`)。
- **假阳性鉴别与物理排他性**:
  - **抗未标记 TG 假阳性**: 未标记 TG 释放 $m/z\ 265.2531$，无 $272.2971$。
  - **抗 DG / MG 假阳性**: DG 仅具 2 条酰基链，MG 仅具 1 条链，母离子质量与碎片图谱显著区别于 TG。
  - **抗 PC/PE 磷脂假阳性**: PC 具有强特征离子 $m/z\ 184.0733$，PE 具有 $NL[141.019]$，TG 绝无磷酸酯极性头基。

## 2. 判定分级标准
- **molecular_species**: 确认重氢同位素标记特征脂酰阳离子 $m/z\ 272.2971$ + 未标记链特征离子/中性丢失 + 脱氨或脱水峰。
- **sum_composition**: 确认重氢同位素标记特征脂酰阳离子 $m/z\ 272.2971$ + 母离子质量一致性。
- **class**: 观测到脱氨或脱水峰及特征中性丢失。
