---
name: DG Dlabeled FA MS2 Identification
description: Expert verification method for Diradylglycerols Dlabeled FA (18:1(d7)) under ordinary-MS2.
---

# DG Dlabeled FA Ordinary-MS2 Method

## 1. 结构与物理碎裂公理 (Structural & Fragmentation Axioms)
`DG Dlabeled FA` 为同位素内标二酰基甘油 (Diradylglycerol Deuterium-labeled Fatty Acyl)，结构为 `${R1}OCC(CO)O${R2}`，其中 R2 为末端标记 7 个重氢原子的油酸酰基 (d7, `18:1(d7)` / `18:1-d7`，化学式 $C_{18} H_{27} D_7 O_2$，中性质量 $289.2811$ Da)，R1 为非标记脂肪酰基 (如 15:0, 15:1, 16:0, 18:0, 18:1 等)。

- **母离子模式**:
  - $[M+H]^+$
  - $[M+NH4]^+$
  - $[M+Na]^+$
- **特征同位素位移 (+7.0439 Da) 脂酰正离子**:
  - 未标记 18:1 脂酰正离子 $[18:1\text{-CO}]^+$ 为 $m/z\ 265.2531$。
  - 重氢标记 18:1(d7) 脂酰正离子 $[18:1(d7)\text{-CO}]^+$ 精确质荷比为 $m/z\ 272.2971$。
  - 非标记 R1 脂酰正离子 $[R_1\text{-CO}]^+$ (如 15:0 对应 $m/z\ 239.2375$, 15:1 对应 $m/z\ 237.2218$)。
- **特征脂肪酸中性丢失与单酰甘油核心**:
  - 中性丢失 18:1(d7) 脂肪酸 $[M+H - 18:1(d7)\text{COOH}]^+$ (`M-R2OH`): 生成非标记 R1 单酰基甘油脱水离子 $[R_1\text{-MG}-H_2O+H]^+$ (如 15:0 对应 $m/z\ 299.2580$)。
  - 中性丢失 R1 脂肪酸 $[M+H - R_1\text{COOH}]^+$ (`M-R1OH`): 生成重氢标记单酰基甘油脱水离子 $[18:1(d7)\text{-MG}-H_2O+H]^+ = m/z\ 346.3338$ (对所有 DG(R1/18:1(d7)) 均为恒定诊断峰)。
  - 脱水峰 $[M+H - H_2O]^+$ (`M-OH`) 与脱氨峰 $[M+NH4 - NH3]^+$ (`NL[NH3]`)。
  - 甘油骨架残基: $m/z\ 75.0446$ ($[C_3H_7O_2]^+$) 与 $m/z\ 93.0552$ ($[C_3H_9O_3]^+$)。
- **假阳性鉴别与物理排他性**:
  - **抗未标记 DG(R1/18:1) 假阳性**: 未标记 DG 碎片为 $m/z\ 265.2531$，而 `DG Dlabeled FA` 严格具备 +7.0439 Da 同位素位移碎片 $m/z\ 272.2971$。
  - **抗 PC/LPC/PE/LPE 假阳性**: PC 具有强特征离子 $m/z\ 184.0733$，PE 具有 $NL[141.019]$，DG 绝无磷酸酯极性头基。
  - **抗 TG 假阳性**: TG 具有 3 条酰基链，释放 3 个特征脂肪酸中性丢失。
  - **抗单酰基 MG Dlabeled 假阳性**: MG Dlabeled 仅有单条链，缺失 R1 链特异性碎片及双链质量守恒。

## 2. 判定分级标准
- **molecular_species**: 确认重氢同位素标记特征脂酰阳离子 $m/z\ 272.2971$ + R1 链特征离子/中性丢失 + 甘油脱水或脱氨峰。
- **sum_composition**: 确认重氢同位素标记特征脂酰阳离子 $m/z\ 272.2971$ + 母离子质量一致性。
- **class**: 观测到甘油骨架特征或脱水/脱氨特征。
