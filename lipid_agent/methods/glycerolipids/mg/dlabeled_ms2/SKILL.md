---
name: MG Dlabeled FA MS2 Identification
description: Expert verification method for Monoacylglycerols Dlabeled FA (18:1(d7)) under ordinary-MS2.
---

# MG Dlabeled FA Ordinary-MS2 Method

## 1. 结构与物理碎裂公理 (Structural & Fragmentation Axioms)
`MG Dlabeled FA` 为同位素内标单酰基甘油 (Monoacylglycerol Deuterium-labeled Fatty Acyl)，在脂肪酸链末端标记 7 个重氢原子 (d7, `18:1(d7)` / `18:1-d7`)，对应化学式 $C_{21} H_{33} D_7 O_4$。

- **母离子**:
  - $[M+H]^+$: $m/z\ 364.3444$
  - $[M+NH4]^+$: $m/z\ 381.3710$
- **特征同位素位移 (+7.0439 Da) 脂酰离子**:
  - 未标记 18:1 脂酰正离子 $[R_1\text{-CO}]^+$ 为 $m/z\ 265.2531$。
  - 重氢标记 18:1(d7) 脂酰正离子 $[R_1(d7)\text{-CO}]^+$ 精确质荷比为 $m/z\ 272.2971$。
  - 质子化游离酸峰 $[R_1(d7)\text{-COOH}+H]^+$ 为 $m/z\ 290.3076$。
- **脱水与加合物特征中性丢失**:
  - 脱水峰 $[M+H - H_2O]^+$ (`M-OH`): $m/z\ 346.3338$。
  - 二次脱水峰 $[M+H - 2H_2O]^+$: $m/z\ 328.3233$。
  - 铵根加合物脱水 $[M+NH4 - H_2O]^+$: $m/z\ 363.3604$。
  - 铵根加合物脱氨 $[M+NH4 - NH3]^+$ = $[M+H]^+$: $m/z\ 364.3444$。
  - 甘油骨架残基: $m/z\ 75.0446$ ($[C_3H_7O_2]^+$) 与 $m/z\ 93.0552$ ($[C_3H_9O_3]^+$)。
- **假阳性鉴别与物理排他性**:
  - **抗未标记 MG(18:1) 假阳性**: 未标记 MG(18:1) 母离子为 $m/z\ 357.3005$，碎片为 $m/z\ 265.2531$，而 `MG Dlabeled FA` 严格具备 +7.0439 Da 质谱同位素位移。
  - **抗 LPC/LPE 假阳性**: LPC 具有极强的磷酸胆碱头基离子 $m/z\ 184.0733$，而 MG 严格无磷，质谱中绝无 $184.0733$ 强峰。
  - **抗二酰基 DG 假阳性**: DG 具有两条酰基链，质荷比显著高于单酰基 MG 且能释放双链碎片。

## 2. 判定分级标准
- **molecular_species**: 确认重氢同位素标记特征脂酰阳离子 $m/z\ 272.2971$ + 脱水峰或完整母离子。
- **sum_composition**: 确认重氢标记母离子质量一致性 + 甘油脱水特征。
- **class**: 观测到特征单酰甘油脱水离子。
