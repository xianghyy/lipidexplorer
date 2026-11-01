---
name: pim-acyl-ms2
description: Executable Acyl-PIM (Ac2PIM1, Ac2PIM2, Ac3PIM2, Ac4PIM2) phosphatidylinositol mannosides MS2 decision graph over identity-verified physical evidence.
---

# Acyl-PIM 磷脂酰肌醇甘露糖苷族 MS2 候选复核方法规范

## 适用范围
- **脂质大类**：Glycerophospholipids (甘油磷脂 - 复杂糖磷脂类)
- **脂质类别**：
  - `Ac2PIM1` (二酰基单甘露糖苷, Phosphatidylinositol monomannosides, 2 链)
  - `Ac2PIM2` (二酰基双甘露糖苷, Phosphatidylinositol dimannosides, 2 链)
  - `Ac3PIM2` (三酰基双甘露糖苷, Triacyl phosphatidylinositol dimannosides, 3 链)
  - `Ac4PIM2` (四酰基双甘露糖苷, Tetraacyl phosphatidylinositol dimannosides, 4 链)
- **XML 规则绑定**：XML Ordinals 263 (Ac2PIM1), 264 (Ac2PIM2), 265 (Ac3PIM2), 266 (Ac4PIM2) (Table Ordinals 263, 264, 265, 266)

## 物理公理与碎裂准则
1. **肌醇甘露糖苷极性糖骨架公理**：
   - 负离子模式下特征开裂脱落肌醇磷酸根阴离子 $m/z\ 241.011$ (`C6 H10 O8 P1` / $cIP^-$) 与甘露糖基-肌醇磷酸阴离子 $m/z\ 403.064$ (`C12 H20 O13 P1` / $Man\text{-}cIP^-$)；
   - 正离子模式下特征甘油二酯骨架碎片 (`DAG+H`) 与脱氨前体离子 ($M+H$)。
2. **多酰基化学计量学守恒与质量平衡**：
   - 依据分子定义分别匹配 $R_1COO^-, R_2COO^-, R_3COO^-, R_4COO^-$ 羧酸根离子；
   - 当仅一条脂肪酰链未被直接检测到，而其余链与母离子质量、甘露糖磷酸头基确证相符时，允许基于质量平衡守恒推导（Mass balance inference）单条缺失链。
3. **化学对称结构判定例外（Axiom 3）**：当存在同质脂肪酸链（如两条或多条相同酰基链）时，单条物理特征峰可同时确证对称位点，禁止误降级。
4. **禁止过度声明**：普通碰撞诱导解离质谱严禁宣称 $sn$ 立体异构位点或糖苷键立体化学异构。
