---
name: cl-ether-ms2
description: Executable cardiolipin ether and plasmalogen MS2 decision graph over identity-verified physical evidence.
---

# 心磷脂醚脂与缩醛心磷脂 MS2 候选复核方法规范

## 适用范围
- **脂质大类**：Glycerophospholipids (甘油磷脂)
- **脂质类别**：CL (心磷脂)
- **结构子类**：
  - `monoalkyl-monoacyl` (单烷基单酰基心磷脂, 2链)
  - `monoalkenyl-monoacyl` (单烯基单酰基心磷脂, 2链)
  - `alkylacyl-monoacyl` (烷基酰基单酰基心磷脂, 3链)
  - `alkenylacyl-monoacyl` (烯基酰基单酰基心磷脂, 3链)
  - `alkylacyl-diacyl` (烷基酰基二酰基心磷脂, 4链)
  - `alkenylacyl-diacyl` (烯基酰基二酰基心磷脂, 4链)
  - `monoalkyl-diacyl` (单烷基二酰基心磷脂, 3链)
  - `monoalkenyl-diacyl` (单烯基二酰基心磷脂, 3链)
  - `aldehyde monoalkyl-diacyl` (醛基单烷基二酰基心磷脂, 3链)
  - `carboxylic monoalkyl-diacyl` (羧基单烷基二酰基心磷脂, 3链)
- **XML 规则绑定**：XML Ordinals 155, 156, 158, 159, 161, 162, 163, 164, 167, 170 (Table Ordinals 156, 157, 159, 160, 162, 163, 164, 165, 168, 171)

## 物理公理与碎裂准则
1. **$sn-1$ 醚键不裂解公理**：$sn-1$ 位的烷基醚键或烯醚键在碰撞诱导解离下不脱落游离羧酸根阴离子 $[R_1COO]^-$（即 `R1-H`）。若证据中出现声称 $sn-1$ 醚链直接产生羧酸根的解释，视为物理矛盾一票否决。
2. **酯键羧酸根与质量平衡闭环**：负离子模式（$[-H]^-$ 与 $[-2H]^{2-}$）下酯键断裂释放游离羧酸根阴离子 $[R_2COO]^-$、$[R_3COO]^-$、$[R_4COO]^-$。结合母离子质量守恒或磷脂酸骨架碎片 $[PA(R_1/R_2)-H]^-$ 确认 $sn-1$ 醚链。
3. **心磷脂骨架特征离子诊断**：负离子模式下特征头基/骨架碎片包括磷酸根离子 $m/z\ 78.959$（`PO3`）、完全脱酰基骨架离子（`M-4FA+3H2O-H`）；正离子模式下特征中性丢失磷酸 $NL[H_3PO_4]$。
4. **禁止过度声明**：普通碰撞诱导解离质谱在无严格同位素内标校准前，严禁宣称心磷脂 4 个链位点立体异构几何排列。
