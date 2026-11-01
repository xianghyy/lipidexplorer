---
name: pme-peth-ether-ms2
description: Executable PMe and PEth ether and plasmalogen MS2 decision graph over identity-verified physical evidence.
---

# PMe 与 PEth 磷脂酰甲醇/乙醇醚脂与缩醛磷脂 MS2 候选复核方法规范

## 适用范围
- **脂质大类**：Glycerophospholipids (甘油磷脂)
- **脂质类别**：PMe (磷脂酰甲醇), PEth (磷脂酰乙醇)
- **结构子类**：`alkyl-acyl` (1-烷基,2-酰基, PMe/PEth(O-)), `alkenyl-acyl` (1-烯基,2-酰基, PMe/PEth(P-)), `EtherPMe`, `EtherPEth`
- **XML 规则绑定**：XML Ordinals 182, 183 (PMe), 188, 189 (PEth) (Table Ordinals 183, 184, 189, 190)

## 物理公理与碎裂准则
1. **$sn-1$ 醚键不裂解公理**：$sn-1$ 位的烷基醚键或烯醚键在碰撞诱导解离下不脱落游离羧酸根阴离子 $[R_1COO]^-$（即 `R1-H`）。若证据中出现声称 $sn-1$ 醚链直接产生羧酸根的解释，视为物理矛盾一票否决。
2. **$sn-2$ 羧酸根与质量平衡闭环**：负离子模式下 $sn-2$ 酯键断裂产生强烈的游离羧酸根阴离子 $[R_2COO]^-$（`R2-H`）。结合母离子质量守恒或磷脂酰醇特征丢失骨架碎片 $[LPEt(R_1)-H]^-$ / $[LPA(R_1)-H]^-$ 确认 $sn-1$ 链。
3. **醇磷酸特征离子诊断**：负离子模式下特征头基/骨架碎片包括甲醇磷酸根碎片 $m/z\ 110.985$（`PMe-Head`）、甘油甲醇磷酸 $m/z\ 167.011$（`GPMe-H3O`）、乙醇磷酸根 $m/z\ 125.000$（`PEth-Head`）与甘油乙醇磷酸 $m/z\ 181.026$（`GPEth-H3O`）；正离子模式下特征中性丢失醇磷酸（`NL[PMe]` $NL\ 112.000\ \text{Da}$, `NL[PEth]` $NL\ 126.015\ \text{Da}$）。
4. **禁止过度声明**：普通碰撞诱导解离质谱在无严格同位素内标校准前，严禁宣称 $sn$ 立体异构位点。
