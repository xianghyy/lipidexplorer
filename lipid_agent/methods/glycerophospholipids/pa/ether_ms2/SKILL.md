---
name: pa-ether-ms2
description: Executable PA ether and plasmalogen MS2 decision graph over identity-verified physical evidence.
---

# PA 醚脂与缩醛磷脂 MS2 候选复核方法规范

## 适用范围
- **脂质大类**：Glycerophospholipids (甘油磷脂)
- **脂质类别**：PA (磷脂酸)
- **结构子类**：`alkyl-acyl` (1-烷基,2-酰基, PA(O-)), `alkenyl-acyl` (1-烯基,2-酰基, PA(P-)), `EtherPA`
- **XML 规则绑定**：XML Ordinals 121, 122 (Table Ordinals 122, 123)

## 物理公理与碎裂准则
1. **$sn-1$ 醚键不裂解公理**：$sn-1$ 位的烷基醚键或烯醚键在碰撞诱导解离下不脱落游离羧酸根阴离子 $[R_1COO]^-$（即 `R1-H`）。若证据中出现声称 $sn-1$ 醚链直接产生羧酸根的解释，视为物理矛盾一票否决。
2. **$sn-2$ 羧酸根与质量平衡闭环**：负离子模式下 $sn-2$ 酯键断裂产生强烈的游离羧酸根阴离子 $[R_2COO]^-$（`R2-H`）。结合母离子质量守恒或脱水丢失酯链产生的醚脂脱水溶血碎片 $[LPA(R_1)-H_2O-H]^-$ 确认 $sn-1$ 链。
3. **甘油磷酸特征离子诊断**：负离子模式下特征头基/骨架碎片包括磷酸根离子 $m/z\ 78.959$（`PO3`）与完全去酰基骨架 $m/z\ 152.995$（`M-FA1-FA2+H2O-H` / `C3H6O5P`）；正离子模式下特征中性丢失磷酸 $NL[97.977\ \text{Da}]$（`M-H3PO4`）、加钠磷酸加合物 $m/z\ 120.966$（`(PA)+Na`）与中性丢失磷酸铵 $NL[115.003\ \text{Da}]$（`NL[NH4+H2PO4]`）。
4. **禁止过度声明**：普通碰撞诱导解离质谱在无严格同位素内标校准前，严禁宣称 $sn$ 立体异构位点。
