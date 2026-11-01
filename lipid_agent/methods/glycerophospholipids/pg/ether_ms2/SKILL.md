---
name: pg-ether-ms2
description: Executable PG ether and plasmalogen MS2 decision graph over identity-verified physical evidence.
---

# PG 醚脂与缩醛磷脂 MS2 候选复核方法规范

## 适用范围
- **脂质大类**：Glycerophospholipids (甘油磷脂)
- **脂质类别**：PG (磷脂酰甘油)
- **结构子类**：`alkyl-acyl` (1-烷基,2-酰基, PG(O-)), `alkenyl-acyl` (1-烯基,2-酰基, PG(P-)), `EtherPG`
- **XML 规则绑定**：XML Ordinals 114, 115, 238

## 物理公理与碎裂准则
1. **$sn-1$ 醚键不裂解公理**：$sn-1$ 位的烷基醚键或烯醚键在碰撞诱导解离下不脱落游离羧酸根阴离子 $[R_1COO]^-$（即 `R1-H`）。若证据中出现声称 $sn-1$ 醚链直接产生羧酸根的解释，视为物理矛盾一票否决。
2. **$sn-2$ 羧酸根与质量平衡闭环**：负离子模式下 $sn-2$ 酯键断裂产生强烈的游离羧酸根阴离子 $[R_2COO]^-$（`R2-H`）。结合母离子质量守恒或甘油中性丢失产生的醚脂骨架碎片 $[LPA(R_1)-H]^-$（$NL[74.037\ \text{Da}]$）确认 $sn-1$ 链。
3. **甘油与磷酸甘油中性丢失诊断**：负离子模式下特征丢失甘油分子 $NL[74.037\ \text{Da}]$（$C_3H_6O_2$）形成 $[PA(R_1/R_2)-H]^-$ 或 $[LPA(R_1)-H]^-$；正离子模式下特征丢失磷酸甘油分子 $NL[172.014\ \text{Da}]$（`NL[PG]`）或 $NL[74.037\ \text{Da}]$。
4. **禁止过度声明**：普通碰撞诱导解离质谱在无严格同位素内标校准前，严禁宣称 $sn$ 立体异构位点。
