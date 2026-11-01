---
name: pip-ether-ms2
description: Executable PIP, PIP2, and PIP3 ether and plasmalogen MS2 decision graph over identity-verified physical evidence.
---

# PIP/PIP2/PIP3 磷酸肌醇醚脂与缩醛磷脂 MS2 候选复核方法规范

## 适用范围
- **脂质大类**：Glycerophospholipids (甘油磷脂)
- **脂质类别**：PIP (磷脂酰肌醇一磷酸), PIP2 (磷脂酰肌醇二磷酸), PIP3 (磷脂酰肌醇三磷酸)
- **结构子类**：`alkyl-acyl` (1-烷基,2-酰基, PIP(O-)), `alkenyl-acyl` (1-烯基,2-酰基, PIP(P-)), `EtherPIP`, `EtherPIP2`, `EtherPIP3`
- **XML 规则绑定**：XML Ordinals 140, 141 (PIP), 146, 147 (PIP2), 151, 152 (PIP3) (Table Ordinals 142, 143, 148, 149, 153, 154)

## 物理公理与碎裂准则
1. **$sn-1$ 醚键不裂解公理**：$sn-1$ 位的烷基醚键或烯醚键在碰撞诱导解离下不脱落游离羧酸根阴离子 $[R_1COO]^-$（即 `R1-H`）。若证据中出现声称 $sn-1$ 醚链直接产生羧酸根的解释，视为物理矛盾一票否决。
2. **$sn-2$ 羧酸根与质量平衡闭环**：负离子模式下 $sn-2$ 酯键断裂产生强烈的游离羧酸根阴离子 $[R_2COO]^-$（`R2-H`）。结合母离子质量守恒或磷酸肌醇脱落产生的醚脂溶血碎片 $[LPI(R_1)-H]^-$ / $[LPA(R_1)-H]^-$ 确认 $sn-1$ 链。
3. **多磷酸肌醇特征离子诊断**：负离子模式下特征头基碎片包括肌醇一/二/三/四磷酸根峰（`cIP` $m/z\ 241.011$, `IP` $m/z\ 259.022$, `cIP2` $m/z\ 320.978$, `IP2` $m/z\ 338.988$, `cIP3` $m/z\ 400.944$, `IP3` $m/z\ 418.955$, `cIP4` $m/z\ 480.910$, `IP4` $m/z\ 498.921$）；正离子模式下特征中性丢失多磷酸肌醇（`NL[PIP]` $NL\ 340.00\ \text{Da}$, `NL[PIP2]` $NL\ 419.96\ \text{Da}$, `NL[PIP3]` $NL\ 499.93\ \text{Da}$）。
4. **禁止过度声明**：普通碰撞诱导解离质谱在无严格同位素内标校准前，严禁宣称 $sn$ 立体异构位点或肌醇环磷酸根位置（如 PI(3,4,5)P3 vs PI(3,4)P2）。
