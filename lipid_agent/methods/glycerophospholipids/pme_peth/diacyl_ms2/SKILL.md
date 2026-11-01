---
name: pme-peth-diacyl-ms2
description: Executable PMe and PEth diacyl MS2 decision graph over identity-verified physical evidence.
---

# PMe 与 PEth 磷脂酰甲醇/乙醇二酰基 MS2 候选复核方法规范

## 适用范围
- **脂质大类**：Glycerophospholipids (甘油磷脂)
- **脂质类别**：PMe (磷脂酰甲醇), PEth (磷脂酰乙醇)
- **结构子类**：`diacyl` (二酰基甘油磷酸甲醇 / 乙醇)
- **XML 规则绑定**：XML Ordinals 182 (PMe diacyl), 188 (PEth diacyl) (Table Ordinals 182, 188)

## 物理公理与碎裂准则
1. **双链酯键裂解与对称性公理**：在碰撞诱导解离负离子模式下，二酰基甘油磷脂的两条酰基酯键均可断裂释放游离羧酸根阴离子 $[R_1COO]^-$ (`R1-H`) 与 $[R_2COO]^-$ (`R2-H`)。当 $R_1 == R_2$（化学对称二酰基）时，单个特征峰支持双链结构（Axiom 3 对称链例外）。
2. **醇磷酸头基特征诊断**：负离子模式下特征头基/骨架碎片包括甲醇磷酸根碎片 $m/z\ 110.985$ (`PMe-Head`)、甘油甲醇磷酸 $m/z\ 167.011$ (`GPMe-H3O`)、乙醇磷酸根 $m/z\ 125.000$ (`PEth-Head`) 与甘油乙醇磷酸 $m/z\ 181.026$ (`GPEth-H3O`)，以及共有的 $m/z\ 78.959$ (`PO3`) 与甘油磷酸骨架离子；正离子模式下具有特征中性丢失醇磷酸头基 (`NL[PMe]`, `NL[PEth]`)。
3. **单链观测时的质量平衡推导**：当质谱仅直接检测到单一链羧酸根（如 $R_1$ 或 $R_2$ 之一受到离子抑制），在母离子质量精确吻合且头基确证的前提下，允许基于质量守恒推导配对链，解析至分子种级别。
4. **禁止过度声明**：普通碰撞诱导解离质谱严禁宣称 $sn$ 立体异构位点或双键几何构型。
