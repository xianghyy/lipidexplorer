---
name: cpa-lbpa-hbmp-ms2
description: Executable CPA, LBPA, and HBMP cyclic and polyglycerol phospholipids MS2 decision graph over identity-verified physical evidence.
---

# CPA、LBPA 与 HBMP 环状及多聚甘油磷脂 MS2 候选复核方法规范

## 适用范围
- **脂质大类**：Glycerophospholipids (甘油磷脂)
- **脂质类别**：
  - `CPA` (环状磷脂酸, Cyclic phosphatidic acid, 1 链)
  - `LBPA` (双甘油磷酸双单酰酯 / BMP, Bis(monoacylglycero)phosphate, 2 链)
  - `HBMP` (半双甘油磷酸酯, Hemi-bis(monoacylglycero)phosphate, 3 链)
- **XML 规则绑定**：XML Ordinals 191 (CPA), 192 (LBPA), 262 (HBMP) (Table Ordinals 191, 192, 262)

## 物理公理与碎裂准则
1. **多聚甘油骨架特征诊断公理**：
   - 负离子模式下核心甘油磷酸诊断离子包括环甘油磷酸根 $m/z\ 152.995$ (`GP-H3O`) 与双脱水甘油磷酸核心碎片 $m/z\ 153.008$ (`C3 H6 O5 P1`)；
   - 正离子模式下特征头基环状离子 $m/z\ 153.008$ (`cPA-Head`)、甘油二酯丢失碎片 (`DG-OH`) 与甘油单酯丢失碎片 (`MG-OH`)。
2. **多酰基化学计量学守恒**：
   - `CPA`（单链）：直接观测游离羧酸根阴离子 $[R_1COO]^-$ 或正离子酰基离子 $[R_1CO]^+$；
   - `LBPA`（双单酰链）：观测两条游离羧酸根阴离子 $[R_1COO]^-$ 与 $[R_2COO]^-$，或利用脱中性二醇丢失碎片 $[NL(R, C_3H_6O_2)]$ 确认；当仅观测到单链时，若母离子质量与头基完全相符，可通过质量平衡推导互补链；
   - `HBMP`（三酰基链）：在负离子模式下同时解析 $[R_1COO]^-, [R_2COO]^-, [R_3COO]^-$，或在双链直接观测下对第三链执行质量守恒推导。
3. **化学对称结构判定例外（Axiom 3）**：当 `LBPA` 具有对称双链（$R_1 == R_2$）或 `HBMP` 含有相同酰基链时，单条物理特征峰可同时确证对称位点，禁止误降级。
4. **禁止过度声明**：普通碰撞诱导解离质谱严禁宣称 $sn$ 立体异构位点或双键几何构型。
