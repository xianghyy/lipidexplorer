---
name: gpnae-cdpdg-ms2
description: Executable GPNAE and CDP-DG complex glycerophospholipids MS2 decision graph over identity-verified physical evidence.
---

# GPNAE 与 CDP-DG 甘油磷脂 MS2 候选复核方法规范

## 适用范围
- **脂质大类**：Glycerophospholipids (甘油磷脂)
- **脂质类别**：
  - `GPNAE` (甘油磷酸-N-酰基乙醇胺, Glycerophospho-N-acylethanolamines, 1 链, monoacyl)
  - `CDP-DG` (二磷酸胞苷二酰甘油, Cytidine diphosphate diacylglycerols, 2 链, diacyl)
- **XML 规则绑定**：XML Ordinals 297 (GPNAE), 300 (CDP-DG) (Table Ordinals 297, 300)

## 物理公理与碎裂准则
1. **专属头基与核苷酸特征诊断公理**：
   - `GPNAE` 负离子模式下核心甘油磷酸根离子 $m/z\ 171.006$ (`GP-H`) 与 $m/z\ 152.995$ (`GP-H3O`)、磷酸根离子 $PO_3^-$ 与 $H_2PO_4^-$，以及脱甘油骨架产物 `P-NAE-H`；正离子模式下磷酸乙醇胺特征离子 $m/z\ 142.027$ (`P-NAE+H`)。
   - `CDP-DG` 负离子模式下具有特征核苷酸碎片 $m/z\ 322.044$ (`CMP-H`) 与 $m/z\ 402.010$ (`CDP-H`)，以及特征中性丢失 `NL[Cytidine]` 与 `NL[Cytosine]`；正离子模式下胞嘧啶特征碎片 $m/z\ 112.051$ (`Cytosine+H`)、胞苷脱水碎片 $m/z\ 208.072$、`CMP+H` ($324.059$) 与 `CDP+H` ($404.025$)。
2. **多酰基化学计量学守恒**：
   - `GPNAE`（单链）：直接观测游离羧酸根阴离子 $[R_1COO]^-$ 或其脱羧产物 $[R_1COO - CO_2]^-$，正离子下直接观测质子化 N-酰基乙醇胺 $[NAE+H]^+$。
   - `CDP-DG`（双链）：直接观测游离羧酸根阴离子 $[R_1COO]^-$ 与 $[R_2COO]^-$，或单酰基溶血磷脂酸产物 $[LPA(R_1)-H]^-$ / $[LPA(R_2)-H]^-$，以及脂肪酸中性丢失 $[NL[R-acid]-H]$；当仅观测到单链时，若母离子与核苷酸头基完全自洽，可通过质量守恒推导互补链（公理4）。
3. **化学对称结构判定例外（Axiom 3）**：当 `CDP-DG` 具有对称双链（$R_1 == R_2$）时，单条物理羧酸根峰可同时确证对称位点，禁止误降级。
4. **禁止过度声明**：普通碰撞诱导解离质谱严禁宣称 $sn$ 立体异构位点或双键几何构型。
