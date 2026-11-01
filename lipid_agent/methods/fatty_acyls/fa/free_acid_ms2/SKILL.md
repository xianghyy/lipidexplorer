---
name: fa-free-acid-ms2
description: Executable Free Fatty Acid (FA) MS2 decision graph over identity-verified physical evidence.
---

# FA 游离脂肪酸 MS2 候选复核方法规范

## 适用范围
- **脂质大类**：Fatty Acyls (脂肪酰类)
- **脂质类别**：`FA` (游离脂肪酸)
- **结构子类**：`Straight chain fatty acids`, `Unsaturated fatty acids`, `d_unsaturated`
- **XML 规则绑定**：XML Ordinals 1, 2, 517

## 物理公理与碎裂准则
1. **单链物理公理（Single-Chain Axiom）**：游离脂肪酸严格由单个脂肪酰基链组成，绝不允许分配或推导第二条侧链。
2. **负离子去质子化母离子与特征脱羧断裂**：负离子模式（ESI-）是游离脂肪酸鉴定的黄金标准：
   - 产生极高丰度的游离羧酸根阴离子 $[R_1COO]^-$（即 `R1-H` 或 `M-H`）；
   - 伴随特征性的中性丢失二氧化碳 $NL[\text{CO}_2] = 43.990\ \text{Da}$（`R1-H-CO2` 或 `M-H-CO2`），以及脱水产物；
   - 绝不含有磷脂极性头基（如 PC 184/168、PE 140、PS 185 等）或甘油骨架中性丢失碎片。
3. **正离子模式（ESI+）**：仅在多不饱和脂肪酸中出现弱质子化母离子 $[M+H]^+$ 及脱水/脱一氧化碳产物。
4. **禁止过度声明（Forbidden Claims）**：常规碰撞诱导解离（CID/HCD）在无专用衍生化或光化学反应前，严禁宣称双键具体位置（$C=C$ position）与几何构型（cis/trans）。
