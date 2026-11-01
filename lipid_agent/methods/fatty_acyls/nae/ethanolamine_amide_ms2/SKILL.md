---
name: nae-ethanolamine-amide-ms2
description: Executable NAE (N-acyl ethanolamines) MS2 decision graph over identity-verified physical evidence.
---

# NAE N-酰基乙醇胺 MS2 候选复核方法规范

## 适用范围
- **脂质大类**：Fatty Acyls (脂肪酰类)
- **脂质类别**：`NAE` (N-酰基乙醇胺 / N-acyl ethanolamines，内源性大麻素类化合物)
- **结构子类**：`N-acyl ethanolamines`, `N-acyl ethanolamines D8 labeled FA`
- **XML 规则绑定**：XML Ordinals 8 and 9 (全局规则 008 与 009)

## 物理公理与碎裂准则
1. **单链脂酰胺物理公理（Single-Chain Fatty Amide Axiom）**：N-酰基乙醇胺（如著名的大麻素受体激动剂 Anandamide AEA / NAE 20:4、NAE 16:0、NAE 18:0 等）是由单条长链脂肪酸通过酰胺键与乙醇胺缩合而成的内源性生物活性脂质。分子结构严格只拥有一条脂肪酰链（R1，`fa-chain: 1`），绝不允许解释为双链酯（如蜡单酯 WE 或二甘酯 DG）或三链甘油酯（TG）。
2. **正离子模式与乙醇胺特征指纹峰（ESI+ 核心准则）**：在 ESI+ 模式下主要以 $[M+H]^+$ 存在：
   - **$m/z\ 62.0606$ 标志指纹离子**：质子化乙醇胺阳离子 $[Ethanolamine + H]^+$（`C2H8NO`），是所有 NAE 最典型、不可或缺的头基裂解标志阳离子；
   - **$m/z\ 44.0500$ 碎片**：脱水氮丙啶/乙烯基胺阳离子 $[C_2H_6N]^+$（`C2H6N`）；
   - **母离子脱水峰 $[M+H - H_2O]^+$**：乙醇胺羟基脱水中性丢失峰；
   - **酰基阳离子 $[R_1-CO]^+$（`R1-CO`）与质子化脂肪酸 $[R_1-OH]^+$**：直接指示并证实唯一的脂肪酰链 R1。
3. **负离子模式碎裂（ESI- 辅助准则）**：
   - 特征性生成脱氢产物与酰胺特征中性丢失峰（`NL[N1 C3 H5 O2]`、`N1C3H4O2`）及羧酸根阴离子。
4. **跨大类排他性准则**：
   - NAE 分子内不含磷酸根，绝不存在磷脂极性头基（PC 184/86, PE 140/196, PS NL185 等）或鞘氨醇长链碱基（d18:1 264）。
   - **与蜡单酯 WE 的抗混淆物理仲裁**：因前体质量相近，传统检索工具极易将单链 NAE 误判为双链蜡单酯 WE（如 `WE 20:1`）。仲裁引擎依据 $m/z\ 62.0606$ 乙醇胺阳离子的存在，以及缺失蜡单酯长链脂肪烃基阳离子与长链酯键裂解特征，果断推翻 WE 错判并支持 NAE。
5. **禁止过度声明（Forbidden Claims）**：常规低能 CID 严禁声明双键具体碳位点与顺反立体几何构型，严禁指定 sn 位点。
