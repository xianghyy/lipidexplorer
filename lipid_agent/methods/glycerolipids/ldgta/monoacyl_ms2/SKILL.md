---
name: LDGTA Monoacyl MS2 Identification
description: Expert verification method for Monoacylglyceryl hydroxymethyltrimethyl-beta-alanine (LDGTA monoacyl) under ordinary-MS2.
---

# LDGTA Monoacyl Ordinary-MS2 Method

## 1. 结构与物理碎裂公理 (Structural & Fragmentation Axioms)
Monoacylglyceryl hydroxymethyltrimethyl-beta-alanine (LDGTA) 属于甜菜碱类甘油酯 (Betaine Lipids)，结构中包含一个甘油骨架、一个脂肪酰基链 (sn-1 或 sn-2)、以及通过醚键连接的羟甲基三甲基-beta-丙氨酸 (hydroxymethyltrimethyl-beta-alanine) 亲水极性头基。

- **母离子**: 主要以 $[M+H]^+$ 形式存在，同时支持 $[M+Na]^+$ 与 $[M+Li]^+$。
- **共有甜菜碱碎片**:
  - $m/z\ 144.1019$ ($[C_7 H_{14} N O_2]^+$): 甜菜碱极性头部特征离子。
  - $m/z\ 236.1492$ ($[C_{10} H_{22} N O_5]^+$): 脱酰基甘油-甜菜碱骨架阳离子 (对应烯酮中性丢失 $[M+H - (R_1COOH - H_2O)]^+$)。
- **DGTA/LDGTA 特异性诊断碎片**:
  - $m/z\ 160.0968$ ($[C_7 H_{14} N O_3]^+$): 羟甲基三甲基-beta-丙氨酸特征离子。
  - $m/z\ 162.1125$ ($[C_7 H_{16} N O_3]^+$): 质子化特征离子。
  - $m/z\ 202.1438$ ($[C_{10} H_{20} N O_3]^+$): 脱水骨架碎片离子。
  - $m/z\ 204.1230$ ($[C_9 H_{18} N O_4]^+$): 次级骨架断裂离子。
- **锂加合物诊断离子**:
  - $[M+Li - 103.0633]^+$: 对应中性丢失 $C_4 H_9 N O_2$ ($NL[103]\_Li$)。
- **单酰基物理公理**:
  - 严格仅有 1 条脂肪酸链 $R_1$。
  - 单酰基断裂产生脂酰阳离子 $[R_1\text{-CO}]^+$ 与游离酸中性丢失 $[M+H - R_1COOH]^+$ ($m/z\ 218.1386$) / 烯酮中性丢失 $[M+H - (R_1COOH - H_2O)]^+$ ($m/z\ 236.1492$)。
- **假阳性鉴别与抗干扰机制**:
  - **抗 LPC 假阳性**: LPC 含有磷酸胆碱头基 ($m/z\ 184.0733$) 及含磷原子，而 LDGTA 严格无磷，质谱中无 $184.0733$ 强峰。
  - **抗 LPE 假阳性**: LPE 含有磷酸乙醇胺特征峰及含磷原子。
  - **抗 MG 假阳性**: MG 缺乏甜菜碱特征头基 ($m/z\ 144.102, 236.149, 160.097, 162.113$)。
  - **抗二酰基 DGTA 假阳性**: DGTA 含有两条链，质荷比高且能释放双链中性丢失。

## 2. 判定分级标准
- **molecular_species**: 确认甜菜碱头基/骨架 + 单酰基链 $R_1$ 证据 (脂酰阳离子或严格质量守恒中性丢失)。
- **sum_composition**: 确认甜菜碱头基/骨架 + 母离子质量吻合。
- **class**: 观测到甜菜碱头基/骨架特征离子。
