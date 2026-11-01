---
name: car-carnitine-ms2
description: Executable Fatty Acyl Carnitines (CAR and CAR[D9]) MS2 decision graph over identity-verified physical evidence.
---

# CAR 酰基肉碱与 CAR[D9] MS2 候选复核方法规范

## 适用范围
- **脂质大类**：Fatty Acyls (脂肪酰类)
- **脂质类别**：`CAR` (酰基肉碱), `CAR[D9]` (氘代酰基肉碱)
- **结构子类**：`Fatty acyl carnitines`, `Fatty acyl carnitines D9`
- **XML 规则绑定**：XML Ordinals 4, 7

## 物理公理与碎裂准则
1. **单链物理公理（Single-Chain Axiom）**：酰基肉碱由肉碱骨架与单个脂肪酰基链通过酯键缩合而成，分子结构上严格具有且仅有一条脂肪酰链（R1），严禁分配或推导第二条侧链。
2. **正离子模式质子化母离子与特征季铵断裂**：正离子模式（ESI+）是酰基肉碱鉴定的黄金标准：
   - 肉碱核心环化特征产物 $[C_4H_5O_2]^+$（$m/z\ 85.0284$），为肉碱类的绝对金标准诊断离子；
   - 伴随三甲胺脱落中性丢失 $NL[59.0734\ \text{Da}]$（`M+H-N(CH3)3`）或三甲铵碎片阳离子 $m/z\ 60.0808$（`N(CH3)3+H`）；
   - CAR[D9] 对应检出 $m/z\ 69.1373$（`N(CD3)3+H`）与 $NL[68.1299\ \text{Da}]$（`M+H-N(CD3)3`），而 $m/z\ 85.0284$ 保持非氘代（骨架碳氢原子）；
   - 链特异性碎片包括酰基阳离子 $[R_1-CO]^+$、游离脂肪酸样阳离子 $[R_1-OH+H]^+$ 及脱链产物。
3. **跨大类排他性准则**：酰基肉碱绝不含磷脂极性头基（如 PC 184/168、PE 140 等）或神经酰胺长链鞘氨醇碱基（LCB d18:1 264.269/d18:0 266.284 等）。若竞争候选物缺失其特征头基，而 CAR 候选物具备肉碱特征碎裂证据，则裁定 CAR 胜出。
4. **禁止过度声明（Forbidden Claims）**：常规 CID/HCD 低能碰撞诱导解离严禁宣称双键具体位置与几何构型。
