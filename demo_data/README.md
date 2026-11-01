# LipidExplorer Demo Data (质谱鉴定演示数据)

本目录精选了覆盖主要脂质大类与代表性加合物形式的标准 LC-MS/MS 预测输入 JSON 文件，包含 MS-DIAL 5 体系以及来自 **LipidSearch 的 Grade A 高置信度实际测试样本**，可直接用于 `LipidExplorer` 的单谱预测、批量质谱鉴定、全域仲裁及图神经网络重排序测试。

---

## 1. 基础演示数据集 (General Demonstration Samples)

| 文件名 | 目标脂质 (Ground Truth) | 脂质大类 | 极性与加合物形式 | 谱峰数 (MS2 Peaks) |
|---|---|---|---|---|
| [`demo_PE_18_0_18_0.json`](demo_PE_18_0_18_0.json) | **PE(18:0/18:0)** | 甘油磷脂 (PE) | 负离子 `[M-H]-` | 4 peaks (含特征碎片 283.265) |
| [`demo_PC_alkyl_18_1_16_0.json`](demo_PC_alkyl_18_1_16_0.json) | **PC(O-18:1/16:0)** | 醚脂/甘油磷脂 (Ether PC) | 负离子 `[M+CH3COO]-` | 7 peaks |
| [`demo_TG_14_0_16_1_14_0.json`](demo_TG_14_0_16_1_14_0.json) | **TG(14:0/16:1/14:0)** | 中性甘油脂 (TG) | 正离子 `[M+NH4]+` | 13 peaks (特征中性丢失二酰甘油碎片) |
| [`demo_PS_20_4_22_6.json`](demo_PS_20_4_22_6.json) | **PS(20:4/22:6)** | 甘油磷脂 (PS) | 负离子 `[M-H]-` | 6 peaks (多不饱和链特征峰) |
| [`demo_PI_18_1_18_1.json`](demo_PI_18_1_18_1.json) | **PI(18:1/18:1)** | 甘油磷脂 (PI) | 负离子 `[M-H]-` | 6 peaks (特征肌醇头基碎片 241.011) |
| [`demo_SM_d18_2_16_0.json`](demo_SM_d18_2_16_0.json) | **SM(d18:2/16:0)** | 鞘脂 (Sphingomyelin) | 负离子 `[M+CH3COO]-` | 5 peaks |
| [`demo_Cer_d48_2.json`](demo_Cer_d48_2.json) | **Cer(d48:2)** | 鞘脂 (Ceramide) | 负离子 `[M+CH3COO]-` | 4 peaks |
| [`demo_CL_61_0.json`](demo_CL_61_0.json) | **CL(61:0)** | 复杂多酰基磷脂 (Cardiolipin) | 正离子 `[M+NH4]+` | 5 peaks |

---

## 2. LipidSearch Grade A 高置信度数据集 (`lipidsearch_gradeA/`)

从 `data/LipidSearch` 中精选的高置信度、多碎片匹配的 Grade A 标样数据：

| 文件名 | 目标脂质 (Ground Truth) | 加合物 | 匹配碎片数 | 判定等级 |
|---|---|---|---|---|
| [`demo_LS_GradeA_DG_40_6_NH4.json`](lipidsearch_gradeA/demo_LS_GradeA_DG_40_6_NH4.json) | **DG(40:6)** | `[M+NH4]+` | 14 matched ions | **Grade A** (Score 1.0) |
| [`demo_LS_GradeA_LPC_16_0_Na.json`](lipidsearch_gradeA/demo_LS_GradeA_LPC_16_0_Na.json) | **LPC(16:0)** | `[M+Na]+` | 16 matched ions | **Grade A** (Score 1.12) |
| [`demo_LS_GradeA_Cer_d36_1_HCOO.json`](lipidsearch_gradeA/demo_LS_GradeA_Cer_d36_1_HCOO.json) | **Cer(d36:1)** | `[M+HCOO]-` | 8 matched ions | **Grade A** (Score 0.79) |
| [`demo_LS_GradeA_PI_36_4_H.json`](lipidsearch_gradeA/demo_LS_GradeA_PI_36_4_H.json) | **PI(36:4)** | `[M+H]+` | 29 matched ions | **Grade A** (Score 0.55) |
| [`demo_LS_GradeA_PS_44_12_H.json`](lipidsearch_gradeA/demo_LS_GradeA_PS_44_12_H.json) | **PS(44:12)** | `[M+H]+` | 18 matched ions | **Grade A** (Score 0.52) |
| [`demo_LS_GradeA_PE_42_10_H.json`](lipidsearch_gradeA/demo_LS_GradeA_PE_42_10_H.json) | **PE(42:10)** | `[M+H]+` | 25 matched ions | **Grade A** (Score 0.26) |

---

## 演示运行命令 (How to Run)

在项目根目录下直接使用 `cli.py` 即可执行快速预测与规则匹配：

```bash
# 1. 运行 LipidSearch Grade A 标样快速预测 (DG 二酰甘油)
python cli.py predict --input demo_data/lipidsearch_gradeA/demo_LS_GradeA_DG_40_6_NH4.json --top-n 3 --format simple

# 2. 运行 LipidSearch Grade A 标样预测 (LPC 溶血磷脂酰胆碱)
python cli.py predict --input demo_data/lipidsearch_gradeA/demo_LS_GradeA_LPC_16_0_Na.json --top-n 3 --format simple

# 3. 运行 PE 样例快速预测
python cli.py predict --input demo_data/demo_PE_18_0_18_0.json --top-n 3 --format simple

# 4. 运行中性脂 TG 样例并导出详细 JSON 规则匹配结果
python cli.py predict --input demo_data/demo_TG_14_0_16_1_14_0.json --top-n 5 --output tg_result.json
```
