# LipidExplorer Demo Data (质谱鉴定演示数据)

本目录精选了覆盖主要脂质大类与代表性加合物形式的标准 LC-MS/MS 预测输入 JSON 文件，可直接用于 `LipidExplorer` 的单谱预测、批量质谱鉴定、全域仲裁及图神经网络重排序测试。

---

## 包含的演示文件 (Included Samples)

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

## 演示运行命令 (How to Run)

在项目根目录下直接使用 `cli.py` 即可执行快速预测与规则匹配：

```bash
# 1. 对 PE 示例进行快速预测（简要表格格式）
python cli.py predict --input demo_data/demo_PE_18_0_18_0.json --top-n 3 --format simple

# 2. 对 TG 中性脂进行鉴定（包含详细规则匹配 JSON 输出）
python cli.py predict --input demo_data/demo_TG_14_0_16_1_14_0.json --top-n 5 --output tg_result.json

# 3. 对 PC 醚脂进行快速分析
python cli.py predict --input demo_data/demo_PC_alkyl_18_1_16_0.json --format txt
```
