# LipidExplorer

[![Python 3.10+](https://img.shields.io/badge/python-3.10+-blue.svg)](https://www.python.org/downloads/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![Code Style: Black](https://img.shields.io/badge/code%20style-black-000000.svg)](https://github.com/psf/black)

**LipidExplorer** 是一个面向高通量液相色谱-串联质谱（LC-MS/MS）脂质组学分析的端到端深度鉴定框架。系统融合了**确定性规则引擎（Deterministic Rule Engine）**、**图神经网络重排序模型（Relational GNN Reranker）**、**多阶段全域仲裁系统（Universal Evidence Arbitrator）** 以及 **智能体解释与验证层（LipidAgent）**，实现从原始质谱数据到高置信度结构（分子物种级/位置异构体）的全自动精确解析。

---

## 架构概览 (Architecture Overview)

```
   Raw LC-MS/MS Data (mzML / Peak Lists: Precursor m/z, MS2 Spectrum, RT, Polarity)
                                     │
                                     ▼
┌──────────────────────────────────────────────────────────────────────────────┐
│  Stage 1: 高通量规则引擎 (High-Throughput Deterministic Rule Engine)           │
│  - 极速质量索引核 (Candidate Mass Index Kernel, ppm 级准确定位)               │
│  - 模块化脂质规则库 (XML Rule Library & Dynamic Condition Evaluation)         │
│  - MS/MS 谱峰并行匹配与碎片归因 (MS2 Match & Neutral Loss Scoring)            │
└────────────────────────────────────┬─────────────────────────────────────────┘
                                     │ Top-K 候选脂质及碎片证据池
                                     ▼
┌──────────────────────────────────────────────────────────────────────────────┐
│  Stage 1.5: 图神经网络重排序 (Relational GNN Candidate Reranker - graph)     │
│  - 质谱编码器 (Spectrum Transformer Encoder, m/z 与强度空间表征)              │
│  - 脂质拓扑与链化学图构建 (Lipid Graph Chemistry & Relation GNN)              │
│  - 多模态融合池化 (Pool & Fuse, 基线与深度评分自适应融合)                     │
└────────────────────────────────────┬─────────────────────────────────────────┘
                                     │ 排序后高相关候选子集
                                     ▼
┌──────────────────────────────────────────────────────────────────────────────┐
│  Stage 2: 全域多阶段证据仲裁 (Universal Evidence Arbitrator - 仲裁核心)        │
│  - 同类加合物一致性与极性冲突仲裁 (Adduct Dispute & Polarity Arbitration)     │
│  - 同分异构体与保留时间解耦 (Isomer Disambiguation & RT Drift Penalty)        │
│  - 链级质量守恒与头基特征判定 (Chain-Level Mass Balance & Headgroup Proof)    │
│  - 跨类别竞争仲裁 (Cross-Class Boundary Arbitration, e.g., PC vs HexCer)    │
└────────────────────────────────────┬─────────────────────────────────────────┘
                                     │ 最终仲裁排名、置信等级 (Grade A/B/C/D) 与命名
                                     ▼
┌──────────────────────────────────────────────────────────────────────────────┐
│  Stage 3: 证据解释与智能体服务 (LipidAgent Decision & Explainability Layer)   │
│  - 边界化事实追踪 (Traceable Claims & Evidence Provenance)                     │
│  - 标准化质谱报告生成与可视化 (Spectrum Annotation & Report Exporter)         │
│  - MCP 微服务与 REST API 接口 (Model Context Protocol & FastAPI)             │
└──────────────────────────────────────────────────────────────────────────────┘
```

---

## 核心模块与仓库目录 (Repository Structure)

```text
LipidExplorer/
├── cli.py                             # 核心命令行接口 (批量鉴定、单谱预测、规则评估)
├── engine.py                          # 规则引擎执行器主入口
├── batch_ms2.py                       # 批量 MS2 谱图并行解析引擎
├── ms2_match.py                       # 精细 MS2 碎片理论谱匹配与连续打分逻辑
├── prediction.py                      # 统一预测链路 (跨 CLI 与 Agent 共享逻辑)
├── predict_schema.py                  # 预测数据类型与候选结构定义
├── model.py                           # 脂质离子、加合物、取代基与数据库模型
├── loader.py                          # 脂质 XML 规则库加载与解析
├── candidate_mass_index.py            # 前体离子高效质量索引
├── candidate_index_kernel.py          # 高性能候选过滤内核 (Numba 加速)
├── precursor_candidate.py             # 加合物 m/z 索引与极性候选检索
├── neutral_lipid_scorer.py            # 中性脂质（TG/DG 等）专属评分器
├── lipid_hierarchy.py                 # 脂质结构分级命名规范 (Species / Molecular Species Level)
├── rule_selection.py                  # 规则动态过滤与剪枝
├── parallel_worker.py                 # 多进程任务派发与资源调度
├── libraryadd.xml                     # 扩展 MS/MS 规则库与离子特征定义
│
├── universal_arbitrator.py            # 【全域仲裁】阶段 2 核心仲裁器 (Universal Arbitrator)
├── physical_evidence_core.py          # 【物理证据】保留时间、电荷态特征与中性丢失物理证据核心
├── sphingolipid_sterol_evidence_core.py # 【鞘脂/固醇证据】鞘脂长链碱基与固醇专属断裂证据
├── test_stage2_arbitration.py         # 阶段 2 仲裁测试与验证脚本
│
├── graph/                             # 【GNN 深度学习与重排序】(Graph & Relational Learning)
│   ├── rerank/                        # 关系图神经网络候选重排序模块
│   │   ├── model.py                   # GNN 重排序模型定义
│   │   ├── relation_gnn.py            # 关系图卷积层 (Relational Graph Neural Network)
│   │   ├── spectrum_encoder.py        # 质谱 Transformer 编码器
│   │   ├── mass_encoding.py           # 高精度连续质量嵌入与频率编码
│   │   ├── chain_chemistry.py         # 脂肪酰基链化学图构建
│   │   ├── pool_and_fuse.py           # 候选图与谱图跨模态融合
│   │   ├── ranking.py                 # 排序损失函数与评估器
│   │   └── cli.py                     # 重排序模块 CLI
│   ├── training/                      # 谱图预训练与对比学习管线
│   ├── does/                          # 架构演进与方案设计文档
│   └── requirements-research.txt      # GNN 研究环境依赖
│
├── lipid_agent/                       # 【智能体服务与证据层】(LipidAgent Decision Layer)
│   ├── api.py                         # FastAPI 外部服务接口
│   ├── service.py                     # 核心业务服务与流程编排
│   ├── engine_adapter.py              # 规则引擎与仲裁器适配器
│   ├── explain.py                     # 边界化、不可伪造的判定解释器
│   ├── claims/                        # 结构事实声明验证
│   ├── analysis/                      # 深度证据解构与仲裁分析服务
│   ├── mcp/                           # Model Context Protocol (MCP) 标准工具接口
│   └── plotting/                      # 确定性 MS2 镜像匹配图可视化
│
├── dataprocess/                       # 【数据预处理与对齐】(Data Pipeline)
│   ├── align/                         # 色谱峰保留时间与特征对齐算法
│   ├── prossmzml/                     # 原始 mzML 解析与质谱信号提取
│   └── msdial5.py                     # MS-DIAL 5 兼容桥接与格式转换
│
├── scripts/                           # 【研究实验与评估工具】(Research Scripts & Benchmarks)
│   ├── clean_lmdb_ground_truth.py     # 真实标签洗血与 LMDB 目标重构工具
│   ├── eval_clean_csa_accuracy.py     # 清洗后真实数据 CSA/大类/亚类准确率交叉评测
│   ├── run_clean_dual_training.py     # 仲裁前后双分支对比训练编排器
│   ├── run_remaining_evals.py         # 剩余分层与消融评估启动器
│   ├── generate_nature_figure1.py     # Nature 风格主架构图与流程图自动化生成
│   └── dataprocess_oracle/            # 与 MS-DIAL 5 C# 源码基准对齐与一致性校验工具
│
├── plan/                              # 【项目设计与交接规范】(Project Handoff & Training Specs)
│   ├── jiaojie.md                     # 项目完整交接说明与工程拓扑
│   └── TRAINING_PLAN_MS2_CE_RT_20260923.md # MS2/CE/RT 多模态重排序执行方案规范
│
└── docs/figures/                      # 【论文出版与汇报矢量图】(Publication Figures & Slides)
    ├── figure1_nature_style.svg / .png / .pptx # Nature 风格论文主图 (矢量/高清/可编辑 PPTX)
    └── rerank_system_architecture.svg / .pptx # 重排序模型全架构示意图
```

---

## 核心特性与技术优势 (Key Innovations)

### 1. 确定性规则库与亚 ppm 级质量过滤
- 内置针对甘油脂（TG, DG, MG）、甘油磷脂（PC, PE, PG, PI, PS, PA, CL, MLCL）、鞘脂（Cer, SM, HexCer）及固醇类（CE, Bile Acids）的精细断裂规则库。
- 采用 Numba JIT 加速的前体离子索引与动态剪枝，百毫秒内完成数十万候选的初步粗筛。

### 2. 关系图神经网络候选重排序 (`graph/rerank`)
- **谱图编码**：通过高分辨率 Transformer 捕获 MS/MS 谱峰的相对质量差与同位素峰形模式。
- **化学拓扑图**：将脂质的碳数、双键数、羟基位点及不同加合物构造成关系图谱，利用 Relational GNN 进行候选之间的相对偏序学习，打破传统余弦相似度的打分天花板。

### 3. 全域多阶段证据仲裁系统 (`universal_arbitrator`)
- **加合物一致性仲裁**：解决正负离子模式翻转、错配加合物（如 $[M+Na]^+$ 与 $[M+H]^+$ 混淆）引起的虚高假阳性。
- **同分异构体深度解耦**：结合保留时间趋势（RT 线性模型）与特定骨架/重排碎片（如 DCA vs CDCA），精确区分极性与质量极为相似的位置异构体。
- **层级命名决断**：根据特征碎片是否能闭合质量守恒，严谨给出鉴定等级（Grade A/B/C/D）与规范命名（Species Level 降级保护，避免在无位置碎片证据时过度注释）。

### 4. 智能体与工具链生态 (`lipid_agent`)
- 严格遵循证据链追溯（Provenance & Claims），杜绝大模型“幻觉”。
- 原生支持 MCP（Model Context Protocol），可与大语言模型协同，实现多轮对话式质谱数据排查、可视化谱图调阅与报表输出。

---

## 环境准备与安装 (Installation)

### 1. 基础环境
推荐使用 Python 3.10+ 及 Conda 环境：

```bash
# 创建并激活独立环境
conda create -n lipidexplorer python=3.10 -y
conda activate lipidexplorer

# 安装核心依赖
pip install numpy>=1.24 numba>=0.61 lxml>=5 pydantic>=2.0
```

### 2. 安装图神经网络与深度学习依赖（可选，用于 `graph/`）
如需运行 GNN 重排序与训练流水线：

```bash
pip install torch torchvision --index-url https://download.pytorch.org/whl/cu121
pip install torch-geometric
pip install -r graph/requirements-research.txt
```

---

## 快速上手 (Quick Start)

### 1. 验证仲裁模块 (Arbitration Verification)
运行阶段 2 仲裁测试脚本，验证异构体解耦、跨类别仲裁与层级决断功能：

```bash
python test_stage2_arbitration.py
```
输出示例：
```text
Universal Arbitrator loaded successfully!
PG Test -> rep_name: PG(P-23:4_22:6), id_level: MolecularSpeciesLevel, grade: Grade B
MLCL Test -> rep_name: MLCL(O-16:5_16:0_16:0), id_level: MolecularSpeciesLevel, grade: Grade B
PC Test (No chains) -> rep_name: PC(34:1), id_level: SpeciesLevel, grade: Grade C
Testing formula: PC vs HexCer...
Top 1 Candidate after arbitration: PC(34:1)
```

### 2. 命令行质谱鉴定演示 (MS/MS Identification with Demo Data)
仓库内置了涵盖 PE, PC, PS, PI, TG, SM, Cer, CL 等脂质大类的标准演示数据，可直接使用 `cli.py` 进行快速预测：

```bash
# 单条目快速预测 (PE 示例，简要表格输出)
python cli.py predict --input demo_data/demo_PE_18_0_18_0.json --top-n 3 --format simple

# 中性脂 TG 鉴定 (输出详细 JSON 规则匹配结果)
python cli.py predict --input demo_data/demo_TG_14_0_16_1_14_0.json --top-n 5 --output tg_result.json

# 批量 mzML 规则库扫描与打分
python cli.py batch-ms2 --mzml sample.mzML --out-dir ./results --threads 8
```

### 3. GNN 重排序模型推理 (`graph/rerank`)
对规则引擎粗筛后的 Top-K 候选执行图神经网络精细重排：

```bash
python -m graph.rerank.cli rank \
    --spectrum sample_spectrum.json \
    --candidates candidates.json \
    --checkpoint checkpoints/best_reranker.pt \
    --output reranked_results.json
```

### 4. 启动 LipidAgent 智能体服务与 API
启动本地 FastAPI 证据解释微服务：

```bash
python -m lipid_agent.cli serve --host 0.0.0.0 --port 8000
```

---

## 许可证 (License)

本项目采用 [MIT License](LICENSE) 开源协议。
