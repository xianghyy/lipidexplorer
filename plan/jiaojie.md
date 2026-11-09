# LipidExplorer 项目交接与服务器迁移说明

交接日期：2026-09-23。源工作区：`/data/hyxiang/software`。

## 0. 项目目标与当前架构：接手人员先读

### 0.1 我们在做什么

本项目面向脂质串联质谱鉴定：输入一条谱图的前体 m/z、离子极性、MS2 峰及实验条件，在规则库定义的脂质空间内生成候选，计算候选能解释哪些实测碎片，输出候选排序及匹配证据。在此基础上，利用大量理论谱学习谱图表征，再利用实验谱训练重排模型，改善规则引擎候选的排序。

系统需要同时做到：鉴定过程可追溯到规则和匹配峰；机器学习提升可通过独立分组评估检验；输入条件与未知元数据不被混淆；服务层能够给出有证据边界的结果解释。

这里的“鉴定”有层级区别：类别、亚类、加合物、总组成、链组成以及更精细结构不是同一个评价目标。不能将类别排序正确直接写成双键位置或 sn 位置鉴定正确。Lipidagent 当前证据明确标注不支持双键位置和 sn 位置的确定性断言。

### 0.2 三个核心模块各自负责什么

| 模块 | 角色 | 当前实现 | 与其他模块的关系 |
|---|---|---|---|
| LipidExplorer | 科学计算引擎 | XML 规则解析、前体约束、链枚举、理论碎片、峰匹配、评分与输出 | 是当前清洗复核、Agent 鉴定及 graph 证据导出的统一引擎 |
| graph | 数据与机器学习研究层 | Data1 清洗、成员/谱图分离、分组清单、证据结构、关系重排模型及训练评估工具 | 从引擎获得候选和证据；在既有候选空间内学习排序 |
| Lipidagent | 服务与工作流层 | 请求规范化、引擎调用、run 存储、证据查询、比较及可选语言解释 | 调用 LipidExplorer；目前不能假定已自动接入 v2 新重排模型 |

XML 是规则和化学约束资产，不是神经网络权重。Lipidagent 的语言模型是可选解释工具，不负责替代规则引擎生成科学计算结果。`graph/data_cleaned_v2` 是数据资产，也不是已训练模型。

### 0.3 总体架构图

实线表示已有代码或已有数据流程；虚线表示尚需为 v2 完成的数据生产、训练或集成工作。

```mermaid
flowchart TD
    X[当前规则库 libraryadd.xml] --> E[LipidExplorer 鉴定引擎]
    Q[用户谱图与鉴定参数] --> A[Lipidagent 请求规范化与工作流]
    A --> E
    E --> R[规则候选 分数 匹配证据]
    R --> S[Agent run 存储 查询 比较 解释]
    D[四源 data1 JSON] --> V1[v1 冻结 staging 与分组]
    V1 --> V2[v2 逐成员 records 与共享 spectra]
    V2 --> M[master 用途清单 split 与质量审计]
    M --> C[当前引擎 ordinary CSA 池复核]
    E --> C
    E --> EX[graph Evidence 导出代码]
    M -. v2 全量生产待完成 .-> EX
    EX --> G[EvidenceDataset 与候选关系图]
    G --> N[现有 CandidateRelationReranker]
    M -. 理论谱预训练与实验适配待完成 .-> N
    N --> I[RerankInferenceEngine 推理接口]
    I -. 新模型验收后再集成 .-> A
    RT[核实后的 CE RT 与色谱方法] -. 条件编码与校准待实现 .-> N
```

图中的现有模型和推理接口已经有代码，旧版小规模训练也有历史成果；虚线不表示这些基础模块不存在，而是当前百万级 v2 数据尚未完成相应训练和服务集成。

### 0.4 规则引擎内部如何工作

接手时按以下顺序阅读代码：

| 阶段 | 主要文件 | 输入 → 输出 |
|---|---|---|
| 加载规则 | `LipidExplorer/loader.py`、`model.py` | XML → 规则、加合物、取代基和碎片定义对象 |
| 输入解释与调度 | `predict_schema.py`、`prediction.py`、`cli.py` | 谱图 JSON、参数、规则对象 → 一次鉴定任务及结果 |
| 前体与结构候选 | `precursor_candidate.py`、`candidate_mass_index.py`、`chain_enum.py` | 前体质量、极性、规则允许组合 → 候选与质量约束 |
| 化学表达式计算 | `formula.py`、`smiles_formula.py`、`engine.py` | 候选结构及规则表达式 → 理论质量和碎片信息 |
| 匹配与评分 | `ms2_match.py`、`parallel_worker.py`、`neutral_lipid_scorer.py` | 理论目标、实测峰、容差及评分约束 → 匹配证据与候选分数 |
| 批量与评价 | `batch_ms2.py`、`eva/` | 多条谱图 → 批处理结果与评价产物 |

规则库当前经 Agent 校验可加载：517 条规则、20 种加合物、205 个取代基组、10,089 个规则内 product ion 定义。它们不是独立已确证脂质或独立实测碎片的数量。

评分含规则约束和特定诊断证据处理，不应简化成单一余弦相似度。普通候选、CSA 聚合、最终显示预算也不同；用户界面显示的 Top20 不一定等于清洗复核所审计的完整 ordinary CSA 池。

### 0.5 当前 rerank 模型的实际结构

模型主类是 `graph/rerank/model.py::CandidateRelationReranker`。当前代码的计算链为：

1. **谱图编码。** `spectrum_encoder.py` 将前体 m/z、极性、峰 m/z、强度与 mask 编码，输出全谱向量 `zS` 和逐峰向量 `Hpeak`。默认维度 128，2 层、4 个注意力头；使用质量编码，不使用常规位置嵌入。
2. **候选局部图。** `graph.py`、`node_encoders.py` 为每个候选组织实测峰 P、理论碎片 F、链节点 R，以及匹配、parent、chain 等关系。这里主要是解释候选的碎片关系图，不能笼统称为完整分子的原子键图。
3. **关系传播。** `relation_gnn.py` 默认 3 层、4 个头，结合全谱上下文更新节点表征。
4. **候选匹配得分。** `pool_and_fuse.py` 对碎片表征注意力池化，与谱图表征一起形成候选兼容性分数 `q_C`。
5. **CSA 聚合。** 同一 CSA 内多个链候选通过 HardMax 聚合，并保留胜出候选 UID。**这里 CSA 键是 `(class_key, subclass_key, adduct)`，即类别、亚类、加合物，不是完整分子身份。**
6. **与规则基线融合。** 规则基线按训练集拟合的尺度缩放；神经分数在同谱有效 CSA 间中心化，通过有界残差修正规则分数：`s_H = b_H / scale + A × tanh(centered_delta_H)`，其中 `A = A_max × sigmoid(a_raw)`，默认 `A_max=0.5`。无有效神经证据的 CSA 残差置零，保留缩放后的基线。

默认预算为每谱最多 20 个 CSA、每 CSA 最多 5 个链候选、编码器最多 1,024 个峰。这些是代码默认值；具体实验应保存实际配置，不能仅凭默认值推断所有历史运行。

`loss.py` 使用 listwise 排序交叉熵和残差正则；计算排序损失需要真实 CSA 出现在选定池中且至少有两个 CSA。漏召回不进入这类有监督排序损失，仍必须进入端到端候选召回评价。

`train.py` 管理批量损失、评估、checkpoint 保存与加载；`metrics.py` 管理排名指标；`infer.py::RerankInferenceEngine` 从 checkpoint 加载模型，接收 EvidenceSnapshot，返回 CSA 的 `baseline_score`、`residual`、`fused_score` 和 `winning_candidate_uid` 等。融合分数是排序分数，不是经校准的正确概率。

**当前 forward 没有 CE 或 RT 参数。** 接收了某条原始数据中的 RT、将 RT 保存在 JSON 或缓存键里，都不意味着模型已经学习 RT。计划中的 CE 条件编码、方法内 RT 预测/校准、RT 分支融合，需要后续实现并单独评价；不能当作当前已部署能力。

### 0.6 数据架构为何保留“成员”和“谱图”两层

不同数据库记录可能共享同一份数值峰表，但脂质标签、RT、实验条件和来源不同。v2 因此用 `record_uid` 表示独立记录，用 `spectrum_key` 关联共享数值谱图；一个 spectrum_key 可以有多个成员。

例如用户指出两条理论谱的 RT 分别为 6.55 和 6.78，即使峰表一致，也分别保留成员及 RT。谱图预训练可以按共享峰表采样；监督重排和条件学习必须回到成员身份，不能继承某个代表记录的正确标签或 RT。

谱图共享、重复身份审查和防泄漏分组是三件事。`leakage_group_id` 与冻结 split 决定训练/验证/测试归属，不能重新按 JSON 文件随机切分。共享峰序统一排序后，还用每个成员自己的索引映射恢复原峰身份，保证后续匹配边引用正确的峰。

当前清洗解决了“可追溯且不丢成员的数据基础”，没有消除所有标签歧义、分辨率未知和历史筛选偏差。接手人员应优先使用 master 与 pending 清单，而不是仅看到 cleaned 文件就默认其可用于所有训练任务。

### 0.7 Lipidagent 内部架构及边界

| 层 | 文件/目录 | 责任 |
|---|---|---|
| 接入 | `cli.py`、`api.py`、`mcp/` | 命令、API 及可选工具协议适配 |
| 合同与边界 | `schemas.py`、`config.py`、`policy.py` | 请求校验、参数、路径与调用约束 |
| 编排 | `service.py`、`workflow/`、`tools/` | 发起鉴定、查询结果、比较和工作流调用 |
| 科学计算适配 | `engine_adapter.py` | 将请求转为 LipidExplorer 输入并调用引擎 |
| 记录与证据 | `storage.py`、`provenance.py`、`evidence.py` | run 产物、规则版本、匹配证据及哈希 |
| 结论与语言 | `claims/`、`explain.py`、模型适配代码 | 证据边界、解释上下文与可选外部语言模型 |

同名 `evidence_snapshot.json` 的内容必须区分：Agent 当前快照以候选摘要和匹配行为主；graph 的 EvidenceSnapshot 还承担候选、碎片和关系建图合同。不能直接改文件名就互用。需要生成 graph 证据时，使用 graph exporter 并经过 audit。

当前服务路径仍以 LipidExplorer 结果为依据。虽然 graph 已有独立推理接口，但本次检查未见 `LipidService.identify_ms2` 自动调用该接口；把新重排模型挂到 Agent 是独立的集成工作，需保留基线与重排结果、规则/模型版本和失败回退记录。

### 0.8 已完成、历史成果、下一阶段

| 工作 | 当前状态 | 接手后处理 |
|---|---|---|
| 规则引擎及当前 XML | 已有实现，规则库可加载 | 冻结版本，保持统一入口与参数 |
| Agent 确定性服务与记录 | 已有实现 | 目标环境校验，并按需要配置解释服务 |
| 四源 v2 清洗 | 全量完成并验收，仍有待审查字段 | 完整迁移并校验，不重新随意去重 |
| 当前引擎候选复核 | 完成成员级复核 | 保留漏召回与分辨率未知的统计口径 |
| 关系重排基础模型 | 已实现训练与推理代码 | 在新数据前验证证据合同和预算 |
| 旧版小数据训练 | 2026-09-16 历史报告记录已完成 | 保留历史成果，不能冒作 v2 结果 |
| v2 全量图证据 | 尚未完成 | 统一当前引擎、规则库、参数后生产与审计 |
| 百万理论谱预训练及实验适配 | 有方案，当前 v2 未完成训练 | 实现预训练任务、权重迁移和实验对照 |
| CE、RT 模型分支 | 尚未作为现有 forward 输入实现 | 先核实元数据，再编码/校准和评估 |
| v2 新模型接入 Agent | 尚未完成 | 模型验收后集成，明确输出层级和回退 |

研究上的下一阶段目标是证明：理论预训练能否改善实验谱表征、关系证据能否提高 CSA 排序、可信 CE/RT 能否带来额外收益。每一步都需要与当前规则基线和去除该模块的对照比较，不能仅以训练损失下降判断有效。

## 1. 迁移结论

用户列出的 `LipidExplorer`、`Lipidagent`、两个 XML、`graph/does`、`graph/output`、`graph/rerank`、`graph/data_cleaned_v2` 包含主体，但不足以完整交接当前清洗、读取、复核和历史训练工作。

必须补上 `graph/data_cleaning/`、`graph/__init__.py`、`scripts/data1_records_v2.py`、项目文档和必要测试。若要在新服务器重建或完整验证清洗，还应保留 `graph/data1/` 和完整 `graph/data_cleaned_v1/`。若要保留以前的训练成果，还应迁移 `graph/artifacts/`，并处理根目录 `artifacts` 软链接。

本说明覆盖鉴定引擎、Lipidagent、Data1 清洗和 graph rerank 科研流程；不涵盖另行部署的 `web/`、`ruleweb/` 等网站服务，也不保证历史目录内所有独立实验脚本都能脱离各自输入单独运行。

## 2. 文件清单与用途

以下路径均相对工作区根目录。

| 路径 | 作用 | 迁移建议 |
|---|---|---|
| `LipidExplorer/` | 唯一现行脂质鉴定引擎，包括规则加载、候选生成、打分及批处理代码 | 必须完整保留 |
| `libraryadd.xml` | 当前 Data1 复核使用的权威规则库 | 必须保留；命令显式指定 |
| `library.xml` | 另一版本规则库，部分旧命令仍默认使用它 | 保留用于兼容与追溯，不与当前库混用 |
| `Lipidagent/` | 引擎的服务、工具、工作流和可选自然语言解释层 | 使用 Agent 时必须；已有 runs 如需追溯也保留 |
| `graph/__init__.py` | graph 包入口文件 | 保留 |
| `graph/rerank/` | 现有候选关系重排模型、训练、评估和证据导出模块 | 必须保留 |
| `graph/data_cleaning/` | 清洗、公用数据函数、当前引擎复核逻辑；v2 脚本直接导入 | 必须保留 |
| `scripts/data1_records_v2.py` | v2 构建、复核、验证、报告及两个数据读取生成器 | 必须保留 |
| `scripts/data1_cleaning_acceptance.py` | v1 补充验收脚本 | 建议保留 |
| `scripts/` | 历史导出、评估、旧版训练及数据准备入口 | 建议整个归档，约 11 MB；并非其中每个脚本都属于新训练入口 |
| `tests/` | 清洗与 rerank 测试、部分 smoke 命令依赖的测试辅助函数 | 建议整个归档；旧测试可能仍依赖 rulelib |
| `docs/lipidexplorer/` | v2 结果、清洗约定、训练方案及历史状态 | 必须保留；不能只拷贝 graph/does |
| `graph/does/` | 旧 rerank 设计文档和本次交接副本 | 建议保留 |
| `graph/output/` | 查看、比对用的样例输出 | 可保留；不是完整训练数据或正式模型目录 |
| `graph/data_cleaned_v2/` | 当前完整清洗交付物，约 30 GB | 必须整个保留，不只取 cleaned 子目录 |
| `graph/data1/` | 四源清洗前 JSON，约 38 GB | 完整复核、重建与追溯需要 |
| `graph/data_cleaned_v1/` | 冻结源 staging、配置、审计与候选缓存，约 19 GB | v2 重建与恢复需要，不能只复制 README |
| `graph/artifacts/` | 历史证据、训练结果等，约 14 GB | 完整科研交接应保留；与 v2 新训练分开 |
| `artifacts` | 当前是指向 `/data/hyxiang/software/graph/artifacts` 的软链接 | 保留兼容入口或在目标工作区建立相对软链接 |
| `graph/data/` | 更上游数据库文件、论文与补充材料等 | 推荐另行归档；未来回填 CE、RT 单位与色谱方法需要原始材料 |

容量为源端粗略磁盘占用，目标文件系统、百万小文件的 inode 和复制方式会影响实际占用。v2+v1+data1+历史 artifacts 合计约 101 GB，尚未包含上游 `graph/data` 和后续 Evidence/训练输出。传输前另查可用空间和 inode。

日常从 v2 Parquet 读取训练输入，不依赖读取百万原始 JSON；但完整 provenance 核验、build 和恢复不能据此省略原始数据与 v1。迁移完成并验收前，源端数据不要删除。

## 3. 各部分输入输出

### 鉴定与 Agent

`libraryadd.xml + MS2 输入 → LipidExplorer → 候选及分数/匹配结果`。

清洗复核传给引擎的是 `source_file` 与 `input`，包含前体 m/z、极性、峰表和有关参数；真实标签、历史正确答案不进入候选搜索。复核把输入 adduct 设为 null，由引擎统一处理候选，使用完整 ordinary CSA 候选池评估真实答案排名。

Lipidagent 对请求做规范化，调用同一引擎，输出 run_id，并在 `Lipidagent/runs/` 下保存请求、`normalized_request.json`、`identification_result.json`、`evidence_snapshot.json`、`library_manifest.json` 等。Agent 的 evidence 文件不能仅凭同名就当作 graph 的 `EvidenceSnapshot` 训练输入，需检查 schema/适配。

Agent 与清洗复核当前参数并不完全一样：例如 Agent 的宽前体门限为 15 ppm、每类显示预算为 3，清洗复核为 10 ppm、每类预算为 30。迁移前后对比必须统一入口和参数，不能把不同默认参数的结果差异当作服务器迁移错误。

### 清洗与训练输入

`graph/data1 四源 → v1 冻结 staging/分组 → scripts/data1_records_v2.py → v2 成员层、共享谱图、用途清单及审计`。

| v2 子目录/文件 | 内容与用途 |
|---|---|
| `cleaned/` | 每条有效成员各自的派生 JSON，保留身份和 RT |
| `records/` | 逐成员 Parquet，含原始元数据、路径及成员自己的峰序映射 |
| `spectra/` | 共享的数值谱图 Parquet；同谱不代表同一分子 |
| `manifests/master.parquet` | 最终用途、质量、审查和 split 的权威成员表 |
| `manifests/pretrain_theoretical.parquet` | 理论谱 train 预训练清单 |
| `manifests/rerank_candidates.parquet` | 实验重排候选总体；使用前按 split 筛选 |
| `manifests/rerank_current_audit.parquet` | 当前引擎成员级候选复核 |
| `splits/`、`pairing/` | 冻结分组及结构配对候选 |
| `audit/`、`reports/`、`config/` | 验收、报告及版本合同 |
| `checkpoints/`、`engine_cache/`、`shard_index.parquet` | 数据处理恢复、候选缓存、分片索引；不是已训练神经网络权重 |

JSON 内 eligibility 是组审查前状态，训练选择以最终 master 为准。`iter_record_inputs` 返回完整有效成员视图，不代表返回的每条成员都能进入监督训练。

现有 graph rerank 以候选证据结构及训练标签为输入，输出重排分数、模型 checkpoint 和评估指标。v2 的 cleaned JSON 不是可直接交给现有 `EvidenceDataset` 的完整图证据。

## 4. 当前数据与训练状态

- 清洗交付：`COMPLETE_WITH_REVIEW`；最终验收 `PASS`。待审查字段如实保留，不表示全部元数据已确证。
- 有效成员 1,160,342：MoNA 1,078,176；lipidmaps 1,443；LipidSearch 44,944；MS2Lipid 35,779。另 4 条缺失峰表记录隔离。
- 唯一数值谱图 640,339；没有因为同谱而删除成员身份或不同 RT。
- 用户指定 MoNA 为理论谱，其他三源为实验谱。
- 理论预训练 train 清单为 415,967 份唯一谱图；严格高分辨实验 train 清单为 472 份唯一谱图。
- 实验 rerank 候选成员 73,523：Top20 命中 73,266，漏召回 257，执行错误 0。命中中严格高分辨 634，仪器/分辨率未知 72,632；不得全部称为已确认高分辨实验谱。
- 当前 v2 尚未完成全量图 Evidence，也未基于 v2 完成新模型训练。
- `TRAINING_STATUS.md` 记录的是 2026-09-16、1,939 谱图的旧版训练，规则库哈希也不同。其训练结果不是当前 v2 百万谱训练结果。历史成果位于 `graph/artifacts/lipidexplorer/scientific_v1` 等目录。

权威当前方案：`docs/lipidexplorer/TRAINING_PLAN_MS2_CE_RT_20260923.md`；数据交付说明：`DATA1_RECORDS_V2_RESULT_20260923.md` 和 v2 README。

RT 数值保留，但实测/预测来源、单位、方法未确认时，不作为已校准的监督信号。MoNA 理论谱不等于 RT 一定为预测值。CE 同样不能无依据混合 eV、V、NCE 或将缺失设为真实 0。后续元数据补全应写独立扩展层并版本化。

## 5. 冻结版本与路径迁移

当前 libraryadd SHA256：
`d65e16f420b1baf3f495dbfbee638b8519990b84f20792879c423ec121d7fda1`

当前 v2 producer SHA256：
`c5f96e54974650808d6dafd88e4f8c4918959fcb6f29cb7e2ac6070cedf7d501`

v2 版本：
`49482863a1014db7ba54e59737b26b5e68b8754d4eb533ff205d4ea1d4ccc474`

完整配置见 `graph/data_cleaned_v2/config/frozen_config.json`。本次交接只增加文档/迁移附件，没有修改冻结算法、规则或清洗数据。

**最省事的迁移方式是目标服务器继续使用 `/data/hyxiang/software` 作为工作区路径。** Python 解释器可安装在新位置，命令中的 PY 随之更换。

若工作区路径变化，需要处理：

1. Parquet、派生 JSON、checkpoint 和索引中的 `raw_path`、`cleaned_path` 等旧绝对路径；v2 冻结配置的 v1 source 也是绝对路径。
2. `graph/rerank/doctor.py` 中工作区、旧解释器/测试入口等硬编码路径，以及 CLI 默认库路径。
3. `artifacts` 的绝对软链接；可在目标根目录、确认该名称尚不存在时执行 `ln -s graph/artifacts artifacts` 建立相对链接。
4. Lipidagent 的路径输入白名单：默认 `input_roots` 没有覆盖 `graph/data_cleaned_v2`，使用路径工具时需明确配置允许的数据目录。

纯 v2 Parquet 读取生成器接受新根路径，但这不代表整个 pipeline 已可随意搬目录。可由目标服务器管理员配置旧路径兼容入口；注意代码中的 `Path.resolve()` 会解析软链接，仍须做实际验收。若不能保留兼容路径，应实现并测试独立路径映射/迁移层，输出新版本清单，保留原始 provenance；不要直接对 Parquet 做文本替换，也不要批量改冻结 JSON 后继续冒用旧哈希。

## 6. 环境交接

源解释器：`/data/hyxiang/anaconda3/envs/software/bin/python`，Python 3.12.13。

| 包 | 源端已观察版本 | 说明 |
|---|---|---|
| numpy | 2.2.6 | 数值运算 |
| rdkit | 2026.3.1 | 化学结构 |
| torch | 2.5.1+cu121 | 现有模型；目标 GPU 驱动兼容性另验 |
| pyarrow | 25.0.1 | Parquet |
| duckdb | 1.5.5 | 数据查询 |
| pydantic | 2.11.7 | Agent 数据模型 |
| fastapi / uvicorn | 0.116.1 / 0.35.0 | 使用 API 服务时需要 |
| pytest | 9.0.2 | 测试 |
| PyYAML | 6.0.3 | 历史相关工具 |

这些是源端版本记录，不是已在新服务器验证的锁定环境。当前 pyarrow、duckdb 位于工作区 `.tmp/data_cleaning_deps`，由 `graph/data_cleaning/__init__.py` 加入搜索路径。新服务器应将这两个包装入正式 Python 环境；不能因为没有拷贝隐藏 `.tmp` 就漏装它们。

新环境可使用附件 `migration/requirements-observed.txt` 安装所列非 Torch 依赖；Torch 单独按目标系统与 GPU 条件配置，再验证版本与可用性。不要直接复制 Conda 可执行文件目录当作通用跨服务器安装包。源端未证明目标 GPU 可用。

根目录 `pyproject.toml` 属于旧 `rulelib` 项目，dependencies 为空；`pip install .` 不能完成当前整套环境安装。Lipidagent 自身 pyproject 也只声明 pydantic，不能替代引擎和数据依赖安装。

确定性鉴定不需要大模型密钥。只有可选解释层需要重新配置 `DIEQIYUN_API_KEY` 等环境变量；不要把个人密钥、`.env`、Codex/SSH 配置装进交接包。MCP SDK、读取 Excel 常用的 openpyxl 在所查源环境未安装，按后续实际功能另装，不声称这些功能已验收。

## 7. 复制与目标服务器验收

附件 `migration/transfer-core.txt` 是主体迁移清单，`transfer-repro-extra.txt` 是重建和历史成果补充清单。路径相对源工作区。下面的目标用户名、主机和路径需要替换；这里只提供命令，本次没有执行远程传输。

```bash
cd /data/hyxiang/software
rsync -a -r --info=progress2 --files-from=docs/lipidexplorer/migration/transfer-core.txt ./ USER@HOST:/data/hyxiang/software/
rsync -a -r --info=progress2 --files-from=docs/lipidexplorer/migration/transfer-repro-extra.txt ./ USER@HOST:/data/hyxiang/software/
# 上游材料较大，另行传输；未来补齐 RT/CE 来源时很重要。
rsync -a --info=progress2 graph/data/ USER@HOST:/data/hyxiang/software/graph/data/
```

清单包含 scripts/tests 历史归档，其中旧版脚本可能依赖 `rulelib/` 或其他 benchmark 输入；这不代表新流程应切回旧引擎。若还需完整运行旧 benchmark，单独保留其依赖；不要在新环境盲目运行全部历史脚本，尤其带清理、删文件或改库功能的脚本。当前推荐验收限定于下述明确入口。

在新服务器激活正式环境后：

```bash
PROJECT_DIR=/data/hyxiang/software
cd "$PROJECT_DIR"
export PYTHONPATH="$PROJECT_DIR:$PROJECT_DIR/Lipidagent"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
PY=python

# 代码、规则库与冻结配置的传输一致性；该文件不含全部数据分片哈希。
sha256sum -c docs/lipidexplorer/migration/source-code.sha256

# 数据与模型依赖必须在正式环境可导入。
"$PY" -c 'import numpy,rdkit,torch,pyarrow,duckdb,pydantic; print("imports OK"); print("torch",torch.__version__,"CUDA",torch.cuda.is_available())'

# 明确校验当前规则库。
"$PY" -m lipid_agent validate-library --library "$PROJECT_DIR/libraryadd.xml"

# 当前清洗测试：源端本次重新执行，18 passed。
"$PY" -m pytest -q tests/test_data1_records_v2.py tests/test_data_cleaning.py

# 只读抽样：不打印整个峰表，不启动训练。
"$PY" -c 'from scripts.data1_records_v2 import iter_spectrum_inputs; r=next(iter_spectrum_inputs("graph/data_cleaned_v2","theoretical","train")); print(r["spectrum_key"],len(r["mz"]))'
```

完整复制原始数据、v1、v2 并处理路径后，再进行全量核验：

```bash
"$PY" scripts/data1_records_v2.py verify --output "$PROJECT_DIR/graph/data_cleaned_v2" --workers 16
```

verify 会写验收报告；运行前保留源端 audit 原件以供对照。不要为了验证迁移直接重跑 build/recheck：它们是构建与恢复操作，会写数据或缓存。可在源端对相同 rsync 清单使用 `--dry-run --checksum` 与目标再比较，确认数据内容一致；这会额外读取所有文件，耗时需按数据量预留。

当前 `LipidExplorer.cli` 对 `--library PATH validate` 的子命令自动推断存在解析问题，本次实际执行返回参数错误；所以上面采用 Agent 的规则库校验入口。此处没有修改冻结 CLI。预测时显式使用 `predict --library PATH --input FILE`，输入输出与参数按照该入口 schema 配置。

规则库文件当前权限较严格，目标运行用户需具备读取权限；仅在所需用户/组范围内配置访问。项目输出目录应可写。

## 8. 后续训练与已知限制

迁移验收完成后，按现有训练方案依次开展：冻结 split 与基线 → 理论谱表征预训练 → 实验谱适配 → 当前引擎图 Evidence 生成与审计 → 候选重排 → 有单位/来源的 CE 条件建模 → 方法内 RT 校准与融合 → 分组内部及外部评估。

已有读取生成器不会自动给 DataLoader 多个 worker 分片，训练前必须分配分片或 record_uid，避免各 worker 重复读完整数据。不得将真实标签、历史正确排名或未确认 RT 当作可用输入泄漏给模型。

保留 257 条候选漏召回用于端到端评估，不能只评估 Top20 命中子集后声称全流程准确率。现有数据曾按历史 Top20 筛选，内部 test 不是无偏全库或独立外部数据。

旧引擎存在匹配峰总强度为 0 时的除零边界缺陷，本次清洗没有修复引擎；相关成员被保留并按统一有效峰规则分流。诊断在 v1 audit 中。数据验收通过不等于所有任意输入的引擎边界情况均已修复。

交接完成标准：清单齐全、当前规则/代码哈希相符、依赖可导入、当前库校验成功、18 项清洗测试通过、v2 可读取；完整复现交接还需原始数据/v1/历史成果到位、路径核验及全量 verify 通过。目标服务器验证尚待实际复制后执行，不将源端成功等同于目标部署成功。
