# LipidExplorer / graph：V2 训练实施方案与 Agent 执行合同

更新：2026-09-23。工作区：`/data/hyxiang/software`。本次是方案重写，未启动训练，未修改冻结数据、规则库或引擎。旧方案保存在 `archive/TRAINING_PLAN_MS2_CE_RT_20260923_before_v2_rewrite.md`。

## 1. 本轮目标、范围与建议审查结论

采纳网页版建议的主线：**理论谱自监督预训练 → 实验谱自监督适配 → 固定 LipidExplorer 图证据 → CSA 关系重排微调**。先完成 MS2 主模型与对照，再开展 DreaMS、关系消融和混合谱评价；CE/RT 元数据恢复可同时进行，条件分支不进入首轮主模型。CE/RT 被推迟到有证据支持的阶段，不是永久放弃。

输出层级固定为 `CSA=(class_key, subclass_key, adduct)`。链候选是同 CSA 下的不同解释，不是已经获得独立真假标签的精细结构。不能由 CSA 指标推导 sn、双键位置或立体结构鉴定正确率。

网页版方案需要以下修正，执行时以本文件为准：

| 建议中的问题 | 本版决定 |
|---|---|
| 在实验 validation 子集“训练”迁移 probe | probe 只在固定 train 子集拟合，在 val_model_selection 评价；validation 不参与梯度 |
| Broad≈40,600 与全部实验自监督数据混用 | 明确两个视图：Rerank-Aligned 40,600；Broad 43,338。主适配用 Broad，前者做控制对照 |
| 同谱多真实标签自动变成多正例 | 不自动合并；v2 主监督清单已要求 reliable_csa_count=1，保持不变；有独立审核证据才能另建多正例扩展 |
| 独立输入组总权重 1 就能完全消除同谱重复 | 训练以 spectrum_key 为外层单位，再选输入组；同谱有不同输入时也不因输入数量增加总权重 |
| 20% 质量 mask 加逐 token 重建 | 首版每视图只 mask 一个质量 token，避免多重相同 token 无法唯一匹配目标；多质量 mask 需集合目标或明确可识别性测试后另做消融 |
| “现有 encoder 保持不变”即可预训练 | 当前无 mask 接口，需最小兼容扩展；保留无 mask 前向与原有权重键的兼容性，并验收 |
| 所有 Top20 漏召回的 full-pool MRR 都为 0 | 区分 full pool 与 budget pool；只有在相应评价池缺席才记 0，真实排名 >20 不等于 full pool 不存在 |
| A1/A2 直接用于现有 ablations.py | 旧代码编号含义不同；新配置使用独立 experiment_id 和 relation_variant，不复用含混编号 |
| Evidence 缓存仅 hash 谱图和 library | 加完整引擎参数、代码、schema、预算；raw_index 和 UID 绑定也必须验证 |
| 主结果测完 test 再反复决定消融 | 所有主对照与机制协议在开 test 前登记；后续新方案另标探索性，不反向修改主结论 |

不要求预训练或适配一定胜出。若 A3 不优于 A2，部署候选可以是 A2；若都不如规则基线，保留负结果并回退，不能只交付最有利的子集结果。

## 2. 冻结资产、数据规模与计数口径

权威引擎：`LipidExplorer/`；权威规则库：`libraryadd.xml`。禁止新训练调用旧 rulelib 引擎替代它。

- libraryadd SHA256：`d65e16f420b1baf3f495dbfbee638b8519990b84f20792879c423ec121d7fda1`。
- v2 version：`49482863a1014db7ba54e59737b26b5e68b8754d4eb533ff205d4ea1d4ccc474`。
- 数据根：`graph/data_cleaned_v2`。有效成员 1,160,342，唯一数值谱图 640,339，缺峰隔离 4 条。
- MoNA 为理论谱；lipidmaps、LipidSearch、MS2Lipid 为实验谱。成员身份、原始 RT 与条件均保留。
- 当前完成的是候选池复核；v2 全量 Graph Evidence 与新训练尚未完成。1939 谱的旧 checkpoint/报告仅为历史结果。

### 2.1 理论谱：为什么训练不是一百多万条

| split | 成员数 | 唯一谱图 | 当前质量合格唯一谱图 |
|---|---:|---:|---:|
| train | 783,135 | 420,973 | 415,967 |
| val | 130,515 | 70,631 | 69,843 |
| test | 164,526 | 87,126 | 86,281 |
| 总计 | 1,078,176 | 578,730 | 572,091 |

共享峰表不会删除成员。纯谱图自监督不需要重复计算同一输入；成员层继续服务来源追溯、条件和监督标签任务。train 中质量排除的 5,006 份谱均少于 3 个正强度峰，保留在原始 v2 中。验证和测试组不进入任何阶段梯度更新。

### 2.2 实验自监督视图与监督视图

| 视图 | train 唯一谱图数 | 用途 |
|---|---:|---|
| Experimental-Strict | 472 | 确证高分辨的小样本诊断 |
| Experimental-Unknown | 42,866 | 数值质量合格、分辨率未知，明确保留 unknown |
| Experimental-Broad | 43,338 | Strict 与 Unknown 的并集；本轮主实验域自监督适配 |
| Experimental-Rerank-Aligned | 40,600 | rerank_eligible 的 train 唯一谱；对齐下游样本范围的控制实验 |
| Experimental-LowResolution | 523 | 已确认低分辨，独立挑战视图，排除于主适配 |

Broad 条件：`status=valid AND spectrum_origin=experimental AND split=train AND spectrum_pretrain_eligible AND resolution IN (high_resolution_supported, unknown)`，按 spectrum_key 去重。它不要求结构标签正确，因此可以包含不合格监督标签的无标签谱图。Unknown 不能改名为高分辨已确认。当前严格读取生成器不提供 Broad，必须新增 overlay 视图与 reader。

| 实验 rerank split | 成员数 | 唯一谱图 | 完整引擎输入数 | 当前 Top20 命中 |
|---|---:|---:|---:|---:|
| train | 55,060 | 40,600 | 40,603 | 54,845 |
| val | 12,810 | 11,462 | 11,462 | 12,787 |
| test | 5,653 | 4,225 | 4,225 | 5,634 |
| 总计 | 73,523 | 56,287 | 56,290 | 73,266 |

257 个成员当前未命中 Top20，不代表都是 full-pool absent。监督训练有效数还需扣除无正例、少于两个 CSA、无效图等，必须逐原因统计。训练后不能把减少后的分母冒充全体实验候选。

以上是当前基准计数。Agent 必须从 master 重算并写入报告；若不一致先解释数据/路径/版本变化，不能硬编码计数强行通过。

## 3. 数据隔离和评价协议先于训练

1. 保留 v2 leakage_group_id 和 train/val/test；不得按文件重新随机划分，不重新用全数据做 5-fold。
2. 在所有域的 val 泄漏组上统一划分 val_model_selection 与 val_calibration，使用固定 SHA256 分桶约 80/20，固定 seed。先按组全局生成映射，再分别关联理论和实验记录；不能每个数据源各切一次。记录实际组数、类别、来源覆盖，不承诺成员数正好 80/20。
3. 所有预训练、域适配、probe、预算选择和 early stop 仅使用 train 拟合、val_model_selection 选择；val_calibration 暂锁定。正式独立置信度校准才使用 calibration；RT fusion 的拟合使用 train OOF，不占用 calibration 来训练排序头。
4. test 不参与归一化、mask 目标范围、预算、候选选择、early stop、方法适配或超参搜索。允许冻结脚本自动生成测试证据及完整性审计，但不得用测试性能反馈调参。
5. 分组检查覆盖 spectrum_key、molecule_id、coarse/connectivity alias 及现有冻结组。新建研究/方法留出协议时，理论预训练的身份排除也要重新建立；不能只重切实验集。
6. 主体结果限于历史 Top20 筛选总体的内部留出。外部无筛选原始数据另做评价；不能称为无偏全库准确率或真实 FDR。
7. 固定测试 opening manifest：列出所有模型、权重哈希、种子、预算、指标、消融及压力测试配置。正式开 test 后，不再更改本轮选择规则。

## 4. Phase 0：版本、数据读取与可恢复执行基础

产物根：`graph/artifacts/v2_training/<run_id>/`，run_id 不覆盖已有实验。新训练清单放在该根 `manifests/`，不要修改 v2 的 master、JSON、split 或 config。

run_manifest.json 至少保存：数据版本及 master/split/清单 SHA256、库哈希、引擎代码清单哈希、训练代码哈希、git commit 与 dirty diff 摘要、Python/Torch/CUDA/设备、配置哈希、evidence schema、随机种子、各视图计数、split 规则、来源路径、依赖版本、状态及恢复入口。不要使用含混的 data_v2_hash 指代未定义的整目录哈希。

新增三个独立数据接口：

- TheorySpectrumDataset：唯一 spectrum_key，只返回 precursor/polarity/mz/intensity/valid mask 与审计用 ID。
- ExperimentalSpectrumDataset：strict/broad/aligned 等显式视图，无标签自监督；不将 provenance ID 当模型特征。
- RerankEvidenceDataset：成员到 evidence 的映射，保留 record_uid、独立输入组、spectrum_key、可接受标签集和审计状态。

### 分片、采样和恢复必须通过测试

- 先通过零 worker 单进程参考，再实现 rank×worker 分片。采用稳定 SHA256，不使用 Python 内置随机 hash；num_workers=0 按 1 个读取者处理。
- 更优先将清单预分片以免每个 worker 扫描全库。证明一个 epoch 各 rank/worker 的样本交集为空、并集等于目标清单。
- DDP 还需处理各 rank 样本数不等、尾批和梯度同步，不能仅靠 hash 分桶就认为不会挂起。重复补齐、drop_last 或 join 策略必须记录；统计被丢弃或补齐的 ID 与权重。
- 纯谱图按唯一 key 采样；主 rerank 每 epoch 按 spectrum_key 采样，再在其独立 engine input 组中确定性轮转/抽样。成员用于追溯，同一谱不会因复制更多获得更高总权重。
- 默认不再叠加 class-balanced 采样；若做 source/study 平衡须独立实验。不要同时用组均匀 sampler 和 1/n 权重造成双重降权。
- checkpoint 保存模型、optimizer、scheduler、AMP scaler、Python/NumPy/Torch CPU/CUDA RNG、epoch、step、sampler/分片状态、配置与输入版本。第一版保证 epoch 边界可复现恢复；只有实现并测试微批游标后才声明 step 级精确恢复。
- 数据 reader 不加载百万 JSON 到内存；按 Parquet 分片流式或有界索引加载。重启 worker 不得改变样本集合或 mask 复现规则。

峰 bucket 为 128/256/512/1024。首轮主协议维持现有 max_encoder_peaks=1024；先报告长度分位数和超过上限比例。超限采用只依赖输入的确定性强度选择及固定平分规则，禁止用候选/真值选峰；引擎始终用完整输入谱。截峰必须重建 raw_index→encoder_index；未保留峰的匹配边显式裁除并计数，不能错误索引或伪造零 embedding。全峰动态长度可另做 pilot，不在运行中因 OOM 临时改变主实验政策。

门槛：计数与冻结数据吻合、跨 split 泄漏 0、worker/rank 重复 0、恢复测试通过、谱图 ID 不进入特征、CPU 1000 条与 GPU 小批数值检查通过。硬件不满足时完成可运行实现与测试，报告阻塞和恢复命令，不伪造训练完成。

## 5. Phase 1：Native 理论谱自监督预训练

### 5.1 保留现有 backbone，增加兼容的 mask 接口

当前 NativeSpectrumEncoder 为 d=128、2 层、4 头，质量 Fourier 64 维、前体差 Fourier 32 维、强度 16 维；输出 zS 和 Hpeak。m/z/前体及 Fourier phase 使用 float64，Fourier 输出 float32。不能先将 m/z 降为 FP16 再恢复 float64。

目前 forward 没有 mask 参数。新增可选 mask 输入/预训练 wrapper，默认关闭时维持原逻辑及输出；预训练 head 和 mask 参数与可迁移 encoder 权重分开保存。严格列出 missing/unexpected keys，不用无条件 strict=False 隐藏错载；无 mask、eval 模式的旧新前向应一致。

### 5.2 首版目标与防止泄漏

首版主任务为单质量遮挡 + 强度遮挡，使用同谱两个视图：

- mass view：每谱随机选一个有效正强度峰，遮掉其 m/z Fourier 和 delta Fourier，替换成训练专用 mask 特征；保留该峰强度及其他未遮挡峰。预测 1 Da bin 和 bin 内残差，loss 为 CE(bin)+SmoothL1(residual)。质量 token 仍可参与注意力，不等同于 padding。
- intensity view：另一个视图随机遮挡 20% 有效峰强度特征，质量可见，预测 `log1p(100 × I/Imax)`，SmoothL1。目标来自未扰动谱；归一化过程不得重新暴露被遮挡值，Imax 的定义及是否来自原谱明确记录；质量与强度任务分别计算，不把同一 token 的两个特征都变成无法识别的一组相同占位符。
- 每谱先平均自己的有效目标 loss，再按谱平均，避免长谱贡献更多梯度。总损失 `L_pre=L_mass+0.5*L_intensity`。
- bin 范围由 train 得到，保存边界和 underflow/overflow 类；越界 val/test 计数公开，残差损失只在范围内定义。
- 不给 decoder 原始目标 m/z、raw_index 的质量排序含义、真值结构、CSA、历史排名、引擎分数、CE 或 RT。对质量排列等变性做测试，避免重引入位置泄漏。

为什么不照搬 20% 质量逐 token 遮挡：当前无位置编码，若多个峰的质量/差值都被遮挡且强度相同，token 可能完全相同，却被要求分别回归不同质量。首版一个质量 mask 消除该歧义，20% 强度 mask 不受此问题影响。后续若改多质量 mask，使用置换不变集合/分布目标或证明可识别性，并作为独立实验，不静默替换训练任务。

mask 泄漏测试：固定 mask 和可见部分，仅改变隐藏目标，送入 transformer 的该视图必须不变（目标范围/用于目标归一化的约定单独检查）；只改变被隐藏 m/z 后，不允许 delta 或其他旁路恢复答案。导出及加载 encoder 后能正常接现有 reranker。

### 5.3 初始参数与 checkpoint 选择

AdamW lr=3e-4，weight_decay=1e-2；effective batch=256；warmup=5%，cosine，grad_clip=1，最多 20 epoch。先做 1000→5000 谱 profiling 再全量；BF16 仅在支持且检查通过时使用，否则 FP16+scaler 或 FP32。浮点精度敏感步骤在 autocast 外运行。

每 epoch 约 1625 个 optimizer step（完整尾批时 1625，drop 策略另记）。吞吐、显存、峰长和实际步数通过 pilot 实测，不承诺训练时长。并行 CPU Evidence 工作需限制 OMP/BLAS 与 worker，避免耗尽 IO/RAM。

预训练 best.pt 按理论 val_model_selection 的固定 mask 重建 loss 选择；mass/intensity 分别记录。每次验证固定 mask seed，不能拿不同随机难度比较 checkpoint。last.pt 用于恢复。

迁移 probe：固定 train 独立输入子集拟合相同小型下游 head/固定 rerank 图头，仅 val_model_selection 子集评价，不能在 val 拟合。若使用 rerank probe 必须等待 Evidence pilot 合格。随机 encoder 与预训练 encoder 共用训练/评价样本、head、步数与选择预算。probe 是迁移诊断，不保证预训练一定提高。

交付：encoder_best.pt、last.pt、完整 config、曲线 TSV、mask/迁移验收、profiling.json、probe 对照。不把 train loss 降低等同于下游有效。

## 6. Phase 2：实验谱自监督适配

从 Phase 1 best encoder 初始化，主视图为 Broad 43,338 份唯一 train 谱。Strict 472 做诊断，Aligned 40,600 做数据范围控制；三者分别命名，不混淆。

继续相同自监督任务，不使用标签或未知 RT/CE。初始采样 80% 实验、20% theory replay；一个 adaptation epoch 定义为 Broad 实验谱遍历一次，约配套 N_exp/4 个理论采样，理论允许跨 epoch 变化。保存实际曝光次数，不能把任意固定 step 叫“全量一个 epoch”。

encoder lr=2e-5，weight_decay=1e-2，effective batch 128–256；先 5 epoch，预登记上限 10，warmup 5%。以实验 val_model_selection 重建指标选 best，理论验证监控遗忘；与不适配 P0 对比固定下游 probe。主 P1 不允许使用实验 val 进行自监督梯度更新。

Theory–Experiment alignment 是可选 P2，主线之后执行。使用 pairing overlay 中可核实的 identity/adduct 和 train-only 正例；共享峰多身份、结构分辨率不足的条目不能硬配对。若采用一致性/VICReg 或对比学习，先设计塌缩检测、假负例屏蔽与 batch 统计测试；梯度累积不等于 VICReg 的大微批协方差。

## 7. Phase 3：Evidence pilot、缓存与全量生成

这条 CPU 工作在 Phase 0 通过后可与预训练同时推进；不依赖已训练 encoder。

### 7.1 引擎与证据合同

用当前 LipidExplorer、libraryadd 和冻结 recheck 参数，adduct 不由真值注入，class/链不由答案过滤。参考 `graph/data_cleaning/recheck.py`，例如 wide gate=10 ppm、每类预算=30；展示预算不是 neural CSA 预算，不能混为一谈。完整配置写入 manifest。

CSA baseline 必须来自展示裁剪前完整 ordinary 候选池：`b_H=max(final_score_C)`。结构化 Graph Evidence 含 peaks、candidate inventory、预算候选、理论碎片、MATCH/PARENT/CHAIN、rule/option 绑定、UID、有效性与审计。CSA 池复核缓存只含摘要，不能冒充完整图 Evidence；Agent 的证据快照也不能直接替代它。

最终排序输入严禁包含真实身份、历史 rank、真实 adduct；神经编码器/GNN 不输入 grade、coverage、id_score、final_score 等规则聚合分数。baseline 只经末端融合，预算按 baseline 选择是明确已有机制。

### 7.2 500–1000 个 train/val_model_selection 成员 pilot

覆盖四源中实际实验源、正负极性、不同峰长/CSA 数、composition-only、无 MATCH、PARENT/CHAIN、同谱不同 raw_index、已知漏召回。特殊无效边界若没有自然样本，另用合成夹具，不修改数据凑覆盖。

必须验证：

- 导出 OFF/ON 引擎候选与分数逐项等价，平分规则明确；序列化容差如必要预先规定。
- 完整 pool 最大分数不被显示/每类/每链预算截断。
- 候选 UID 稳定；每条边都在同一候选图，cross-candidate edges=0。
- 原峰 raw_index、共享 canonical 顺序、encoder 裁剪后索引映射正确。
- ambiguous parent 不任意挑选父节点；无效候选与无神经证据 CSA 正确 fallback。
- 不注入真值，不按真值补候选，改动标签不改变 Evidence。
- cache 冷启动/命中输出一致，重启恢复不产生额外/缺失成员。

### 7.3 缓存不能丢失输入合同

定义 evidence_cache_key 为完整规范化引擎输入（包括 RT、CE、容差等当前已参与输入的字段）、引擎代码哈希、library 哈希、参数、schema、预算/峰政策的组合哈希。GT 不入 key。即使主模型暂不用 RT，也不擅自从已有引擎输入 key 删除 RT。

缓存共享计算与成员身份分离：`record_uid → engine_input_key → evidence_uid`，每成员保留标签与原峰映射。如果忽略 source_file/raw_index 来共享缓存，必须证明它们只影响 provenance，并将所有 peak/fragment/candidate 引用重新绑定到确定的缓存规范 UID。若无法证明，宁可细分缓存，不按谱图相同直接复用成员 UID。

先建立 computation fingerprint 与 binding fingerprint，允许共享规范化计算结果再生成成员绑定。当前 56,290 是完整引擎输入种类基准，不保证图 Evidence 实现一定刚好产出同样数量。新 key 若更多或更少必须给出解释和等价性证据。

全量覆盖 73,523 成员，包括 257 Top20 miss。逐记录状态为成功/不可建图/引擎错误/池内无正例等，不静默删除。新错误的记录留在端到端分母并报告基线回退。只读生成测试证据可以按冻结脚本进行，但模型选择报告屏蔽 test 性能。

## 8. Phase 4：预算与正式 A0 基线

默认 20 CSA ×5 链候选、1024 encoder peaks。先在 train 与 val_model_selection 审计 truth-in-budget、truth-neural-valid、图规模、CPU/GPU 成本。若默认满足预登记召回目标（如 99.5%），直接冻结；否则有限比较 CSA=10/20/30/50、链=3/5/10，记录搜索预算，不能看 test 再扩大池。

99.5% 是目标而非保证；不得通过删除难例或按答案补池达到。neural_valid 率与 truth-in-pool 率分别报告。预算改变会改变可召回集合，所有 A0–A3 对照必须使用同一版本重算。

基线和评价显式输出三种口径：

1. full_pool_baseline：完整 ordinary CSA 的原始最大分数排序；若答案第 25 名则 RR=1/25。
2. budget_pipeline：只对冻结预算池给出排序；预算外真值的 Top-k/MRR/NDCG=0。当前 257 Top20 miss 在 20 CSA 协议下如此计数。
3. given_truth_in_budget：池内条件指标；额外单列 neural_valid 子集，不能替代总体。

若另做“重排 TopK 后拼接完整尾部”，必须单列 tail-preserving 系统，保存尾部排序规则，其 MRR 与 budget-only 不同。首轮主结果为 budget_pipeline；full_pool_baseline 保留诊断和迁移基线。

baseline scale 按 train 独立输入的 CSA 最大分数集合拟合 `B=P99(abs(b_H))`，写入配置与模型 buffer，val/test 不 refit。当前 `BaselineScaler.fit_from_dataset` 遍历候选分数，未保证按 CSA 最大值及独立组聚合，不能直接假定符合本合同；新增明确聚合路径和数值测试。所有对照使用同一 B，验证加载/推理 B 与训练相同。

## 9. Phase 5：监督重排与公平对照

模型保持：SpectrumEncoder → 候选局部 P/F/R 关系图 → 3 层 RelationGNN → fragment pooling → q_C → CSA HardMax → bounded residual。

`delta_H=max(q_C)`；只对同谱 neural_valid CSA 中心化；`A=0.5*sigmoid(a_raw)`；`s_H=b_H/B+A*tanh(centered_delta_H)`。无效 CSA 残差 0，少于两个有效 CSA 时保持现有回退语义。分数不是概率。

| 显示名 | 独立 experiment_id | 初始化 |
|---|---|---|
| A0 | v2_rule_baseline | 无神经网络 |
| A1 | v2_native_scratch | Native 随机初始化 |
| A2 | v2_native_theory | Phase 1 encoder |
| A3 | v2_native_theory_exp | Phase 2 encoder |

新编号不传给旧 `ablations.py`；relation_variant 使用 full/no_parent/no_chain/no_match/no_parent_chain/shuffled_parent/shuffled_chain 等显式名称，通过测试映射到实际代码。

### 训练约定

- batch 单位是完整谱图/独立输入及其全部预算候选，不能将候选图作为互相独立的分类样本。
- 首轮公平配置：各模型相同数据、图/head 初始化种子、损失、预算、训练步数上限与选择规则；A1 全网 lr=1e-4，A2/A3 前 2 epoch 冻结 encoder，再 encoder lr=1e-5、其余 lr=1e-4。weight_decay=1e-4、clip=1、effective batch=8–16、warmup=5%、cosine、最多20 epoch、patience=5。
- 冻结阶段明确 encoder eval/dropout 策略，A2/A3一致。补做同 lr、同解冻政策的 A1/A2/A3 控制运行，以隔离优化策略和预训练贡献；不要仅靠不同学习率的结果声称唯一因素是初始化。
- encoder 解冻后确认 optimizer parameter groups 覆盖全部应训参数，scheduler 使用真实 step；每阶段输出梯度检查。
- listwise loss：`logsumexp(s/T)-logsumexp(s_positive/T)+1e-3*mean(r^2)`，初始 T=1。仅有效排序样本参与 loss 均值；无正例或不足两个 CSA 记录 reason，不伪装普通全负分类。
- 当前 rerank_eligible 已排除 reliable_csa_count>1 的冲突谱，主线不把它们偷偷加回。多正例需独立审查允许集合；“不同可靠来源各说一种结构”仍不自动证明同谱观测中两者都为真。
- val 主选择指标为谱图组等权的 budget end-to-end MRR，次指标为相同口径 Top1，平分选较早 epoch；record 加权及 source 宏平均同时报告。失败/漏召回留在分母，避免模型用选择性失败提高指标。
- A1/A2/A3 使用 17、29、43 三个种子。不得按 test 选择最优 seed；分别报告及聚合。若共用一个预训练 checkpoint，明确误差只覆盖下游种子；完整训练链的随机性需额外重训预训练。

checkpoint 包含 encoder/GNN/head/fusion、B、预算、schema、库哈希、数据/配置版本、恢复状态。交付 best_mrr.pt 与 last.pt，不只保留权重而无配置。

## 10. 机制、DreaMS 与混合谱扩展

### 10.1 关系消融

主模型协议确定后，在相同初始化、预算和训练政策下分别重新训练：full、去 PARENT/CHAIN、去 PARENT、去 CHAIN、去 MATCH、打乱 PARENT、打乱 CHAIN。仅推理时删边是另一种鲁棒性实验，不等同于训练消融。

打乱只在候选内、同关系类型内，保持边数和端点类型，尽量保持度分布；边属性随新端点重新计算或采用有明确解释的控制策略，反向边同步重建。禁止跨候选连接。现有随机重连代码不能不经审核就当严格的拓扑因果对照。

只有 full 稳定优于无关系和打乱关系对照，才支持关系拓扑提供额外价值；否则只报告神经重排有效。不要把“Full 必须赢”作为验收条件。

### 10.2 DreaMS 对照（不阻塞 A0–A3）

实施前查阅官方代码/论文，核实版本、权重许可、输入要求、峰裁剪、global/token 接口及预训练语料与本项目重叠风险，并记录原始来源。不在当前文档假定任意 DreaMS 版本都支持逐峰向量。

优先独立实验 `v2_dreams_global_native_peaks`：DreaMS global 经投影提供 zS，Native 提供 Hpeak；这应称为混合编码器，不能称为完整 DreaMS 替换。记录参数量、冻结策略、训练预算以及 Native 初始化，避免额外容量被误算为预训练收益。

只有 token→raw peak_uid 可验证时才做全 token 替换；不能复制 global 给每个峰或对被模型删除的峰伪造有效零向量。外部预训练语料 overlap 无法排除时标为外部表示参考，不声称与 train-only Native 有同等无泄漏保证。资源/许可不可用时交付 blocked 状态及依据，继续核心主线。

### 10.3 混合/共隔离谱压力测试

预登记 lambda={0,0.05,0.10,0.25,0.50}，A/B 同 split、同极性；只有隔离窗元数据足够时才称物理共隔离模拟，否则称合成峰干扰。

固定以各谱 TIC 归一化后 `S_mix=S_A+lambda*S_B`，前体以 A 为目标；峰合并容差、零强度处理、强度缩放、A/B 采样与种子记录配置。lambda=0 必须验证与对应预处理后的 clean control 一致。这个评价目标是目标 A 的 CSA 保持能力，不等于同时正确鉴定混合物全部组分。

每个混合谱必须重新运行引擎候选生成、匹配、分数、Evidence 与 reranker；禁止复用 clean A 图。用 train/val 开发该生成器，冻结模型和混合协议后再在 test 上评价。报告 recall/Top1/MRR/Corrected/Damaged 随 lambda 的变化；不能把合成压力测试替代真实共隔离实验验证。

## 11. CE/RT 后续分支：保留详细路线但与主线隔离

### 11.1 当前条件覆盖

| 来源 | 有效成员 | RT 有值 | 输入 CE 非空 |
|---|---:|---:|---:|
| MoNA | 1,078,176 | 1,077,490 | 164,347 |
| lipidmaps | 1,443 | 1,363 | 1,443 |
| LipidSearch | 44,944 | 44,944 | 0 |
| MS2Lipid | 35,779 | 35,779 | 0 |

依据为 v2/audit/training_conditions_audit.json；字段存在不等于条件已确证。MoNA 非空 CE 为固定 45 V，不能单独证明连续能量学习。lipidmaps 有 eV、裸数值、负号范围、多档及 NCE/% 混合格式。

### 11.2 独立只读 metadata overlay

新增 acquisition_methods.parquet、record_conditions.parquet、metadata_audit.parquet，通过 record_uid 关联。保存原始值、解析值、单位、RT 类型、CE 模式、仪器、activation、method/run/study、证据文件/表/行与置信状态。不原地改 v2。

RT：区分 observed、observed_aggregate、reference、predicted、unknown。MS2Lipid S2 的 AverageRt(min) 仅对逐行可追溯记录确认为分钟/观测聚合值；ReferenceRT 独立保存，不当待鉴定样本的观测输入。80 个 study ID 不等于 80 个方法。method 至少有色谱模式、柱、梯度等证据，不用数据源名称代替。

CE：V、eV、NCE/% 分开，single/stepped/ramp/unknown 分开；多档保留集合，负号范围未确认前不取绝对值。缺失使用 mask/unknown token，不填物理 0，不从真实类别推断条件。

### 11.3 分支实施门槛与任务

CE：获得明确单位/模式、足够变化和可分组留出的条件后，增加小条件投影或 token，使用 condition dropout；单独实验 `v2_ms2_ce`。未满足门槛输出覆盖不足报告，不强行训练。

RT：先从一种有足够独立分子与来源证据的方法开始。候选自身描述符（C/DB、链数、O/修饰、ether、结构分辨率等）+方法→预测 RT/区间，再与 observed RT 比较。描述符来自引擎候选，而非该谱真实结构。composition-only 不伪造精确异构体。

先用小 MLP/回归基线，按方法报告 MAE/MedAE、区间覆盖；RP/HILIC 分开。同方法保留顺序只能在同 run/已对齐批次、间隔大于不确定性时监督。训练组按 leakage_group 做 5 折 OOF 得到 RT 兼容特征供 fusion 拟合，验证/测试只用 train 拟合模型；这不改变主 train/val/test。

RT gate：观测来源不明、单位不明、方法未知且无独立校准、候选特征不足或分布外时为 0；缺 RT 回退 MS2，图失效回退规则。新方法校准锚点需独立于被评价目标；不能用测试真实名称/RT 拟合后声称 zero-shot。

独立编号 `v2_ms2_rt`、`v2_ms2_ce_rt`，与 MS2 主模型在同一总体和条件可用子集做配对比较；加条件置乱和缺失回退对照。标签原本依赖参考 RT 的记录可能有循环验证风险，须单列标准品/独立确证与软件注释。不得从 softmax 或已筛选总体宣称真实 FDR。

## 12. 评价、统计与交付报告

预登记 Top1/3/5、MRR、NDCG、candidate recall、truth_neural_valid、Corrected/Damaged/NetWin、推理延迟/显存/失败回退率。多正例另列允许标签集定义，NDCG 的 relevance 与归一化公式固定。

同时给出 member 加权、unique spectrum/独立输入组等权、source 宏平均；无法确认独立采集就不称独立生物学重复。分层 source/class/subclass/adduct/polarity/resolution/CSA 数/原基线真值 rank/条件缺失状态，公开分母。

配对差异 CI 按 leakage_group 聚类 bootstrap（固定种子，初始 2000 次），不能把复制成员当 iid；若开展 study 外推另按研究组报告。A1/A2/A3 先固定三种子模型与配置，再一次性出 test 报告。全量评价包括没有可用神经图的样本，明确 fallback；新引擎失败单独计数，不悄悄过滤。

最终报告必须说明预训练是否有效、域适配是否有效、关系拓扑是否有增益、哪些来源退化、哪些条件尚不可用，以及历史 Top20 筛选限制。不能只给一张最优 accuracy 表。

## 13. 建议实现文件、阶段产物与验收

以下是拟新增接口，不是现在可运行的命令。Agent 实现后必须用实际 --help、smoke 和集成测试生成 RUNBOOK，不能把本节文件名当已经实现。

| 文件/目录 | 责任 |
|---|---|
| graph/training/protocol.py | 版本、split 子集、experiment_id、冻结 manifest |
| graph/training/spectrum_dataset.py | 三类自监督视图、bucket、worker/DDP 分片 |
| graph/training/pretrain_spectrum.py | mask 目标、数值精度、预训练/适配/恢复 |
| graph/training/build_evidence.py | pilot、唯一计算缓存、成员绑定、断点恢复 |
| graph/training/rerank_dataset.py | spectrum/输入组采样、标签审计、Evidence 绑定 |
| graph/training/train_rerank_v2.py | A1/A2/A3、optimizer 组、尺度与 checkpoint |
| graph/training/evaluate_suite.py | 基线/预算口径、各模型、分层与统计 |
| graph/training/metadata.py | 独立 CE/RT 来源 overlay，主线不依赖其完成 |
| tests/test_v2_training_*.py | 划分、mask 泄漏、索引、缓存、训练恢复、指标语义 |
| configs/v2_training/ | 所有参数配置与实验矩阵 |

允许最小修改现有 graph/rerank 模块以支持 mask、接口/尺度修正和兼容测试；不改 LipidExplorer 科学评分、libraryadd、v1/v2 冻结资产。若发现阻断科学正确性的引擎缺陷，单独记录和版本化修复方案，不能静默改库/引擎后继续复用旧缓存。

每阶段产物：

| 阶段 | 必交付 | 继续条件 |
|---|---|---|
| 0 数据工程 | run_manifest、view manifests、split审计、loader/profiling/恢复测试 | 计数解释完整，泄漏/重复为0，硬件实测 |
| 1 理论预训练 | encoder best/last、曲线、配置、mask测试、probe | 数值有限、迁移加载正确，报告实际收益 |
| 2 实验适配 | P1 checkpoint、strict/broad/aligned 定义、replay曲线 | 无val/test梯度，域退化有报告 |
| 3 Evidence | pilot报告、cache/binding索引、全量coverage与error表 | 导出等价、索引正确、无跨候选边、无标签注入 |
| 4 baseline | A0、B、预算报告、tie-break/指标测试 | full与budget分母明确，选择不看test |
| 5 主模型 | A1/A2/A3 三种子、best/last、val选择记录 | 独立可恢复运行；坏结果也保留 |
| 6 评价 | opening manifest、test报告、机制与可选扩展 | 冻结后评价，无选择性删难例 |
| 后续条件 | overlay、CE/RT/OOF与回退报告 | 满足来源条件再训练，不阻塞MS2主线 |

所有阶段维护 STATUS.json：pending/running/complete/blocked/failed，以及最后成功 checkpoint、失败原因、资源、准确恢复命令。长任务有日志、PID/调度作业 ID 和断点；提交后台任务后不得直接把状态写 complete。

最低关键测试：多worker/DDP集合不重不漏；mask目标无派生泄漏；多同强度峰质量任务可识别；无mask兼容；旧权重加载明确；full-pool/预算外真值指标正确；CSA scale聚合正确；重复组权重守恒；标签不影响Evidence；cache跨成员UID/索引正确；截峰不越界；导出ON/OFF一致；无图回退；resume与连续训练在声明精度下等价。先运行原有18项清洗测试确保没有破坏数据基础。

## 14. 可直接发给执行 Agent 的提示词

```text
请在 /data/hyxiang/software 实现并执行当前 V2 训练方案。

先完整阅读：
1. docs/lipidexplorer/TRAINING_PLAN_MS2_CE_RT_20260923.md（本文件为当前执行合同）
2. docs/lipidexplorer/PROJECT_HANDOFF_MIGRATION_20260923.md
3. graph/data_cleaned_v2/README.md 与 config/frozen_config.json、audit/final_acceptance.json
4. graph/rerank 的 model/spectrum_encoder/mass_encoding/dataset/exporter/graph/loss/baseline_scaler/train/infer/ablations
5. scripts/data1_records_v2.py 与 graph/data_cleaning/recheck.py

目标：完成 Phase 0 数据工程；在质量门槛通过后开展理论自监督预训练、实验Broad适配、全量图Evidence、A0–A3三种子重排对照和冻结评价。不得只运行旧1939训练脚本或把候选复核清单当图Evidence。CE/RT并行恢复来源，但不进入本轮MS2主模型。

先检查当前代码和已有产物，防止重复训练或覆盖其他实验。按本方案重算415967理论train、43338实验Broad、40600实验rerank train唯一谱等口径。若数量变化，调查并记录，不能硬凑。保留现有split与所有成员；v1/v2和规则引擎、XML只读。

先实现数据loader、mask/预训练接口、配置、checkpoint恢复和关键测试。数据worker/rank必须不重不漏。单质量mask首版不能照搬多token独立回归；m/z与delta同步mask。probe只在train拟合。正式环境和GPU profiling通过后才启动全量GPU任务；CPU可同时做Evidence pilot，设置资源上限，不挤占GPU数据加载。

Evidence先500–1000条pilot，证明baseline等价、UID/原峰映射/缓存正确、0跨候选边、标签不进入生成，再全量生成。缓存按完整引擎合同和版本，成员身份单独绑定。257条Top20漏召回不删除；full-pool和budget指标分开。修正CSA基线尺度聚合语义并测试。

主模型使用独立experiment_id，避免旧ablations的A编号冲突。A1/A2/A3共享数据、预算和指标；17/29/43三种子；验证选择、测试封存。保留失败/回退与负结果。关系消融、DreaMS、混合谱按本文件预登记，外部模型接口/许可/语料重叠核实后再执行，不能阻塞核心链路。

新代码优先放graph/training、配置放configs/v2_training，产物放graph/artifacts/v2_training/<run_id>，不覆盖旧实验。每阶段完成可审查的代码、测试、统计、checkpoint或明确阻塞报告。持续更新STATUS.json和RUNBOOK.md，给出真实可运行的开始/恢复/评价命令；未实现的命令不能写成已验证。

不要在只有方案、pilot或后台进程刚启动时声称全量训练完成。硬件、依赖或外部权重阻塞时继续完成独立可做的工程任务，并明确剩余任务与恢复办法。没有必要不要改总体架构、增加更大backbone或擅自重新清洗数据。
```

执行顺序：Phase 0 → GPU Phase 1 与 CPU Phase 3 → Phase 2 / Phase 4 → Phase 5 → 冻结评价。交接文档中的目录结构与依赖仍有效，本文件在训练主线、Broad定义、mask实现和实验编号上替代旧方案。
