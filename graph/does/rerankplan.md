# Rulelib候选关系重排序模型：第一阶段最终执行文档

> **用途**：本文不是讨论稿，而是交给代码执行Agent直接实现的阶段性功能规范。执行者应按本文的数据契约、模块接口、张量形状、公式、默认超参数和验收条件实现；除明确标记为“消融/后续阶段”的部分外，不得自行替换主架构。
>
> **当前阶段重点**：先完成Native谱图编码器+Candidate-local关系图+CSA重排序的完整闭环。DreaMS只要求预留统一接口，后续再接入。
>
> **核心边界**：Rulelib继续负责候选生成、理论碎片真实求值、ppm匹配和原始排序分数；神经网络只读取实验谱、理论碎片物理量、真实MATCH/RULE_PARENT/USES_CHAIN关系。Rulelib已有grade、coverage、category、level、id_score、total_score等人工判决信息禁止进入神经分支。唯一允许进入最终融合的Rulelib数值是当前真实用于排序的`final_score`。

---

## 0.一页总览

### 0.1简单流程图

```mermaid
flowchart TD
    A[实验MS2\nprecursor m/z + polarity + peaks] --> B[Native Spectrum Encoder\nm/z Fourier + Δm/z Fourier + intensity\n2-layer Transformer]
    B --> B1[zS:整谱表示 128D]
    B --> B2[Hpeak:逐峰上下文表示 N×128]

    X[library.xml] --> R[Rulelib原流程]
    A --> R
    R --> R1[完整ordinary candidate pool]
    R --> R2[candidate-specific理论fragment]
    R --> R3[真实fragment↔peak MATCH]
    R --> R4[parentKey与chain dependency]
    R --> R5[当前最终final_score]

    R1 --> S[按CSA选择候选\nCSA=Class+Subclass+Adduct]
    S --> C1[Candidate C1]
    S --> C2[Candidate C2]
    S --> C3[Candidate ...]

    B1 --> G1[Candidate-local Evidence Graph]
    B2 --> G1
    R2 --> G1
    R3 --> G1
    R4 --> G1

    G1 --> GN[3-layer Spectrum-conditioned Relation GNN]
    GN --> P[Fragment attention pooling]
    P --> Q[qC:Candidate compatibility]

    Q --> H[同一CSA内hard max\nδH=max qC]
    R5 --> F[Late fusion]
    H --> F
    F --> O[Listwise CSA rerank\n最终Class+Subclass+Adduct排序]
```

ASCII版：

```text
完整实验MS2
   │
   ├──────────────→ Native Spectrum Encoder
   │                   │
   │                   ├→ zS[128]
   │                   └→ Hpeak[N,128]
   │
   └──────────────→ Rulelib
                       │
                       ├→ candidate pool
                       ├→ candidate-specific fragments
                       ├→ MATCH / parent / chain relations
                       └→ final_score

对每个chain candidate：
    zS + Hpeak + Rulelib raw evidence
                    ↓
          Candidate-local graph
                    ↓
          3-layer Relation GNN
                    ↓
          fragment evidence pooling
                    ↓
                 qC

同一CSA下：qC1,qC2,... → hard max → δH
Rulelib: final_score → bH

            fused_score = baseline + bounded neural residual
                              ↓
                     同谱CSA listwise排序
```

### 0.2主模型一句话定义

对于每张完整MS2，先用质量感知的Spectrum Transformer得到整谱表示`zS`和逐峰上下文表示`Hpeak`；Rulelib保持原有候选生成、理论碎片求值、真实ppm匹配和`parentKey`/链依赖逻辑。每个chain-level candidate独立构建一张Candidate-local异质图，只包含Experimental Peak、Theoretical Fragment Instance和Chain Variable三类节点，以及MATCH、RULE_PARENT、USES_CHAIN三类语义关系；用3层Spectrum-conditioned relation-aware GNN得到candidate兼容性`qC`。同一CSA下的chain candidates视为**互斥的潜在结构解释**，主模型采用`hard max`：`δH=max(qC)`，避免大量低分chain候选拖低CSA。最后只将`δH`作为受限残差，与Rulelib当前真实`final_score`在末端融合，并在同一Spectrum内做CSA级listwise reranking。

---

# 1.必须冻结的研究问题和系统边界

## 1.1模型的最终预测目标

对一张实验谱：

\[
S=\left(m_{prec},polarity,\{(m_i,I_i)\}_{i=1}^{N}\right)
\]

Rulelib会产生多个chain-level候选`C`。候选按照：

\[
H=(Class,Subclass,Adduct)
\]

聚合为多个CSA假设：

\[
H_1,H_2,\ldots,H_K
\]

模型最终学习的是：

\[
P(H\mid S,\text{Rulelib evidence})
\]

最终输出分辨率固定为：

```text
Class + Subclass + Adduct
```

主模型**不把chain candidate本身作为最终分类标签**。同一CSA下面的多个chain candidate只是潜在结构解释。

## 1.2模型不做什么

当前阶段明确不做：

- 不替换Rulelib候选生成；
- 不重新学习前体质量检索；
- 不重新学习fragment ppm matching；
- 不让网络直接读取Rulelib的grade、coverage、category、level等评分语义；
- 不预测`R1=sn1`、`R2=sn2`；
- 不宣称确定真实sn-position；
- 不做色谱维度去卷积；
- 不把attention weight解释成真实chain posterior；
- 不把`parentKey`简单解释为“实验中父峰必须先出现”；
- 不从`productKey`名字猜化学表达式依赖。

## 1.3Rulelib与神经模型的职责分离

Rulelib负责：

```text
precursor约束
→ rule/adduct筛选
→ chain candidate生成
→ candidate-specific理论fragment真实求值
→ ionFilter/subModFilter/parentKey等规则执行
→ fragment↔experimental peak真实ppm匹配
→ 原Rulelib打分与最终final_score
```

神经模型负责：

```text
完整实验谱表示
+
当前candidate的理论fragment关系结构
+
真实fragment↔peak MATCH
+
真实parent/chain关系
→ candidate compatibility qC
→ CSA reranking
```

---

# 2.本阶段的固定主架构

以下为当前阶段**唯一主模型**：

```yaml
architecture:
  spectrum_encoder: native_mass_transformer
  graph_scope: candidate_local
  node_types: [peak, fragment, chain]
  semantic_relations: [match, rule_parent, uses_chain]
  reverse_relations: true
  spectrum_layers: 2
  gnn_layers: 3
  hidden_dim: 128
  attention_heads: 4
  csa_pooling: hardmax
  rulelib_fusion: late_only
  dreams: disabled_in_stage1
```

以下只能作为消融，不得替换主模型：

```text
CSA共享Peak图
2层GNN
softmax/LogSumExp CSA pooling
vector-attention CSA pooling
chain mass输入
class/subclass/adduct embedding
Rulelib多项评分特征输入
DreaMS backbone
```

---

# 3.代码基线和实现位置

执行者必须先检查仓库真实路径，不允许根据历史文档猜文件。当前已知重点模块应至少包括：

```text
library.xml
rulelib/cli.py
rulelib/parallel_worker.py
rulelib/precursor_candidate.py
rulelib/ms2_match.py
rulelib/batch_ms2.py
run_batch_v3.py            # 当前主批量入口优先核对
```

如果仓库还存在`rulelib/run_batch_v3.py`或历史`run/_batch_v3.py`，必须通过真实调用链确认当前使用的是哪个，禁止同时修改多个入口后无法判断实际生效版本。

新增代码建议放在：

```text
graph/rerank/
├── config.py
├── evidence.py
├── exporter.py
├── audit.py
├── mass_encoding.py
├── spectrum_encoder.py
├── graph.py
├── relation_gnn.py
├── model.py
├── dataset.py
├── collate.py
├── train.py
├── evaluate.py
├── infer.py
└── cli.py
```

Stage1不得重写Rulelib自己的理论fragment算法。所有theoretical m/z、实际variant、match peak和parent解析尽量通过原引擎observer/context导出。

---

# 4.第一步：冻结基线和运行环境

## 4.1必须先做的事情

在修改代码前记录：

```text
Python版本
PyTorch版本
CUDA版本
当前Rulelib模块真实import路径
library.xml SHA256
关键源码commit/hash
当前pytest结果
当前批量脚本路径
当前有效Rulelib参数
```

生成：

```text
artifacts/rerank/baseline/environment.json
artifacts/rerank/baseline/pytest_before.txt
```

## 4.2基线兼容原则

新增rerank功能必须是显式开关。

```text
rerank关闭：旧Rulelib结果必须保持不变
rerank export：只增加evidence输出，不改变旧score/rank
rerank infer：写独立rerank输出，不覆盖原baseline文件
```

如果evidence exporter开启后导致Rulelib原candidate score发生变化，应立即停止后续模型实现并先修复。

---

# 5.EvidenceSnapshot：Rulelib与神经网络之间的唯一数据契约

模型训练和推理不能直接依赖最终Top-N JSON。必须从Rulelib**展示层diversity/top-N裁剪前**导出完整候选清单和选中candidate的精确证据。

## 5.1导出位置

逻辑位置固定为：

```text
Rulelib候选完成MS2评分
→ 所有现有score adjustment/adduct arbitration完成
→ 当前真实final_score已确定
→ scored candidates排序完成
→ 【Evidence Export Hook】
→ 原有diversity/backfill
→ 原Top-N输出
```

`final_score`必须直接读取这一位置的当前真实数值，不重新按简化公式重建。

## 5.2SpectrumRecord

```python
@dataclass
class SpectrumRecord:
    spectrum_uid: str
    source_file_uid: str
    record_index: int
    precursor_mz: float
    polarity: int              # -1,0,+1
    product_tol_ppm: float
    peaks: list[PeakRecord]
    metadata: dict
```

Peak：

```python
@dataclass
class PeakRecord:
    peak_uid: str
    raw_index: int
    mz: float
    intensity: float
    eligible_for_rulelib_match: bool
```

### peak_uid规则

必须在任何排序、归一化、Transformer batching之前固定：

```text
peak_uid = hash(spectrum_uid + raw_index)
```

禁止使用四舍五入m/z作为唯一ID。

如果输入中存在两条完全相同的m/z和intensity，也必须通过`raw_index`区分。

## 5.3CandidateRecord

```python
@dataclass
class CandidateRecord:
    candidate_uid: str
    rule_uid: str
    csa_key: tuple[str,str,str]   # class,subclass,adduct，仅用于分组/输出，不进神经张量
    isotope_state: str
    option_indices: tuple[int,...]
    modification_state: tuple
    composition_only: bool
    baseline_final_score: float
    baseline_order: int
    fragments: list[FragmentRecord] | None
    chain_bindings: dict
```

### candidate_uid必须包含

```text
library hash
rule local identity
adduct identity
全部option_indices
实际modification/variant state
isotope state
composition-only state
```

不得只根据脂质名称或总组成生成candidate UID。

## 5.4FragmentRecord

```python
@dataclass
class FragmentRecord:
    fragment_uid: str
    candidate_uid: str
    product_local_index: int
    target_ordinal: int
    variant_id: str

    theoretical_mz: float
    charge: int

    expression_for_audit: str
    product_key_for_audit: str

    generation_status: str
    matched_peak_uid: str | None
    signed_ppm: float | None

    resolved_parent_fragment_uid: str | None
    parent_resolution_status: str

    direct_chain_refs: tuple[str,...]
    inherited_chain_refs: tuple[str,...]
    modifier_chain_refs: tuple[str,...]
```

### fragment_uid

```text
fragment_uid = hash(
    candidate_uid,
    product_local_index,
    target_ordinal,
    variant_id
)
```

一个`productIon`若实际求值产生多个target，必须是多个Fragment Instance。

## 5.5EvidenceSnapshot

```python
@dataclass
class EvidenceSnapshot:
    schema_version: str
    library_sha256: str
    engine_version: str
    effective_parameters: dict
    spectrum: SpectrumRecord
    candidate_inventory: list[CandidateSummary]
    materialized_candidates: list[CandidateRecord]
    audit: dict
```

其中：

- `candidate_inventory`：diversity裁剪前的ordinary candidate轻量清单，至少包含`candidate_uid/csa_key/final_score/baseline_order`；
- `materialized_candidates`：真正进入神经候选预算的candidate，包含完整fragment/edge构图信息；
- `composition_only`建议单独保存，不伪造chain节点进入主图。

---

# 6.Rulelib evidence exporter怎么实现

## 6.1禁止重建另一套fragment parser

不允许：

```text
从productKey猜fragment含义
从subKey/name反推candidate binding
自己解析XML重新计算theoretical m/z
根据最终MatchedIon文本反查fragment
```

必须复用原Rulelib真实求值路径。

## 6.2推荐observer/context机制

在原Rulelib理论目标求值和匹配位置增加可选observer：

```python
if evidence_observer is not None:
    evidence_observer.on_target_generated(...)
    evidence_observer.on_match(...)
    evidence_observer.on_parent_resolved(...)
    evidence_observer.on_chain_dependency(...)
```

默认`None`时不得改变旧执行路径。

worker返回的score对象可挂一个：

```python
_evidence_context
```

要求：

```text
repr=False
compare=False
默认None
```

禁止使用跨进程全局字典保存candidate context。

## 6.3必须导出的真实求值信息

每个实际理论target至少导出：

```text
candidate_uid
rule/product local index
target ordinal
variant identity
theoretical_mz float64
charge
actual expression
actual generated/not-applicable/failed状态
actual matched raw peak index
actual signed ppm
actual resolved parent target
actual direct chain refs
actual inherited path chain refs
```

## 6.4`productKey`不能作为化学解析依据

例如：

```text
productKey = "NL[R1]"
```

如果实际expression不含R1，不能因为名字中有`R1`就生成direct chain edge。

所有direct dependency必须来自真实表达式/求值路径。

## 6.5Parent解析

`parentKey`只在以下条件下建立RULE_PARENT边：

1.限定在同一rule/candidate上下文；
2.能够解析到明确的parent product；
3.能够对应到当前candidate中明确的parent target instance；
4.没有歧义；
5.没有被cycle mask。

若多个parent target无法唯一定位：

```text
parent_resolution_status = ambiguous
RULE_PARENT边不建立
fragment本身仍保留
```

禁止“随便选一个parent”。

## 6.6Cycle处理

对一个candidate内部全部resolved parent edges做SCC检测。

若：

```text
SCC size > 1
或self-loop
```

则该SCC内部parent edges从模型图mask掉，写audit：

```text
parent_cycle_masked=true
```

不修改Rulelib baseline。

---

# 7.候选分组与预算：避免K/M歧义

从现在开始禁止在代码和文档里单独使用含糊的`K`、`M`。

统一命名：

```yaml
max_csa_per_spectrum: 20
max_candidates_per_csa: 5
```

含义：

- `max_csa_per_spectrum`：一张Spectrum最多进入神经reranker的CSA数量；
- `max_candidates_per_csa`：一个CSA最多建立多少个candidate-local graph。

## 7.1CSA baseline score

对于CSA`H`：

\[
b_H=\max_{C\in\mathcal C_H^{full}} finalScore_C
\]

必须在**完整ordinary candidate pool**上计算，不能只对神经选中的candidate计算。

## 7.2选择神经CSA

按照：

```text
b_H descending
baseline_order作为tie-break
```

选前`max_csa_per_spectrum`个CSA。

## 7.3选择CSA内部candidate

同一CSA内按照candidate真实`final_score`降序，选择前：

```text
max_candidates_per_csa
```

这只是计算预算策略，`final_score`不进入candidate神经网络。

## 7.4预算不是方法学常数

开发阶段必须扫描：

```text
max_csa_per_spectrum ∈ {5,10,20,50}
max_candidates_per_csa ∈ {1,3,5,10,20}
```

优先保证真实CSA候选召回率达到预设目标，例如：

```text
CSA recall >= 99.5%
```

若20/5不足，必须增大预算，而不是oracle插入真值。

---

# 8.Native Spectrum Encoder：第一阶段重点实现

## 8.1输入

每张Spectrum输入：

```text
precursor_mz: scalar float64
polarity: {-1,0,+1}
peak_mz: [N] float64
peak_intensity: [N] float64
peak_uid: [N]
```

Spectrum Encoder必须看完整有效MS2，不只看matched peaks。

## 8.2MassFourierEncoder

定义通用函数：

```python
MassFourierEncoder(
    n_pairs: int,
    lambda_min: float,
    lambda_max: float
)
```

波长：

\[
\lambda_j=\exp\left(
\log\lambda_{min}+
\frac{j}{n-1}(\log\lambda_{max}-\log\lambda_{min})
\right)
\]

编码：

\[
E(x)=
[\sin(2\pi x/\lambda_1),\cos(2\pi x/\lambda_1),\ldots]
\]

实现要求：

```text
相位计算用float64
sin/cos后转float32进入网络
支持负数x
禁止先把原始m/z转成float16
```

### m/z编码

```yaml
n_pairs: 32
output_dim: 64
lambda_min: 0.001
lambda_max: 10000
```

对实验peak：

\[
E_m(m_i)\in R^{64}
\]

### precursor-relative delta编码

统一定义：

\[
d_i=m_i-m_{prec}
\]

注意：这是`signed delta m/z`，不是neutral loss。

```yaml
n_pairs: 16
output_dim: 32
lambda_min: 0.001
lambda_max: 10000
```

\[
E_\Delta(d_i)\in R^{32}
\]

## 8.3Intensity Encoder

先计算：

\[
I_i^{rel}=I_i/I_{max}
\]

\[
I_i^{sqrt}=\sqrt{I_i^{rel}}
\]

然后：

```text
scalar
→ Linear(1,16)
→ GELU
→ Linear(16,16)
```

输出：

\[
E_I(I_i)\in R^{16}
\]

如果：

```text
N=0
或Imax<=0
```

该谱标记`no_signal`，当前神经rerank直接fallback到Rulelib baseline，不生成伪谱向量。

## 8.4Peak Token

拼接：

\[
x_i=[E_m(m_i);E_\Delta(m_i-m_{prec});E_I(I_i)]
\]

维数：

\[
64+32+16=112
\]

通过：

```text
Linear(112,128)
→ LayerNorm(128)
```

得到：

```text
peak_token_0: [N,128]
```

## 8.5PRECURSOR Token

输入：

```text
precursor m/z Fourier 64D
polarity embedding 8D
```

polarity vocab：

```text
negative
unknown
positive
```

拼接72D：

```text
Linear(72,128)
→ LayerNorm
```

得到`precursor_token:[128]`。

当前阶段不输入候选adduct，也不根据正确答案补实验precursor charge。

## 8.6SPEC Token

定义：

```python
self.spec_token = nn.Parameter(torch.zeros(1,1,128))
```

使用小随机初始化或标准Transformer初始化。

## 8.7Transformer输入

```text
[SPEC]
[PRECURSOR]
Peak_1
Peak_2
...
Peak_N
```

不加入普通sequence positional embedding。

峰可保持raw_index顺序；由于无position embedding，理论上模型对peak排列是置换等变的。测试中必须验证仅重排peak顺序不会改变最终CSA输出。

## 8.8Transformer配置

```yaml
spectrum_encoder:
  d_model: 128
  num_layers: 2
  num_heads: 4
  head_dim: 32
  ffn_dim: 384
  dropout: 0.10
  activation: GELU
  normalization: pre_ln
  positional_embedding: false
```

每层标准Pre-LN：

```text
x = x + Dropout(MHA(LN(x)))
x = x + Dropout(FFN(LN(x)))
```

## 8.9输出

```python
@dataclass
class SpectrumEncoderOutput:
    zS: Tensor               # [B,128]
    Hpeak: Tensor            # [sum_peaks,128] 或 padded [B,Nmax,128]
    peak_uid: list[str]
    peak_mask: Tensor
    peak_to_spectrum: Tensor
```

定义：

```text
zS = SPEC token output
Hpeak = 每个真实实验peak对应的Transformer output
```

## 8.10峰数和batch bucket

默认：

```yaml
peak_buckets: [128,256,512,1024]
```

规则：

- N≤1024：不丢峰，只padding到最近bucket；
- N>1024：优先单谱batch；若硬件仍无法运行，再启用固定、candidate-independent downsample；
- downsample默认按强度Top-N，tie按raw_index；
- 必须输出`downsampled=true`和原峰数/保留峰数；
- Rulelib matcher仍使用原完整谱，不能因为Spectrum Encoder downsample而改变baseline。

---

# 9.Fragment Encoder

## 9.1输入

每个实际Fragment Instance输入：

```text
theoretical_mz: float64
precursor_mz: float64
fragment_charge: integer
```

禁止输入：

```text
productKey
category
level
class
subclass
adduct name
grade
matched count
coverage
Rulelib score
```

## 9.2m/z编码

\[
E_m(m_F)\in R^{64}
\]

与实验peak使用完全相同的64D MassFourierEncoder。

## 9.3fragment-precursor delta

\[
d_F=m_F-m_{prec}
\]

\[
E_\Delta(d_F)\in R^{32}
\]

同样不是neutral loss标签。

## 9.4Charge Embedding

建立离散bucket，例如：

```text
<=-4,-3,-2,-1,0,+1,+2,+3,>=+4,unknown
```

使用：

```text
Embedding(num_buckets,8)
```

输出8D。

## 9.5Fragment初始向量

拼接：

\[
64+32+8=104
\]

然后：

```text
Linear(104,128)
→ GELU
→ LayerNorm
```

得到：

```text
HF0: [N_fragment,128]
```

---

# 10.Chain Variable Node

## 10.1Chain node的语义

Chain node只表达：

> 当前candidate内部多个fragment引用了同一个Rulelib chain variable。

它不是chain分类器。

例如：

```text
F1 → Chain-X ← F2
               ↑
               F3
```

模型应理解的是：F1/F2/F3共享一个latent结构变量。

## 10.2Chain node输入

主模型不输入：

```text
chain exact mass
carbon count
DBE
subKey
18:1/16:0
R1/R2/R3 positional embedding
sn-position
```

所有Chain node使用同一个learnable向量：

```python
self.chain_token = nn.Parameter(torch.zeros(128))
```

每个candidate内部不同chain variable建立不同节点，但初始向量相同。

其差异只能通过连接到哪些fragment体现。

## 10.3建立哪些Chain node

只为至少被一个有效Fragment通过USES_CHAIN引用的变量建节点。

若candidate没有chain dependency，不创建假Chain节点。

---

# 11.Candidate-local Graph

## 11.1图的单位

主模型一张图定义为：

\[
G_{S,C}
\]

即：

```text
一张Spectrum S
+
一个chain-level Candidate C
```

不同candidate绝对不能共享GNN更新后的Peak state。

## 11.2三类节点

```text
P: Experimental Peak
F: Theoretical Fragment Instance
R: Chain Variable
```

Candidate本身不做node；整个图就是该candidate。

CSA也不做node；CSA在candidate打分后聚合。

Spectrum不做node；通过`zS`做FiLM条件化。

## 11.3Peak节点

Candidate graph只建立该candidate至少有一个Fragment真实MATCH到的实验Peak节点。

Peak初始向量直接从全谱编码器输出中索引：

```python
HP0 = Hpeak[matched_peak_global_index]
```

同一个candidate中，同一物理peak只建一个P节点。

多个Fragment允许共同连接这个P节点。

不同candidate即使MATCH同一个raw peak，也各自建立自己的P节点副本，但初始向量都从同一个`Hpeak`读取；后续GNN状态互不共享。

复制必须保留梯度：

```text
允许index_select/gather/clone
禁止detach
```

## 11.4Fragment节点

保留：

```text
generated
applicable
successfully evaluated
acquisition range已知时in-range
```

这些Fragment无论matched/unmatched都建F节点。

以下只写audit，不作为普通unmatched F节点：

```text
not_applicable
evaluation_failed
known_out_of_range
```

若acquisition range未知，则不能因为未观察到而判out-of-range；成功求值fragment保留。

## 11.5无match candidate

如果candidate有有效F节点，但一个MATCH边都没有：

```text
P节点数=0
F节点仍存在
candidate仍可进入模型
```

这与“没有任何有效F节点”不同。

如果F节点数=0：

```text
candidate_neural_valid=false
```

不使用零向量伪装candidate。

---

# 12.三种真实语义边

主模型只允许三种forward语义关系，并为message passing增加对应reverse relation。

```text
MATCH / REV_MATCH
RULE_PARENT / REV_RULE_PARENT
USES_CHAIN / REV_USES_CHAIN
```

最终有6个directional relation type。

---

# 13.MATCH Edge

## 13.1来源

严格复用Rulelib当前真实best-match结果。

不额外把ppm窗口内所有peak都连上。

如果多个理论Fragment匹配同一个物理Peak：

```text
F1 ──MATCH──→ P1
F2 ──MATCH──→ P1
```

P1仍只有一个节点。

## 13.2原始特征

设：

\[
ppm=10^6\frac{m_{obs}-m_{theo}}{m_{theo}}
\]

当前真实product tolerance：

\[
tol=product\_tol\_ppm
\]

定义：

\[
e_1=clip(ppm/tol,-1,1)
\]

\[
e_2=clip(|ppm|/tol,0,1)
\]

因此：

```text
MATCH raw edge feature: [E_match,2]
```

## 13.3Edge Encoder

```text
Linear(2,32)
→ GELU
→ Linear(32,32)
```

输出：

```text
match_edge_emb: [E_match,32]
```

reverse MATCH使用同一raw feature，不重新计算符号；由relation type区分方向。

---

# 14.RULE_PARENT Edge

## 14.1来源

只使用已经明确解析到parent Fragment Instance的`parentKey`关系。

```text
Parent Fp ──RULE_PARENT──→ Child Fc
```

## 14.2语义

表示：

> XML/Rulelib声明并成功解析的理论fragment derivation/context dependency。

它不表示：

```text
parent实验峰必须出现
child一定由parent mass直接减去NL得到
```

## 14.3原始数值特征

统一使用：

\[
d_{parent}=m_{child}-m_{parent}
\]

名称固定为：

```text
parent_delta_mz
```

不能无条件称neutral loss。

将其送入32D signed Fourier encoder：

```yaml
n_pairs: 16
output_dim: 32
lambda_min: 0.001
lambda_max: 10000
```

因此：

```text
RULE_PARENT edge feature: [E_parent,32]
```

reverse relation复制同一forward定义的32D特征，不反号；方向由`REV_RULE_PARENT`表示。

---

# 15.USES_CHAIN Edge

## 15.1来源

Fragment真实依赖某个candidate chain variable时建立：

```text
Fragment ──USES_CHAIN──→ ChainVar
```

## 15.2Direct / inherited

为每个Fragment-Chain pair保留两个可同时为真的flag：

```text
direct
inherited_path
```

因此raw feature为：

```text
[1,0] direct only
[0,1] inherited only
[1,1] both
```

不得强制二选一。

`modifier_refs`当前只保存audit，不作为主模型输入。

## 15.3Edge Encoder

```text
Linear(2,32)
→ GELU
→ Linear(32,32)
```

输出：

```text
chain_edge_emb: [E_chain,32]
```

---

# 16.不要把三类边错误统一成同一raw feature

这是实现时的硬要求：

```text
MATCH raw attr:      2D ppm features
RULE_PARENT raw attr:32D mass-difference Fourier
USES_CHAIN raw attr: 2D dependency flags
```

只有经过各自relation-specific edge encoder以后，三者才统一为：

```text
edge_embedding_dim = 32
```

禁止把三种边都生硬写成`[mass_delta,ppm]`两维。

---

# 17.Fragment alias和重复证据处理

Rulelib/XML可能存在显示名称重复或不同alias得到相同理论目标。模型不能简单按`productKey`去重，也不能允许明显完全重复实例无限放大证据。

默认只合并**模型语义上完全等价**的alias。

两个Fragment允许合并，必须同时满足：

```text
same candidate_uid
same fragment charge
same theoretical_mz float.hex()
same matched_peak_uid
same resolved parent identity
same incoming/outgoing resolved parent邻域
same direct chain ref set
same inherited chain ref set
same modifier state
same variant semantics
```

合并后：

```text
保留所有原始fragment UID列表和productKey provenance
图中只保留一个model-view节点
```

如果parent来源不同，即使m/z相同，也不能合并。

建议先构图、规范化parent/chain邻域，再做固定点式严格alias collapse；若执行者无法证明安全，则宁可保留重复并输出`alias_unresolved=true`，不要做激进去重。

---

# 18.Graph Batch的数据结构

为了让Spectrum每张谱只编码一次、candidate graph共享初始`zS/Hpeak`但不共享GNN状态，建议collate后保存以下映射。

```python
@dataclass
class CandidateGraphBatch:
    # graph ownership
    graph_to_spectrum: LongTensor      # [G]
    graph_to_csa: LongTensor           # [G]
    candidate_uid: list[str]           # len G

    # P nodes
    peak_global_index: LongTensor       # [Np]，索引flatten后的Hpeak
    peak_graph_index: LongTensor        # [Np]

    # F nodes raw features
    fragment_mz: Tensor                # [Nf] float64/raw
    fragment_delta: Tensor             # [Nf] float64/raw
    fragment_charge_bucket: LongTensor # [Nf]
    fragment_graph_index: LongTensor   # [Nf]

    # R nodes
    chain_graph_index: LongTensor       # [Nr]

    # edges, candidate-local flattened indices
    match_src_f: LongTensor
    match_dst_p: LongTensor
    match_attr: Tensor                 # [Em,2]

    parent_src_f: LongTensor
    parent_dst_f: LongTensor
    parent_attr: Tensor                # [Ep,32]

    chain_src_f: LongTensor
    chain_dst_r: LongTensor
    chain_attr: Tensor                 # [Ec,2]
```

GNN前将P/F/R节点合并到统一flat node space：

```text
P offset = 0
F offset = Np
R offset = Np + Nf
```

建立：

```text
node_x:[Nnode,128]
node_type:[Nnode]      # 0=P,1=F,2=R
edge_src:[E]
edge_dst:[E]
edge_type:[E]          # 0..5
edge_emb:[E,32]
node_graph_index:[Nnode]
```

所有edge必须通过assert：

```text
node_graph_index[src] == node_graph_index[dst]
```

只要发现跨candidate edge，直接报错并停止训练。

---

# 19.Spectrum-conditioned Relation GNN

## 19.1为什么主模型使用3层

当前Candidate-local图中核心证据传播路径包括：

### 共享物理峰到另一个fragment

```text
P → F1 → ...
```

### 一个matched Fragment的实验信息传给共享Chain的另一个Fragment

```text
P ─REV_MATCH→ F1 ─USES_CHAIN→ R ─REV_USES_CHAIN→ F2
```

这是3条边，因此同步message passing至少需要3层才能让Peak证据沿这条路径抵达F2。

所以：

```yaml
gnn_layers: 3
```

2层只能作为消融。

## 19.2主参数

```yaml
relation_gnn:
  hidden_dim: 128
  layers: 3
  heads: 4
  head_dim: 32
  ffn_dim: 256
  dropout: 0.15
  normalization: pre_ln
  edge_embedding_dim: 32
  spectrum_conditioning: film
```

## 19.3每层FiLM

对node type`t∈{P,F,R}`和layer`l`：

\[
[\gamma_{t,l},\beta_{t,l}]=MLP_{t,l}(z_S)
\]

输出各128D。

先：

\[
\hat h=LN_{t,l}(h)
\]

再：

\[
\tilde h=(1+0.1\tanh\gamma)\odot \hat h+0.1\tanh\beta
\]

FiLM最后一层权重和bias初始化为0。

注意：因为先做LayerNorm，零初始化FiLM时得到的是`LN(h)`，不是严格原始`h`。Residual仍然从原始`h`连接，所以整体block初始稳定。

## 19.4关系注意力

为了避免6种relation每个都拥有完整大矩阵，主模型使用：

```text
共享Q/K/V主投影
+
relation embedding
+
relation-specific edge projection
```

每个head：

\[
q_v=W_Q^h\tilde h_v
\]

\[
k_{u,r}=W_K^h\tilde h_u+R_{K,r}^h+W_{EK,r}^h e_{uv}
\]

\[
v_{u,r}=W_V^h\tilde h_u+R_{V,r}^h+W_{EV,r}^h e_{uv}
\]

其中：

```text
q,k,v ∈ R^32
edge embedding e_uv ∈ R^32
```

attention logit：

\[
\ell_{uv}=\frac{q_v^Tk_{u,r}}{\sqrt{32}}
\]

对于同一个target node`v`，**跨全部incoming relation联合softmax**：

\[
a_{uv}=\frac{\exp(\ell_{uv})}{\sum_{j\in N(v)}\exp(\ell_{jv})}
\]

message：

\[
m_v^h=\sum_{u\in N(v)}a_{uv}v_{u,r}
\]

4个head concat：

\[
m_v=Concat(m_v^1,...,m_v^4)\in R^{128}
\]

## 19.5Edge feature必须进入Value

这是硬要求。

若一个Fragment只有一个MATCH邻居，attention softmax必然为1。如果ppm只进入attention logit：

```text
0.2ppm
和
19ppm
```

在单邻居场景将完全一样。

因此MATCH/PARENT/CHAIN edge embedding必须同时进入`value/message`路径。

## 19.6GNN block

每层：

```text
1. 对当前层旧状态h做type-specific LN + FiLM
2. 使用上一层状态同步计算全部edge message
3. incoming-edge joint softmax
4. concat 4 heads
5. type-specific output projection
6. h_att = h + Dropout(message)
7. h_out = h_att + Dropout(FFN(LN_ffn(h_att)))
```

无incoming edge节点：

```text
message=0
```

保留residual，不允许NaN。

## 19.7输出

GNN结束后拆回：

```text
HP_gnn:[Np,128]
HF_gnn:[Nf,128]
HR_gnn:[Nr,128]
```

Candidate Readout主路径只直接pool`HF_gnn`；Peak/Chain信息已经通过message passing进入Fragment representation。

---

# 20.Candidate Fragment Pooling

对一个candidate`C`的全部有效Fragment：

\[
F_C=\{f_1,...,f_n\}
\]

用全谱`zS`作为query。

\[
q_S=W_qz_S\in R^{128}
\]

\[
k_f=W_kh_f\in R^{128}
\]

score：

\[
s_f=\frac{q_S^Tk_f}{\sqrt{128}}
\]

softmax仅在该candidate自己的Fragment集合内：

\[
\alpha_f=softmax(s_f)
\]

value：

\[
v_f=W_vh_f
\]

candidate fragment representation：

\[
h_C^F=\sum_f\alpha_fv_f\in R^{128}
\]

matched和unmatched有效Fragment都参与。

不单独pool Chain node。

---

# 21.Candidate Representation与qC

## 21.1Candidate embedding

拼接：

\[
[h_C^F;z_S]\in R^{256}
\]

经过：

```text
Linear(256,128)
→ GELU
→ Dropout(0.15)
→ Linear(128,128)
→ LayerNorm
```

得到：

\[
h_C\in R^{128}
\]

## 21.2Candidate compatibility head

再次拼接：

\[
[h_C;z_S]\in R^{256}
\]

经过：

```text
Linear(256,64)
→ GELU
→ Dropout(0.10)
→ Linear(64,1)
```

得到：

\[
q_C\in R
\]

定义：

> `qC`表示在当前完整实验MS2上下文下，Candidate C对应的理论fragment关系网络与实验数据的神经兼容性logit。

`qC`不是校准概率。

### 初始化

建议最后`Linear(64,1)`：

```text
weight=0
bias=0
```

使训练初始所有`qC≈0`，最终fusion初始严格接近Rulelib baseline。PyTorch`amax`对完全并列最大值会分配梯度；后续qC拉开后由当前max candidate主导。

---

# 22.CSA内部chain candidate的数学关系

这是整个设计最重要的定义之一。

同一CSA下：

```text
C1,C2,C3,...
```

不是“这个CSA需要同时满足的多条证据”，而是：

> **alternative latent structural explanations**

即真实结构只需要其中一个candidate能够很好解释谱图，就足以支持该CSA。

因此主模型禁止：

```text
candidate平均
log-mean-exp
vector averaging
所有低分candidate共同拖低CSA
```

---

# 23.主CSA Pooling：Hard Max

对CSA`H`当前进入神经模型的有效candidate集合：

\[
\mathcal C_H^{valid}
\]

定义：

\[
\boxed{\delta_H=\max_{C\in\mathcal C_H^{valid}} q_C}
\]

使用：

```python
delta_H = torch.amax(qC_group, dim=0)
```

## 23.1为什么主模型使用hard max

例如：

```text
q=[5.2,-1.0,-2.0,-3.0,-4.0]
```

正确语义是：

> 这个CSA存在一个非常强的chain-level解释。

因此：

```text
δH=5.2
```

其余低质量候选不应惩罚CSA。

## 23.2Tie处理

若多个candidate严格并列max：

```text
记录all_tied_max_candidate_uid
```

不要随机打破用于训练。

## 23.3Soft pooling只做消融

必须预留：

```text
softmax-weighted pooling τ∈{0.1,0.2,0.5,1.0}
logsumexp
vector-attention pooling
```

但均不是Stage1主模型。

---

# 24.Rulelib baseline score

对于CSA`H`，从**完整ordinary candidate pool**求：

\[
\boxed{b_H=\max_{C\in\mathcal C_H^{full}} finalScore_C}
\]

强调：

```text
bH不从神经模型选入的前M个candidate重建
bH不重新计算total_score×ppm公式
bH读取Rulelib当前真实最终排序分数
```

如果多个candidate同分，保留原`baseline_order`作为tie-break audit。

---

# 25.Baseline score scale

先在inner-train审计`bH`范围。

规则：

### 情况A：所有bH稳定位于[0,1]

```text
B=1
b_scaled=bH
```

### 情况B：实际final_score存在>1或不同路径量纲明显不一致

只在inner-train计算：

\[
B=P99(|b_H|)
\]

且：

```text
B=max(B,epsilon)
```

冻结到checkpoint。

验证/test/inference只能读取checkpoint中的B。

禁止：

```text
每张谱单独z-score
使用test分布估计B
```

最终：

\[
\bar b_H=b_H/B
\]

---

# 26.Bounded Neural Residual

对同一Spectrum中有有效神经score的CSA集合`V`：

\[
u_H=\delta_H-\frac{1}{|V|}\sum_{J\in V}\delta_J
\]

定义可学习修正幅度：

\[
A=A_{max}\cdot sigmoid(a_{raw})
\]

默认：

```yaml
A_max: 0.5
a_raw_init: -2.1972245773362196
```

因为：

```text
sigmoid(-ln9)=0.1
A_init=0.05
```

残差：

\[
\boxed{r_H=A\tanh(u_H)}
\]

所以：

\[
|r_H|\le A\le0.5
\]

如果当前Spectrum有效神经CSA少于2个：

```text
rH=0 for all CSA
rerank_status=baseline_fallback_insufficient_valid_csa
```

---

# 27.最终CSA Score

\[
\boxed{s_H=\bar b_H+r_H}
\]

这里只有：

```text
Rulelib final_score baseline
+
relation model residual
```

不存在其它Rulelib评分特征。

排序：

```text
sH descending
baseline_order作为完全同分tie-break
```

---

# 28.Listwise Training Objective

对一张Spectrum被选中的CSA集合：

\[
H_1,...,H_K
\]

概率：

\[
P(H_j|S)=\frac{\exp(s_{H_j})}{\sum_k\exp(s_{H_k})}
\]

训练temperature固定：

```text
T_rank=1.0
```

不在第一阶段使用0.1。

## 28.1单标签

真实CSA为`y`：

\[
L_{rank}=-\log P(H_y|S)
\]

## 28.2多acceptable CSA标签

如果实验标签只能确定允许集合`Y(S)`：

\[
L_{rank}=-\log\sum_{H\in Y(S)}P(H|S)
\]

## 28.3Residual regularization

\[
L_{res}=mean_{H\in V}(r_H^2)
\]

最终：

\[
\boxed{L=L_{rank}+10^{-3}L_{res}}
\]

不增加其它loss。

---

# 29.训练样本有效性规则

一张Spectrum只有满足以下条件才计算神经ranking loss：

```text
真实CSA在selected CSA pool中
真实CSA至少有1个neural-valid candidate graph
同谱至少2个CSA有有效neural score
标签来源可信且达到当前CSA分辨率
```

否则：

```text
跳过neural training loss
但记录candidate_recall_miss / truth_graph_invalid / insufficient_valid_csa
```

测试时真值未进入selected pool：

```text
Top1=0
MRR=0
计入端到端分母
```

禁止oracle insert真值。

---

# 30.模型前向：必须按照这个数据流实现

伪代码：

```python
def forward_spectrum_batch(batch):
    # --------------------------------------------------
    # 1. 每张Spectrum只编码一次
    # --------------------------------------------------
    spec_out = spectrum_encoder(
        precursor_mz=batch.precursor_mz,
        polarity=batch.polarity,
        peak_mz=batch.peak_mz,
        peak_intensity=batch.peak_intensity,
        peak_mask=batch.peak_mask,
    )
    zS = spec_out.zS               # [B,128]
    Hpeak = spec_out.Hpeak         # [Npeak_total,128]

    # --------------------------------------------------
    # 2. 初始化candidate-local graph节点
    # --------------------------------------------------
    P0 = Hpeak[graph.peak_global_index]     # 保持梯度
    F0 = fragment_encoder(...)
    R0 = chain_token.expand(num_chain, -1)

    node_x, node_type = flatten_nodes(P0,F0,R0)

    # 每个candidate graph对应自己的Spectrum zS
    zS_graph = zS[graph.graph_to_spectrum]

    # --------------------------------------------------
    # 3. 3层关系GNN
    # --------------------------------------------------
    H = relation_gnn(
        node_x=node_x,
        node_type=node_type,
        edges=graph.edges,
        node_graph_index=graph.node_graph_index,
        zS_per_graph=zS_graph,
    )

    HF = extract_fragment_nodes(H)

    # --------------------------------------------------
    # 4. 每个candidate做fragment pooling
    # --------------------------------------------------
    hF_candidate = fragment_pool(
        fragment_h=HF,
        fragment_graph_index=graph.fragment_graph_index,
        zS_graph=zS_graph,
    )

    hC = candidate_encoder(concat(hF_candidate, zS_graph))
    qC = candidate_head(concat(hC, zS_graph))   # [G]

    # --------------------------------------------------
    # 5. candidate → CSA hard max
    # --------------------------------------------------
    delta_H = grouped_amax(qC, graph.graph_to_csa)

    # --------------------------------------------------
    # 6. CSA baseline + bounded residual
    # --------------------------------------------------
    b_scaled = batch.csa_baseline_score / B
    rH = bounded_centered_residual(delta_H, valid_csa_mask)
    sH = b_scaled + rH

    # --------------------------------------------------
    # 7. 每谱listwise logits
    # --------------------------------------------------
    return {
        "candidate_q": qC,
        "csa_delta": delta_H,
        "csa_residual": rH,
        "csa_score": sH,
    }
```

---

# 31.为什么不能把Rulelib其它先验输入模型

模型训练输入字段白名单必须在Dataset层硬编码。

## 31.1允许

```text
Spectrum:
  precursor_mz
  polarity
  peak_mz
  peak_intensity

Fragment:
  theoretical_mz
  fragment_charge

Relations:
  MATCH actual ppm
  RULE_PARENT resolved topology + parent_delta_mz
  USES_CHAIN direct/inherited

Final fusion only:
  final_score
```

## 31.2禁止

```text
classKey/subclassKey/adduct字符串embedding
productKey/name
category
level
grade
id_score
total_score
intensity_score
matched_ions
fragment_coverage
C0/C01/C1/C2统计
requiredAll/requiredAny
人工penalty
baseline rank
文件名类别
标签字段
```

即使EvidenceSnapshot为了审计保存这些字段，`Dataset.__getitem__()`也不得把它们转成模型tensor。

写单元测试检查feature whitelist。

---

# 32.训练配置

Stage1默认：

```yaml
model:
  hidden_dim: 128

spectrum_encoder:
  mass_fourier_dim: 64
  delta_fourier_dim: 32
  intensity_dim: 16
  layers: 2
  heads: 4
  ffn_dim: 384
  dropout: 0.10

fragment_encoder:
  charge_embedding_dim: 8

relation_gnn:
  layers: 3
  heads: 4
  head_dim: 32
  edge_dim: 32
  ffn_dim: 256
  dropout: 0.15

candidate_head:
  fragment_pool: spectrum_query_attention
  dropout: 0.10

csa_pool:
  mode: hardmax

fusion:
  residual_A_max: 0.5
  residual_a_raw_init: -2.1972245773362196
  residual_penalty: 0.001

candidate_budget:
  max_csa_per_spectrum: 20
  max_candidates_per_csa: 5

training:
  optimizer: AdamW
  lr_spectrum_encoder: 1.0e-4
  lr_graph_and_head: 3.0e-4
  weight_decay: 1.0e-4
  grad_clip_norm: 1.0
  warmup_fraction: 0.05
  scheduler: cosine
  max_epochs: 100
  early_stopping_patience: 12
  effective_batch_spectra: 8
  rank_temperature: 1.0
  seeds: [17,29,43]
```

Python代码不得再隐藏第二套默认值。所有默认值必须来自YAML。

---

# 33.参数规模目标

Stage1目标trainable parameters：

```text
约1M量级
建议0.8M–2M以内
```

不要为了“更深”而扩大模型。

实现后必须打印：

```text
total parameters
trainable parameters
Spectrum Encoder parameters
GNN parameters
head parameters
```

如果>2M，仍可运行，但必须额外实现一个64D或更小capacity control，验证性能提升不是纯粹来自容量。

---

# 34.训练拆分

当真实数据准备好后，必须按真实独立实体分组，避免重复谱泄漏。

默认推荐：

```text
5-fold grouped outer CV
每个outer train内部再做grouped validation
至少3个random seeds
```

同一化合物的：

```text
重复扫描
不同collision energy
同一样本重复
同一标准品不同文件
```

原则上不得跨train/test。

所有：

```text
budget选择
B scale
checkpoint early stop
hyperparameter选择
```

只能使用inner train/validation。

---

# 35.主评价指标

必须同时报告：

```text
End-to-end CSA Top-1
MRR
Top-3
Top-5
CSA candidate recall
rerank coverage
zero-MR count
Rulelib错→rerank对
Rulelib对→rerank错
```

条件指标必须明确命名，例如：

```text
Top1_given_truth_in_pool
```

不能把它替代端到端Top1。

---

# 36.必须完成的消融

主模型完成后至少实现：

```text
A0  Rulelib final_score only
A1  Spectrum+Fragment compatibility，无RULE_PARENT/USES_CHAIN
A2  Full minus MATCH
A3  Full minus RULE_PARENT
A4  Full minus USES_CHAIN
A5  Full candidate-local主模型
A6  GNN 2 layers
A7  Shared-CSA shared-peak graph
A8  Softmax weighted CSA pooling τ=0.1/0.2/0.5/1.0
A9  Shuffled RULE_PARENT
A10 Shuffled USES_CHAIN
A11 No Rulelib late fusion
A12 Native vs DreaMS（后续阶段）
```

如果主模型只优于Rulelib，但不优于A1：

> 只能说明学习式rerank有效，不能宣称relation topology带来额外贡献。

---

# 37.关系随机化实验

## 37.1RULE_PARENT shuffle

保持：

```text
同一Spectrum
同一candidate
同一F/P/R节点
同一MATCH
同一fragment mass
同一Rulelib final_score
parent edge数量尽量一致
```

只在candidate内部重连parent edge。

不得跨candidate。

## 37.2USES_CHAIN shuffle

不能只是给Chain node改名字，因为纯重命名是图同构。

需要保持：

```text
chain node数量
edge数量
尽量保持degree分布
```

但重新分配Fragment→Chain连接。

## 37.3两种shuffle实验分开

```text
retrain-on-shuffled：随机图重新训练
```

用于判断随机关系是否仅提供额外模型容量。

```text
test-time perturbation：真实图训练，测试时破坏关系
```

用于判断已训练模型是否依赖真实关系。

二者不能混为一个结论。

---

# 38.Mixed-spectrum压力测试（后续科学验证，不阻塞Stage1）

对目标谱A和干扰谱B：

\[
S_{mix}=S_A+\lambda S_B
\]

\[
\lambda\in\{0,0.05,0.10,0.25,0.50\}
\]

混合后必须重新执行完整：

```text
peak merge
→ Rulelib candidate generation
→ fragment matching
→ final_score
→ evidence snapshot
→ graph
→ rerank
```

禁止复用A原来的MATCH或baseline score。

这类实验只能称：

```text
mixed/co-isolated MS2 robustness stress test
```

不能称色谱解卷积。

---

# 39.工程实现顺序

## P0：冻结基线

交付：

```text
environment.json
pytest_before.txt
library hash
active batch entry path
Rulelib parameter manifest
```

停止条件：无法确认真实import模块或baseline不稳定。

## P1：Evidence schema

实现：

```text
SpectrumRecord
PeakRecord
CandidateRecord
FragmentRecord
EvidenceSnapshot
```

要求：序列化往返后UID、theoretical_mz、ppm、baseline score完全一致。

## P2：Rulelib evidence hook

实现observer/context，确保：

```text
关闭export时旧结果不变
开启export时只增加证据
```

## P3：Evidence audit

检查：

```text
UID
peak raw index
candidate binding
parent resolution
cycle
chain refs
deferred materialization一致性
```

## P4：Native Spectrum Encoder

先只实现：

```text
MassFourierEncoder
IntensityEncoder
2-layer Transformer
```

做shape、permutation、gradient smoke。

## P5：Candidate Graph Builder

完成P/F/R节点和三类边，保证0条跨candidate edge。

## P6：3-layer Relation GNN

先synthetic fixture验证3-hop能力，再接真实Snapshot。

## P7：Candidate pooling + hardmax CSA + fusion

完成整个forward和loss。

## P8：训练/evaluate/infer CLI

实现完整可重复训练。

## P9：消融

至少完成A0–A11。

## P10：DreaMS

后续阶段再接，不阻塞Stage1。

---

# 40.建议CLI

最终至少提供：

```bash
python -m rulelib.rerank doctor --library library.xml

python -m rulelib.rerank snapshot-baseline \
  --input <input> \
  --output <evidence_root> \
  --config configs/rerank_candidate_local_v1.yaml

python -m rulelib.rerank audit-evidence \
  --input <evidence_root>

python -m rulelib.rerank make-splits \
  --evidence <evidence_root> \
  --groups <group_manifest> \
  --output <split_json>

python -m rulelib.rerank train \
  --config configs/rerank_candidate_local_v1.yaml \
  --split <split_json> \
  --fold 0 \
  --seed 17

python -m rulelib.rerank evaluate \
  --checkpoint <ckpt> \
  --split test

python -m rulelib.rerank infer \
  --checkpoint <ckpt> \
  --input <evidence_or_raw_input> \
  --output <rerank_output>
```

`doctor`不得自动下载依赖。

---

# 41.必须实现的单元测试

## 41.1Evidence测试

### test_peak_uid_duplicate_mz

输入两个完全相同m/z/intensity峰：

```text
必须得到两个不同peak_uid
```

### test_fragment_uid_multitarget

一个product生成两个target：

```text
必须是两个fragment_uid
```

### test_product_key_not_parsed_as_expression

```text
productKey="NL[R1]"
但真实expression不引用R1
```

不得生成direct R1 edge。

### test_parent_ambiguous_mask

ambiguous parent：

```text
fragment保留
parent edge缺失
状态记录ambiguous
```

### test_parent_cycle_mask

cycle内parent edge必须从模型图移除。

### test_deferred_materialization_consistency

batch deferred路径和单candidate精确路径：

```text
theoretical_mz
matched raw peak
ppm
```

必须一致。

---

# 42.Graph测试

### test_candidate_local_isolation

两个candidate同时匹配同一raw peak：

```text
它们使用相同Hpeak初始向量
但GNN图节点ID不同
不能存在candidate A→candidate B边
```

### test_shared_peak_within_candidate

同candidate两个fragment匹配同一peak：

```text
只有一个P node
两条MATCH edge
```

### test_chain_token_invariance

交换chain内部ID，只要拓扑同构：

```text
candidate q必须数值一致
```

### test_no_hidden_class_feature

Dataset tensor中不得出现：

```text
class/subclass/adduct id
category
level
grade
baseline rank
```

---

# 43.GNN测试

### test_single_match_edge_value_effect

构造只有一个MATCH邻居的fragment。

只改变ppm edge feature：

```text
GNN输出必须改变
```

证明edge feature进入Value，而不是只进入attention logit。

### test_three_hop_path

构造：

```text
P → F1 → R → F2
```

保持所有其它变量不变，只改变P初始向量。

期望：

```text
1层后F2不变
2层后F2不应获得完整P→F1→R→F2信息
3层后F2改变
```

### test_reverse_relation_attribute_convention

reverse edge必须复制forward定义的attribute，不允许某处反号、某处不反号。

---

# 44.Pooling/Fusion测试

### test_hardmax_low_candidate_invariance

```text
q=[5.0]
δ=5.0
```

加入19个低分：

```text
q=[5.0,0,...,0]
δ仍=5.0
```

### test_single_candidate_csa

```text
δ=qC
```

### test_tied_amax

两个完全相同max：

```text
记录两个tied candidate
训练不得随机选一个
```

### test_baseline_full_pool

神经模型只取前5个candidate，但`bH`必须来自完整CSA candidate pool的max。

### test_residual_bound

始终满足：

```text
abs(rH) <= A <= 0.5
```

### test_initial_baseline_equivalence

初始化状态下：

```text
qC≈0
δ≈0
r≈0
rerank排序≈Rulelib baseline
```

---

# 45.训练Smoke测试

至少构造一个synthetic batch：

```text
2个Spectrum
每谱>=2个CSA
每CSA>=1个candidate
至少一个MATCH
至少一个PARENT
至少一个CHAIN relation
```

要求：

```text
forward成功
backward成功
无NaN/Inf
Spectrum Encoder收到梯度
Fragment Encoder收到梯度
GNN收到梯度
candidate head收到梯度
A_raw收到梯度
```

由于最后q head零初始化，第一次step之前backbone梯度可能非常小/为0；允许先更新head后再次检查第二个step的backbone梯度。

不要求CE接近0，因为bounded residual限制模型最大改动。

---

# 46.运行与缓存Manifest

每次evidence export保存：

```yaml
manifest:
  schema_version: ...
  code_commit: ...
  rulelib_module_path: ...
  rulelib_source_hash: ...
  batch_script_path: ...
  batch_script_hash: ...
  library_sha256: ...
  effective_parameters: ...
  candidate_budget: ...
  preprocessing_version: ...
  parent_resolution_policy: ...
  alias_policy: ...
  created_at: ...
```

模型checkpoint保存：

```yaml
checkpoint_meta:
  evidence_schema_version: ...
  library_sha256: ...
  model_config_hash: ...
  split_hash: ...
  fold: ...
  seed: ...
  baseline_scale_B: ...
  code_commit: ...
```

若hash不匹配，推理默认拒绝运行，除非显式`--allow-version-mismatch`，并在输出中标红状态。

---

# 47.最终输出Schema

```yaml
spectrum_uid: ...
rerank_status: applied | baseline_fallback | no_candidate | no_ms2 | unsupported
model_version: ...
library_sha256: ...
results:
  - rank: 1
    baseline_rank: 3
    class_key: PC
    subclass_key: diacyl
    adduct: +H

    rulelib_final_score: 0.82
    baseline_scaled_score: 0.82
    neural_csa_score: 1.47
    applied_residual: 0.08
    fused_score: 0.90
    conditional_rank_probability: 0.41

    representative_candidate_uid: ...
    representative_candidate_q: 1.47
    tied_max_candidate_uids: []

    evidence_refs:
      important_fragment_uids: []
      parent_edge_refs: []
      chain_edge_refs: []
```

注意：

```text
conditional_rank_probability
```

只是当前selected CSA pool内softmax概率，不是FDR、q-value或真实鉴定概率。

---

# 48.解释性输出

主模型可以保存：

```text
fragment pooling attention αf
hardmax winner candidate
GNN edge attention（可选）
```

但不能把attention直接写成“因果贡献”。

真正解释建议后续实现perturbation：

### Peak perturbation

移除某物理Peak对应的全部MATCH，重新前向：

\[
\Delta q_C
\]

### Relation perturbation

删除某条RULE_PARENT/USES_CHAIN，重新前向：

\[
\Delta q_C
\]

用于case study。

---

# 49.失败与fallback规则

以下情况不得生成伪神经结果：

```text
无MS2
空谱或Imax<=0
无Rulelib candidate
truth training label不在candidate pool
选中CSA均无有效fragment graph
valid neural CSA < 2
snapshot/version不匹配
parent/context严重缺失导致图不可信
模型NaN/OOM
```

推理时fallback：

```text
保留Rulelib baseline排序
rerank_status=baseline_fallback
写reason
```

训练时对应样本跳过neural loss并计数。

---

# 50.批量工程架构

Stage1采用两阶段：

```text
Phase A：CPU Rulelib Evidence Export
原始输入
→ 当前Rulelib批量流程
→ baseline结果
→ evidence snapshots

Phase B：GPU Neural Rerank
snapshots
→ Spectrum Encoder
→ candidate graphs
→ GNN
→ CSA hardmax
→ late fusion
→ rerank结果
```

禁止在40个CPU worker中各加载一份GPU模型。

Windows spawn环境中worker必须显式初始化Rulelib/XML；Linux也必须记录真实multiprocessing start method。

---

# 51.建议目录

```text
artifacts/rerank/<run_id>/
├── manifest.json
├── baseline/
├── evidence/
│   ├── snapshots/
│   ├── audit/
│   └── index.jsonl
├── splits/
├── checkpoints/
├── rerank/
├── metrics/
└── logs/
```

文件写入使用：

```text
.tmp
→ fsync/close
→ atomic replace
```

失败文件不能被`skip-existing`当作成功。

---

# 52.Agent执行顺序：必须逐阶段提交

执行Agent不能一次性大改整个仓库。按以下顺序：

```text
Step1  doctor + baseline freeze
Step2  evidence dataclasses/schema
Step3  Rulelib observer/context hook
Step4  evidence export + replay audit
Step5  graph builder + graph tests
Step6  Native Spectrum Encoder + encoder tests
Step7  Fragment/Chain encoder
Step8  3-layer relation GNN + synthetic 3-hop test
Step9  fragment pooling + qC
Step10 CSA hardmax + late fusion
Step11 listwise loss
Step12 smoke train
Step13 grouped train/evaluate/infer CLI
Step14 ablations
Step15 batch integration
```

每一步完成后必须：

```text
运行新增测试
运行原Rulelib相关回归测试
记录git diff摘要
记录未解决问题
```

在上一步未通过时，不进入下一步。

---

# 53.Stage1明确停止条件

出现以下任一情况必须停止并报告，不得通过“调参”掩盖：

```text
export模式改变Rulelib baseline
candidate context无法稳定恢复
materialized theoretical_mz与原路径不一致
MATCH raw peak index无法稳定映射
parent大量ambiguous且无法审计
跨candidate edge出现
candidate UID不稳定
feature whitelist泄漏Rulelib评分/标签
NaN/Inf
candidate recall明显低于预设门槛
训练split存在重复结构泄漏
```

禁止使用：

```text
oracle插入真值
放宽ppm以提高召回
把grade/coverage塞给模型补性能
静默删掉失败candidate
使用测试集选择K/M/B/超参数
```

---

# 54.Stage1完成定义

Stage1只有同时满足以下条件才算“实现完成”：

1.旧Rulelib关闭rerank时行为不变；
2.EvidenceSnapshot可稳定导出和往返读取；
3.真实theoretical fragment/peak/parent/chain证据可追溯；
4.Candidate-local图不存在跨candidate泄漏；
5.Native Spectrum Encoder输入输出和梯度正确；
6.3层Relation GNN通过3-hop synthetic测试；
7.hardmax CSA pooling和bounded late fusion正确；
8.完整forward/backward无NaN；
9.train/evaluate/infer CLI可运行；
10.所有新增单元测试和smoke通过；
11.输出manifest/config/split/checkpoint均可复现；
12.没有真实标签时只声明engineering complete，不伪造科学性能。

---

# 55.后续DreaMS阶段：只预留接口，本阶段不要展开实现

DreaMS不是新的rerank系统，只替换Spectrum Encoder。

统一接口保持：

```python
SpectrumEncoder.forward(batch)
→ zS:[B,128]
→ Hpeak:[sum_peaks,128]
→ peak_uid mapping
```

## 55.1后续优先路线

### 路线A：DreaMS global + Native peak hybrid

如果DreaMS稳定提供整谱embedding但逐峰token映射不完整：

```text
DreaMS global embedding
→ projection to 128
→ zS

Native Spectrum Encoder peak outputs
→ Hpeak
```

Graph/GNN/Pooling/Fusion全部不改。

### 路线B：完整DreaMS peak representation

只有当能够稳定获取并映射：

```text
DreaMS token ↔ 原始peak_uid
```

时，才使用DreaMS逐峰表示替换Native`Hpeak`。

要求：

```text
不能对DreaMS删掉的peak静默zero-fill
不能复制global embedding假装peak embedding
必须记录checkpoint/preprocessing hash
先冻结DreaMS backbone
只训练projection+下游GNN
```

## 55.2DreaMS比较原则

比较：

```text
Native Spectrum Encoder + same graph/GNN/fusion
vs
DreaMS Spectrum Encoder + same graph/GNN/fusion
```

必须固定：

```text
同一candidate pool
同一EvidenceSnapshot
同一split
同一GNN
同一CSA hardmax
同一late fusion
```

这样才能回答：

> 预训练谱图representation是否比当前Native mass-aware representation提供额外价值。

---

# 56.最终给执行Agent的不可更改清单

执行者不得自行修改以下主设计：

```text
1.最终目标=CSA(Class+Subclass+Adduct)rerank
2.Rulelib候选/fragment/match逻辑保持原样
3.主模型只在末端使用final_score
4.Native Spectrum Encoder=mass/delta Fourier+intensity+2层Transformer
5.每个candidate一张local graph
6.节点=P/F/R三类
7.Chain node=constant learnable token
8.边=MATCH/PARENT/CHAIN三类+reverse
9.MATCH raw edge feature=2D ppm
10.PARENT raw edge feature=32D mass-difference Fourier
11.CHAIN raw edge feature=2D direct/inherited
12.GNN=3层
13.Candidate只pool Fragment representation
14.qC=Candidate compatibility logit
15.CSA主pooling=hard max
16.bH来自完整candidate pool的final_score max
17.fusion=baseline + bounded centered neural residual
18.training=listwise CSA cross entropy
19.DreaMS只作为后续Spectrum Encoder替换
```

如果执行Agent认为其中某项存在严重不可实现问题，必须先输出：

```text
问题位置
复现证据
为什么无法实现
最小替代方案
替代方案会改变什么科学解释
```

未经确认不得自行换架构。

---

# 57.建议实现时优先打印的调试信息

每个Spectrum至少可以在debug模式输出：

```text
spectrum_uid
N_peaks_full
N_peaks_encoder
N_csa_full
N_csa_selected

for each CSA:
  bH
  n_candidates_full
  n_candidates_selected

for each selected candidate:
  n_fragment_generated
  n_fragment_matched
  n_peak_nodes
  n_chain_nodes
  n_match_edges
  n_parent_edges
  n_chain_edges
  qC

CSA:
  winning_candidate_uid
  deltaH
  residual
  fused_score
```

这些只是debug/audit输出，不能作为神经输入。

---

# 58.实现后的第一轮验收顺序

不要一上来跑全数据训练。按以下顺序：

```text
1.单谱Evidence export
2.人工核对1个candidate fragment/peak/parent/chain
3.10谱Evidence audit
4.10谱Graph visualization/debug dump
5.synthetic Spectrum Encoder forward
6.synthetic 3-hop GNN test
7.2谱完整forward/backward
8.20谱smoke training
9.小规模真实fold
10.全量cross-validation
```

只有前一步通过，才进入下一步。

---

# 59.最终模型数学汇总

## 59.1Spectrum

\[
(z_S,H_P)=E_{spec}(S)
\]

其中：

\[
z_S\in R^{128},\qquad H_P\in R^{N\times128}
\]

## 59.2Candidate graph

\[
G_C=(V_P,V_F,V_R,E_M,E_P,E_R)
\]

其中：

```text
EM = MATCH
EP = RULE_PARENT
ER = USES_CHAIN
```

## 59.3GNN

\[
H_C=GNN(G_C,z_S)
\]

得到Fragment representation：

\[
H_F^{(3)}
\]

## 59.4Candidate pooling

\[
h_C^F=AttnPool(H_F^{(3)},z_S)
\]

\[
h_C=MLP([h_C^F,z_S])
\]

\[
q_C=MLP([h_C,z_S])
\]

## 59.5CSA existential pooling

\[
\boxed{\delta_H=\max_{C\in H}q_C}
\]

## 59.6Rulelib baseline

\[
\boxed{b_H=\max_{C\in\mathcal C_H^{full}} finalScore_C}
\]

## 59.7Late fusion

\[
u_H=\delta_H-mean_{J\in V}(\delta_J)
\]

\[
A=0.5\cdot sigmoid(a_{raw})
\]

\[
r_H=A\tanh(u_H)
\]

\[
\boxed{s_H=b_H/B+r_H}
\]

## 59.8Listwise loss

\[
P(H|S)=\frac{e^{s_H}}{\sum_Je^{s_J}}
\]

\[
\boxed{L=-\log P(H_{true}|S)+10^{-3}mean(r_H^2)}
\]

---

# 60.最终结论

当前阶段不是要训练一个“看谱图直接猜脂质类别”的黑箱分类器，也不是让神经网络重新学习Rulelib已经存在的人工评分公式。当前阶段要实现的是一个**Rule-guided、candidate-local、relation-aware的CSA reranker**：完整MS2先经过Native质量感知Transformer得到谱图上下文；Rulelib提供candidate-specific理论fragment、真实MATCH、明确解析的parent关系和chain-variable关系；每个chain candidate独立建立关系图，通过3层GNN计算candidate compatibility；同一CSA内采用hard max表达“只要存在一个强chain解释即可支持该CSA”的existential语义；最后神经证据只以受限残差形式修正Rulelib当前`final_score`，在同谱CSA集合内完成listwise重排序。

**Stage1先把这一整条链实现正确、可审计、可复现。DreaMS只保留Spectrum Encoder替换接口，等Native版本闭环并完成消融以后再接入。**
