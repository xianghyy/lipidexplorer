# LipidExplorer 数据处理

生产入口是 Python/Numba，实现 DDA、DIA/SWATH、AIF（含自动多 CE）的 LC-MS 数据处理、profile MS2 质心化和同极性多文件对齐；不启动 MS-DIAL 可执行程序或 .NET。rulelib 在后续完成脂质鉴定。最新源码迁移和精确对比见[迁移完成记录](../docs/DATAPROCESS_COMPLETION.md)。

2026-10-01：真实血小板 DIA（3,702 features / MS2）、其与提取空白的完整对齐（3,740 masters / 代表 MS2）和真实血清 AIF QC（2,794 features / MS2，CE 20）已与旧 DLL 精确对比，rulelib 导出亦通过。最新 951 项回归通过；第三轮同配置记录中，DDA CB1 从 14.84 s 降至 12.08 s，完整 DDA 对齐从 26.38 s 降至 20.59 s，完整 DIA 从 55.57 s 降至 44.19 s，AIF 标准品双 CE 从 29.32 s 降至 23.51 s。血清 AIF 为 125.05 s / 121.72 s，改善有限。AIF QC 是作者截短的文件，计时不含 JSON 导出。范围与证据见[生物数据测试记录](../docs/DATAPROCESS_BIOLOGICAL_VALIDATION_20261001.md)及[速度对比](../docs/DATAPROCESS_MIGRATION_COMPARISON.md)。

## 目录

```text
dataprocess/
  execution.py          # CPU 配额与 worker 限制
  prossmzml/
    reader.py           # mzML XML、二进制解码、RT/极性/MS2 元数据
    numpress.py         # 纯 Python MS-Numpress linear/PIC/SLOF 解码
    processor.py        # 质量切片、重算、同位素、两次 MS2 分配
    isotope_profile.py  # C/H 同位素模拟，保留原 UInt64 溢出与累加顺序
    isotope_assignment.py # 顺序数组同位素归属，复用原模拟结果
    peak_detection.py   # VS1 峰检测
    kernels.py          # 保留原运算顺序的编译内核
    quantitation.py     # MS1 峰顶、边界、面积、S/N 重算
    centroiding.py      # profile MS2 原始平滑、局部最大值和回退规则
    acquisition.py      # 隔离窗口、CE 候选、产品离子色谱、MS2Dec 流程
    ms2_model.py        # 模型峰提取、九种重叠模型、LU 拟合及谱整理
    contracts.py        # 参数、feature、rulelib 输出契约
    bridge.py           # 单文件公开入口
  align/
    native.py           # join、refinement、代表峰、gap filling
    quantitation.py     # gap 选峰与积分内核
    filtering.py        # peak-count、样本分组、QC、blank 过滤
    msp_scoring.py       # 旧流程的候选评分/容器语义
    msp_kernels.py       # 编译谱评分内核
    contracts.py        # 对齐参数、矩阵、rulelib 输出契约
    bridge.py           # 对齐公开入口
```

`msdial5.py` 等兼容导入名仍委托原生 Python；选择旧 `backend="dotnet"` 会报错。

## 使用

可选 XML 加速器：从工作区安装 `python -m pip install -e './LipidExplorer[xml]'`。有 lxml 时自动过滤 XML 事件；没有 lxml 时使用标准库。设置 `LIPIDEXPLORER_XML_BACKEND=etree` 可显式选择原解析器，两种方式使用相同数值解码。

多文件并行使用进程隔离，脚本需要 `__main__` 入口保护：

```python
from LipidExplorer.dataprocess import (
    MzmlProcessingOptions, MzmlAlignmentOptions,
    process_mzml, align_mzml,
)


def main():
    single = process_mzml(
        "sample.mzML",
        MzmlProcessingOptions(ion_mode="Negative", num_threads=4),
    )
    single.write_rulelib_json("work/rulelib_json")
    single.write_msdial_json("work/internal_features.json")

    aligned = align_mzml(
        ["sample_1.mzML", "sample_2.mzML"],
        MzmlProcessingOptions(ion_mode="Negative", num_threads=2),
        MzmlAlignmentOptions(
            gap_filling=True,
            max_parallel_files=2,
            msp_library_path="/path/to/MSMS-Public_all-neg-VS19.msp",
        ),
    )
    aligned.write_rulelib_json("work/alignment_rulelib_json")
    aligned.write_json("work/project.alignment.json")
    aligned.write_legacy_json("work/project.legacy.alignment.json")


if __name__ == "__main__":
    main()
```

复现旧流程时必须使用相同 MSP 库及参数。`msp_library_path=None` 是无注释分数模式，会改变部分 refinement/代表峰选择，不能用来承诺旧有 MSP 流程的一致性。

默认 `legacy_file_order=True` 按文件名降序分配 file ID，复现归档 CB Website 项目的样本顺序；旧目录枚举并非对任意目录都保证降序。比较其他项目时，按旧 `samples` 清单传入路径，并设 `legacy_file_order=False`。`reference_file_index` 指向**最终有效顺序**。CB1/CB2 为负极性，CB3 为正极性，应分别成组。

`num_threads` 是每个文件的计算 worker 上限，阶段中可能使用线程或进程，不是固定 CPU 绑核。`max_parallel_files` 控制同时处理的文件数；运行时按 affinity/cgroup CPU 配额限制并发。四个可用 CPU 下，本次测试使用单文件 4 worker，或两个文件各 2 worker；数据阶段结束后 MSP 评分可使用合计四个 worker。

DIA/AIF 的 MS2Dec 现在也使用这一配额：产品离子色谱、平滑、模型峰检测、基线校正和拟合采用保留原累加顺序的批量编译内核。稀疏谱在支持安全 fork 的主线程使用共享只读上下文的进程；密集谱使用释放 GIL 的数值线程，避免传输巨大谱图。任务数量受限，结果按原 feature 顺序合并，所有 worker 使用完整文件的峰宽统计。没有 Numba 时保留串行 Python 实现。

同一次运行中，共享每条 MS2 谱的不可变整理结果，再按各 feature 的前体边界选峰；两次 MS2 分配仍然保留。该复用对每个新 mzML 的首次处理有效，不要求命中上次运行的文件缓存。

## 流程与兼容性

单文件顺序：读取/provider 兼容 → Single 质量网格 → 平滑/VS1/背景过滤 → 第一次 MS2 分配 → MS1 容差重算 → 第二次 MS2 分配 → 最终去重 → 同位素 → RT/m/z 排序和 PeakID → 按采集方式完成 MS2Dec。

数据处理使用 `read_mzml(..., msdial_provider_compat=True)`，复现本项目旧 DLL 丢弃每条质心谱最后一个点的行为。三个 CB 文件已逐谱核对；独立 reader 默认保留全部点。`ms2_terminal_point_compat` 是额外导出兼容开关，默认关闭，不能再重复丢点。

对齐顺序：单文件处理 → MSP 候选容器 → m/z/RT join → filter/refiner → 代表峰和 MS2 → gap filling。MSP 评分提供旧对齐所用的候选证据，最终脂质鉴定仍使用 rulelib。所有并行结果按输入任务顺序合并，标量内核不使用 fastmath。

输出：

- `write_msdial_json()`：旧单文件 PascalCase 契约。
- 单文件 `write_json()`：完整精度 feature 及所有 CE 的 MS2 集合。
- 对齐 `write_json()`：原生丰富对齐矩阵，默认 camelCase，可传 `camel_case=False`；完整保留 S/N、噪声、填充率、参数、各 CE 代表谱与 blank 标志，读回对象精确一致。
- `write_legacy_json()`：旧 Website 对齐字段布局。
- `write_rulelib_json()`：导出带 MS2 feature 的鉴定输入。传 `all_collision_energies=True` 按 CE 分目录导出，不合并谱。

已验证三份 CB DDA 单文件及 CB1/CB2 对齐、公开 SWATH/profile 片段、受控多 CE/分组/QC/blank 对齐，以及完整 DIA 提取空白和 AIF 标准品运行。DIA 空白为 2,538 features / 2,538 MS2；AIF 标准品为 974 features，10/30 CE 各 974 个非空 MS2。已比较数据与旧 DLL 精确相等，不设置数值容差。2026-10-01 按作者样本表更正了 DIA 样本属性，新生物样本验证见 [最新测试记录](../docs/DATAPROCESS_BIOLOGICAL_VALIDATION_20261001.md)。

支持 float32/64、signed int32/64、无压缩/zlib，以及 MS-Numpress linear/PIC/SLOF（含组合 zlib CV）。Numpress 解码通过独立官方 C++ 参照；旧部署 reader 不支持的编码，按官方解码值无损转成 float64 后比较旧算法，不能描述为旧 reader 对这些编码的直接等价读取。

新 AIF 文件是化学标准品，不是脂质生物样本批次；新增 DIA/AIF 对齐证据使用各自运行的两个技术重复。数据来源和 SHA-256 在 [真实模式输入记录](../../experiments/dataprocess_real_modes/README.md) 中；上述验证不能推导任意仪器、任意完整批次均零差异。

### DIA/SWATH、AIF 与 profile 参数

```python
options = MzmlProcessingOptions(
    ion_mode="Positive",
    acquisition_type="SWATH",  # DIA 是 SWATH 别名；也支持 DDA、AIF
    ms2_data_type="Auto",       # 从 mzML CV 识别；可显式 Profile/Centroid
    do_ms2_chrom_deconvolution=None,  # DDA 关闭，SWATH/AIF 开启
    target_collision_energy=-1.0,    # 旧核心的默认谱选择
    ms2_sigma_window=0.5,
    ms2_average_peak_width=30.0,
    keep_original_precursor_isotopes=False,
    ms2_collection_mode="auto",      # AIF 自动建立每个正 CE 的集合
    collision_energy_source="auto",  # 默认：AIF 补充 activation CE；DDA/SWATH 不改
)
# 同一 options 可传给 process_mzml 或 align_mzml。
```

MS1 profile 按旧 provider 原始点提取 EIC；MS2 profile 才进入质心化。不要将 `target_collision_energy=0` 当作“自动”：它是显式选择，可能改变或清空 MS2。`ms2_collection_mode="single"` 保留按一个目标调用旧 MS2Dec 核心的入口；显式非负 `target_collision_energy` 也选择该入口。

旧 mzML provider 将 activation CE 放在 precursor 上、spectrum CE 留为 0；旧 Website 自动 AIF 因此没有 CE 集合，最终失败。现在默认 `collision_energy_source="auto"`：仅对 AIF，保留已有正 spectrum CE，以正 activation CE 补充缺失/非正值；DDA/SWATH 不改。`"provider"` 显式复现旧字段语义，`"precursor"` 显式使用 activation CE。仍无正 CE 时抛 `MissingCollisionEnergyError`，不捏造能量值。

开发 oracle 对旧 DLL 施加同样输入映射后，受控 20/40 CE 和真实 10/30 CE 的完整谱、扫描 ID 精确相等。该适配是明确的输入改进；旧 Website 默认 AIF 失败的路径没有被描述为成功输出。

```python
aif = process_mzml("aif.mzML", MzmlProcessingOptions(
    ion_mode="Positive", acquisition_type="AIF",
    collision_energy_source="auto",
))
aif.write_json("work/aif.full.json")
aif.write_rulelib_json("work/aif_rulelib", all_collision_energies=True)
# 最小 CE 是默认单谱视图；可以显式选择其他 CE，完整集合始终保留。
ce40 = aif.for_collision_energy(40.0)
```

对齐 `sample_types`（Sample/QC/Blank/Standard）和 `sample_classes` 按**有效文件顺序**传入；省略时为全部 Sample、同一组。`qc_at_least_filter`、`minimum_detected_in_one_group_percent`、`blank_filter_enabled` 及其保留/阈值参数按旧规则执行。`consider_br_cl_isotopes=True` 开启原 Br/Cl 分支，默认 False 保持 CB 基线。

## 新文件加速与缓存

峰检测按连续数组分块，MS1 重算、gap 积分和 MSP 评分采用编译标量内核。同一次对齐在内存中复用 MS1 索引，因此每批都是新文件也能加速。MS1 只打包一次，RT 截取使用视图；两个 MS2 分配阶段保留，共享扫描索引及谱整理，DDA 扫描选择在数组内核执行。同位素归属按原顺序在编译内核中更新。任务内保留各文件的 MS1 数组会增加驻留内存，大批次应结合总进程内存选择并发数。

密集 DIA/AIF 的同一原始谱、完全相同扫描序列和有序产品离子前缀在本次处理内共享 EIC 与单离子峰检测。每个 feature 仍按自己的离子集合、目标扫描和阈值计算模型。共享组准备及 feature 分块拟合使用同一有界 executor，按原 feature 索引合并；单个共享 EIC 矩阵超过 64 MiB 时保留逐 feature 路径。谱拟合、严格幅度筛选和四位小数去重保持数组形式，公开 `Ms2Peak` 数值转换为 Python float。

文件 feature cache 和 mzML 解码磁盘缓存**默认关闭**。仅反复处理相同文件时，可显式设置 `LIPIDEXPLORER_FEATURE_CACHE=1`、`LIPIDEXPLORER_MZML_CACHE=1`；对应 `*_CACHE_DIR` 可调整目录。共享 MSP 解析库缓存和 Numba 编译缓存可用于不同样本；首次编译耗时应另行统计。

原 DDA 优化实验记录为单文件约 9–10 s、CB1/CB2 完整对齐约 22–27 s。第三轮最终同条件交替三轮 CB1 中位数为优化前 14.84 s / 后 12.08 s，均为 4 worker；此前 8.64 s 记录亦设置 4 worker，不能只用配置不同解释时间差。完整 DDA 对齐最终中位数为 20.59 s。不同日期、负载及源码版本的记录应分别使用；真实 DIA/AIF 最终版本仅计时一次，血清 AIF 没有明显全流程提速。详细条件、阶段计时和 .NET 计时口径见 [性能报告](../docs/DATAPROCESS_MIGRATION_COMPARISON.md)。

## 验证

从 `/data1/xiahy/software` 执行：

```bash
# 单文件完整精度参照由开发用 scripts/dataprocess_oracle 生成。
python3 scripts/benchmark_dataprocess.py CB_10min_1.mzML \
  --threads 4 --reference /path/to/oracle_cb1.json \
  --output /tmp/single_check

# 两文件完整处理，包括 MSP 与 gap filling；自动禁用文件数据缓存。
python3 scripts/benchmark_dataprocess.py CB_10min_1.mzML CB_10min_2.mzML.mzml \
  --threads 2 --parallel-files 2 \
  --msp web/LipidExploreBE/algorithms/msdial/MSMS-Public_all-neg-VS19.msp \
  --reference /path/to/old.alignment.json \
  --internal-reference /path/to/oracle_alignment_internal.json \
  --output /tmp/alignment_check

python3 -m pytest -q tests/test_dataprocess_exactness.py \
  tests/test_dataprocess_modes.py tests/test_dataprocess_completion.py \
  tests/test_dataprocess_inputs.py

# 开发验证：官方 Numpress + 旧 DLL 编码/算法参照，不下载数据。
python3 scripts/verify_dataprocess_inputs.py --output /tmp/input_check
python3 scripts/verify_dataprocess_real_modes.py --mode both \
  --technical-alignment --output /tmp/real_modes_check
```

比较不设置数值容差；对齐按检测到的 `(file_id, PeakID)` 成员组成对应，输出行号单独记录。当前 1,146 个行号不同已获允许；MS2、前体质量、RT、面积和样本组成均一致。gap 无 MS2 的空值与旧内部对象存在契约映射，见 [迁移审计](../docs/DATAPROCESS_SOURCE_AUDIT.md)。

开发 oracle 使用 .NET 仅生成参照，位于 `scripts/dataprocess_oracle/`，不在生产依赖内。请统一使用 `LipidExplorer.dataprocess` 包路径；比较不同源码快照时指定各自 `NUMBA_CACHE_DIR`，避免混用包含旧包名的编译缓存。
