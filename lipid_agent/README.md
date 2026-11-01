# Lipidagent

第一版是确定性的 Python 状态机和 Service 层，所有化学计算继续由 `../LipidExplorer` 完成。

```bash
export PYTHONPATH=/data/hyxiang/software/Lipidagent:/data/hyxiang/software
/data/hyxiang/anaconda3/envs/software/bin/python -m lipid_agent validate-library --library /data/hyxiang/software/libraryadd.xml
/data/hyxiang/anaconda3/envs/software/bin/python -m lipid_agent identify --input /data/hyxiang/software/examples/predict_input_example.json
```

每次鉴定保存 `runs/<run_id>/request.json`、`normalized_request.json`、`identification_result.json`、`identification_view.json`、`evidence_snapshot.json`、`claim_audit.json` 和 `library_manifest.json`。`identification_view.json` 是给 Agent 的有限结果契约；完整引擎结果只在显式深度查询时读取。CLI、FastAPI 和工具函数共享同一个 `LipidExplorerEngine`。

`mcp/` 提供无 SDK 依赖的工具契约和资源路由；安装 MCP SDK 后可将这些函数注册到具体 MCP host。MS-DIAL 适配器只允许通过固定配置调用，默认不会执行外部程序。

## IdentificationView

`lipid_identify_ms2` 直接返回有限摘要，包含前 5 个候选、分数、匹配离子数、输入来源、结构支持层级和可验证质量标记；DeepSeek Harness 的 Lipidagent Skill 负责规定工具顺序和解释格式，同时自动附带 MS2 总览图。`score` 是排序指标，不是概率。

极性和加合物只记录为“已提供”或“未提供”。当用户未提供加合物时，规则库枚举出的 `+H` 等路径不会被写成用户输入。sn 位点和双键位置默认保持未支持。

MCP 的 `lipid_get_run` 默认返回摘要；只有 `detail=full` 才读取完整引擎结果。`lipid_get_evidence` 默认读取当前排名第一候选的最多 20 条证据，完整证据需要显式传 `full=true`。规则摘要必须指定 `class_key`。`lipid_identify_batch` 为多条独立谱图提供有界批量入口，不把多条谱图的证据合并。

## MS2 结果图

`lipid_plot_ms2` 是 DeepSeek Harness 中的绘图工具。首次鉴定会自动生成 `overview`；该工具只读取已保存的
`normalized_request.json`、`identification_view.json` 和 `evidence_snapshot.json`，由
matplotlib 生成确定性的 PNG/SVG，并把匹配离子 JSON 一并保存到
`runs/<run_id>/plots/`。

支持的图形类型：

- `overview`：观测 MS2 总览；无候选时也可以生成。
- `candidate_match`：一个候选的观测峰、理论匹配离子和 ppm 误差。
- `candidate_compare`：最多前 3 个候选的匹配比较。

MCP 返回有限元数据和图片附件，不把图片编码成 Agent 的长文本。正常鉴定响应会直接附带总览图；用户要求查看具体候选或比较候选时再调用该工具。
