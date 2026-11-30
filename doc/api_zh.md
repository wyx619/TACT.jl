# API 参考

[English](api.md) · [目录](README_zh.md) · [快速入门](quickstart_zh.md)

| 任务 | 入口 | 返回值 |
|---|---|---|
| 读取树 | `read_newick`, `parse_newick`, `read_trees` | `CompactTree` 或集合；`read_newick` 接受文本 |
| 准备分类 | `read_taxonomy`, `to_newick`, `validate_taxonomy_tree` | `Taxonomy`、Newick 字符串或校验后的树 |
| 校验骨干树 | `validate_backbone`, `check_binary`, `check_branch_lengths`, `check_ultrametric` | 校验后的树或错误；骨干树校验还返回改名映射 |
| 估计速率 | `run_precalcs`, `optim_bd`, `optim_yule` | `Rates` 或出生率／死亡率对 |
| 添加缺失物种 | `make_replicate`, `make_replicates`, `add_missing_taxa` | 树与报告、两者的向量，或修改后的树 |
| 输出与报告 | `write_newick`, `write_nexus`, `write_forest`, `write_rates`, `write_placements`, `report_summary` | 根据方法返回字符串、IO 或文件 |
| 检查 | `check_results`, `analyze_taxon` | 数据行或阶元分析 |
| 约束 | `read_config`, `run_config`, `TactItem`, `TactConstraint` | 配置项或树 |

`CompactTree` 保存树拓扑及派生索引。以 `!` 结尾的函数（包括 `add_missing_taxa`）会修改参数；`make_replicate` 和 `make_replicates` 复制骨干树。`make_replicates` 返回的 `trees` 和 `reports` 按索引对应。`PlacementReport` 在内存中保存放置行，详见[输出](outputs_zh.md)。

完整签名和默认值可在 Julia 中用 `?make_replicates` 或 `@doc run_precalcs` 查询。`TactError` 是库自身错误的基类；输入校验也可能抛出 `ArgumentError`。
