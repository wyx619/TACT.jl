# TOML 配置

[English](config.md) · [目录](README_zh.md) · [快速入门](quickstart_zh.md)

配置流程通过明确的 MRCA 约束放置命名物种组，使用骨干树，不要求分类 CSV。以下内容可保存为 `constraints.toml`，物种名称需替换为骨干树中的名称：

```toml
[[tact]]
name = "Example"
missing = 3
preserve_generic_monophyly = false

[[tact.include]]
mrca = ["Species A", "Species B"]
stem = false

[[tact.exclude]]
mrca = ["Species C"]
stem = true
```

每个 `[[tact]]` 需要 `name`、`missing` 和至少一个 include 约束。`mrca` 列出定义分类群的 tips；`stem` 控制是否包括其茎枝。exclude 和 `preserve_generic_monophyly` 可选。只有一个 tip 的 include 必须设置 `stem = true`。`tact`、`include` 或 `exclude` 中的未知键会报错。

```julia
using tact
bb = read_newick(read("backbone.tre", String))
items = read_config("constraints.toml")
trees = run_config(bb, items; replicates=10, seed=42, cores=6)
write_forest("configured.tre", trees)
```

`run_config` 也接受 TOML 路径、已解析的字典或 `TactItem` 向量，默认生成 10 棵树。指定种子时会派生独立种子并支持并行；未指定种子时使用传入的 `rng` 顺序生成。大规模分析前请校验骨干树并核查约束。
