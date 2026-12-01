# TACT.jl

[English](README.md) · [中文文档](doc/README_zh.md)

[TACT](https://github.com/jonchang/tact) 的 Julia 库实现：利用分类约束和出生—死亡过程，将未采样物种添加到具有年代信息的骨干树中。

TACT.jl 根据骨干树估计速率、模拟分枝时间，并将缺失物种放入与分类信息相容的分支。库返回完整树和放置报告，同时提供校验、配置及 Newick/NEXUS 输出。

## 安装

```julia
using Pkg
Pkg.add(url="https://github.com/wyx619/tact.jl")
```

## 快速开始

使用所需线程数启动 Julia，例如 `julia -t 6`。请从仓库根目录运行示例，或将路径替换为自己的分类文件和骨干树。

```julia
using tact

# 读取并校验分类树和年代骨干树。
tax = validate_taxonomy_tree("examples/Carangaria.csv")
bb = read_newick(read("examples/Carangaria.tre", String))
validate_backbone(bb, tax)

# 估计一次速率，然后生成四个独立重复。
min_ccp, seed, cores = 0.8, 42, 6
rates = run_precalcs(tax, bb; min_ccp=min_ccp, cores=cores)
trees, reports = make_replicates(bb, tax, rates, min_ccp, seed, 4; cores=cores)

# 保存所有树和第一份放置报告，并检查第一棵树。
write_forest("out.newick.tre", trees)
open("out.nexus.tre", "w") do io
    write_nexus(io, trees)
end
write_rates("out.rates.csv", rates)
write_placements("out.placements.csv", reports[1])
checks = check_results(trees[1], bb, tax; output="out.check.csv", cores=cores)
```

上面的放置报告和检查结果对应第一棵树。如何合并报告及检查其他重复，见[输出与检查](doc/outputs_zh.md)。

## 文档

- [快速入门](doc/quickstart_zh.md)和[输入与校验](doc/inputs_zh.md)
- [物种放置与可复现性](doc/placement_zh.md)、[输出与检查](doc/outputs_zh.md)
- [TOML 配置](doc/config_zh.md)、[API 参考](doc/api_zh.md)、[常见问题](doc/troubleshooting_zh.md)
- [完整示例](doc/examples/README_zh.md) · [English documentation](doc/README.md)

## 命令行

在仓库根目录通过 `cli.jl` 调用命令：

```powershell
julia --project=. -t 6 cli.jl tact_add_config --backbone backbone.tre --config constraints.toml --output result --seed 42
```

支持 `tact_add_taxa`、`tact_add_config`、`tact_build_taxonomic_tree` 和 `tact_check_results` 四个命令；在命令后加 `--help` 可查看选项。通过 `-t` 设置 Julia 线程。支持 Newick 输入及 Newick 和 NEXUS 输出。详见[命令行指南](doc/cli_zh.md)。

## 许可证

MIT，见 [LICENSE](LICENSE)。
