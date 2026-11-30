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

## 输入与可复现性

- 分类信息可使用 CSV（阶元从高到低排列、最后一列为物种）或 Newick 分类树。
- 骨干树必须是二叉、有年代且超度量的 Newick 树。骨干树物种须存在于分类树中，除非明确指定为外群。`validate_backbone` 会原位对齐名称；分析前请核对名称和异名。
- 输入、包版本和种子相同时，重复结果不受线程数或调度顺序影响。`cores` 限制并发，默认使用 Julia 的线程数。Python TACT 的随机数生成器和优化器不同，生成的树不一定相同。
- `make_replicates` 在内存中返回所有树和报告。如需使用明确的 MRCA 约束代替分类驱动流程，见 [TOML 配置](doc/config_zh.md)。

## 文档

- [快速入门](doc/quickstart_zh.md)和[输入与校验](doc/inputs_zh.md)
- [物种放置与可复现性](doc/placement_zh.md)、[输出与检查](doc/outputs_zh.md)
- [TOML 配置](doc/config_zh.md)、[API 参考](doc/api_zh.md)、[常见问题](doc/troubleshooting_zh.md)
- [完整示例](doc/examples/README_zh.md) · [English documentation](doc/README.md)

## 许可证

MIT，见 [LICENSE](LICENSE)。
