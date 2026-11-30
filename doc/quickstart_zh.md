# 快速入门

[English](quickstart.md) · [目录](README_zh.md) · [主页](../README_zh.md)

在仓库根目录使用 `julia --project=. -t 6` 启动 Julia。以下使用自带的 Carangaria 分类文件和年代骨干树；分析自己的数据时替换两条路径。

```julia
using tact

tax = validate_taxonomy_tree("examples/Carangaria.csv")
bb = read_newick(read("examples/Carangaria.tre", String))
validate_backbone(bb, tax) # 对齐骨干树名称并检查树

min_ccp, seed, cores = 0.8, 42, 6
rates = run_precalcs(tax, bb; min_ccp=min_ccp, cores=cores)
trees, reports = make_replicates(bb, tax, rates, min_ccp, seed, 4; cores=cores)
write_newick("out.newick.tre", trees[1])
write_rates("out.rates.csv", rates)
write_placements("out.placements.csv", reports[1])
checks = check_results(trees[1], bb, tax; output="out.check.csv", cores=cores)
```

这里的报告和检查对应第一棵生成树；如有需要，请分别检查其他树。`validate_backbone` 可能修改骨干树名称以匹配分类树，详见[输入指南](inputs_zh.md)。[输出指南](outputs_zh.md)介绍如何写出所有重复；[示例脚本](examples/README_zh.md)把结果写入临时目录。
