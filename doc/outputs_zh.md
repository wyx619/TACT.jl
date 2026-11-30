# 输出与检查

[English](outputs.md) · [目录](README_zh.md) · [快速入门](quickstart_zh.md)

## 树

```julia
write_newick("out.newick.tre", trees[1]) # 单棵树
write_forest("out.forest.tre", trees)    # 每行一棵 Newick 树
open("out.nexus.tre", "w") do io
    write_nexus(io, trees)
end
```

`write_newick(tree)` 和 `write_nexus(trees)` 返回字符串；对应的 IO 方法直接写入 IO，`write_newick(io, tree)` 不添加换行。`write_forest` 省略内部节点标签。NEXUS 在有创建方法时包含相应注释。直接写入 IO 可避免额外构造完整输出字符串，但不会改变重复结果在内存中的收集方式。

## 速率、放置和检查

```julia
write_rates("out.rates.csv", rates)
aggregate = PlacementReport(tax, bb.tip_labels; replicates=true)
for (i, report) in enumerate(reports)
    add_replicate!(aggregate, i, report)
end
write_placements("out.placements.csv", aggregate)
println(report_summary(aggregate))
rows = check_results(trees[1], bb, tax; output="out.check.csv", cores=6)
```

速率表列为 `taxon,birth,death,ccp,source`。放置表包含 `species`、`expected_taxon`、`placed_taxon`、`ranks_up`、`new_clade`、`skipped_taxa`、`n_intruders` 和 `intruders`；合并报告增加 `replicate` 列。放置到更高阶元或跳过阶元可能表示骨干树中该分类群不是单系群，应结合报告和检查警告判断。

`check_results` 检查传入的树并返回不含表头的数据行；`output` 可写出 CSV。如需检查其他重复，须分别调用。请随结果保留输入、包版本、参数和随机种子。
