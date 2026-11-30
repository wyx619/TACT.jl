# 输入与校验

[English](inputs.md) · [目录](README_zh.md) · [快速入门](quickstart_zh.md)

## 分类信息

`validate_taxonomy_tree(path)` 接受分类 CSV 或 Newick 分类树，返回 `CompactTree`。CSV 的分类阶元列从高到低排列，最后一列为物种，例如：

```csv
family,genus,species
Family1,GenusA,GenusA alpha
Family1,GenusA,GenusA beta
Family1,GenusB,GenusB gamma
```

名称必须构成一致的层级。默认情况下空阶元会报错；`fill_empty=true` 仅对 CSV 有效，会生成占位阶元名，分析前应检查这些名称。分类树各 tip 路径须有相同数量的已命名阶元。`read_taxonomy` 返回 `Taxonomy`，`to_newick` 可将其转换为分类 Newick 字符串。

## 骨干树

用 `read_newick(read(path, String))` 读取 Newick **字符串**。骨干树必须二叉、具有枝长并通过超度量检查。其 tip 必须存在于分类树中，除非明确指定为外群：

```julia
bb, respelled = validate_backbone(bb, tax; outgroups=["Outgroup species"])
```

校验会原位对齐骨干树名称，返回树和改写名称映射；名称比较会规范化大小写、空格和下划线。这只是拼写对齐，并不判定异名：请自行核对分类，不能静默删除物种，也不能假定不同属名是异名。

支持 Newick 输入；`read_newick` 会拒绝 NEXUS 文本。常见错误见[排错指南](troubleshooting_zh.md)。
