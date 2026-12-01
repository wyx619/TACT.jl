# 命令行

[English](cli.md) · [目录](README_zh.md) · [主页](../README_zh.md)

在仓库根目录使用 `julia --project=. -t 6 cli.jl 命令 [选项]`。从其他目录调用时，`--project` 和 `cli.jl` 均使用绝对路径。每个命令可用 `--help` 查看选项。Julia 的 `-t` 指定线程数；不接受 `--cores` 或 `--chunksize`。不支持 NeXML。

```powershell
julia --project=. -t 6 cli.jl tact_build_taxonomic_tree taxonomy.csv --output taxonomy.tre
julia --project=. -t 6 cli.jl tact_add_taxa --backbone backbone.tre --taxonomy taxonomy.csv --output result --replicates 10 --seed 42
julia --project=. -t 6 cli.jl tact_check_results result.newick.tre --backbone backbone.tre --taxonomy taxonomy.tre --output check.csv
julia --project=. -t 6 cli.jl tact_add_config --backbone backbone.tre --config constraints.toml --output configured --seed 42
```

`tact_add_taxa` 默认生成一棵树，`tact_add_config` 默认生成十棵。前者写出 `.newick.tre`、`.nexus.tre`、`.rates.csv`、`.placements.csv` 和 `.log.txt`；后者写出两个树文件和日志。已有输出文件会被覆盖。分类流程未指定种子时会打印生成的随机种子。`--verbose` / `-v` 显示额外进度；日志内容和错误措辞与 Python TACT 不完全相同。`tact_check_results` 不指定 `--output` 时将 CSV 写到标准输出；多树文件只检查第一棵。分类树构建支持 `--schema newick` 或 `--schema nexus`。

除线程和进程分块参数外，CLI 选项尽量与 Python 命令对应。Julia 使用不同的随机数生成器和数值优化器，生成树不要求与 Python 相同。详见[输入](inputs_zh.md)、[放置](placement_zh.md)、[输出](outputs_zh.md)和 [TOML 配置](config_zh.md)。
