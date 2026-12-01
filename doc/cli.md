# Command line

[中文](cli_zh.md) · [Index](README.md) · [Home](../README.md)

From the repository root, run `julia --project=. -t 6 cli.jl COMMAND [OPTIONS]`. From another directory use absolute paths for both `--project` and `cli.jl`. Use `--help` for each command. Julia's `-t` sets the worker count; `--cores` and `--chunksize` are not accepted. No NeXML support is provided.

```powershell
julia --project=. -t 6 cli.jl tact_build_taxonomic_tree taxonomy.csv --output taxonomy.tre
julia --project=. -t 6 cli.jl tact_add_taxa --backbone backbone.tre --taxonomy taxonomy.csv --output result --replicates 10 --seed 42
julia --project=. -t 6 cli.jl tact_check_results result.newick.tre --backbone backbone.tre --taxonomy taxonomy.tre --output check.csv
julia --project=. -t 6 cli.jl tact_add_config --backbone backbone.tre --config constraints.toml --output configured --seed 42
```

`tact_add_taxa` defaults to one replicate; `tact_add_config` defaults to ten. The former writes `.newick.tre`, `.nexus.tre`, `.rates.csv`, `.placements.csv` and `.log.txt`; the latter writes the two tree files and a log. Existing output files are overwritten. A generated random seed is printed for unseeded taxonomy runs. `--verbose` / `-v` prints additional progress; log messages and exact error wording differ from Python TACT. `tact_check_results` writes CSV to standard output when `--output` is omitted and checks only the first tree in a multi-tree file. Tree-building accepts `--schema newick` or `--schema nexus`.

CLI parameters follow the Python commands where applicable, except thread and process chunk controls. Results use Julia's RNG and numerical optimizer and need not match Python trees. See [inputs](inputs.md), [placement](placement.md), [outputs](outputs.md) and [TOML configuration](config.md).
