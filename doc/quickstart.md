# Getting started

[中文](quickstart_zh.md) · [Index](README.md) · [Home](../README.md)

From the repository root, start Julia with `julia --project=. -t 6`. The bundled Carangaria files provide a dated backbone and a taxonomy; replace both paths for your analysis.

```julia
using tact

tax = validate_taxonomy_tree("examples/Carangaria.csv")
bb = read_newick(read("examples/Carangaria.tre", String))
validate_backbone(bb, tax) # aligns backbone names and checks the tree

min_ccp, seed, cores = 0.8, 42, 6
rates = run_precalcs(tax, bb; min_ccp=min_ccp, cores=cores)
trees, reports = make_replicates(bb, tax, rates, min_ccp, seed, 4; cores=cores)
write_newick("out.newick.tre", trees[1])
write_rates("out.rates.csv", rates)
write_placements("out.placements.csv", reports[1])
checks = check_results(trees[1], bb, tax; output="out.check.csv", cores=cores)
```

The first report and check belong to the first generated tree. Repeat checks for other trees as required. `validate_backbone` can modify backbone labels to match the taxonomy; see [inputs](inputs.md). See [outputs](outputs.md) to write all replicates and [examples](examples/README.md) for a self-contained script that writes into a temporary directory.
