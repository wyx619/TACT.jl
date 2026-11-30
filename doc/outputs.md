# Output and checks

[中文](outputs_zh.md) · [Index](README.md) · [Getting started](quickstart.md)

## Trees

```julia
write_newick("out.newick.tre", trees[1]) # one tree
write_forest("out.forest.tre", trees)    # one Newick tree per line
open("out.nexus.tre", "w") do io
    write_nexus(io, trees)
end
```

`write_newick(tree)` and `write_nexus(trees)` return strings. Their IO methods write directly to an IO; `write_newick(io, tree)` adds no newline. `write_forest` omits internal labels. NEXUS includes creation annotations when available. Direct IO avoids constructing another complete output string but does not change the in-memory replicate collection.

## Rates, placements and checking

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

Rates columns are `taxon,birth,death,ccp,source`. Placement rows give `species`, `expected_taxon`, `placed_taxon`, `ranks_up`, `new_clade`, `skipped_taxa`, `n_intruders` and `intruders`; aggregated reports add `replicate`. A higher placed rank or skipped taxon can indicate a non-monophyletic group in the backbone. Review the report and check warnings in context.

`check_results` checks the supplied tree and returns rows without the header; `output` writes a CSV. Check other replicates separately if needed. Keep inputs, package version, parameters and seed with the results.
