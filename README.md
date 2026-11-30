# TACT.jl

[中文](README_zh.md) · [Documentation](doc/README.md)

A Julia library for [TACT](https://github.com/jonchang/tact), which adds unsampled species to a dated backbone phylogeny using taxonomic constraints and a birth–death process.

TACT.jl estimates rates from the sampled backbone, simulates branching times and places missing species in taxonomically compatible clades. It returns completed trees and placement reports, and provides validation, configuration and Newick/NEXUS output.

## Installation

```julia
using Pkg
Pkg.add(url="https://github.com/wyx619/tact.jl")
```

## Quick start

Start Julia with the desired number of threads, for example `julia -t 6`. Run the example from the repository root, or replace the paths with your own taxonomy and backbone files.

```julia
using tact

# Load and validate the taxonomy and dated backbone.
tax = validate_taxonomy_tree("examples/Carangaria.csv")
bb = read_newick(read("examples/Carangaria.tre", String))
validate_backbone(bb, tax)

# Estimate rates once, then generate four independent replicates.
min_ccp, seed, cores = 0.8, 42, 6
rates = run_precalcs(tax, bb; min_ccp=min_ccp, cores=cores)
trees, reports = make_replicates(bb, tax, rates, min_ccp, seed, 4; cores=cores)

# Save the trees and first placement report; check the first tree.
write_forest("out.newick.tre", trees)
open("out.nexus.tre", "w") do io
    write_nexus(io, trees)
end
write_rates("out.rates.csv", rates)
write_placements("out.placements.csv", reports[1])
checks = check_results(trees[1], bb, tax; output="out.check.csv", cores=cores)
```

The placement report and check above describe the first tree. See [output and checks](doc/outputs.md) for aggregating reports and checking other replicates.

## Inputs and reproducibility

- Provide a taxonomy as a CSV with ranks from broadest to narrowest and species in the final column, or as a Newick taxonomy tree.
- The backbone must be a binary, dated, ultrametric Newick tree. Backbone species must occur in the taxonomy unless explicitly declared as outgroups. `validate_backbone` aligns names in place; review names and synonyms before analysis.
- For the same inputs, package version and seed, replicate results do not depend on thread count or scheduling. `cores` limits concurrency and defaults to Julia's thread count. Python TACT uses a different RNG and optimizer, so its trees need not match.
- `make_replicates` returns all trees and reports in memory. For explicit MRCA constraints instead of a taxonomy-driven run, see [TOML configuration](doc/config.md).

## Documentation

- [Getting started](doc/quickstart.md) and [inputs and validation](doc/inputs.md)
- [Placement and reproducibility](doc/placement.md), [output and checks](doc/outputs.md)
- [TOML configuration](doc/config.md), [API reference](doc/api.md), [troubleshooting](doc/troubleshooting.md)
- [Complete example](doc/examples/README.md) · [中文文档](doc/README_zh.md)

## License

MIT; see [LICENSE](LICENSE).
