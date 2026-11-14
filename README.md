# TACT.jl

Julia rebuild of [TACT](https://github.com/jonchang/tact) (Taxonomic Addition for
Complete Trees): stochastic polytomy resolution for incomplete phylogenies.

TACT estimates birth–death–sampling rates across an ultrametric backbone
phylogeny and simulates branching times for unsampled taxa, placing them
compatibly using a taxonomy.


## Install

```julia
using Pkg
Pkg.add(url="https://github.com/wyx619/tact.jl")
```

Requires Julia 1.9 or later.

## Quick start

```julia
using tact

tax = validate_taxonomy_tree("examples/Carangaria.csv")
bb  = read_newick(read("examples/Carangaria.tre", String))
validate_backbone(bb, tax)

rates = run_precalcs(tax, bb)                    # birth, death, ccp per rank
trees, reports = make_replicates(bb, tax, rates, 0.8, 42, 4; cores=4)

write_newick("out.newick.tre", trees[1])
write("out.nexus.tre", write_nexus(trees))
write_rates("out.rates.csv", rates)
write_placements("out.placements.csv", reports[1])
check_results(trees[1], bb, tax; output="out.check.csv")
```

`make_replicate(bb, tax, rates, min_ccp, seed)` produces a single tree.
`make_replicates` runs several with independent seeds derived from `(seed, i)`,
so results depend only on the seed and index — never on thread count or
scheduling.

## Main API

| Group | Functions |
|---|---|
| Trees / IO | `read_newick`, `read_trees`, `parse_newick`, `write_newick`, `write_nexus`, `CompactTree`, `recompute_index!` |
| Names | `clean_name`, `name_key`, `written_name`, `adopt_names!`, `spelling_clashes` |
| Taxonomy | `read_taxonomy`, `to_newick`, `build_taxonomic_tree`, `TaxonomyError` |
| Validation | `check_binary`, `check_branch_lengths`, `check_ultrametric`, `validate_backbone`, `validate_taxonomy_tree` |
| Rates | `Rate`, `Rates`, `run_precalcs`, `optim_bd`, `optim_yule`, `lik_constant`, `p0`, `p1`, `crown_capture_probability`, `get_new_times` |
| Placement | `make_replicate`, `make_replicates`, `add_missing_taxa`, `graft!`, `graft_clade!`, `lock_clade!`, `fill_new_taxa!`, `ladderize!` |
| Reports | `PlacementReport`, `report_summary`, `write_rates`, `write_placements` |
| Checks | `check_results`, `analyze_taxon`, `count_newick_trees` |
| Config | `read_config`, `run_config`, `do_tact!`, `write_forest` |



## License

MIT
