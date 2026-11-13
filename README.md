# tact

Julia port of [TACT](https://github.com/jonchang/tact) (Taxonomic Addition for
Complete Trees): stochastic polytomy resolution for incomplete phylogenies.

TACT estimates birth–death–sampling rates across an ultrametric backbone
phylogeny and simulates branching times for unsampled taxa, placing them
compatibly using a taxonomy.

This package exposes a **library API**; the upstream command-line interface is
not part of this port.

## Install

```julia
using Pkg
Pkg.develop(path="path/to/tact.jl")
```

Requires Julia 1.6 or later (`Project.toml` currently targets `julia = "1"`).

## Quick start

```julia
using tact

tax = validate_taxonomy_tree("examples/Carangaria.csv")
bb  = read_newick(read("examples/Carangaria.tre", String))
validate_backbone(bb, tax)

rates = run_precalcs(tax, bb)                    # birth, death, ccp per rank
trees, reports = make_replicates(bb, tax, rates, 0.8, 42, 4; cores=4)

write_newick("out.newick.tre", trees[1])
write_nexus("out.nexus.tre", trees)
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
| Rates | `run_precalcs`, `optim_bd`, `optim_yule`, `lik_constant`, `p0`, `p1`, `crown_capture_probability`, `get_new_times` |
| Placement | `add_missing_taxa`, `graft!`, `graft_clade!`, `lock_clade!`, `fill_new_taxa!`, `ladderize!` |
| Reports | `PlacementReport`, `report_summary`, `write_rates`, `write_placements` |
| Checks | `check_results`, `analyze_taxon`, `count_newick_trees` |
| Config | `read_config`, `run_config`, `do_tact!`, `write_forest` |

## Reproducibility

Within Julia, a given seed and input give the same trees regardless of `cores`
or `julia -t`. Seeds are derived with splitmix64 rather than NumPy's
`SeedSequence`, and the optimiser differs from SciPy's, so **the same seed does
not reproduce byte-identical Python output**. Structural properties, counts and
reports are the basis for cross-language comparison.

## Known differences from upstream Python

- No CLI.
- Different RNG derivation and optimiser: rate estimates and trees differ
  numerically; both implementations use maximum likelihood under the same model.
- Near-critical estimates (`death/birth > 0.99`) take the best of the primary
  solution, a profile-likelihood search and a boundary search; extreme ages
  are solved in scaled units.
- NEXUS output preserves the taxonomy's taxon registration order and
  `creation_method` annotations, but not every whitespace detail of DendroPy.
- The package does not change the process-wide BLAS backend or thread count.
  The optimiser only does 2-element vector operations, which BLAS never
  threads.

## Tests

```julia
using Pkg; Pkg.test()
```

The suite includes end-to-end runs on `examples/Carangaria.csv` and the upstream
fixtures in `test/data/`.

## License

MIT, following upstream TACT. See `LICENSE`.
