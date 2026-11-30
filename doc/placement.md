# Placement and reproducibility

[中文](placement_zh.md) · [Index](README.md) · [Getting started](quickstart.md)

## Rate estimation

`run_precalcs(taxonomy, backbone; min_ccp=0.8, yule=false, cores=Threads.nthreads())` returns `Rates`, with one `Rate` per labelled taxon. Birth and death are estimated where possible; taxa with insufficient information or low crown capture probability can inherit rates. `source` records the origin. `yule=true` selects a pure-birth model. Use the same `min_ccp` for precomputation and placement.

## Generate replicates

```julia
rates = run_precalcs(tax, bb; min_ccp=0.8, cores=6)
trees, reports = make_replicates(bb, tax, rates, 0.8, 42, 100; cores=6)
tree, report = make_replicate(bb, tax, rates, 0.8, 42)
```

Each replicate uses a copy of the backbone. `make_replicates` derives a seed for each index using `replicate_seed`; its first tree does not use the input seed directly and need not equal the separate `make_replicate` call. With the same inputs, seed and package version, results are independent of worker count and scheduling. Python TACT uses a different RNG and optimizer, so matching seeds do not imply identical trees.

Start Julia with `-t 6` to enable six Julia threads. The `cores` keyword caps concurrent work and defaults to `Threads.nthreads()`; it cannot create additional Julia threads. Rate estimation and checking also accept `cores`. The library does not change global BLAS settings. `make_replicates` returns all trees and reports in memory, so account for memory when choosing a large replicate count.
