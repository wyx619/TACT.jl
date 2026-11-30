# API reference

[中文](api_zh.md) · [Index](README.md) · [Getting started](quickstart.md)

| Task | Entry points | Result |
|---|---|---|
| Read trees | `read_newick`, `parse_newick`, `read_trees` | `CompactTree` or a collection; `read_newick` takes text |
| Prepare taxonomy | `read_taxonomy`, `to_newick`, `validate_taxonomy_tree` | `Taxonomy`, Newick string or validated tree |
| Validate backbone | `validate_backbone`, `check_binary`, `check_branch_lengths`, `check_ultrametric` | validated tree or error; backbone validation also returns renamings |
| Estimate rates | `run_precalcs`, `optim_bd`, `optim_yule` | `Rates` or birth/death pair |
| Add missing species | `make_replicate`, `make_replicates`, `add_missing_taxa` | tree/report pair, vectors of both, or modified tree |
| Output and report | `write_newick`, `write_nexus`, `write_forest`, `write_rates`, `write_placements`, `report_summary` | string, IO or file depending on method |
| Check | `check_results`, `analyze_taxon` | rows or taxon analysis |
| Constraints | `read_config`, `run_config`, `TactItem`, `TactConstraint` | configuration items or trees |

`CompactTree` stores tree topology and derived indices. Functions ending in `!`, including `add_missing_taxa`, mutate their arguments. `make_replicate` and `make_replicates` copy the backbone. The `trees` and `reports` vectors returned by `make_replicates` have matching indices. `PlacementReport` keeps placement rows in memory; see [outputs](outputs.md).

For precise signatures and defaults, use Julia help: `?make_replicates` or `@doc run_precalcs`. `TactError` is the base of library-specific errors; input validation may also raise `ArgumentError`.
