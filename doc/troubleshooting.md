# Troubleshooting

[中文](troubleshooting_zh.md) · [Index](README.md) · [Inputs](inputs.md)

| Symptom | What to check |
|---|---|
| Unknown backbone tips | Check spelling and taxonomy coverage; declare real outgroups via `outgroups`. Do not treat unverified names as synonyms. |
| Duplicate names or inconsistent ranks | Inspect the reported CSV lines, including case, spaces and underscores. A name must fit a consistent hierarchy. |
| Empty ranks | Fill them from a trusted source or consciously use `fill_empty=true` for CSV; inspect generated placeholders. |
| Tree is not binary / branch lengths missing / not ultrametric | Supply an appropriate dated binary backbone and inspect branch lengths; changing the tree changes the analysis. |
| Disjoint age interval | `DisjointConstraintError` indicates incompatible placement intervals; inspect locked edges and constraints. |
| Slow or memory intensive | Start Julia with the intended `-t` value, choose `cores`, and account for all returned trees and reports remaining in memory. |
| Different results from Python | RNG and optimizer differ. Compare names, placements, checks and likelihoods instead of expecting identical trees. |

For a repeatable report, retain the exact inputs, error message, package/Julia versions, seed, parameters and thread count.
