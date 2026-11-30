# Inputs and validation

[中文](inputs_zh.md) · [Index](README.md) · [Getting started](quickstart.md)

## Taxonomy

`validate_taxonomy_tree(path)` accepts a taxonomy CSV or a Newick taxonomy tree and returns a `CompactTree`. A CSV has one column per rank from broadest to narrowest, followed by species, for example:

```csv
family,genus,species
Family1,GenusA,GenusA alpha
Family1,GenusA,GenusA beta
Family1,GenusB,GenusB gamma
```

Names must form a consistent hierarchy. Missing rank cells are errors by default; `fill_empty=true` creates placeholder rank names and applies only to CSV input. Inspect such placeholders before analysis. The taxonomy tree must have equal numbers of labelled ranks along tip paths. `read_taxonomy` returns a `Taxonomy`; `to_newick` converts it to a taxonomy Newick string.

## Backbone

Read a Newick **string** with `read_newick(read(path, String))`. The backbone must be binary, have branch lengths, and pass the ultrametric check. Its tips must occur in the taxonomy unless explicitly declared as outgroups:

```julia
bb, respelled = validate_backbone(bb, tax; outgroups=["Outgroup species"])
```

Validation aligns backbone labels with the taxonomy in place and returns the tree and a map of rewritten names. Comparisons normalize case, spaces and underscores. This is spelling alignment, not synonym resolution: review names and classification yourself; do not silently drop taxa or assume different genus names are synonyms.

Newick input is supported; `read_newick` rejects NEXUS text. See [troubleshooting](troubleshooting.md) for common failures.
