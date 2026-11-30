# TOML configuration

[中文](config_zh.md) · [Index](README.md) · [Getting started](quickstart.md)

The configuration workflow places named groups under explicit MRCA constraints; it uses a backbone and does not require a taxonomy CSV. For example, save the following as `constraints.toml`, replacing the taxa with names in your backbone:

```toml
[[tact]]
name = "Example"
missing = 3
preserve_generic_monophyly = false

[[tact.include]]
mrca = ["Species A", "Species B"]
stem = false

[[tact.exclude]]
mrca = ["Species C"]
stem = true
```

Each `[[tact]]` needs `name`, `missing` and at least one include constraint. `mrca` lists tips defining the clade; `stem` controls whether its stem edge is included. Exclusions and `preserve_generic_monophyly` are optional. A singleton include must set `stem = true`. Unknown keys in `tact`, `include` or `exclude` are rejected.

```julia
using tact
bb = read_newick(read("backbone.tre", String))
items = read_config("constraints.toml")
trees = run_config(bb, items; replicates=10, seed=42, cores=6)
write_forest("configured.tre", trees)
```

`run_config` also accepts a TOML path, parsed dictionary or vector of `TactItem`. Its default is 10 replicates. With a seed it derives independent replicate seeds and supports parallel execution; without a seed, it uses the supplied `rng` sequentially. Validate the backbone and inspect constraints before running a large analysis.
