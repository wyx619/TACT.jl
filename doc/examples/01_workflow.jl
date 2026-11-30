using tact

function main()
    root = normpath(joinpath(@__DIR__, "..", ".."))
    taxonomy = validate_taxonomy_tree(joinpath(root, "examples", "Carangaria.csv"))
    backbone = read_newick(read(joinpath(root, "examples", "Carangaria.tre"), String))
    validate_backbone(backbone, taxonomy)
    min_ccp, seed, cores = 0.8, 42, 6
    rates = run_precalcs(taxonomy, backbone; min_ccp=min_ccp, cores=cores)
    trees, reports = make_replicates(backbone, taxonomy, rates, min_ccp, seed, 4; cores=cores)
    mktempdir() do dir
        write_forest(joinpath(dir, "trees.newick.tre"), trees)
        open(joinpath(dir, "trees.nexus.tre"), "w") do io
            write_nexus(io, trees)
        end
        write_rates(joinpath(dir, "rates.csv"), rates)
        aggregate = PlacementReport(taxonomy, backbone.tip_labels; replicates=true)
        for (i, report) in enumerate(reports)
            add_replicate!(aggregate, i, report)
        end
        write_placements(joinpath(dir, "placements.csv"), aggregate)
        rows = check_results(trees[1], backbone, taxonomy; output=joinpath(dir, "check.csv"), cores=cores)
        @assert length(trees) == 4 && all(t -> is_binary(t, t.root), trees)
        @assert all(r -> r.added == reports[1].added, reports)
        println("trees=", length(trees), " tips=", trees[1].ntips,
                " added per tree=", reports[1].added, " check rows=", length(rows))
        println(report_summary(aggregate))
        println("Temporary output: ", dir)
    end
end

main()
