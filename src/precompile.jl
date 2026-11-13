# Precompile the placement workflow so that the first call in a fresh Julia
# process does not pay JIT latency. The workload is deliberately small but
# exercises every hot path: Newick parsing, taxonomy CSV reading, validation,
# rate estimation (including the near-critical refinement and the extreme-age
# fallback), placement, the CSV writers and the report.

using PrecompileTools: @compile_workload, @setup_workload

const _PRECOMPILE_TAXONOMY_CSV = """
family,genus,species
FamA,GenA,GenA alpha
FamA,GenA,GenA beta
FamA,GenA,GenA iota
FamA,GenB,GenB gamma
FamA,GenB,GenB delta
FamA,GenB,GenB kappa
FamB,GenC,GenC epsilon
FamB,GenC,GenC zeta
FamB,GenC,GenC lambda
FamB,GenD,GenD eta
FamB,GenD,GenD mu
"""

# Binary and ultrametric (root age 4). Four species are absent from the
# backbone, so placement actually grafts.
const _PRECOMPILE_BACKBONE =
    "(((GenA_alpha:2,GenA_beta:2):1,(GenB_gamma:2,GenB_delta:2):1):1," *
    "((GenC_epsilon:2,GenC_zeta:2):1,GenD_eta:3):1);"

@setup_workload begin
    dir = mktempdir()
    tax_path = joinpath(dir, "taxonomy.csv")
    write(tax_path, _PRECOMPILE_TAXONOMY_CSV)
    backbone = read_newick(_PRECOMPILE_BACKBONE)

    @compile_workload begin
        tax = validate_taxonomy_tree(tax_path)
        validate_backbone(deepcopy(backbone), tax)
        rates = run_precalcs(tax, backbone)
        tree, report = make_replicate(backbone, tax, rates, 0.8, 1)
        write_newick(joinpath(dir, "t.nwk"), tree)
        write(joinpath(dir, "t.nex"), write_nexus(tree))
        write_rates(joinpath(dir, "r.csv"), rates)
        write_placements(joinpath(dir, "p.csv"), report)
        report_summary(report)
        check_results(tree, backbone, tax)
        # Optimiser branches: interior, near-critical, extreme ages, Yule.
        optim_bd([10.0, 5.0, 0.02], 1.0)
        optim_bd([5e-324, 2.0, 1.7e308, 0.5], 0.06)
        optim_yule([10.0, 5.0, 1.0], 0.5)
        # A minimum on the box edge makes Fminbox run several outer
        # iterations, a code path the small clades above never reach.
        tact._fminbox(x -> (x[1] + 1)^2 + (x[2] - 0.5)^2,
                      (G, x) -> (G[1] = 2(x[1] + 1); G[2] = 2(x[2] - 0.5); G),
                      [0.0, 0.0], [1.0, 1.0], [0.5, 0.5])
        get_new_times(MersenneTwister(1), [10.0, 5.0], 0.1, 0.05, 3)
        make_replicates(backbone, tax, rates, 0.8, 1, 2; cores=1)
    end
    rm(dir; recursive=true, force=true)
end
