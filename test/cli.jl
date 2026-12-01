@testset "CLI subprocesses" begin
    root = normpath(joinpath(@__DIR__, ".."))
    cli = joinpath(root, "cli.jl")
    function invoke(args...; threads=2)
        out, err = IOBuffer(), IOBuffer()
        cmd = `$(Base.julia_cmd()) --project=$root -t $threads $cli $args`
        proc = run(pipeline(ignorestatus(cmd), stdout=out, stderr=err))
        return proc.exitcode, String(take!(out)), String(take!(err))
    end
    mktempdir() do dir
        taxonomy = joinpath(dir, "taxonomy.csv")
        backbone = joinpath(dir, "backbone.tre")
        tax_tree = joinpath(dir, "taxonomy.tre")
        config = joinpath(dir, "config.toml")
        write(taxonomy, "family,genus,species\nF1,G1,A\nF1,G1,B\nF1,G2,C\nF1,G2,D\nF2,G3,E\nF2,G3,F\nF2,G4,G\nF2,G4,H\n")
        write(backbone, "((A:1,B:1):1,(E:1,F:1):1);")
        write(config, "[[tact]]\nname = \"X\"\nmissing = 2\n[[tact.include]]\nmrca = [\"A\", \"B\"]\n")
        code, out, _ = invoke("--help")
        @test code == 0 && occursin("tact_add_config", out)
        code, out, _ = invoke("tact_add_taxa", "--version")
        @test code == 0 && occursin("tact.jl", out)
        for option in ("--cores", "--chunksize")
            code, _, err = invoke("tact_check_results", option, "1")
            @test code == 2 && occursin("unknown option", err)
        end
        code, _, err = invoke("tact_build_taxonomic_tree", taxonomy, "--output", tax_tree, "--schema", "nexml")
        @test code == 2 && occursin("NeXML", err)
        @test !isfile(tax_tree)
        code, _, _ = invoke("tact_build_taxonomic_tree", taxonomy, "--output", tax_tree)
        @test code == 0 && isfile(tax_tree)
        nexus = joinpath(dir, "taxonomy.nex")
        code, _, _ = invoke("tact_build_taxonomic_tree", taxonomy, "--output", nexus, "--schema", "nexus")
        @test code == 0 && startswith(read(nexus, String), "#NEXUS")
        prefix = joinpath(dir, "taxa")
        code, _, err = invoke("tact_add_taxa", "--taxonomy", taxonomy, "--backbone", backbone, "--output", prefix, "--seed", "42", "--replicates", "2")
        @test code == 0
        @test all(isfile(prefix * suffix) for suffix in (".newick.tre", ".nexus.tre", ".rates.csv", ".placements.csv", ".log.txt"))
        @test startswith(read(prefix * ".placements.csv", String), "replicate,")
        prefix1 = joinpath(dir, "taxa-one-thread")
        code, _, _ = invoke("tact_add_taxa", "--taxonomy", taxonomy, "--backbone", backbone, "--output", prefix1, "--seed", "42", "--replicates", "2"; threads=1)
        @test code == 0 && read(prefix * ".newick.tre") == read(prefix1 * ".newick.tre")
        code, out, _ = invoke("tact_check_results", prefix * ".newick.tre", "--backbone", backbone, "--taxonomy", tax_tree)
        @test code == 0 && startswith(out, "node,")
        cfgout = joinpath(dir, "configured")
        code, _, _ = invoke("tact_add_config", "--config", config, "--backbone", backbone, "--output", cfgout, "--seed", "42", "--replicates", "2")
        @test code == 0 && count_newick_trees(read(cfgout * ".newick.tre", String)) == 2
        @test isfile(cfgout * ".nexus.tre") && isfile(cfgout * ".log.txt")
    end
end
