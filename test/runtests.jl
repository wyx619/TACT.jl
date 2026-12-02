using Test
using Random
using LinearAlgebra
using NewickTree
using tact

include("cli.jl")

@testset "module" begin
    @test tact isa Module
    @test DisjointConstraintError <: TactError
    @test TaxonomyError <: TactError
    @test TactError <: Exception
end

@testset "io: parsing a dated backbone" begin
    t = parse_newick("((A:1.2,B:1.4)Carangidae:0.2,C:0.6);")
    @test t.nnodes == 5
    @test t.ntips == 3
    @test t.nedges == 4
    @test t.root == 1
    @test t.node_labels[2] == "Carangidae"
    @test t.tip_labels == ["A", "B", "C"]
    @test t.tree_height ≈ 1.6
    @test t.dist_from_root ≈ [0.0, 0.2, 1.4, 1.6, 0.6]
    @test t.age ≈ [1.6, 1.4, 0.0, 0.0, 0.0]
    @test t.preorder == Int32[1, 2, 3, 4, 5]
    @test t.postorder == Int32[3, 4, 2, 5, 1]
    @test t.postorder_internal == Int32[2, 1]
    @test tip_id(t, "a") == 3
    @test tip_id(t, "A") == 3
    @test tip_id(t, "missing") === nothing
end

# These are the three cases plain NewickTree.readnw cannot handle.
@testset "io: quoted labels, comments, support values" begin
    q = parse_newick("(A:1,'Gobius (Oxudercidae)':1);")
    @test q.tip_labels == ["A", "Gobius (Oxudercidae)"]
    @test write_newick(q) == "(A:1.0,'Gobius (Oxudercidae)':1.0);"

    c = parse_newick("[&R] ((A:1,B:1):1,C:2);")
    @test c.tip_labels == ["A", "B", "C"]

    s = parse_newick("((A,B)90:1,C:1);")
    @test s.node_labels[2] == ""
    l = parse_newick("((A,B)Carangidae:1,C:1);")
    @test l.node_labels[2] == "Carangidae"
end

@testset "io: topology-only taxonomy tree" begin
    x = parse_newick("((A,B)Family,(C,D,E)Genus)Root;")
    @test x.ntips == 5
    @test length(x.children[Int(x.root)]) == 2
    @test x.node_labels[2] == "Family"
    @test write_newick(x) == "((A,B)Family,(C,D,E)Genus)Root;"
end

@testset "io: serialize_tree from NewickTree.Node" begin
    nw = NewickTree.readnw("((A:1,B:1):1,C:2);")
    t = serialize_tree(nw)
    @test t.nnodes == 5
    @test t.ntips == 3
    @test t.tree_height ≈ 2.0
    @test write_newick(t) == "((A:1.0,B:1.0):1.0,C:2.0);"
end

@testset "io: multiple trees and NEXUS output" begin
    ts = parse_newick_many("(A,B);\n(C,D);\n")
    @test length(ts) == 2
    @test [t.ntips for t in ts] == [2, 2]

    t = parse_newick("((A:1,B:1):1,C:2);")
    nx = write_nexus(t)
    @test startswith(nx, "#NEXUS\n\nBEGIN TAXA;\n    DIMENSIONS NTAX=3;\n    TAXLABELS")
    @test occursin("        A\n        B\n        C\n    ;\nEND;", nx)
    @test occursin("BEGIN TREES;\n    TREE 1 = [&R] ((A:1.0,B:1.0):1.0,C:2.0);\nEND;\n", nx)
    @test !occursin("TRANSLATE", nx)
    @test occursin("TREE 1 = ", write_nexus(ts)) && occursin("TREE 2 = ", write_nexus(ts))
    for internal in (false, true), quoted in (false, true), annotated in (false, true)
        io = IOBuffer()
        write_newick(io, t; internal_labels=internal, quote_underscores=quoted, annotations=annotated)
        @test String(take!(io)) == write_newick(t; internal_labels=internal, quote_underscores=quoted, annotations=annotated)
    end
    io = IOBuffer()
    @test write_nexus(io, ts) === io
    @test String(take!(io)) == write_nexus(ts)
end

@testset "io: serialization escaping and deep trees" begin
    labels = ["", "alpha", "A B", "A_B", "O'Brien", "a,b", "(x)", "x[y]",
              "a:b", "a;b", "a\"b", "a\tb", "a\rb", "a\nb", "雪 蓮", "é"]
    for quoted in (false, true), s in labels
        pattern = quoted ? r"[()\[\]':;,_\"\t\r\n]" : r"[()\[\]':;,\"\t\r\n]"
        expected = occursin(pattern, s) ? "'" * replace(s, "'" => "''") * "'" : replace(s, " " => "_")
        @test tact._newick_label(s; quote_underscores=quoted) == expected
    end
    t = parse_newick("('A B':1,'O''Brien':1,'a,b':1,A_B:1);")
    t.node_creation_method[2] = "example"
    for quoted in (false, true), internal in (false, true), annotated in (false, true)
        expected = write_newick(t; quote_underscores=quoted, internal_labels=internal, annotations=annotated)
        io = IOBuffer()
        write_newick(io, t; quote_underscores=quoted, internal_labels=internal, annotations=annotated)
        @test String(take!(io)) == expected
    end
    @test occursin("[&creation_method=example]", write_nexus(t))
    io = IOBuffer(); write_nexus(io, t)
    @test String(take!(io)) == write_nexus(t)
    deep = parse_newick(repeat("(", 3000) * "A" * repeat(")", 3000) * ";")
    io = IOBuffer(); write_newick(io, deep)
    @test String(take!(io)) == write_newick(deep)
end

@testset "io: labels stay verbatim until cleaned" begin
    # parse_newick preserves the original spelling; read_newick normalises it.
    raw = parse_newick("(Gobius_niger:1,Gobius niger 2:1);")
    @test raw.tip_labels == ["Gobius_niger", "Gobius niger 2"]
    cleaned = read_newick("(Gobius_niger:1,Gobius niger 2:1);")
    @test cleaned.tip_labels == ["Gobius niger", "Gobius niger 2"]
    @test name_key("Gobius_niger") == "gobius niger"
    @test name_key("GOBIUS  niger") == "gobius niger"
    @test normalize_label("A__B") == "A B"
    @test written_name("A B") == "A_B"
end

@testset "io: Newick round-trip" begin
    t = parse_newick("((A:1.2,B:1.4)Carangidae:0.2,C:0.6);")
    s = write_newick(t)
    @test s == "((A:1.2,B:1.4)Carangidae:0.2,C:0.6);"
    t2 = parse_newick(s)
    @test t2.tip_labels == t.tip_labels
    @test t2.node_labels[2] == "Carangidae"
    @test t2.dist_from_root ≈ t.dist_from_root
end

@testset "io: ages on nearly ultrametric trees" begin
    t = parse_newick("((A:1,B:0.9999995)X:1,C:1.9999995);")
    original = write_newick(t)
    @test check_ultrametric(t) === t
    @test all(iszero, t.age[Int.(t.tip_ids)])
    x = only(i for i in t.postorder_internal if t.node_labels[Int(i)] == "X")
    @test t.age[Int(x)] == 1.0
    @test t.age[Int(t.root)] == 2.0
    @test get_ages(t, tip_id(t, "B"); include_root=true) == [0.0]
    @test write_newick(t) == original # no input branch lengths changed
    recompute_index!(t)
    @test write_newick(t) == original

    # A graft into the slightly short branch remains correctly dated after
    # repeated index rebuilding; untouched input edges are not rewritten.
    graft!(t, tip_id(t, "B"), 0.5, "D"; stem=true, rng=MersenneTwister(1))
    @test all(iszero, t.age[Int.(t.tip_ids)])
    @test t.age[Int(t.root)] ≈ 2.0
    @test t.node_edge_length[Int(tip_id(t, "A"))] == 1.0
    @test t.node_edge_length[Int(tip_id(t, "B"))] ≈ 0.5
    @test check_ultrametric(t) === t
    @test is_binary(t, t.root)
end

# CompactTree is meant to be edited in place: append a node, then refresh.
@testset "io: incremental graft and recompute_index!" begin
    g = parse_newick("((A:1,B:1):1,C:2);")
    newid = Int32(g.nnodes + 1)
    push!(g.parent_of_node, g.root)
    push!(g.children, Int32[])
    push!(g.is_tip, true)
    push!(g.node_labels, "D")
    push!(g.node_creation_method, "")
    push!(g.node_edge_length, 2.0)
    push!(g.children[Int(g.root)], newid)
    push!(g.parent_of_edge, g.root)
    push!(g.child_of_edge, newid)
    push!(g.edge_length, 2.0)
    push!(g.edge_locked, false)
    push!(g.edge_of_child, Int32(length(g.parent_of_edge)))
    g.nnodes += 1
    g.nedges += 1
    g.ntips += 1
    recompute_index!(g)

    @test g.ntips == 4
    @test tip_id(g, "D") == newid
    @test g.age[Int(newid)] ≈ 0.0
    @test g.tip_labels == ["A", "B", "C", "D"]
    @test write_newick(g) == "((A:1.0,B:1.0):1.0,C:2.0,D:2.0);"
    @test !g.edge_locked[Int(g.edge_of_child[Int(newid)])]
end

@testset "NEXUS namespace and creation annotations" begin
    tree = parse_newick("((B:1,A:1):1,C:2);")
    tree.taxon_order = ["C", "B", "A", "D"]
    graft!(tree, tip_id(tree, "A"), 0.5, "D"; stem=true,
           rng=MersenneTwister(1), creation_method="fill_new_taxa")
    nx = write_nexus(tree)
    @test occursin("        C\n        B\n        A\n        D\n", nx)
    @test count("[&creation_method=fill_new_taxa]", nx) == 2
    @test !occursin("creation_method", write_newick(tree))
    @test length(tree.node_creation_method) == tree.nnodes
end

@testset "io: incremental tip index after graft" begin
    tree = parse_newick("((A:1,B:1):1,C:2);")
    full = copy(tree.tipname_to_id)
    graft!(tree, tip_id(tree, "A"), 0.5, "D"; stem=true, rng=MersenneTwister(2),
           creation_method="fill_new_taxa")
    incremental = copy(tree.tipname_to_id)
    @test tip_id(tree, "D") !== nothing
    recompute_index!(tree)
    @test incremental == tree.tipname_to_id
    @test keys(full) ⊆ keys(incremental)
end

@testset "io: edge cases" begin

    @test parse_newick("(A);").ntips == 1
    @test_throws ArgumentError parse_newick("(A,B)")
    @test_throws ArgumentError parse_newick("((A,B);")
end

@testset "io: file read/write" begin
    mktempdir() do dir
        p = joinpath(dir, "single.nw")
        t = parse_newick("((A:1,B:1)X:1,C:2);")
        write_newick(p, t)
        r = read_tree(p)
        @test r.nnodes == 5
        @test r.tip_labels == ["A", "B", "C"]
        @test r.node_labels[2] == "X"

        p2 = joinpath(dir, "multi.nw")
        open(p2, "w") do io
            write(io, "(A,B);\n(C,D);\n")
        end
        @test length(read_trees(p2)) == 2
    end
end

@testset "names: helpers" begin
    @test clean_name("  A__B  ") == "A B"
    @test written_name("Panthera leo") == "Panthera_leo"
    @test spelling_clashes(["A B", "A_B", "C"]) == [["A B", "A_B"]]
    @test isempty(spelling_clashes(["A", "B"]))

    src = parse_newick("((Gobius_niger:1,B:1):1,C:2);")
    ref = parse_newick("((Gobius niger:1,B:1):1,C:2);")
    missing, respelled = adopt_names!(src, ref)
    @test isempty(missing)
    @test respelled["Gobius_niger"] == "Gobius niger"
    @test "Gobius niger" in src.tip_labels

    t = parse_newick("((A:1,B:1)X:1,C:2);")
    tc, nc = clean_tree_names!(t; keep=["X"])
    @test isempty(tc) && isempty(nc)
    t2 = parse_newick("(Gobius_niger:1,Gobius niger:1);")
    tc2, _ = clean_tree_names!(t2)
    @test length(tc2) == 1
end

@testset "taxonomy: CSV to Newick" begin
    mktempdir() do dir
        csv = joinpath(dir, "t.csv")
        open(csv, "w") do io
            write(io, "family,genus,species\n" *
                      "Felidae,Panthera,Panthera leo\n" *
                      "Felidae,Panthera,Panthera tigris\n" *
                      "Felidae,Felis,Felis catus\n")
        end
        tax = read_taxonomy(csv)
        @test tax.ranks == ["family", "genus"]
        nw = to_newick(tax)
        @test startswith(nw, "((")
        @test endswith(nw, "'__TAXONOMIC_ROOT__');")
        @test occursin("Panthera_leo", nw)
        @test occursin("Felis_catus", nw)

        tree = build_taxonomic_tree(csv)
        @test tree.ntips == 3
        @test "Felidae" in tree.node_labels
        @test "Panthera" in tree.node_labels
        # ROOT must survive the parse/clean cycle verbatim; the taxonomy tree
        # writer uses the stricter upstream quote() that also quotes underscores.
        @test write_newick(read_newick(nw); internal_labels=true,
                           quote_underscores=true) == nw
    end
end

@testset "taxonomy: errors and edge cases" begin
    @test tact._split_csv_line("") == [""]
    @test tact._split_csv_line(",A,,雪,") == ["", "A", "", "雪", ""]
    @test tact._split_csv_line("\"A,B\",\"C\"\"D\",") == ["A,B", "C\"D", ""]
    mktempdir() do dir
        function put(name, content)
            p = joinpath(dir, name)
            open(p, "w") do io
                write(io, content)
            end
            return p
        end

        @test_throws TaxonomyError read_taxonomy(put("empty.csv", ""))
        @test_throws TaxonomyError read_taxonomy(put("dup.csv", "family,family,species\nA,B,C\n"))
        @test_throws TaxonomyError read_taxonomy(put("cells.csv", "family,genus,species\nA,B\n"))
        @test_throws TaxonomyError read_taxonomy(put("spell.csv", "family,genus,species\nF,G,Some Species\nF,G,Some_Species\n"))
        @test_throws TaxonomyError read_taxonomy(put("dupsp.csv", "family,genus,species\nF1,G1,S\nF2,G2,S\n"))
        @test_throws TaxonomyError read_taxonomy(put("conflict.csv", "family,genus,species\nF1,G,S1\nF2,G,S2\n"))

        gap = put("gap.csv", "family,genus,species\nA,,C\n")
        @test_throws TaxonomyError read_taxonomy(gap)
        filled = read_taxonomy(gap; fill_empty=true)
        @test filled.filled == 1
        @test occursin("C_genus", to_newick(filled))
        @test any(occursin("Filled", n) for n in taxonomy_changes(filled))

        rename = put("rename.csv", "family,genus,subgenus,species\nCichlidae,Cichla,Cichla,Cichla temensis\n")
        rt = read_taxonomy(rename)
        @test !isempty(rt.renamed)
        @test occursin("Cichla_subgenus", to_newick(rt))
        @test !isempty(taxonomy_changes(rt))

        # Repeated spelling variants must preserve first occurrence and line
        # diagnostics when name keys are reused during CSV parsing.
        variants = put("variants.csv", "family,genus,species\n" *
                       "F,Genus A,Genus A one\nF,Genus_A,Genus A two\n")
        vt = read_taxonomy(variants)
        @test vt.respelled["Genus A"] == [("Genus A", 2), ("Genus_A", 3)]
        @test occursin("Genus_A", to_newick(vt))
        bad = put("variants-error.csv", "family,genus,species\n" *
                  "F,G,Some Species\nF,G,Some_Species\nF,G,Some_Species\n")
        err = try
            read_taxonomy(bad)
            nothing
        catch e
            e
        end
        @test err isa TaxonomyError
        @test err.problems == ["line 3: Some_Species is spelled Some Species on line 2; spell each species the same way on every line"]
    end
end

@testset "validation: Newick input" begin
    @test is_nexus("#NEXUS\nbegin trees;")
    @test !is_nexus("(A,B);")
    @test_throws ArgumentError read_newick("#NEXUS\nbegin trees; end;")
    @test_throws ArgumentError read_newick("")
    @test_throws ArgumentError read_newick("(A,B)")
    @test_throws ArgumentError read_newick("(Gobius_niger:1,Gobius niger:1);")
    @test read_newick("((A:1,B:1):1,C:2);").ntips == 3
end

@testset "validation: tree checks" begin
    binary = read_newick("((A:1,B:1):1,C:2);")
    @test check_binary(binary) === binary
    @test check_branch_lengths(binary) === binary
    @test check_ultrametric(binary) === binary

    @test_throws ArgumentError check_binary(read_newick("((A:1,B:1,C:1):1,D:2);"))
    @test_throws ArgumentError check_branch_lengths(read_newick("((A,B),C);"))
    @test_throws ArgumentError check_ultrametric(read_newick("((A:1,B:2):1,C:3);"))
end

@testset "validation: taxonomy tree and backbone" begin
    mktempdir() do dir
        csv = joinpath(dir, "t.csv")
        open(csv, "w") do io
            write(io, "family,genus,species\nFelidae,Panthera,Panthera leo\nFelidae,Panthera,Panthera tigris\n")
        end
        vt = validate_taxonomy_tree(csv)
        @test vt.ntips == 2
        @test length(unique(values(node_depths(vt)))) == 1

        nwk = joinpath(dir, "t.nwk")
        open(nwk, "w") do io
            write(io, to_newick(read_taxonomy(csv)))
        end
        @test validate_taxonomy_tree(nwk).ntips == 2
    end

    tax = read_newick("(((Panthera leo,Panthera tigris)Panthera)Felidae);")
    @test_throws ArgumentError validate_backbone(
        read_newick("((Panthera leo:1,Panthera tigris:1):1,Out:2);"), tax)
    result, _ = validate_backbone(
        read_newick("((Panthera leo:1,Panthera tigris:1):1,Out:2);"), tax;
        outgroups=["Out"])
    @test result.ntips == 3
end

@testset "rates: parameter conversions and probabilities" begin
    @test get_bd(0.5, 0.2) == (0.625, 0.125)
    @test get_ra(0.625, 0.125) == (0.5, 0.2)
    # Reference values from upstream tact/lib.py (identical at Float64).
    @test p0(1.0, 0.5, 0.2, 0.8) ≈ 0.26361885819636477
    @test p1(1.0, 0.5, 0.2, 0.8) ≈ 0.5021425046092219
    @test intp1(1.0, 0.5, 0.2) ≈ 0.7366543422781476
    @test lik_constant((0.5, 0.2), 0.8, [1.0, 2.0, 3.0]) ≈ 5.339511879310816
    # exp(-(l-m)t) underflow gives res == 0, clamped so log(p1) stays finite.
    @test p1(2000.0, 1.0, 0.5, 0.8) == floatmin(Float64)
    @test p1(1.0, 0.5, 0.5, 0.8) == floatmin(Float64)
end

@testset "rates: crown capture probability" begin
    @test crown_capture_probability(10, 5) ≈ 0.8148148148148149
    @test crown_capture_probability(1, 1) == 0.0
    @test crown_capture_probability(5, 5) == 1.0
    @test_throws ArgumentError crown_capture_probability(2, 5)
end

@testset "rates: BigFloat fallback" begin
    # l < m with a large t overflows Float64 exp() to Inf; the exact path must
    # still recover finite values.
    @test isfinite(p1(1000.0, 1.0, 100.0, 0.5))
    @test intp1(1000.0, 1.0, 100.0) ≈ 0.01
    @test isfinite(Float64(tact.p0_exact(1000.0, 1.0, 100.0, 0.5)))
end

@testset "rates: optimizers" begin
    ages = [1.0, 2.0, 3.0]
    b, d = optim_bd(ages, 0.8)
    @test isfinite(b) && b > 0
    @test isfinite(d) && d >= 0
    @test isapprox(b, 0.26470613; rtol=1e-4)
    y, zero = optim_yule(ages, 0.8)
    @test zero == 0.0
    # scipy Bounded with xatol=1e-12 converges to this value; Julia Brent is exact.
    @test isapprox(y, 0.26470613233229306; rtol=1e-8)
    x = two_step_optim(v -> (v[1] - 0.5)^2 + (v[2] - 0.3)^2,
                       [0.1, 0.1], [0.0, 0.0], [1.0, 1.0])
    @test isapprox(x[1], 0.5; atol=1e-3)
    @test isapprox(x[2], 0.3; atol=1e-3)
    # Carangaria near-critical clades: the near-critical searches improve on
    # the original linear-parameter solution's likelihood.
    for (ages, rho, max_nll) in (
        ([10.923809, 9.877229, 0.021792], 1.0, 7.45922),
        ([3.62907, 0.455323, 0.277564], 0.8, 4.12134),
        ([39.574461, 13.76961, 7.008358, 5.592804, 3.364828,
          2.89863, 1.999742, 1.518682, 0.698797, 0.354874], 11/12, 28.25941),
    )
        rates = optim_bd(ages, rho)
        @test lik_constant(rates, rho, ages) < max_nll
    end
end

@testset "rates: new branching times" begin
    ages = [1.0, 2.0, 3.0]
    t1 = get_new_times(MersenneTwister(42), ages, 0.5, 0.2, 20)
    @test length(t1) == 20
    @test issorted(t1; rev=true)
    @test all(isfinite, t1)
    @test all(0 <= x <= 3 for x in t1)
    sorted_ages = sort(ages; rev=true)
    sorted_before = copy(sorted_ages)
    rng_sorted, rng_unsorted = MersenneTwister(42), MersenneTwister(42)
    @test get_new_times(rng_sorted, sorted_ages, 0.5, 0.2, 20) ==
          get_new_times(rng_unsorted, ages, 0.5, 0.2, 20)
    @test sorted_ages == sorted_before
    @test rand(rng_sorted) == rand(rng_unsorted)

    # Reused buffers (stale contents, varying lengths) match fresh calls,
    # including the RNG state afterwards.
    buf = tact._TimesBuffers(fill(9.0, 50), fill(9.0, 50), fill(9.0, 50))
    for (m, told, tyoung) in ((20, nothing, nothing), (3, 3.5, 0.5), (1, nothing, 1.0))
        ra, rb = MersenneTwister(m), MersenneTwister(m)
        @test get_new_times(ra, ages, 0.5, 0.2, m; told=told, tyoung=tyoung) ==
              tact._get_new_times!(buf, rb, ages, 0.5, 0.2, m, told, tyoung)
        @test rand(ra) == rand(rb)
    end

    # Compare near-critical integration and inverse sampling with BigFloat.
    b, d, t = 0.688972355, 0.688972354, 3.62907
    exact_int = Float64(tact.intp1_exact(t, b, d))
    @test isapprox(intp1(t, b, d), exact_int; rtol=1e-14)
    u = rand(MersenneTwister(42))
    B, D, T, U = BigFloat(b), BigFloat(d), BigFloat(t), BigFloat(u)
    delta = (1 - exp(-(B - D) * T)) / (B - D * exp(-(B - D) * T))
    expected = Float64(log((1 - U * delta * B) / (1 - U * delta * D)) / (D - B))
    sampled = only(get_new_times(MersenneTwister(42), Float64[], b, d, 1; told=t))
    @test isapprox(sampled, expected; rtol=1e-12, atol=1e-12)
    ages_critical = [3.62907, 0.455323, 0.277564]
    rho = 0.8
    rb = BigFloat(rho)
    nll_big = -2 * log(tact.p1_exact(ages_critical[1], b, d, rb) /
                       (1 - tact.p0_exact(ages_critical[1], b, d, rb)))
    for ti in ages_critical[2:end]
        nll_big -= log(B * tact.p1_exact(ti, b, d, rb))
    end
    @test isapprox(tact._stable_bd_nll(b, b-d, rho, ages_critical),
                   Float64(nll_big); atol=1e-12)
    t2 = get_new_times(MersenneTwister(42), ages, 0.5, 0.2, 20)
    @test t1 == t2
    t3 = get_new_times(MersenneTwister(7), ages, 0.5, 0.2, 20)
    @test t1 != t3
    @test_throws ArgumentError begin
        get_new_times(MersenneTwister(1), ages, 0.5, 0.2, 1; told=2.0)
    end
end

using IntervalSets

"""Check the CompactTree array invariants after an in-place edit."""
function assert_consistent(t)
    @test length(t.parent_of_node) == t.nnodes
    @test length(t.children) == t.nnodes
    @test length(t.edge_of_child) == t.nnodes
    @test length(t.parent_of_edge) == t.nedges
    @test length(t.child_of_edge) == t.nedges
    @test length(t.edge_locked) == t.nedges
    for e in 1:t.nedges
        c = t.child_of_edge[e]
        @test t.edge_of_child[Int(c)] == e
        @test c in t.children[Int(t.parent_of_edge[e])]
    end
end

@testset "tree: traversal and MRCA" begin
    t = read_newick("((A:1,B:1):1,C:2);")
    @test sort(collect(get_tip_labels(t, t.root))) == ["A", "B", "C"]
    @test length(get_leaf_ids(t, t.root)) == 3
    @test length(descendant_nodes(t, Int32(2))) == 2
    @test mrca(t, [tip_id(t, "A"), tip_id(t, "B")]) == 2
    @test mrca(t, [tip_id(t, "A"), tip_id(t, "C")]) == 1
    @test is_monophyletic(t, Int32(2), ["A", "B"])
    @test !is_monophyletic(t, Int32(2), ["A"])
    @test get_monophyletic_node(t, ["A", "B"]) == 2
    @test get_monophyletic_node(t, ["A", "C"]) === nothing
    @test get_monophyletic_node(t, ["A", "missing"]) === nothing
end

@testset "tree: ages and binary checks" begin
    t = read_newick("((A:1,B:1):1,C:2);")
    # Upstream get_ages includes the seed node's own (crown) age.
    @test get_ages(t, t.root) ≈ [2.0, 1.0]
    @test get_ages(t, t.root; include_root=true) ≈ [2.0, 2.0, 1.0]
    @test get_ages(t, Int32(2)) ≈ [1.0]
    @test is_binary(t, t.root)
    @test isempty(get_short_branches(t, t.root))
    @test !is_binary(read_newick("((A:1,B:1,C:1):1,D:2);"),
                     read_newick("((A:1,B:1,C:1):1,D:2);").root)
end

@testset "tree: lock and age intervals" begin
    t = read_newick("((A:1,B:1):1,C:2);")
    iv = get_age_intervals(t, t.root)
    @test leftendpoint(iv) ≈ 0.0
    @test rightendpoint(iv) ≈ 2.0
    @test get_min_age(t, t.root) ≈ 0.0
    @test !is_fully_locked(t, Int32(2))
    lock_clade!(t, Int32(2))
    @test is_fully_locked(t, Int32(2))
    @test get_age_intervals(t, Int32(2)) === nothing
    unlock_clade!(t, Int32(2))
    @test !is_fully_locked(t, Int32(2))

    # Internal buffered variants agree with the public functions.
    t = read_newick("(((A:1,B:1):1,C:2):1,(D:0.5,E:0.5):2.5);")
    stack, ages, sc = Int32[7, 7], [9.0], Float64[]
    ranges, rsc = [(9.0, 9.0)], Tuple{Float64, Float64}[]
    for node in Int32.(1:t.nnodes)
        @test tact._count_leaves(t, node, stack) == length(get_leaf_ids(t, node))
        @test tact._get_ages!(ages, stack, t, node; scratch=sc) == get_ages(t, node)
        @test tact._ages_and_leaf_count!(ages, stack, t, node; scratch=sc) == length(get_leaf_ids(t, node))
        @test ages == get_ages(t, node)
        @test tact._get_min_age!(ranges, stack, t, node; scratch=rsc) == get_min_age(t, node)
    end
end

@testset "tree: graft invariants" begin
    t = read_newick("((A:1,B:1):1,C:2);")
    crown = graft!(t, Int32(1), 1.5, "D"; rng=MersenneTwister(42))
    @test crown == 1
    @test t.nnodes == 7 && t.ntips == 4 && t.nedges == 6
    assert_consistent(t)
    @test is_binary(t, t.root)
    @test check_ultrametric(t) === t
    @test "D" in t.tip_labels
    @test isapprox(t.age[t.nnodes - 1], 1.5)
    @test isapprox(t.age[t.nnodes], 0.0)

    t3 = read_newick("((A:1,B:1):1,C:2);")
    graft!(t3, Int32(2), 1.5, "D"; stem=true, rng=MersenneTwister(3))
    assert_consistent(t3)
    @test is_binary(t3, t3.root)
    @test check_ultrametric(t3) === t3
end

@testset "tree: fill_new_taxa" begin
    t = read_newick("((A:1,B:1):1,C:2);")
    fill_new_taxa!(t, Int32(1), ["X", "Y", "Z"], [1.8, 1.2, 0.6]; rng=MersenneTwister(7))
    @test t.ntips == 6
    @test sort(t.tip_labels) == ["A", "B", "C", "X", "Y", "Z"]
    assert_consistent(t)
    @test is_binary(t, t.root)
    @test check_ultrametric(t) === t
    @test_throws ArgumentError fill_new_taxa!(t, Int32(1), ["P"], [1.0, 2.0])

    # Compare reusable, initially nonempty buffers against fresh buffers on
    # each graft; both candidate ordering and subsequent RNG state must match.
    a = read_newick("((A:1,B:1):1,C:2);")
    b = deepcopy(a)
    ra, rb = MersenneTwister(73), MersenneTwister(73)
    eligible, stack = Int32[999], Int32[999]
    for (name, age) in zip(("X", "Y", "Z"), (1.8, 1.2, 0.6))
        graft!(a, a.root, age, name; rng=ra, creation_method="fill_new_taxa")
        tact._graft!(b, b.root, age, name, eligible, stack; rng=rb, creation_method="fill_new_taxa")
        @test write_newick(a; annotations=true) == write_newick(b; annotations=true)
    end
    @test rand(ra) == rand(rb)
    assert_consistent(b)
end

@testset "tree: indexed graft candidates" begin
    # In the first tree, the negative edge leads from a node of age 1 to a
    # node of age 3, so pruning by the age of the visited node would fail.
    for (newick, recipient, ages, stem) in (
            ("(((A:3,B:3):-2,C:1):2,D:3);", Int32(1), (2.0, 1.25, 1.25), false),
            ("((A:1,B:1):1,C:2);", Int32(2), (1.6, 1.6, 0.75), true))
        a = read_newick(newick)
        stem && lock_clade!(a, recipient)
        b = deepcopy(a)
        ra, rb = MersenneTwister(42), MersenneTwister(42)
        upper = Vector{Float64}(undef, b.nnodes + 2length(ages))
        ref, eligible, stack = Int32[], Int32[], Int32[]
        tact._build_graft_upper!(upper, b, recipient, stack)
        ca = cb = recipient
        for (i, age) in enumerate(ages)
            ca = tact._graft!(a, ca, age, "new$i", ref, stack; stem, rng=ra)
            cb = tact._graft!(b, cb, age, "new$i", eligible, stack; stem, rng=rb, upper)
            @test eligible == ref
            @test ca == cb && ra == rb
            @test write_newick(a) == write_newick(b)
            if i == 1
                if stem
                    @test cb != recipient
                else
                    @test b.edge_of_child[tip_id(b, "A")] in eligible
                end
            end
        end
        @test_throws ArgumentError tact._graft!(b, cb, 99.0, "invalid", eligible, stack;
                                               stem, rng=rb, upper)
        @test ra == rb && write_newick(a) == write_newick(b)
    end

    # Exercise the actual entry point with a batch large enough to build bounds.
    a = read_newick("((A:1,B:1):1,C:2);")
    b = deepcopy(a)
    ra, rb = MersenneTwister(73), MersenneTwister(73)
    species = sort!(["new$i" for i in 1:20])
    ages = range(1.9, 0.1; length=length(species))
    for (name, age) in zip(species, ages)
        graft!(a, a.root, age, name; rng=ra, creation_method="fill_new_taxa")
    end
    fill_new_taxa!(b, b.root, species, ages; rng=rb)
    @test write_newick(a; annotations=true) == write_newick(b; annotations=true)
    @test ra == rb
end

# ---------------------------------------------------------------------------
# Stage 3: placement
# ---------------------------------------------------------------------------

const SMALL_TAXONOMY =
    "((((A,B)Genus1,(C,D)Genus2)Family1,((E,F)Genus3,(G,H)Genus4)Family2)'__TAXONOMIC_ROOT__');"
const SMALL_BACKBONE = "((A:1,B:1):1,(E:1,F:1):1);"

@testset "placement: rate estimates" begin
    tax = read_newick(SMALL_TAXONOMY)
    bb = read_newick(SMALL_BACKBONE)
    rates = run_precalcs(tax, bb)
    @test length(rates) == 7
    @test rates.order[1] == ROOT
    @test haskey(rates, "Genus2") && haskey(rates, "Genus4")
    @test rates["Genus1"].ccp == 1.0
    @test rates["Genus1"].source == "from Family1 (cherry)"
    @test rates["Genus2"].ccp == 0.0
    @test rates["Genus2"].source == "from Family1 (unsampled)"
    @test rates["Family1"].ccp ≈ 1 - 4 / 9
    @test occursin("crown capture probability", rates["Family1"].source)
    @test rates["Family1"].birth ≈ rates[ROOT].birth
    @test all(isfinite(rates[k].birth) for k in rates.order)

    # Yule branch forces a zero death rate.
    ry = run_precalcs(tax, bb; yule=true)
    @test ry["Family1"].death == 0.0
end

@testset "placement: get_new_branching_times" begin
    tax = read_newick(SMALL_TAXONOMY)
    bb = read_newick(SMALL_BACKBONE)
    rates = run_precalcs(tax, bb)
    taxon_node = Int32(3)                       # Family1
    node = get_monophyletic_node(bb, Set(["A", "B"]))
    @test node == 2
    times = get_new_branching_times(MersenneTwister(1), rates, bb, node, tax,
                                    taxon_node; num_new_times=3)
    @test length(times) == 3
    @test all(isfinite, times)
    @test issorted(times; rev=true)
    # ccp < min_ccp raises the upper bound to the parent's age.
    @test rates["Family1"].ccp < 0.8
    @test maximum(times) <= bb.age[Int(bb.parent_of_node[Int(node)])] + 1e-9
end

@testset "placement: graft_clade!" begin
    g = read_newick(SMALL_BACKBONE)
    node = get_monophyletic_node(g, Set(["A", "B"]))
    crown = graft_clade!(g, node, [1.8, 0.9], ["X", "Y"];
                         stem=true, rng=MersenneTwister(1))
    @test g.ntips == 6
    @test sort(g.tip_labels) == ["A", "B", "E", "F", "X", "Y"]
    @test is_binary(g, g.root)
    @test check_ultrametric(g) === g
    @test g.age[Int(crown)] ≈ 1.8
    @test g.age[Int(tip_id(g, "X"))] == 0.0
    @test g.age[Int(tip_id(g, "Y"))] == 0.0
    assert_consistent(g)
    @test count(g.edge_locked) >= 1          # crown subtree edges are locked

    # An age above the clade's crown is only placeable with stem=true.
    @test_throws ArgumentError graft_clade!(read_newick(SMALL_BACKBONE),
        Int32(2), [1.8, 0.9], ["X", "Y"]; stem=false, rng=MersenneTwister(1))
    @test_throws ArgumentError graft_clade!(read_newick(SMALL_BACKBONE),
        Int32(2), [1.5], ["X", "Y"]; stem=true, rng=MersenneTwister(1))
end

@testset "placement: add_missing_taxa / make_replicate" begin
    tax = read_newick(SMALL_TAXONOMY)
    bb = read_newick(SMALL_BACKBONE)
    rates = run_precalcs(tax, bb)
    tree, report = make_replicate(bb, tax, rates, 0.8, 42)

    @test tree.ntips == 8
    @test sort(tree.tip_labels) == sort(tax.tip_labels)
    @test is_binary(tree, tree.root)
    @test check_ultrametric(tree) === tree
    assert_consistent(tree)
    @test report.added == 4
    @test length(report.rows) == 4
    @test occursin("Added 4 species", report_summary(report))
    # The backbone is never modified.
    @test bb.ntips == 4 && sort(bb.tip_labels) == ["A", "B", "E", "F"]

    # Deterministic in the seed.
    t2, _ = make_replicate(bb, tax, rates, 0.8, 42)
    t3, _ = make_replicate(bb, tax, rates, 0.8, 7)
    @test write_newick(tree; internal_labels=false) == write_newick(t2; internal_labels=false)
    @test write_newick(tree; internal_labels=false) != write_newick(t3; internal_labels=false)

    # The shared taxonomy index matches direct queries.
    index = tact._TaxonomyIndex(tax)
    for node in Int32.(1:tax.nnodes)
        (tax.is_tip[node] || isempty(tax.node_labels[node])) && continue
        @test index.species[node] == get_tip_labels(tax, node)
        labels = Set(tax.node_labels[Int(d)] for d in descendant_nodes(tax, node)
                     if !tax.is_tip[Int(d)] && !isempty(tax.node_labels[Int(d)]))
        @test index.descendant_labels[node] == sort(collect(labels))
    end

    # Reports copied from a shared template equal fresh ones and share no
    # mutable collections.
    template = PlacementReport(tax, bb.tip_labels)
    copy1 = tact._empty_copy(template)
    for f in fieldnames(PlacementReport)
        @test getfield(copy1, f) == getfield(template, f)
    end
    @test copy1.expected !== template.expected && copy1.parents !== template.parents
    @test copy1.backbone_tips !== template.backbone_tips
end

@testset "placement: report and CSV" begin
    tax = read_newick(SMALL_TAXONOMY)
    bb = read_newick(SMALL_BACKBONE)
    rates = run_precalcs(tax, bb)
    r = PlacementReport(tax, bb.tip_labels)
    @test r.expected["C"] == "Family1"
    @test r.parents["Family1"] == ROOT
    @test r.parents[ROOT] === nothing

    intruders = taxon_not_monophyletic!(r, "Genus2", ["A", "B", "X"], ["C", "D"])
    @test intruders == ["A", "B"]
    @test r.not_monophyletic["Genus2"] == ["A", "B"]

    placed!(r, ["C", "D"], "Family1"; new_clade="Genus2")
    @test r.added == 2
    @test r.rows[1][1] == "C"
    @test r.rows[1][2] == "Family1"
    @test r.rows[1][5] == "Genus2"
    @test r.rows[1][4] == 0

    mktempdir() do d
        rp = joinpath(d, "rates.csv")
        pp = joinpath(d, "placements.csv")
        write_rates(rp, rates)
        write_placements(pp, r)
        rl = readlines(rp)
        @test rl[1] == "taxon,birth,death,ccp,source"
        @test length(rl) == length(rates) + 1
        @test startswith(rl[2], "__TAXONOMIC_ROOT__,")
        pl = readlines(pp)
        @test pl[1] == join(tact.PLACEMENT_FIELDS, ",")
        @test length(pl) == 3
    end
end

# ---------------------------------------------------------------------------
# Stage 4: full report, check, config
# ---------------------------------------------------------------------------

# Upstream tests/test_report.py fixture: G1 is broken up by G2 d, G4 unsampled.
const REPORT_TAXONOMY =
    "(((G1_a,G1_b,G1_c)G1,(G2_d,G2_e)G2)F1,((G3_f,G3_g)G3,(G4_h,G4_i)G4)F2)O;"
const REPORT_BACKBONE = "(((G1_a:3,G2_d:3):2,G1_b:5):5,(G3_f:4,G3_g:4):6);"

@testset "report: fmt_species_list" begin
    @test fmt_species_list(["a"]) == "a"
    @test fmt_species_list(["a", "b"]) == "a and b"
    @test fmt_species_list(["a", "b", "c"]) == "a, b and 1 other"
    @test fmt_species_list(["a", "b", "c", "d"]) == "a, b and 2 others"
    @test fmt_species_list(String[]) == ""
end

@testset "report: full summary matches upstream" begin
    tax = read_newick(REPORT_TAXONOMY)
    bb = read_newick(REPORT_BACKBONE)
    rates = run_precalcs(tax, bb)
    _, rep = make_replicate(bb, tax, rates, 0.8, 3)

    @test rep.added == 4
    rows = Dict(r[1] => r for r in rep.rows)
    @test Set(keys(rows)) == Set(["G1_c", "G2_e", "G4_h", "G4_i"])
    @test rows["G1_c"][2] == "G1" && rows["G1_c"][3] == "F1"
    @test rows["G1_c"][4] == 1 && rows["G1_c"][6] == "G1"
    @test rows["G1_c"][7] == 1 && rows["G1_c"][8] == "G2_d"
    @test rows["G2_e"][2] == rows["G2_e"][3] == "G2"
    @test rows["G2_e"][6] == ""
    for s in ("G4_h", "G4_i")
        @test rows[s][2] == rows[s][3] == "F2"
        @test rows[s][5] == "G4" && rows[s][4] == 0
    end

    lines = split(report_summary(rep), '\n')
    @test lines[1] ==
          "Added 4 species; 1 (25%) were placed in a higher taxon because the lowest " *
          "taxon with species in the backbone is not monophyletic there."
    @test lines[2] == "Most affected:"
    @test lines[3] == "  G1: 1 species placed in F1 (1 rank up; broken up by G2 d)"
    @test lines[end] == "Placement of each added species: None"
end

@testset "report: summary edge cases" begin
    tax = read_newick("((A_a,A_b)A,(B_c)B)F;")
    bb_tips = ["A a", "B c"]

    r1 = PlacementReport(tax, bb_tips)
    placed!(r1, ["A b"], "A")
    @test split(report_summary(r1), '\n')[1] ==
          "Added 1 species, all to the lowest taxon with species in the backbone."

    r2 = PlacementReport(tax, bb_tips)
    @test split(report_summary(r2), '\n')[1] == "No species were added."

    # Unlabelled ranks are not counted; intruders are restricted to backbone tips.
    r3 = PlacementReport(read_newick("((((A_a,A_b)A,(B_c)B))F)O;"), ["A a", "B c"])
    intr = taxon_not_monophyletic!(r3, "A", ["A a", "B c", "B e"], ["A a", "A b"])
    @test intr == ["B c"]                       # B_e was not in the backbone
    placed!(r3, ["A b"], "F")
    @test r3.rows[1][4] == 1 && r3.rows[1][6] == "A"

    @test_throws ArgumentError placed!(
        PlacementReport(read_newick("((A_a,A_b)A,(B_c)B)F;"), ["A a", "B c"]),
        ["A b"], "B")
end

@testset "report: most-affected truncation and replicate aggregation" begin
    n = MAX_SUMMARY_TAXA + 2
    genera = join(["(G$(i)_a,G$(i)_b)G$(i)" for i in 0:(n - 1)], ",")
    tax = read_newick("($genera)F;")
    tips = Set(["G$(i) a" for i in 0:(n - 1)])
    r = PlacementReport(tax, tips)
    for i in 0:(n - 1)
        taxon_not_monophyletic!(r, "G$(i)", tips, ["G$(i) a", "G$(i) b"])
        placed!(r, ["G$(i) b"], "F")
    end
    lines = split(report_summary(r), '\n')
    @test startswith(lines[1], "Added $n species; $n (100%) were placed")
    @test count(l -> startswith(l, "  G"), lines) == MAX_SUMMARY_TAXA
    @test "  and 2 more taxa" in lines

    # Aggregate two replicates: rows gain a replicate column, counts average.
    agg = PlacementReport(tax, tips; replicates=true)
    add_replicate!(agg, 1, Placements(r))
    add_replicate!(agg, 2, Placements(r))
    direct = PlacementReport(tax, tips; replicates=true)
    add_replicate!(direct, 1, r)
    @test direct.rows == agg.rows[1:n]
    # A caller can place mutable values in the public Any-typed rows. The
    # direct overload must preserve the old deep-copy behaviour for those.
    custom = deepcopy(r)
    custom.rows[1][1] = ["mutable"]
    custom_agg = PlacementReport(tax, tips; replicates=true)
    add_replicate!(custom_agg, 1, custom)
    push!(custom.rows[1][1], "changed")
    @test custom_agg.rows[1][2] == ["mutable"]
    @test agg.trees == 2 && agg.added == 2r.added
    @test length(agg.rows[1]) == length(PLACEMENT_FIELDS) + 1
    @test agg.rows[1][1] == 1
    mktempdir() do d
        p = joinpath(d, "reps.csv")
        write_placements(p, agg)
        out = readlines(p)
        @test out[1] == "replicate," * join(PLACEMENT_FIELDS, ",")
        @test length(out) == 2n + 1
    end
    @test occursin("species to each of 2 trees", report_summary(agg))
end

@testset "check: 11-column CSV and warnings" begin
    tax = read_newick(REPORT_TAXONOMY)
    bb = read_newick(REPORT_BACKBONE)
    rates = run_precalcs(tax, bb)
    sim, _ = make_replicate(bb, tax, rates, 0.8, 11)
    rows = check_results(sim, bb, tax)
    @test length(rows) == 6                    # labelled internal ranks, seed excluded
    @test all(length(r) == 11 for r in rows)
    @test length(CHECK_FIELDS) == 11
    @test all(isempty(r[11]) for r in rows)    # no warnings on a valid run

    mktempdir() do d
        p = joinpath(d, "check.csv")
        check_results(sim, bb, tax; output=p)
        out = readlines(p)
        @test out[1] == join(CHECK_FIELDS, ",")
        @test length(out) == length(rows) + 1
        @test occursin("True", out[2]) || occursin("False", out[2])
    end
end

@testset "check: count_newick_trees ignores quotes and comments" begin
    @test count_newick_trees("(A,B);") == 1
    @test count_newick_trees("(A,B);\n(C,D);\n") == 2
    @test count_newick_trees("('A;B':1,'C''D':1);") == 1
    @test count_newick_trees("[&R] (A,B); [comment;] (C,D);") == 2
end

@testset "check: path wrapper reads first simulated tree" begin
    mktempdir() do d
        tp = joinpath(d, "tax.tre"); write(tp, REPORT_TAXONOMY)
        bp = joinpath(d, "bb.tre"); write(bp, REPORT_BACKBONE)
        tax = read_newick(REPORT_TAXONOMY); bb = read_newick(REPORT_BACKBONE)
        rates = run_precalcs(tax, bb)
        sim, _ = make_replicate(bb, tax, rates, 0.8, 5)
        sp = joinpath(d, "sim.tre")
        write(sp, write_newick(sim; internal_labels=false) * "\n" *
                  write_newick(sim; internal_labels=false) * "\n")
        @test count_newick_trees(String(read(sp))) == 2
        rows = check_results(sp, bp, tp)
        @test length(rows) == 6
    end
end

@testset "config: parsing and validation" begin
    cfg = Dict{String, Any}("tact" => Any[
        Dict{String, Any}("name" => "AB", "missing" => 3,
                          "include" => Any[Dict{String, Any}("mrca" => ["A_a", "A_b"])]),
        Dict{String, Any}("name" => "CD", "missing" => 5,
                          "include" => Any[Dict{String, Any}("mrca" => ["C_a", "C_b"])],
                          "exclude" => Any[Dict{String, Any}("mrca" => ["D_a"], "stem" => true)],
                          "preserve_generic_monophyly" => true),
    ])
    items = parse_config(cfg)
    @test length(items) == 2
    @test items[1].name == "AB" && items[1].missing == 3
    @test items[1].include[1].mrca == ["A a", "A b"]
    @test items[2].exclude[1].mrca == ["D a"] && items[2].exclude[1].stem
    @test items[2].preserve_generic_monophyly
    @test occursin("include=1", sprint(show, items[1]))

    @test_throws ArgumentError TactItem("X", 2, Any[], Any[])
    @test_throws ArgumentError TactItem(
        "X", 2, Any[TactConstraint(["A"])], Any[])   # singleton needs stem=true
    @test_nowarn TactItem("X", 2, Any[TactConstraint(["A"], true)], Any[])
    @test_throws ArgumentError TactItem(Dict("name" => "X", "missing" => 2,
        "include" => [Dict("mrca" => ["A", "B"])], "preserve_generic_monophly" => true))
    @test_throws ArgumentError TactItem(Dict("name" => "X", "missing" => 2,
        "include" => [Dict("mrca" => ["A"], "stemm" => true)]))
    @test_throws ArgumentError TactItem(Dict("name" => "X", "missing" => 2,
        "include" => [Dict("mrca" => ["A", "B"])],
        "exclude" => [Dict("mrca" => ["A"], "stemm" => true)]))

    mktempdir() do d
        p = joinpath(d, "conf.toml")
        write(p, """
        [[tact]]
        name = "A"
        missing = 4
        [[tact.include]]
        mrca = ["A", "B"]
        """)
        @test length(read_config(p)) == 1
    end
end

@testset "config: constraint boundaries" begin
    backbone = read_newick("(((A_a:1,A_b:1):1,(B_a:1,B_b:1):1):2,(C_a:2,C_b:2):2);")
    @test_throws ArgumentError ensure_mrca(backbone, ["A_a", "missing"])
    @test_throws ArgumentError ensure_mrca(backbone, String[])
    inner = ensure_mrca(backbone, ["A_a", "A_b"])
    @test_throws ArgumentError ensure_mrca(backbone, ["C_a"]; start_node=inner)
    item = TactItem("added", 3,
        [TactConstraint(["A_a", "A_b", "B_a", "B_b"])],
        [TactConstraint(["B_a", "B_b"])]; preserve_generic_monophyly=true)
    tree = only(run_config(backbone, [item]; replicates=1, seed=42, cores=1))
    @test tree.ntips == backbone.ntips + 3
    @test is_binary(tree, tree.root)
    @test check_ultrametric(tree) === tree
    @test Set(get_tip_labels(tree, ensure_mrca(tree, ["B_a", "B_b"]))) == Set(["B a", "B b"])
end

@testset "config: lone singleton placement" begin
    backbone = read_newick("((A:1,B:1):1,C:2);")
    item = TactItem("A", 10, Any[TactConstraint(["A"], true)], Any[])
    trees = @test_logs (:warn, r"Singleton clade has no branching times") run_config(backbone, [item]; replicates=1, seed=5)
    tree = trees[1]
    newtips = [t for t in tree.tip_labels if occursin("tact", t)]
    @test length(newtips) == 10
    @test sort(newtips) == sort(["A tact $i" for i in 0:9])
    @test tree.ntips == 13
    @test is_binary(tree, tree.root)
    @test check_ultrametric(tree) === tree
    ids = Int32[tip_id(tree, "A"); [tip_id(tree, t) for t in newtips]]
    @test Set(get_tip_labels(tree, mrca(tree, ids))) == Set(["A"; newtips])
    @test backbone.ntips == 3                  # input untouched

    # Deterministic in the seed.
    t2 = (@test_logs (:warn, r"Singleton clade has no branching times") run_config(backbone, [item]; replicates=1, seed=5))[1]
    @test write_newick(tree) == write_newick(t2)
end

@testset "config: multi-item replicates and forest output" begin
    backbone = read_newick("(((A:1,B:1):1,(C:1,D:1):1):2,(E:2,F:2):2);")
    items = [
        TactItem("AB", 3, Any[TactConstraint(["A", "B"])], Any[]),
        TactItem("EF", 2, Any[TactConstraint(["E", "F"])], Any[]),
    ]
    trees = run_config(backbone, items; replicates=3, seed=17)
    @test length(trees) == 3
    @test all(t -> t.ntips == 11, trees)
    @test all(t -> is_binary(t, t.root), trees)
    @test all(t -> check_ultrametric(t) === t, trees)
    @test length(run_config(backbone, items; seed=17, cores=1)) == 10
    mktempdir() do d
        p = joinpath(d, "forest.tre")
        write_forest(p, trees)
        @test length(readlines(p)) == 3
        @test count_newick_trees(String(read(p))) == 3
    end
end

# ---------------------------------------------------------------------------
# Stage 5: seed derivation and multi-replicate threading
# ---------------------------------------------------------------------------

@testset "stage 5: replicate_seed" begin
    @test replicate_seed(42, 0) == replicate_seed(42, 0)
    @test replicate_seed(42, 0) isa UInt32
    seeds = [replicate_seed(42, i) for i in 0:99]
    @test length(unique(seeds)) == 100
    @test replicate_seed(43, 0) != replicate_seed(42, 0)
    @test replicate_seed(42, 5) != replicate_seed(43, 5)
end

@testset "stage 5: two_step_optim determinism" begin
    f(x) = (x[1] - 0.5)^2 + (x[2] - 0.3)^2
    a = two_step_optim(f, [0.1, 0.1], [0.0, 0.0], [1.0, 1.0])
    b = two_step_optim(f, [0.1, 0.1], [0.0, 0.0], [1.0, 1.0])
    @test a == b
    @test isapprox(a[1], 0.5; atol=1e-3) && isapprox(a[2], 0.3; atol=1e-3)

    # Force the fallback: the objective explodes on the primary start point.
    g(x) = (x[1] == 0.1 && x[2] == 0.1) ? error("boom") : f(x)
    c1 = two_step_optim(g, [0.1, 0.1], [0.0, 0.0], [1.0, 1.0])
    c2 = two_step_optim(g, [0.1, 0.1], [0.0, 0.0], [1.0, 1.0])
    @test c1 == c2
    @test isapprox(c1[1], 0.5; atol=1e-3) && isapprox(c1[2], 0.3; atol=1e-3)

    # Boundary starts and clipped fallback starts must remain strictly inside
    # the original box, without triggering Optim's boundary warning.
    for x0 in ([0.0, 0.3], [1.0, 0.3], [-1.0, 0.3], [2.0, 0.3])
        result = @test_logs min_level=Base.CoreLogging.Warn two_step_optim(
            f, x0, [0.0, 0.0], [1.0, 1.0])
        @test isapprox(result[1], 0.5; atol=1e-3)
        @test isapprox(result[2], 0.3; atol=1e-3)
    end
    # A basin away from the diagonal cannot be reached by diagonal-only starts.
    off_diagonal(x) = x == [0.5, 0.5] ? error("force fallback") :
        (sum(abs2, x .- [0.22, 0.78]) < 0.02 ? sum(abs2, x .- [0.22, 0.78]) : 2.0)
    best = two_step_optim(off_diagonal, [0.5, 0.5], [0.0, 0.0], [1.0, 1.0]; restarts=4)
    @test off_diagonal(best) < 1e-4

    # Upstream hypothesis example with extreme ages must still produce a
    # feasible birth-death pair.
    extreme = [5e-324, 2.00001, 1.7976931348623157e308, 0.5, 655944740946.0,
               626147432795.0, 0.3333333333333333, 8.881784197001251e-16,
               8.881784197001251e-16]
    eb, ed = optim_bd(extreme, 0.06298810337307759)
    @test eb > 0 && ed >= 0 && eb > ed && ed / eb <= 1
end

@testset "bounded replicate scheduler" begin
    for cores in (1, 2, 4)
        guard = ReentrantLock()
        active = Ref(0)
        peak = Ref(0)
        seen = zeros(Int, 12)
        blas_threads = BLAS.get_num_threads()
        tact._run_replicates!(12, cores) do i
            lock(guard) do
                active[] += 1
                peak[] = max(peak[], active[])
            end
            try
                sleep(0.01) # Allow other workers to overlap, including on one thread.
                seen[i] += 1
            finally
                lock(guard) do
                    active[] -= 1
                end
            end
        end
        @test all(==(1), seen)
        @test peak[] <= min(cores, Threads.nthreads(), length(seen))
        @test peak[] >= 1
        @test active[] == 0
        @test BLAS.get_num_threads() == blas_threads
    end
    @test_throws ArgumentError tact._run_replicates!(identity, 0, 1)
    @test_throws ArgumentError tact._run_replicates!(identity, 1, 0)
    @test_throws Exception tact._run_replicates!(4, 2) do i
        i == 2 && error("worker failed")
    end
    # The scheduler must also work from a spawned task (unlike @threads :static).
    nested = Threads.@spawn begin
        seen = zeros(Int, 4)
        tact._run_replicates!(4, 2) do i
            seen[i] = i
        end
        seen
    end
    @test fetch(nested) == collect(1:4)
end

@testset "stage 5: make_replicates consistency" begin
    tax = read_newick(SMALL_TAXONOMY)
    bb = read_newick(SMALL_BACKBONE)
    rates = run_precalcs(tax, bb)

    tp, rp = make_replicates(bb, tax, rates, 0.8, 42, 3; cores=2)
    ts, rs = make_replicates(bb, tax, rates, 0.8, 42, 3; cores=1)
    @test all(write_newick(tp[i]) == write_newick(ts[i]) for i in 1:3)
    @test all(r.added == 4 for r in rp)
    @test bb.ntips == 4                          # backbone untouched
    @test_throws ArgumentError make_replicates(bb, tax, rates, 0.8, 42, 3; cores=0)

    # Each replicate equals a direct make_replicate with the derived seed.
    for i in 1:3
        t1, r1 = make_replicate(bb, tax, rates, 0.8, replicate_seed(42, i - 1))
        @test write_newick(tp[i]) == write_newick(t1)
        @test rp[i].added == r1.added
    end

    # Same seed, same trees; different seed, different trees.
    td, _ = make_replicates(bb, tax, rates, 0.8, 7, 1)
    @test write_newick(tp[1]) != write_newick(td[1])

    # Replicate aggregation over a report with the replicate column.
    agg = PlacementReport(tax, bb.tip_labels; replicates=true)
    add_replicate!(agg, 1, Placements(rp[1]))
    add_replicate!(agg, 2, Placements(rp[2]))
    @test agg.trees == 2 && agg.added == 8
    @test occursin("to each of 2 trees", report_summary(agg))
end

@testset "stage 5: run_config seed derivation" begin
    backbone = read_newick("((A:1,B:1):1,C:2);")
    items = [TactItem("A", 4, Any[TactConstraint(["A"], true)], Any[])]
    p2 = run_config(backbone, items; replicates=2, seed=42, cores=2)
    s2 = run_config(backbone, items; replicates=2, seed=42, cores=1)
    @test_throws ArgumentError run_config(backbone, items; replicates=0)
    @test_throws ArgumentError run_config(backbone, items; cores=0)
    @test all(write_newick(p2[i]) == write_newick(s2[i]) for i in 1:2)
    @test all(t -> t.ntips == 7, p2)
    direct = do_replicate(backbone, items; seed=replicate_seed(42, 1))
    @test write_newick(p2[2]) == write_newick(direct)
end

# Carangaria golden-data baseline. The fixture lives in the upstream clone
# (plan §8); the testset is skipped cleanly when it is not present so the
# suite stays self-contained on other machines.
const CARANGARIA_DIR = normpath(joinpath(@__DIR__, "..", "examples"))
if isfile(joinpath(CARANGARIA_DIR, "Carangaria.csv")) &&
   isfile(joinpath(CARANGARIA_DIR, "Carangaria.tre"))
    @testset "carangaria baseline (stage 5 golden data)" begin
        tax = validate_taxonomy_tree(joinpath(CARANGARIA_DIR, "Carangaria.csv"))
        bb = read_newick(String(read(joinpath(CARANGARIA_DIR, "Carangaria.tre"))))
        validate_backbone(bb, tax)
        rates = run_precalcs(tax, bb)
        @test length(rates) == 227

        # Rate estimates must not depend on how many run concurrently.
        rates1 = run_precalcs(tax, bb; cores=1)
        @test rates1.order == rates.order
        @test all(rates1[k] == rates[k] for k in rates.order)
        @test_throws ArgumentError run_precalcs(tax, bb; cores=0)
        trees, reports = make_replicates(bb, tax, rates, 0.8, 42, 2; cores=2)
        @test all(t -> t.ntips == 1057, trees)
        @test all(r.added == 642 for r in reports)
        @test all(t -> is_binary(t, t.root), trees)
        @test all(t -> check_ultrametric(t) === t, trees)

        # Thread/schedule independence: cores=2 must equal cores=1 exactly.
        trees1, _ = make_replicates(bb, tax, rates, 0.8, 42, 2; cores=1)
        @test all(write_newick(trees[i]) == write_newick(trees1[i]) for i in 1:2)

        # Our own consistency check on the completed tree: no warnings.
        rows = check_results(trees[1], bb, tax)
        @test length(rows) == 227
        @test all(isempty(r[11]) for r in rows)
        @test isequal(check_results(trees[1], bb, tax; cores=1), rows)
        @test_throws ArgumentError check_results(trees[1], bb, tax; cores=0)

        # Multi-replicate placements CSV carries the replicate column.
        agg = PlacementReport(tax, bb.tip_labels; replicates=true)
        add_replicate!(agg, 1, Placements(reports[1]))
        add_replicate!(agg, 2, Placements(reports[2]))
        @test agg.added == 2 * 642 && agg.trees == 2
    end
end

# Upstream fixtures from tact/tests/data cover monophyly fallback, intrusive
# clades, short branches, stem attachment and disjoint constraints.
const UPSTREAM_DATA = joinpath(@__DIR__, "data")
if isdir(UPSTREAM_DATA)
    @testset "upstream fixtures: placement invariants" begin
        for stem in ("stem2", "weirdness", "intrusion", "short_branch", "stem")
            tax = validate_taxonomy_tree(joinpath(UPSTREAM_DATA, stem * ".taxonomy.tre"))
            bb = read_newick(read(joinpath(UPSTREAM_DATA, stem * ".backbone.tre"), String))
            validate_backbone(bb, tax)
            rates = run_precalcs(tax, bb)
            tree, report = make_replicate(bb, tax, rates, 0.8, 42)

            @test tree.ntips == length(tax.tip_labels)
            @test report.added == length(tax.tip_labels) - bb.ntips
            @test is_binary(tree, tree.root)
            @test check_ultrametric(tree) === tree

            # Monophyletic clades that are monophyletic in the backbone stay
            # monophyletic after placement (upstream test_monophyly).
            for node in tax.postorder_internal
                node == tax.root && continue
                expected = Set(get_tip_labels(tax, node))
                extant = intersect(expected, Set(bb.tip_labels))
                isempty(extant) && continue
                bnode = mrca(bb, Int32[tip_id(bb, s) for s in extant])
                Set(get_tip_labels(bb, bnode)) == extant || continue
                ids = Int32[tip_id(tree, s) for s in expected]
                @test Set(get_tip_labels(tree, mrca(tree, ids))) == expected
            end
        end

        # Upstream test_short_branch: at most 20 tips on edges below 0.1.
        for stem in ("weirdness", "short_branch")
            tax = validate_taxonomy_tree(joinpath(UPSTREAM_DATA, stem * ".taxonomy.tre"))
            bb = read_newick(read(joinpath(UPSTREAM_DATA, stem * ".backbone.tre"), String))
            rates = run_precalcs(tax, bb)
            tree, _ = make_replicate(bb, tax, rates, 0.8, 42)
            n_short = count(i -> tree.node_edge_length[Int(i)] < 0.1, tree.tip_ids)
            @test n_short <= 20
        end
    end

    @testset "upstream fixture: disjoint constraint" begin
        tree = read_newick(read(joinpath(UPSTREAM_DATA, "disjoint.tre"), String))
        lock_clade!(tree, tree.root)
        unlock_clade!(tree, mrca(tree, Int32[tip_id(tree, s) for s in ("A1", "A2")]))
        unlock_clade!(tree, mrca(tree, Int32[tip_id(tree, s) for s in ("B1", "B2", "C1", "C2")]))
        lock_clade!(tree, mrca(tree, Int32[tip_id(tree, s) for s in ("B1", "B2")]))
        lock_clade!(tree, mrca(tree, Int32[tip_id(tree, s) for s in ("C1", "C2")]))
        @test_throws DisjointConstraintError get_age_intervals(tree, tree.root)
        @test_throws TactError get_age_intervals(tree, tree.root)
    end
end
