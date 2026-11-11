using Test
using Random
using NewickTree
using tact

@testset "module" begin
    @test tact isa Module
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
    @test t.age ≈ [1.6, 1.4, 0.2, 0.0, 1.0]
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
    @test occursin("begin trees;", write_nexus(t))
    @test occursin("tree tree_1", write_nexus(t))
    @test occursin("tree tree_2", write_nexus(ts))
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

# CompactTree is meant to be edited in place: append a node, then refresh.
@testset "io: incremental graft and recompute_index!" begin
    g = parse_newick("((A:1,B:1):1,C:2);")
    newid = Int32(g.nnodes + 1)
    push!(g.parent_of_node, g.root)
    push!(g.children, Int32[])
    push!(g.is_tip, true)
    push!(g.node_labels, "D")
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
        # ROOT must survive the parse/clean cycle verbatim.
        @test write_newick(read_newick(nw); internal_labels=true) == nw
    end
end

@testset "taxonomy: errors and edge cases" begin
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
end

@testset "rates: new branching times" begin
    ages = [1.0, 2.0, 3.0]
    t1 = get_new_times(MersenneTwister(42), ages, 0.5, 0.2, 20)
    @test length(t1) == 20
    @test issorted(t1; rev=true)
    @test all(isfinite, t1)
    @test all(0 <= x <= 3 for x in t1)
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
