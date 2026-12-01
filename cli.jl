#!/usr/bin/env julia
using tact
using Random

const COMMANDS = ("tact_add_taxa", "tact_add_config", "tact_build_taxonomic_tree", "tact_check_results")
const VALUE_OPTIONS = Dict(
    "tact_add_taxa" => Set(["taxonomy", "backbone", "outgroups", "output", "min-ccp", "seed", "ultrametricity-precision", "replicates"]),
    "tact_add_config" => Set(["config", "backbone", "output", "seed", "ultrametricity-precision", "replicates"]),
    "tact_build_taxonomic_tree" => Set(["output", "schema"]),
    "tact_check_results" => Set(["backbone", "taxonomy", "output"]),
)
const FLAG_OPTIONS = Dict(
    "tact_add_taxa" => Set(["yule", "fill-empty", "verbose"]),
    "tact_add_config" => Set(["verbose"]),
    "tact_build_taxonomic_tree" => Set(["fill-empty"]),
    "tact_check_results" => Set{String}(),
)
const OPTION_HELP = Dict(
    "taxonomy" => "taxonomy CSV or tree (check_results requires a Newick tree)",
    "backbone" => "dated binary ultrametric backbone in Newick format",
    "outgroups" => "comma-separated outgroup names",
    "output" => "output path or prefix (check_results defaults to stdout)",
    "min-ccp" => "minimum crown capture probability (default 0.8)",
    "seed" => "random seed from 0 to 4294967295",
    "ultrametricity-precision" => "ultrametricity tolerance (default 1e-6)",
    "replicates" => "number of trees (default 1 for taxa, 10 for config)",
    "config" => "TOML configuration file",
    "schema" => "taxonomy output format: newick (default) or nexus",
)

function usage(io, cmd=nothing)
    if cmd === nothing
        println(io, "Usage: julia -t N --project=. cli.jl COMMAND [OPTIONS]")
        println(io, "Commands: ", join(COMMANDS, ", "))
        return
    end
    positional = cmd == "tact_build_taxonomic_tree" ? " TAXONOMY" :
                 cmd == "tact_check_results" ? " SIMULATED" : ""
    println(io, "Usage: julia -t N --project=. cli.jl ", cmd, " [OPTIONS]", positional)
    println(io, "Options:")
    for option in sort!(collect(VALUE_OPTIONS[cmd]))
        println(io, "  --", option, " VALUE    ", OPTION_HELP[option])
    end
    for option in sort!(collect(FLAG_OPTIONS[cmd]))
        println(io, "  --", option, option == "verbose" ? " (-v; repeatable)" : "")
    end
    println(io, "  --help\n  --version")
    println(io, "Julia threads are set with -t N; --cores and --chunksize are not supported.")
end

function parse_args(cmd, args)
    opts = Dict{String, String}()
    flags = Set{String}()
    positional = String[]
    i = 1
    while i <= length(args)
        arg = args[i]
        if arg == "-v" || occursin(r"^-vv+$", arg)
            "verbose" in FLAG_OPTIONS[cmd] || throw(ArgumentError("unknown option: $arg"))
            push!(flags, "verbose")
        elseif startswith(arg, "--")
            parts = split(arg[3:end], '='; limit=2)
            key = String(parts[1])
            if key in FLAG_OPTIONS[cmd]
                length(parts) == 1 || throw(ArgumentError("--$key does not take a value"))
                push!(flags, key)
            elseif key in VALUE_OPTIONS[cmd]
                if length(parts) == 2
                    value = String(parts[2])
                else
                    i += 1
                    (i <= length(args) && !startswith(args[i], "--")) || throw(ArgumentError("--$key requires a value"))
                    value = args[i]
                end
                isempty(value) && throw(ArgumentError("--$key requires a value"))
                opts[key] = value
            else
                throw(ArgumentError("unknown option: --$key"))
            end
        elseif startswith(arg, "-") && arg != "-"
            throw(ArgumentError("unknown option: $arg"))
        else
            push!(positional, arg)
        end
        i += 1
    end
    required = cmd == "tact_add_taxa" ? ("taxonomy", "backbone", "output") :
               cmd == "tact_add_config" ? ("config", "backbone", "output") :
               cmd == "tact_build_taxonomic_tree" ? ("output",) : ("backbone", "taxonomy")
    for key in required
        haskey(opts, key) || throw(ArgumentError("missing required option --$key"))
    end
    npos = cmd in ("tact_build_taxonomic_tree", "tact_check_results") ? 1 : 0
    length(positional) == npos || throw(ArgumentError("expected $npos positional argument(s)"))
    return opts, flags, positional
end

function integer_option(opts, key, default; min=1, max=typemax(Int))
    haskey(opts, key) || return default
    value = tryparse(Int, opts[key])
    value !== nothing && min <= value <= max || throw(ArgumentError("invalid --$key: $(opts[key])"))
    return value
end

function fraction_option(opts, key, default)
    haskey(opts, key) || return default
    value = tryparse(Float64, opts[key])
    value !== nothing && isfinite(value) || throw(ArgumentError("invalid --$key: $(opts[key])"))
    return clamp(value, 0.0, 1.0)
end

function read_backbone(path, rtol)
    tree = read_newick(read(path, String))
    check_binary(tree)
    check_branch_lengths(tree)
    check_ultrametric(tree; rtol=rtol)
    return tree
end

function write_trees(prefix, trees)
    write_forest(prefix * ".newick.tre", trees)
    open(prefix * ".nexus.tre", "w") do io
        write_nexus(io, trees)
    end
end

function log_message(io, verbose, message)
    println(io, message)
    flush(io)
    verbose && println(stderr, message)
end

function run_command(cmd, opts, flags, positional)
    if cmd == "tact_build_taxonomic_tree"
        schema = get(opts, "schema", "newick")
        schema in ("newick", "nexus") || throw(ArgumentError("unsupported schema: $schema (choose newick or nexus; NeXML is not supported)"))
        tax = read_taxonomy(only(positional); fill_empty="fill-empty" in flags)
        if schema == "newick"
            open(opts["output"], "w") do io
                println(io, to_newick(tax))
            end
        else
            tree = read_newick(to_newick(tax))
            open(opts["output"], "w") do io
                write_nexus(io, tree)
            end
        end
        println("Output written to: ", opts["output"])
    elseif cmd == "tact_check_results"
        output = get(opts, "output", "-")
        check_results(only(positional), opts["backbone"], opts["taxonomy"];
                      output=output == "-" ? stdout : output)
    else
        rtol = fraction_option(opts, "ultrametricity-precision", 1e-6)
        reps = integer_option(opts, "replicates", cmd == "tact_add_taxa" ? 1 : 10)
        seed = integer_option(opts, "seed", nothing; min=0, max=Int(typemax(UInt32)))
        bb = read_backbone(opts["backbone"], rtol)
        prefix = opts["output"]
        if cmd == "tact_add_config"
            open(prefix * ".log.txt", "w") do log
                log_message(log, "verbose" in flags, "Reading configuration: $(opts["config"])")
                trees = run_config(bb, opts["config"]; replicates=reps, seed=seed)
                write_trees(prefix, trees)
                log_message(log, "verbose" in flags, "Generated $reps tree(s)")
            end
        else
            tax = validate_taxonomy_tree(opts["taxonomy"]; fill_empty="fill-empty" in flags)
            outgroups = filter(!isempty, strip.(split(get(opts, "outgroups", ""), ',')))
            validate_backbone(bb, tax; outgroups=outgroups, rtol=rtol)
            ccp = fraction_option(opts, "min-ccp", 0.8)
            rates = run_precalcs(tax, bb; min_ccp=ccp, yule="yule" in flags)
            run_seed = seed === nothing ? Int(rand(Random.RandomDevice(), UInt32)) : seed
            if reps == 1
                tree, report = make_replicate(bb, tax, rates, ccp, run_seed)
                trees = [tree]
            else
                trees, reports = make_replicates(bb, tax, rates, ccp, run_seed, reps)
                report = PlacementReport(tax, bb.tip_labels; replicates=true)
                for (i, r) in enumerate(reports)
                    add_replicate!(report, i, r)
                end
            end
            open(prefix * ".log.txt", "w") do log
                log_message(log, "verbose" in flags, "Generated $reps tree(s)")
                write_rates(prefix * ".rates.csv", rates)
                write_trees(prefix, trees)
                write_placements(prefix * ".placements.csv", report)
                summary = report_summary(report)
                println(log, summary)
                println(summary)
            end
            seed === nothing && println("Made $reps tree(s); use --seed $run_seed to reproduce them.")
        end
    end
end

function main(args)
    if isempty(args) || args[1] in ("--help", "-h")
        usage(stdout)
        return 0
    end
    cmd = args[1]
    cmd in COMMANDS || throw(ArgumentError("unknown command: $cmd"))
    rest = args[2:end]
    if "--help" in rest || "-h" in rest
        usage(stdout, cmd)
        return 0
    elseif "--version" in rest
        println("tact.jl ", Base.pkgversion(tact))
        return 0
    end
    opts, flags, positional = parse_args(cmd, rest)
    run_command(cmd, opts, flags, positional)
    return 0
end

try
    exit(main(ARGS))
catch err
    println(stderr, "Error: ", sprint(showerror, err))
    exit(err isa ArgumentError ? 2 : 1)
end
