module tact

using MKL
using LinearAlgebra

# Match upstream `_blas_threads.py`: one BLAS thread, set before any
# linear-algebra work, so replicate threads never nest inside BLAS.
function __init__()
    BLAS.set_num_threads(1)
    return nothing
end

"""
    TactError

Abstract base type for errors raised by tact, mirroring upstream `TactError`.
Catch this to handle every library-specific failure in one place; input
validation failures still throw `ArgumentError`.
"""
abstract type TactError <: Exception end

include("io.jl")
include("names.jl")
include("taxonomy.jl")
include("validation.jl")
include("rates.jl")
include("tree.jl")
include("report.jl")
include("placement.jl")
include("check.jl")
include("config.jl")
include("precompile.jl")

export CompactTree
export normalize_label, name_key, clean_name, written_name, spelling_clashes
export clean_tree_names!, adopt_names!
export parse_newick, parse_newick_many, read_tree, read_trees, serialize_tree
export write_newick, write_nexus
export recompute_index!, tip_id
export TactError, ROOT, Taxonomy, TaxonomyError, read_taxonomy, to_newick
export build_taxonomic_tree, taxonomy_changes
export is_nexus, read_newick, check_binary, check_branch_lengths, check_ultrametric
export node_depths, validate_tree_node_depths, validate_taxonomy_tree, validate_backbone
export get_bd, get_ra, p0, p1, intp1, lik_constant, crown_capture_probability
export two_step_optim, optim_bd, optim_yule, get_new_times
export replicate_seed, make_replicates
export DisjointConstraintError, descendant_nodes, get_leaf_ids, get_tip_labels
export mrca, is_monophyletic, get_monophyletic_node, get_ages, is_binary
export get_short_branches, get_age_intervals, get_min_age
export lock_clade!, unlock_clade!, is_fully_locked, graft!, fill_new_taxa!
export Rate, Rates, get_birth_death_rates, run_precalcs, get_new_branching_times
export graft_clade!, ladderize!, add_missing_taxa, make_replicate
export PLACEMENT_FIELDS, MAX_INTRUDERS, MAX_SUMMARY_TAXA, RATES_FIELDS
export fmt_species_list, Placements, PlacementReport, add_replicate!
export placed!, taxon_not_monophyletic!
export write_rates, write_placements, report_summary
export CHECK_FIELDS, count_newick_trees, analyze_taxon, check_results
export TactConstraint, TactItem, parse_config, read_config, ensure_mrca
export do_tact!, sort_items!, do_replicate, run_config, write_forest

end # module tact
