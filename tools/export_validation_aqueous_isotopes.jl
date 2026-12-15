#!/usr/bin/env julia
# Export the aqueous_isotopes CI validation record and optional plot data TOML.
# Usage: julia --project=. tools/export_validation_aqueous_isotopes.jl [--accept-physics-change] [--export-plot-data <toml>] [record_path]

isdefined(@__MODULE__, :PorousShellExport) ||
    include(joinpath(@__DIR__, "export_validation_porous_shell.jl"))

module AqueousIsotopesExport

using Dates
using Printf
using TOML
using ..PorousShellExport: check_clean_source_tree, last_src_commit, metric_status

const DEFAULT_RECORD_PATH = normpath(
    joinpath(@__DIR__, "..", "benchmarks", "records", "aqueous_isotopes.toml")
)
const RECORD_NOTE = "Hypothesis discrimination (H1 CI cooling+oxidation, H2 CM methanogenesis, H3 primordial CO2-ice dilution, H4 closed-box vs advective RK4 triple-O exchange), phyllosilicate Mg drawdown, ternary Fe redox, and coupled 2-D saline-brine vs frozen pure-water JLD2 snapshot validation."

"""
    aqueous_isotopes_validation_module(hosts=(parentmodule(@__MODULE__), Main)) -> Module

Return the loaded `AqueousIsotopesValidation` module from `hosts`.

# Arguments
- `hosts::Tuple`: Candidate parent modules searched in order.

# Returns
- `Module`: Loaded `AqueousIsotopesValidation` module.

# Throws
- `ErrorException`: If `AqueousIsotopesValidation` is not defined in any host module.
"""
function aqueous_isotopes_validation_module(
    hosts::Tuple=(parentmodule(@__MODULE__), Main)
)::Module
    for host in hosts
        if Base.invokelatest(isdefined, host, :AqueousIsotopesValidation)
            return Base.invokelatest(getfield, host, :AqueousIsotopesValidation)
        end
    end
    return error(
        "AqueousIsotopesValidation is not loaded; include benchmarks/validation_aqueous_isotopes.jl first",
    )
end

"""
    metric_description(id::AbstractString) -> String

Return the human-readable description for an `aqueous_isotopes` metric identifier.

# Arguments
- `id::AbstractString`: Metric identifier in `EXPECTED_METRIC_IDS`.

# Returns
- `String`: Human-readable description for the record and documentation table.

# Throws
- `ArgumentError`: If `id` is unknown.
"""
function metric_description(id::AbstractString)::String
    id == "h1_ci_d13c_drop_permil" &&
        return "H1 CI cooling (291 to 253 K) + Rayleigh CO oxidation carbonate d13C drop"
    id == "h1_ci_mn_fe_ratio_drop" &&
        return "H1 carbonate Mn/Fe drop across Fe3+ reduction (F_Fe 0.95 to 0.45)"
    id == "h2_cm_d13c_rise_permil" &&
        return "H2 CM methanogenesis Eq. 4 calcite d13C rise over p = 0.72 to 1.19"
    id == "h2_cm_d18o_w_drop_permil" &&
        return "H2 closed-box water d18O drop over p = 0.72 to 1.19 (Guo & Eiler 2007)"
    id == "h3_co2_ice_nonlinearity_permil" &&
        return "H3 exact 13C atom-fraction minus linear delta mix at f = 0.5 (+80/-30 permil)"
    id == "h4_advective_rk4_max_err_permil" &&
        return "H4 max error of 2x2 matrix-exponential advective step vs 400-step classical RK4"
    id == "h4_closed_cell_inv_err_permil" &&
        return "H4 zero-flush closed-cell conservation drift in R_O*d'18O_w + d'18O_r"
    id == "mg_drawdown_d25_shift_permil" &&
        return "Phyllosilicate 80% Mg drawdown fluid d25Mg shift (Yoshimura et al. 2024)"
    id == "fe_redox_ci_valence" &&
        return "CI/Ryugu ternary non-sulfide iron valence V_Fe^nS (Grewal & Zhang 2026)"
    id == "brine_2d_liquidus_K" &&
        return "Saline brine effective melting temperature at w_salt = 0.20 (Marion 2001)"
    id == "brine_2d_wr_flux_mean_m" &&
        return "2-D sub-zero saline-brine inner-shell cumulative WR_flux_m via JLD2 bridge"
    id == "brine_2d_adv_d18o_shift_permil" &&
        return "2-D advective carbonate d18O shift across 4-step JLD2 brine snapshot sequence"
    id == "brine_2d_hydration_xw_mean" &&
        return "2-D sub-zero saline-brine inner-shell silicate hydration fraction XWsolidm"
    id == "ctrl_pure_water_wr_flux_m" &&
        return "Control: pure-water frozen run (brine_freezing_active=false) inner WR_flux_m"
    return throw(ArgumentError("Unknown aqueous_isotopes metric id '$id'"))
end

function _format_config_kv(key::String, v)::String
    if v isa Bool
        return "$key = $(v ? "true" : "false")\n"
    elseif v isa Integer
        return "$key = $v\n"
    elseif v isa AbstractFloat
        return "$key = $(repr(Float64(v)))\n"
    elseif v isa AbstractString
        return "$key = $(repr(String(v)))\n"
    else
        return "$key = $(repr(v))\n"
    end
end

function _checked_commit(commit::String)::String
    occursin(r"^[0-9a-f]{40}$", commit) || throw(
        DomainError(
            commit, "src_commit must be a 40-character lowercase hexadecimal SHA-1"
        ),
    )
    return commit
end

"""
    record_text(; src_commit, config_sha256, summary, keys, metrics) -> String

Serialize the `aqueous_isotopes` validation record into canonical TOML text.

# Keyword Arguments
- `src_commit::String`: 40-hex Git commit hash.
- `config_sha256::String`: 64-hex canonical config digest.
- `summary::Dict{String,Any}`: `[config]` summary dictionary.
- `keys`: Ordered tuple of required `[config]` keys.
- `metrics::Vector`: Metric tuples `(; id, case, nx, value, reference)`.

# Returns
- `String`: Formatted TOML content.
"""
function record_text(;
    src_commit::String,
    config_sha256::String,
    summary::Dict{String,Any},
    keys,
    metrics::Vector,
)::String
    AIV = aqueous_isotopes_validation_module()
    ts = Dates.format(Dates.now(Dates.UTC), dateformat"yyyy-mm-ddTHH:MM:SS") * "Z"
    io = IOBuffer()
    println(
        io,
        "# CI validation record of aqueous geochemistry, stable-isotope hypothesis discrimination,",
    )
    println(
        io,
        "# and 2-D saline-brine JLD2 snapshot analysis. Generated by tools/export_validation_aqueous_isotopes.jl.",
    )
    println(io)
    println(io, "[metadata]")
    println(io, "id = $(repr(AIV.RECORD_ID))")
    println(io, "title = \"Aqueous Geochemistry and Stable-Isotope Validation\"")
    println(io, "page = $(repr(AIV.DOC_PAGE))")
    println(io, "src_commit = $(repr(src_commit))")
    println(io, "timestamp_utc = $(repr(ts))")
    println(io, "julia_version = $(repr(string(VERSION)))")
    println(io, "config_sha256 = $(repr(config_sha256))")
    println(io, "reference_type = \"analytical_and_literature\"")
    println(
        io,
        "reference_citation = \"Bhattacharjee et al. (2025, 2026), Guo and Eiler (2007), Fujiya et al. (2019, 2023), Yoshimura et al. (2024), Grewal and Zhang (2026), Kita et al. (2024), Young (2001), Palguta et al. (2010), Marion (2001), and standalone 400-step RK4 ODE reference\"",
    )
    println(io, "note = $(repr(RECORD_NOTE))")
    println(io)
    println(io, "[config]")
    for k in keys
        print(io, _format_config_kv(String(k), summary[String(k)]))
    end
    for m in metrics
        lim = AIV.metric_limit(m.id)
        status = metric_status(m.value, m.reference, lim.atol, lim.rtol, lim.comparison)
        println(io)
        println(io, "[[metrics]]")
        println(io, "id = $(repr(m.id))")
        println(io, "case = $(repr(m.case))")
        println(io, "description = $(repr(metric_description(m.id)))")
        println(io, "nx = $(m.nx)")
        println(io, "value = $(repr(Float64(m.value)))")
        println(io, "reference = $(repr(Float64(m.reference)))")
        println(io, "atol = $(repr(Float64(lim.atol)))")
        println(io, "rtol = $(repr(Float64(lim.rtol)))")
        println(io, "comparison = $(repr(lim.comparison))")
        println(io, "units = $(repr(lim.units))")
        println(io, "status = $(repr(status))")
    end
    return String(take!(io))
end

"""
    write_aqueous_isotopes_record(record_path=DEFAULT_RECORD_PATH; src_commit=nothing, bench=nothing, accept_physics_change=false, update_docs=true, plot_data_path=nothing) -> NamedTuple

Run (or accept pre-evaluated `bench`) and write `benchmarks/records/aqueous_isotopes.toml`.

# Arguments
- `record_path::String`: Destination TOML file path.

# Keyword Arguments
- `src_commit::Union{String,Nothing}`: Explicit 40-hex `src/` commit SHA-1, or `nothing`.
- `bench`: Pre-computed output of `evaluate_aqueous_isotopes_benchmark()`, or `nothing`.
- `accept_physics_change::Bool`: Allow overwriting values outside regression bands when `true`.
- `update_docs::Bool`: Synchronize `docs/src/validation/aqueous_isotopes.md` when writing `DEFAULT_RECORD_PATH`.
- `plot_data_path::Union{Nothing,String}`: Optional path to export TOML plotting data.

# Returns
- `NamedTuple`: Benchmark evaluation result `bench`.
"""
function write_aqueous_isotopes_record(
    record_path::String=DEFAULT_RECORD_PATH;
    src_commit::Union{String,Nothing}=nothing,
    bench=nothing,
    accept_physics_change::Bool=false,
    update_docs::Bool=true,
    plot_data_path::Union{Nothing,String}=nothing,
)
    AIV = aqueous_isotopes_validation_module()
    isempty(record_path) && throw(DomainError(record_path, "Record path must be non-empty"))
    commit = _checked_commit(something(src_commit, last_src_commit()))
    b = bench === nothing ? AIV.evaluate_aqueous_isotopes_benchmark() : bench
    if isfile(record_path) && !accept_physics_change
        ok, errs = AIV.check_physics_regression_bands(b.metrics, record_path)
        ok || error(
            "Refusing to overwrite $record_path without --accept-physics-change: " *
            join(errs, "; "),
        )
    end
    cfg = AIV.make_ci_brine_config()
    refs = AIV.expected_metric_references(; ref=b.reference)
    metrics = [
        (;
            id,
            case=AIV.CASE_ID,
            nx=AIV.metric_nx(id),
            value=b.metrics[id],
            reference=refs[id],
        ) for id in AIV.EXPECTED_METRIC_IDS
    ]
    text = record_text(;
        src_commit=commit,
        config_sha256=AIV.canonical_config_sha256(cfg),
        summary=AIV.expected_config_summary(cfg),
        keys=AIV.PSV.REQUIRED_CONFIG_KEYS[AIV.RECORD_ID],
        metrics,
    )
    data = TOML.parse(text)
    ok, errs = AIV.validate_record_dict(data; require_doc_pages=false, check_doc_sync=false)
    ok || error(
        "Refusing to write invalid validation record to $record_path: " * join(errs, "; "),
    )
    mkpath(dirname(record_path))
    write(record_path, text)
    if update_docs && abspath(record_path) == abspath(DEFAULT_RECORD_PATH)
        doc_path = normpath(
            joinpath(@__DIR__, "..", "docs", "src", "validation", "aqueous_isotopes.md")
        )
        if isfile(doc_path)
            AIV.PSV.update_record_doc_block!(data) ||
                @warn "Documentation page has no record table to update"
        end
    end
    if plot_data_path !== nothing
        AIV.export_plot_data_toml(b, plot_data_path)
    end
    return b
end

"""
    main(args=ARGS) -> Int

CLI entry point for exporting `benchmarks/records/aqueous_isotopes.toml`.

# Arguments
- `args::Vector{String}`: Command-line arguments.

# Returns
- `Int`: Exit code (`0` on success, `1` on dirty tree or error, `2` on invalid CLI).
"""
function main(args::Vector{String}=ARGS)::Int
    accept = false
    allow_dirty = false
    plot_data_path = nothing
    record_path = DEFAULT_RECORD_PATH
    i = 1
    while i <= length(args)
        a = args[i]
        if a == "--accept-physics-change"
            accept = true
        elseif a == "--allow-dirty"
            allow_dirty = true
        elseif a == "--export-plot-data" && i < length(args)
            i += 1
            plot_data_path = args[i]
        elseif startswith(a, "-")
            println(
                stderr,
                "Usage: julia --project=. tools/export_validation_aqueous_isotopes.jl [--accept-physics-change] [--allow-dirty] [--export-plot-data <toml>] [record_path]",
            )
            return 2
        else
            record_path = a
        end
        i += 1
    end
    if !allow_dirty
        clean, dirty_text = check_clean_source_tree(normpath(joinpath(@__DIR__, "..")))
        if !clean
            println(
                stderr,
                "Refusing to export validation record with uncommitted changes in src/, benchmarks/ or tools/:",
            )
            println(stderr, dirty_text)
            return 1
        end
    end
    write_aqueous_isotopes_record(
        record_path; accept_physics_change=accept, plot_data_path=plot_data_path
    )
    println("Wrote aqueous_isotopes validation record to $record_path")
    return 0
end

end # module AqueousIsotopesExport

if abspath(PROGRAM_FILE) == @__FILE__
    isdefined(@__MODULE__, :AqueousIsotopesValidation) ||
        include(joinpath(@__DIR__, "..", "benchmarks", "validation_aqueous_isotopes.jl"))
    exit(AqueousIsotopesExport.main(ARGS))
end
