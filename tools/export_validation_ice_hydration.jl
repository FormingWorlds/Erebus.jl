#!/usr/bin/env julia
# Export the ice-hydration CI validation record and multi-case suite record.
# Usage: julia --project=. tools/export_validation_ice_hydration.jl [--accept-physics-change] [record_path] | --suite <run_dir> [record_path]

isdefined(@__MODULE__, :PorousShellExport) ||
    include(joinpath(@__DIR__, "export_validation_porous_shell.jl"))

module IceHydrationExport

using Dates
using Printf
using TOML
using ..PorousShellExport: check_clean_source_tree, last_src_commit, metric_status

const DEFAULT_RECORD_PATH = normpath(
    joinpath(@__DIR__, "..", "benchmarks", "records", "ice_hydration.toml")
)
const DEFAULT_SUITE_RECORD_PATH = normpath(
    joinpath(@__DIR__, "..", "benchmarks", "records", "ice_hydration_suite.toml")
)
const RECORD_NOTE = "Central temperature trajectory, 273 K pore-ice melting and 773 K univariant serpentine dehydration plateaus, reaction-front radii, and 3-D water/silicate mass conservation separate coupled hydrous planetesimal evolution from defective-physics controls."

"""
    ice_hydration_validation_module(hosts=(parentmodule(@__MODULE__), Main)) -> Module

Return the `IceHydrationValidation` module of the first module in `hosts`.

# Parameters
- `hosts::Tuple`: Candidate parent modules inspected in order.

# Returns
- `Module`: Loaded `IceHydrationValidation` module.

# Raises
- `ErrorException`: If `IceHydrationValidation` is not defined in any candidate module.
"""
function ice_hydration_validation_module(
    hosts::Tuple=(parentmodule(@__MODULE__), Main)
)::Module
    for host in hosts
        if Base.invokelatest(isdefined, host, :IceHydrationValidation)
            return Base.invokelatest(getfield, host, :IceHydrationValidation)
        end
    end
    return error(
        "IceHydrationValidation is not loaded; include benchmarks/validation_ice_hydration.jl first",
    )
end

"""
    metric_description(id) -> String

Return the human-readable description of a metric id for the ice-hydration records.

# Parameters
- `id::AbstractString`: Metric identifier string.

# Returns
- `String`: Human-readable metric description.

# Raises
- `ArgumentError`: If `id` is unknown.
"""
function metric_description(id::AbstractString)::String
    IHV = ice_hydration_validation_module()
    startswith(id, "enthalpy_residual_") &&
        return "Relative cumulative temperature-plus-ice-enthalpy residual of the 1-D spherical reference"
    nx = IHV.metric_nx(id)
    startswith(id, "centre_tfinal_") &&
        return "Median final temperature of rock markers in the centre bin against the 1-D reference (Nx=$(nx))"
    startswith(id, "tc_rel_l2_") &&
        return "Relative L2 error of the telemetry peak temperature rise above 170 K over all steps (Nx=$(nx))"
    startswith(id, "ice_plateau_yr_") &&
        return "Duration spent on the 273 K pore-ice fusion plateau against the 1-D reference (Nx=$(nx))"
    startswith(id, "dehyd_plateau_yr_") &&
        return "Duration spent on the 773 K univariant serpentine dehydration plateau against 1-D (Nx=$(nx))"
    startswith(id, "dry_core_radius_") &&
        return "Radius of the inner dehydrated core (T > 760 K, X_W < 0.25) against 1-D (Nx=$(nx))"
    startswith(id, "hydrated_outer_radius_") &&
        return "Outer radius of the hydrated serpentine mantle (X_W > 0.25) against 1-D (Nx=$(nx))"
    startswith(id, "water_inventory_drift_") &&
        return "Relative stoichiometric 3-D H2O inventory drift under constant marker mass (Nx=$(nx))"
    startswith(id, "energy_lse_residual_") &&
        return "Scaled discrete temperature-plus-ice-enthalpy residual of the final thermal step (Nx=$(nx))"
    startswith(id, "arr_centre_tfinal_") &&
        return "Median final centre temperature of the water-limited pseudo-Arrhenius kinetic case against 1-D (Nx=$(nx))"
    startswith(id, "arr_tc_rel_l2_") &&
        return "Relative L2 error of telemetry peak temperature rise on the water-limited kinetic case (Nx=$(nx))"
    startswith(id, "arr_dry_core_radius_") &&
        return "Inner dehydrated core radius of the water-limited pseudo-Arrhenius kinetic case against 1-D (Nx=$(nx))"
    startswith(id, "arr_water_inventory_drift_") &&
        return "Relative stoichiometric 3-D H2O drift on the water-limited pseudo-Arrhenius kinetic case (Nx=$(nx))"
    return throw(ArgumentError("Unknown metric id '$id'"))
end

"""
    _format_config_kv(key, v) -> String

Format one `[config]` TOML key-value line for `record_text`.

# Parameters
- `key::String`: Configuration key name.
- `v`: Configuration scalar or vector value.

# Returns
- `String`: Formatted TOML key-value line ending in `\n`.
"""
function _format_config_kv(key::String, v)::String
    v isa Union{AbstractVector,AbstractString,Bool,Integer} &&
        return sprint(TOML.print, Dict(key => v))
    return "$key = $(repr(Float64(v)))\n"
end

"""
    record_text(; id, title, citation, comment, src_commit, config_sha256, summary, keys, metrics) -> String

Render a complete validation record TOML file as a string.

# Returns
- `String`: Rendered TOML validation record text.
"""
function record_text(;
    id, title, citation, comment, src_commit, config_sha256, summary, keys, metrics
)::String
    IHV = ice_hydration_validation_module()
    io = IOBuffer()
    println(io, "# ", comment)
    println(io, "# ", RECORD_NOTE)
    println(
        io,
        "# metadata.src_commit records the latest commit that modified src/ (git log -n 1 --format=%H -- src).",
    )
    println(io)
    println(io, "[metadata]")
    println(io, "id = \"$id\"")
    println(io, "title = \"$title\"")
    println(io, "page = \"validation/ice_hydration.md\"")
    println(io, "src_commit = \"$src_commit\"")
    println(
        io, "timestamp_utc = \"$(Dates.format(now(Dates.UTC), "yyyy-mm-ddTHH:MM:SSZ"))\""
    )
    println(io, "julia_version = \"$(VERSION)\"")
    println(io, "config_sha256 = \"$config_sha256\"")
    println(io, "reference_type = \"1d_fv\"")
    println(io, "reference_citation = \"$citation\"")
    println(io)
    println(io, "[config]")
    for key in keys
        print(io, _format_config_kv(key, summary[key]))
    end
    for m in metrics
        lim = IHV.metric_limit(m.id)
        status = metric_status(
            Float64(m.value), Float64(m.reference), lim.atol, lim.rtol, lim.comparison
        )
        println(io)
        println(io, "[[metrics]]")
        println(io, "id = \"$(m.id)\"")
        println(io, "case = \"$(m.case)\"")
        println(io, "description = \"$(metric_description(m.id))\"")
        println(io, "nx = $(m.nx)")
        @printf(io, "value = %.16e\n", m.value)
        @printf(io, "reference = %.16e\n", m.reference)
        @printf(io, "atol = %.16e\n", lim.atol)
        @printf(io, "rtol = %.16e\n", lim.rtol)
        println(io, "comparison = \"$(lim.comparison)\"")
        println(io, "units = \"$(IHV.metric_units(m.id))\"")
        println(io, "status = \"$status\"")
    end
    return String(take!(io))
end

"""
    _write_validated(text, record_path, default_path) -> Dict{String,Any}

Validate rendered TOML `text`, write it to `record_path`, and synchronize documentation when writing `default_path`.

# Parameters
- `text::String`: Rendered TOML content.
- `record_path::String`: Destination file path.
- `default_path::String`: Canonical repository record path triggering doc-table sync.

# Returns
- `Dict{String,Any}`: Parsed TOML dictionary.

# Raises
- `ErrorException`: If `validate_record_dict` rejects `text`.
"""
function _write_validated(text::String, record_path::String, default_path::String)
    IHV = ice_hydration_validation_module()
    data = TOML.parse(text)
    ok, errs = IHV.PSV.validate_record_dict(
        data; require_doc_pages=false, check_doc_sync=false
    )
    ok || error(
        "Refusing to write invalid validation record to $record_path: " * join(errs, "; "),
    )
    mkpath(dirname(record_path))
    write(record_path, text)
    if abspath(record_path) == abspath(default_path)
        IHV.PSV.update_record_doc_block!(data) ||
            @warn "Documentation page has no record table to update"
    end
    return data
end

"""
    _checked_commit(commit) -> String

Verify that `commit` is a 40-character lowercase hexadecimal SHA-1 string.

# Parameters
- `commit::String`: Candidate git SHA-1 digest.

# Returns
- `String`: Validated `commit`.

# Raises
- `DomainError`: If `commit` is not a 40-character lowercase hexadecimal SHA-1.
"""
function _checked_commit(commit::String)::String
    occursin(r"^[0-9a-f]{40}$", commit) || throw(
        DomainError(
            commit, "src_commit must be a 40-character lowercase hexadecimal SHA-1"
        ),
    )
    return commit
end

"""
    write_ice_hydration_record(record_path=DEFAULT_RECORD_PATH; src_commit=nothing, bench=nothing, accept_physics_change=false) -> NamedTuple

Run (or accept `bench`) and write the `Nx = 65` CI ice-hydration validation record.

# Parameters
- `record_path::String`: Output TOML file path.
- `src_commit::Union{String,Nothing}`: Optional explicit 40-hex `src/` commit SHA.
- `bench`: Optional precomputed benchmark `NamedTuple`.
- `accept_physics_change::Bool`: Whether to overwrite values outside `PHYSICS_REGRESSION_BANDS`.

# Returns
- `NamedTuple`: Benchmark `NamedTuple` written to `record_path`.

# Raises
- `DomainError`: If `record_path` is empty or `src_commit` is malformed.
- `ErrorException`: If regression bands or record schema checks fail.
"""
function write_ice_hydration_record(
    record_path::String=DEFAULT_RECORD_PATH;
    src_commit::Union{String,Nothing}=nothing,
    bench=nothing,
    accept_physics_change::Bool=false,
)
    IHV = ice_hydration_validation_module()
    isempty(record_path) && throw(DomainError(record_path, "Record path must be non-empty"))
    commit = _checked_commit(something(src_commit, last_src_commit()))
    b = bench === nothing ? IHV.evaluate_ice_hydration_benchmark() : bench
    if isfile(record_path) && !accept_physics_change
        ok, errs = IHV.check_physics_regression_bands(b.metrics, record_path)
        ok || error(
            "Refusing to overwrite $record_path without --accept-physics-change: " *
            join(errs, "; "),
        )
    end
    cfg = IHV.make_hydrous_case_config()
    refs = IHV.expected_metric_references(; ref=b.reference)
    metrics = [
        (;
            id,
            case=IHV.CASE_ID,
            nx=IHV.metric_nx(id),
            value=b.metrics[id],
            reference=refs[id],
        ) for id in IHV.EXPECTED_METRIC_IDS
    ]
    text = record_text(;
        id=IHV.RECORD_ID,
        title="Ice, Hydration, and Dehydration Validation",
        citation="One-dimensional spherical finite-volume hydrous planetesimal solver with 273 K pore-ice fusion enthalpy, liquid-water-triggered exothermic serpentinization, and 773 K univariant dehydration (solve_hydrous_sphere in benchmarks/validation_ice_hydration.jl; Wakita & Sekiya 2011; Kimura et al. 2026)",
        comment="Validation record of pore-ice fusion, exothermic silicate hydration, and univariant serpentine dehydration in a 50 km porous planetesimal at Nx = 65. Generated by tools/export_validation_ice_hydration.jl.",
        src_commit=commit,
        config_sha256=IHV.canonical_config_sha256(cfg),
        summary=IHV.expected_config_summary(cfg),
        keys=IHV.PSV.REQUIRED_CONFIG_KEYS[IHV.RECORD_ID],
        metrics,
    )
    _write_validated(text, record_path, DEFAULT_RECORD_PATH)
    return b
end

"""
    read_suite_results(run_dir) -> Dict{String,NamedTuple}

Read `result_<tag>.csv` rows for all entries of `SUITE_CASES` from `run_dir` and check
their energy residuals, 3-D stoichiometric water drifts, and 1-D reference columns.

# Parameters
- `run_dir::String`: Directory containing `header.csv` and `result_<tag>.csv` files.

# Returns
- `Dict{String,NamedTuple}`: Parsed suite run results keyed by `tag`.

# Raises
- `ArgumentError`: If required files are missing, malformed, or fail invariant checks.
"""
function read_suite_results(run_dir::String)
    IHV = ice_hydration_validation_module()
    rows_of(path) = [split(strip(l), ",") for l in eachline(path) if !isempty(strip(l))]
    header_path = joinpath(run_dir, "header.csv")
    isfile(header_path) || throw(ArgumentError("Missing $header_path"))
    header = String.(only(rows_of(header_path)))
    header == collect(IHV.SUITE_RESULT_HEADER) ||
        throw(ArgumentError("$header_path has columns $header"))

    out = Dict{String,NamedTuple}()
    for (tag, case_id, nx, rp, lbox, tf_myr, phi, nst, hmode) in IHV.SUITE_CASES
        path = joinpath(run_dir, "result_$(tag).csv")
        isfile(path) || throw(ArgumentError("Missing $path"))
        rows = rows_of(path)
        (length(rows) == 1 && length(rows[1]) == length(header)) ||
            throw(ArgumentError("$path must hold 1 row of $(length(header)) fields"))
        row = rows[1]
        col(name) = row[findfirst(==(name), header)]
        num(name) = parse(Float64, col(name))
        e_res = num("energy_res")
        w_d = num("water_drift")
        s_d = num("silicate_drift")
        pfx = hmode == 2 ? "arr_" : ""
        tc_id = "$(pfx)centre_tfinal_nx$(nx)"
        rd_id = "$(pfx)dry_core_radius_nx$(nx)"
        refs_ok =
            isapprox(num("T_centre_ref"), IHV.suite_reference_value(tc_id); rtol=1.0e-11) &&
            isapprox(num("r_dry_ref"), IHV.suite_reference_value(rd_id); rtol=1.0e-11)
        matches =
            col("tag") == tag &&
            col("case_id") == case_id &&
            parse(Int, col("Nx")) == nx &&
            isapprox(num("R_planet_m"), rp; rtol=1.0e-12) &&
            isapprox(num("t_form_myr"), tf_myr; rtol=1.0e-12) &&
            isapprox(num("phi_init"), phi; rtol=1.0e-12) &&
            parse(Int, col("n_steps")) == nst &&
            parse(Int, col("hydration_mode")) == hmode &&
            isapprox(num("dx"), lbox / (nx - 1); rtol=1.0e-12) &&
            isfinite(e_res) &&
            0.0 <= e_res <= IHV.ENERGY_RESIDUAL_LIMIT &&
            isfinite(w_d) &&
            0.0 <= w_d <= IHV.WATER_DRIFT_LIMIT &&
            isfinite(s_d) &&
            0.0 <= s_d <= IHV.WATER_DRIFT_LIMIT &&
            refs_ok
        matches || throw(ArgumentError("$path does not match suite case '$tag'"))
        out[tag] = (;
            T_centre=num("T_centre"),
            tc_rel_l2=num("tc_rel_l2"),
            ice_plateau_yr=num("ice_plateau_yr"),
            dehyd_plateau_yr=num("dehyd_plateau_yr"),
            r_dry=num("r_dry"),
            r_hyd=num("r_hyd"),
            water_drift=w_d,
        )
    end
    return out
end

"""
    write_suite_record(run_dir; record_path=DEFAULT_SUITE_RECORD_PATH, src_commit=nothing) -> Dict{String,Any}

Write `ice_hydration_suite.toml` from `run_dir`.

# Parameters
- `run_dir::String`: Directory containing suite CSV outputs.
- `record_path::String`: Output TOML file path.
- `src_commit::Union{String,Nothing}`: Optional explicit 40-hex `src/` commit SHA.

# Returns
- `Dict{String,Any}`: Parsed TOML dictionary written to `record_path`.

# Raises
- `DomainError`: If `record_path` is empty or `src_commit` is malformed.
- `ArgumentError`: If CSV inputs fail `read_suite_results`.
- `ErrorException`: If pinned references or record schema checks fail.
"""
function write_suite_record(
    run_dir::String;
    record_path::String=DEFAULT_SUITE_RECORD_PATH,
    src_commit::Union{String,Nothing}=nothing,
)
    IHV = ice_hydration_validation_module()
    isempty(record_path) && throw(DomainError(record_path, "Record path must be non-empty"))
    commit = _checked_commit(something(src_commit, last_src_commit()))
    res = read_suite_results(run_dir)
    live_refs = IHV.expected_suite_references()
    for (id, pinned) in IHV.SUITE_REFERENCE_VALUES
        isapprox(live_refs[id], pinned; rtol=1.0e-12, atol=0.0) ||
            error("Suite reference '$id' recomputed $(live_refs[id]) != pinned $pinned")
    end
    h129 = res["hydrous_nx129"]
    a65 = res["arrhenius_nx65"]
    a129 = res["arrhenius_nx129"]
    val_map = Dict{String,Float64}(
        "centre_tfinal_nx129" => h129.T_centre,
        "tc_rel_l2_nx129" => h129.tc_rel_l2,
        "ice_plateau_yr_nx129" => h129.ice_plateau_yr,
        "dehyd_plateau_yr_nx129" => h129.dehyd_plateau_yr,
        "dry_core_radius_nx129" => h129.r_dry,
        "hydrated_outer_radius_nx129" => h129.r_hyd,
        "water_inventory_drift_nx129" => h129.water_drift,
        "arr_centre_tfinal_nx65" => a65.T_centre,
        "arr_tc_rel_l2_nx65" => a65.tc_rel_l2,
        "arr_dry_core_radius_nx65" => a65.r_dry,
        "arr_water_inventory_drift_nx65" => a65.water_drift,
        "arr_centre_tfinal_nx129" => a129.T_centre,
        "arr_tc_rel_l2_nx129" => a129.tc_rel_l2,
        "arr_dry_core_radius_nx129" => a129.r_dry,
        "arr_water_inventory_drift_nx129" => a129.water_drift,
    )
    metrics = [
        (;
            id, case=case_id, nx, value=val_map[id], reference=IHV.suite_reference_value(id)
        ) for (id, _, case_id, nx) in IHV.SUITE_METRIC_SPECS
    ]
    text = record_text(;
        id=IHV.SUITE_RECORD_ID,
        title="Ice, Hydration, and Dehydration Suite Validation",
        citation="One-dimensional spherical finite-volume hydrous planetesimal reference for grid convergence (Nx = 129) and water-limited pseudo-Arrhenius hydration kinetics (Nx = 65 and 129) in benchmarks/validation_ice_hydration.jl",
        comment="Validation record of hydrous planetesimal grid convergence (Nx = 129) and water-limited pseudo-Arrhenius hydration kinetics (Nx = 65, 129). Generated by tools/export_validation_ice_hydration.jl from scripts/run_validation_ice_hydration.jl.",
        src_commit=commit,
        config_sha256=IHV.suite_config_sha256(),
        summary=IHV.expected_suite_config_summary(),
        keys=IHV.PSV.REQUIRED_CONFIG_KEYS[IHV.SUITE_RECORD_ID],
        metrics,
    )
    return _write_validated(text, record_path, DEFAULT_SUITE_RECORD_PATH)
end

"""
    run_export_cli(args=ARGS; src_commit=nothing, bench=nothing, check_clean_tree=true, dirty_status=nothing, repo_root=normpath(joinpath(@__DIR__, ".."))) -> Int

Command-line entry point for exporting CI and suite ice-hydration validation records.

# Parameters
- `args::Vector{String}`: CLI argument vector.
- `src_commit::Union{String,Nothing}`: Optional explicit 40-hex `src/` commit SHA.
- `bench`: Optional precomputed benchmark `NamedTuple`.
- `check_clean_tree::Bool`: Whether to refuse export when `src/`, `benchmarks/`, or `tools/` is dirty.
- `dirty_status::Union{String,Nothing}`: Optional injected git status string for testing.
- `repo_root::String`: Repository root directory.

# Returns
- `Int`: Exit status (`0` success, `1` validation/dirty refusal, `2` CLI usage error).

# Raises
- `DomainError`: Re-thrown when `record_path` or `src_commit` violates domain contracts.
"""
function run_export_cli(
    args::Vector{String}=ARGS;
    src_commit::Union{String,Nothing}=nothing,
    bench=nothing,
    check_clean_tree::Bool=true,
    dirty_status::Union{String,Nothing}=nothing,
    repo_root::String=normpath(joinpath(@__DIR__, "..")),
)::Int
    usage = "Usage: julia --project=. tools/export_validation_ice_hydration.jl [--accept-physics-change] [record_path] | --suite <run_dir> [record_path]"
    accept, suite_dir, record_path = false, nothing, nothing
    i = 1
    while i <= length(args)
        a = args[i]
        if a == "--accept-physics-change"
            accept = true
        elseif a == "--suite" && i < length(args) && suite_dir === nothing
            suite_dir = args[i + 1]
            i += 1
        elseif startswith(a, "-") || record_path !== nothing
            println(stderr, usage)
            return 2
        else
            record_path = a
        end
        i += 1
    end
    if accept && suite_dir !== nothing
        println(stderr, usage)
        return 2
    end
    default = suite_dir === nothing ? DEFAULT_RECORD_PATH : DEFAULT_SUITE_RECORD_PATH
    record_path = something(record_path, default)
    try
        if check_clean_tree
            ok, dirty = if dirty_status === nothing
                rel = relpath(record_path, repo_root)
                check_clean_source_tree(repo_root; record=rel)
            else
                (isempty(strip(dirty_status)), String(strip(dirty_status)))
            end
            if !ok
                println(
                    stderr,
                    "Refusing to export validation record with uncommitted changes in src/, benchmarks/ or tools/:\n$dirty",
                )
                return 1
            end
        end
        commit = something(src_commit, last_src_commit(repo_root))
        if suite_dir === nothing
            write_ice_hydration_record(
                record_path; src_commit=commit, bench, accept_physics_change=accept
            )
        else
            write_suite_record(suite_dir; record_path, src_commit=commit)
        end
        println("Wrote $record_path")
        return 0
    catch err
        (err isa DomainError || err isa InterruptException) && rethrow()
        println(stderr, sprint(showerror, err, catch_backtrace()))
        return 1
    end
end

end # module IceHydrationExport

if abspath(PROGRAM_FILE) == @__FILE__
    include(joinpath(@__DIR__, "..", "benchmarks", "validation_ice_hydration.jl"))
    exit(Base.invokelatest(IceHydrationExport.run_export_cli, ARGS))
end
