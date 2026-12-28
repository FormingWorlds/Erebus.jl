#!/usr/bin/env julia
# Export the core-formation CI record and multi-case suite record.
# Usage: julia --project=. tools/export_validation_core_formation.jl [--accept-physics-change] [record_path] | --suite <run_dir> [record_path]

isdefined(@__MODULE__, :PorousShellExport) ||
    include(joinpath(@__DIR__, "export_validation_porous_shell.jl"))

module CoreFormationExport

using Dates
using Printf
using TOML
using ..PorousShellExport: check_clean_source_tree, last_src_commit, metric_status

const DEFAULT_RECORD_PATH = normpath(
    joinpath(@__DIR__, "..", "benchmarks", "records", "core_formation.toml")
)
const DEFAULT_SUITE_RECORD_PATH = normpath(
    joinpath(@__DIR__, "..", "benchmarks", "records", "core_formation_suite.toml")
)
const RECORD_NOTE = "Core radius, half-core growth time, depleted mantle iron fraction, and centre peak temperature separate percolation and magma-ocean rain-out from unsegregated and throttled controls."

"""
    core_formation_validation_module(hosts=(parentmodule(@__MODULE__), Main)) -> Module

Return the `CoreFormationValidation` module of the first module in `hosts`.
"""
function core_formation_validation_module(
    hosts::Tuple=(parentmodule(@__MODULE__), Main)
)::Module
    for host in hosts
        if Base.invokelatest(isdefined, host, :CoreFormationValidation)
            return Base.invokelatest(getfield, host, :CoreFormationValidation)
        end
    end
    return error(
        "CoreFormationValidation is not loaded; include benchmarks/validation_core_formation.jl first",
    )
end

"""
    _band_km_label(band) -> String

Format radial band `band` [m] as `"[r_lo, r_hi] km"`.
"""
function _band_km_label(band::Tuple{Float64,Float64})::String
    fmt(m::Float64) =
        if isinteger(m / 1000.0)
            string(Int(round(m / 1000.0)))
        else
            string(round(m / 1000.0; digits=2))
        end
    return "[$(fmt(band[1])), $(fmt(band[2]))] km"
end

"""
    metric_description(id) -> String

Return the human-readable description of a metric id for the core-formation records.
"""
function metric_description(id::AbstractString)::String
    CFV = core_formation_validation_module()
    startswith(id, "enthalpy_residual_") &&
        return "Relative thermal-step latent-heat enthalpy residual of the 1-D spherical reference"
    nx = CFV.metric_nx(id)
    startswith(id, "core_radius_") &&
        return "Volume-equivalent 3-D core radius against the 1-D percolation reference (Nx=$(nx))"
    startswith(id, "core_t50_yr_") &&
        return "Time after formation to reach half of the final 1-D core radius (Nx=$(nx))"
    startswith(id, "depleted_mantle_xfe_") &&
        return "Mean binned bulk metal volume fraction in the depleted percolation shell $(_band_km_label(CFV.DEPLETED_BAND_PERC_M)) (Nx=$(nx))"
    startswith(id, "centre_tmax_") &&
        return "Median peak temperature of rock markers in the centre bin against the 1-D peak temperature (Nx=$(nx))"
    startswith(id, "tmax_rel_l2_hot_") &&
        return "Relative L2 error of the binned peak temperature rise where 1-D peak temperature is at least 1100 K (Nx=$(nx))"
    startswith(id, "porous_shell_depth_") &&
        return "Median unsintered porous shell depth against the 1-D shell depth (Nx=$(nx))"
    startswith(id, "iron_inventory_drift_") &&
        return "Relative end-to-start drift of the 3-D planetesimal iron volume inventory (Nx=$(nx))"
    startswith(id, "rainout_iron_inventory_drift_") &&
        return "Relative end-to-start drift of the 3-D planetesimal iron volume inventory on rain-out (Nx=$(nx))"
    startswith(id, "energy_lse_residual_") &&
        return "Scaled energy residual of the last thermal step (Nx=$(nx))"
    startswith(id, "rainout_core_radius_") &&
        return "Volume-equivalent 3-D core radius of the magma-ocean rain-out case against 1-D (Nx=$(nx))"
    startswith(id, "rainout_depleted_xfe_") &&
        return "Mean binned residual metal fraction in the molten magma-ocean shell $(_band_km_label(CFV.DEPLETED_BAND_RAINOUT_M)) (Nx=$(nx))"
    startswith(id, "rainout_centre_tmax_") &&
        return "Median centre peak temperature of the magma-ocean rain-out case against 1-D (Nx=$(nx))"
    startswith(id, "rainout_centre_tend_") &&
        return "Centre temperature at the end of the magma-ocean rain-out case against 1-D (Nx=$(nx))"
    return throw(ArgumentError("unknown metric id '$id'"))
end

"""
    _format_config_kv(key, v) -> String

Format one `[config]` TOML key-value line for `record_text`.
"""
function _format_config_kv(key::String, v)::String
    v isa Union{AbstractVector,AbstractString,Bool,Integer} &&
        return sprint(TOML.print, Dict(key => v))
    return "$key = $(repr(Float64(v)))\n"
end

"""
    record_text(; id, title, citation, comment, src_commit, config_sha256, summary, keys, metrics, d_shell_ref=400.0) -> String

Render a complete validation record TOML file as a string.
"""
function record_text(;
    id,
    title,
    citation,
    comment,
    src_commit,
    config_sha256,
    summary,
    keys,
    metrics,
    d_shell_ref::Float64=400.0,
)::String
    CFV = core_formation_validation_module()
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
    println(io, "page = \"validation/core_formation.md\"")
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
        lim = CFV.metric_limit(m.id; d_shell_ref)
        status = metric_status(
            Float64(m.value), Float64(m.reference), lim.atol, lim.rtol, lim.comparison
        )
        reason = CFV.PSV.known_failure(id, m.id)
        reason !== nothing && status == "FAIL" && (status = "KNOWN FAIL")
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
        println(io, "units = \"$(CFV.metric_units(m.id))\"")
        println(io, "status = \"$status\"")
        status == "KNOWN FAIL" && println(io, "known_failure = \"$reason\"")
    end
    return String(take!(io))
end

"""
    _write_validated(text, record_path, default_path) -> Dict{String,Any}

Validate rendered TOML `text`, write it to `record_path`, and synchronize documentation when writing `default_path`.
"""
function _write_validated(text::String, record_path::String, default_path::String)
    CFV = core_formation_validation_module()
    data = TOML.parse(text)
    ok, errs = CFV.PSV.validate_record_dict(
        data; require_doc_pages=false, check_doc_sync=false
    )
    ok || error(
        "Refusing to write invalid validation record to $record_path: " * join(errs, "; "),
    )
    mkpath(dirname(record_path))
    write(record_path, text)
    if abspath(record_path) == abspath(default_path)
        CFV.PSV.update_record_doc_block!(data) ||
            @warn "Documentation page has no record table to update"
    end
    return data
end

"""
    _checked_commit(commit) -> String

Verify that `commit` is a 40-character lowercase hexadecimal SHA-1 string.

Raises
------
DomainError
    If `commit` is malformed.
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
    write_core_formation_record(record_path=DEFAULT_RECORD_PATH; src_commit=nothing, bench=nothing, accept_physics_change=false) -> NamedTuple

Run (or accept `bench`) and write the `Nx = 65` CI core-formation validation record.
"""
function write_core_formation_record(
    record_path::String=DEFAULT_RECORD_PATH;
    src_commit::Union{String,Nothing}=nothing,
    bench=nothing,
    accept_physics_change::Bool=false,
)
    CFV = core_formation_validation_module()
    isempty(record_path) && throw(DomainError(record_path, "Record path must be non-empty"))
    commit = _checked_commit(something(src_commit, last_src_commit()))
    b = bench === nothing ? CFV.evaluate_core_formation_benchmark() : bench
    if isfile(record_path) && !accept_physics_change
        ok, errs = CFV.check_physics_regression_bands(b.metrics, record_path)
        ok || error(
            "Refusing to overwrite $record_path without --accept-physics-change: " *
            join(errs, "; "),
        )
    end
    cfg = CFV.make_percolation_case_config()
    refs = CFV.expected_metric_references(; ref=b.reference)
    d_sh_ref = refs["porous_shell_depth_nx65"]
    metrics = [
        (;
            id,
            case=CFV.CASE_ID,
            nx=CFV.metric_nx(id),
            value=b.metrics[id],
            reference=refs[id],
        ) for id in CFV.EXPECTED_METRIC_IDS
    ]
    text = record_text(;
        id=CFV.RECORD_ID,
        title="Core Formation Validation",
        citation="One-dimensional spherical finite-volume coupled reference with dry porosity sintering, 26Al heating, metal eutectic latent heat, Kozeny-Carman percolation, and hindered Stokes settling (solve_core_formation_sphere in benchmarks/validation_core_formation.jl)",
        comment="Validation record of percolation-driven iron core formation in a porous planetesimal at Nx = 65. Generated by tools/export_validation_core_formation.jl.",
        src_commit=commit,
        config_sha256=CFV.canonical_config_sha256(cfg),
        summary=CFV.expected_config_summary(cfg),
        keys=CFV.PSV.REQUIRED_CONFIG_KEYS[CFV.RECORD_ID],
        metrics,
        d_shell_ref=d_sh_ref,
    )
    _write_validated(text, record_path, DEFAULT_RECORD_PATH)
    return b
end

"""
    read_suite_results(run_dir) -> Dict{String,NamedTuple}

Read `result_<tag>.csv` rows for all entries of `SUITE_CASES` from `run_dir` and check
their energy residuals, 3-D iron conservation drifts, and 1-D reference columns.
"""
function read_suite_results(run_dir::String)
    CFV = core_formation_validation_module()
    rows_of(path) = [split(strip(l), ",") for l in eachline(path) if !isempty(strip(l))]
    header_path = joinpath(run_dir, "header.csv")
    isfile(header_path) || throw(ArgumentError("missing $header_path"))
    header = String.(only(rows_of(header_path)))
    header == collect(CFV.SUITE_RESULT_HEADER) ||
        throw(ArgumentError("$header_path has columns $header"))

    out = Dict{String,NamedTuple}()
    for (tag, case_id, nx, rp, lbox, tf_myr, _, nst) in CFV.SUITE_CASES
        path = joinpath(run_dir, "result_$(tag).csv")
        isfile(path) || throw(ArgumentError("missing $path"))
        rows = rows_of(path)
        (length(rows) == 1 && length(rows[1]) == length(header)) ||
            throw(ArgumentError("$path must hold 1 row of $(length(header)) fields"))
        row = rows[1]
        col(name) = row[findfirst(==(name), header)]
        num(name) = parse(Float64, col(name))
        e_res = num("energy_res")
        fe_d = num("iron_drift")
        is_rain = startswith(tag, "rainout_")
        d_lim = is_rain ? CFV.RAINOUT_IRON_DRIFT_LIMIT : CFV.IRON_DRIFT_LIMIT
        rc_id = is_rain ? "rainout_core_radius_nx$(nx)" : "core_radius_nx$(nx)"
        tc_id = is_rain ? "rainout_centre_tend_nx$(nx)" : "centre_tmax_nx$(nx)"
        tc_col = is_rain ? "T_centre_end_ref" : "T_centre_ref"
        # A case without an iron metric in the suite can leave the drift out of its row (NaN), but a
        # drift or residual that the row holds must meet its limit
        has_drift = any(
            sp -> sp[2] == tag && occursin("iron_inventory_drift", sp[1]),
            CFV.SUITE_METRIC_SPECS,
        )
        refs_ok =
            isapprox(num("rcore_ref"), CFV.suite_reference_value(rc_id); rtol=1.0e-11) &&
            isapprox(num(tc_col), CFV.suite_reference_value(tc_id); rtol=1.0e-11) &&
            (
                is_rain || (
                    isapprox(
                        num("core_t50_yr_ref"),
                        CFV.suite_reference_value("core_t50_yr_nx$(nx)");
                        rtol=1.0e-11,
                    ) && isapprox(
                        num("depleted_xfe_ref"),
                        CFV.suite_reference_value("depleted_mantle_xfe_nx$(nx)");
                        rtol=1.0e-11,
                    )
                )
            )
        matches =
            col("tag") == tag &&
            col("case_id") == case_id &&
            parse(Int, col("Nx")) == nx &&
            isapprox(num("R_planet_m"), rp; rtol=1.0e-12) &&
            isapprox(num("t_form_myr"), tf_myr; rtol=1.0e-12) &&
            parse(Int, col("n_steps")) == nst &&
            isapprox(num("dx"), lbox / (nx - 1); rtol=1.0e-12) &&
            ((!has_drift && isnan(e_res)) || 0.0 <= e_res <= CFV.ENERGY_RESIDUAL_LIMIT) &&
            ((!has_drift && isnan(fe_d)) || 0.0 <= fe_d <= d_lim) &&
            refs_ok
        matches || throw(ArgumentError("$path does not match suite case '$tag'"))
        out[tag] = (;
            rcore=num("rcore"),
            rcore_ref=num("rcore_ref"),
            core_t50_yr=num("core_t50_yr"),
            core_t50_yr_ref=num("core_t50_yr_ref"),
            depleted_xfe=num("depleted_xfe"),
            depleted_xfe_ref=num("depleted_xfe_ref"),
            T_centre=num("T_centre"),
            T_centre_ref=num("T_centre_ref"),
            T_centre_end=num("T_centre_end"),
            tmax_rel_l2=num("tmax_rel_l2"),
            iron_drift=fe_d,
        )
    end
    return out
end

"""
    write_suite_record(run_dir; record_path=DEFAULT_SUITE_RECORD_PATH, src_commit=nothing) -> Dict{String,Any}

Write `core_formation_suite.toml` from `run_dir`.
"""
function write_suite_record(
    run_dir::String;
    record_path::String=DEFAULT_SUITE_RECORD_PATH,
    src_commit::Union{String,Nothing}=nothing,
)
    CFV = core_formation_validation_module()
    isempty(record_path) && throw(DomainError(record_path, "Record path must be non-empty"))
    commit = _checked_commit(something(src_commit, last_src_commit()))
    res = read_suite_results(run_dir)
    live_refs = CFV.expected_suite_references()
    for (id, pinned) in CFV.SUITE_REFERENCE_VALUES
        isapprox(live_refs[id], pinned; rtol=1.0e-12, atol=0.0) || error(
            "Suite reference '$id' recomputed $(live_refs[id]) != pinned $pinned; update SUITE_REFERENCE_VALUES",
        )
    end
    p129 = res["perc_nx129"]
    r65 = res["rainout_nx65"]
    r129 = res["rainout_nx129"]
    val_map = Dict{String,Float64}(
        "core_radius_nx129" => p129.rcore,
        "core_t50_yr_nx129" => p129.core_t50_yr,
        "depleted_mantle_xfe_nx129" => p129.depleted_xfe,
        "centre_tmax_nx129" => p129.T_centre,
        "tmax_rel_l2_hot_nx129" => p129.tmax_rel_l2,
        "iron_inventory_drift_nx129" => p129.iron_drift,
        "rainout_core_radius_nx65" => r65.rcore,
        "rainout_depleted_xfe_nx65" => r65.depleted_xfe,
        "rainout_centre_tmax_nx65" => r65.T_centre,
        "rainout_centre_tend_nx65" => r65.T_centre_end,
        "rainout_iron_inventory_drift_nx65" => r65.iron_drift,
        "rainout_core_radius_nx129" => r129.rcore,
        "rainout_centre_tend_nx129" => r129.T_centre_end,
    )
    metrics = [
        (;
            id, case=case_id, nx, value=val_map[id], reference=CFV.suite_reference_value(id)
        ) for (id, _, case_id, nx) in CFV.SUITE_METRIC_SPECS
    ]
    text = record_text(;
        id=CFV.SUITE_RECORD_ID,
        title="Core Formation Suite Validation",
        citation="One-dimensional spherical finite-volume coupled reference for percolation (R_p = 20 km, Nx = 129) and magma-ocean rain-out (R_p = 50 km, Nx = 65 and 129) in benchmarks/validation_core_formation.jl",
        comment="Validation record of core-formation grid convergence (Nx = 129) and magma-ocean rain-out (Nx = 65, 129). Generated by tools/export_validation_core_formation.jl from scripts/run_validation_core_formation.jl.",
        src_commit=commit,
        config_sha256=CFV.suite_config_sha256(),
        summary=CFV.expected_suite_config_summary(),
        keys=CFV.PSV.REQUIRED_CONFIG_KEYS[CFV.SUITE_RECORD_ID],
        metrics,
    )
    return _write_validated(text, record_path, DEFAULT_SUITE_RECORD_PATH)
end

"""
    run_export_cli(args=ARGS; src_commit=nothing, bench=nothing, check_clean_tree=true, dirty_status=nothing, repo_root=normpath(joinpath(@__DIR__, ".."))) -> Int

Command-line entry point for exporting CI and suite core-formation validation records.
"""
function run_export_cli(
    args::Vector{String}=ARGS;
    src_commit::Union{String,Nothing}=nothing,
    bench=nothing,
    check_clean_tree::Bool=true,
    dirty_status::Union{String,Nothing}=nothing,
    repo_root::String=normpath(joinpath(@__DIR__, "..")),
)::Int
    usage = "Usage: julia --project=. tools/export_validation_core_formation.jl [--accept-physics-change] [record_path] | --suite <run_dir> [record_path]"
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
            write_core_formation_record(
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

end # module CoreFormationExport

if abspath(PROGRAM_FILE) == @__FILE__
    include(joinpath(@__DIR__, "..", "benchmarks", "validation_core_formation.jl"))
    exit(Base.invokelatest(CoreFormationExport.run_export_cli, ARGS))
end
