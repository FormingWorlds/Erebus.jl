#!/usr/bin/env julia
# Export the hydrothermal-flow CI validation record and multi-case suite record.
# Usage: julia --project=. tools/export_validation_hydrothermal_flow.jl [--accept-physics-change] [record_path] | --suite <run_dir> [record_path]

isdefined(@__MODULE__, :PorousShellExport) ||
    include(joinpath(@__DIR__, "export_validation_porous_shell.jl"))

module HydrothermalFlowExport

using Dates
using Printf
using TOML
using ..PorousShellExport: check_clean_source_tree, last_src_commit, metric_status

const DEFAULT_RECORD_PATH = normpath(
    joinpath(@__DIR__, "..", "benchmarks", "records", "hydrothermal_flow.toml")
)
const DEFAULT_SUITE_RECORD_PATH = normpath(
    joinpath(@__DIR__, "..", "benchmarks", "records", "hydrothermal_flow_suite.toml")
)
const RECORD_NOTE = "Rayleigh-Darcy onset eigenvalues, subcritical vs supercritical core cooling and Darcy circulation, 3-D spherical fluid heat-advection conservation, chondritic 26Al permeability sweeps across 1e-13 m^2, and 3-arm spherical cell-flow geometry comparisons separate coupled hydrothermal flow from defective-operator controls."

const _SWEEP_PERM_TEXT = Dict(
    "k1e15" => "1e-15",
    "k1e14" => "1e-14",
    "k1e13" => "1e-13",
    "k3e13" => "3e-13",
    "k1e12" => "1e-12",
)

"""
    hydrothermal_flow_validation_module(hosts=(parentmodule(@__MODULE__), Main)) -> Module

Return the `HydrothermalFlowValidation` module of the first module in `hosts`.

# Parameters
- `hosts::Tuple`: Candidate parent modules inspected in order.

# Returns
- `Module`: Loaded `HydrothermalFlowValidation` module.

# Raises
- `ErrorException`: If `HydrothermalFlowValidation` is not defined in any candidate module.
"""
function hydrothermal_flow_validation_module(
    hosts::Tuple=(parentmodule(@__MODULE__), Main)
)::Module
    for host in hosts
        if Base.invokelatest(isdefined, host, :HydrothermalFlowValidation)
            return Base.invokelatest(getfield, host, :HydrothermalFlowValidation)
        end
    end
    return error(
        "HydrothermalFlowValidation is not loaded; include benchmarks/validation_hydrothermal_flow.jl first",
    )
end

"""
    metric_description(id) -> String

Return the human-readable description of a metric id for the hydrothermal-flow records.

# Parameters
- `id::AbstractString`: Metric identifier string.

# Returns
- `String`: Human-readable metric description.

# Raises
- `ArgumentError`: If `id` is unknown.
"""
function metric_description(id::AbstractString)::String
    HFV = hydrothermal_flow_validation_module()
    id == "rac_slice_m2_sturm_liouville" &&
        return "Richardson-extrapolated Sturm-Liouville quadrupole m=2 critical Rayleigh-Darcy eigenvalue of the spherical slice against the exact Bessel zero"
    nx = HFV.metric_nx(id)
    startswith(id, "sub_core_tfinal_") &&
        return "3-D spherical core-mean temperature (r <= 0.15 R_p) of the subcritical Ra = 45 case against the 2-D polar solver (Nx=$(nx))"
    startswith(id, "sub_nusselt_core_") &&
        return "Core convective Nusselt number of the subcritical Ra = 45 case against pure conduction Nu = 1 (Nx=$(nx))"
    startswith(id, "sub_qrms_3d_") &&
        return "3-D spherical root-mean-square Darcy velocity of the subcritical Ra = 45 case (Nx=$(nx))"
    startswith(id, "sup_core_tfinal_") &&
        return "3-D spherical core-mean temperature (r <= 0.15 R_p) of the supercritical Ra = 250 case against the 2-D polar solver (Nx=$(nx))"
    startswith(id, "sup_tmean3d_") &&
        return "3-D spherical volume-mean temperature of the supercritical Ra = 250 case against the 2-D polar solver (Nx=$(nx))"
    startswith(id, "sup_nusselt_core_") &&
        return "Core convective Nusselt number of the supercritical Ra = 250 case against the 2-D polar solver (Nx=$(nx))"
    startswith(id, "sup_qrms_3d_") &&
        return "3-D spherical root-mean-square Darcy velocity of the supercritical Ra = 250 case against the 2-D polar solver (Nx=$(nx))"
    startswith(id, "sup_adv_power_residual_") &&
        return "Normalized 3-D spherical fluid heat-advection power residual of the supercritical Ra = 250 case (Nx=$(nx))"
    startswith(id, "sup_surface_q_leak_") &&
        return "Mean Darcy speed across the sealed outer surface r = R_p at Ra = 250 (Nx=$(nx))"
    startswith(id, "sup_water_mass_drift_") &&
        return "Relative 3-D spherical pore-water mass drift on rock markers under suppressed compaction over 6.0 Myr at Ra = 250 (Nx=$(nx))"
    startswith(id, "sup_thermal_lse_residual_") &&
        return "Scaled discrete thermal linear-system residual of the final step at Ra = 250 (Nx=$(nx))"
    if startswith(id, "sweep_tcore_") ||
        startswith(id, "sweep_qrms_") ||
        startswith(id, "sweep_lid_m_")
        parts = split(id, '_')
        perm_key = startswith(id, "sweep_lid_m_") ? String(parts[4]) : String(parts[3])
        perm_str = get(_SWEEP_PERM_TEXT, perm_key, "")
        isempty(perm_str) && throw(ArgumentError("Unknown metric id '$id'"))
        startswith(id, "sweep_tcore_") &&
            return "3-D spherical core-mean temperature at 2.95 Myr in the 26Al chondritic sweep at k0 = $(perm_str) m^2 against the 2-D polar solver (Nx=$(nx))"
        startswith(id, "sweep_lid_m_") &&
            return "Frozen outer lid thickness above 273 K at 2.95 Myr in the 26Al chondritic sweep at k0 = $(perm_str) m^2 against the 2-D polar solver (Nx=$(nx))"
        return "3-D spherical root-mean-square Darcy velocity at 2.95 Myr in the 26Al chondritic sweep at k0 = $(perm_str) m^2 (Nx=$(nx))"
    end
    startswith(id, "geom_disk_tcore_mean_") &&
        return "Three-seed mean core temperature of the 2-D disk arm (spherical_metric=false, spherical_flow=false) at Ra = 300 against the 2-D polar solver (Nx=$(nx))"
    startswith(id, "geom_thermal_tcore_mean_") &&
        return "Three-seed mean core temperature of the thermal-metric-only arm (spherical_metric=true, spherical_flow=false) at Ra = 300 against the 2-D polar solver (Nx=$(nx))"
    startswith(id, "geom_slice_tcore_mean_") &&
        return "Three-seed mean core temperature of the full spherical-slice arm (spherical_metric=true, spherical_flow=true) at Ra = 300 against the 2-D polar solver (Nx=$(nx))"
    startswith(id, "geom_slice_tmean3d_mean_") &&
        return "Three-seed mean 3-D spherical volume-averaged temperature of the full spherical-slice arm at Ra = 300 against the 2-D polar solver (Nx=$(nx))"
    startswith(id, "geom_slice_tmean2d_mean_") &&
        return "Three-seed mean unweighted 2-D slice-averaged temperature of the full spherical-slice arm at Ra = 300 against the 2-D polar solver (Nx=$(nx))"
    startswith(id, "geom_slice_qrms_mean_") &&
        return "Three-seed mean 3-D spherical root-mean-square Darcy velocity of the full spherical-slice arm at Ra = 300 against the 2-D polar solver (Nx=$(nx))"
    startswith(id, "geom_slice_seed_spread_tcore_") &&
        return "Peak-to-trough spread across seeds {42, 43, 44} of the core temperature in the full spherical-slice arm at Ra = 300 (Nx=$(nx))"
    startswith(id, "geom_slice_adv_res_mean_") &&
        return "Three-seed mean normalized 3-D spherical fluid heat-advection power residual in the full spherical-slice arm at Ra = 300 (Nx=$(nx))"
    startswith(id, "geom_thermal_adv_res_mean_") &&
        return "Three-seed mean normalized 3-D spherical fluid heat-advection power residual in the thermal-metric-only arm at Ra = 300 (Nx=$(nx))"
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
    HFV = hydrothermal_flow_validation_module()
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
    println(io, "page = \"validation/hydrothermal_flow.md\"")
    println(io, "src_commit = \"$src_commit\"")
    println(
        io, "timestamp_utc = \"$(Dates.format(now(Dates.UTC), "yyyy-mm-ddTHH:MM:SSZ"))\""
    )
    println(io, "julia_version = \"$(VERSION)\"")
    println(io, "config_sha256 = \"$config_sha256\"")
    println(io, "reference_type = \"2d_polar_fv\"")
    println(io, "reference_citation = \"$citation\"")
    println(io)
    println(io, "[config]")
    for key in keys
        print(io, _format_config_kv(key, summary[key]))
    end
    for m in metrics
        lim = HFV.metric_limit(m.id)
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
        println(io, "units = \"$(HFV.metric_units(m.id))\"")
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
    HFV = hydrothermal_flow_validation_module()
    data = TOML.parse(text)
    ok, errs = HFV.PSV.validate_record_dict(
        data; require_doc_pages=false, check_doc_sync=false
    )
    ok || error(
        "Refusing to write invalid validation record to $record_path: " * join(errs, "; "),
    )
    mkpath(dirname(record_path))
    write(record_path, text)
    if abspath(record_path) == abspath(default_path)
        HFV.PSV.update_record_doc_block!(data) ||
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
    write_hydrothermal_flow_record(record_path=DEFAULT_RECORD_PATH; src_commit=nothing, bench=nothing, accept_physics_change=false) -> NamedTuple

Run (or accept `bench`) and write the `Nx = 65` CI hydrothermal-flow validation record.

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
function write_hydrothermal_flow_record(
    record_path::String=DEFAULT_RECORD_PATH;
    src_commit::Union{String,Nothing}=nothing,
    bench=nothing,
    accept_physics_change::Bool=false,
)
    HFV = hydrothermal_flow_validation_module()
    isempty(record_path) && throw(DomainError(record_path, "Record path must be non-empty"))
    commit = _checked_commit(something(src_commit, last_src_commit()))
    b = bench === nothing ? HFV.evaluate_hydrothermal_flow_benchmark() : bench
    if isfile(record_path) && !accept_physics_change
        ok, errs = HFV.check_physics_regression_bands(b.metrics, record_path)
        ok || error(
            "Refusing to overwrite $record_path without --accept-physics-change: " *
            join(errs, "; "),
        )
    end
    cfg = HFV.make_boussinesq_case_config()
    refs = hasproperty(b, :references) ? b.references : HFV.expected_metric_references()
    metrics = [
        (;
            id,
            case=HFV.CASE_ID,
            nx=HFV.metric_nx(id),
            value=b.metrics[id],
            reference=refs[id],
        ) for id in HFV.EXPECTED_METRIC_IDS
    ]
    text = record_text(;
        id=HFV.RECORD_ID,
        title="Hydrothermal Convection and Spherical Cell-Flow Validation",
        citation="Closed-form Bessel linear-stability eigenvalues and 2-D polar (r, theta) Boussinesq-Darcy streamfunction-energy reference solver (solve_polar_rayleigh_darcy in benchmarks/validation_hydrothermal_flow.jl; Horton & Rogers 1945; Lapwood 1948; Young et al. 2003; Travis & Schubert 2005; Zhang et al. 2005)",
        comment="Validation record of buoyancy-driven Darcy hydrothermal circulation, Rayleigh-Darcy onset, and 3-D spherical heat-advection conservation in a 40 km porous planetesimal at Nx = 65. Generated by tools/export_validation_hydrothermal_flow.jl.",
        src_commit=commit,
        config_sha256=HFV.canonical_config_sha256(cfg),
        summary=HFV.expected_config_summary(cfg),
        keys=HFV.PSV.REQUIRED_CONFIG_KEYS[HFV.RECORD_ID],
        metrics,
    )
    _write_validated(text, record_path, DEFAULT_RECORD_PATH)
    return b
end

"""
    read_suite_results(run_dir) -> Dict{String,NamedTuple}

Read `result_<tag>.csv` rows for all entries of `SUITE_RUN_SPECS` from `run_dir` and check
their grid metadata, water mass conservation, and frozen-lid invariants.

# Parameters
- `run_dir::String`: Directory containing `header.csv` and `result_<tag>.csv` files.

# Returns
- `Dict{String,NamedTuple}`: Parsed suite run results keyed by `tag`.

# Raises
- `ArgumentError`: If required files are missing, malformed, or fail invariant checks.
"""
function read_suite_results(run_dir::String)
    HFV = hydrothermal_flow_validation_module()
    rows_of(path) = [split(strip(l), ",") for l in eachline(path) if !isempty(strip(l))]
    header_path = joinpath(run_dir, "header.csv")
    isfile(header_path) || throw(ArgumentError("Missing $header_path"))
    header = String.(only(rows_of(header_path)))
    header == collect(HFV.SUITE_RESULT_HEADER) ||
        throw(ArgumentError("$header_path has columns $header"))

    out = Dict{String,NamedTuple}()
    for (tag, kind, cid, nx, param, arm, seed) in HFV.SUITE_RUN_SPECS
        path = joinpath(run_dir, "result_$(tag).csv")
        isfile(path) || throw(ArgumentError("Missing $path"))
        rows = rows_of(path)
        (length(rows) == 1 && length(rows[1]) == length(header)) ||
            throw(ArgumentError("$path must hold 1 row of $(length(header)) fields"))
        row = rows[1]
        col(name) = row[findfirst(==(name), header)]
        num(name) = parse(Float64, col(name))
        tc = num("T_core")
        t3d = num("T_mean_3d")
        t2d = num("T_mean_2d")
        nu = num("Nu_core")
        qrms = num("q_rms")
        adv_r = num("adv_power_residual")
        w_d = num("water_mass_drift")
        lid_m = num("lid_thickness_m")
        lid_ok = kind === :chondritic ? (800.0 <= lid_m <= 10_000.0) : (lid_m >= 0.0)
        matches =
            col("tag") == tag &&
            col("kind") == String(kind) &&
            col("case_id") == cid &&
            parse(Int, col("Nx")) == nx &&
            isapprox(num("param"), param; rtol=1.0e-12) &&
            col("arm") == String(arm) &&
            parse(Int, col("seed")) == seed &&
            isapprox(num("dx"), HFV.L_BOX_CASE / (nx - 1); rtol=1.0e-12) &&
            isfinite(tc) &&
            tc > 0.0 &&
            isfinite(t3d) &&
            t3d > 0.0 &&
            isfinite(t2d) &&
            t2d > 0.0 &&
            isfinite(nu) &&
            nu > 0.0 &&
            isfinite(qrms) &&
            qrms >= 0.0 &&
            isfinite(adv_r) &&
            adv_r >= 0.0 &&
            isfinite(w_d) &&
            0.0 <= w_d <= 1.0e-4 &&
            lid_ok
        matches || throw(ArgumentError("$path does not match suite case '$tag'"))
        out[tag] = (;
            T_core=tc,
            T_mean_3d=t3d,
            T_mean_2d=t2d,
            Nu_core=nu,
            q_rms=qrms,
            adv_power_residual=adv_r,
            water_mass_drift=w_d,
            lid_thickness_m=lid_m,
        )
    end
    return out
end

"""
    write_suite_record(run_dir; record_path=DEFAULT_SUITE_RECORD_PATH, src_commit=nothing) -> Dict{String,Any}

Write `hydrothermal_flow_suite.toml` from `run_dir`.

# Parameters
- `run_dir::String`: Directory containing suite CSV outputs.
- `record_path::String`: Output TOML file path.
- `src_commit::Union{String,Nothing}`: Optional explicit 40-hex `src/` commit SHA.

# Returns
- `Dict{String,Any}`: Parsed TOML dictionary written to `record_path`.

# Raises
- `DomainError`: If `record_path` is empty or `src_commit` is malformed.
- `ArgumentError`: If CSV inputs fail `read_suite_results`.
- `ErrorException`: If record schema or tolerance checks fail.
"""
function write_suite_record(
    run_dir::String;
    record_path::String=DEFAULT_SUITE_RECORD_PATH,
    src_commit::Union{String,Nothing}=nothing,
)
    HFV = hydrothermal_flow_validation_module()
    isempty(record_path) && throw(DomainError(record_path, "Record path must be non-empty"))
    commit = _checked_commit(something(src_commit, last_src_commit()))
    res = read_suite_results(run_dir)
    refs = HFV.expected_suite_references()

    val_map = Dict{String,Float64}(
        "sub_core_tfinal_nx129" => res["sub_nx129"].T_core,
        "sup_core_tfinal_nx129" => res["sup_nx129"].T_core,
        "sup_tmean3d_nx129" => res["sup_nx129"].T_mean_3d,
        "sup_nusselt_core_nx129" => res["sup_nx129"].Nu_core,
        "sup_qrms_3d_nx129" => res["sup_nx129"].q_rms,
        "sup_adv_power_residual_nx129" => res["sup_nx129"].adv_power_residual,
    )
    for lbl in ("k1e15", "k1e14", "k1e13", "k3e13", "k1e12")
        r65 = res["sweep_$(lbl)_nx65"]
        val_map["sweep_tcore_$(lbl)_nx65"] = r65.T_core
        val_map["sweep_qrms_$(lbl)_nx65"] = r65.q_rms
    end
    val_map["sweep_lid_m_k1e12_nx65"] = res["sweep_k1e12_nx65"].lid_thickness_m
    for lbl in ("k1e14", "k1e13", "k1e12")
        val_map["sweep_tcore_$(lbl)_nx129"] = res["sweep_$(lbl)_nx129"].T_core
    end
    val_map["sweep_lid_m_k1e12_nx129"] = res["sweep_k1e12_nx129"].lid_thickness_m
    for sfx in ("nx65", "nx129")
        for arm_lbl in ("disk", "thermal", "slice")
            rows = [res["geom_$(arm_lbl)_s$(sd)_$(sfx)"] for sd in HFV.GEOM_SEEDS]
            tcs = [r.T_core for r in rows]
            val_map["geom_$(arm_lbl)_tcore_mean_$(sfx)"] = HFV._mean(tcs)
            if arm_lbl == "slice"
                val_map["geom_slice_tmean3d_mean_$(sfx)"] = HFV._mean([
                    r.T_mean_3d for r in rows
                ])
                val_map["geom_slice_tmean2d_mean_$(sfx)"] = HFV._mean([
                    r.T_mean_2d for r in rows
                ])
                val_map["geom_slice_qrms_mean_$(sfx)"] = HFV._mean([r.q_rms for r in rows])
                val_map["geom_slice_seed_spread_tcore_$(sfx)"] = maximum(tcs) - minimum(tcs)
            end
            if sfx == "nx129" && arm_lbl in ("slice", "thermal")
                val_map["geom_$(arm_lbl)_adv_res_mean_nx129"] = HFV._mean([
                    r.adv_power_residual for r in rows
                ])
            end
        end
    end

    metrics = [
        (; id, case=cid, nx, value=val_map[id], reference=refs[id]) for
        (id, cid, nx) in HFV.SUITE_METRIC_SPECS
    ]
    text = record_text(;
        id=HFV.SUITE_RECORD_ID,
        title="Hydrothermal Convection and Spherical Cell-Flow Suite Validation",
        citation="Standalone 2-D polar (r, theta) Boussinesq-Darcy and 26Al chondritic planetesimal finite-volume solvers across Nx = 65 and 129, permeabilities 1e-15..1e-12 m^2, and 3 geometry arms x 3 seeds in benchmarks/validation_hydrothermal_flow.jl (Young et al. 2003; Travis & Schubert 2005; Hernlund & Tackley 2008)",
        comment="Validation record of hydrothermal convection grid convergence (Nx = 129), chondritic 26Al permeability sweep across 1e-13 m^2 (Nx = 65, 129), and 3-arm x 3-seed spherical cell-flow benchmark (Nx = 65, 129). Generated by tools/export_validation_hydrothermal_flow.jl from scripts/run_validation_hydrothermal_flow.jl.",
        src_commit=commit,
        config_sha256=HFV.suite_config_sha256(),
        summary=HFV.expected_suite_config_summary(),
        keys=HFV.PSV.REQUIRED_CONFIG_KEYS[HFV.SUITE_RECORD_ID],
        metrics,
    )
    return _write_validated(text, record_path, DEFAULT_SUITE_RECORD_PATH)
end

"""
    run_export_cli(args=ARGS; src_commit=nothing, bench=nothing, check_clean_tree=true, dirty_status=nothing, repo_root=normpath(joinpath(@__DIR__, ".."))) -> Int

Command-line entry point for exporting CI and suite hydrothermal-flow validation records.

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
    usage = "Usage: julia --project=. tools/export_validation_hydrothermal_flow.jl [--accept-physics-change] [record_path] | --suite <run_dir> [record_path]"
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
            write_hydrothermal_flow_record(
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

end # module HydrothermalFlowExport

if abspath(PROGRAM_FILE) == @__FILE__
    include(joinpath(@__DIR__, "..", "benchmarks", "validation_hydrothermal_flow.jl"))
    exit(Base.invokelatest(HydrothermalFlowExport.run_export_cli, ARGS))
end
