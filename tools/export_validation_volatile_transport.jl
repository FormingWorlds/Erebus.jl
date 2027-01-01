#!/usr/bin/env julia
# Export the volatile-transport CI record and multi-case suite record.
# Usage: julia --project=. tools/export_validation_volatile_transport.jl [--accept-physics-change] [record_path] | --suite <run_dir> [record_path] | --steps <run_dir> [steps_path]

isdefined(@__MODULE__, :PorousShellExport) ||
    include(joinpath(@__DIR__, "export_validation_porous_shell.jl"))

module VolatileTransportExport

using Dates
using Printf
using TOML
using ..PorousShellExport: check_clean_source_tree, last_src_commit, metric_status

const DEFAULT_RECORD_PATH = normpath(
    joinpath(@__DIR__, "..", "benchmarks", "records", "volatile_transport.toml")
)
const DEFAULT_SUITE_RECORD_PATH = normpath(
    joinpath(@__DIR__, "..", "benchmarks", "records", "volatile_transport_suite.toml")
)
const RECORD_NOTE = "Core-sequestered, melt-retained, graphite-precipitated, atmospheric, and escaped volatile inventories close elementally and separate magma-ocean degassing, metal partitioning, and crossover escape from uncoupled controls."

"""
    volatile_transport_validation_module(hosts=(parentmodule(@__MODULE__), Main)) -> Module

Return the `VolatileTransportValidation` module from `hosts`.
"""
function volatile_transport_validation_module(
    hosts::Tuple=(parentmodule(@__MODULE__), Main)
)::Module
    for host in hosts
        if Base.invokelatest(isdefined, host, :VolatileTransportValidation)
            return Base.invokelatest(getfield, host, :VolatileTransportValidation)
        end
    end
    return error(
        "VolatileTransportValidation is not loaded; include benchmarks/validation_volatile_transport.jl first",
    )
end

"""
    metric_description(id) -> String

Return the human-readable description of a metric id in the volatile-transport records.

# Arguments
- `id`: Registered CI or suite metric identifier.

# Returns
- `String`: Human-readable description string.

# Raises
- `ArgumentError`: If `id` is unknown.
"""
function metric_description(id::AbstractString)::String
    VTV = volatile_transport_validation_module()
    id == "enthalpy_residual_1d" &&
        return "Cumulative relative thermal enthalpy residual of the 1-D spherical reference"
    nx = VTV.metric_nx(id)
    startswith(id, "core_radius_") &&
        return "Volume-equivalent 3-D metallic core radius against 1-D reference (Nx=$(nx))"
    startswith(id, "centre_t_final_") &&
        return "Median final central rock temperature against 1-D reference (Nx=$(nx))"
    startswith(id, "hyd_centre_t_final_") &&
        return "Median final central rock temperature in the hydrous serpentine sweep (Nx=$(nx))"
    id == "f_core_C_dt_half_nx65" &&
        return "Fraction of planetary carbon sequestered in metallic core at half timestep (Nx=$(nx))"
    id == "f_outgas_H_dt_half_nx65" &&
        return "Fraction of planetary hydrogen outgassed to atmosphere and space at half timestep (Nx=$(nx))"
    startswith(id, "f_core_C_") &&
        return "Fraction of planetary carbon sequestered in metallic alloy (Nx=$(nx))"
    startswith(id, "f_core_S_") &&
        return "Fraction of planetary sulfur sequestered in metallic alloy (Nx=$(nx))"
    startswith(id, "f_core_N_") &&
        return "Fraction of planetary nitrogen sequestered in metallic alloy (Nx=$(nx))"
    startswith(id, "f_core_H_") &&
        return "Fraction of planetary hydrogen sequestered in metallic alloy (Nx=$(nx))"
    startswith(id, "f_outgas_H_") &&
        return "Fraction of planetary hydrogen outgassed to atmosphere and space (Nx=$(nx))"
    startswith(id, "f_outgas_C_") &&
        return "Fraction of planetary carbon outgassed to atmosphere and space (Nx=$(nx))"
    startswith(id, "f_outgas_N_") &&
        return "Fraction of planetary nitrogen outgassed to atmosphere and space (Nx=$(nx))"
    startswith(id, "closure_max_drift_") &&
        return "Maximum relative 3-D elemental conservation and redox-stoichiometry drift over H, C, N, S, and O (Nx=$(nx))"
    startswith(id, "closure_H_") &&
        return "Relative 3-D elemental hydrogen conservation drift over all five reservoirs (Nx=$(nx))"
    startswith(id, "closure_C_") &&
        return "Relative 3-D elemental carbon conservation drift including graphite (Nx=$(nx))"
    startswith(id, "closure_N_") &&
        return "Relative 3-D elemental nitrogen conservation drift over all reservoirs (Nx=$(nx))"
    startswith(id, "closure_S_") &&
        return "Relative 3-D elemental sulfur conservation drift over all reservoirs (Nx=$(nx))"
    startswith(id, "closure_O_") &&
        return "Relative 3-D redox oxygen buffer stoichiometric drift against gas species (Nx=$(nx))"
    startswith(id, "iron_inventory_drift_") &&
        return "Relative 3-D iron volume conservation drift (Nx=$(nx))"
    startswith(id, "energy_lse_residual_") &&
        return "Normalized discrete residual of the spherical thermal linear system on the final step (Nx=$(nx))"
    startswith(id, "mo_f_retained_H_") &&
        return "Interior retained hydrogen fraction in the magma-ocean formation-time sweep (Nx=$(nx))"
    startswith(id, "mo_f_core_C_") &&
        return "Core-sequestered carbon fraction in the magma-ocean formation-time sweep (Nx=$(nx))"
    startswith(id, "hyd_f_bound_H2O_") &&
        return "Retained phyllosilicate-bound water fraction in the serpentine dehydration sweep (Nx=$(nx))"
    startswith(id, "hyd_water_drift_") &&
        return "Relative drift of the 3-D water sum in the hydrous venting sweep (Nx=$(nx))"
    startswith(id, "hyd_water_added_kg_") &&
        return "Water that the limits of the porosity add in the hydrous venting sweep (Nx=$(nx))"
    startswith(id, "hyd_water_added_") &&
        return "Water that the limits of the porosity add in the hydrous venting sweep, as a share of all water at the start (Nx=$(nx))"
    startswith(id, "esc_frac_total_nx") &&
        return "Escaped fraction of total outgassed volatile mass against 1-D reference (Nx=$(nx))"
    startswith(id, "esc_frac_total_") &&
        return "Escaped fraction of total outgassed volatile mass in the body-radius sweep (Nx=$(nx))"
    return throw(ArgumentError("Unknown volatile-transport metric id '$id'"))
end

"""
    _format_config_kv(key, v) -> String

Format one `[config]` TOML key-value line.
"""
function _format_config_kv(key::String, v)::String
    v isa Union{AbstractVector,AbstractString,Bool,Integer} &&
        return sprint(TOML.print, Dict(key => v))
    return "$key = $(repr(Float64(v)))\n"
end

"""
    known_failure_line(reason) -> String

Format the reason of a known failure as one TOML line that a parser reads back unchanged.

# Arguments
- `reason`: Text with any characters.

# Returns
- `String`: `known_failure = "..."` with a line end.
"""
function known_failure_line(reason::AbstractString)::String
    return sprint(TOML.print, Dict("known_failure" => String(reason)))
end

"""
    record_text(; id, title, citation, comment, src_commit, config_sha256, summary, keys, metrics) -> String

Render a complete validation record TOML file as a string.

# Raises
- `ArgumentError`: If a limit is a share of the pinned 1-D value and `metrics` gives another 1-D value.
"""
function record_text(;
    id, title, citation, comment, src_commit, config_sha256, summary, keys, metrics
)::String
    VTV = volatile_transport_validation_module()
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
    println(io, "page = \"validation/volatile_transport.md\"")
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
        (startswith(m.id, "esc_frac_total_") || m.id == "f_outgas_C_nx129") &&
            !isapprox(m.reference, VTV.suite_reference_value(m.id); rtol=1.0e-9) &&
            throw(
                ArgumentError("Update the pinned 1-D value of '$(m.id)' before the export")
            )
        lim = VTV.metric_limit(m.id)
        status = metric_status(
            Float64(m.value), Float64(m.reference), lim.atol, lim.rtol, lim.comparison
        )
        reason = VTV.PSV.known_failure(id, m.id)
        if reason !== nothing && status == "FAIL"
            status = "KNOWN FAIL"
        end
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
        println(io, "units = \"$(VTV.metric_units(m.id))\"")
        println(io, "status = \"$status\"")
        status == "KNOWN FAIL" && print(io, known_failure_line(reason))
    end
    return String(take!(io))
end

"""
    _write_validated(text, record_path, default_path) -> Dict{String,Any}

Validate rendered TOML `text`, write it to `record_path`, and update docs when writing `default_path`.
"""
function _write_validated(text::String, record_path::String, default_path::String)
    VTV = volatile_transport_validation_module()
    data = TOML.parse(text)
    ok, errs = VTV.PSV.validate_record_dict(
        data; require_doc_pages=false, check_doc_sync=false
    )
    ok || error(
        "Refusing to write invalid validation record to $record_path: " * join(errs, "; "),
    )
    mkpath(dirname(record_path))
    write(record_path, text)
    if abspath(record_path) == abspath(default_path)
        doc_path = joinpath(
            @__DIR__, "..", "docs", "src", "validation", "volatile_transport.md"
        )
        if isfile(doc_path)
            VTV.PSV.update_record_doc_block!(data) ||
                @warn "Documentation page has no record table to update"
        end
    end
    return data
end

"""
    _checked_commit(commit) -> String

Verify that `commit` is a 40-character lowercase hexadecimal SHA-1 string.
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
    write_volatile_transport_record(record_path=DEFAULT_RECORD_PATH; src_commit=nothing, bench=nothing, accept_physics_change=false) -> NamedTuple

Run (or accept `bench`) and write the `Nx = 65` CI volatile-transport validation record.
"""
function write_volatile_transport_record(
    record_path::String=DEFAULT_RECORD_PATH;
    src_commit::Union{String,Nothing}=nothing,
    bench=nothing,
    accept_physics_change::Bool=false,
)
    VTV = volatile_transport_validation_module()
    isempty(record_path) && throw(DomainError(record_path, "Record path must be non-empty"))
    commit = _checked_commit(something(src_commit, last_src_commit()))
    b = bench === nothing ? VTV.evaluate_volatile_transport_benchmark() : bench
    if isfile(record_path) && !accept_physics_change
        ok, errs = VTV.check_physics_regression_bands(b.metrics, record_path)
        ok || error(
            "Refusing to overwrite $record_path without --accept-physics-change: " *
            join(errs, "; "),
        )
    end
    cfg = VTV.make_volatile_case_config()
    refs = VTV.expected_metric_references(; ref=b.reference)
    metrics = [
        (;
            id,
            case=VTV.CASE_ID,
            nx=VTV.metric_nx(id),
            value=b.metrics[id],
            reference=refs[id],
        ) for id in VTV.EXPECTED_METRIC_IDS
    ]
    text = record_text(;
        id=VTV.RECORD_ID,
        title="Volatile Transport, Partitioning, Degassing, and Escape Validation",
        citation="One-dimensional spherical finite-volume coupled reference with Nernst metal-silicate partitioning, equal-volume silicate counterflow, C-H-O-N-S magma-ocean equilibrium with French (1966) graphite saturation, and active-set crossover escape (solve_volatile_planetesimal_1d in benchmarks/validation_volatile_transport.jl)",
        comment="Validation record of coupled volatile transport, core partitioning, magma-ocean degassing, and crossover escape at Nx = 65. Generated by tools/export_validation_volatile_transport.jl.",
        src_commit=commit,
        config_sha256=VTV.canonical_config_sha256(cfg),
        summary=VTV.expected_config_summary(cfg),
        keys=VTV.PSV.REQUIRED_CONFIG_KEYS[VTV.RECORD_ID],
        metrics,
    )
    _write_validated(text, record_path, DEFAULT_RECORD_PATH)
    return b
end

"""
    read_suite_results(run_dir) -> Dict{String,NamedTuple}

Read `result_<tag>.csv` rows for all entries of `SUITE_CASES` from `run_dir` and check
their conservation drifts and energy residuals.
"""
function read_suite_results(run_dir::String)
    VTV = volatile_transport_validation_module()
    rows_of(p) = [split(strip(l), ",") for l in eachline(p) if !isempty(strip(l))]
    hdr_path = joinpath(run_dir, "header.csv")
    isfile(hdr_path) || throw(ArgumentError("Missing $hdr_path"))
    hdr = String.(only(rows_of(hdr_path)))
    hdr == collect(VTV.SUITE_RESULT_HEADER) ||
        throw(ArgumentError("$hdr_path has columns $hdr"))

    out = Dict{String,NamedTuple}()
    for (tag, kind, nx, rp, lbox, tf_myr, dt_yr, nst) in VTV.SUITE_CASES
        path = joinpath(run_dir, "result_$(tag).csv")
        isfile(path) || throw(ArgumentError("Missing $path"))
        rows = rows_of(path)
        (length(rows) == 1 && length(rows[1]) == length(hdr)) ||
            throw(ArgumentError("$path must hold 1 row of $(length(hdr)) columns"))
        row = rows[1]
        col(nm) = row[findfirst(==(nm), hdr)]
        num(nm) = parse(Float64, col(nm))

        c_drift = num("closure_drift_max")
        e_res = num("energy_res")
        d_lim = kind === :hyd ? VTV.HYDROUS_WATER_DRIFT_LIMIT : VTV.CLOSURE_DRIFT_LIMIT
        e_lim =
            kind === :hyd ? VTV.HYDROUS_ENERGY_RESIDUAL_LIMIT : VTV.ENERGY_RESIDUAL_LIMIT
        ok =
            col("tag") == tag &&
            col("kind") == String(kind) &&
            parse(Int, col("Nx")) == nx &&
            isapprox(num("R_planet_m"), rp; rtol=1.0e-12) &&
            isapprox(num("t_form_myr"), tf_myr; rtol=1.0e-12) &&
            isapprox(num("dt_yr"), dt_yr; rtol=1.0e-12) &&
            parse(Int, col("n_steps")) ==
            (kind === :mo ? length(VTV.steps_2d(tag)) : nst) &&
            isapprox(num("dx"), lbox / (nx - 1); rtol=1.0e-12) &&
            isfinite(c_drift) &&
            0.0 <= c_drift <= d_lim &&
            isfinite(e_res) &&
            0.0 <= e_res <= e_lim
        ok || throw(ArgumentError("$path fails header or conservation check for '$tag'"))

        out[tag] = (;
            nx,
            rcore=num("rcore"),
            T_centre=num("T_centre"),
            f_core_C=num("f_core_C"),
            f_core_S=num("f_core_S"),
            f_outgas_H=num("f_outgas_H"),
            f_outgas_C=num("f_outgas_C"),
            f_graphite_C=num("f_graphite_C"),
            f_retained_primary=num("f_retained_primary"),
            esc_frac_total=num("esc_frac_total"),
            closure_drift_max=c_drift,
            water_added_share=num("water_added_share"),
            water_added_kg=num("water_added_kg"),
        )
    end
    return out
end

"""
    write_steps_file(run_dir, path) -> String

Write the accepted steps [yr] of the 2-D runs in `run_dir` (`steps_<tag>.csv`) to the file that
the 1-D references read.

# Raises
- `ArgumentError`: If a magma-ocean case has no step file in `run_dir`, or no finite steps > 0.
"""
function write_steps_file(run_dir::String, path::String)::String
    VTV = volatile_transport_validation_module()
    tags = [e[1] for e in VTV.SUITE_CASES if e[2] === :mo]
    filter!(t -> !haskey(VTV.SUITE_CANONICAL_TAG, t), tags)
    steps = map(tags) do tag
        csv = joinpath(run_dir, "steps_$(tag).csv")
        isfile(csv) || throw(ArgumentError("Missing $csv"))
        s = parse.(Float64, readlines(csv)[2:end])
        !isempty(s) && all(dt -> isfinite(dt) && dt > 0.0, s) ||
            throw(ArgumentError("$csv must hold finite steps > 0"))
        return s
    end
    open(path, "w") do io
        println(io, "# Accepted steps [yr] of the 2-D run of each magma-ocean case.")
        println(io, "# Written by tools/export_validation_volatile_transport.jl --steps.")
        for (tag, s) in zip(tags, steps)
            println(io, tag, " = [", join(s, ", "), "]")
        end
    end
    return path
end

"""
    write_suite_record(run_dir; record_path=DEFAULT_SUITE_RECORD_PATH, src_commit=nothing) -> Dict{String,Any}

Write `volatile_transport_suite.toml` from `run_dir`.
"""
function write_suite_record(
    run_dir::String;
    record_path::String=DEFAULT_SUITE_RECORD_PATH,
    src_commit::Union{String,Nothing}=nothing,
)
    VTV = volatile_transport_validation_module()
    isempty(record_path) && throw(DomainError(record_path, "Record path must be non-empty"))
    commit = _checked_commit(something(src_commit, last_src_commit()))
    res = read_suite_results(run_dir)
    refs = VTV.expected_suite_references()

    val_map = Dict{String,Float64}()
    case_map = Dict{String,String}()
    nx_map = Dict{String,Int}()

    for entry in VTV.SUITE_CASES
        tg, _, nx, _, _, _, _, _ = entry
        r = res[tg]
        if startswith(tg, "grid_nx")
            for (k, v) in (
                ("core_radius_nx$(nx)", r.rcore),
                ("centre_t_final_nx$(nx)", r.T_centre),
                ("f_core_C_nx$(nx)", r.f_core_C),
                ("f_core_S_nx$(nx)", r.f_core_S),
                ("f_outgas_H_nx$(nx)", r.f_outgas_H),
                ("f_outgas_C_nx$(nx)", r.f_outgas_C),
                ("esc_frac_total_nx$(nx)", r.esc_frac_total),
                ("closure_max_drift_nx$(nx)", r.closure_drift_max),
            )
                val_map[k], case_map[k], nx_map[k] = v, tg, nx
            end
        elseif tg == "dt_half_nx65"
            val_map["f_outgas_H_dt_half_nx65"] = r.f_outgas_H
            case_map["f_outgas_H_dt_half_nx65"] = tg
            nx_map["f_outgas_H_dt_half_nx65"] = nx
            val_map["f_core_C_dt_half_nx65"] = r.f_core_C
            case_map["f_core_C_dt_half_nx65"] = tg
            nx_map["f_core_C_dt_half_nx65"] = nx
        elseif startswith(tg, "mo_")
            sfx = tg[4:end]
            k1, k2 = "mo_f_retained_H_$(sfx)", "mo_f_core_C_$(sfx)"
            val_map[k1], case_map[k1], nx_map[k1] = r.f_retained_primary, tg, nx
            val_map[k2], case_map[k2], nx_map[k2] = r.f_core_C, tg, nx
        elseif startswith(tg, "hyd_")
            sfx = tg[5:end]
            k1 = "hyd_f_bound_H2O_$(sfx)"
            k2 = "hyd_centre_t_final_$(sfx)"
            k3 = "hyd_water_drift_$(sfx)"
            val_map[k1], case_map[k1], nx_map[k1] = r.f_retained_primary, tg, nx
            val_map[k2], case_map[k2], nx_map[k2] = r.T_centre, tg, nx
            val_map[k3], case_map[k3], nx_map[k3] = r.closure_drift_max, tg, nx
            k4, k5 = "hyd_water_added_$(sfx)", "hyd_water_added_kg_$(sfx)"
            val_map[k4], case_map[k4], nx_map[k4] = r.water_added_share, tg, nx
            val_map[k5], case_map[k5], nx_map[k5] = r.water_added_kg, tg, nx
        elseif startswith(tg, "esc_")
            sfx = tg[5:end]
            k1 = "esc_frac_total_$(sfx)"
            val_map[k1], case_map[k1], nx_map[k1] = r.esc_frac_total, tg, nx
        end
    end

    ids = VTV.suite_metric_ids()
    metrics = [
        (; id, case=case_map[id], nx=nx_map[id], value=val_map[id], reference=refs[id]) for
        id in ids
    ]
    text = record_text(;
        id=VTV.SUITE_RECORD_ID,
        title="Volatile Transport Multi-Case Suite Validation",
        citation="One-dimensional spherical finite-volume magma-ocean and hydrous serpentine venting references across grid refinement (Nx = 33, 65, 129), timestep halving, dual formation-time sweeps, and body-radius escape sweeps in benchmarks/validation_volatile_transport.jl",
        comment="Validation suite record of volatile transport grid/time convergence, magma-ocean and hydrous formation-time sweeps, and body-radius escape sweeps. Generated by tools/export_validation_volatile_transport.jl.",
        src_commit=commit,
        config_sha256=VTV.suite_config_sha256(),
        summary=VTV.expected_suite_summary(),
        keys=VTV.PSV.REQUIRED_CONFIG_KEYS[VTV.SUITE_RECORD_ID],
        metrics,
    )
    return _write_validated(text, record_path, DEFAULT_SUITE_RECORD_PATH)
end

"""
    run_export_cli(args=ARGS; src_commit=nothing, bench=nothing, check_clean_tree=true, dirty_status=nothing, repo_root=normpath(joinpath(@__DIR__, ".."))) -> Int

Command-line entry point for exporting CI and suite volatile-transport validation records, and
the steps of the 2-D runs that the 1-D references take.
"""
function run_export_cli(
    args::Vector{String}=ARGS;
    src_commit::Union{String,Nothing}=nothing,
    bench=nothing,
    check_clean_tree::Bool=true,
    dirty_status::Union{String,Nothing}=nothing,
    repo_root::String=normpath(joinpath(@__DIR__, "..")),
)::Int
    usage = "Usage: julia --project=. tools/export_validation_volatile_transport.jl [--accept-physics-change] [record_path] | --suite <run_dir> [record_path] | --steps <run_dir> [steps_path]"
    accept, suite_dir, record_path = false, nothing, nothing
    if length(args) in 2:3 && args[1] == "--steps"
        path = if length(args) == 3
            args[3]
        else
            volatile_transport_validation_module().STEPS_2D_PATH
        end
        println("Wrote ", write_steps_file(args[2], path))
        return 0
    end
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
            write_volatile_transport_record(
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

end # module VolatileTransportExport

if abspath(PROGRAM_FILE) == @__FILE__
    include(joinpath(@__DIR__, "..", "benchmarks", "validation_volatile_transport.jl"))
    exit(Base.invokelatest(VolatileTransportExport.run_export_cli, ARGS))
end
