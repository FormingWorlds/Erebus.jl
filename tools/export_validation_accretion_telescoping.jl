#!/usr/bin/env julia
# Export the accretion-telescoping CI record and multi-case suite record.
# Usage: julia --project=. tools/export_validation_accretion_telescoping.jl [--accept-physics-change] [record_path] | --suite <run_dir> [record_path]

isdefined(@__MODULE__, :PorousShellExport) ||
    include(joinpath(@__DIR__, "export_validation_porous_shell.jl"))

module AccretionTelescopingExport

using Dates
using Printf
using TOML
using ..PorousShellExport: check_clean_source_tree, last_src_commit, metric_status

const DEFAULT_RECORD_PATH = normpath(
    joinpath(@__DIR__, "..", "benchmarks", "records", "accretion_telescoping.toml")
)
const DEFAULT_SUITE_RECORD_PATH = normpath(
    joinpath(@__DIR__, "..", "benchmarks", "records", "accretion_telescoping_suite.toml")
)
const RECORD_NOTE = "Progressive icy planetesimal accretion, resolution-preserving domain telescoping, primitive cold-outer-layer preservation, impact-energy burial, and 5-element post-accretion closure match standalone 1-D spherical references."

"""
    accretion_telescoping_validation_module(hosts=(parentmodule(@__MODULE__), Main)) -> Module

Return the `AccretionTelescopingValidation` module from `hosts`.
"""
function accretion_telescoping_validation_module(
    hosts::Tuple=(parentmodule(@__MODULE__), Main)
)::Module
    for host in hosts
        if Base.invokelatest(isdefined, host, :AccretionTelescopingValidation)
            return Base.invokelatest(getfield, host, :AccretionTelescopingValidation)
        end
    end
    return error(
        "AccretionTelescopingValidation is not loaded; include benchmarks/validation_accretion_telescoping.jl first",
    )
end

"""
    metric_description(id) -> String

Return the human-readable description of a metric id in the accretion-telescoping records.
"""
function metric_description(id::AbstractString)::String
    ATV = accretion_telescoping_validation_module()
    id == "enthalpy_residual_1d" &&
        return "Cumulative relative thermal and ice-fusion enthalpy residual of the 1-D growing-sphere reference"
    nx = ATV.metric_nx(id)
    startswith(id, "rplanet_final_") &&
        return "Final accreted planetesimal radius against target radius (Nx=$(nx))"
    startswith(id, "planet_mass_rel_err_") &&
        return "Relative error of final accreted planetesimal mass against exact 3-D spherical mass (Nx=$(nx))"
    id == "cold_lid_thickness_dt_half_nx65" &&
        return "Unmelted primitive cold outer layer thickness at half timestep (Nx=$(nx))"
    id == "centre_t_final_dt_half_nx65" &&
        return "Final central rock temperature at half timestep (Nx=$(nx))"
    startswith(id, "cold_lid_thickness_tel") &&
        return "Unmelted cold outer layer thickness in the domain-telescoping level invariance check (Nx=$(nx))"
    startswith(id, "centre_t_final_tel") &&
        return "Final central rock temperature in the domain-telescoping level invariance check (Nx=$(nx))"
    id == "cold_lid_thickness_kimura_051" &&
        return "Unmelted cold outer layer thickness in the Case #051-anchored icy run (Nx=$(nx))"
    id == "centre_t_max_kimura_051" &&
        return "Peak central rock temperature in the Case #051-anchored icy run (Nx=$(nx))"
    id == "cold_lid_thickness_safronov" &&
        return "Unmelted cold outer layer thickness under Safronov gravitational-focusing growth (Nx=$(nx))"
    id == "centre_t_max_safronov" &&
        return "Peak central rock temperature under Safronov gravitational-focusing growth (Nx=$(nx))"
    id == "geom_tc_max_disk2d" &&
        return "Peak central rock temperature in the 2-D pinned cylindrical disk comparison (Nx=$(nx))"
    id == "cold_lid_thickness_disk2d" &&
        return "Unmelted cold outer layer thickness in the 2-D pinned cylindrical disk comparison (Nx=$(nx))"
    startswith(id, "cold_lid_thickness_") &&
        return "Unmelted primitive cold outer layer thickness R_final - r_hyd against 1-D reference (Nx=$(nx))"
    startswith(id, "hyd_front_radius_") &&
        return "Outer hydrated serpentine front radius r_hyd against 1-D reference (Nx=$(nx))"
    startswith(id, "dry_core_radius_") &&
        return "Inner dehydrated olivine core radius r_dry against 1-D reference (Nx=$(nx))"
    startswith(id, "centre_t_final_") &&
        return "Final central rock temperature against 1-D reference (Nx=$(nx))"
    startswith(id, "centre_t_max_") &&
        return "Peak central rock temperature against 1-D reference (Nx=$(nx))"
    startswith(id, "tc_rel_l2_") &&
        return "Relative L2 error of central temperature history T_c(t) against 1-D reference (Nx=$(nx))"
    startswith(id, "accretion_mass_rel_err_") &&
        return "Relative difference between 3-D accreted marker mass and M_accreted_total over the accretion window (Nx=$(nx))"
    startswith(id, "accretion_enthalpy_residual_") &&
        return "Relative thermal and ice-fusion stored enthalpy difference against 1-D growing-sphere reference (Nx=$(nx))"
    startswith(id, "post_acc_silicate_drift_") &&
        return "Post-accretion relative 3-D dry-silicate inventory drift (Nx=$(nx))"
    startswith(id, "post_acc_water_drift_") &&
        return "Post-accretion relative 3-D total water inventory drift across pore fluid and phyllosilicates (Nx=$(nx))"
    startswith(id, "closure_max_drift_") &&
        return "Maximum post-accretion relative 3-D silicate and water conservation drift (Nx=$(nx))"
    startswith(id, "energy_lse_residual_") &&
        return "Normalized discrete residual of the spherical thermal and ice-enthalpy linear system on the final step (Nx=$(nx))"
    startswith(id, "dur_cold_lid_frac_") &&
        return "Normalized unmelted cold outer layer fraction (R_final - r_hyd) / R_final in the accretion-timing sweep (Nx=$(nx))"
    startswith(id, "dur_tc_max_") &&
        return "Peak central rock temperature in the accretion-timing sweep (Nx=$(nx))"
    id == "embryo_profile_rel_l2_nx65" &&
        return "Relative L2 error of buried radial shell temperatures against analytical quadratic impact-burial profile (Nx=$(nx))"
    id == "embryo_enthalpy_rel_err_nx65" &&
        return "Relative difference between 3-D deposited marker enthalpy and exact integrated impact work (Nx=$(nx))"
    id == "coupled_rcore_nx65" &&
        return "Volume-equivalent 3-D metallic core radius in the differentiating accreting planetesimal (Nx=$(nx))"
    id == "coupled_closure_max_nx65" &&
        return "Maximum post-accretion 3-D elemental conservation drift across Fe, H, C, N, and S (Nx=$(nx))"
    return throw(ArgumentError("Unknown accretion-telescoping metric id '$id'"))
end

function _format_config_kv(key::String, v)::String
    v isa Union{AbstractVector,AbstractString,Bool,Integer} &&
        return sprint(TOML.print, Dict(key => v))
    return "$key = $(repr(Float64(v)))\n"
end

"""
    record_text(; id, title, citation, comment, src_commit, config_sha256, summary, keys, metrics) -> String

Render a complete validation record TOML file as a string.
"""
function record_text(;
    id, title, citation, comment, src_commit, config_sha256, summary, keys, metrics
)::String
    ATV = accretion_telescoping_validation_module()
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
    println(io, "page = \"validation/accretion_telescoping.md\"")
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
        lim = ATV.metric_limit(m.id)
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
        println(io, "units = \"$(ATV.metric_units(m.id))\"")
        println(io, "status = \"$status\"")
    end
    return String(take!(io))
end

function _write_validated(text::String, record_path::String, default_path::String)
    ATV = accretion_telescoping_validation_module()
    data = TOML.parse(text)
    ok, errs = ATV.PSV.validate_record_dict(
        data; require_doc_pages=false, check_doc_sync=false
    )
    ok || error(
        "Refusing to write invalid validation record to $record_path: " * join(errs, "; "),
    )
    mkpath(dirname(record_path))
    write(record_path, text)
    if abspath(record_path) == abspath(default_path)
        doc_path = joinpath(
            @__DIR__, "..", "docs", "src", "validation", "accretion_telescoping.md"
        )
        if isfile(doc_path)
            ATV.PSV.update_record_doc_block!(data) ||
                @warn "Documentation page has no record table to update"
        end
    end
    return data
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
    write_accretion_telescoping_record(record_path=DEFAULT_RECORD_PATH; src_commit=nothing, bench=nothing, accept_physics_change=false) -> NamedTuple

Run (or accept `bench`) and write the `Nx = 33 -> 65` CI accretion-telescoping validation record.
"""
function write_accretion_telescoping_record(
    record_path::String=DEFAULT_RECORD_PATH;
    src_commit::Union{String,Nothing}=nothing,
    bench=nothing,
    accept_physics_change::Bool=false,
)
    ATV = accretion_telescoping_validation_module()
    isempty(record_path) && throw(DomainError(record_path, "Record path must be non-empty"))
    commit = _checked_commit(something(src_commit, last_src_commit()))
    b = bench === nothing ? ATV.evaluate_accretion_telescoping_benchmark() : bench
    if isfile(record_path) && !accept_physics_change
        ok, errs = ATV.check_physics_regression_bands(b.metrics, record_path)
        ok || error(
            "Refusing to overwrite $record_path without --accept-physics-change: " *
            join(errs, "; "),
        )
    end
    cfg = ATV.make_accretion_case_config()
    refs = ATV.expected_metric_references(; ref=b.reference)
    metrics = [
        (;
            id,
            case=ATV.CASE_ID,
            nx=ATV.metric_nx(id),
            value=b.metrics[id],
            reference=refs[id],
        ) for id in ATV.EXPECTED_METRIC_IDS
    ]
    text = record_text(;
        id=ATV.RECORD_ID,
        title="Progressive Accretion, Domain Telescoping, Impact Burial, and Cold Outer Layer Validation",
        citation="One-dimensional dynamically growing spherical finite-volume reference with Bruggeman porous conduction, 273 K pore-ice fusion, exothermic serpentinization, and 773 K univariant dehydration (solve_accreting_planetesimal_1d in benchmarks/validation_accretion_telescoping.jl; Kimura et al. 2026; Merk et al. 2002; Sramek et al. 2012)",
        comment="Validation record of progressive icy planetesimal accretion, domain telescoping (Nx = 33 -> 65), and cold outer layer preservation. Generated by tools/export_validation_accretion_telescoping.jl.",
        src_commit=commit,
        config_sha256=ATV.canonical_config_sha256(cfg),
        summary=ATV.expected_config_summary(cfg),
        keys=ATV.PSV.REQUIRED_CONFIG_KEYS[ATV.RECORD_ID],
        metrics,
    )
    _write_validated(text, record_path, DEFAULT_RECORD_PATH)
    return b
end

"""
    read_suite_results(run_dir) -> Dict{String,NamedTuple}

Read `result_<tag>.csv` rows for all entries of `SUITE_CASES` from `run_dir`.
"""
function read_suite_results(run_dir::String)
    ATV = accretion_telescoping_validation_module()
    rows_of(p) = [split(strip(l), ",") for l in eachline(p) if !isempty(strip(l))]
    hdr_path = joinpath(run_dir, "header.csv")
    isfile(hdr_path) || throw(ArgumentError("Missing $hdr_path"))
    hdr = String.(only(rows_of(hdr_path)))
    hdr == collect(ATV.SUITE_RESULT_HEADER) ||
        throw(ArgumentError("$hdr_path has columns $hdr"))

    out = Dict{String,NamedTuple}()
    for entry in ATV.SUITE_CASES
        tag, kind, nxi, nxf, _, rf, lbi, ts, td, dt, nst = entry
        path = joinpath(run_dir, "result_$(tag).csv")
        isfile(path) || throw(ArgumentError("Missing $path"))
        rows = rows_of(path)
        (length(rows) == 1 && length(rows[1]) == length(hdr)) ||
            throw(ArgumentError("$path must hold 1 row of $(length(hdr)) columns"))
        row = rows[1]
        col(nm) = row[findfirst(==(nm), hdr)]
        num(nm) = parse(Float64, col(nm))

        tl_exp = round(Int, log2((nxf - 1) / (nxi - 1)))
        dx_exp = (lbi * 2.0^tl_exp) / (nxf - 1)
        c_drift = num("closure_drift_max")
        e_res = num("energy_res")
        d_lim =
            kind === :coupled ? ATV.COUPLED_CLOSURE_LIMIT : ATV.POST_ACC_WATER_DRIFT_LIMIT
        ok =
            col("tag") == tag &&
            col("kind") == String(kind) &&
            parse(Int, col("Nx_init")) == nxi &&
            parse(Int, col("Nx_final")) == nxf &&
            parse(Int, col("telescope_level")) == tl_exp &&
            isapprox(num("R_final_m"), rf; rtol=1.0e-12) &&
            isapprox(num("t_start_myr"), ts; rtol=1.0e-12) &&
            isapprox(num("t_duration_myr"), td; rtol=1.0e-12) &&
            isapprox(num("dt_yr"), dt; rtol=1.0e-12) &&
            parse(Int, col("n_steps")) == nst &&
            isapprox(num("dx"), dx_exp; rtol=1.0e-12) &&
            isfinite(c_drift) &&
            0.0 <= c_drift <= d_lim &&
            isfinite(e_res) &&
            0.0 <= e_res <= 2.0 * ATV.ENERGY_RESIDUAL_LIMIT
        ok || throw(ArgumentError("$path fails header or conservation check for '$tag'"))

        out[tag] = (;
            nxf,
            rf,
            cold_lid_m=num("cold_lid_m"),
            r_dry_m=num("r_dry_m"),
            T_centre_final=num("T_centre_final"),
            T_centre_max=num("T_centre_max"),
            tc_rel_l2=num("tc_rel_l2"),
            aux_primary=num("aux_primary"),
            closure_drift_max=c_drift,
        )
    end
    return out
end

"""
    write_suite_record(run_dir; record_path=DEFAULT_SUITE_RECORD_PATH, src_commit=nothing) -> Dict{String,Any}

Write `accretion_telescoping_suite.toml` from `run_dir`.
"""
function write_suite_record(
    run_dir::String;
    record_path::String=DEFAULT_SUITE_RECORD_PATH,
    src_commit::Union{String,Nothing}=nothing,
)
    ATV = accretion_telescoping_validation_module()
    isempty(record_path) && throw(DomainError(record_path, "Record path must be non-empty"))
    commit = _checked_commit(something(src_commit, last_src_commit()))
    res = read_suite_results(run_dir)
    refs = ATV.expected_suite_references()

    val_map = Dict{String,Float64}()
    case_map = Dict{String,String}()
    nx_map = Dict{String,Int}()
    set_m!(k, v, tg, nx) = (val_map[k]=v; case_map[k]=tg; nx_map[k]=nx)

    for entry in ATV.SUITE_CASES
        tg = entry[1]
        r = res[tg]
        nx = r.nxf
        if startswith(tg, "tel")
            set_m!("cold_lid_thickness_$(tg)", r.cold_lid_m, tg, nx)
            set_m!("centre_t_final_$(tg)", r.T_centre_final, tg, nx)
        elseif startswith(tg, "grid_nx")
            set_m!("cold_lid_thickness_nx$(nx)", r.cold_lid_m, tg, nx)
            set_m!("dry_core_radius_nx$(nx)", r.r_dry_m, tg, nx)
            set_m!("centre_t_final_nx$(nx)", r.T_centre_final, tg, nx)
            set_m!("tc_rel_l2_nx$(nx)", r.tc_rel_l2, tg, nx)
            set_m!("closure_max_drift_nx$(nx)", r.closure_drift_max, tg, nx)
        elseif tg == "dt_half_nx65"
            set_m!("cold_lid_thickness_dt_half_nx65", r.cold_lid_m, tg, nx)
            set_m!("centre_t_final_dt_half_nx65", r.T_centre_final, tg, nx)
        elseif startswith(tg, "dur_") || tg == "onset_2p00"
            set_m!("dur_cold_lid_frac_$(tg)", r.cold_lid_m / r.rf, tg, nx)
            set_m!("dur_tc_max_$(tg)", r.T_centre_max, tg, nx)
        elseif tg == "kimura_051"
            set_m!("cold_lid_thickness_kimura_051", r.cold_lid_m, tg, nx)
            set_m!("centre_t_max_kimura_051", r.T_centre_max, tg, nx)
        elseif tg == "law_safronov"
            set_m!("cold_lid_thickness_safronov", r.cold_lid_m, tg, nx)
            set_m!("centre_t_max_safronov", r.T_centre_max, tg, nx)
        elseif tg == "geom_disk2d"
            set_m!("geom_tc_max_disk2d", r.T_centre_max, tg, nx)
            set_m!("cold_lid_thickness_disk2d", r.cold_lid_m, tg, nx)
        elseif tg == "embryo_impact_nx65"
            set_m!("embryo_profile_rel_l2_nx65", r.tc_rel_l2, tg, nx)
            set_m!("embryo_enthalpy_rel_err_nx65", r.aux_primary, tg, nx)
        elseif tg == "coupled_vol_nx65"
            set_m!("coupled_rcore_nx65", r.aux_primary, tg, nx)
            set_m!("coupled_closure_max_nx65", r.closure_drift_max, tg, nx)
        end
    end

    ids = ATV.suite_metric_ids()
    metrics = [
        (; id, case=case_map[id], nx=nx_map[id], value=val_map[id], reference=refs[id]) for
        id in ids
    ]
    text = record_text(;
        id=ATV.SUITE_RECORD_ID,
        title="Progressive Accretion and Domain Telescoping Multi-Case Suite Validation",
        citation="One-dimensional dynamically growing spherical and cylindrical finite-volume references, analytical Sramek et al. (2012) impact-burial profiles, and Kimura et al. (2026) Case #051 benchmarks across 0/1/2-level telescoping, Nx = 33, 65, 129 refinement, timestep halving, accretion duration/onset sweeps, Safronov growth, 2-D vs 3-D geometry, and coupled 5-element differentiation/degassing/escape in benchmarks/validation_accretion_telescoping.jl",
        comment="Validation suite record of domain-telescoping invariance, grid/time convergence, accretion-duration cold-lid regimes, Kimura #051 comparison, embryo impact burial, and coupled 5-element conservation. Generated by tools/export_validation_accretion_telescoping.jl.",
        src_commit=commit,
        config_sha256=ATV.suite_config_sha256(),
        summary=ATV.expected_suite_summary(),
        keys=ATV.PSV.REQUIRED_CONFIG_KEYS[ATV.SUITE_RECORD_ID],
        metrics,
    )
    return _write_validated(text, record_path, DEFAULT_SUITE_RECORD_PATH)
end

"""
    run_export_cli(args=ARGS; src_commit=nothing, bench=nothing, check_clean_tree=true, dirty_status=nothing, repo_root=normpath(joinpath(@__DIR__, ".."))) -> Int

Command-line entry point for exporting CI and suite accretion-telescoping validation records.
"""
function run_export_cli(
    args::Vector{String}=ARGS;
    src_commit::Union{String,Nothing}=nothing,
    bench=nothing,
    check_clean_tree::Bool=true,
    dirty_status::Union{String,Nothing}=nothing,
    repo_root::String=normpath(joinpath(@__DIR__, "..")),
)::Int
    usage = "Usage: julia --project=. tools/export_validation_accretion_telescoping.jl [--accept-physics-change] [record_path] | --suite <run_dir> [record_path]"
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
            write_accretion_telescoping_record(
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

end # module AccretionTelescopingExport

if abspath(PROGRAM_FILE) == @__FILE__
    include(joinpath(@__DIR__, "..", "benchmarks", "validation_accretion_telescoping.jl"))
    exit(Base.invokelatest(AccretionTelescopingExport.run_export_cli, ARGS))
end
