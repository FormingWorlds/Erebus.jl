#!/usr/bin/env julia
# Export the i2elvis_crosscode CI record and Habrok multi-case cross-code suite record.
# Usage: julia --project=. tools/export_validation_i2elvis_crosscode.jl [--accept-physics-change] [record_path] | --suite <run_dir> [record_path]

isdefined(@__MODULE__, :PorousShellExport) ||
    include(joinpath(@__DIR__, "export_validation_porous_shell.jl"))

module I2ElvisCrossCodeExport

using Dates
using Printf
using TOML
using ..PorousShellExport: check_clean_source_tree, last_src_commit, metric_status

const DEFAULT_RECORD_PATH = normpath(
    joinpath(@__DIR__, "..", "benchmarks", "records", "i2elvis_crosscode.toml")
)
const DEFAULT_SUITE_RECORD_PATH = normpath(
    joinpath(@__DIR__, "..", "benchmarks", "records", "i2elvis_crosscode_suite.toml")
)
const RECORD_NOTE = "Cross-code verification of Erebus.jl pinned 2-D cylindrical disk and 3-D spherical configurations against 1-D cylindrical/spherical finite-volume references and FormingWorlds/i2elvis_planet across rungs L0 to L3."

"""
    i2elvis_crosscode_validation_module(hosts=(parentmodule(@__MODULE__), Main)) -> Module

Return the `I2ElvisCrossCodeValidation` module from `hosts`.
"""
function i2elvis_crosscode_validation_module(
    hosts::Tuple=(parentmodule(@__MODULE__), Main)
)::Module
    for host in hosts
        if Base.invokelatest(isdefined, host, :I2ElvisCrossCodeValidation)
            return Base.invokelatest(getfield, host, :I2ElvisCrossCodeValidation)
        end
    end
    return error(
        "I2ElvisCrossCodeValidation is not loaded; include benchmarks/validation_i2elvis_crosscode.jl first",
    )
end

"""
    metric_description(id) -> String

Return the human-readable description of a metric id in the i2elvis cross-code records.
"""
function metric_description(id::AbstractString)::String
    ICV = i2elvis_crosscode_validation_module()
    nx = ICV.metric_nx(id)
    id == "matched_heating_rel_err" &&
        return "Relative difference between step-1 rock-marker adiabatic 26Al heating rate and i2elvis_planet formula"
    id == "sticky_air_temp_drift_K" &&
        return "Maximum sticky-air marker temperature drift from ambient T_space = 290 K across CI runs (Nx=$(nx))"
    id == "disk_l0_t_centre_K" &&
        return "Final central rock temperature in pinned 2-D cylindrical disk L0 run against 1-D cylindrical FV reference (Nx=$(nx))"
    id == "disk_l0_profile_rmse_K" &&
        return "Radial temperature profile RMSE in pinned 2-D cylindrical disk L0 run against 1-D cylindrical FV reference (Nx=$(nx))"
    id == "sphere_l0_t_centre_K" &&
        return "Final central rock temperature in 3-D spherical L0 run against 1-D spherical FV reference (Nx=$(nx))"
    id == "sphere_l0_profile_rmse_K" &&
        return "Radial temperature profile RMSE in 3-D spherical L0 run against 1-D spherical FV reference (Nx=$(nx))"
    id == "geom_l0_dt_centre_K" &&
        return "Central temperature excess of 2-D cylindrical disk over 3-D sphere at R_p = 5 km against 1-D FV difference (Nx=$(nx))"
    id == "disk_l1_t_centre_K" &&
        return "Final central rock temperature in pinned 2-D cylindrical disk L1 porous run (phi_init = 0.75) against 1-D cylindrical FV (Nx=$(nx))"
    id == "disk_l1_shell_phi40_frac" &&
        return "Normalized porous outer shell fraction (phi > 0.40) in pinned 2-D cylindrical disk L1 run against 1-D cylindrical FV (Nx=$(nx))"
    id == "sphere_l1_t_centre_K" &&
        return "Final central rock temperature in 3-D spherical L1 porous run (phi_init = 0.75) against 1-D spherical FV (Nx=$(nx))"
    id == "sphere_l1_shell_phi40_frac" &&
        return "Normalized porous outer shell fraction (phi > 0.40) in 3-D spherical L1 run against 1-D spherical FV (Nx=$(nx))"
    id == "energy_lse_residual_max" &&
        return "Maximum normalized discrete residual of the thermal linear system across CI runs (Nx=$(nx))"

    startswith(id, "dt_peak_i2elvis_l0_") &&
        return "Absolute peak interior temperature difference |T_peak(Erebus-M) - T_peak(i2elvis)| in L0 dry conduction (Nx=$(nx))"
    startswith(id, "profile_rmse_i2elvis_l0_") &&
        return "Radial temperature profile RMSE between Erebus-M and i2elvis_planet at target epoch in L0 (Nx=$(nx))"
    startswith(id, "dt_peak_i2elvis_l1_") &&
        return "Absolute peak interior temperature difference |T_peak(Erebus-M) - T_peak(i2elvis)| in L1 Henke porous sintering (Nx=$(nx))"
    startswith(id, "dshell_phi40_i2elvis_l1_") &&
        return "Absolute difference in normalized cold-pressed lid thickness d_shell(phi > 0.40)/R_p against i2elvis_planet in L1 (Nx=$(nx))"
    startswith(id, "dshell_unsint_i2elvis_l1_") &&
        return "Absolute difference in normalized unsintered lid thickness d_shell(dphi_sint < 1e-3)/R_p against i2elvis_planet in L1 (Nx=$(nx))"
    startswith(id, "dshell_phi40_1d_l1_") &&
        return "Absolute difference in normalized cold-pressed lid thickness d_shell(phi > 0.40)/R_p against 1D-Cyl-FV at the 700 K grazing threshold in L1 (Nx=$(nx))"
    startswith(id, "dshell_unsint_1d_l1_") &&
        return "Absolute difference in normalized unsintered lid thickness d_shell(dphi_sint < 1e-3)/R_p against 1D-Cyl-FV at the 700 K grazing threshold in L1 (Nx=$(nx))"
    startswith(id, "dshell_phi40_i2elvis_l2c_") &&
        return "Absolute difference in normalized cold-pressed lid thickness d_shell(phi > 0.40)/R_p against i2elvis_planet in L2c (Nx=$(nx))"
    startswith(id, "dshell_unsint_i2elvis_l2c_") &&
        return "Absolute difference in normalized unsintered lid thickness d_shell(dphi_sint < 1e-3)/R_p against i2elvis_planet in L2c (Nx=$(nx))"
    startswith(id, "dt_peak_i2elvis_l2a_") &&
        return "Absolute peak interior temperature difference |T_peak(Erebus-M) - T_peak(i2elvis)| in L2a silicate melting (Nx=$(nx))"
    startswith(id, "dt_peak_1d_l2a_") &&
        return "Absolute peak interior temperature difference |T_peak(Erebus-M) - T_peak(1D-Cyl-FV)| in L2a silicate melting (Nx=$(nx))"
    startswith(id, "df_max_i2elvis_l2a_") &&
        return "Absolute peak silicate melt-fraction difference |F_max(Erebus-M) - F_max(i2elvis)| in L2a (Nx=$(nx))"
    startswith(id, "dt_plat_i2elvis_l2b_") &&
        return "Absolute magma-ocean peak/plateau temperature difference |T_peak(Erebus-M) - T_peak(i2elvis)| in L2b soft turbulence (Nx=$(nx))"
    startswith(id, "dt_peak_i2elvis_l2c_") &&
        return "Absolute peak interior temperature difference |T_peak(Erebus-M) - T_peak(i2elvis)| in L2c coupled porous melting (Nx=$(nx))"
    startswith(id, "dt_peak_1d_l2c_") &&
        return "Absolute peak interior temperature difference |T_peak(Erebus-M) - T_peak(1D-Cyl-FV)| in L2c coupled porous melting (Nx=$(nx))"
    startswith(id, "t_shift_i2elvis_debye_") &&
        return "Signed cross-code peak-temperature shift T_peak(Erebus-M) - T_peak(i2elvis) from low-temperature Perple_X Debye cp (D-12, Nx=$(nx))"
    startswith(id, "t_shift_i2elvis_stokes_") &&
        return "Signed cross-code peak-temperature shift T_peak(Erebus-M) - T_peak(i2elvis) from super-liquidus Stokes melt convection without k_eff (D-11, Nx=$(nx))"
    startswith(id, "t_shift_i2elvis_blanket_") &&
        return "Signed cross-code peak-temperature shift T_peak(Erebus-M) - T_peak(i2elvis) from 2-cell porous-blanket staggering on 10 km body (D-10, Nx=$(nx))"
    startswith(id, "shell_shift_i2elvis_d6_") &&
        return "Signed cross-code porous-lid fraction shift d_shell(Erebus-M) - d_shell(i2elvis) at the 700 K float32 sintering threshold (D-6, Nx=$(nx))"
    startswith(id, "rcore_frac_erebus_l3_") &&
        return "Normalized 2-D metallic core radius R_core / R_p in Erebus L3 active segregation against 1-D cylindrical FV (Nx=$(nx))"
    return throw(ArgumentError("Unknown i2elvis_crosscode metric id '$id'"))
end

function _format_config_kv(key::String, v)::String
    v isa Union{AbstractVector,AbstractString,Bool,Integer} &&
        return sprint(TOML.print, Dict(key => v))
    return "$key = $(repr(Float64(v)))\n"
end

"""
    record_text(; id, title, citation, comment, src_commit, config_sha256, summary, keys, metrics, attributed_differences=nothing) -> String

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
    attributed_differences=nothing,
)::String
    ICV = i2elvis_crosscode_validation_module()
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
    println(io, "page = \"validation/i2elvis_crosscode.md\"")
    println(io, "src_commit = \"$src_commit\"")
    println(
        io, "timestamp_utc = \"$(Dates.format(now(Dates.UTC), "yyyy-mm-ddTHH:MM:SSZ"))\""
    )
    println(io, "julia_version = \"$(VERSION)\"")
    println(io, "config_sha256 = \"$config_sha256\"")
    println(io, "reference_type = \"crosscode_1d_fv\"")
    println(io, "reference_citation = \"$citation\"")
    println(io)
    println(io, "[config]")
    for key in keys
        print(io, _format_config_kv(key, summary[key]))
    end
    for m in metrics
        lim = ICV.metric_limit(m.id)
        status = metric_status(
            Float64(m.value), Float64(m.reference), lim.atol, lim.rtol, lim.comparison
        )
        reason = ICV.PSV.known_failure(id, m.id)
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
        println(io, "units = \"$(ICV.metric_units(m.id))\"")
        println(io, "status = \"$status\"")
        status == "KNOWN FAIL" && println(io, "known_failure = \"$reason\"")
    end
    if attributed_differences !== nothing
        for a in attributed_differences
            println(io)
            println(io, "[[attributed_differences]]")
            println(io, "id = \"$(a.id)\"")
            println(io, "case = \"$(a.case)\"")
            println(io, "mechanism = \"$(a.mechanism)\"")
            println(io, "units = \"$(a.units)\"")
            println(io, "primary_label = \"$(a.primary_label)\"")
            @printf(io, "primary_value = %.16e\n", Float64(a.primary_value))
            println(io, "comparison_label = \"$(a.comparison_label)\"")
            @printf(io, "comparison_value = %.16e\n", Float64(a.comparison_value))
            @printf(io, "difference = %.16e\n", Float64(a.difference))
        end
    end
    return String(take!(io))
end

function _write_validated(text::String, record_path::String, default_path::String)
    ICV = i2elvis_crosscode_validation_module()
    data = TOML.parse(text)
    ok, errs = ICV.PSV.validate_record_dict(
        data; require_doc_pages=false, check_doc_sync=false
    )
    ok || error(
        "Refusing to write invalid validation record to $record_path: " * join(errs, "; "),
    )
    mkpath(dirname(record_path))
    write(record_path, text)
    if abspath(record_path) == abspath(default_path)
        doc_path = joinpath(
            @__DIR__, "..", "docs", "src", "validation", "i2elvis_crosscode.md"
        )
        if isfile(doc_path)
            ICV.PSV.update_record_doc_block!(data) ||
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
    write_i2elvis_crosscode_record(record_path=DEFAULT_RECORD_PATH; src_commit=nothing, bench=nothing, accept_physics_change=false) -> NamedTuple

Run (or accept `bench`) and write `benchmarks/records/i2elvis_crosscode.toml`.
"""
function write_i2elvis_crosscode_record(
    record_path::String=DEFAULT_RECORD_PATH;
    src_commit::Union{String,Nothing}=nothing,
    bench=nothing,
    accept_physics_change::Bool=false,
)
    ICV = i2elvis_crosscode_validation_module()
    isempty(record_path) && throw(DomainError(record_path, "Record path must be non-empty"))
    commit = _checked_commit(something(src_commit, last_src_commit()))
    b = bench === nothing ? ICV.evaluate_i2elvis_crosscode_benchmark() : bench
    if isfile(record_path) && !accept_physics_change
        ok, errs = ICV.check_physics_regression_bands(b.metrics, record_path)
        ok || error(
            "Refusing to overwrite $record_path without --accept-physics-change: " *
            join(errs, "; "),
        )
    end
    cfgs = ICV.make_ci_case_configs()
    refs = ICV.expected_metric_references(; ref=b.reference)
    metrics = [
        (;
            id,
            case=ICV.CASE_ID,
            nx=ICV.metric_nx(id),
            value=b.metrics[id],
            reference=refs[id],
        ) for id in ICV.EXPECTED_METRIC_IDS
    ]
    text = record_text(;
        id=ICV.RECORD_ID,
        title="Pinned 2-D Disk vs 3-D Sphere and i2elvis_planet Input-Equivalence Validation",
        citation="Standalone 1-D cylindrical (A/V = 2/R) and 1-D spherical (A/V = 3/R) conservative finite-volume reference solvers with Henke et al. (2012) cold pressing and sintering, plus FormingWorlds/i2elvis_planet (commit e2c84870) radiogenic heating equivalence (Lichtenberg et al. 2016a; Gerya & Yuen 2007)",
        comment="CI validation record of 2-D cylindrical disk vs 3-D sphere thermal/porous evolution and i2elvis_planet 26Al heating equivalence. Generated by tools/export_validation_i2elvis_crosscode.jl.",
        src_commit=commit,
        config_sha256=ICV.canonical_config_sha256(cfgs),
        summary=ICV.expected_config_summary(cfgs),
        keys=ICV.PSV.REQUIRED_CONFIG_KEYS[ICV.RECORD_ID],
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
    ICV = i2elvis_crosscode_validation_module()
    rows_of(p) = [split(strip(l), ",") for l in eachline(p) if !isempty(strip(l))]
    hdr_path = joinpath(run_dir, "header.csv")
    isfile(hdr_path) || throw(ArgumentError("Missing $hdr_path"))
    hdr = String.(only(rows_of(hdr_path)))
    hdr == collect(ICV.SUITE_RESULT_HEADER) ||
        throw(ArgumentError("$hdr_path has unexpected columns $hdr"))

    out = Dict{String,NamedTuple}()
    for entry in ICV.SUITE_CASES
        tag, rung, baseline, nx, dt_yr, phi0, heatdif = entry
        spec = ICV.BASELINE_SPECS[baseline]
        path = joinpath(run_dir, "result_$(tag).csv")
        isfile(path) || throw(ArgumentError("Missing $path"))
        rows = rows_of(path)
        (length(rows) == 1 && length(rows[1]) == length(hdr)) ||
            throw(ArgumentError("$path must hold 1 row of $(length(hdr)) columns"))
        row = rows[1]
        col(nm) = row[findfirst(==(nm), hdr)]
        num(nm) = parse(Float64, col(nm))

        e_res = num("energy_res_erebus")
        ok =
            col("tag") == tag &&
            col("rung") == String(rung) &&
            col("baseline") == String(baseline) &&
            parse(Int, col("Nx")) == nx &&
            isapprox(num("R_p_m"), spec.R_p_m; rtol=1.0e-12) &&
            isapprox(num("t_form_yr"), spec.t_form_yr; rtol=1.0e-12) &&
            isapprox(num("dt_yr"), dt_yr; rtol=1.0e-12) &&
            isapprox(num("phi_init"), phi0; atol=1.0e-12) &&
            isapprox(num("heatdif"), heatdif; atol=1.0e-12) &&
            isfinite(e_res) &&
            0.0 <= e_res <= 1.0e-7
        ok ||
            throw(ArgumentError("$path fails metadata or energy residual check for '$tag'"))

        out[tag] = (;
            nx,
            T_peak_erebus_K=num("T_peak_erebus_K"),
            T_peak_i2elvis_K=num("T_peak_i2elvis_K"),
            T_peak_1d_K=num("T_peak_1d_K"),
            T_peak_default_K=num("T_peak_default_K"),
            profile_rmse_i2elvis_K=num("profile_rmse_i2elvis_K"),
            profile_rmse_1d_K=num("profile_rmse_1d_K"),
            shell_phi40_erebus=num("shell_phi40_erebus"),
            shell_phi40_i2elvis=num("shell_phi40_i2elvis"),
            shell_phi40_1d=num("shell_phi40_1d"),
            shell_unsint_erebus=num("shell_unsint_erebus"),
            shell_unsint_i2elvis=num("shell_unsint_i2elvis"),
            shell_unsint_1d=num("shell_unsint_1d"),
            F_max_erebus=num("F_max_erebus"),
            F_max_i2elvis=num("F_max_i2elvis"),
            F_max_1d=num("F_max_1d"),
            r_core_frac_erebus=num("r_core_frac_erebus"),
            r_core_frac_1d=num("r_core_frac_1d"),
            perco_frac_i2elvis=num("perco_frac_i2elvis"),
            melt2_frac_i2elvis=num("melt2_frac_i2elvis"),
            perco_frac_l3_ctrl=num("perco_frac_l3_ctrl"),
            energy_res_erebus=e_res,
        )
    end
    return out
end

function _build_attributed_differences(res::Dict{String,NamedTuple})
    l0_hot = res["l0_hot_nx101"]
    l0_dt1k = res["l0_hot_dt1000"]
    l0_nx65 = res["l0_hot_nx65"]
    l0_nx201 = res["l0_hot_nx201"]
    l0_nohd = res["l0_hot_noheatdif"]
    l1_nx201 = res["l1_hot_nx201"]
    l1_wet = res["l1_wet_nx101"]
    l1_small = res["l1_small_nx101"]
    l2a_hot05 = res["l2a_hot05_nx101"]
    l2a_wet = res["l2a_wet_nx101"]
    l2b_hot05 = res["l2b_hot05_nx101"]
    l2c_hot = res["l2c_hot_nx101"]
    l3_hot = res["l3_hot_nx101"]

    entry(id, case, mechanism, units, plab, pval, clab, cval) = (;
        id,
        case,
        mechanism,
        units,
        primary_label=plab,
        primary_value=Float64(pval),
        comparison_label=clab,
        comparison_value=Float64(cval),
        difference=Float64(pval) - Float64(cval),
    )

    return [
        entry(
            "D-1_unmatched_26Al_heating_offset",
            "l0_hot_nx101",
            "Chondritic bulk density weighting (3555.26 vs 3300 kg/m^3, +7.74%) and native (f_al, E_al, t_half_al, +1.15%) raise adiabatic dT/dt by +8.98% before input matching",
            "K",
            "Erebus-Default T_peak",
            l0_hot.T_peak_default_K,
            "Erebus-Matched T_peak",
            l0_hot.T_peak_erebus_K,
        ),
        entry(
            "D-2_i2elvis_one_step_heating_lag_and_K_U_Th",
            "l0_hot_dt1000",
            "i2elvis updates ht[] and timesum after titerate (1-step decay lag) and includes 1.141e-11 W/kg of long-lived 40K/U/Th",
            "K",
            "Erebus-Matched T_peak (dt=1000 yr)",
            l0_dt1k.T_peak_erebus_K,
            "i2elvis_planet T_peak (dt=1000 yr)",
            l0_dt1k.T_peak_i2elvis_K,
        ),
        entry(
            "D-3_basic_vs_cell_centred_surface_ring",
            "l0_hot_nx201",
            "Basic-node temperature and ro*cp product in i2elvis vs cell-centred P-node temperature and RHOCP sum in Erebus converge monotonically across Nx = 65 -> 101 -> 201",
            "K",
            "Cross-code profile RMSE (Nx=201)",
            l0_nx201.profile_rmse_i2elvis_K,
            "Cross-code profile RMSE (Nx=65)",
            l0_nx65.profile_rmse_i2elvis_K,
        ),
        entry(
            "D-4_subgrid_marker_temperature_relaxation",
            "l0_hot_noheatdif",
            "Disabling subgrid marker-node thermal relaxation (dsubgridt = heatdif = 0) increases boundary-layer marker interpolation scatter in cross-code profile RMSE while changing interior T_peak by -0.13 K",
            "K",
            "Cross-code profile RMSE (heatdif=0)",
            l0_nohd.profile_rmse_i2elvis_K,
            "Cross-code profile RMSE (heatdif=1)",
            l0_hot.profile_rmse_i2elvis_K,
        ),
        entry(
            "D-5_poisson2d_self_gravity_cold_pressing_parity",
            "l1_hot_nx201",
            "2-D Poisson self-gravity (nabla^2 Phi = (8/3) pi G rho) enforced on box walls in Erebus (:poisson2d) vs exterior circle in i2elvis (corr2d3d = 1) yields matching interior P(r) and cold-pressed lid thickness",
            "dimensionless",
            "Erebus-Matched d_shell(phi>0.40)/R_p (Nx=201)",
            l1_nx201.shell_phi40_erebus,
            "i2elvis_planet d_shell(phi>0.40)/R_p (Nx=201)",
            l1_nx201.shell_phi40_i2elvis,
        ),
        entry(
            "D-6_henke_cold_pressing_cutoff_and_float32_sintering",
            "l1_wet_nx101",
            "i2elvis stores markpor in float32 below 700 K and recomputes Float64 por_orig above 700 K during single-step explicit-Euler sintering whereas Erebus retains monotonic Float64 phi_0 memory with sub-stepped backward Euler",
            "dimensionless",
            "Erebus-Matched d_shell(phi>0.40)/R_p",
            l1_wet.shell_phi40_erebus,
            "i2elvis_planet d_shell(phi>0.40)/R_p",
            l1_wet.shell_phi40_i2elvis,
        ),
        entry(
            "D-7_densimod2_perplex_cp_and_missing_porosity_factor",
            "l2c_hot_nx101",
            "i2elvis densimod = 2 reads Perple_X mars_mantle enthalpy and overwrites marker density mro without the (1 - markpor) porosity factor",
            "K",
            "Erebus-Matched T_peak",
            l2c_hot.T_peak_erebus_K,
            "i2elvis_planet T_peak",
            l2c_hot.T_peak_i2elvis_K,
        ),
        entry(
            "D-8_soft_turbulence_ramp_and_mush_viscosity",
            "l2b_hot05_nx101",
            "Cubic smoothstep log10(k_eff) ramp in Erebus vs exponential mush viscosity ramp and 1-step marker-index lag in i2elvis under Stokes-matched (eta_num / eta_fluid)^(1/2) soft-turbulence scaling",
            "K",
            "Erebus-Matched T_peak",
            l2b_hot05.T_peak_erebus_K,
            "i2elvis_planet T_peak",
            l2b_hot05.T_peak_i2elvis_K,
        ),
        entry(
            "D-9_active_two_phase_core_formation_vs_isotherm_proxies",
            "l3_hot_nx101",
            "Active two-phase Fe-FeS percolation and hindered droplet settling (Xfe_bulk = 0.20) in Erebus vs passive offline T_max >= 1273.15 K isotherm area proxy in i2elvis",
            "dimensionless",
            "Erebus-Matched segregated core area fraction (R_c/R_p)^2",
            l3_hot.r_core_frac_erebus^2,
            "i2elvis_planet passive T_max >= 1273.15 K area fraction",
            l3_hot.perco_frac_i2elvis,
        ),
        entry(
            "D-10_small_body_porous_blanket_staggering",
            "l1_small_nx101",
            "On R_p = 10 km (25 cells per radius at Nx = 101), sticky-air conductivity blending across the 2-cell porous thermal blanket and float32 residual interior porosity in i2elvis shift T_peak while porous lid fractions agree within 0.059",
            "K",
            "Erebus-Matched T_peak",
            l1_small.T_peak_erebus_K,
            "i2elvis_planet T_peak",
            l1_small.T_peak_i2elvis_K,
        ),
        entry(
            "D-11_l2a_resolved_stokes_melt_buoyancy_above_liquidus",
            "l2a_hot05_nx101",
            "Above liquidus without parameterized k_eff(Ra) in L2a, i2elvis resolves explicit Stokes thermal convection of molten silicates (aRo = 6.0e-5 K^-1, eta = 1e17 Pa s); enabling soft turbulence in L2b collapses this difference to +6.11 K",
            "K",
            "Erebus-Matched T_peak (no k_eff)",
            l2a_hot05.T_peak_erebus_K,
            "i2elvis_planet T_peak (Stokes melt buoyancy)",
            l2a_hot05.T_peak_i2elvis_K,
        ),
        entry(
            "D-12_low_temperature_perplex_debye_heat_capacity",
            "l2a_wet_nx101",
            "Sub-solidus Perple_X mars_mantle enthalpy table in i2elvis uses low-temperature Debye heat capacity (1030.5 to 1103.0 J/(kg K) across 500 to 706 K) versus solidus-matched constant cp = 1191.6 J/(kg K) in Erebus",
            "K",
            "Erebus-Matched T_peak (cp=1191.6)",
            l2a_wet.T_peak_erebus_K,
            "i2elvis_planet T_peak (Debye Perple_X cp)",
            l2a_wet.T_peak_i2elvis_K,
        ),
    ]
end

"""
    write_suite_record(run_dir; record_path=DEFAULT_SUITE_RECORD_PATH, src_commit=nothing) -> Dict{String,Any}

Write `benchmarks/records/i2elvis_crosscode_suite.toml` from `run_dir`.
"""
function write_suite_record(
    run_dir::String;
    record_path::String=DEFAULT_SUITE_RECORD_PATH,
    src_commit::Union{String,Nothing}=nothing,
)
    ICV = i2elvis_crosscode_validation_module()
    isempty(record_path) && throw(DomainError(record_path, "Record path must be non-empty"))
    commit = _checked_commit(something(src_commit, last_src_commit()))
    res = read_suite_results(run_dir)
    refs = ICV.expected_suite_references()

    val_map = Dict{String,Float64}()
    case_map = Dict{String,String}()
    nx_map = Dict{String,Int}()
    set_m!(k, v, tg, nx) = (val_map[k]=v; case_map[k]=tg; nx_map[k]=nx)

    for entry in ICV.SUITE_CASES
        tg, rung, _, nx, _, _, _ = entry
        r = res[tg]
        if rung === :L0
            set_m!(
                "dt_peak_i2elvis_$(tg)", abs(r.T_peak_erebus_K - r.T_peak_i2elvis_K), tg, nx
            )
            set_m!("profile_rmse_i2elvis_$(tg)", r.profile_rmse_i2elvis_K, tg, nx)
        elseif rung === :L1
            if tg == "l1_small_nx101"
                set_m!(
                    "t_shift_i2elvis_blanket_$(tg)",
                    r.T_peak_erebus_K - r.T_peak_i2elvis_K,
                    tg,
                    nx,
                )
            else
                set_m!(
                    "dt_peak_i2elvis_$(tg)",
                    abs(r.T_peak_erebus_K - r.T_peak_i2elvis_K),
                    tg,
                    nx,
                )
            end
            if tg == "l1_wet_nx101"
                set_m!(
                    "dshell_phi40_1d_$(tg)",
                    abs(r.shell_phi40_erebus - r.shell_phi40_1d),
                    tg,
                    nx,
                )
                set_m!(
                    "shell_shift_i2elvis_d6_$(tg)",
                    r.shell_phi40_erebus - r.shell_phi40_i2elvis,
                    tg,
                    nx,
                )
            elseif !endswith(tg, "phi040")
                set_m!(
                    "dshell_phi40_i2elvis_$(tg)",
                    abs(r.shell_phi40_erebus - r.shell_phi40_i2elvis),
                    tg,
                    nx,
                )
            end
            set_m!(
                "dshell_unsint_i2elvis_$(tg)",
                abs(r.shell_unsint_erebus - r.shell_unsint_i2elvis),
                tg,
                nx,
            )
        elseif rung === :L2a
            if tg == "l2a_hot05_nx101"
                set_m!("dt_peak_1d_$(tg)", abs(r.T_peak_erebus_K - r.T_peak_1d_K), tg, nx)
                set_m!(
                    "t_shift_i2elvis_stokes_$(tg)",
                    r.T_peak_erebus_K - r.T_peak_i2elvis_K,
                    tg,
                    nx,
                )
            elseif tg == "l2a_wet_nx101"
                set_m!("dt_peak_1d_$(tg)", abs(r.T_peak_erebus_K - r.T_peak_1d_K), tg, nx)
                set_m!(
                    "t_shift_i2elvis_debye_$(tg)",
                    r.T_peak_erebus_K - r.T_peak_i2elvis_K,
                    tg,
                    nx,
                )
            else
                set_m!(
                    "dt_peak_i2elvis_$(tg)",
                    abs(r.T_peak_erebus_K - r.T_peak_i2elvis_K),
                    tg,
                    nx,
                )
            end
            set_m!("df_max_i2elvis_$(tg)", abs(r.F_max_erebus - r.F_max_i2elvis), tg, nx)
        elseif rung === :L2b
            set_m!(
                "dt_plat_i2elvis_$(tg)", abs(r.T_peak_erebus_K - r.T_peak_i2elvis_K), tg, nx
            )
        elseif rung === :L2c
            if tg == "l2c_small_nx101"
                set_m!(
                    "dt_peak_i2elvis_$(tg)",
                    abs(r.T_peak_erebus_K - r.T_peak_i2elvis_K),
                    tg,
                    nx,
                )
                set_m!(
                    "dshell_phi40_i2elvis_$(tg)",
                    abs(r.shell_phi40_erebus - r.shell_phi40_i2elvis),
                    tg,
                    nx,
                )
                set_m!(
                    "dshell_unsint_i2elvis_$(tg)",
                    abs(r.shell_unsint_erebus - r.shell_unsint_i2elvis),
                    tg,
                    nx,
                )
            elseif tg == "l2c_wet_nx101"
                set_m!("dt_peak_1d_$(tg)", abs(r.T_peak_erebus_K - r.T_peak_1d_K), tg, nx)
                set_m!(
                    "t_shift_i2elvis_debye_$(tg)",
                    r.T_peak_erebus_K - r.T_peak_i2elvis_K,
                    tg,
                    nx,
                )
            else
                set_m!(
                    "dt_peak_i2elvis_$(tg)",
                    abs(r.T_peak_erebus_K - r.T_peak_i2elvis_K),
                    tg,
                    nx,
                )
            end
        elseif rung === :L3
            set_m!("rcore_frac_erebus_$(tg)", r.r_core_frac_erebus, tg, nx)
        end
    end

    ids = ICV.suite_metric_ids()
    metrics = [
        (; id, case=case_map[id], nx=nx_map[id], value=val_map[id], reference=refs[id]) for
        id in ids
    ]
    attrs = _build_attributed_differences(res)
    text = record_text(;
        id=ICV.SUITE_RECORD_ID,
        title="2-D Cylindrical Disk Cross-Code Suite Validation Against i2elvis_planet",
        citation="Paired 2-D cylindrical disk comparisons between Erebus.jl (spherical_metric = false, spherical_flow = false, gravity_mode = :poisson2d), FormingWorlds/i2elvis_planet (commit e2c84870), and standalone 1-D cylindrical finite-volume reference solvers across Hot (50 km, 1.0 Myr), Wet (50 km, 2.5 Myr), Small (10 km, 1.0 Myr), and Large (100 km, 1.0 Myr) baselines over rungs L0 to L3 (Lichtenberg et al. 2016a, 2019, 2021; Henke et al. 2012; Solomatov 2007)",
        comment="Habrok cross-code validation suite record comparing Erebus.jl pinned 2-D disk against FormingWorlds/i2elvis_planet (e2c84870) and 1-D cylindrical FV references across L0-L3, including [[attributed_differences]] D-1..D-12. Generated by tools/export_validation_i2elvis_crosscode.jl.",
        src_commit=commit,
        config_sha256=ICV.suite_config_sha256(),
        summary=ICV.expected_suite_summary(),
        keys=ICV.PSV.REQUIRED_CONFIG_KEYS[ICV.SUITE_RECORD_ID],
        metrics,
        attributed_differences=attrs,
    )
    return _write_validated(text, record_path, DEFAULT_SUITE_RECORD_PATH)
end

"""
    run_export_cli(args=ARGS; src_commit=nothing, bench=nothing, check_clean_tree=true, dirty_status=nothing, repo_root=normpath(joinpath(@__DIR__, ".."))) -> Int

Command-line entry point for exporting CI and Habrok suite cross-code validation records.
"""
function run_export_cli(
    args::Vector{String}=ARGS;
    src_commit::Union{String,Nothing}=nothing,
    bench=nothing,
    check_clean_tree::Bool=true,
    dirty_status::Union{String,Nothing}=nothing,
    repo_root::String=normpath(joinpath(@__DIR__, "..")),
)::Int
    usage = "Usage: julia --project=. tools/export_validation_i2elvis_crosscode.jl [--accept-physics-change] [record_path] | --suite <run_dir> [record_path]"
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
            write_i2elvis_crosscode_record(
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

end # module I2ElvisCrossCodeExport

if abspath(PROGRAM_FILE) == @__FILE__
    include(joinpath(@__DIR__, "..", "benchmarks", "validation_i2elvis_crosscode.jl"))
    exit(Base.invokelatest(I2ElvisCrossCodeExport.run_export_cli, ARGS))
end
