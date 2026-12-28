#!/usr/bin/env julia
# Run the volatile-transport validation suite cases (grid convergence, half-dt, magma-ocean
# formation-time sweep, hydrous serpentine venting sweep, and body-radius escape sweep) and
# write CSV files for suite export and figure generation.
# Usage: julia --project=. scripts/run_validation_volatile_transport.jl <out_dir> [tag ...]

include(joinpath(@__DIR__, "..", "benchmarks", "validation_volatile_transport.jl"))
using .VolatileTransportValidation:
    R_PLANET_CASE,
    SUITE_CANONICAL_TAG,
    SUITE_CASES,
    SUITE_RESULT_HEADER,
    make_volatile_case_config,
    make_hydrous_venting_config,
    solve_volatile_planetesimal_1d,
    solve_hydrous_venting_sphere_1d,
    run_volatile_case_2d,
    run_hydrous_venting_case_2d

"""
    write_csv(path, header, cols...) -> Nothing

Write column vectors `cols...` as comma-separated rows under `header` to `path`.
"""
function write_csv(path::String, header::String, cols...)
    tmp = "$(path).tmp_$(getpid())"
    open(tmp, "w") do io
        println(io, header)
        for row in zip(cols...)
            println(io, join(row, ","))
        end
    end
    mv(tmp, path; force=true)
    return nothing
end

"""
    write_1d_profiles(outdir) -> Nothing

Write 1-D radial reference profiles and 1-D dense regime curves to `outdir`.
"""
function write_1d_profiles(outdir::String)
    ref_mo = solve_volatile_planetesimal_1d()
    write_csv(
        joinpath(outdir, "profile_1d_mo.csv"),
        "r_m,r_frac,T_K,T_max_K,Xfe,w_H2O_wtpct,C_C_ppm,C_S_ppm,C_fe_C_ppm,C_fe_S_ppm",
        ref_mo.r,
        ref_mo.r ./ R_PLANET_CASE,
        ref_mo.T,
        ref_mo.T_max,
        ref_mo.Xfe,
        ref_mo.w_H2O,
        ref_mo.C_C,
        ref_mo.C_S,
        ref_mo.C_fe_C,
        ref_mo.C_fe_S,
    )

    # Dense 1-D formation-time curves for smooth plotting
    tf_mo = vcat(range(0.15, 0.55; length=17), range(0.70, 2.60; length=8))
    ret_h_mo = Float64[]
    core_c_mo = Float64[]
    out_h_mo = Float64[]
    for tf in tf_mo
        # Equal steps of 2000 yr: longer steps keep too much hydrogen in early bodies
        r = solve_volatile_planetesimal_1d(;
            t_form_yr=tf * 1.0e6, steps_yr=fill(2.0e3, 275), Nr=200
        )
        push!(ret_h_mo, r.f_retained_H)
        push!(core_c_mo, r.f_core_C)
        push!(out_h_mo, r.f_outgas_H)
    end
    write_csv(
        joinpath(outdir, "curve_1d_mo_tform.csv"),
        "t_form_myr,f_retained_H,f_core_C,f_outgas_H",
        tf_mo,
        ret_h_mo,
        core_c_mo,
        out_h_mo,
    )

    tf_hyd = collect(range(1.05, 3.50; length=19))
    ret_w_hyd = Float64[]
    lost_w_hyd = Float64[]
    tc_hyd = Float64[]
    for tf in tf_hyd
        r = solve_hydrous_venting_sphere_1d(; t_form_yr=tf * 1.0e6, Nr=140)
        push!(ret_w_hyd, r.f_water_retained)
        push!(lost_w_hyd, r.f_water_lost)
        push!(tc_hyd, r.T_centre_max)
    end
    write_csv(
        joinpath(outdir, "curve_1d_hyd_tform.csv"),
        "t_form_myr,f_water_retained,f_water_lost,T_centre_max_K",
        tf_hyd,
        ret_w_hyd,
        lost_w_hyd,
        tc_hyd,
    )

    rp_km_grid = [30.0, 35.0, 42.0, 50.0, 75.0, 110.0, 150.0, 220.0, 300.0, 450.0]
    esc_tot_1d = Float64[]
    esc_h2_1d = Float64[]
    esc_co_1d = Float64[]
    esc_co2_1d = Float64[]
    for rk in rp_km_grid
        r = solve_volatile_planetesimal_1d(; R_p=rk * 1000.0, Nr=140)
        push!(esc_tot_1d, r.esc_frac_total)
        tot_h2 = r.M_atm[:H2] + r.M_escaped[:H2]
        tot_co = r.M_atm[:CO] + r.M_escaped[:CO]
        tot_co2 = r.M_atm[:CO2] + r.M_escaped[:CO2]
        push!(esc_h2_1d, tot_h2 > 0.0 ? r.M_escaped[:H2] / tot_h2 : 0.0)
        push!(esc_co_1d, tot_co > 0.0 ? r.M_escaped[:CO] / tot_co : 0.0)
        push!(esc_co2_1d, tot_co2 > 0.0 ? r.M_escaped[:CO2] / tot_co2 : 0.0)
    end
    write_csv(
        joinpath(outdir, "curve_1d_escape_rp.csv"),
        "R_p_km,esc_frac_total,esc_frac_H2,esc_frac_CO,esc_frac_CO2",
        rp_km_grid,
        esc_tot_1d,
        esc_h2_1d,
        esc_co_1d,
        esc_co2_1d,
    )
    return nothing
end

"""
    run_suite_entry(outdir, entry) -> String

Execute one tuple of `SUITE_CASES`, save radial profile CSV (when applicable) and
`result_<tag>.csv`, and return the CSV summary line.
"""
function run_suite_entry(outdir::String, entry)
    tag, kind, nx, rp, lbox, tf_myr, dt_yr, nst = entry
    if haskey(SUITE_CANONICAL_TAG, tag)
        src_tag = SUITE_CANONICAL_TAG[tag]
        src_path = joinpath(outdir, "result_$(src_tag).csv")
        if isfile(src_path)
            cols = split(strip(read(src_path, String)), ",")
            cols[1] = tag
            row = join(cols, ",")
            res_tmp = joinpath(outdir, ".result_$(tag)_$(getpid()).tmp")
            write(res_tmp, row * "\n")
            mv(res_tmp, joinpath(outdir, "result_$(tag).csv"); force=true)
            return row
        end
    end
    if kind === :mo
        cfg = make_volatile_case_config(;
            Nx=nx, R_p=rp, L_box=lbox, t_form_yr=tf_myr * 1.0e6, dt_yr=dt_yr, n_steps=nst
        )
        r = run_volatile_case_2d(cfg)
        write_csv(joinpath(outdir, "steps_$(tag).csv"), "dt_yr", r.steps_yr)
        if startswith(tag, "grid_nx")
            write_csv(
                joinpath(outdir, "profile_$(tag).csv"),
                "r_m,r_frac,T_K,Xfe,XH2O_wtpct,XC_ppm",
                r.r_bin,
                r.r_bin ./ rp,
                r.T_bin,
                r.Xfe_bin,
                r.XH2O_bin,
                r.XC_bin,
            )
        end
        drift_max = max(
            r.closure_H_drift,
            r.closure_C_drift,
            r.closure_N_drift,
            r.closure_S_drift,
            r.closure_O_drift,
        )
        row_map = Dict{String,Any}(
            "tag" => tag,
            "kind" => "mo",
            "Nx" => nx,
            "R_planet_m" => rp,
            "t_form_myr" => tf_myr,
            "dt_yr" => dt_yr,
            "n_steps" => r.n_steps,
            "dx" => r.dx,
            "rcore" => r.rcore,
            "rcore_ref" => r.rcore_ref,
            "T_centre" => r.T_centre,
            "T_centre_ref" => r.T_centre_ref,
            "f_core_C" => r.f_core_C,
            "f_core_C_ref" => r.f_core_C_ref,
            "f_core_S" => r.f_core_S,
            "f_core_S_ref" => r.f_core_S_ref,
            "f_outgas_H" => r.f_outgas_H,
            "f_outgas_H_ref" => r.f_outgas_H_ref,
            "f_outgas_C" => r.f_outgas_C,
            "f_outgas_C_ref" => r.f_outgas_C_ref,
            "f_graphite_C" => r.f_graphite_C,
            "f_graphite_C_ref" => r.f_graphite_C_ref,
            "f_retained_primary" => r.f_retained_H,
            "f_retained_primary_ref" => r.f_retained_H_ref,
            "esc_frac_total" => r.esc_frac_total,
            "esc_frac_total_ref" => r.esc_frac_total_ref,
            "closure_drift_max" => drift_max,
            "energy_res" => r.energy_lse_residual,
            "water_added_share" => NaN,
            "water_added_kg" => NaN,
        )
    else
        dur_yr = nst * dt_yr
        cfg = make_hydrous_venting_config(;
            Nx=nx,
            R_p=rp,
            L_box=lbox,
            t_form_yr=tf_myr * 1.0e6,
            dt_yr=dt_yr,
            duration_yr=dur_yr,
        )
        r = run_hydrous_venting_case_2d(cfg)
        row_map = Dict{String,Any}(
            "tag" => tag,
            "kind" => "hyd",
            "Nx" => nx,
            "R_planet_m" => rp,
            "t_form_myr" => tf_myr,
            "dt_yr" => dt_yr,
            "n_steps" => nst,
            "dx" => r.dx,
            "rcore" => NaN,
            "rcore_ref" => NaN,
            "T_centre" => r.T_centre,
            "T_centre_ref" => r.T_centre_ref,
            "f_core_C" => NaN,
            "f_core_C_ref" => NaN,
            "f_core_S" => NaN,
            "f_core_S_ref" => NaN,
            "f_outgas_H" => NaN,
            "f_outgas_H_ref" => NaN,
            "f_outgas_C" => NaN,
            "f_outgas_C_ref" => NaN,
            "f_graphite_C" => NaN,
            "f_graphite_C_ref" => NaN,
            "f_retained_primary" => r.f_water_retained,
            "f_retained_primary_ref" => r.f_water_retained_ref,
            "esc_frac_total" => NaN,
            "esc_frac_total_ref" => NaN,
            "closure_drift_max" => r.water_drift,
            "energy_res" => r.energy_lse_residual,
            "water_added_share" => r.water_added_share,
            "water_added_kg" => r.M_water_added,
        )
    end
    row = join((row_map[col] for col in SUITE_RESULT_HEADER), ",")
    res_tmp = joinpath(outdir, ".result_$(tag)_$(getpid()).tmp")
    write(res_tmp, row * "\n")
    mv(res_tmp, joinpath(outdir, "result_$(tag).csv"); force=true)
    return row
end

if abspath(PROGRAM_FILE) == @__FILE__
    isempty(ARGS) &&
        error("Usage: run_validation_volatile_transport.jl <out_dir> [profiles | tag ...]")
    outdir = mkpath(ARGS[1])
    known = Set(e[1] for e in SUITE_CASES)
    explicit_args = length(ARGS) > 1 ? ARGS[2:end] : String[]
    want_profiles = isempty(explicit_args) || ("profiles" in explicit_args)
    tags = if isempty(explicit_args)
        [e[1] for e in SUITE_CASES]
    else
        filter(!=("profiles"), explicit_args)
    end
    unknown = [t for t in tags if !(t in known)]
    isempty(unknown) || throw(ArgumentError("Unknown suite tag(s): $(join(unknown, ", "))"))

    hdr_tmp = joinpath(outdir, ".header_$(getpid()).tmp")
    write(hdr_tmp, join(SUITE_RESULT_HEADER, ",") * "\n")
    mv(hdr_tmp, joinpath(outdir, "header.csv"); force=true)

    want_profiles && write_1d_profiles(outdir)
    for entry in SUITE_CASES
        if entry[1] in tags
            t0 = time()
            row = run_suite_entry(outdir, entry)
            println("[", round(time() - t0; digits=1), "s] ", row)
            flush(stdout)
            GC.gc()
        end
    end
end
