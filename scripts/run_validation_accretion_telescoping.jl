#!/usr/bin/env julia
# Run the progressive-accretion and domain-telescoping validation suite cases and write CSV
# files for suite export and figure generation.
# Usage: julia --project=. scripts/run_validation_accretion_telescoping.jl <out_dir> [tag ...]

include(joinpath(@__DIR__, "..", "benchmarks", "validation_accretion_telescoping.jl"))
using .AccretionTelescopingValidation:
    EMBRYO_CP_J_KGK,
    EMBRYO_H_IMPACT,
    EMBRYO_RHO_KG_M3,
    EMBRYO_R_FINAL_M,
    EMBRYO_R_INIT_M,
    EMBRYO_T_AMB_K,
    KIMURA_1P2MYR_POINTS,
    KIMURA_1P4MYR_OUTER_POINTS,
    R_FINAL_CASE,
    SUITE_CANONICAL_TAG,
    SUITE_CASES,
    SUITE_RESULT_HEADER,
    evaluate_coupled_volatile_accretion,
    evaluate_embryo_impact_burial,
    evaluate_kimura_051_comparison,
    impact_burial_temperature_1d,
    make_suite_entry_config,
    run_accretion_case_2d,
    solve_accreting_planetesimal_1d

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

function write_1d_profiles_and_curves(outdir::String)
    ref = solve_accreting_planetesimal_1d()
    write_csv(
        joinpath(outdir, "profile_1d_icy.csv"),
        "r_m,r_frac,T_K,T_max_K,xw,phi",
        ref.r,
        ref.r ./ R_FINAL_CASE,
        ref.T,
        ref.T_max,
        ref.xw,
        ref.phi,
    )
    write_csv(
        joinpath(outdir, "history_1d_icy.csv"),
        "t_myr,R_m,T_centre_K",
        ref.t_hist_myr,
        ref.R_hist_m,
        ref.T_c_hist,
    )

    # Dense 1-D accretion-duration curve (t_start = 0.75 Myr, R = 15 -> 45 km)
    durs = [0.02, 0.25, 0.55, 0.90, 1.20, 1.55, 1.90, 2.20, 2.50]
    lid_frac = Float64[]
    hyd_frac = Float64[]
    dry_frac = Float64[]
    tc_max = Float64[]
    for d in durs
        nst_u = d > 2.20 ? round(Int, (d + 0.20) * 1.0e6 / 40_000.0) : 60
        s = solve_accreting_planetesimal_1d(;
            t_duration_myr=d, dt_yr=40_000.0, n_steps=nst_u, Nr_final=200
        )
        push!(lid_frac, s.cold_lid_m / R_FINAL_CASE)
        push!(hyd_frac, s.r_hyd_m / R_FINAL_CASE)
        push!(dry_frac, s.r_dry_m / R_FINAL_CASE)
        push!(tc_max, s.T_centre_max)
    end
    write_csv(
        joinpath(outdir, "curve_1d_duration.csv"),
        "t_duration_myr,cold_lid_frac,r_hyd_frac,r_dry_frac,T_centre_max_K",
        durs,
        lid_frac,
        hyd_frac,
        dry_frac,
        tc_max,
    )

    # Analytical Sramek et al. (2012) impact-burial curve
    r_emb = collect(range(0.0, EMBRYO_R_FINAL_M; length=160))
    T_emb = [
        if r <= EMBRYO_R_INIT_M
            EMBRYO_T_AMB_K
        else
            impact_burial_temperature_1d(
                r, EMBRYO_T_AMB_K, EMBRYO_H_IMPACT, EMBRYO_CP_J_KGK, EMBRYO_RHO_KG_M3
            )
        end for r in r_emb
    ]
    write_csv(
        joinpath(outdir, "curve_analytical_embryo.csv"),
        "r_m,r_km,T_analytical_K",
        r_emb,
        r_emb .* 1.0e-3,
        T_emb,
    )

    # Kimura et al. (2026) Case #051 Stage-1 comparison profiles
    kim = evaluate_kimura_051_comparison()
    write_csv(
        joinpath(outdir, "profile_1d_kimura_1p2myr.csv"),
        "r_km,T_1d_K",
        kim.s_1p2.r .* 1.0e-3,
        kim.s_1p2.T,
    )
    write_csv(
        joinpath(outdir, "points_kimura_1p2myr.csv"),
        "r_km,T_kimura_K",
        [p[1] * 1.0e-3 for p in KIMURA_1P2MYR_POINTS],
        [p[2] for p in KIMURA_1P2MYR_POINTS],
    )
    write_csv(
        joinpath(outdir, "profile_1d_kimura_1p4myr.csv"),
        "r_km,T_1d_K",
        kim.s_1p4.r .* 1.0e-3,
        kim.s_1p4.T,
    )
    write_csv(
        joinpath(outdir, "points_kimura_1p4myr.csv"),
        "r_km,T_kimura_K",
        [p[1] * 1.0e-3 for p in KIMURA_1P4MYR_OUTER_POINTS],
        [p[2] for p in KIMURA_1P4MYR_OUTER_POINTS],
    )
    return nothing
end

function run_suite_entry(outdir::String, entry)
    tag, kind, nxi, nxf, ri, rf, lbi, ts_myr, td_myr, dt_yr, nst = entry
    if haskey(SUITE_CANONICAL_TAG, tag)
        src_tag = SUITE_CANONICAL_TAG[tag]
        src_path = joinpath(outdir, "result_$(src_tag).csv")
        if isfile(src_path)
            cols = split(strip(read(src_path, String)), ",")
            cols[1] = tag
            row = join(cols, ",")
            write(joinpath(outdir, "result_$(tag).csv"), row * "\n")
            return row
        end
    end

    if kind in (:icy, :kimura, :safronov, :disk2d)
        cfg = make_suite_entry_config(entry)
        r = run_accretion_case_2d(cfg)
        if startswith(tag, "grid_nx") || startswith(tag, "tel")
            write_csv(
                joinpath(outdir, "profile_$(tag).csv"),
                "r_m,r_frac,T_K,T_max_K,xw,phi",
                r.r_bin,
                r.r_bin ./ rf,
                r.T_bin,
                r.Tmax_bin,
                r.xw_bin,
                r.phi_bin,
            )
            t_vec = [ts_myr + step * dt_yr * 1.0e-6 for step in 1:nst]
            write_csv(
                joinpath(outdir, "history_$(tag).csv"),
                "t_myr,R_m,T_centre_K",
                t_vec,
                r.R_hist_m,
                r.T_c_hist,
            )
        end
        drift_max = max(r.post_acc_silicate_drift, r.post_acc_water_drift)
        vals = Any[
            tag,
            String(kind),
            nxi,
            nxf,
            r.telescope_level,
            rf,
            ts_myr,
            td_myr,
            dt_yr,
            nst,
            r.dx,
            r.cold_lid_m,
            r.cold_lid_ref_m,
            r.r_hyd_m,
            r.r_hyd_ref_m,
            r.r_dry_m,
            r.r_dry_ref_m,
            r.T_centre_final,
            r.T_centre_final_ref,
            r.T_centre_max,
            r.T_centre_max_ref,
            r.tc_rel_l2,
            r.accretion_mass_rel_err,
            0.0,
            drift_max,
            r.energy_lse_residual,
        ]
        row = join(vals, ",")
        write(joinpath(outdir, "result_$(tag).csv"), row * "\n")
        return row
    elseif kind === :embryo
        imp = evaluate_embryo_impact_burial(; Nx_init=nxi)
        write_csv(
            joinpath(outdir, "profile_embryo_nx65.csv"),
            "r_m,r_km,T_2d_K",
            imp.r_bin,
            imp.r_bin .* 1.0e-3,
            imp.T_bin,
        )
        vals = Any[
            tag,
            String(kind),
            nxi,
            nxf,
            imp.telescope_level,
            rf,
            ts_myr,
            td_myr,
            dt_yr,
            nst,
            imp.dx,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            imp.T_seed_mean_K,
            EMBRYO_T_AMB_K,
            imp.T_outer_shell_K,
            imp.T_outer_shell_K,
            imp.shell_profile_rel_l2,
            imp.deposited_enthalpy_rel_err,
            0.0,
            0.0,
            0.0,
        ]
        row = join(vals, ",")
        write(joinpath(outdir, "result_$(tag).csv"), row * "\n")
        return row
    elseif kind === :coupled
        cpl = evaluate_coupled_volatile_accretion(; Nx_init=nxi)
        r_mo = AccretionTelescopingValidation.VTV.solve_volatile_planetesimal_1d(;
            R_p=45_000.0, t_form_yr=0.42e6, dt_yr=10_000.0, n_steps=48
        )
        vals = Any[
            tag,
            String(kind),
            nxi,
            nxf,
            cpl.telescope_level,
            rf,
            ts_myr,
            td_myr,
            dt_yr,
            nst,
            cpl.dx,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            cpl.r_core_m,
            r_mo.r_core_m,
            cpl.closure_drift_max,
            0.0,
        ]
        row = join(vals, ",")
        write(joinpath(outdir, "result_$(tag).csv"), row * "\n")
        return row
    end
    return error("Unsupported entry kind: $kind")
end

function main(args::Vector{String}=ARGS)
    isempty(args) && error(
        "Usage: julia --project=. scripts/run_validation_accretion_telescoping.jl <out_dir> [tag ...]",
    )
    outdir = args[1]
    wanted = Set(args[2:end])
    mkpath(outdir)
    write(joinpath(outdir, "header.csv"), join(SUITE_RESULT_HEADER, ",") * "\n")
    if isempty(wanted) || ("1d" in wanted)
        write_1d_profiles_and_curves(outdir)
    end
    for entry in SUITE_CASES
        (isempty(wanted) || (entry[1] in wanted)) || continue
        t0 = time()
        println("Running $(entry[1]) ...")
        flush(stdout)
        run_suite_entry(outdir, entry)
        println("  done $(entry[1]) in $(round(time() - t0; digits=1)) s")
        flush(stdout)
        GC.gc()
    end
    return 0
end

if abspath(PROGRAM_FILE) == @__FILE__
    exit(main(ARGS))
end
