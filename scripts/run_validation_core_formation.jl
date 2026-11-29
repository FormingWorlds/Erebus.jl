#!/usr/bin/env julia
# Run the core-formation validation cases (percolation and magma-ocean rain-out) against
# their 1-D spherical references and write CSV files for suite export and figure plotting.
# Usage: julia --project=. scripts/run_validation_core_formation.jl <out_dir> [tag ...]

include(joinpath(@__DIR__, "..", "benchmarks", "validation_core_formation.jl"))
using .CoreFormationValidation:
    CASE_ID,
    RAINOUT_CASE_ID,
    R_PLANET_PERC,
    R_PLANET_RAINOUT,
    N_STEPS_PERC,
    N_STEPS_RAINOUT,
    DT_YR_CASE,
    K_METAL_PERM_CASE,
    SUITE_RESULT_HEADER,
    percolation_reference_solution,
    rainout_reference_solution,
    run_percolation_case,
    run_rainout_case

# (tag, kind, Nx, k_metal_ref, percolation_active, settling_active)
const RUNS = (
    ("perc_nx65", :perc, 65, K_METAL_PERM_CASE, true, true),
    ("perc_nx129", :perc, 129, K_METAL_PERM_CASE, true, true),
    ("perc_nx65_slow", :perc, 65, 0.1 * K_METAL_PERM_CASE, true, true),
    ("rainout_nx65", :rainout, 65, K_METAL_PERM_CASE, true, true),
    ("rainout_nx129", :rainout, 129, K_METAL_PERM_CASE, true, true),
    ("rainout_nx65_noset", :rainout, 65, K_METAL_PERM_CASE, true, false),
)

"""
    write_1d_outputs(outdir, ref_perc, ref_rain) -> Nothing

Write 1-D radial profiles and normalized core-growth histories to `outdir`.
"""
function write_1d_outputs(outdir::String, ref_perc, ref_rain)
    open(joinpath(outdir, "profile_1d_perc.csv"), "w") do io
        println(io, "r_m,r_frac,xfe,tmax_K,phi_d")
        for i in eachindex(ref_perc.r)
            println(
                io,
                join(
                    (
                        ref_perc.r[i],
                        ref_perc.r[i] / R_PLANET_PERC,
                        ref_perc.Xfe[i],
                        ref_perc.T_max[i],
                        ref_perc.phi_d[i],
                    ),
                    ",",
                ),
            )
        end
    end
    open(joinpath(outdir, "profile_1d_rainout.csv"), "w") do io
        println(io, "r_m,r_frac,xfe,tmax_K,phi_d")
        for i in eachindex(ref_rain.r)
            println(
                io,
                join(
                    (
                        ref_rain.r[i],
                        ref_rain.r[i] / R_PLANET_RAINOUT,
                        ref_rain.Xfe[i],
                        ref_rain.T_max[i],
                        ref_rain.phi_d[i],
                    ),
                    ",",
                ),
            )
        end
    end
    open(joinpath(outdir, "history_1d_perc.csv"), "w") do io
        println(io, "step,t_myr,rcore_m,rc_frac")
        for s in eachindex(ref_perc.rcore_hist)
            println(
                io,
                join(
                    (
                        s,
                        s * DT_YR_CASE * 1.0e-6,
                        ref_perc.rcore_hist[s],
                        ref_perc.rcore_hist[s] / R_PLANET_PERC,
                    ),
                    ",",
                ),
            )
        end
    end
    open(joinpath(outdir, "history_1d_rainout.csv"), "w") do io
        println(io, "step,t_myr,rcore_m,rc_frac")
        for s in eachindex(ref_rain.rcore_hist)
            println(
                io,
                join(
                    (
                        s,
                        s * DT_YR_CASE * 1.0e-6,
                        ref_rain.rcore_hist[s],
                        ref_rain.rcore_hist[s] / R_PLANET_RAINOUT,
                    ),
                    ",",
                ),
            )
        end
    end
    return nothing
end

"""
    run_entry(outdir, entry, ref_perc, ref_rain) -> String

Execute one entry of `RUNS`, write `profile_<tag>.csv`, `history_<tag>.csv`, and
`result_<tag>.csv`, and return the formatted CSV summary row.
"""
function run_entry(outdir::String, entry, ref_perc, ref_rain)
    tag, kind, nx, k_ref, p_on, s_on = entry
    if kind === :perc
        case_id = CASE_ID
        rp = R_PLANET_PERC
        tf_myr = 0.85
        nst = N_STEPS_PERC
        t = @elapsed r = run_percolation_case(;
            Nx=nx,
            k_metal_ref=k_ref,
            percolation_active=p_on,
            settling_active=s_on,
            reference=ref_perc,
        )
    else
        case_id = RAINOUT_CASE_ID
        rp = R_PLANET_RAINOUT
        tf_myr = 0.35
        nst = N_STEPS_RAINOUT
        t = @elapsed r = run_rainout_case(;
            Nx=nx,
            k_metal_ref=k_ref,
            percolation_active=p_on,
            settling_active=s_on,
            reference=ref_rain,
        )
    end

    open(joinpath(outdir, "profile_$(tag).csv"), "w") do io
        println(io, "r_m,r_frac,xfe,xfe_ref,tmax_K,tmax_ref_K")
        for i in eachindex(r.r)
            println(
                io,
                join(
                    (r.r[i], r.r[i] / rp, r.xfe[i], r.xfe_ref[i], r.tmax[i], r.tmax_ref[i]),
                    ",",
                ),
            )
        end
    end
    open(joinpath(outdir, "history_$(tag).csv"), "w") do io
        println(io, "step,t_myr,rcore_m,rc_frac")
        for s in eachindex(r.rcore_hist)
            println(
                io,
                join(
                    (s, s * DT_YR_CASE * 1.0e-6, r.rcore_hist[s], r.rcore_hist[s] / rp), ","
                ),
            )
        end
    end

    row = join(
        (
            tag,
            case_id,
            nx,
            rp,
            tf_myr,
            nst,
            r.dx,
            r.rcore,
            r.rcore_ref,
            r.core_t50_yr,
            r.core_t50_yr_ref,
            r.depleted_mantle_xfe,
            r.depleted_xfe_ref,
            r.T_centre,
            r.T_centre_ref,
            r.tmax_rel_l2,
            r.shell_depth,
            r.shell_depth_ref,
            r.iron_inventory_drift,
            r.energy_lse_residual,
            round(t; digits=1),
        ),
        ",",
    )
    write(joinpath(outdir, "result_$(tag).csv"), row * "\n")
    return row
end

if abspath(PROGRAM_FILE) == @__FILE__
    isempty(ARGS) && error("Usage: run_validation_core_formation.jl <out_dir> [tag ...]")
    outdir = mkpath(ARGS[1])
    hdr_tmp = joinpath(outdir, ".header_$(getpid()).tmp")
    write(hdr_tmp, join(SUITE_RESULT_HEADER, ",") * "\n")
    mv(hdr_tmp, joinpath(outdir, "header.csv"); force=true)

    ref_perc = percolation_reference_solution()
    ref_rain = rainout_reference_solution()
    write_1d_outputs(outdir, ref_perc, ref_rain)

    tags = length(ARGS) > 1 ? ARGS[2:end] : [e[1] for e in RUNS]
    for entry in RUNS
        if entry[1] in tags
            println(run_entry(outdir, entry, ref_perc, ref_rain))
            flush(stdout)
            GC.gc()
        end
    end
end
