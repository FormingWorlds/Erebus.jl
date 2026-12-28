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
    T_FORM_YR_PERC,
    T_FORM_YR_RAINOUT,
    N_STEPS_PERC,
    N_STEPS_RAINOUT,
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
    write_csv(path, header, cols...) -> Nothing

Write column vectors `cols...` as comma-separated rows under `header` to `path`.
"""
function write_csv(path::String, header::String, cols...)
    open(path, "w") do io
        println(io, header)
        for row in zip(cols...)
            println(io, join(row, ","))
        end
    end
    return nothing
end

"""
    write_history(path, t_yr, hist, rp) -> Nothing

Write core-radius history `hist` [m] at the times `t_yr` [yr] after formation, normalized by
`rp` [m], to `path`.
"""
function write_history(
    path::String, t_yr::AbstractVector{<:Real}, hist::AbstractVector{<:Real}, rp::Float64
)
    return write_csv(
        path,
        "step,t_myr,rcore_m,rc_frac",
        eachindex(hist),
        t_yr .* 1.0e-6,
        hist,
        hist ./ rp,
    )
end

"""
    write_1d_outputs(outdir, ref_perc, ref_rain) -> Nothing

Write 1-D radial profiles and normalized core-growth histories to `outdir`.
"""
function write_1d_outputs(outdir::String, ref_perc, ref_rain)
    for (sfx, ref, rp) in
        (("perc", ref_perc, R_PLANET_PERC), ("rainout", ref_rain, R_PLANET_RAINOUT))
        write_csv(
            joinpath(outdir, "profile_1d_$(sfx).csv"),
            "r_m,r_frac,xfe,tmax_K,phi_d",
            ref.r,
            ref.r ./ rp,
            ref.Xfe,
            ref.T_max,
            ref.phi_d,
        )
        t_yr = eachindex(ref.rcore_hist) .* ref.dt_yr
        write_history(joinpath(outdir, "history_1d_$(sfx).csv"), t_yr, ref.rcore_hist, rp)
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
    runner, ref, case_id, rp, tf_myr, nst = if kind === :perc
        (
            run_percolation_case,
            ref_perc,
            CASE_ID,
            R_PLANET_PERC,
            T_FORM_YR_PERC * 1.0e-6,
            N_STEPS_PERC,
        )
    else
        (
            run_rainout_case,
            ref_rain,
            RAINOUT_CASE_ID,
            R_PLANET_RAINOUT,
            T_FORM_YR_RAINOUT * 1.0e-6,
            N_STEPS_RAINOUT,
        )
    end
    t = @elapsed r = runner(;
        Nx=nx,
        k_metal_ref=k_ref,
        percolation_active=p_on,
        settling_active=s_on,
        reference=ref,
    )
    write_csv(
        joinpath(outdir, "profile_$(tag).csv"),
        "r_m,r_frac,xfe,xfe_ref,tmax_K,tmax_ref_K",
        r.r,
        r.r ./ rp,
        r.xfe,
        r.xfe_ref,
        r.tmax,
        r.tmax_ref,
    )
    write_history(joinpath(outdir, "history_$(tag).csv"), r.t_hist_yr, r.rcore_hist, rp)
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
            r.T_centre_end,
            r.T_centre_end_ref,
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
    known = Set(e[1] for e in RUNS)
    tags = length(ARGS) > 1 ? ARGS[2:end] : [e[1] for e in RUNS]
    unknown = [t for t in tags if !(t in known)]
    isempty(unknown) || throw(ArgumentError("Unknown run tag(s): $(join(unknown, ", "))"))

    hdr_tmp = joinpath(outdir, ".header_$(getpid()).tmp")
    write(hdr_tmp, join(SUITE_RESULT_HEADER, ",") * "\n")
    mv(hdr_tmp, joinpath(outdir, "header.csv"); force=true)

    ref_perc = percolation_reference_solution()
    ref_rain = rainout_reference_solution()
    write_1d_outputs(outdir, ref_perc, ref_rain)

    for entry in RUNS
        if entry[1] in tags
            println(run_entry(outdir, entry, ref_perc, ref_rain))
            flush(stdout)
            GC.gc()
        end
    end
end
