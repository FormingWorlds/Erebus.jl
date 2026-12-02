#!/usr/bin/env julia
# Run ice-hydration validation cases against 1-D spherical references and write CSV outputs.
# Usage: julia --project=. scripts/run_validation_ice_hydration.jl <out_dir> [tag ...]

include(joinpath(@__DIR__, "..", "benchmarks", "validation_ice_hydration.jl"))
using .IceHydrationValidation:
    CASE_ID,
    ARRHENIUS_CASE_ID,
    R_PLANET_CASE,
    T_FORM_YR_CASE,
    PHI_INIT_CASE,
    T_FORM_YR_ARR,
    PHI_INIT_ARR,
    N_STEPS_CASE,
    DT_YR_CASE,
    SUITE_RESULT_HEADER,
    hydrous_reference_solution,
    arrhenius_reference_solution,
    run_hydrous_case,
    run_arrhenius_case

# (tag, kind, Nx, hydration_mode, ice_latent_heat, dehydration_active)
const RUNS = (
    ("hydrous_nx65", :nom, 65, 9, true, true),
    ("hydrous_nx129", :nom, 129, 9, true, true),
    ("hydrous_nx65_nodehyd", :nom, 65, 9, true, false),
    ("arrhenius_nx65", :arr, 65, 2, true, true),
    ("arrhenius_nx129", :arr, 129, 2, true, true),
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
    write_history(path, tc_hist) -> Nothing

Write central temperature history `tc_hist` [K] against time after formation [Myr] to `path`.
"""
function write_history(path::String, tc_hist::AbstractVector{<:Real})
    steps = eachindex(tc_hist)
    return write_csv(
        path, "step,t_myr,tc_K", steps, (steps .* DT_YR_CASE) .* 1.0e-6, tc_hist
    )
end

"""
    write_1d_outputs(outdir, ref_nom, ref_arr) -> Nothing

Write 1-D radial profiles and central temperature histories to `outdir`.
"""
function write_1d_outputs(outdir::String, ref_nom, ref_arr)
    for (sfx, ref) in (("nom", ref_nom), ("arr", ref_arr))
        write_csv(
            joinpath(outdir, "profile_1d_$(sfx).csv"),
            "r_m,r_frac,T_K,xw,phi",
            ref.r,
            ref.r ./ R_PLANET_CASE,
            ref.T,
            ref.xw,
            ref.phi,
        )
        write_history(joinpath(outdir, "history_1d_$(sfx).csv"), ref.T_c_hist)
    end
    return nothing
end

"""
    run_entry(outdir, entry, ref_nom, ref_arr) -> String

Execute one entry of `RUNS`, write `profile_<tag>.csv`, `history_<tag>.csv`, and
`result_<tag>.csv`, and return the formatted CSV summary row.
"""
function run_entry(outdir::String, entry, ref_nom, ref_arr)
    tag, kind, nx, hmode, ice_on, deh_on = entry
    runner, ref, case_id, tf_myr, phi_v = if kind === :nom
        (
            run_hydrous_case,
            ref_nom,
            CASE_ID,
            round(T_FORM_YR_CASE * 1.0e-6; digits=6),
            PHI_INIT_CASE,
        )
    else
        (
            run_arrhenius_case,
            ref_arr,
            ARRHENIUS_CASE_ID,
            round(T_FORM_YR_ARR * 1.0e-6; digits=6),
            PHI_INIT_ARR,
        )
    end
    t = @elapsed r = runner(;
        Nx=nx, ice_latent_heat=ice_on, dehydration_active=deh_on, reference=ref
    )
    write_csv(
        joinpath(outdir, "profile_$(tag).csv"),
        "r_m,r_frac,T_K,T_ref_K,xw,xw_ref,phi,phi_ref",
        r.r,
        r.r ./ R_PLANET_CASE,
        r.T_bin,
        r.T_ref_bins,
        r.xw_bin,
        r.xw_ref_bins,
        r.phi_bin,
        r.phi_ref_bins,
    )
    write_history(joinpath(outdir, "history_$(tag).csv"), r.tc_hist)
    row = join(
        (
            tag,
            case_id,
            nx,
            R_PLANET_CASE,
            tf_myr,
            phi_v,
            N_STEPS_CASE,
            hmode,
            r.dx,
            r.T_centre,
            r.T_centre_ref,
            r.tc_rel_l2,
            r.ice_plateau_yr,
            r.ice_plateau_yr_ref,
            r.dehyd_plateau_yr,
            r.dehyd_plateau_yr_ref,
            r.r_dry,
            r.r_dry_ref,
            r.r_hyd,
            r.r_hyd_ref,
            r.water_inventory_drift,
            r.silicate_inventory_drift,
            r.energy_lse_residual,
            round(t; digits=1),
        ),
        ",",
    )
    write(joinpath(outdir, "result_$(tag).csv"), row * "\n")
    return row
end

"""
    main(args=ARGS) -> Int

Entry point for running all or selected `RUNS` tags into `args[1]`.
"""
function main(args::Vector{String}=ARGS)::Int
    if isempty(args)
        println(
            stderr,
            "Usage: julia --project=. scripts/run_validation_ice_hydration.jl <out_dir> [tag ...]",
        )
        return 2
    end
    outdir = args[1]
    wanted = Set(args[2:end])
    by_tag = Dict(e[1] => e for e in RUNS)
    unknown = setdiff(wanted, keys(by_tag))
    if !isempty(unknown)
        println(stderr, "Unknown run tag(s): ", join(sort!(collect(unknown)), ", "))
        return 2
    end
    mkpath(outdir)
    header = join(SUITE_RESULT_HEADER, ",")
    write(joinpath(outdir, "header.csv"), header * "\n")

    ref_nom = hydrous_reference_solution()
    ref_arr = arrhenius_reference_solution()
    write_1d_outputs(outdir, ref_nom, ref_arr)

    selected = isempty(wanted) ? collect(RUNS) : [e for e in RUNS if e[1] in wanted]
    println(header)
    for entry in selected
        println(run_entry(outdir, entry, ref_nom, ref_arr))
        flush(stdout)
    end
    return 0
end

if abspath(PROGRAM_FILE) == @__FILE__
    exit(main(ARGS))
end
