#!/usr/bin/env julia
# Run hydrothermal-flow validation cases and standalone polar/1-D references and write CSV outputs.
# Usage: julia --project=. scripts/run_validation_hydrothermal_flow.jl <out_dir> [refs | tag ...]

include(joinpath(@__DIR__, "..", "benchmarks", "validation_hydrothermal_flow.jl"))
using .HydrothermalFlowValidation:
    CASE_ID,
    R_PLANET_CASE,
    L_BOX_CASE,
    RA_SUB_CASE,
    RA_SUP_CASE,
    SWEEP_PERMS,
    GEOM_RA_SPH,
    GEOM_SEEDS,
    GEOM_ARMS,
    SUITE_RUN_SPECS,
    SUITE_RESULT_HEADER,
    bessel_rayleigh_darcy_exact,
    critical_rayleigh_darcy_eigenvalue,
    solve_polar_rayleigh_darcy,
    solve_polar_chondritic_planetesimal,
    solve_hydrothermal_sphere_1d,
    seed_phases,
    run_boussinesq_case,
    run_chondritic_sweep_case

const EXTRA_CI_SPECS = (
    ("sub_nx65", :boussinesq, CASE_ID, 65, RA_SUB_CASE, :spherical_slice, 42),
    ("sup_nx65", :boussinesq, CASE_ID, 65, RA_SUP_CASE, :spherical_slice, 42),
)

const ALL_RUN_SPECS = (EXTRA_CI_SPECS..., SUITE_RUN_SPECS...)

const SLICE_DUMP_TAGS = Set((
    "sub_nx65",
    "sup_nx65",
    "sweep_k1e14_nx65",
    "sweep_k3e13_nx65",
    "sweep_k1e12_nx65",
    "geom_disk_s42_nx65",
    "geom_thermal_s42_nx65",
    "geom_slice_s42_nx65",
))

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
    write_radial_profile(path, run_res; n_bins=32) -> Nothing

Write 3-D volume-weighted radial shell averages of marker temperature and nodal Darcy speed to `path`.
"""
function write_radial_profile(path::String, run_res; n_bins::Int=32)
    xc = yc = L_BOX_CASE / 2.0
    dr = R_PLANET_CASE / n_bins
    r_mid = [(b - 0.5) * dr for b in 1:n_bins]
    t_num = zeros(Float64, n_bins)
    t_den = zeros(Float64, n_bins)
    mk = run_res.state.markers.core
    for m in 1:length(run_res.state.markers)
        mk.tm[m] < 3 || continue
        rm = hypot(mk.xm[m] - xc, mk.ym[m] - yc)
        rm < R_PLANET_CASE || continue
        b = clamp(Int(floor(rm / dr)) + 1, 1, n_bins)
        w = 2.0 * rm
        t_num[b] += w * mk.tkm[m]
        t_den[b] += w
    end

    c = run_res.coords
    g = run_res.state.grids
    q_num = zeros(Float64, n_bins)
    q_den = zeros(Float64, n_bins)
    for j in 2:(c.Nx1 - 1), i in 2:(c.Ny1 - 1)
        rn = hypot(c.xp[j] - xc, c.yp[i] - yc)
        rn < R_PLANET_CASE || continue
        b = clamp(Int(floor(rn / dr)) + 1, 1, n_bins)
        qxc = 0.5 * (g.qxD[i, j - 1] + g.qxD[i, j])
        qyc = 0.5 * (g.qyD[i - 1, j] + g.qyD[i, j])
        w = max(rn, 0.5 * c.dx)
        q_num[b] += w * (qxc^2 + qyc^2)
        q_den[b] += w
    end
    t_prof = [t_den[b] > 0.0 ? t_num[b] / t_den[b] : NaN for b in 1:n_bins]
    q_prof = [q_den[b] > 0.0 ? sqrt(q_num[b] / q_den[b]) : 0.0 for b in 1:n_bins]
    return write_csv(
        path, "r_m,r_frac,T_K,q_rms_m_s", r_mid, r_mid ./ R_PLANET_CASE, t_prof, q_prof
    )
end

"""
    write_2d_slice(path, run_res) -> Nothing

Write 2-D P-node coordinates, temperature, and cell-centred Darcy flux `(qx, qy)` to `path`.
"""
function write_2d_slice(path::String, run_res)
    c = run_res.coords
    g = run_res.state.grids
    xc = yc = L_BOX_CASE / 2.0
    xs = Float64[]
    ys = Float64[]
    ts = Float64[]
    qxs = Float64[]
    qys = Float64[]
    for j in 2:(c.Nx1 - 1), i in 2:(c.Ny1 - 1)
        push!(xs, c.xp[j] - xc)
        push!(ys, c.yp[i] - yc)
        push!(ts, g.tk1[i, j])
        push!(qxs, 0.5 * (g.qxD[i, j - 1] + g.qxD[i, j]))
        push!(qys, 0.5 * (g.qyD[i - 1, j] + g.qyD[i, j]))
    end
    return write_csv(path, "x_m,y_m,T_K,qx_m_s,qy_m_s", xs, ys, ts, qxs, qys)
end

"""
    write_reference_outputs(outdir) -> Nothing

Write standalone linear-stability, 2-D polar, and 1-D spherical reference CSVs to `outdir`.
"""
function write_reference_outputs(outdir::String)
    header = join(SUITE_RESULT_HEADER, ",")
    write(joinpath(outdir, "header.csv"), header * "\n")

    # 1. 4-arm linear-stability eigenvalues across modes m = 1..6
    modes = collect(1:6)
    r_3d_b = [bessel_rayleigh_darcy_exact(:sphere_3d; mode=m) for m in modes]
    r_sl_b = [bessel_rayleigh_darcy_exact(:spherical_slice; mode=m) for m in modes]
    r_dk_b = [bessel_rayleigh_darcy_exact(:disk_2d; mode=m) for m in modes]
    r_3d_s = [critical_rayleigh_darcy_eigenvalue(:sphere_3d; mode=m) for m in modes]
    r_sl_s = [critical_rayleigh_darcy_eigenvalue(:spherical_slice; mode=m) for m in modes]
    r_th_s = [critical_rayleigh_darcy_eigenvalue(:thermal_only; mode=m) for m in modes]
    r_dk_s = [critical_rayleigh_darcy_eigenvalue(:disk_2d; mode=m) for m in modes]
    write_csv(
        joinpath(outdir, "eigenvalues_4arm.csv"),
        "mode,sphere_3d_bessel,slice_bessel,disk_bessel,sphere_3d_sl,slice_sl,thermal_only_sl,disk_sl",
        modes,
        r_3d_b,
        r_sl_b,
        r_dk_b,
        r_3d_s,
        r_sl_s,
        r_th_s,
        r_dk_s,
    )

    # 2. Polar Rayleigh-Darcy subcritical, supercritical, and Ra sweep
    for (sfx, ra) in (("sub", RA_SUB_CASE), ("sup", RA_SUP_CASE))
        p = solve_polar_rayleigh_darcy(; Ra_sph=ra)
        t_sh = [sum(p.T[i, :]) / length(p.th) for i in eachindex(p.r)]
        q_sh = [
            sqrt(
                sum(
                    (0.5 * (p.qr[i, j] + p.qr[i + 1, j]))^2 +
                    (0.5 * (p.qth[i, mod1(j - 1, length(p.th))] + p.qth[i, j]))^2 for
                    j in eachindex(p.th)
                ) / length(p.th),
            ) for i in eachindex(p.r)
        ]
        write_csv(
            joinpath(outdir, "polar_profile_$(sfx).csv"),
            "r_m,r_frac,T_K,q_rms_m_s",
            p.r,
            p.r ./ R_PLANET_CASE,
            t_sh,
            q_sh,
        )
        write_csv(
            joinpath(outdir, "polar_history_$(sfx).csv"),
            "t_myr,tc_K",
            p.t_hist_myr,
            p.tc_hist,
        )
    end

    ra_grid = [20.0, 45.0, 72.0, 95.0, 130.0, 180.0, 250.0, 300.0]
    for arm in (:spherical_slice, :thermal_only, :disk_2d)
        tcs = Float64[]
        nus = Float64[]
        qrs = Float64[]
        for ra in ra_grid
            p = solve_polar_rayleigh_darcy(; Ra_sph=ra, arm=arm, Nr=56, Ntheta=112)
            push!(tcs, p.T_core)
            push!(nus, p.Nu_core)
            push!(qrs, p.q_rms)
        end
        write_csv(
            joinpath(outdir, "polar_ra_curve_$(arm).csv"),
            "Ra_sph,T_core_K,Nu_core,q_rms_m_s",
            ra_grid,
            tcs,
            nus,
            qrs,
        )
    end

    # 3. Polar chondritic permeability sweep
    ch_k = collect(Float64, SWEEP_PERMS)
    ch_tc = Float64[]
    ch_t3 = Float64[]
    ch_qr = Float64[]
    ch_lid = Float64[]
    for kv in ch_k
        c = solve_polar_chondritic_planetesimal(; k0=kv, Nr=48, Ntheta=96)
        push!(ch_tc, c.T_core)
        push!(ch_t3, c.T_mean_3d)
        push!(ch_qr, c.q_rms)
        push!(ch_lid, c.lid_thickness_m)
    end
    write_csv(
        joinpath(outdir, "polar_chondritic_sweep.csv"),
        "k0_m2,T_core_K,T_mean_3d_K,q_rms_m_s,lid_thickness_m",
        ch_k,
        ch_tc,
        ch_t3,
        ch_qr,
        ch_lid,
    )

    # 4. Polar 3-arm x 3-seed summary at Ra = 300
    g_arms = String[]
    g_seeds = Int[]
    g_tc = Float64[]
    g_t3 = Float64[]
    g_t2 = Float64[]
    g_qr = Float64[]
    g_adv = Float64[]
    for arm in GEOM_ARMS, sd in GEOM_SEEDS
        p = solve_polar_rayleigh_darcy(;
            Ra_sph=GEOM_RA_SPH, arm=arm, phases=seed_phases(sd)
        )
        push!(g_arms, String(arm))
        push!(g_seeds, sd)
        push!(g_tc, p.T_core)
        push!(g_t3, p.T_mean_3d)
        push!(g_t2, p.T_mean_2d)
        push!(g_qr, p.q_rms)
        push!(g_adv, p.adv_power_residual_3d)
    end
    write_csv(
        joinpath(outdir, "polar_geom_3arm.csv"),
        "arm,seed,T_core_K,T_mean_3d_K,T_mean_2d_K,q_rms_m_s,adv_res_3d",
        g_arms,
        g_seeds,
        g_tc,
        g_t3,
        g_t2,
        g_qr,
        g_adv,
    )

    # 5. 1-D spherical parameterized-Nusselt profiles
    s_cond = solve_hydrothermal_sphere_1d(; active=false, k0=5.0e-13, n_steps=90)
    s_d1 = solve_hydrothermal_sphere_1d(; picard_damping=1.0, k0=5.0e-13, n_steps=90)
    s_d05 = solve_hydrothermal_sphere_1d(; picard_damping=0.5, k0=5.0e-13, n_steps=90)
    s_clob = solve_hydrothermal_sphere_1d(;
        picard_damping=0.5, k0=5.0e-13, n_steps=90, clobber_memory=true
    )
    write_csv(
        joinpath(outdir, "subgrid_1d_profiles.csv"),
        "r_m,r_frac,T_cond_K,T_damp1_K,T_damp05_K,T_clobbered_K,k_damp05_W_mK,k_clobbered_W_mK",
        s_cond.r,
        s_cond.r ./ R_PLANET_CASE,
        s_cond.T,
        s_d1.T,
        s_d05.T,
        s_clob.T,
        s_d05.k_cell,
        s_clob.k_cell,
    )
    return nothing
end

"""
    run_spec_entry(outdir, spec) -> String

Run one 2-D `Erebus.jl` specification from `ALL_RUN_SPECS`, write `result_<tag>.csv`,
`profile_<tag>.csv`, `history_<tag>.csv`, and optional `slice_<tag>.csv`, and return the summary row.
"""
function run_spec_entry(outdir::String, spec::Tuple)::String
    tag, kind, cid, nx, param, arm, seed = spec
    t = @elapsed res = if kind === :boussinesq
        run_boussinesq_case(; Nx=nx, Ra_sph=param, arm=arm, seed=seed)
    else
        run_chondritic_sweep_case(; Nx=nx, k0=param, seed=seed)
    end
    write_radial_profile(joinpath(outdir, "profile_$(tag).csv"), res)
    if !isempty(res.t_myr_hist)
        write_csv(
            joinpath(outdir, "history_$(tag).csv"),
            "t_myr,T_peak_K",
            res.t_myr_hist,
            res.tpeak_hist,
        )
    end
    if tag in SLICE_DUMP_TAGS
        write_2d_slice(joinpath(outdir, "slice_$(tag).csv"), res)
    end
    row = join(
        (
            tag,
            kind,
            cid,
            nx,
            param,
            arm,
            seed,
            res.dx,
            res.T_core,
            res.T_mean_3d,
            res.T_mean_2d,
            res.Nu_core,
            res.q_rms,
            res.adv_power_residual,
            res.water_mass_drift,
            res.lid_thickness_m,
            round(t; digits=1),
        ),
        ",",
    )
    write(joinpath(outdir, "result_$(tag).csv"), row * "\n")
    return row
end

"""
    main(args=ARGS) -> Int

Entry point for running standalone references and/or selected `ALL_RUN_SPECS` tags into `args[1]`.
"""
function main(args::Vector{String}=ARGS)::Int
    if isempty(args)
        println(
            stderr,
            "Usage: julia --project=. scripts/run_validation_hydrothermal_flow.jl <out_dir> [refs | tag ...]",
        )
        return 2
    end
    outdir = args[1]
    wanted = Set(args[2:end])
    by_tag = Dict(s[1] => s for s in ALL_RUN_SPECS)
    run_refs = isempty(wanted) || ("refs" in wanted)
    tag_wanted = setdiff(wanted, Set(("refs",)))
    unknown = setdiff(tag_wanted, keys(by_tag))
    if !isempty(unknown)
        println(stderr, "Unknown run tag(s): ", join(sort!(collect(unknown)), ", "))
        return 2
    end
    mkpath(outdir)
    if run_refs
        write_reference_outputs(outdir)
        println("Wrote standalone reference CSVs to $outdir")
        flush(stdout)
    end
    selected = if isempty(wanted)
        collect(ALL_RUN_SPECS)
    else
        [s for s in ALL_RUN_SPECS if s[1] in tag_wanted]
    end
    if !isempty(selected)
        hdr_path = joinpath(outdir, "header.csv")
        isfile(hdr_path) || write(hdr_path, join(SUITE_RESULT_HEADER, ",") * "\n")
        println(join(SUITE_RESULT_HEADER, ","))
        for spec in selected
            println(run_spec_entry(outdir, spec))
            flush(stdout)
        end
    end
    return 0
end

if abspath(PROGRAM_FILE) == @__FILE__
    exit(main(ARGS))
end
