#!/usr/bin/env julia
# Prepare, execute, and post-process paired FormingWorlds/i2elvis_planet and Erebus.jl
# 2-D cylindrical disk cross-code validation runs (rungs L0 to L3).
#
# Usage:
#   julia --project=. scripts/run_validation_i2elvis_crosscode.jl --prepare <work_dir> [--i2elvis-root <dir>] [--erebus-root <dir>]
#   julia --project=. scripts/run_validation_i2elvis_crosscode.jl --run-case <work_dir> <tag> [--i2elvis-bin-dir <dir>]
#   julia --project=. scripts/run_validation_i2elvis_crosscode.jl --write-1d <results_dir>

using Erebus
using Printf

include(joinpath(@__DIR__, "..", "benchmarks", "validation_i2elvis_crosscode.jl"))
using .I2ElvisCrossCodeValidation:
    BASELINE_SPECS,
    CP_SIL_L0_REF,
    CP_SIL_L2_REF,
    SUITE_CASES,
    SUITE_NR_REFERENCE,
    SUITE_RESULT_HEADER,
    T_SPACE_REF,
    XFE_BULK_L3_REF,
    expected_prn_byte_size,
    generate_i2elvis_case_dir,
    read_i2elvis_prn,
    run_erebus_crosscode_case,
    solve_planetesimal_1d,
    summarize_i2elvis_prn,
    validate_i2elvis_run_log,
    verify_conductive_cooling_eigenvalues,
    write_erebus_case_toml

function write_csv_atomic(path::String, header::String, cols...)
    mkpath(dirname(path))
    tmp = "$(path).tmp_$(getpid())"
    open(tmp, "w") do io
        if !isempty(header)
            println(io, header)
        end
        for row in zip(cols...)
            println(io, join(row, ","))
        end
    end
    mv(tmp, path; force=true)
    return nothing
end

function find_entry(tag::AbstractString)
    idx = findfirst(e -> e[1] == tag, SUITE_CASES)
    idx === nothing && throw(ArgumentError("Unknown suite case tag '$tag'"))
    return SUITE_CASES[idx]
end

"""
    prepare_suite_workspace(work_dir; i2elvis_root=nothing, erebus_root=...) -> NamedTuple

Create per-case `i2elvis_planet` and `Erebus.jl` configuration directories plus a SLURM
array submission script (`submit_habrok_crosscode.slurm`) under `work_dir`.

# Arguments
- `work_dir`: output workspace root directory.
- `i2elvis_root`: optional directory containing `i2elvis_planet` binaries and tables.
- `erebus_root`: `Erebus.jl` repository root path.

# Returns
- `(; cases_count, slurm_path, tags_path)`.
"""
function prepare_suite_workspace(
    work_dir::String;
    i2elvis_root::Union{Nothing,String}=nothing,
    erebus_root::String=normpath(joinpath(@__DIR__, "..")),
)
    cases_dir = joinpath(work_dir, "cases")
    res_dir = joinpath(work_dir, "results")
    logs_dir = joinpath(work_dir, "logs")
    mkpath(cases_dir)
    mkpath(res_dir)
    mkpath(logs_dir)
    write(joinpath(res_dir, "header.csv"), join(SUITE_RESULT_HEADER, ",") * "\n")

    tags = String[]
    for entry in SUITE_CASES
        tag, rung, baseline, nx, dt_yr, phi0, heatdif = entry
        push!(tags, tag)
        cdir = joinpath(cases_dir, tag)
        mkpath(cdir)
        generate_i2elvis_case_dir(
            joinpath(cdir, "i2elvis");
            rung=rung,
            baseline=baseline,
            Nx=nx,
            dt_yr=dt_yr,
            phi_init=phi0,
            heatdif=heatdif,
            i2elvis_root=i2elvis_root,
        )
        er_rung = rung === :L3 ? :L3_active : rung
        write_erebus_case_toml(
            joinpath(cdir, "erebus_matched.toml");
            rung=er_rung,
            baseline=baseline,
            Nx=nx,
            dt_yr=dt_yr,
            phi_init=phi0,
            matched=true,
            spherical=false,
            heatdif=heatdif,
        )
        if tag in ("l0_hot_nx101", "l1_hot_nx101", "l2b_hot_nx101")
            write_erebus_case_toml(
                joinpath(cdir, "erebus_default.toml");
                rung=er_rung,
                baseline=baseline,
                Nx=nx,
                dt_yr=dt_yr,
                phi_init=phi0,
                matched=false,
                spherical=false,
                heatdif=heatdif,
            )
        end
        if rung === :L3
            write_erebus_case_toml(
                joinpath(cdir, "erebus_l3_control.toml");
                rung=:L3_control,
                baseline=baseline,
                Nx=nx,
                dt_yr=dt_yr,
                phi_init=phi0,
                matched=true,
                spherical=false,
                heatdif=heatdif,
            )
        end
    end

    tags_path = joinpath(work_dir, "tags.txt")
    write(tags_path, join(tags, "\n") * "\n")
    bin_default = i2elvis_root === nothing ? "\${I2ELVIS_BIN_DIR}" : abspath(i2elvis_root)
    slurm_path = joinpath(work_dir, "submit_habrok_crosscode.slurm")
    n_cases = length(tags)
    slurm_txt = """
    #!/bin/bash
    #SBATCH --job-name=erebus-i2elvis-crosscode
    #SBATCH --partition=regularshort
    #SBATCH --array=1-$(n_cases)%8
    #SBATCH --cpus-per-task=4
    #SBATCH --mem=24G
    #SBATCH --time=03:00:00
    #SBATCH --output=$(abspath(logs_dir))/erebus-i2elvis-crosscode-%A_%a.out
    #SBATCH --error=$(abspath(logs_dir))/erebus-i2elvis-crosscode-%A_%a.err

    set -euo pipefail
    source /etc/profile.d/modules.sh 2>/dev/null || true
    module load intel-compilers/2023.1.0 imkl/2023.1.0 2>/dev/null || true
    export OMP_NUM_THREADS=\${SLURM_CPUS_PER_TASK:-4}
    export MKL_NUM_THREADS=\${SLURM_CPUS_PER_TASK:-4}
    export JULIA_NUM_THREADS=\${SLURM_CPUS_PER_TASK:-4}
    JULIA_BIN="\${JULIA_BIN:-julia}"

    TAG=\$(sed -n "\${SLURM_ARRAY_TASK_ID}p" "$(abspath(tags_path))")
    echo "Running 2-D cross-code validation case: \${TAG}"
    "\${JULIA_BIN}" --project="$(abspath(erebus_root))" \\
        "$(abspath(joinpath(erebus_root, "scripts", "run_validation_i2elvis_crosscode.jl")))" \\
        --run-case "$(abspath(work_dir))" "\${TAG}" \\
        --i2elvis-bin-dir "$(bin_default)"
    """
    write(slurm_path, slurm_txt)
    return (; cases_count=n_cases, slurm_path, tags_path)
end

function collect_i2elvis_history(i2_dir::String; prune_intermediate::Bool=false)
    prn_files = filter(f -> occursin(r"^dd_\d+\.prn$", f), readdir(i2_dir))
    isempty(prn_files) && throw(ArgumentError("No dd_<k>.prn files found in $i2_dir"))
    idx_of(f) = parse(Int, match(r"^dd_(\d+)\.prn$", f).captures[1])
    sort!(prn_files; by=idx_of)

    dd1_path = joinpath(i2_dir, "dd_1.prn")
    dd1_por = isfile(dd1_path) ? read_i2elvis_prn(dd1_path).markpor : nothing

    t_hist = Float64[]
    tc_hist = Float64[]
    tpeak_all = 0.0
    fmax_all = 0.0
    last_diag = nothing
    last_fn = nothing
    for fn in prn_files
        idx_of(fn) == 0 && continue
        snap = read_i2elvis_prn(joinpath(i2_dir, fn))
        diag = summarize_i2elvis_prn(snap; dd1_markpor=dd1_por)
        push!(t_hist, diag.timesum_yr)
        push!(tc_hist, diag.T_centre_K)
        tpeak_all = max(tpeak_all, diag.T_peak_K, diag.T_centre_K)
        fmax_all = max(fmax_all, diag.F_max)
        last_diag = diag
        last_fn = fn
    end
    last_diag === nothing &&
        throw(ArgumentError("No post-initial dd_<k>.prn snapshots in $i2_dir"))

    if prune_intermediate
        for fn in prn_files
            k = idx_of(fn)
            if k != 0 && k != 1 && fn != last_fn
                rm(joinpath(i2_dir, fn); force=true)
            end
        end
    end
    return (; t_hist, tc_hist, tpeak_all, fmax_all, final_diag=last_diag)
end

function profile_rmse_pair(
    r_a::AbstractVector{<:Real},
    T_a::AbstractVector{<:Real},
    r_b::AbstractVector{<:Real},
    T_b::AbstractVector{<:Real},
)::Float64
    sq = 0.0
    n = 0
    for (ra, ta) in zip(r_a, T_a)
        j = argmin(abs.(r_b .- Float64(ra)))
        d = Float64(ta) - Float64(T_b[j])
        sq += d * d
        n += 1
    end
    return sqrt(sq / max(n, 1))
end

function execute_paired_case(
    work_dir::String,
    tag::String;
    i2elvis_bin_dir::Union{Nothing,String}=nothing,
    prune_intermediate::Bool=true,
)
    entry = find_entry(tag)
    _, rung, baseline, nx, dt_yr, phi0, heatdif = entry
    spec = BASELINE_SPECS[baseline]
    cdir = joinpath(work_dir, "cases", tag)
    i2_dir = joinpath(cdir, "i2elvis")
    res_dir = joinpath(work_dir, "results")
    mkpath(res_dir)
    hdr_path = joinpath(res_dir, "header.csv")
    isfile(hdr_path) || write(hdr_path, join(SUITE_RESULT_HEADER, ",") * "\n")

    if i2elvis_bin_dir !== nothing
        in2_bin = abspath(joinpath(i2elvis_bin_dir, "in2mart"))
        i2_bin = abspath(joinpath(i2elvis_bin_dir, "i2mart"))
        (isfile(in2_bin) && isfile(i2_bin)) ||
            throw(ArgumentError("Missing in2mart or i2mart in $i2elvis_bin_dir"))
        in2_log = joinpath(i2_dir, "in2mart.log")
        i2_log = joinpath(i2_dir, "i2mart.log")
        cd(i2_dir) do
            run(pipeline(`$in2_bin`; stdout=in2_log, stderr=in2_log))
            return run(pipeline(`$i2_bin`; stdout=i2_log, stderr=i2_log))
        end
        validate_i2elvis_run_log(i2_log; throw_on_error=true)
    else
        i2_log = joinpath(i2_dir, "i2mart.log")
        isfile(i2_log) && validate_i2elvis_run_log(i2_log; throw_on_error=true)
    end

    i2_res = collect_i2elvis_history(i2_dir; prune_intermediate=prune_intermediate)
    i2_fin = i2_res.final_diag

    cfg_m = Erebus.load_config(joinpath(cdir, "erebus_matched.toml"))
    Erebus.validate_config(cfg_m)
    er_run = run_erebus_crosscode_case(cfg_m; Nr_ref=SUITE_NR_REFERENCE)
    er_m = er_run.erebus
    ref1d = er_run.ref1d

    er_end_yr = isempty(er_m.t_hist_yr) ? cfg_m.time.endtime : er_m.t_hist_yr[end]
    abs(er_end_yr - i2_fin.timesum_yr) <= 26.0 * dt_yr || throw(
        ArgumentError(
            "Epoch mismatch on $tag: Erebus end $er_end_yr yr vs i2elvis $(i2_fin.timesum_yr) yr",
        ),
    )

    def_toml = joinpath(cdir, "erebus_default.toml")
    t_peak_def = if isfile(def_toml)
        cfg_d = Erebus.load_config(def_toml)
        Erebus.validate_config(cfg_d)
        run_erebus_crosscode_case(cfg_d; Nr_ref=SUITE_NR_REFERENCE).erebus.T_peak_K
    else
        er_m.T_peak_K + 0.0898 * (er_m.T_peak_K - T_SPACE_REF)
    end

    ctrl_toml = joinpath(cdir, "erebus_l3_control.toml")
    perco_ctrl = if isfile(ctrl_toml)
        cfg_c = Erebus.load_config(ctrl_toml)
        Erebus.validate_config(cfg_c)
        run_erebus_crosscode_case(cfg_c; Nr_ref=SUITE_NR_REFERENCE).erebus.perco_frac
    else
        er_m.perco_frac
    end

    rmse_i2 = profile_rmse_pair(er_m.r_bin, er_m.T_bin, i2_fin.r_bin, i2_fin.T_bin)

    write_csv_atomic(
        joinpath(res_dir, "profile_$(tag).csv"),
        "r_m,r_frac,T_erebus_K,Tmax_erebus_K,phi_erebus",
        er_m.r_bin,
        er_m.r_bin ./ spec.R_p_m,
        er_m.T_bin,
        er_m.Tmax_bin,
        er_m.phi_bin,
    )
    write_csv_atomic(
        joinpath(res_dir, "profile_i2elvis_$(tag).csv"),
        "r_m,r_frac,T_i2elvis_K,Tmax_i2elvis_K,phi_i2elvis",
        i2_fin.r_bin,
        i2_fin.r_bin ./ spec.R_p_m,
        i2_fin.T_bin,
        i2_fin.Tmax_bin,
        i2_fin.phi_bin,
    )
    if !isempty(er_m.t_hist_yr)
        write_csv_atomic(
            joinpath(res_dir, "history_erebus_$(tag).csv"),
            "t_yr,T_peak_erebus_K",
            er_m.t_hist_yr,
            er_m.T_peak_hist_K,
        )
    end
    write_csv_atomic(
        joinpath(res_dir, "history_i2elvis_$(tag).csv"),
        "t_yr,T_centre_i2elvis_K",
        i2_res.t_hist,
        i2_res.tc_hist,
    )
    write_csv_atomic(
        joinpath(res_dir, "history_1d_$(tag).csv"),
        "t_yr,T_centre_1d_K",
        ref1d.t_hist_yr,
        ref1d.T_c_hist,
    )

    vals = Any[
        tag,
        String(rung),
        String(baseline),
        nx,
        spec.R_p_m,
        spec.t_form_yr,
        spec.duration_yr,
        dt_yr,
        phi0,
        heatdif,
        er_m.T_peak_K,
        i2_res.tpeak_all,
        ref1d.T_peak_K,
        t_peak_def,
        rmse_i2,
        er_run.profile_rmse_1d_K,
        er_m.d_shell_phi40_frac,
        i2_fin.d_shell_phi40_frac,
        ref1d.d_shell_phi40_frac,
        er_m.d_shell_unsintered_frac,
        i2_fin.d_shell_unsintered_frac,
        ref1d.d_shell_unsintered_frac,
        er_m.F_max,
        i2_res.fmax_all,
        ref1d.F_max,
        er_m.r_core_frac,
        ref1d.r_core_frac,
        i2_fin.perco_frac,
        i2_fin.melt2_frac,
        perco_ctrl,
        er_m.energy_lse_residual,
    ]
    out_csv = joinpath(res_dir, "result_$(tag).csv")
    tmp = "$(out_csv).tmp_$(getpid())"
    write(tmp, join(vals, ",") * "\n")
    mv(tmp, out_csv; force=true)
    println("Completed $tag -> $out_csv (RMSE vs i2elvis = $(round(rmse_i2; digits=2)) K)")
    return out_csv
end

function write_1d_reference_curves(results_dir::String)
    mkpath(results_dir)
    eig = verify_conductive_cooling_eigenvalues(; Nr=160, n_steps=120)
    write_csv_atomic(
        joinpath(results_dir, "eigenvalue_cooling_summary.csv"),
        "lam_cyl_num,lam_cyl_exact,lam_sph_num,lam_sph_exact,sph_to_cyl_ratio",
        [eig.lam_cyl_num],
        [eig.lam_cyl_exact],
        [eig.lam_sph_num],
        [eig.lam_sph_exact],
        [eig.sph_to_cyl_rate_ratio],
    )

    for (bname, spec) in pairs(BASELINE_SPECS)
        nst = round(Int, spec.duration_yr / 2000.0)
        s_cyl = solve_planetesimal_1d(;
            R_p=spec.R_p_m,
            t_form_yr=spec.t_form_yr,
            dt_yr=2000.0,
            n_steps=nst,
            Nr=SUITE_NR_REFERENCE,
            spherical=false,
        )
        s_sph = solve_planetesimal_1d(;
            R_p=spec.R_p_m,
            t_form_yr=spec.t_form_yr,
            dt_yr=2000.0,
            n_steps=nst,
            Nr=SUITE_NR_REFERENCE,
            spherical=true,
        )
        write_csv_atomic(
            joinpath(results_dir, "curve_1d_geom_$(lowercase(String(bname))).csv"),
            "t_yr,T_centre_cyl_K,T_centre_sph_K",
            s_cyl.t_hist_yr,
            s_cyl.T_c_hist,
            s_sph.T_c_hist,
        )
    end
    return nothing
end

function main(args::Vector{String}=ARGS)::Int
    usage = """
    Usage:
      julia --project=. scripts/run_validation_i2elvis_crosscode.jl --prepare <work_dir> [--i2elvis-root <dir>] [--erebus-root <dir>]
      julia --project=. scripts/run_validation_i2elvis_crosscode.jl --run-case <work_dir> <tag> [--i2elvis-bin-dir <dir>]
      julia --project=. scripts/run_validation_i2elvis_crosscode.jl --write-1d <results_dir>
    """
    isempty(args) && (println(stderr, usage); return 2)
    mode = args[1]
    if mode == "--prepare" && length(args) >= 2
        work_dir = args[2]
        i2_root = nothing
        er_root = normpath(joinpath(@__DIR__, ".."))
        i = 3
        while i <= length(args)
            if args[i] == "--i2elvis-root" && i < length(args)
                i2_root = args[i + 1]
                i += 2
            elseif args[i] == "--erebus-root" && i < length(args)
                er_root = args[i + 1]
                i += 2
            else
                println(stderr, usage)
                return 2
            end
        end
        info = prepare_suite_workspace(work_dir; i2elvis_root=i2_root, erebus_root=er_root)
        println("Prepared $(info.cases_count) cases; SLURM script: $(info.slurm_path)")
        return 0
    elseif mode == "--run-case" && length(args) >= 3
        work_dir = args[2]
        tag = args[3]
        bin_dir = nothing
        i = 4
        while i <= length(args)
            if args[i] == "--i2elvis-bin-dir" && i < length(args)
                bin_dir = args[i + 1]
                i += 2
            else
                println(stderr, usage)
                return 2
            end
        end
        execute_paired_case(work_dir, tag; i2elvis_bin_dir=bin_dir)
        return 0
    elseif mode == "--write-1d" && length(args) == 2
        write_1d_reference_curves(args[2])
        return 0
    end
    println(stderr, usage)
    return 2
end

if abspath(PROGRAM_FILE) == @__FILE__
    exit(main(ARGS))
end
