#!/usr/bin/env julia
# Prepare, execute, and post-process 20-case 3-D spherical geometry and Lichtenberg et al. (2016a)
# validation runs (pass no arguments to print CLI usage).

using Erebus
using Printf

if !isdefined(@__MODULE__, :SphereL16ThreeDValidation)
    include(joinpath(@__DIR__, "..", "benchmarks", "validation_sphere_l16_3d.jl"))
end
const S3V = SphereL16ThreeDValidation

const USAGE_STR = """
Usage:
  julia --project=. scripts/run_validation_sphere_l16_3d.jl --prepare <work_dir> [--erebus-root <dir>] [--smoke]
  julia --project=. scripts/run_validation_sphere_l16_3d.jl --run-case <work_dir> <tag> [--smoke]
  julia --project=. scripts/run_validation_sphere_l16_3d.jl --write-1d <results_dir> [--smoke]
"""

"""
    prepare_suite_workdir(work_dir; erebus_root=..., smoke=false) -> String

Create `results/`, `runs/<tag>/erebus.toml`, `cases.txt`, and `submit_habrok_sphere_l16_3d.slurm`
under `work_dir` for all 20 cases in `SphereL16ThreeDValidation.SUITE_CASES`.

# Parameters
- `work_dir::String`: Destination suite working directory.
- `erebus_root::String`: `Erebus.jl` repository path referenced by the generated SLURM script.
- `smoke::Bool`: Write fast `Nx = 19`, 3-step smoke configurations when `true`.

# Returns
- `String`: Path to the generated SLURM array script.
"""
function prepare_suite_workdir(
    work_dir::String;
    erebus_root::String=normpath(joinpath(@__DIR__, "..")),
    smoke::Bool=false,
)::String
    wdir = abspath(work_dir)
    res_dir = joinpath(wdir, "results")
    runs_dir = joinpath(wdir, "runs")
    logs_dir = joinpath(wdir, "logs")
    mkpath(res_dir)
    mkpath(runs_dir)
    mkpath(logs_dir)

    write(joinpath(res_dir, "header.csv"), join(S3V.SUITE_RESULT_HEADER, ",") * "\n")
    tags = String[]
    for e in S3V.SUITE_CASES
        (
            tg,
            _grp,
            _mid,
            rp,
            phi0,
            tf,
            dur,
            nx,
            dt_yr,
            sph,
            ral,
            chond,
            por_on,
            melt_on,
            st_on,
            _cls,
        ) = e
        push!(tags, tg)
        cdir = joinpath(runs_dir, tg)
        mkpath(cdir)
        nx_use = smoke ? 19 : nx
        nst_use = smoke ? 3 : nothing
        t_end_use = smoke ? (tf + 3.0 * dt_yr) : (tf + dur)
        S3V.write_sphere_l16_toml(
            joinpath(cdir, "erebus.toml");
            R_p=rp,
            t_form_yr=tf,
            t_end_yr=t_end_use,
            Nx=nx_use,
            dt_yr=dt_yr,
            n_steps=nst_use,
            spherical=sph,
            ratio_al=ral,
            chondritic_heating=chond,
            porosity_active=por_on,
            phi_init=phi0,
            melting_active=melt_on,
            soft_turbulence=st_on,
        )
    end
    write(joinpath(wdir, "cases.txt"), join(tags, "\n") * "\n")

    n_cases = length(tags)
    slurm_path = joinpath(wdir, "submit_habrok_sphere_l16_3d.slurm")
    eroot = abspath(erebus_root)
    slurm_txt = """
    #!/bin/bash
    #SBATCH --job-name=ereb-s3d-val
    #SBATCH --partition=regularshort
    #SBATCH --nodes=1
    #SBATCH --ntasks=1
    #SBATCH --cpus-per-task=4
    #SBATCH --mem=24G
    #SBATCH --time=03:00:00
    #SBATCH --array=1-$(n_cases)%10
    #SBATCH --output=$(logs_dir)/slurm_%A_%a.out
    #SBATCH --error=$(logs_dir)/slurm_%A_%a.err

    set -euo pipefail
    export JULIA_NUM_THREADS=4
    export OPENBLAS_NUM_THREADS=1

    TAG=\$(sed -n "\${SLURM_ARRAY_TASK_ID}p" "$(joinpath(wdir, "cases.txt"))")
    cd "$(eroot)"
    julia --project=. scripts/run_validation_sphere_l16_3d.jl --run-case "$(wdir)" "\${TAG}"
    """
    write(slurm_path, slurm_txt)
    println("Prepared $(n_cases) cases; SLURM script: $slurm_path")
    return slurm_path
end

"""
    run_single_case(work_dir, tag; smoke=false) -> String

Execute a single prepared suite case `tag` inside `work_dir`, write `profile_<tag>.csv`,
`history_<tag>.csv`, and atomic `result_<tag>.csv`, and return the result CSV path.

# Parameters
- `work_dir::String`: Suite working directory created by `prepare_suite_workdir`.
- `tag::String`: Case identifier matching an entry in `SUITE_CASES`.
- `smoke::Bool`: Use `Nr = 32` 1-D radial shells for fast smoke checks when `true`.

# Returns
- `String`: Path to `results/result_<tag>.csv`.

# Raises
- `ArgumentError` if `tag` is unknown or `runs/<tag>/erebus.toml` is missing.
"""
function run_single_case(work_dir::String, tag::String; smoke::Bool=false)::String
    idx = findfirst(e -> e[1] == tag, S3V.SUITE_CASES)
    idx === nothing && throw(ArgumentError("Unknown suite case tag '$tag'"))
    entry = S3V.SUITE_CASES[idx]
    (
        tg,
        grp,
        mid,
        rp,
        phi0,
        tf,
        dur,
        nx,
        dt_yr,
        sph,
        ral,
        chond,
        _por,
        _melt,
        _st,
        exp_cls,
    ) = entry

    wdir = abspath(work_dir)
    cdir = joinpath(wdir, "runs", tg)
    res_dir = joinpath(wdir, "results")
    mkpath(res_dir)
    toml_path = joinpath(cdir, "erebus.toml")
    isfile(toml_path) || throw(ArgumentError("Missing $toml_path; run --prepare first"))

    cfg = cd(cdir) do
        return Erebus.load_config(toml_path)
    end
    nr_use = smoke ? 32 : S3V.SUITE_NR_REF
    out = cd(cdir) do
        return S3V.run_sphere_l16_case(cfg; Nr_ref=nr_use)
    end

    # Write compact radial profile & time-history CSVs for plotting without retaining JLD2 files.
    prof_path = joinpath(res_dir, "profile_$(tg).csv")
    open(prof_path, "w") do io
        println(io, "r_m,T_K,T_max_K,phi")
        for i in eachindex(out.r)
            @printf(
                io, "%.8e,%.8e,%.8e,%.8e\n", out.r[i], out.T[i], out.T_max[i], out.phi[i],
            )
        end
    end
    hist_path = joinpath(res_dir, "history_$(tg).csv")
    open(hist_path, "w") do io
        println(io, "t_after_form_yr,T_peak_K")
        for i in eachindex(out.t_hist_yr)
            @printf(io, "%.8e,%.8e\n", out.t_hist_yr[i] - tf, out.T_peak_hist[i])
        end
    end

    # Record actual executed grid Nx and elapsed duration so --smoke runs cannot pass --suite export.
    row = join(
        [
            tg,
            String(grp),
            string(mid),
            string(cfg.grid.Nx),
            @sprintf("%.16e", rp),
            @sprintf("%.16e", phi0),
            @sprintf("%.16e", tf),
            @sprintf("%.16e", out.dur_actual_yr),
            @sprintf("%.16e", dt_yr),
            string(sph),
            @sprintf("%.16e", ral),
            string(chond),
            @sprintf("%.16e", out.T_peak_K),
            @sprintf("%.16e", out.ref1d.T_peak_K),
            @sprintf("%.16e", out.T_centre_K),
            @sprintf("%.16e", out.ref1d.T_centre_final),
            @sprintf("%.16e", out.profile_rmse_1d_K),
            @sprintf("%.16e", out.F_max),
            @sprintf("%.16e", out.ref1d.F_max),
            @sprintf("%.16e", out.melt_class),
            @sprintf("%.16e", exp_cls),
            @sprintf("%.16e", out.shell_phi40_frac),
            @sprintf("%.16e", out.ref1d.d_shell_phi40_frac),
            @sprintf("%.16e", out.ref1d.d_shell_phi10_m),
            @sprintf("%.16e", out.thermal_lse_res)
        ],
        ",",
    )
    out_csv = joinpath(res_dir, "result_$(tg).csv")
    tmp_csv = out_csv * ".tmp"
    write(tmp_csv, row * "\n")
    mv(tmp_csv, out_csv; force=true)
    @printf(
        "Completed %s -> %s (RMSE vs 1D = %.2f K, T_peak = %.1f K, F_max = %.3f)\n",
        tg,
        out_csv,
        out.profile_rmse_1d_K,
        out.T_peak_K,
        out.F_max,
    )
    return out_csv
end

"""
    write_1d_references(results_dir; smoke=false) -> String

Evaluate `solve_suite_entry_1d` across `SUITE_CASES` and write `ref1d_summary.csv`,
`ref1d_profile_<tag>.csv`, and `ref1d_history_<tag>.csv` in `results_dir`.

# Parameters
- `results_dir::String`: Output directory for 1-D reference CSVs.
- `smoke::Bool`: Evaluate only the first 2 cases at `Nr = 40` when `true`.

# Returns
- `String`: Path to `ref1d_summary.csv`.
"""
function write_1d_references(results_dir::String; smoke::Bool=false)::String
    rdir = abspath(results_dir)
    mkpath(rdir)
    nr_use = smoke ? 40 : S3V.SUITE_NR_REF
    entries = smoke ? S3V.SUITE_CASES[1:2] : S3V.SUITE_CASES
    sum_path = joinpath(rdir, "ref1d_summary.csv")
    open(sum_path, "w") do io
        println(
            io,
            "tag,R_p_m,phi_init,t_form_yr,duration_yr,spherical,T_peak_1d_K,T_final_1d_K,F_max_1d,melt_class_1d,shell_phi40_1d,shell_phi10_1d_m",
        )
        for e in entries
            tg = e[1]
            s1 = S3V.solve_suite_entry_1d(e; Nr=nr_use)
            @printf(
                io,
                "%s,%.8e,%.8e,%.8e,%.8e,%s,%.8e,%.8e,%.8e,%.1f,%.8e,%.8e\n",
                tg,
                e[4],
                e[5],
                e[6],
                e[7],
                string(e[10]),
                s1.T_peak_K,
                s1.T_centre_final,
                s1.F_max,
                s1.melt_class,
                s1.d_shell_phi40_frac,
                s1.d_shell_phi10_m,
            )
            p1_path = joinpath(rdir, "ref1d_profile_$(tg).csv")
            open(p1_path, "w") do pio
                println(pio, "r_m,T_K,T_max_K,phi")
                for i in eachindex(s1.r)
                    @printf(
                        pio,
                        "%.8e,%.8e,%.8e,%.8e\n",
                        s1.r[i],
                        s1.T[i],
                        s1.T_max[i],
                        s1.phi[i],
                    )
                end
            end
            h1_path = joinpath(rdir, "ref1d_history_$(tg).csv")
            open(h1_path, "w") do hio
                println(hio, "t_after_form_yr,T_centre_K")
                for i in eachindex(s1.t_hist_yr)
                    @printf(hio, "%.8e,%.8e\n", s1.t_hist_yr[i] - e[6], s1.T_c_hist[i])
                end
            end
        end
    end
    return sum_path
end

"""
    run_cli(args=ARGS) -> Int

Command-line entry point for `--prepare`, `--run-case`, and `--write-1d`.

# Parameters
- `args::Vector{String}`: Command-line argument vector.

# Returns
- `Int`: Exit code (`0` on success, `1` on runtime failure, `2` on invalid arguments).
"""
function run_cli(args::Vector{String}=ARGS)::Int
    isempty(args) && (println(stderr, USAGE_STR); return 2)
    smoke = "--smoke" in args
    clean_args = [a for a in args if a != "--smoke"]
    isempty(clean_args) && (println(stderr, USAGE_STR); return 2)

    cmd = clean_args[1]
    try
        if cmd == "--prepare"
            if length(clean_args) == 2
                prepare_suite_workdir(clean_args[2]; smoke=smoke)
                return 0
            elseif length(clean_args) == 4 && clean_args[3] == "--erebus-root"
                prepare_suite_workdir(clean_args[2]; erebus_root=clean_args[4], smoke=smoke)
                return 0
            end
        elseif cmd == "--run-case" && length(clean_args) == 3
            run_single_case(clean_args[2], clean_args[3]; smoke=smoke)
            return 0
        elseif cmd == "--write-1d" && length(clean_args) == 2
            write_1d_references(clean_args[2]; smoke=smoke)
            return 0
        end
        println(stderr, USAGE_STR)
        return 2
    catch err
        err isa InterruptException && rethrow()
        println(stderr, sprint(showerror, err, catch_backtrace()))
        return 1
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    exit(Base.invokelatest(run_cli, ARGS))
end
