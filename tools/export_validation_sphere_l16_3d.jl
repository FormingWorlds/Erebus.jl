#!/usr/bin/env julia
# Export the sphere_l16_3d CI record and 20-case 3-D spherical geometry and L16a suite record.
# Usage: julia --project=. tools/export_validation_sphere_l16_3d.jl [--accept-physics-change] [record_path] | --suite <run_dir> [record_path]

isdefined(@__MODULE__, :PorousShellExport) ||
    include(joinpath(@__DIR__, "export_validation_porous_shell.jl"))

module SphereL16ThreeDExport

using Dates
using Printf
using TOML
using ..PorousShellExport: check_clean_source_tree, last_src_commit, metric_status

const DEFAULT_RECORD_PATH = normpath(
    joinpath(@__DIR__, "..", "benchmarks", "records", "sphere_l16_3d.toml")
)
const DEFAULT_SUITE_RECORD_PATH = normpath(
    joinpath(@__DIR__, "..", "benchmarks", "records", "sphere_l16_3d_suite.toml")
)
const RECORD_NOTE = "Validation of Erebus.jl 3-D spherical (spherical_metric = true, spherical_flow = true) versus pinned 2-D cylindrical disk configurations and comparison against the 3-D planetesimal benchmark suite of Lichtenberg et al. (2016a, Icarus 274, 350-365)."

"""
    sphere_l16_3d_validation_module(hosts=(parentmodule(@__MODULE__), Main)) -> Module

Return the loaded `SphereL16ThreeDValidation` module from `hosts`.

# Parameters
- `hosts::Tuple`: Candidate parent modules searched in order.

# Returns
- `Module`: The `SphereL16ThreeDValidation` benchmark module.

# Raises
- `ErrorException` if `SphereL16ThreeDValidation` is not defined in any module in `hosts`.
"""
function sphere_l16_3d_validation_module(
    hosts::Tuple=(parentmodule(@__MODULE__), Main)
)::Module
    for host in hosts
        if Base.invokelatest(isdefined, host, :SphereL16ThreeDValidation)
            return Base.invokelatest(getfield, host, :SphereL16ThreeDValidation)
        end
    end
    return error(
        "SphereL16ThreeDValidation is not loaded; include benchmarks/validation_sphere_l16_3d.jl first",
    )
end

"""
    metric_description(id) -> String

Return the human-readable description of a metric id in the 3-D spherical and L16a records.

# Parameters
- `id::AbstractString`: Canonical metric identifier.

# Returns
- `String`: Human-readable metric description including grid `Nx`.

# Raises
- `ArgumentError` if `id` is not a recognized `sphere_l16_3d` metric identifier.
"""
function metric_description(id::AbstractString)::String
    S3V = sphere_l16_3d_validation_module()
    nx = S3V.metric_nx(id)
    id == "steady_parabola_cyl_to_sph_ratio" &&
        return "Steady uniform-heating central excess-temperature ratio dT_2D(0) / dT_3D(0) against exact 3/2 = 1.5"
    id == "preflight_l16_heating_rel_err" &&
        return "Relative difference between step-1 rock-marker adiabatic 26Al heating rate at ratio_al = 5.85e-5 and closed-form decay power"
    id == "geom_l0_sphere_tfinal_K" &&
        return "Final central rock temperature in 3-D spherical L0 run (R_p = 10 km) against 1-D spherical FV reference (Nx=$(nx))"
    id == "geom_l0_sphere_profile_rmse_K" &&
        return "Radial temperature profile RMSE in 3-D spherical L0 run (R_p = 10 km) against 1-D spherical FV reference (Nx=$(nx))"
    id == "geom_l0_disk_tfinal_K" &&
        return "Final central rock temperature in pinned 2-D cylindrical disk L0 run (R_p = 10 km) against 1-D cylindrical FV reference (Nx=$(nx))"
    id == "geom_l0_disk_profile_rmse_K" &&
        return "Radial temperature profile RMSE in pinned 2-D cylindrical disk L0 run (R_p = 10 km) against 1-D cylindrical FV reference (Nx=$(nx))"
    id == "geom_l0_disk_minus_sphere_tfinal_K" &&
        return "Central temperature excess of 2-D cylindrical disk over 3-D sphere at R_p = 10 km against 1-D FV difference (Nx=$(nx))"
    id == "l16_solid_tpeak_K" &&
        return "Peak interior rock temperature in late-formed porous sphere (t_form = 1.40 Myr, ratio_al = 5.85e-5) against 1-D spherical FV (Nx=$(nx))"
    id == "l16_solid_fmax" &&
        return "Maximum silicate melt fraction in sub-solidus sintering sphere (t_form = 1.40 Myr, ratio_al = 5.85e-5, Nx=$(nx))"
    id == "l16_solid_shell_phi40_frac" &&
        return "Normalized porous outer shell fraction (phi > 0.40) in sub-solidus sintering sphere against 1-D spherical FV (Nx=$(nx))"
    id == "l16_magma_tpeak_K" &&
        return "Soft-turbulence buffered peak temperature in early-formed magma-ocean sphere (t_form = 0.20 Myr, ratio_al = 5.85e-5) against 1-D spherical FV (Nx=$(nx))"
    id == "l16_magma_fmax" &&
        return "Maximum silicate melt fraction in early-formed magma-ocean sphere (t_form = 0.20 Myr, ratio_al = 5.85e-5) against 1-D spherical FV (Nx=$(nx))"

    startswith(id, "profile_rmse_1d_") &&
        return "Radial temperature profile RMSE between 2-D/3-D Erebus.jl and matched 1-D radial FV reference at target epoch (Nx=$(nx))"
    if startswith(id, "dt_target_1d_")
        use_final =
            occursin("_hot_l0_", id) ||
            any(m -> occursin("_$(m)_", id), (620, 623, 625, 626))
        epoch_lbl = use_final ? "target-epoch final" : "peak"
        return "Absolute $(epoch_lbl) interior temperature difference |T(Erebus) - T(1D-FV)| (Nx=$(nx))"
    end
    startswith(id, "dt_geom_shift_1d_") &&
        return "2-D cylindrical disk minus 3-D sphere peak temperature excess on 10 km porous planetesimal against 1-D FV difference (Nx=$(nx))"
    startswith(id, "energy_res_") &&
        return "Normalized discrete residual of the thermal linear system on the final step (Nx=$(nx))"
    startswith(id, "shell_phi40_") &&
        return "Normalized outer porous shell thickness d_shell(phi > 0.40)/R_p against 1-D radial FV reference (Nx=$(nx))"
    startswith(id, "melt_class_") &&
        return "Discrete silicate melt-threshold class (0 = sub-solidus, 1 = 0 < F_max < 0.40, 2 = F_max >= 0.40) against expected benchmark class (Nx=$(nx))"
    return throw(ArgumentError("Unknown sphere_l16_3d metric id '$id'"))
end

"""
    _format_config_kv(key, v) -> String

Serialize a `[config]` key-value entry `key => v` into canonical TOML line format.

# Parameters
- `key::String`: Configuration summary key.
- `v`: Scalar float, integer, boolean, string, or vector value.

# Returns
- `String`: TOML line ending with `\\n`.
"""
function _format_config_kv(key::String, v)::String
    v isa Union{AbstractVector,AbstractString,Bool,Integer} &&
        return sprint(TOML.print, Dict(key => v))
    return "$key = $(repr(Float64(v)))\n"
end

"""
    record_text(; kwargs...) -> String

Format a complete `sphere_l16_3d` or `sphere_l16_3d_suite` validation record TOML string.

# Parameters
- `id`: Record metadata identifier.
- `title`: Record title string.
- `citation`: Reference citation string.
- `comment`: Header comment line.
- `src_commit`: 40-character lowercase `src/` commit SHA-1.
- `config_sha256`: 64-character canonical configuration SHA-256 hex digest.
- `summary`: Configuration summary dictionary.
- `keys`: Ordered `[config]` key tuple.
- `metrics`: Vector of metric named tuples.
- `case_summaries`: Optional vector of `[[case_summaries]]` per-case summary named tuples.
- `attributed_differences`: Optional vector of `[[attributed_differences]]` named tuples.

# Returns
- `String`: Serialized TOML document.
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
    case_summaries=nothing,
    attributed_differences=nothing,
)::String
    S3V = sphere_l16_3d_validation_module()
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
    println(io, "page = \"validation/sphere_l16_3d.md\"")
    println(io, "src_commit = \"$src_commit\"")
    println(
        io, "timestamp_utc = \"$(Dates.format(now(Dates.UTC), "yyyy-mm-ddTHH:MM:SSZ"))\""
    )
    println(io, "julia_version = \"$(VERSION)\"")
    println(io, "config_sha256 = \"$config_sha256\"")
    println(io, "reference_type = \"analytical_and_1d_spherical_fv\"")
    println(io, "reference_citation = \"$citation\"")
    println(io)
    println(io, "[config]")
    for key in keys
        print(io, _format_config_kv(key, summary[key]))
    end
    for m in metrics
        lim = S3V.metric_limit(m.id)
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
        println(io, "units = \"$(S3V.metric_units(m.id))\"")
        println(io, "status = \"$status\"")
    end
    if case_summaries !== nothing
        for cs in case_summaries
            println(io)
            println(io, "[[case_summaries]]")
            println(io, "tag = \"$(cs.tag)\"")
            @printf(io, "T_peak_erebus_K = %.16e\n", Float64(cs.T_peak_erebus_K))
            @printf(io, "T_peak_1d_K = %.16e\n", Float64(cs.T_peak_1d_K))
            @printf(io, "T_final_erebus_K = %.16e\n", Float64(cs.T_final_erebus_K))
            @printf(io, "T_final_1d_K = %.16e\n", Float64(cs.T_final_1d_K))
            @printf(io, "F_max_erebus = %.16e\n", Float64(cs.F_max_erebus))
            @printf(io, "F_max_1d = %.16e\n", Float64(cs.F_max_1d))
            @printf(io, "shell_phi40_erebus = %.16e\n", Float64(cs.shell_phi40_erebus))
            @printf(io, "shell_phi40_1d = %.16e\n", Float64(cs.shell_phi40_1d))
        end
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

"""
    _write_validated(text, record_path, default_path; update_docs=true) -> Dict{String,Any}

Validate `text` with `validate_record_dict`, write it to `record_path`, and synchronize
`docs/src/validation/sphere_l16_3d.md` when writing to `default_path`.

# Parameters
- `text::String`: Serialized TOML record text.
- `record_path::String`: Output `.toml` path.
- `default_path::String`: Canonical record path triggering markdown table synchronization.
- `update_docs::Bool`: Update `docs/src/validation/sphere_l16_3d.md` when `true`.

# Returns
- `Dict{String,Any}`: Parsed TOML dictionary.

# Raises
- `ErrorException` if `validate_record_dict` reports any schema or tolerance failure.
"""
function _write_validated(
    text::String, record_path::String, default_path::String; update_docs::Bool=true
)
    S3V = sphere_l16_3d_validation_module()
    data = TOML.parse(text)
    ok, errs = S3V.PSV.validate_record_dict(
        data; require_doc_pages=false, check_doc_sync=false
    )
    ok || error(
        "Refusing to write invalid validation record to $record_path: " * join(errs, "; "),
    )
    mkpath(dirname(record_path))
    write(record_path, text)
    if update_docs && abspath(record_path) == abspath(default_path)
        doc_path = joinpath(@__DIR__, "..", "docs", "src", "validation", "sphere_l16_3d.md")
        if isfile(doc_path)
            S3V.PSV.update_record_doc_block!(data) ||
                @warn "Documentation page has no record table to update"
        end
    end
    return data
end

"""
    _checked_commit(commit) -> String

Verify that `commit` is a 40-character lowercase hexadecimal Git SHA-1.

# Parameters
- `commit::String`: Candidate Git commit hash.

# Returns
- `String`: Validated `commit`.

# Raises
- `DomainError` if `commit` does not match `^[0-9a-f]{40}\$`.
"""
function _checked_commit(commit::String)::String
    occursin(r"^[0-9a-f]{40}$", commit) || throw(
        DomainError(
            commit, "src_commit must be a 40-character lowercase hexadecimal SHA-1"
        ),
    )
    return commit
end

"""
    write_sphere_l16_3d_record(record_path=DEFAULT_RECORD_PATH; src_commit=nothing, bench=nothing, accept_physics_change=false, update_docs=true) -> NamedTuple

Run (or accept pre-evaluated `bench`) and write `benchmarks/records/sphere_l16_3d.toml`.

# Parameters
- `record_path::String`: Destination TOML file path.
- `src_commit::Union{String,Nothing}`: Explicit 40-hex `src/` commit SHA-1, or `nothing`.
- `bench`: Pre-computed output of `evaluate_sphere_l16_3d_benchmark()`, or `nothing`.
- `accept_physics_change::Bool`: Allow overwriting values outside regression bands when `true`.
- `update_docs::Bool`: Synchronize the validation markdown table when writing `DEFAULT_RECORD_PATH`.

# Returns
- `NamedTuple`: Benchmark evaluation result `bench`.

# Raises
- `DomainError` if `record_path` is empty or `src_commit` is malformed.
- `ErrorException` if regression bands or reference tolerances fail.
"""
function write_sphere_l16_3d_record(
    record_path::String=DEFAULT_RECORD_PATH;
    src_commit::Union{String,Nothing}=nothing,
    bench=nothing,
    accept_physics_change::Bool=false,
    update_docs::Bool=true,
)
    S3V = sphere_l16_3d_validation_module()
    isempty(record_path) && throw(DomainError(record_path, "Record path must be non-empty"))
    commit = _checked_commit(something(src_commit, last_src_commit()))
    b = bench === nothing ? S3V.evaluate_sphere_l16_3d_benchmark() : bench
    if isfile(record_path) && !accept_physics_change
        ok, errs = S3V.check_physics_regression_bands(b.metrics, record_path)
        ok || error(
            "Refusing to overwrite $record_path without --accept-physics-change: " *
            join(errs, "; "),
        )
    end
    cfgs = S3V.make_ci_case_configs()
    refs = S3V.expected_metric_references(; ref=b.reference)
    metrics = [
        (;
            id,
            case=S3V.CASE_ID,
            nx=S3V.metric_nx(id),
            value=b.metrics[id],
            reference=refs[id],
        ) for id in S3V.EXPECTED_METRIC_IDS
    ]
    text = record_text(;
        id=S3V.RECORD_ID,
        title="3-D Spherical vs 2-D Cylindrical Disk Geometry and L16a Melting-Regime Validation",
        citation="Exact steady-state cylindrical and spherical parabolic temperature profiles (A/V = 2/R vs 3/R), standalone 1-D radial finite-volume reference solvers, and Lichtenberg et al. (2016a, Icarus 274, 350-365) porous-planetesimal melting thresholds",
        comment="CI validation record of 3-D spherical versus 2-D cylindrical disk thermal evolution and Lichtenberg et al. (2016a) porous melting regimes. Generated by tools/export_validation_sphere_l16_3d.jl.",
        src_commit=commit,
        config_sha256=S3V.canonical_config_sha256(cfgs),
        summary=S3V.expected_config_summary(cfgs),
        keys=S3V.PSV.REQUIRED_CONFIG_KEYS[S3V.RECORD_ID],
        metrics,
    )
    _write_validated(text, record_path, DEFAULT_RECORD_PATH; update_docs=update_docs)
    return b
end

"""
    read_suite_results(run_dir) -> Dict{String,NamedTuple}

Read and validate `result_<tag>.csv` rows for all 20 entries of `SUITE_CASES` from `run_dir`.

# Parameters
- `run_dir::String`: Directory holding `header.csv` and `result_<tag>.csv` files.

# Returns
- `Dict{String,NamedTuple}`: Parsed metrics keyed by suite case tag.

# Raises
- `ArgumentError` if any header, CSV file, metadata column, or thermal linear residual check fails.
"""
function read_suite_results(run_dir::String)
    S3V = sphere_l16_3d_validation_module()
    rows_of(p) = [split(strip(l), ",") for l in eachline(p) if !isempty(strip(l))]
    hdr_path = joinpath(run_dir, "header.csv")
    isfile(hdr_path) || throw(ArgumentError("Missing $hdr_path"))
    hdr = String.(only(rows_of(hdr_path)))
    hdr == collect(S3V.SUITE_RESULT_HEADER) ||
        throw(ArgumentError("$hdr_path has unexpected columns $hdr"))

    out = Dict{String,NamedTuple}()
    for entry in S3V.SUITE_CASES
        (
            tag,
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
            col("group") == String(grp) &&
            parse(Int, col("model_id")) == mid &&
            parse(Int, col("Nx")) == nx &&
            isapprox(num("R_p_m"), rp; rtol=1.0e-12) &&
            isapprox(num("phi_init"), phi0; atol=1.0e-12) &&
            isapprox(num("t_form_yr"), tf; rtol=1.0e-12) &&
            isapprox(num("duration_yr"), dur; atol=dt_yr, rtol=1.0e-4) &&
            isapprox(num("dt_yr"), dt_yr; rtol=1.0e-12) &&
            (col("spherical") == string(sph)) &&
            isapprox(num("ratio_al"), ral; rtol=1.0e-12) &&
            (col("chondritic_heating") == string(chond)) &&
            isapprox(num("melt_class_expected"), exp_cls; atol=1.0e-12) &&
            isfinite(e_res) &&
            0.0 <= e_res <= 1.0e-7
        ok ||
            throw(ArgumentError("$path fails metadata or energy residual check for '$tag'"))

        out[tag] = (;
            nx,
            T_peak_erebus_K=num("T_peak_erebus_K"),
            T_peak_1d_K=num("T_peak_1d_K"),
            T_final_erebus_K=num("T_final_erebus_K"),
            T_final_1d_K=num("T_final_1d_K"),
            profile_rmse_1d_K=num("profile_rmse_1d_K"),
            F_max_erebus=num("F_max_erebus"),
            F_max_1d=num("F_max_1d"),
            melt_class_erebus=num("melt_class_erebus"),
            melt_class_expected=num("melt_class_expected"),
            shell_phi40_erebus=num("shell_phi40_erebus"),
            shell_phi40_1d=num("shell_phi40_1d"),
            shell_phi10_1d_m=num("shell_phi10_1d_m"),
            energy_res_erebus=e_res,
        )
    end
    return out
end

"""
    _build_attributed_differences(res) -> Vector{NamedTuple}

Construct the six `[[attributed_differences]]` entries (`G3D-1` to `G3D-6`) from parsed
suite results `res`.

# Parameters
- `res::Dict{String,NamedTuple}`: Output of `read_suite_results`.

# Returns
- `Vector{NamedTuple}`: Six attributed physical and grid-resolution difference records.
"""
function _build_attributed_differences(res::Dict{String,NamedTuple})
    S3V = sphere_l16_3d_validation_module()
    sm_sph = res["geom_small_l0_sph_nx101"]
    sm_dsk = res["geom_small_l0_disk_nx101"]
    sm_l2c_sph = res["geom_small_l2c_sph_nx101"]
    sm_l2c_dsk = res["geom_small_l2c_disk_nx101"]
    ht_sph = res["geom_hot_l0_sph_nx101"]
    ht_dsk = res["geom_hot_l0_disk_nx101"]
    m623 = res["l16_623_sph_nx101"]
    m624 = res["l16_624_sph_nx101"]
    m624_sil = res["l16_624_silnorm_sph_nx101"]
    fig11_tmax_K = 1579.0

    mk(id, case, mech, units, pl, pv, cl, cv) = (;
        id,
        case,
        mechanism=mech,
        units,
        primary_label=pl,
        primary_value=Float64(pv),
        comparison_label=cl,
        comparison_value=Float64(cv),
        difference=Float64(pv) - Float64(cv),
    )

    return [
        mk(
            "G3D-1_small_10km_disk_over_sphere_peak_excess",
            "geom_small_l0_sph_nx101",
            "Lower 2-D cylindrical surface-to-volume ratio A/V = 2/R_p vs 3-D spherical A/V = 3/R_p keeps 10 km L0 disk warmer at peak",
            "K",
            "2-D cylindrical disk T_peak (geom_small_l0_disk_nx101)",
            sm_dsk.T_peak_erebus_K,
            "3-D sphere T_peak (geom_small_l0_sph_nx101)",
            sm_sph.T_peak_erebus_K,
        ),
        mk(
            "G3D-2_small_10km_l2c_melt_suppression_in_3d",
            "geom_small_l2c_sph_nx101",
            "Faster 3-D spherical boundary cooling on 10 km porous planetesimal suppresses peak silicate melt fraction relative to 2-D disk",
            "dimensionless",
            "2-D cylindrical disk F_max (geom_small_l2c_disk_nx101)",
            sm_l2c_dsk.F_max_erebus,
            "3-D sphere F_max (geom_small_l2c_sph_nx101)",
            sm_l2c_sph.F_max_erebus,
        ),
        mk(
            "G3D-3_hot_50km_15myr_eigenmode_cooling_separation",
            "geom_hot_l0_sph_nx101",
            "1.7066x faster 3-D fundamental conductive eigenmode decay (pi^2 / j_01^2) cools 50 km L0 sphere ~400 K below 2-D disk by 15 Myr",
            "K",
            "2-D cylindrical disk T_final at 15 Myr (geom_hot_l0_disk_nx101)",
            ht_dsk.T_final_erebus_K,
            "3-D sphere T_final at 15 Myr (geom_hot_l0_sph_nx101)",
            ht_sph.T_final_erebus_K,
        ),
        mk(
            "G3D-4_model623_9p55myr_soft_turb_vs_fig11_stokes_plumes",
            "l16_623_sph_nx101",
            "Soft-turbulence k_eff turns off below F = 0.40 (1639 K), whereas 3-D Boussinesq Stokes partial-melt plumes in Lichtenberg et al. (2016a, Fig. 11) continue cooling to 1579 K at 9.55 Myr",
            "K",
            "Erebus.jl 3-D soft-turbulence T_final at 9.55 Myr (l16_623_sph_nx101)",
            m623.T_final_erebus_K,
            "Lichtenberg et al. (2016a, Fig. 11 colorbar) 3-D T_max at 9.55 Myr",
            fig11_tmax_K,
        ),
        mk(
            "G3D-5_model624_solidus_straddle_chondritic_vs_silicate_norm",
            "l16_624_sph_nx101",
            "Near-adiabatic 110 km Model 624 (t_form = 1.70 Myr, tau_diff ~ 42 Myr) straddles T_solidus = 1416.19 K between chondritic-bulk and pure-silicate 26Al power normalizations",
            "K",
            "3-D Model 624 T_peak under chondritic-bulk 26Al scaling (l16_624_sph_nx101)",
            m624.T_peak_erebus_K,
            "3-D Model 624 T_peak under pure-silicate 26Al scaling (l16_624_silnorm_sph_nx101)",
            m624_sil.T_peak_erebus_K,
        ),
        mk(
            "G3D-6_model627_subkilometer_skin_vs_l16_261cubed_cell",
            "l16_627_sph_nx101",
            "1-D unsintered cold outer skin on 170 km Model 627 is sub-kilometer (< 0.5 dx_3D), below the 1923.1 m cell width of the fixed 500 km 261^3 3-D grid in Lichtenberg et al. (2016a, Section 2.5)",
            "m",
            "1-D spherical unsintered outer skin d_shell(phi > 0.10) on Model 627",
            S3V.solve_suite_entry_1d(
                only(filter(e -> e[1] == "l16_627_sph_nx101", S3V.SUITE_CASES))
            ).d_shell_phi10_m,
            "Lichtenberg et al. (2016a) fixed 500 km 261^3 3-D grid cell width dx_3D",
            S3V.L16_DX3D_M,
        ),
    ]
end

"""
    write_suite_record(run_dir; record_path=DEFAULT_SUITE_RECORD_PATH, src_commit=nothing, update_docs=true) -> Dict{String,Any}

Assemble and validate `benchmarks/records/sphere_l16_3d_suite.toml` from `run_dir`.

# Parameters
- `run_dir::String`: Directory containing `header.csv` and all 20 `result_<tag>.csv` files.
- `record_path::String`: Destination suite record TOML file path.
- `src_commit::Union{String,Nothing}`: Explicit 40-hex `src/` commit SHA-1, or `nothing`.
- `update_docs::Bool`: Synchronize the markdown table in `docs/src/validation/sphere_l16_3d.md`.

# Returns
- `Dict{String,Any}`: Parsed and validated TOML record dictionary.

# Raises
- `ArgumentError` if `run_dir` is incomplete or inconsistent.
- `DomainError` if `src_commit` is malformed.
- `ErrorException` if any suite metric fails its acceptance limit.
"""
function write_suite_record(
    run_dir::String;
    record_path::String=DEFAULT_SUITE_RECORD_PATH,
    src_commit::Union{String,Nothing}=nothing,
    update_docs::Bool=true,
)
    S3V = sphere_l16_3d_validation_module()
    commit = _checked_commit(something(src_commit, last_src_commit()))
    res = read_suite_results(run_dir)
    refs = S3V.expected_suite_references()
    val_map = Dict{String,Float64}()
    case_map = Dict{String,String}()
    nx_map = Dict{String,Int}()

    set_m!(id, v, tg, nx) = (val_map[id]=Float64(v); case_map[id]=tg; nx_map[id]=nx)

    for entry in S3V.SUITE_CASES
        tg = entry[1]
        grp = entry[2]
        mid = entry[3]
        nx = entry[8]
        r = res[tg]
        if grp === :geometry
            if tg == "geom_small_l2c_sph_nx101"
                dt_shift =
                    res["geom_small_l2c_disk_nx101"].T_peak_erebus_K - r.T_peak_erebus_K
                set_m!("dt_geom_shift_1d_$(tg)", dt_shift, tg, nx)
                set_m!("shell_phi40_$(tg)", r.shell_phi40_erebus, tg, nx)
                set_m!("energy_res_$(tg)", r.energy_res_erebus, tg, nx)
            elseif tg == "geom_small_l2c_disk_nx101"
                set_m!("melt_class_$(tg)", r.melt_class_erebus, tg, nx)
                set_m!("shell_phi40_$(tg)", r.shell_phi40_erebus, tg, nx)
                set_m!("energy_res_$(tg)", r.energy_res_erebus, tg, nx)
            else
                set_m!("profile_rmse_1d_$(tg)", r.profile_rmse_1d_K, tg, nx)
                dt_val = if occursin("_hot_l0_", tg)
                    abs(r.T_final_erebus_K - r.T_final_1d_K)
                else
                    abs(r.T_peak_erebus_K - r.T_peak_1d_K)
                end
                set_m!("dt_target_1d_$(tg)", dt_val, tg, nx)
            end
        else
            set_m!("melt_class_$(tg)", r.melt_class_erebus, tg, nx)
            dt_val = if mid in (620, 623, 625, 626)
                abs(r.T_final_erebus_K - r.T_final_1d_K)
            else
                abs(r.T_peak_erebus_K - r.T_peak_1d_K)
            end
            set_m!("dt_target_1d_$(tg)", dt_val, tg, nx)
        end
    end

    ids = S3V.suite_metric_ids()
    metrics = [
        (; id, case=case_map[id], nx=nx_map[id], value=val_map[id], reference=refs[id]) for
        id in ids
    ]
    case_sums = [
        (;
            tag=e[1],
            res[e[1]].T_peak_erebus_K,
            res[e[1]].T_peak_1d_K,
            res[e[1]].T_final_erebus_K,
            res[e[1]].T_final_1d_K,
            res[e[1]].F_max_erebus,
            res[e[1]].F_max_1d,
            res[e[1]].shell_phi40_erebus,
            res[e[1]].shell_phi40_1d,
        ) for e in S3V.SUITE_CASES
    ]
    attrs = _build_attributed_differences(res)
    text = record_text(;
        id=S3V.SUITE_RECORD_ID,
        title="3-D Spherical vs 2-D Cylindrical Disk Geometry and Lichtenberg et al. (2016a) 3-D Benchmark Suite",
        citation="20-case 3-D spherical (spherical_metric = true, spherical_flow = true) and pinned 2-D cylindrical disk validation against standalone 1-D radial finite-volume reference solvers across 10 km and 50 km baselines (Nx = 65, 101, 161) and all 10 distinct 3-D planetesimal parameter points (Models 617-627, Table B.4 and Fig. 11) of Lichtenberg et al. (2016a, Icarus 274, 350-365)",
        comment="Habrok 20-case 3-D spherical geometry and Lichtenberg et al. (2016a) validation suite record, including [[case_summaries]] and [[attributed_differences]] G3D-1..G3D-6. Generated by tools/export_validation_sphere_l16_3d.jl.",
        src_commit=commit,
        config_sha256=S3V.suite_config_sha256(),
        summary=S3V.expected_suite_summary(),
        keys=S3V.PSV.REQUIRED_CONFIG_KEYS[S3V.SUITE_RECORD_ID],
        metrics,
        case_summaries=case_sums,
        attributed_differences=attrs,
    )
    return _write_validated(
        text, record_path, DEFAULT_SUITE_RECORD_PATH; update_docs=update_docs
    )
end

"""
    run_export_cli(args=ARGS; src_commit=nothing, bench=nothing, check_clean_tree=true, dirty_status=nothing, update_docs=true, repo_root=...) -> Int

Command-line entry point for exporting CI and 20-case suite 3-D spherical validation records.

# Parameters
- `args::Vector{String}`: CLI argument vector.
- `src_commit::Union{String,Nothing}`: Optional override for 40-hex `src/` commit SHA-1.
- `bench`: Optional pre-evaluated live CI benchmark output.
- `check_clean_tree::Bool`: Refuse export when `src/`, `benchmarks/`, or `tools/` is dirty.
- `dirty_status::Union{String,Nothing}`: Optional synthetic `git status` string for tests.
- `update_docs::Bool`: Update `docs/src/validation/sphere_l16_3d.md` table block when `true`.
- `repo_root::String`: Repository root directory checked for clean working tree status.

# Returns
- `Int`: Exit code (`0` on success, `1` on dirty tree or failed check, `2` on usage error).

# Raises
- `DomainError` if an explicit `src_commit` or `record_path` fails domain validation.
"""
function run_export_cli(
    args::Vector{String}=ARGS;
    src_commit::Union{String,Nothing}=nothing,
    bench=nothing,
    check_clean_tree::Bool=true,
    dirty_status::Union{String,Nothing}=nothing,
    update_docs::Bool=true,
    repo_root::String=normpath(joinpath(@__DIR__, "..")),
)::Int
    usage = "Usage: julia --project=. tools/export_validation_sphere_l16_3d.jl [--accept-physics-change] [record_path] | --suite <run_dir> [record_path]"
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
            write_sphere_l16_3d_record(
                record_path;
                src_commit=commit,
                bench,
                accept_physics_change=accept,
                update_docs=update_docs,
            )
        else
            write_suite_record(
                suite_dir; record_path, src_commit=commit, update_docs=update_docs
            )
        end
        println("Wrote $record_path")
        return 0
    catch err
        (err isa DomainError || err isa InterruptException) && rethrow()
        println(stderr, sprint(showerror, err, catch_backtrace()))
        return 1
    end
end

end # module SphereL16ThreeDExport

if abspath(PROGRAM_FILE) == @__FILE__
    include(joinpath(@__DIR__, "..", "benchmarks", "validation_sphere_l16_3d.jl"))
    exit(Base.invokelatest(SphereL16ThreeDExport.run_export_cli, ARGS))
end
