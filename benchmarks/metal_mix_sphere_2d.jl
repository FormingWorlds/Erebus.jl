"""
    MetalMixSphere2D

A porous sphere of 20 km radius whose rock holds free iron, FeS and FeO, run with the time loop of
`Erebus` for the comparison with `MetalMixValidation.solve_metal_mix_sphere`.
"""
module MetalMixSphere2D

using Erebus

if isdefined(parentmodule(@__MODULE__), :MetalMixValidation)
    const REF = getfield(parentmodule(@__MODULE__), :MetalMixValidation)
else
    include("validation_metal_mix.jl")
    const REF = MetalMixValidation
end
const CF = REF.CF
# m^2, a tenth of the default, which needs 10 times the substeps of the flow. Heat sets the pace:
# in 1-D the core of the default rock then has 2 % less metal and forms 25 000 yr later.
const K_METAL_REF = 1.0e-10

"Copy of a section of the configuration with other values of the named `fields`."
function with_fields(cfg::T; fields...) where {T}
    return T(; (n => getfield(cfg, n) for n in fieldnames(T))..., fields...)
end

"""
    sphere_config(mix; Nx, phi_crit_perc=0.05, dt_yr=1.0e4, years=1.2e6) -> SimulationConfig

The sphere of the percolation case of the core formation page, for rock with iron and FeS and with
the permeability `K_METAL_REF` of the metal.

# Arguments
- `mix`: `iron`, `sulfide` and `FeO` of the dry rock [wt%].
- `Nx`: Nodes per side of the box.
- `phi_crit_perc`: Volume of melt from which on it flows [-].
- `dt_yr`, `years`: Time step and length of the run [yr].

# Returns
- `SimulationConfig`: A run of `years` with 1 telemetry row per step and a saved state each
  40 000 yr. A step is shorter than `dt_yr` when the temperature changes fast.
"""
function sphere_config(mix; Nx, phi_crit_perc=0.05, dt_yr=1.0e4, years=1.2e6)
    base = CF.make_percolation_case_config(;
        Nx, dt_yr, n_steps=20 * ceil(Int, years / dt_yr), k_metal_ref=K_METAL_REF
    )
    new = CoreFormationConfig()
    return with_fields(
        base;
        time=with_fields(base.time; endtime=base.time.start_time + years),
        coreformation=with_fields(
            base.coreformation;
            new.Xfe_bulk,
            new.T_eutectic,
            new.rho_metal,
            new.rho_metal_solid,
            metal_density_mode=:sanloup2000,
            phi_crit_perc,
            max_subcycles=100_000,  # 129 nodes need more than 20 000
        ),
        rock_mix=RockMixConfig(;
            w_metal_iron=mix.iron, w_metal_sulfide=mix.sulfide, w_silicate_FeO=mix.FeO
        ),
        output=with_fields(
            base.output;
            mode=:both,
            snapshot_times=collect(base.time.start_time .+ (4.0e4:4.0e4:years)),
        ),
    )
end

"""
    metal_of_state(data, cfg) -> NamedTuple

Metal of the rock markers of a saved state, with the solid densities of iron and FeS.

# Arguments
- `data`: Saved state from `load_state`.
- `cfg`: Configuration of the run.

# Returns
- `NamedTuple`: vectors over the rock markers inside the body: distance from the centre `r` [m],
  metal share of the solid `share` [-], volume shares `iron` and `sulfide` [-], sulfur of the metal
  `w_S` [-], mass of metal per volume of rock `mass` [kg/m^3] and highest temperature `T_max` [K].
"""
function metal_of_state(data, cfg)
    centre = cfg.geometry.xcenter
    distance = hypot.(data["xm"] .- centre, data["ym"] .- centre)
    rock = findall((data["tm"] .< 3) .& (distance .<= cfg.geometry.rplanet))
    share = data["Xfe_bulk"][rock]
    w_S = data["Xfe_S_m"][rock] .* 1.0e-6
    z = w_S ./ REF.S_FES
    rho = 1.0 ./ ((1.0 .- z) ./ REF.RHO_FE .+ z ./ REF.RHO_FES)
    return (;
        r=distance[rock],
        share,
        iron=share .* (1.0 .- z) .* rho ./ REF.RHO_FE,
        sulfide=share .* z .* rho ./ REF.RHO_FES,
        w_S,
        mass=share .* rho .* (1.0 .- data["phi_d"][rock]),
        T_max=data["tkm_max"][rock],
    )
end

"""
    core_of_state(data, cfg) -> NamedTuple

Core of a saved state, from all markers with at least 40 vol% metal. A marker counts as the ring
that it stands for.

# Arguments
- `data`: Saved state from `load_state`.
- `cfg`: Configuration of the run.

# Returns
- `NamedTuple`: time after the start `time_yr` [yr], radius `rcore` [m], mass of the metal `mass`
  [kg] and sulfur of this metal `w_S` [-].
"""
function core_of_state(data, cfg)
    metal = metal_of_state(data, cfg)
    core = metal.share .>= CF.PHI_CORE_THRESHOLD_REF
    R = cfg.geometry.rplanet
    ring = metal.r ./ sum(metal.r)
    mass = 4.0 / 3.0 * pi * R^3 * sum((metal.mass .* ring)[core])
    return (;
        time_yr=data["timesum"] / cfg.time.yearlength - cfg.time.start_time,
        rcore=R * cbrt(sum(ring[core])),
        mass,
        w_S=if mass > 0.0
            sum((metal.mass .* metal.w_S .* ring)[core]) / sum((metal.mass .* ring)[core])
        else
            0.0
        end,
    )
end

"""
    profile_of_state(data, cfg) -> NamedTuple

Means in shells of half a cell.

# Arguments
- `data`: Saved state from `load_state`.
- `cfg`: Configuration of the run.

# Returns
- `NamedTuple`: vectors over the shells: middle `r` [m], metal share of the solid `share` [-],
  sulfur of the metal `w_S` [-] and highest temperature `T_max` [K].
"""
function profile_of_state(data, cfg)
    metal = metal_of_state(data, cfg)
    width = cfg.grid.xsize / (cfg.grid.Nx - 1) / 2.0
    shell = floor.(Int, metal.r ./ width)
    mean(v, k, w) = sum(v[k] .* w[k]) / sum(w[k])
    rows = map(sort(unique(shell))) do n
        k = findall(==(n), shell)
        metal_weight = metal.mass .* metal.r .+ eps()
        return (;
            r=(n + 0.5) * width,
            share=mean(metal.share, k, metal.r),
            w_S=mean(metal.w_S, k, metal_weight),
            T_max=mean(metal.T_max, k, metal.r),
        )
    end
    return NamedTuple{(:r, :share, :w_S, :T_max)}(
        Tuple([row[f] for row in rows] for f in (:r, :share, :w_S, :T_max))
    )
end

"""
    run_sphere(mix, dir; kwargs...) -> NamedTuple

Run [`sphere_config`](@ref) with the options `kwargs` in the folder `dir`.

# Arguments
- `mix`: `iron`, `sulfide` and `FeO` of the dry rock [wt%].
- `dir`: Folder for the saved states and the telemetry.

# Returns
- `NamedTuple`: `core`, the results of [`core_of_state`](@ref) for each saved state, `profile`, the
  shells at the end, `cell` [m], the width of a cell, and for each step the time after the start
  `time_yr` [yr] and the core radius `rcore` [m].
"""
function run_sphere(mix, dir; kwargs...)
    cfg = sphere_config(mix; kwargs...)
    _, warnings = CF._quiet(() -> simulation_loop(cfg; output_path=dir))
    occursin("max_subcycles", warnings) && error("the flow reached max_subcycles")
    files = sort(filter(endswith(".jld2"), readdir(dir; join=true)))
    states = map(load_state, files)
    lines = split.(readlines(joinpath(dir, cfg.output.telemetry_file)), ",")
    column(name) =
        let i = findfirst(==(name), lines[1])
            [parse(Float64, row[i]) for row in lines[2:end]]
        end
    return (;
        core=[core_of_state(data, cfg) for data in states],
        profile=profile_of_state(last(states), cfg),
        cell=cfg.grid.xsize / (cfg.grid.Nx - 1),
        time_yr=1.0e6 .* column("time_Ma") .- cfg.time.start_time,
        rcore=column("rcore"),
    )
end

end # module
