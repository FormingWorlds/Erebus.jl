"""
    SerpentineBodies

Wet spheres that lose water from their rock: a closed body of 10 km radius and a body that grows from
25 to 50 km. The closed body also has a model with 1 space dimension.
"""
module SerpentineBodies

using Erebus
using Logging: NullLogger, with_logger
using ..PoreHeatValidation: reacting_sphere_1d, reacting_sphere_config

const MYR = 1.0e6                      # yr
const START = 0.5                      # Myr after the first solids
const STOP = 3.0                       # Myr after the first solids
const SAMPLED_LOOP = Ref{Any}()        # result of _sampled_loop after the first run

"""
    body_config(; Nx, mineral, grow=false, coupling=false, step=1.0) -> SimulationConfig

Configuration of a sphere with 20 percent of ice in its pores that starts 0.5 Myr after the first
solids. Water cannot leave the body.

# Arguments
- `Nx`: Number of basic nodes per side.
- `mineral`: Breakdown temperature from mineral data (`true`) or from the default law.
- `grow`: Growth from 25 to 50 km radius in 0.5 Myr in place of a fixed radius of 10 km.
- `coupling`: Value of `reaction.fluid_overpressure_coupling`.
- `step`: Factor on the limits of the time step for its length and for the changes of temperature,
  porosity and position in a step [-], with 1 for steps of at most 5000 yr.

# Throws
- `DomainError`: If `step` is not in (0, 1].
"""
function body_config(;
    Nx::Integer, mineral::Bool, grow::Bool=false, coupling::Bool=false, step::Real=1.0
)
    0.0 < step <= 1.0 || throw(DomainError(step, "step must be in (0, 1]"))
    cfg = reacting_sphere_config(; Nx, pore_properties=:temperature)
    radius, side = grow ? (25.0e3, 140.0e3) : (10.0e3, 28.0e3)
    settings = Dict{String,Any}(
        "grid.xsize" => side,
        "grid.ysize" => side,
        "geometry.rplanet" => radius,
        "geometry.rcrust" => radius,
        "geometry.xcenter" => side / 2,
        "geometry.ycenter" => side / 2,
        "geometry.gravity_mode" => "enclosed_mass",
        "time.start_time" => START * MYR,
        "time.endtime" => STOP * MYR,
        "time.dt_initial" => 5.0e3 * step,
        "time.dt_longest" => 5.0e3 * step,
        "time.DTmax" => cfg.time.DTmax * step,
        "time.dxymax" => cfg.time.dxymax * step,
        "time.dxymax_fluid" => cfg.time.dxymax_fluid * step,
        "time.dxymax_air" => cfg.time.dxymax_air * step,
        "solver.dphimax" => cfg.solver.dphimax * step,
        "thermodynamics.surface_temperature" => grow ? "sticky_air" : "fixed",
        "thermodynamics.phim0" => 0.2,
        "thermodynamics.tmfluidphase" => 273.0,
        "coreformation.Xfe_bulk" => 0.2,
        "reaction.fluid_overpressure_coupling" => coupling,
        "reaction.hydration_mode" => 3,
        "reaction.dehydration_mode" => 3,
        "reaction.dphi_reaction_max" => cfg.reaction.dphi_reaction_max * step,
        "melting.active" => false,
        "venting.active" => false,
        "accretion.active" => grow,
        "accretion.R_initial" => radius,
        "accretion.R_target" => 50.0e3,
        "accretion.mode" => "linear_radius",
        "accretion.t_start_myr" => START,
        "accretion.t_duration_myr" => 0.5,
        "accretion.dR_dt_constant" => 25.0e3 / (0.5 * MYR * cfg.time.yearlength),
        "accretion.M_initial" => 4pi * radius^3 * cfg.accretion.rho_bulk / 3,
        "accretion.phi_accreted" => 0.2,
        "accretion.Xfe_bulk_accreted" => 0.2,
        "accretion.snowline_coupling" => false,
    )
    mineral && merge!(
        settings,
        Dict{String,Any}(
            "reaction.equilibrium_mode" => "mineral_data",
            "reaction.delta_H" => 75.0e3,
            "reaction.delta_H_liquid" => 40.0e3,
        ),
    )
    return Erebus.override_config(cfg, settings)
end

"""
    body_1d(; mineral, shells=240, every=250.0, drain=false, contract=false) -> NamedTuple

History of the closed body in 1 dimension, with the values of [`reacting_sphere_1d`](@ref).

# Arguments
- `mineral`: Breakdown temperature from mineral data at the pressure of the rock (`true`) or 667 K.
- `shells`: Number of shells, with equal widths at the start.
- `every`: Time between 2 values [yr].
- `drain`: Water that the rock releases leaves the body.
- `contract`: The shells contract with their rock and water, and the surface temperature stays at 10 km.
"""
function body_1d(;
    mineral::Bool,
    shells::Integer=240,
    every::Real=250.0,
    drain::Bool=false,
    contract::Bool=false,
)
    return reacting_sphere_1d(
        Erebus.PoreFilling(273.0, 2.0, 1000.0, 1000.0);
        radius=10.0e3,
        porosity=0.2,
        start_yr=START * MYR,
        years=(STOP - START) * MYR,
        shells,
        every,
        drain,
        contract,
        breakdown=mineral ? Erebus.serpentine_temperature : _ -> 2000.0 / 3.0,
    )
end

"""
    body_measures(t_myr, peak, share) -> NamedTuple

Measures of a history up to 3 Myr after the first solids.

# Arguments
- `t_myr`: Times after the first solids [Myr], rising.
- `peak`: Highest temperature of the rock at these times [K].
- `share`: Share of the silicate that holds water at these times [-].

# Returns
- `release`: First time [Myr] at which the share is more than 0.01 below its first maximum, which is
  the maximum up to the highest temperature. It is `NaN` if the rock keeps its water.
- `lowest`: Smallest share after that maximum [-].
- `final`: Share at 3 Myr [-].
- `highest`: Highest temperature [K].
- `early`: Highest temperature of the rock at 0.65 Myr [K].

# Throws
- `ArgumentError`: If the lengths differ, the times do not rise or they do not span 0.65 to 3 Myr.
"""
function body_measures(t_myr, peak, share)
    length(t_myr) == length(peak) == length(share) ||
        throw(ArgumentError("times, temperatures and shares must have the same length"))
    all(>(0), diff(t_myr)) || throw(ArgumentError("times must rise"))
    first(t_myr) < 0.65 && last(t_myr) >= STOP - 1.0e-9 ||
        throw(ArgumentError("times must span 0.65 to $STOP Myr"))
    function at(values, t)
        n = clamp(searchsortedfirst(t_myr, t), 2, length(t_myr))
        part = (t - t_myr[n - 1]) / (t_myr[n] - t_myr[n - 1])
        return values[n - 1] + part * (values[n] - values[n - 1])
    end
    kept = findall(<(STOP), t_myr)
    t = [t_myr[kept]; STOP]
    T, x = [peak[kept]; at(peak, STOP)], [share[kept]; at(share, STOP)]
    highest, hot = findmax(T)
    wettest, first_wet = findmax(x[1:hot])
    lost = findfirst(<(wettest - 0.01), x[first_wet:end])
    release = lost === nothing ? NaN : t[first_wet + lost - 1]
    lowest = minimum(x[first_wet:end])
    return (; release, lowest, final=last(x), highest, early=at(peak, 0.65))
end

"""
    sample_body(cfg, output_path; probe=nothing) -> NamedTuple

Run `cfg` with all parts of the time loop and keep the values of each step.

# Arguments
- `cfg`: Configuration of the run.
- `output_path`: Folder for the output of the run.
- `probe`: Function that is called with the simulation state at the end of each step.

# Returns
- `t_myr`: Time after the first solids at the end of each step [Myr].
- `peak`: Highest temperature of the rock markers [K].
- `share`: Share of the silicate of the sphere that holds water [-].
- `radius`: Prescribed radius of the body [m], independent of contraction.
- `dt_yr`: Length of the step [yr].

# Throws
- `ErrorException`: If the end of a step is not found once in the source of the time loop.
"""
function sample_body(cfg, output_path::AbstractString; probe=nothing)
    history = NTuple{5,Float64}[]
    begin_myr = cfg.time.start_time / MYR
    # The type of `probe` stays hidden, so that the time loop compiles once for all probes
    hidden = Ref{Any}(probe)
    function sample(state)
        core = state.markers.core
        rock = findall(<(3), core.tm)
        weight = @view core.n_rock_m[rock]
        share = sum(weight .* @view core.XWsolidm[rock]) / sum(weight)
        t_myr = state.timesum / cfg.time.yearlength / MYR
        dt_yr = (t_myr - (isempty(history) ? begin_myr : first(last(history)))) * MYR
        peak = maximum(@view core.tkm[rock])
        push!(history, (t_myr, peak, share, state.accumulators.rplanet, dt_yr))
        hidden[] === nothing || hidden[](state)
        return nothing
    end
    isassigned(SAMPLED_LOOP) || (SAMPLED_LOOP[] = _sampled_loop())
    with_logger(NullLogger()) do
        return redirect_stderr(devnull) do
            return Base.invokelatest(SAMPLED_LOOP[], sample, cfg, String(output_path))
        end
    end
    columns = ntuple(k -> getindex.(history, k), 5)
    return NamedTuple{(:t_myr, :peak, :share, :radius, :dt_yr)}(columns)
end

# The time loop of Erebus with a call of `sample(state)` at the end of each step, because the
# telemetry has no share of bound water.
function _sampled_loop()
    source = read(joinpath(pkgdir(Erebus), "src", "simulation", "loop.jl"), String)
    head = "function simulation_loop(\n    cfg::SimulationConfig=default_config();\n"
    last_line = "            _is_last_step(timestep, state.timesum, cfg) && break\n"
    start = findfirst(head, source)
    start === nothing && error("the head of simulation_loop has changed")
    body = source[first(start):last(findnext("\nend\n", source, first(start)))]
    count(last_line, body) == 1 || error("the end of a step of simulation_loop has changed")
    body = replace(
        body,
        head => "function (sample, cfg::SimulationConfig, output_path::String;\n",
        "    output_path::String=cfg.output.output_dir,\n" => "",
        last_line => "            sample(state)\n" * last_line,
    )
    return Base.include_string(Erebus, body, "simulation_loop with samples")
end

end
