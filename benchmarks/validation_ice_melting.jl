"""
    IceMeltingValidation

Rock boxes in which pore ice melts, without fluid flow: the heat balance of the rock markers, and
a melting front with an exact solution. The exact solution does not call `Erebus`.
"""
module IceMeltingValidation

using Erebus
using Logging
using Random
using StaticArrays

const YEAR_S = 3.15576e7
const T_MELT = 273.0            # K, start of the melting range
const T_RANGE = 2.0             # K, width of the melting range
const ICE_HEAT = 1000.0 * 333.55e3  # J/m^3, heat of fusion per volume of pore ice
const BOX_POROSITY = 0.2
# Rock with 20 % of pores: volumetric heat capacity [J/(m^3 K)] and Bruggeman conductivity
# [W/(m K)] of solid (3.3e6, 3.0) and water (1.0e6, 50.0)
const BOX_HEAT_CAPACITY = 0.8 * 3.3e6 + 0.2 * 1.0e6
const BOX_CONDUCTIVITY = 5.568534551

# Melting front: warm half and cold half [K], start and end time [s], box side [m]
const FRONT_WARM = 330.0
const FRONT_COLD = 265.0
const FRONT_START = 0.1e6 * YEAR_S
const FRONT_END = 0.6e6 * YEAR_S
const FRONT_SIDE = 40.0e3

"""
    melted_fraction(T) -> Float64

Melted fraction of the pore ice, linear over the melting range.

# Arguments
- `T`: Temperature [K].

# Returns
- `Float64`: Melted fraction in [0, 1].
"""
melted_fraction(T) = clamp((T - T_MELT) / T_RANGE, 0.0, 1.0)

"""
    error_function(x) -> Float64

Error function from its series `2/sqrt(pi) exp(-x^2) sum 2^n x^(2n+1) / (2n+1)!!`.

# Arguments
- `x`: Real number; beyond 6 the result is 1 or -1.

# Returns
- `Float64`: Error function of `x`.
"""
function error_function(x::Real)::Float64
    abs(x) > 6.0 && return sign(x)
    term = total = Float64(x)
    n = 0
    while abs(term) > 1.0e-17 * abs(total)
        n += 1
        term *= 2.0 * x^2 / (2n + 1)
        total += term
    end
    return 2.0 / sqrt(pi) * exp(-x^2) * total
end

"""
    _bisect(f, a, b) -> Float64

Root of `f` by bisection.

# Arguments
- `f`: Continuous function with 1 root in `[a, b]` and different signs on its 2 sides.
- `a`, `b`: Lower and upper end of the interval.

# Returns
- `Float64`: Root of `f`.

# Raises
- `ArgumentError`: If `f` has the same sign at both ends, or no finite value at one of them.
"""
function _bisect(f, a::Float64, b::Float64)::Float64
    fa, fb = f(a), f(b)
    isfinite(fa) && isfinite(fb) ||
        throw(ArgumentError("the function has no finite value at $a or $b"))
    iszero(fa) && return a
    iszero(fb) && return b
    (fa > 0.0) != (fb > 0.0) ||
        throw(ArgumentError("the function has no change of sign from $a to $b"))
    rising = fb > 0.0
    for _ in 1:200
        c = (a + b) / 2
        (f(c) > 0.0) == rising ? (b = c) : (a = c)
    end
    return (a + b) / 2
end

"""
    front_solution() -> NamedTuple

Exact temperature of rock with pore ice whose left half starts warm and whose right half starts
cold, for conduction in 1 direction without a heat source.

The solution depends on `s = x / sqrt(t)` alone. The heat of fusion adds `ICE_HEAT * phi / T_RANGE`
to the heat capacity inside the melting range, so there are 3 zones with constant values, and an
error function solves each of them. The 2 zone limits follow from equal heat flux on both sides.

# Returns
- `T(x, t)`: Temperature [K] at the distance `x` [m] from the middle, at the time `t` [s].
- `position(t)`: Distance [m] at which `T = 274` K, the middle of the melting range.
- `s1`, `s2`: Limits [m/s^(1/2)] at which `T` is 275 K and 273 K.
"""
function front_solution()
    outer = 2.0 * sqrt(BOX_CONDUCTIVITY / BOX_HEAT_CAPACITY)
    melting =
        2.0 *
        sqrt(BOX_CONDUCTIVITY / (BOX_HEAT_CAPACITY + ICE_HEAT * BOX_POROSITY / T_RANGE))
    E = error_function
    # Slope of the error function in the variable s
    slope(s, a) = 2.0 / sqrt(pi) / a * exp(-(s / a)^2)
    T_high = T_MELT + T_RANGE
    span(s1, s2) = E(s2 / melting) - E(s1 / melting)
    # The flux at the warm limit s1 gives the cold limit s2
    warm_flux(s1) = (FRONT_WARM - T_high) * slope(s1, outer) / (1.0 + E(s1 / outer))
    cold_limit(s1) = _bisect(
        s2 -> T_RANGE * slope(s1, melting) / span(s1, s2) - warm_flux(s1),
        s1 + 1.0e-9 * outer,
        s1 + 10.0 * outer,
    )
    function cold_mismatch(s1)
        s2 = cold_limit(s1)
        cold = (T_MELT - FRONT_COLD) * slope(s2, outer) / (1.0 - E(s2 / outer))
        return T_RANGE * slope(s2, melting) / span(s1, s2) - cold
    end
    # Above this s1 no cold limit gives the flux of the warm zone
    s1_max = _bisect(
        s1 -> T_RANGE * slope(s1, melting) / (1.0 - E(s1 / melting)) - warm_flux(s1),
        0.0,
        5.0 * melting,
    )
    s1 = _bisect(cold_mismatch, 0.0, s1_max * (1.0 - 1.0e-6))
    s2 = cold_limit(s1)
    function temperature(x, t)
        s = x / sqrt(t)
        s < s1 && return FRONT_WARM -
               (FRONT_WARM - T_high) * (1.0 + E(s / outer)) / (1.0 + E(s1 / outer))
        s < s2 &&
            return T_high - T_RANGE * (E(s / melting) - E(s1 / melting)) / span(s1, s2)
        return FRONT_COLD +
               (T_MELT - FRONT_COLD) * (1.0 - E(s / outer)) / (1.0 - E(s2 / outer))
    end
    s_mid = _bisect(s -> temperature(s, 1.0) - (T_MELT + T_RANGE / 2), s1, s2)
    return (; T=temperature, position=t -> s_mid * sqrt(t), s1, s2)
end

"""
    box_config(; side, Nx, dt_yr, options...) -> SimulationConfig

Square box of porous rock without fluid flow, reaction and yielding.

# Arguments
- `side`: Side of the box [m].
- `Nx`: Number of basic nodes per side.
- `dt_yr`: Time step [yr].
- `heating`: Whether 26Al heats the rock.
- `radius`: Radius of the rock body [m]; the box holds no air when its corners lie inside.
- `crust_from`: Distance from the middle [m] at which the markers of the crust begin.
- `spherical`: Whether heat flows as in a sphere, so that a marker counts with its length `2r`.
- `surface_temperature`: `:sticky_air`, `:fixed` or `:insulated`.
- `T_surface`: Temperature of the fixed surface [K].
- `relaxation`: Whether the markers relax toward the temperature of the grid.
- `ice`: Whether the pore ice takes up heat of fusion.
- `pore_properties`: `:constant` or `:temperature`, the heat values of the ice and water.
- `porosity`: Porosity of the rock [-].
- `start_yr`: Time after the first solids at which the run starts [yr].
- `salt`: Mass fraction of salt in the pore water [-].
- `tkerrmax`: Tolerance of the thermal iteration [K].
- `DTmax`: Largest change of the temperature of a node in a step [K].

# Returns
- `SimulationConfig`: Configuration with 1 fixed time step. `Erebus.override_config` refuses it
  when the body is larger than the box.
"""
function box_config(;
    side::Real,
    Nx::Integer,
    dt_yr::Real,
    heating::Bool=true,
    radius::Real=50.0e3,
    crust_from::Real=radius,
    spherical::Bool=false,
    surface_temperature::Symbol=:sticky_air,
    T_surface::Real=170.0,
    relaxation::Bool=true,
    ice::Bool=true,
    pore_properties::Symbol=:constant,
    porosity::Real=BOX_POROSITY,
    start_yr::Real=1.8e6,
    salt::Real=0.0,
    tkerrmax::Real=1.0e-3,
    DTmax::Real=1.0e3,
)
    zero3 = SVector(0.0, 0.0, 0.0)
    return SimulationConfig(;
        grid=GridConfig(; Nx=Nx, Ny=Nx, xsize=side, ysize=side),
        geometry=GeometryConfig(;
            rplanet=radius,
            rcrust=crust_from,
            xcenter=side / 2,
            ycenter=side / 2,
            spherical_metric=spherical,
            spherical_flow=false,
        ),
        time=TimeConfig(;
            start_time=start_yr, dt_initial=dt_yr, dt_longest=dt_yr, dtcoefup=1.0, DTmax
        ),
        materials=MaterialConfig(;
            alphasolidm=zero3,
            alphafluidm=zero3,
            kphim0=SVector(1.0e-30, 1.0e-30, 1.0e-30),
            tkm0=SVector(268.0, 268.0, 170.0),
            XWsolidm_init=zero3,
        ),
        thermodynamics=ThermalConfig(;
            hr_al=heating,
            hr_fe=false,
            phim0=porosity,
            dT_ice=T_RANGE,
            ice_latent_heat=ice,
            pore_properties=pore_properties,
            brine_freezing_active=salt > 0.0,
            w_salt_brine=salt,
            thermal_buoyancy=false,
            surface_temperature=surface_temperature,
        ),
        reaction=ReactionConfig(; active=false, tkerrmax),
        disk=DiskConfig(; enabled=surface_temperature === :fixed, t_ambient=T_surface),
        solver=SolverConfig(;
            randomize_composition=false,
            seed=42,
            direct_solver=:umfpack,
            dsubgridt=relaxation ? 1.0 : 0.0,
        ),
        output=OutputConfig(; savematstep=99_999, save_final=false),
    )
end

"""
    start_box(cfg; temperature, noise=0.0, steps_done=1) -> NamedTuple

Markers, grid and workspaces of a box, with a given start temperature of the rock.

# Arguments
- `cfg`: Configuration from [`box_config`](@ref).
- `temperature`: Function `(x, y) -> T` [K] of the marker position [m].
- `noise`: Largest relative change of the porosity of a marker, from 0 to 1, from a fixed random
  sequence.
- `steps_done`: Number of the last step. With `0` the next step is the first step of a run, in
  which the rock takes its temperature from the nodes.

# Returns
- `cfg`, `state`, `coords`, `ws`: Configuration, state, grid coordinates and workspaces.

# Raises
- `ArgumentError`: If `noise` lies outside `[0, 1]`.
"""
function start_box(
    cfg::SimulationConfig; temperature, noise::Real=0.0, steps_done::Integer=1
)
    0.0 <= noise <= 1.0 || throw(ArgumentError("noise must lie between 0 and 1"))
    state, coords, ws = mktempdir() do dir
        st, co, work, telemetry, _ = with_logger(NullLogger()) do
            return Erebus.init_simulation(cfg; output_path=dir)
        end
        telemetry === nothing || close(telemetry)
        return st, co, work
    end
    core = state.markers.core
    rng = MersenneTwister(7)
    for m in eachindex(core.tm)
        core.tm[m] < 3 || continue
        core.tkm[m] = temperature(core.xm[m], core.ym[m])
        phi = cfg.thermodynamics.phim0 * (1.0 + noise * (2.0 * rand(rng) - 1.0))
        core.phim[m] = core.phinewm[m] = phi
    end
    state.timestep = steps_done
    return (; cfg, state, coords, ws)
end

"""
    take_step!(box; source=nothing, shorten=false) -> NamedTuple

Advance a box by 1 time step of its configuration and balance the heat of the rock markers.

# Arguments
- `box`: Result of [`start_box`](@ref); the step changes its state.
- `source`: Heat source of all nodes [W/m^3] in place of the radioactive heat, or `nothing`.
- `shorten`: Whether the solve can make the time step shorter. This needs a box without radioactive
  heat when `source` is given, because a shorter step computes the radioactive heat again.

# Returns
All heats are sums over the rock markers per marker volume [J/m^3], times the length `2r` [m] of
each marker or cell centre with `spherical = true`:
- `gained`: Heat of the markers after the step minus before it, sensible and of fusion. The balance
  uses `ICE_HEAT`, not the heat of fusion of the configuration.
- `shared`: Heat that the change of the nodes brings to the markers by their weights.
- `given`: Heat that the thermal solve gave to its cells, from the heat capacity and the pore ice of
  the solve and from the volume of the cells. It counts the air too, except with a fixed surface.
- `exchanged`: The sum of the absolute heats of these cells.
- `decay`: Radioactive heat of the markers in this step.
- `limited`: Cooling that the limits of the marker temperatures left in the markers.
- `below_floor`: Largest distance [K] of a marker below the lowest of its start temperature and the
  temperatures of its nodes before and after the step, or 0 without such a marker.
- `above_nodes`: Largest distance [K] of a marker above its hottest node, or 0 without such a marker.

# Raises
- `ErrorException`: If the solve does not converge, or shortens the time step without `shorten`.
- `ArgumentError`: If `shorten` and `source` are set in a box with radioactive heat.
"""
function take_step!(box; source=nothing, shorten::Bool=false)
    (; cfg, state, coords, ws) = box
    if shorten &&
        source !== nothing &&
        (cfg.thermodynamics.hr_al || cfg.thermodynamics.hr_fe)
        throw(ArgumentError("a shorter step would replace `source` by radioactive heat"))
    end
    core = state.markers.core
    g = state.grids
    dt = cfg.time.dt_initial * YEAR_S
    state.timestep += 1
    state.dt = dt
    Erebus.prepare_step_ambient!(state, coords, cfg, ws)
    Erebus.radiogenic_heating!(state, coords, cfg)
    Erebus.snapshot_radiogenic_step_start!(ws, state, cfg)
    Erebus.interpolate_markers_to_grid!(
        state,
        coords,
        cfg;
        p2m_workspace=ws.p2m,
        thread_buffers=ws.thread_buffers,
        interp_arrays=ws.interp_arrays,
        rock_sums=ws.rock_sums,
    )
    source === nothing || (g.HR .= source)
    # Without gravity nothing moves
    g.gx .= 0.0
    g.gy .= 0.0
    Erebus.snapshot_step_start_inventories!(ws, state, cfg)
    Erebus.update_step_start_pressures!(state)
    solve = with_logger(NullLogger()) do
        return Erebus.solve_thermomechanical_iterations!(
            state, coords, cfg, ws; dt_step_initial=dt
        )
    end
    solve.thermochemical_converged && (shorten || isapprox(state.dt, dt; rtol=1.0e-9)) ||
        error("the solve did not converge with the step of $(dt / YEAR_S) yr")
    shorten && (dt = state.dt)

    rock = findall(<(3), core.tm)
    # Weight of a marker or a cell: 1, or its length in the sphere
    spherical = cfg.geometry.spherical_metric
    weight = spherical ? copy(core.w3d_m) : ones(length(core.tm))
    T0, c, phi = copy(core.tkm), weight .* core.rhocptotalm, weight .* core.phim
    # Pores whose heat capacity depends on temperature count from the nodes, not from the marker
    filling = Erebus.pore_filling(cfg)
    pore_c(m) = filling === nothing ? 0.0 : phi[m] * filling(T0[m])
    C, P = zero(g.tk1), zero(g.tk1)
    for m in rock
        i, j, w = Erebus.p_node_weights(core, m, coords)
        Erebus.interpolate_add_to_grid!(i, j, w, c[m] - pore_c(m), C)
        Erebus.interpolate_add_to_grid!(i, j, w, phi[m], P)
    end
    ice_heat = cfg.thermodynamics.ice_latent_heat ? ICE_HEAT : 0.0
    T_melt = Erebus.effective_fluid_melting_temperature(cfg.thermodynamics)
    melted(T) = clamp((T - T_melt) / cfg.thermodynamics.dT_ice, 0.0, 1.0)
    dT, df = g.tk2 .- g.tk1, melted.(g.tk2) .- melted.(g.tk1)
    excess = Erebus.excess_pore_heat.(Ref(filling), g.tk1, g.tk2)
    pore_heat = filling === nothing ? excess : excess .+ filling.(g.tk1) .* dT
    shared = sum(C .* dT .+ P .* (ice_heat .* df .+ pore_heat))
    # The solve gives its heat to the cells inside the box, and each has the volume of its markers
    markers_per_cell = coords.dx * coords.dy / Erebus.marker_area(coords)
    cell_heat = map(CartesianIndices((2:(coords.Ny1 - 1), 2:(coords.Nx1 - 1)))) do n
        r = hypot(coords.xp[n[2]] - coords.xcenter, coords.yp[n[1]] - coords.ycenter)
        heat =
            g.RHOCP[n] * dT[n] + ws.thermal.phi_rock_p[n] * (ice_heat * df[n] + excess[n])
        return markers_per_cell * (spherical ? 2.0 * r : 1.0) * heat
    end
    decay = sum(m -> weight[m] * core.hrtotalm[m], rock) * dt

    update = Erebus.diffuse_and_update_markers!(state, coords, cfg, ws)
    Erebus.vent_and_degas!(state, coords, cfg; Fm_step_start=ws.Fm_step_start)
    state.timesum += dt
    gained = sum(rock) do m
        df = melted(core.tkm[m]) - melted(T0[m])
        beyond = Erebus.excess_pore_heat(filling, T0[m], core.tkm[m])
        return c[m] * (core.tkm[m] - T0[m]) + phi[m] * (ice_heat * df + beyond)
    end
    function around(T, m)
        i, j, _ = Erebus.p_node_weights(core, m, coords)
        return @view T[i:(i + 1), j:(j + 1)]
    end
    below_floor = maximum(rock; init=0.0) do m
        return min(T0[m], minimum(around(g.tk1, m)), minimum(around(g.tk2, m))) -
               core.tkm[m]
    end
    return (;
        gained,
        shared,
        given=sum(cell_heat),
        exchanged=sum(abs, cell_heat),
        decay,
        limited=update.heat_lost,
        below_floor,
        above_nodes=maximum(m -> core.tkm[m] - maximum(around(g.tk2, m)), rock; init=0.0),
    )
end

"""
    closed_box(; dt_yr, Nx, time_yr, noise, air, temperature, options...) -> NamedTuple

Run a rock box that 26Al heats while its ice melts, and balance its heat at each step.

The default start has a melting front: 276 K in the middle, and colder rock outside. Without
air no heat leaves the box.

# Arguments
- `dt_yr`: Time step [yr].
- `Nx`: Number of basic nodes per side.
- `time_yr`: Model time [yr], a whole number of time steps.
- `noise`: Largest relative change of the porosity of a marker.
- `air`: Whether air surrounds the rock, in a box of 140 km instead of 60 km.
- `temperature`: Start temperature [K] as a function `(x, y) -> T`, or `nothing` for the default.
- `options`: Further keywords of [`box_config`](@ref).

# Returns
- `rows`: Results of [`take_step!`](@ref).
- `balance`: Largest `|gained - shared| / exchanged` of all steps [-].
- `closure`: The same without the heat that the limits left in the markers [-].
- `closure_solve`: The same with `given`, the heat of the solve itself, for `shared` [-]; it has a
  meaning without air or with a fixed surface.
- `surplus`: Heat gained in the whole run over the radioactive heat, minus 1 [-]; it has a meaning
  with heating only.
- `T_mean`: Mean temperature of the rock markers at the end [K].
- `box`: State at the end.

# Raises
- `ArgumentError`: If `dt_yr` is not positive, `time_yr` is not a whole number of time steps, or
  `noise` lies outside `[0, 1]`.
- `ErrorException`: If a solve does not converge with the given time step.
"""
function closed_box(;
    dt_yr::Real,
    Nx::Integer=33,
    time_yr::Real=64.0e3,
    noise::Real=0.0,
    air::Bool=false,
    temperature=nothing,
    options...,
)
    dt_yr > 0.0 && isfinite(time_yr / dt_yr) ||
        throw(ArgumentError("dt_yr must be positive and time_yr finite"))
    steps = round(Int, time_yr / dt_yr)
    steps >= 1 && isapprox(steps * dt_yr, time_yr; rtol=1.0e-12) ||
        throw(ArgumentError("time_yr must be a whole number of time steps"))
    side = air ? 140.0e3 : 60.0e3
    middle = side / 2
    front(x, y) = 276.0 - 40.0 * ((x - middle)^2 + (y - middle)^2) / 50.0e3^2
    cfg = box_config(; side, Nx, dt_yr, options...)
    box = start_box(
        cfg; temperature=temperature === nothing ? front : temperature, noise=noise
    )
    rows = [take_step!(box) for _ in 1:steps]
    core = box.state.markers.core
    rock = findall(<(3), core.tm)
    return (;
        rows,
        balance=maximum(abs(r.gained - r.shared) / r.exchanged for r in rows),
        closure=maximum(abs(r.gained - r.shared - r.limited) / r.exchanged for r in rows),
        closure_solve=maximum(
            abs(r.gained - r.given - r.limited) / r.exchanged for r in rows
        ),
        surplus=sum(r -> r.gained, rows) / sum(r -> r.decay, rows) - 1.0,
        T_mean=sum(core.tkm[rock]) / length(rock),
        box,
    )
end

"""
    melting_front(; steps, Nx=65, shift=0.0, side=40.0e3) -> NamedTuple

Run the melting front of [`front_solution`](@ref) from 0.1 to 0.6 Myr.

# Arguments
- `steps`: Number of equal time steps.
- `Nx`: Number of basic nodes per side.
- `shift`: Distance [m] that the rock moves across the front during the run, at most 1 box side.
  Rock that leaves the box comes back on the warm side.
- `side`: Side of the box [m]. The exact solution holds for rock without ends.

# Returns
- `position`, `exact`: Distance [m] of the 274 K point from the middle of the moving rock.
- `x`: Distance [m] of the nodes from the middle of the moving rock at the end. With `shift = 0`
  this is the middle of the box.
- `T`, `T_exact`: Temperatures [K] of these nodes, in the row of nodes next to the middle.
- `rock_types`: Material types in the box; 3 is air.
- `conductivity`, `heat_capacity`: Values of the solve in the middle of the box [W/(m K)] and
  [J/(m^3 K)].

# Raises
- `ArgumentError`: If `steps` is below 1 or `shift` lies outside `[0, side]`.
- `ErrorException`: If a solve does not converge with the given time step, or if the front has
  left the box.
"""
function melting_front(;
    steps::Integer, Nx::Integer=65, shift::Real=0.0, side::Real=FRONT_SIDE
)
    steps >= 1 || throw(ArgumentError("the run needs at least 1 time step"))
    0.0 <= shift <= side || throw(ArgumentError("shift must lie between 0 and side"))
    dt_yr = (FRONT_END - FRONT_START) / steps / YEAR_S
    # With this radius the corners of the box hold rock too
    cfg = box_config(; side, Nx, dt_yr, heating=false, radius=side)
    exact = front_solution()
    box = start_box(cfg; temperature=(x, y) -> exact.T(x - side / 2, FRONT_START))
    core = box.state.markers.core
    for _ in 1:steps
        for m in eachindex(core.xm)
            core.xm[m] += shift / steps
            if core.xm[m] > side
                core.xm[m] -= side
                core.tkm[m] = FRONT_WARM
            end
        end
        take_step!(box)
    end
    row = Nx ÷ 2 + 1
    x = box.coords.xp[2:Nx] .- side / 2 .- shift
    T = box.state.grids.tk2[row, 2:Nx]
    j = findfirst(j -> T[j] > T_MELT + T_RANGE / 2 >= T[j + 1], 1:(length(T) - 1))
    j === nothing && error("the box holds no 274 K point at the end")
    position = x[j] + (T[j] - T_MELT - T_RANGE / 2) / (T[j] - T[j + 1]) * (x[j + 1] - x[j])
    return (;
        position,
        exact=exact.position(FRONT_END),
        x,
        T,
        T_exact=exact.T.(x, FRONT_END),
        rock_types=unique(core.tm),
        conductivity=box.state.grids.KX[row, row],
        heat_capacity=box.state.grids.RHOCP[row, row],
    )
end

end # module
