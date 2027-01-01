"""
    RockAndIceVolumeValidation

Rock that dries in closed pores, rock with ice that the surface vents drain, and the depth to
which ice evaporates. The exact results do not call `Erebus`.
"""
module RockAndIceVolumeValidation

using Erebus
using Logging

include("validation_water_budget.jl")
using .WaterBudgetValidation: V_WATER, YEAR_S, small_body_config, solid_volume

const T_MELT = 273.0                # K, start of the melting range
const T_RANGE = 2.0                 # K, width of the melting range
const ICE_HEAT = 1000.0 * 333.55e3  # J/m^3, heat of fusion per volume of pore ice
const C_SOLID = 3.3e6               # J/(m^3 K), heat capacity of the solid
const C_WATER = 1.0e6               # J/(m^3 K), heat capacity of the pore water
const DRAIN_POROSITY = 0.2

"""
    with_fields(cfg; fields...) -> typeof(cfg)

Copy of a configuration or of one of its sections with other values of the named `fields`.
"""
function with_fields(cfg::T; fields...) where {T}
    names = fieldnames(T)
    old = NamedTuple{names}(getfield.(Ref(cfg), names))
    return T(; merge(old, NamedTuple(fields))...)
end

"""
    rock_volume(X, phi) -> Float64

Volume of rock with its pores per mole of silicate [m^3/mol].

# Arguments
- `X`: Molar fraction of hydrated silicate [-].
- `phi`: Porosity [-].

# Returns
- `Float64`: Volume [m^3/mol].
"""
rock_volume(X, phi) = solid_volume(X) / (1.0 - phi)

"""
    closed_rock_growth(X, X0, phi0; solid=solid_volume) -> Float64

Growth of rock that keeps all its water while the hydrated fraction changes from `X0` to `X`.

# Arguments
- `X`, `X0`: Molar fraction of hydrated silicate at the end and at the start [-].
- `phi0`: Porosity at the start [-].
- `solid`: Function of `X` with the volume of the solid [m^3/mol].

# Returns
- `Float64`: Change of the volume of the rock with its pores over its start value [-].
"""
function closed_rock_growth(X, X0, phi0; solid=solid_volume)
    return (solid(X) - solid(X0) + (X0 - X) * V_WATER) / rock_volume(X0, phi0)
end

"""
    ice_left(T0; phi0=DRAIN_POROSITY) -> Float64

Share of the pore water that stays as ice when a vent takes all the liquid water of the rock.

The water leaves in small parts. After each part some ice melts with the heat of the rock, which
cools, until the rest is ice at `T_MELT`. With the frozen fraction `u` of the pore water and the
ice volume `i` per volume of solid, the heat balance is `di/du = -b - a i/u` with
`a = T_RANGE C_WATER / ICE_HEAT` and `b = T_RANGE C_SOLID / ICE_HEAT`.

# Arguments
- `T0`: Start temperature [K].
- `phi0`: Start porosity [-].

# Returns
- `Float64`: Ice at the end over the pore water at the start [-], 1 for frozen rock.
"""
function ice_left(T0; phi0=DRAIN_POROSITY)
    u0 = clamp(1.0 - (T0 - T_MELT) / T_RANGE, 0.0, 1.0)
    a, b = T_RANGE * C_WATER / ICE_HEAT, T_RANGE * C_SOLID / ICE_HEAT
    pores = phi0 / (1.0 - phi0)
    ice = u0^a * (u0 * pores + b * u0 / (1.0 + a)) - b / (1.0 + a)
    return max(0.0, ice) / pores
end

"""
    dry_layer(T, pore; time=1.0e6 * YEAR_S) -> Float64

Depth to which ice evaporates through dry rock into a vacuum.

The vapour pressure over ice follows Murphy and Koop (2005), Eq. 7, and the depth
`sqrt(2 D t rho_vapour / rho_ice)` follows Schorghofer and Hsieh (2018), Eq. 47, with the mean
speed `v` of the molecules and `D = v pore / 3`. The heat of the evaporation sets no limit here.

# Arguments
- `T`: Temperature of the ice [K].
- `pore`: Free path of the molecules, about the pore size [m].
- `time`: Time [s].

# Returns
- `Float64`: Depth of the dry layer [m].
"""
function dry_layer(T, pore; time=1.0e6 * YEAR_S)
    k_B, mass = 1.380649e-23, 18.015 * 1.66054e-27
    pressure = exp(9.550426 - 5723.265 / T + 3.53068 * log(T) - 0.00728332 * T)
    density = pressure * mass / (k_B * T)
    speed = sqrt(8.0 * k_B * T / (pi * mass))
    return sqrt(2.0 * speed * pore / 3.0 * density / 927.0 * time)
end

"""
    body_state(cfg) -> NamedTuple

State of a run after its setup, with its coordinates and workspaces.

# Arguments
- `cfg`: Simulation configuration.

# Returns
- `NamedTuple`: `state`, `coords`, `ws` and `cfg`.
"""
function body_state(cfg::SimulationConfig)
    return mktempdir() do dir
        with_logger(NullLogger()) do
            state, coords, ws, io, _ = Erebus.init_simulation(
                cfg; output_path=dir, restart_from="", force_restart_config=false
            )
            io === nothing || close(io)
            return (; state, coords, ws, cfg)
        end
    end
end

"""
    body_step!(s, dt) -> Nothing

Solve 1 step and update the markers of the state `s`; the markers keep their places.

# Arguments
- `s`: Result of [`body_state`](@ref).
- `dt`: Longest time step [s].

# Raises
- `ErrorException`: If the step does not converge.
"""
function body_step!(s, dt)::Nothing
    (; state, coords, ws, cfg) = s
    state.timestep += 1
    state.dt = dt
    with_logger(NullLogger()) do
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
        Erebus.solve_gravity!(state, coords, cfg; F_grav=ws.F_grav, RP=ws.RP, SP=ws.SP)
        Erebus.snapshot_step_start_inventories!(ws, state, cfg)
        Erebus.update_step_start_pressures!(state)
        solved = Erebus.solve_thermomechanical_iterations!(
            state, coords, cfg, ws; dt_step_initial=dt
        )
        solved.plastic_converged && solved.thermochemical_converged ||
            error("the step at $(state.timesum) s did not converge")
        Erebus.diffuse_and_update_markers!(state, coords, cfg, ws)
        return Erebus.vent_and_degas!(
            state,
            coords,
            cfg;
            Fm_step_start=ws.Fm_step_start,
            phi_step_start=Erebus.porosity_at_step_start(state.markers.core, ws),
            liquid_m=cfg.venting.active ? ws.hydromech.liquid_m : nothing,
        )
    end
    state.timesum += state.dt
    return nothing
end

"""
    opened_and_grown(s, V0) -> NamedTuple

Change of the space of the rock and of the rock itself in the last step, for cells of rock only.

# Arguments
- `s`: Result of [`body_state`](@ref) after a step.
- `V0`: Volume of each marker before the step [m^3].

# Returns
- `NamedTuple`: values at each node inside the body: `opened`, the divergence of the solid
  velocity times the time step [-], `grown`, the gain of the rock markers around the node over
  their volume after the step [-], and `X`, the hydrated fraction of these markers [-].
"""
function opened_and_grown(s, V0)
    (; state, coords, cfg) = s
    core, g, geo = state.markers.core, state.grids, cfg.geometry
    V1 = marker_volumes(core)
    function at_nodes(value)
        sum_nodes = zeros(coords.Ny1, coords.Nx1)
        Erebus._add_rock_volume_to_nodes!(sum_nodes, core, value, coords)
        return sum_nodes
    end
    gain, size1 = at_nodes(m -> V1[m] - V0[m]), at_nodes(m -> V1[m])
    bound = at_nodes(m -> core.n_rock_m[m] * core.XWsolidm[m])
    silicate = at_nodes(m -> core.n_rock_m[m])
    inside = filter(CartesianIndices(gain)) do k
        r = hypot(coords.xp[k[2]] - geo.xcenter, coords.yp[k[1]] - geo.ycenter)
        return r < geo.rplanet - 0.9 * hypot(coords.dx, coords.dy)
    end
    opened = map(inside) do k
        return state.dt * Erebus._darcy_divergence(
            g.vx, g.vy, k[1], k[2], coords, geo.spherical_flow, geo.xcenter, geo.ycenter
        )
    end
    return (; opened, grown=(gain ./ size1)[inside], X=(bound ./ silicate)[inside])
end

"""
    marker_volumes(core) -> Vector{Float64}

Volume of each rock marker with its pores [m^3], from its amount of rock; 0 for air.
"""
marker_volumes(core) = core.n_rock_m .* rock_volume.(core.XWsolidm, core.phim)

"""
    drying_rock(; X0=1.0, phi0=0.05, T0=1050.0, steps=80) -> NamedTuple

Hot hydrated rock that frees its water into closed pores, solved with the full pressure equation.

The outer rock dries at another rate than the centre, so each inner node counts with its own rock.

# Arguments
- `X0`: Start molar fraction of hydrated silicate [-].
- `phi0`: Start porosity [-].
- `T0`: Start temperature [K].
- `steps`: Number of time steps.

# Returns
- `NamedTuple`: means over the inner nodes after each step: `X`, the hydrated fraction of the rock
  [-], and `growth`, the change of the space of the rock over its start value [-].
"""
function drying_rock(; X0=1.0, phi0=0.05, T0=1050.0, steps=80)
    s = body_state(small_body_config(; X0, phi0, T0, beta_solid=0.0, beta_fluid=0.0))
    core = s.state.markers.core
    X, growth, space = Float64[], Float64[], 1.0
    for _ in 1:steps
        V0 = marker_volumes(core)
        body_step!(s, 1000.0 * YEAR_S)
        nodes = opened_and_grown(s, V0)
        space = space ./ (1.0 .- nodes.opened)
        push!(X, sum(nodes.X) / length(nodes.X))
        push!(growth, sum(space) / length(space) - 1.0)
    end
    return (; X, growth)
end

"""
    vent_state(T; thermal...) -> NamedTuple

Body with 20 % of pore water and a pore pressure of 1e8 Pa, ready for steps of the vents alone.

# Arguments
- `T`: Function of the distance `x` from the centre [m] with the start temperature of the rock [K].
- `thermal`: Fields of the thermal section of the configuration.

# Returns
- `NamedTuple`: `state`, `coords`, `ws` and `cfg`.
"""
function vent_state(T; thermal...)
    base = small_body_config(;
        reaction=false, venting=true, k_rock=1.0e-13, phi0=DRAIN_POROSITY
    )
    s = body_state(
        with_fields(base; thermodynamics=with_fields(base.thermodynamics; thermal...))
    )
    (; state, coords, cfg, ws) = s
    Erebus.interpolate_markers_to_grid!(state, coords, cfg)
    core, g = state.markers.core, state.grids
    for m in eachindex(core.tm)
        core.tm[m] < 3 && (core.tkm[m] = T(core.xm[m] - cfg.geometry.xcenter))
    end
    core.phinewm .= core.phim
    state.timestep = 2
    g.pf .= g.pr .= 1.0e8
    fill!(g.qxD, 0.0)
    fill!(g.qyD, 0.0)
    fill!(g.DT, 0.0)
    return s
end

"""
    vent_step!(s, dt) -> Nothing

Let the vents take water from the state `s` for the time `dt` [s], without flow or conduction.
"""
function vent_step!(s, dt)::Nothing
    (; state, coords, cfg, ws) = s
    core, hm = state.markers.core, ws.hydromech
    state.dt = dt
    core.phinewm .= core.phim
    Erebus._set_vent_water!(hm, state, coords, cfg)
    Erebus._update_vent_conductance!(hm.vents, state, coords, cfg)
    Erebus._set_solved_vent_rates!(hm.vents, state, coords, cfg)
    Erebus.vent_and_degas!(
        state, coords, cfg; liquid_m=hm.liquid_m, phi_before_melt=nothing
    )
    return nothing
end

"""
    drained_rock(T0; share=0.02, steps=600) -> NamedTuple

Rock at the surface after the vents took all the liquid water that they can reach.

# Arguments
- `T0`: Start temperature [K].
- `share`: Largest part of a cell volume that a vent takes per step [-].
- `steps`: Number of steps of the vents.

# Returns
- `NamedTuple`: `left`, the pore water at the end over its start value [-], `T` [K] and `phi` [-]
  of the marker that lost most of its water.
"""
function drained_rock(T0; share=0.02, steps=600)
    s = vent_state(x -> T0)
    core, g = s.state.markers.core, s.state.grids
    pores(m) = Erebus.marker_pore_volume(core.n_rock_m[m], core.XWsolidm[m], core.phim[m])
    rock = findall(<(3), core.tm)
    start = pores.(rock)
    # The conductance does not depend on the time step, so 1 step without a loss gives the rate
    vent_step!(s, 1.0e-6)
    dt = share / max(maximum(g.S_vent_grid), 1.0e-30)
    for _ in 1:steps
        vent_step!(s, dt)
    end
    left, k = findmin(pores.(rock) ./ start)
    return (; left, T=core.tkm[rock[k]], phi=core.phim[rock[k]])
end

end # module
