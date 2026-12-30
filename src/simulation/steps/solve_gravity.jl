# Gravitational potential and acceleration solve

"""
    solve_gravity!(state::SimulationState, coords::GridCoordinates, cfg::SimulationConfig; F_grav=nothing, RP=nothing, SP=nothing)::Nothing

Solve gravitational potential and acceleration on staggered grid nodes.

For `:enclosed_mass`, the net body force on the momentum nodes is removed afterwards
(`remove_net_body_acceleration!`), using the grid densities `RHOX` and `RHOY`.

# Mutates:
- `state.grids.FI`
- `state.grids.gx`
- `state.grids.gy`
"""
function solve_gravity!(
    state::SimulationState,
    coords::GridCoordinates,
    cfg::SimulationConfig;
    F_grav=nothing,
    RP=nothing,
    SP=nothing,
)::Nothing
    # Empty marker set contract: return immediately with no mutations
    length(state.markers) == 0 && return nothing

    grids = state.grids
    gx = grids.gx
    gy = grids.gy
    FI = grids.FI
    mode = cfg.geometry.gravity_mode

    if mode === :enclosed_mass
        compute_gravity_enclosed_mass!(
            gx,
            gy;
            xm=state.markers.xm,
            ym=state.markers.ym,
            rhototalm=state.markers.rhototalm,
            tm=state.markers.tm,
            coords=coords,
            gravity_nr_factor=cfg.geometry.gravity_nr_factor,
            rplanet=state.accumulators.rplanet,
            xcenter=state.accumulators.xcenter,
            ycenter=state.accumulators.ycenter,
            FI=FI,
        )
        remove_net_body_acceleration!(
            gx,
            gy,
            FI,
            grids.RHOX,
            grids.RHOY,
            coords;
            xcenter=state.accumulators.xcenter,
            ycenter=state.accumulators.ycenter,
        )
    elseif mode === :poisson2d
        RP_vec, SP_vec = if RP !== nothing && SP !== nothing
            RP, SP
        else
            setup_gravitational_lse(coords)
        end
        F_fact = if F_grav !== nothing
            F_grav
        else
            LP = assemble_gravitational_lse!(
                zeros(coords.Ny1, coords.Nx1), RP_vec; coords=coords
            )
            lu(LP.cscmatrix)
        end
        assemble_gravitational_rhs!(grids.RHO, RP_vec; coords=coords)
        ldiv!(SP_vec, F_fact, RP_vec)
        process_gravitational_solution!(SP_vec, FI, gx, gy; coords=coords)
    else
        throw(
            ArgumentError(
                "Unknown gravity_mode: $(mode). Must be :enclosed_mass or :poisson2d"
            ),
        )
    end

    return nothing
end

"""
Sample the hydrostatic pressure of the current body at each marker.

# Arguments
- `state`: simulation state with marker densities and the current radius.
- `coords`: grid geometry.
- `cfg`: simulation settings, including the surface pressure and shell count.

# Returns
- Vector of rock pressures [Pa], also for a body with two-dimensional gravity.

# Throws
- `DomainError` for invalid radii or surface pressure.
"""
function marker_rock_pressure(
    state::SimulationState, coords::GridCoordinates, cfg::SimulationConfig
)
    core, acc = state.markers.core, state.accumulators
    profile = rock_pressure_profile(
        core.xm,
        core.ym,
        core.rhototalm,
        core.tm,
        coords;
        rplanet=acc.rplanet,
        psurface=cfg.geometry.psurface,
        gravity_nr_factor=cfg.geometry.gravity_nr_factor,
        xcenter=acc.xcenter,
        ycenter=acc.ycenter,
    )
    return [
        rock_pressure_at(profile, hypot(core.xm[m]-acc.xcenter, core.ym[m]-acc.ycenter)) for
        m in eachindex(core.tm)
    ]
end
