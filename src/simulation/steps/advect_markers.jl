# Marker advection and pressure backtracking step

"""
    accumulate_marker_water_rock_flux!(markers, qxD, qyD, coords, cfg, dt)

Accumulate per-marker cumulative fluid-to-solid mass-flux length `WR_flux_m` [m]
across one time step `dt` [s] when `cfg.output.track_water_rock_ratio = true`:

    dWR_flux = (rho_f * |q_D| / ((1 - phi) * rho_s)) * dt

Only liquid porous rock markers (`1 <= tm <= 2`, `tkm > T_melt`, `0 < phim < 1`,
`has_pore_water(markers)`) accumulate flux, using reference solid rock density
`cfg.materials.rhosolidm[tm]` and liquid pore-fluid density evaluated at `tkm` via
`compute_rhofluid`. Returns immediately when tracking is disabled, `dt <= 0`, or pore
water is inactive.

# Arguments
- `markers::MarkerArrays`: Marker container; mutates `markers.groups.water_rock.WR_flux_m`.
- `qxD::AbstractMatrix{<:Real}`: Staggered x-face Darcy flux array [m s^-1].
- `qyD::AbstractMatrix{<:Real}`: Staggered y-face Darcy flux array [m s^-1].
- `coords::GridCoordinates`: Grid coordinate descriptors.
- `cfg::SimulationConfig`: Active simulation configuration.
- `dt::Real`: Time step duration [s].

# Returns
- `nothing`

# Throws
- `ArgumentError`: If `cfg.output.track_water_rock_ratio = true` and `:water_rock` is
  missing from `markers.groups`.
- `DimensionMismatch`: If `qxD` or `qyD` is smaller than `(coords.Ny, coords.Nx)`, or if
  marker array lengths disagree.
"""
function accumulate_marker_water_rock_flux!(
    markers::MarkerArrays,
    qxD::AbstractMatrix{<:Real},
    qyD::AbstractMatrix{<:Real},
    coords::GridCoordinates,
    cfg::SimulationConfig,
    dt::Real,
)::Nothing
    cfg.output.track_water_rock_ratio || return nothing
    wr_flux = water_rock_flux_length(markers, true)
    dt_f = Float64(dt)
    (
        isfinite(dt_f) &&
        dt_f > 0.0 &&
        has_pore_water(markers) &&
        coords.dx > 0.0 &&
        coords.dy > 0.0
    ) || return nothing

    (
        size(qxD, 1) >= coords.Ny &&
        size(qxD, 2) >= coords.Nx &&
        size(qyD, 1) >= coords.Ny &&
        size(qyD, 2) >= coords.Nx
    ) || throw(
        DimensionMismatch(
            "Darcy flux arrays qxD $(size(qxD)) and qyD $(size(qyD)) must be at least ($(coords.Ny), $(coords.Nx))",
        ),
    )

    xm = markers.core.xm
    assert_marker_arrays_invariants(markers, length(xm))
    ym = markers.core.ym
    tm = markers.core.tm
    tkm = markers.core.tkm
    phim = markers.core.phim
    rhosolidm = cfg.materials.rhosolidm
    rhofluidm = cfg.materials.rhofluidm
    alphafluidm = cfg.materials.alphafluidm
    thermal_buoyancy = cfg.thermodynamics.thermal_buoyancy
    T_melt = effective_fluid_melting_temperature(cfg.thermodynamics)
    nx_cells = max(1, coords.Nx - 1)
    ny_cells = max(1, coords.Ny - 1)
    max_jx = Float64(nx_cells - 1)
    max_iy = Float64(ny_cells - 1)
    inv_dx = inv(coords.dx)
    inv_dy = inv(coords.dy)
    n_mat = length(rhosolidm)
    Xfe_bulk = marker_metal_share(markers)

    @inbounds for m in eachindex(xm)
        tm_m = tm[m]
        # MaterialConfig uses fixed SVector{3}: tm in (1, 2) are rock phases, 3 is sticky air
        (1 <= tm_m <= 2 && tm_m <= n_mat) || continue
        phi_m = phim[m]
        T_m = tkm[m]
        (isfinite(phi_m) && phi_m > 0.0 && phi_m < 1.0 && isfinite(T_m) && T_m > T_melt) ||
            continue
        x_m = xm[m]
        y_m = ym[m]
        (isfinite(x_m) && isfinite(y_m)) || continue
        rho_s = rhosolidm[tm_m]
        rho_s > 0.0 || continue
        if Xfe_bulk !== nothing
            # The water meets the silicate, not the metal
            rho_s *= 1.0 - present_metal_share(Xfe_bulk[m], markers.core.XWsolidm[m])
            rho_s > 0.0 || continue
        end
        rho_f = compute_rhofluid(
            T_m,
            rhofluidm[tm_m],
            alphafluidm[tm_m],
            T_melt;
            thermal_buoyancy=thermal_buoyancy,
        )
        (isfinite(rho_f) && rho_f > 0.0) || continue

        j_c = floor(Int, clamp(x_m * inv_dx, 0.0, max_jx)) + 1
        i_c = floor(Int, clamp(y_m * inv_dy, 0.0, max_iy)) + 1
        q_x, q_y = _cell_center_darcy_flux(qxD, qyD, i_c, j_c)
        q_mag = hypot(q_x, q_y)
        if q_mag > 0.0 && isfinite(q_mag)
            dwr = (rho_f * q_mag / ((1.0 - phi_m) * rho_s)) * dt_f
            isfinite(dwr) && (wr_flux[m] += dwr)
        end
    end
    return nothing
end

"""
    advect_markers!(state::SimulationState, coords::GridCoordinates, cfg::SimulationConfig; XWSSUM=nothing, WTPSUM=nothing)::Nothing

Advect Lagrangian markers with 4th-order Runge-Kutta scheme and backtrace nodal pressures.
Without pore water (`has_pore_water` false, `porosity.model = :henke2012`) the fluid
pressure is backtraced along the solid velocities `vx`, `vy` instead of `vxf`, `vyf`.

# Mutates:
- `state.markers.core.phinewm`
- `state.markers.core.xm`
- `state.markers.core.ym`
- `state.markers.core.sxym`
- `state.markers.core.sxxm`
- `state.markers.groups.water_rock.WR_flux_m` (when `cfg.output.track_water_rock_ratio = true`)
- `state.grids.XWS`
- `state.grids.vxp`
- `state.grids.vyp`
- `state.grids.vxpf`
- `state.grids.vypf`
- `state.grids.wyx`
- `state.grids.pr`
- `state.grids.pr0`
- `state.grids.ps`
- `state.grids.ps0`
- `state.grids.pf`
- `state.grids.pf0`
"""
function advect_markers!(
    state::SimulationState,
    coords::GridCoordinates,
    cfg::SimulationConfig;
    XWSSUM=nothing,
    WTPSUM=nothing,
)::Nothing
    marknum = length(state.markers)
    marknum == 0 && return nothing

    markers = state.markers
    grids = state.grids

    xm = markers.core.xm
    ym = markers.core.ym
    phim = markers.core.phim
    phinewm = markers.core.phinewm
    sxym = markers.core.sxym
    sxxm = markers.core.sxxm
    XWsolidm0 = markers.core.XWsolidm0

    vx = grids.vx
    vy = grids.vy
    vxf = grids.vxf
    vyf = grids.vyf
    vxp = grids.vxp
    vyp = grids.vyp
    vxpf = grids.vxpf
    vypf = grids.vypf
    wyx = grids.wyx
    pr = grids.pr
    pr0 = grids.pr0
    ps = grids.ps
    ps0 = grids.ps0
    pf = grids.pf
    pf0 = grids.pf0
    XWS = grids.XWS

    dt = state.dt

    # 1. Synchronize porosity state
    phinewm .= phim

    # 2. Interpolate melt composition from markers to P nodes
    xws_sum = XWSSUM !== nothing ? XWSSUM : zeros(Float64, coords.Ny1, coords.Nx1)
    wtp_sum = WTPSUM !== nothing ? WTPSUM : zeros(Float64, coords.Ny1, coords.Nx1)
    update_p_nodes_melt_composition!(
        xm, ym, XWsolidm0, XWS, xws_sum, wtp_sum, marknum; coords=coords
    )

    # 3. Compute velocities in P nodes
    compute_velocities!(vx, vy, vxf, vyf, vxp, vyp, vxpf, vypf; coords=coords)

    # 4. Compute rotation rate in basic nodes
    compute_rotation_rate!(vx, vy, wyx; coords=coords)

    # 4b. Accumulate opt-in per-marker water-rock mass-flux length before advection
    accumulate_marker_water_rock_flux!(markers, grids.qxD, grids.qyD, coords, cfg, dt)

    # 5. Move markers with 4th-order Runge-Kutta scheme
    move_markers_rk4!(xm, ym, sxym, sxxm, vx, vy, wyx, marknum, dt; coords=coords)

    # 6. Backtrack nodal total and fluid pressures; without pore water (henke2012) the
    # fluid pressure moves with the rock
    pore_water = has_pore_water(markers)
    vxf_bt = ifelse(pore_water, vxf, vx)
    vyf_bt = ifelse(pore_water, vyf, vy)
    backtrace_pressures_rk4!(
        pr, pr0, ps, ps0, pf, pf0, vx, vy, vxf_bt, vyf_bt, dt; coords=coords
    )

    return nothing
end
