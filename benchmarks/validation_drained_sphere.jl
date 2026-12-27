"""
    DrainedSphereValidation

A rigid porous sphere in which every unit of volume frees water at the rate `s`, and whose surface
vents to a fixed pressure.

With the pressure of the vents at the surface the excess pressure of the steady flow is
`eta s (R^2 - r^2) / (6 k)`, and the flux at the surface is `s R / 3`: the vents pass on what the
rock frees. The rock stores a part of the water until the flow is steady, so the share of the freed
water that has left after the time `t` is

`1 - (1 - (90 / pi^4) sum_n n^-4 exp(-n^2 pi^2 tau)) / (15 tau)`, `tau = D t / R^2`.

The flow resistance of the faces and the density of their water come from the markers, as in a
simulation. A second case has no source: water at rest under its own weight leaves no vent.
"""
module DrainedSphereValidation

using Erebus
using Logging

include("validation_spherical_pressure_diffusion.jl")
using .SphericalPressureDiffusionValidation:
    BETA_PHI, BETA_S, K_PERM, MU_F, P_AMB, PHI, R_PLANET, X_CENTRE, Y_CENTRE
const SPD = SphericalPressureDiffusionValidation

const RELEASE = 2.0e-14   # 1/s, freed water per volume of the body and time
const GRAVITY_SLOPE = 6.0e-7  # 1/s^2, gravity over the distance from the centre
const STEP = 0.5          # time step in units of R^2 / D
const STEPS = 10

"""
    exact_share(tau)

Share of the freed water that has left a drained sphere after the time `tau = D t / R^2`.

Early on the sum over the modes needs many terms, so up to `tau = 1e-3` the share follows from the
solution of a half-space with the curvature of the sphere, `4 sqrt(tau / pi) - 3 tau / 2`. It leaves
out only terms of the order `exp(-1 / tau)`.

# Arguments
- `tau`: time in units of `R^2 / D`, positive

# Returns
- `Float64`: share [-]

# Throws
- `DomainError`: if `tau` is not positive and finite
"""
function exact_share(tau::Real)
    isfinite(tau) && tau > 0.0 ||
        throw(DomainError(tau, "the time must be positive and finite"))
    if tau <= 1.0e-3
        # At least the precision of Float64, and the root before the change to Float64
        t = promote(tau, 1.0)[1]
        return Float64(4.0 / sqrt(pi) * sqrt(t) - 1.5 * t)
    end
    decay = sum(exp(-n^2 * pi^2 * tau) / n^4 for n in 1:200)
    return 1.0 - (1.0 - 90.0 / pi^4 * decay) / (15.0 * tau)
end

"""
    exact_excess(r; radius=R_PLANET)

Pressure above the pressure of the vents at the radius `r` in the steady flow.

# Arguments
- `r`: distance from the centre [m], within `[0, radius]`
- `radius`: radius of the sphere [m]

# Returns
- `Float64`: excess pressure [Pa]

# Throws
- `DomainError`: if `r` lies outside of the sphere
"""
function exact_excess(r::Real; radius::Real=R_PLANET)
    0.0 <= r <= radius || throw(DomainError(r, "the radius must be within the sphere"))
    return MU_F * RELEASE * (radius^2 - r^2) / (6.0 * K_PERM)
end

"Copy of the settings `cfg` with other values of the fields `fields`"
function with_fields(cfg::T; fields...) where {T}
    return T(; (n => getfield(cfg, n) for n in fieldnames(T))..., fields...)
end

"""
    sphere_state(N; shift=(0.0, 0.0), phimin=1.0e-4, sunk=0)

State of the sphere with uniform rock on `N` x `N` nodes, with the grid fields of its markers.

# Arguments
- `N`: number of basic nodes in x and y, odd
- `shift`: distance of the centre from the basic node in the middle of the box [cells]
- `phimin`: smallest porosity [-]; `PHI` leaves the vents no other water than the freed one
- `sunk`: depth of the surface below `R_PLANET`, the radius of the run [cells]

# Returns
- `NamedTuple`: `state`, `coords`, `cfg` and `ws` of the simulation, `radius` of its rock [m]
"""
function sphere_state(N::Int; shift=(0.0, 0.0), phimin::Float64=1.0e-4, sunk::Real=0)
    base = SPD.make_config(N; spherical_flow=true)
    h = base.grid.xsize / (N - 1)
    xc, yc = X_CENTRE + shift[1] * h, Y_CENTRE + shift[2] * h
    radius = R_PLANET - sunk * h
    cfg = with_fields(
        base;
        geometry=with_fields(base.geometry; xcenter=xc, ycenter=yc),
        poroelasticity=with_fields(base.poroelasticity; phimin=phimin),
    )
    return mktempdir() do out
        with_logger(NullLogger()) do
            state, coords, ws, tio, _ = Erebus.init_simulation(cfg; output_path=out)
            tio === nothing || close(tio)
            core = state.markers.core
            core.tm[hypot.(core.xm .- xc, core.ym .- yc) .> radius] .= 3
            core.phim[core.tm .< 3] .= PHI
            fill!(core.n_rock_m, 0.0)
            Erebus.fill_rock_amounts!(
                core, coords; spherical_flow=true, xcenter=xc, ycenter=yc
            )
            Erebus.interpolate_markers_to_grid!(state, coords, cfg)
            return (; state, coords, cfg, ws, radius)
        end
    end
end

"""
    sphere_at_rest(N; kwargs...)

Rigid sphere from [`sphere_state`](@ref) with the pressure `P_AMB` in all pores.

# Arguments
- `N`: number of basic nodes in x and y, odd
- `kwargs`: keywords of `sphere_state`

# Returns
- `NamedTuple`: that of `sphere_state` with `r`, the distance of the P nodes from the centre [m],
  and `dt`, the time step [s]
"""
function sphere_at_rest(N::Int; kwargs...)
    s = sphere_state(N; kwargs...)
    (; state, coords) = s
    g, acc = state.grids, state.accumulators
    from_markers = (;
        RX=copy(g.RX), RY=copy(g.RY), RHOFX=copy(g.RHOFX), RHOFY=copy(g.RHOFY)
    )
    SPD.set_fields!(state, coords)
    foreach(name -> getfield(g, name) .= from_markers[name], keys(from_markers))
    acc.P_amb = P_AMB
    foreach(p -> fill!(p, P_AMB), (g.pr, g.pr0, g.pf, g.pf0))
    storage = SPD.storage_coefficient(BETA_PHI, BETA_S)
    dt = STEP * R_PLANET^2 * MU_F * storage / K_PERM
    state.timestep, state.dt = 2, dt
    r = hypot.(coords.xp' .- acc.xcenter, coords.yp .- acc.ycenter)
    return (; s..., r, dt)
end

"""
    drained_sphere(N; kwargs...)

Solve `STEPS` steps of the sphere from [`sphere_state`](@ref).

# Arguments
- `N`: number of basic nodes in x and y, odd
- `kwargs`: keywords of `sphere_state`

# Returns
- `NamedTuple`: `share`, the vented part of the freed water [-], and `shares`, the same after each
  step; `centre`, the excess pressure at the P node closest to the centre over the exact one [-];
  `r` and `excess`, the distance from the centre [m] and the excess pressure [Pa] in the cells of the
  body; `converged`, whether all steps converged with their full length; `radius`, that of the
  rock [m]
"""
function drained_sphere(N::Int; kwargs...)
    (; state, coords, cfg, ws, radius, r, dt) = sphere_at_rest(N; kwargs...)
    g, core, acc = state.grids, state.markers.core, state.accumulators
    # The markers hold the freed water of the step. The solve gets the same volume in the cells of
    # the body, and the share of the rock beyond them does not count
    pores = PHI / (1.0 - PHI) + RELEASE * dt / (1.0 - PHI)
    core.phinewm[core.tm .< 3] .= pores / (1.0 + pores)
    geo = (; spherical_flow=true, acc.xcenter, acc.ycenter)
    volume = zero(g.pf)
    for j in 2:coords.Nx, i in 2:coords.Ny
        volume[i, j] = Erebus._flow_cell_volume(i, j, coords; geo...)
    end
    Erebus.drainable_pore_fraction!(g.DQPF, core; coords, phimin=PHI, geo...)
    _, body = Erebus.rock_cells(core, coords)
    g.DQPF .*= body ./ dt
    vented = freed = 0.0
    shares, converged = Float64[], true
    for _ in 1:STEPS
        res = with_logger(NullLogger()) do
            return Erebus.solve_stokes_darcy!(
                state, coords, cfg, ws; titer=1, dt_step_initial=dt
            )
        end
        converged &= res.plastic_converged && isapprox(state.dt, dt; rtol=1.0e-12)
        vented += sum(g.S_vent_grid .* volume)
        freed += sum(g.DQPF .* volume)
        push!(shares, vented / freed)
        g.pr0 .= g.pr
        g.pf0 .= g.pf
    end
    c = argmin(r)
    centre = (g.pf[c] - P_AMB) / exact_excess(r[c]; radius)
    excess = g.pf[body] .- P_AMB
    return (; share=last(shares), shares, centre, r=r[body], excess, converged, radius)
end

"""
    weight_of_water(r; radius=R_PLANET)

Pressure of water at rest at the radius `r`, above the one of the vents at the surface.

# Arguments
- `r`: distance from the centre [m]
- `radius`: radius of the surface [m]

# Returns
- `Float64`: weight of the water per area [Pa], negative above the surface
"""
function weight_of_water(r::Real; radius::Real=R_PLANET)
    return 0.5 * SPD.RHO_FLUID * GRAVITY_SLOPE * (radius^2 - r^2)
end

"""
    resting_water(N; shift=(0.0, 0.0))

Follow water that is at rest under its own weight for `STEPS` steps, in a sphere without a source.

# Arguments
- `N`: number of basic nodes in x and y, odd
- `shift`: distance of the centre from the basic node in the middle of the box [cells]

# Returns
- `NamedTuple`: `outflow`, the largest volume that left through a vent in a step, over the one of
  its cell [-]; `vents`, the number of cells with vents; `loss`, the pressure that the P node
  closest to the centre lost over the weight of its water [-]; `converged`, whether all steps
  converged with their full length; `surface`, the radius of a circle with the area of the rock
  over `R_PLANET` [-]
"""
function resting_water(N::Int; shift=(0.0, 0.0))
    (; state, coords, cfg, ws, r, dt) = sphere_at_rest(N; shift)
    g, acc = state.grids, state.accumulators
    # The gravity of a uniform body grows with the distance from its centre
    g.gx .= -GRAVITY_SLOPE .* (coords.xvx[1:coords.Nx1]' .- acc.xcenter)
    g.gy .= -GRAVITY_SLOPE .* (coords.yvy[1:coords.Ny1] .- acc.ycenter)
    # The markers fill the circle of the surface up to their own distance
    rock, _ = Erebus.rock_cells(state.markers.core, coords)
    radius = sqrt(sum(rock) * coords.dx * coords.dy / pi)
    rest = P_AMB .+ max.(weight_of_water.(r; radius), 0.0)
    solve() = with_logger(NullLogger()) do
        return Erebus.solve_stokes_darcy!(state, coords, cfg, ws; titer=1, dt_step_initial=dt)
    end
    # The first solve gives the pressure of the rock under its weight
    solve()
    g.pf .= rest
    outflow, converged = 0.0, true
    for _ in 1:STEPS
        g.pr0 .= g.pr
        g.pf0 .= g.pf
        res = solve()
        converged &= res.plastic_converged && isapprox(state.dt, dt; rtol=1.0e-12)
        outflow = max(outflow, dt * maximum(g.S_vent_grid))
    end
    c = argmin(r)
    loss = (rest[c] - g.pf[c]) / weight_of_water(r[c]; radius)
    vents = count(!isnan, ws.hydromech.vents.pressure)
    return (; outflow, vents, loss, converged, surface=radius / R_PLANET)
end

end
