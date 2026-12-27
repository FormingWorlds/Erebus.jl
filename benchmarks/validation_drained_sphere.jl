"""
    DrainedSphereValidation

A rigid porous sphere in which every unit of volume frees water at the rate `s`, and whose surface
vents to a fixed pressure.

With the pressure of the vents at the surface the excess pressure of the steady flow is
`eta s (R^2 - r^2) / (6 k)`, and the flux at the surface is `s R / 3`: the vents pass on what the
rock frees. The rock stores a part of the water until the flow is steady, so the share of the freed
water that has left after the time `t` is

`1 - (1 - (90 / pi^4) sum_n n^-4 exp(-n^2 pi^2 tau)) / (15 tau)`, `tau = D t / R^2`.

The flow resistance of the faces comes from the markers, as in a simulation.
"""
module DrainedSphereValidation

using Erebus
using Logging

include("validation_spherical_pressure_diffusion.jl")
using .SphericalPressureDiffusionValidation:
    BETA_PHI, BETA_S, K_PERM, MU_F, P_AMB, PHI, R_PLANET, X_CENTRE, Y_CENTRE
const SPD = SphericalPressureDiffusionValidation

const RELEASE = 2.0e-14   # 1/s, freed water per volume of the body and time
const STEP = 0.5          # time step in units of R^2 / D
const STEPS = 10

"""
    exact_share(tau)

Share of the freed water that has left a drained sphere after the time `tau = D t / R^2`.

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
    decay = sum(exp(-n^2 * pi^2 * tau) / n^4 for n in 1:200)
    return 1.0 - (1.0 - 90.0 / pi^4 * decay) / (15.0 * tau)
end

"""
    exact_excess(r)

Pressure above the pressure of the vents at the radius `r` in the steady flow.

# Arguments
- `r`: distance from the centre [m], within `[0, R_PLANET]`

# Returns
- `Float64`: excess pressure [Pa]

# Throws
- `DomainError`: if `r` lies outside of the sphere
"""
function exact_excess(r::Real)
    0.0 <= r <= R_PLANET || throw(DomainError(r, "the radius must be within the sphere"))
    return MU_F * RELEASE * (R_PLANET^2 - r^2) / (6.0 * K_PERM)
end

"Copy of the settings `cfg` with other values of the fields `fields`"
function with_fields(cfg::T; fields...) where {T}
    return T(; (n => getfield(cfg, n) for n in fieldnames(T))..., fields...)
end

"""
    sphere_state(N; shift=(0.0, 0.0), phimin=1.0e-4)

State of the sphere with uniform rock on `N` x `N` nodes, with the grid fields of its markers.

# Arguments
- `N`: number of basic nodes in x and y, odd
- `shift`: distance of the centre from the basic node in the middle of the box [cells]
- `phimin`: smallest porosity [-]; `PHI` leaves the vents no other water than the freed one

# Returns
- `NamedTuple`: `state`, `coords`, `cfg` and `ws` of the simulation
"""
function sphere_state(N::Int; shift=(0.0, 0.0), phimin::Float64=1.0e-4)
    base = SPD.make_config(N; spherical_flow=true)
    h = base.grid.xsize / (N - 1)
    xc, yc = X_CENTRE + shift[1] * h, Y_CENTRE + shift[2] * h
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
            core.phim[core.tm .< 3] .= PHI
            fill!(core.n_rock_m, 0.0)
            Erebus.fill_rock_amounts!(
                core, coords; spherical_flow=true, xcenter=xc, ycenter=yc
            )
            Erebus.interpolate_markers_to_grid!(state, coords, cfg)
            return (; state, coords, cfg, ws)
        end
    end
end

"""
    drained_sphere(N; kwargs...)

Solve `STEPS` steps of the sphere from [`sphere_state`](@ref).

# Arguments
- `N`: number of basic nodes in x and y, odd
- `kwargs`: keywords of `sphere_state`

# Returns
- `NamedTuple`: `share`, the vented part of the freed water [-]; `centre`, the excess pressure at
  the P node closest to the centre over the exact one [-]; `converged`, whether all steps converged
  with their full length
"""
function drained_sphere(N::Int; kwargs...)
    (; state, coords, cfg, ws) = sphere_state(N; kwargs...)
    g, core, acc = state.grids, state.markers.core, state.accumulators
    RX, RY = copy(g.RX), copy(g.RY)
    SPD.set_fields!(state, coords)
    g.RX .= RX
    g.RY .= RY
    acc.P_amb = P_AMB
    foreach(p -> fill!(p, P_AMB), (g.pr, g.pr0, g.pf, g.pf0))
    storage = SPD.storage_coefficient(BETA_PHI, BETA_S)
    dt = STEP * R_PLANET^2 * MU_F * storage / K_PERM
    state.timestep, state.dt = 2, dt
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
    r = hypot.(coords.xp' .- acc.xcenter, coords.yp .- acc.ycenter)
    g.DQPF .*= (r .<= R_PLANET) ./ dt
    vented = freed = 0.0
    converged = true
    for _ in 1:STEPS
        res = with_logger(NullLogger()) do
            return Erebus.solve_stokes_darcy!(
                state, coords, cfg, ws; titer=1, dt_step_initial=dt
            )
        end
        converged &= res.plastic_converged && isapprox(state.dt, dt; rtol=1.0e-12)
        vented += sum(g.S_vent_grid .* volume)
        freed += sum(g.DQPF .* volume)
        g.pr0 .= g.pr
        g.pf0 .= g.pf
    end
    c = argmin(r)
    centre = (g.pf[c] - P_AMB) / exact_excess(r[c])
    return (; share=vented / freed, centre, converged)
end

end
