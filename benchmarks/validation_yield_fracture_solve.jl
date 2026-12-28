module YieldFractureSolveValidation

# Small problems with known solutions for the joint solve of the flow, the yield viscosity
# and the fracture resistance: a column with 1 fracture face, 1 yielding node with a given
# strain rate, and a 9 x 9 state that the ordinary passes do not close.

using Erebus
using SparseArrays

"""
    threshold_face_problem(r_drain, p_in, T; kappa) -> (prob, flow, r_face)

Column of 2 cells with 1 fracture face. The inlet cell is held at the overpressure
`p_in`, the second cell drains through the resistance `r_drain` (in units of the intact
face), and the face follows the resistance law of the code at the mean overpressure.
No node yields, so the state is the pair of cell overpressures in units of `T`.

# Arguments
- `r_drain`: drain resistance in units of the intact face
- `p_in`: overpressure of the inlet cell [Pa]
- `T`: tensile strength of the face [Pa]
- `kappa`: enhancement of the permeability per relative overpressure

# Returns
- `prob`: problem for `Erebus._joint_newton!`
- `flow`: function that gives the state for a fixed face resistance
- `r_face`: function that gives the face resistance for a state
"""
function threshold_face_problem(r_drain, p_in, T; kappa)
    law = (;
        kphim0=1.0e-20,
        kappa_frac=kappa,
        gamma_frac=1.0,
        k_frac_max=1.0e10,
        rx_floor_prefactor=0.0,
    )
    peff(u) = -0.5 * (u[1] + u[2]) * T
    r_face(u) = Erebus.evaluate_hydrofracture_resistance(1.0, peff(u), T, 0.1; law...)
    slope(u) = Erebus._hydrofracture_dlnr_dPeff(1.0, peff(u), T, 0.1; law...)
    function residual(r, u, s)
        r[1] = u[1] - p_in / T
        r[2] = (u[1] - u[2]) / r_face(u) - u[2] / r_drain
        return all(isfinite, r)
    end
    function jacobian(u, s, active)
        rf = r_face(u)
        # d(ln r)/du of either cell: the mean carries 1/2 and Peff falls with u
        dl = -0.5 * T * slope(u)
        q = (u[1] - u[2]) / rf
        return sparse([1.0 0.0; (1 / rf-q * dl) (-1 / rf - 1 / r_drain-q * dl)])
    end
    prob = (;
        residual,
        excess=(c, u, s) -> c,
        jacobian,
        row_scales=(u, s) -> [p_in / T, 1.0 / r_drain],
        solve=(x, J, b) -> copyto!(x, J \ b),
        refresh=(u, s) -> false,
        s_min=Float64[],
        s_max=Float64[],
    )
    # Pressures for a frozen face resistance r, and the plain pass r -> r_face
    flow(r) = [p_in / T, (p_in / T) * r_drain / (r + r_drain)]
    return prob, flow, r_face
end

"""
    threshold_face_roots(r_drain, h; kappa) -> NTuple{3,Float64}

Face resistances at which the column of [`threshold_face_problem`](@ref) is at rest, in
units of the intact face: the closed face, then the roots of
`a r^2 + b r - r_drain = 0` with `a = 1 + kappa (h - 1)` and
`b = (a + kappa h) r_drain - 1`, the partly open face first.

# Arguments
- `r_drain`: drain resistance in units of the intact face
- `h`: inlet overpressure divided by twice the tensile strength
- `kappa`: enhancement of the permeability per relative overpressure

The conditions and the roots are computed in extended precision, so rounding does not decide
next to a limit.

# Throws
- `ArgumentError`: the column does not have 3 solutions that differ as `Float64`
"""
function threshold_face_roots(r_drain, h; kappa)
    r_drain, h, kappa = big(r_drain), big(h), big(kappa)
    a = 1 + kappa * (h - 1)
    b = (a + kappa * h) * r_drain - 1
    disc = b^2 + 4 * a * r_drain
    # The closed face must stay below its strength; at the strength it is the end of the
    # branch of open faces, which has a root there
    is_closed = h * (1 + 2 * r_drain) < 1 + r_drain
    roots = if a < 0 && b > 0 && disc > 0
        q = -0.5 * (b + sqrt(disc))
        (q / a, -r_drain / q)
    else
        (NaN, NaN)
    end
    # The rounded roots must differ too, or a test would count one solution twice
    all_roots = Float64.((1, roots...))
    is_closed && all_roots[1] > all_roots[2] > all_roots[3] > 0 ||
        throw(ArgumentError("no 3 solutions for r_drain = $r_drain, h = $h"))
    return all_roots
end

"""
    single_node_problem(; gdt, eta0, stress_el, strength, etamin, etamax)

One basic node with a given strain rate. `stress_el` is the stress that the node would
reach without viscous relaxation, `2 eps G dt + s0` [Pa]; the viscosity relaxes it to
`stress_el eta / (G dt + eta)`. The flow has 1 unknown with the known value 1.

# Arguments
- `gdt`: shear modulus times time step [Pa s]
- `eta0`, `etamin`, `etamax`: viscosity without yielding and its limits [Pa s]
- `stress_el`, `strength`: elastic stress and yield stress [Pa]

# Returns
- `(prob, eta, stress)`: problem for `Erebus._joint_newton!`, viscosity [Pa s] as a
  function of `s = ln(eta / eta0)`, and stress [Pa] as a function of the flow and `s`
"""
function single_node_problem(; gdt, eta0, stress_el, strength, etamin, etamax)
    eta(s) = Erebus._joint_viscosity(s, eta0, etamin, etamax)
    stress(u, s) = u * stress_el * eta(s) / (gdt + eta(s))
    lo, hi = Erebus._joint_viscosity_bounds(eta0, etamin, etamax)
    prob = (;
        residual=(r, u, s) -> (r[1]=u[1] - 1.0; true),
        excess=(c, u, s) -> (c[1]=stress(u[1], s[1]) - strength; c),
        jacobian=function (u, s, active)
            isempty(active) && return sparse([1.0;;])
            t = stress(u[1], s[1])
            return sparse([1.0 0.0; t/u[1] t*gdt/(gdt+eta(s[1]))])
        end,
        row_scales=(u, s) -> [1.0],
        solve=(x, J, b) -> copyto!(x, J \ b),
        refresh=(u, s) -> false,
        s_min=[lo],
        s_max=[hi],
    )
    return prob, eta, stress
end

"""
    threshold_column(; darcy_elim, dt, overpressure, source) -> (state, coords, cfg, ws)

9 x 9 state at time step 2 with uniform rock. Cell (7, 7) starts with an overpressure and
gets fluid from a constant source; only the 3 basic nodes next to it are weak.

# Arguments
- `darcy_elim`: 4 unknowns per node instead of 6
- `dt`: time step [s]
- `overpressure`: start value of the fluid overpressure of the cell [Pa]
- `source`: fluid source of the cell [1/s]
- `overrides`: further configuration settings

# Returns
- `(state, coords, cfg, ws)`: arguments of `solve_stokes_darcy!`
"""
function threshold_column(;
    darcy_elim::Bool=true,
    dt::Float64=3.0e8,
    overpressure::Float64=2.5e5,
    source::Float64=7.0e-14,
    overrides=Dict{String,Any}(),
)
    out = mktempdir()
    settings = Dict{String,Any}(
        "grid.Nx" => 9,
        "grid.Ny" => 9,
        "solver.darcy_elimination" => darcy_elim,
        "solver.anderson_depth" => 5,
        "poroelasticity.hydrofracture" => true,
        "poroelasticity.theta_frac" => 1.0,
        "output.output_dir" => out,
        "output.savematstep" => 99999,
    )
    cfg = override_config(
        load_config(joinpath(@__DIR__, "..", "configs", "hydrothermal_benchmark.toml")),
        merge(settings, overrides),
    )
    state, coords, ws, _, _ = init_simulation(cfg; output_path=out)
    Erebus.prepare_step_ambient!(state, coords, cfg, ws)
    core = state.markers.core
    for m in 1:length(state.markers)
        core.tm[m] != 3 && (core.tkm[m] = 350.0)
    end
    Erebus.radiogenic_heating!(state, coords, cfg)
    Erebus.snapshot_radiogenic_step_start!(ws, state, cfg)
    Erebus.interpolate_markers_to_grid!(
        state,
        coords,
        cfg;
        p2m_workspace=ws.p2m,
        thread_buffers=ws.thread_buffers,
        interp_arrays=ws.interp_arrays,
    )
    Erebus.solve_gravity!(state, coords, cfg; F_grav=ws.F_grav, RP=ws.RP, SP=ws.SP)
    Erebus.apply_surface_radiation!(state, coords, cfg)
    Erebus.snapshot_step_start_inventories!(ws, state, cfg)
    Erebus.solve_stokes_darcy!(state, coords, cfg, ws; titer=1, dt_step_initial=state.dt)
    Erebus.update_step_start_pressures!(state)

    state.timestep = 2
    state.dt = dt
    g = state.grids
    for (field, value) in (
        (g.TEN, 1.0e9),
        (g.COH, 1.0e9),
        (g.RX, 6.0e11),
        (g.RY, 6.0e11),
        (g.ETA0, 1.0e20),
        (g.ETA, 1.0e20),
        (g.ETA00, 1.0e20),
        (g.GGG, 6.0e9),
        (g.GGGP, 6.0e9),
        (g.PHI, 1.0e-3),
        (g.PHIX, 1.0e-3),
        (g.PHIY, 1.0e-3),
        (g.SXX0, 0.0),
        (g.SXY0, 0.0),
    )
        fill!(field, value)
    end
    g.TEN[7, 8] = 5.0e4
    g.TEN[7, 7] = 4.5e4
    g.TEN[6, 7] = 9.0e4
    g.pf0 .= g.pr0
    g.pf0[7, 7] += overpressure
    g.pf .= g.pf0
    g.pr .= g.pr0
    g.DQPF[7, 7] = source
    return state, coords, cfg, ws
end

end # module
