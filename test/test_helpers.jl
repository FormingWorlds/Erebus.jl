using Test
using Erebus
using StaticArrays
using Random
using ExtendableSparse

"""
Assert that `validate_config` rejects an invalid configuration with `ArgumentError`.
"""
macro reject_config(args...)
    if length(args) == 1
        arg = args[1]
        if Meta.isexpr(arg, :(=)) || Meta.isexpr(arg, :kw)
            cfg_expr = :(SimulationConfig(; $(args...)))
        else
            cfg_expr = arg
        end
    else
        cfg_expr = :(SimulationConfig(; $(args...)))
    end
    return quote
        @test_throws ArgumentError validate_config($(esc(cfg_expr)))
    end
end

if !isdefined(@__MODULE__, :G)
    include("../src/constants.jl")
end

"""
    test_grid_coordinates(; Nx=33, Ny=33, xsize=140_000.0, ysize=140_000.0)

Construct fresh grid coordinates for test fixtures.
"""
function test_grid_coordinates(; Nx=33, Ny=33, xsize=140_000.0, ysize=140_000.0)
    return GridCoordinates(Nx, Ny; xsize=xsize, ysize=ysize)
end

"""
    set_round_body!(vents, coords, radius, xcenter, ycenter)

Give the vents a body of rock with the P nodes within `radius` of the centre [m].
"""
function set_round_body!(vents, coords, radius, xcenter, ycenter)
    vents.body .= hypot.(coords.xp' .- xcenter, coords.yp .- ycenter) .<= radius
    vents.rock .= vents.body
    return nothing
end

"""
    vent_rows(tk, coords, rplanet, xcenter, ycenter, P_amb; pf, free=Inf, dt=1.0e10, liquid=1.0, dof=6, kwargs...)

Outflow of the vents for given fields without a flow in the rock, and their terms in the water rows.

# Arguments
- `tk`, `coords`, `xcenter`, `ycenter`, `P_amb`: see `compute_vent_conductance!`
- `rplanet`: radius of the body [m]

# Keywords
- `pf`: fluid pressure [Pa]
- `free`: free water of the cells, per cell volume [-]
- `dt`: time step [s]
- `liquid`: melted fraction of the pore water [-]
- `dof`: number of unknowns per node
- `kwargs`: further keywords of `compute_vent_conductance!`

# Returns
- `NamedTuple`: `S`, the outflow [1/s]; `vents`; `L` and `R`, the matrix and right-hand side with the
  terms of the vents alone; `diag` and `rhs`, these terms at the P nodes
"""
function vent_rows(
    tk,
    coords,
    rplanet,
    xcenter,
    ycenter,
    P_amb;
    pf,
    free=Inf,
    dt=1.0e10,
    liquid=1.0,
    dof=6,
    kwargs...,
)
    vents = Erebus.SurfaceVents(size(pf)...)
    vents.pores .= free
    vents.liquid .= liquid
    set_round_body!(vents, coords, rplanet, xcenter, ycenter)
    compute_vent_conductance!(vents, tk, coords, xcenter, ycenter, P_amb; pf, kwargs...)
    S, n = zero(pf), dof * length(pf)
    for k in eachindex(S)
        vents.state[k], S[k] = Erebus.vent_state(
            vents.conductance[k], pf[k] - vents.pressure[k], vents.pores[k] / dt
        )
    end
    L, R = ExtendableSparseMatrix{Float64,Int64}(n, n), zeros(n)
    Erebus._add_vent_rows!(L, R, vents, nothing, dt, dof)
    flush!(L)
    p_rows = dof:dof:n
    return (; S, vents, L, R, diag=[L[k, k] for k in p_rows], rhs=R[p_rows])
end

"""
    set_vent_rates!(state, coords, cfg; vents=Erebus.SurfaceVents(coords.Ny1, coords.Nx1), core=state.markers.core)

Set `S_vent_grid` to the outflow for the pressures and Darcy fluxes on the grid, with the vents in
the cells of the rock markers of `core`.
"""
function set_vent_rates!(
    state,
    coords,
    cfg;
    vents=Erebus.SurfaceVents(coords.Ny1, coords.Nx1),
    core=state.markers.core,
)
    vents.rock[:], vents.body[:] = Erebus.rock_cells(core, coords)
    Erebus._update_vent_conductance!(vents, state, coords, cfg)
    Erebus._set_solved_vent_rates!(vents, state, coords, cfg)
    return state.grids.S_vent_grid
end

"""
    average_rock_and_air!(state, coords)

Give each face the mean flow resistance of all its markers, rock and air.

The faces at the rim of the body then hardly conduct. This makes a stiff case for the solve with
fractures, which a run does not have, because its rock cells join through rock alone.
"""
function average_rock_and_air!(state, coords)
    (; core), c = state.markers, coords
    vx_nodes = (c.xvx, c.yvx, c.dx, c.dy, c.jmin_vx, c.jmax_vx, c.imin_vx, c.imax_vx)
    vy_nodes = (c.xvy, c.yvy, c.dx, c.dy, c.jmin_vy, c.jmax_vy, c.imin_vy, c.imax_vy)
    for (R, nodes) in ((state.grids.RX, vx_nodes), (state.grids.RY, vy_nodes))
        total, weight = zero(R), zero(R)
        for m in eachindex(core.tm)
            i, j, w = Erebus.fix_weights(core.xm[m], core.ym[m], nodes...)
            r = core.etafluidcur_inv_kphim[m]
            Erebus.interpolate_add_to_grid!(i, j, w, r, total)
            Erebus.interpolate_add_to_grid!(i, j, w, 1.0, weight)
        end
        faces = weight .> 0.0
        R[faces] .= total[faces] ./ weight[faces]
    end
    return nothing
end
