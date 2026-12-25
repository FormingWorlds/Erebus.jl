using Test
using Erebus
using ExtendableSparse
using Logging

isdefined(@__MODULE__, :WaterBudgetValidation) ||
    include(joinpath(@__DIR__, "..", "benchmarks", "validation_water_budget.jl"))

const RIV = WaterBudgetValidation

const RIV_LATENT = 1000.0 * 333.55e3  # J/m^3, heat of fusion per volume of pore ice

# The configuration or section `cfg` with other fields
function riv_with(cfg::T; fields...) where {T}
    names = fieldnames(T)
    old = NamedTuple{names}(getfield.(Ref(cfg), names))
    return T(; merge(old, NamedTuple(fields))...)
end

# State of a body after the setup, with its coordinates and workspaces
function riv_state(cfg::SimulationConfig)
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
Volume sources of the solid row and the fluid row [1/s] from 1 rock marker in 1 reaction step.

The marker starts with the hydrated fraction `X0` and the porosity `phi0` at the temperature `T`.
"""
function riv_sources(X0, phi0, T; dt=1.0e11, coupling=true, limits...)
    co = GridCoordinates(GridConfig(; Nx=5, Ny=5, xsize=1.0e4, ysize=1.0e4))
    grid() = zeros(co.Ny1, co.Nx1)
    solid, water, X, phi = grid(), grid(), [X0], [phi0]
    with_logger(NullLogger()) do
        return Erebus.perform_thermochemical_reaction!(
            solid,
            grid(),
            grid(),
            grid(),
            grid(),
            grid(),
            fill(T, co.Ny1, co.Nx1),
            [1],
            [5.0e3],
            [5.0e3],
            [X0],
            X,
            [phi0],
            phi,
            [0.0],
            1,
            dt,
            2,
            1;
            coords=co,
            DQPF=water,
            DQPFSUM=grid(),
            cfg=ReactionConfig(;
                hydration_mode=9,
                dehydration_mode=9,
                dtreaction_hydration=1.0e11,
                dtreaction_dehydration=1.0e11,
                fluid_overpressure_coupling=coupling,
            ),
            limits...,
        )
    end
    k = argmax(abs.(solid))
    return (; solid=solid[k] * dt, water=water[k] * dt, X=X[1], phi=phi[1])
end

# Volume of rock with its pores per mole of silicate [m^3/mol]
riv_volume(X, phi) = RIV.solid_volume(X) / (1.0 - phi)

@testset "The solid row holds the volume of the minerals" begin
    @testset "$name" for (name, X0, phi0, T) in (
        ("dry rock takes up water", 0.0, 0.2, 400.0),
        ("fully hydrated rock frees water", 1.0, 0.1, 800.0),
        ("half hydrated rock takes up water", 0.5, 0.2, 400.0),
        ("half hydrated rock frees water", 0.5, 0.1, 800.0),
    )
        r = riv_sources(X0, phi0, T)
        V1 = riv_volume(r.X, r.phi)
        @test 0.05 < abs(r.X - X0) < 1.0
        @test isapprox(
            r.solid * V1, RIV.solid_volume(r.X) - RIV.solid_volume(X0); rtol=1.0e-11
        )
        @test isapprox(r.water * V1, (X0 - r.X) * RIV.V_WATER; rtol=1.0e-11)
        # Both rows together hold the change of the rock with its pores
        @test isapprox((r.solid + r.water) * V1, V1 - riv_volume(X0, phi0); rtol=1.0e-10)
        # The solid gives up 93 % of the volume that the freed water takes
        @test isapprox(r.solid / r.water, -0.928; atol=1.0e-3)
        # Without the water in the pressure equation the solid row holds the whole change
        whole = riv_sources(X0, phi0, T; coupling=false)
        @test isapprox(whole.solid, r.solid + r.water; rtol=1.0e-10)
    end

    @testset "the largest porosity cuts the pores and not the solid" begin
        r = riv_sources(1.0, 0.1, 800.0; phimax=0.15)
        @test isapprox(r.phi, 0.15; rtol=1.0e-13)
        @test isapprox(
            r.solid * riv_volume(r.X, r.phi),
            RIV.solid_volume(r.X) - RIV.solid_volume(1.0);
            rtol=1.0e-11,
        )
    end
end

# 1 step of the solve and the marker update, without a move of the markers
function riv_step!(s, dt)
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
        Erebus.solve_thermomechanical_iterations!(
            state, coords, cfg, ws; dt_step_initial=dt
        )
        Erebus.diffuse_and_update_markers!(state, coords, cfg, ws)
        return Erebus.vent_and_degas!(state, coords, cfg; Fm_step_start=ws.Fm_step_start)
    end
    state.timesum += state.dt
    return nothing
end

@testset "The rock moves as much as its markers grow or shrink, $name" for (
    name, X0, phi0, T0, spherical
) in (
    ("hydration, planar flow", 0.0, 0.2, 300.0, false),
    ("dehydration, planar flow", 0.9, 0.05, 760.0, false),
    ("dehydration, spherical flow", 0.9, 0.05, 760.0, true),
)
    s = riv_state(
        RIV.small_body_config(;
            X0=X0,
            phi0=phi0,
            T0=T0,
            spherical=spherical,
            k_rock=1.0e-13,
            beta_solid=0.0,
            beta_fluid=0.0,
        ),
    )
    (; state, coords, cfg) = s
    core, g, geo = state.markers.core, state.grids, cfg.geometry
    volumes() = core.n_rock_m .* riv_volume.(core.XWsolidm, core.phim)
    # Step 1 of a run sets the start composition
    riv_step!(s, 200.0 * RIV.YEAR_S)
    V0, X_start = volumes(), copy(core.XWsolidm)
    riv_step!(s, 200.0 * RIV.YEAR_S)
    grown = zeros(coords.Ny1, coords.Nx1)
    gain = volumes() .- V0
    Erebus._add_rock_volume_to_nodes!(grown, core, m -> gain[m], coords)
    inside = filter(CartesianIndices((3:(coords.Ny - 1), 3:(coords.Nx - 1)))) do k
        r = hypot(coords.xp[k[2]] - geo.xcenter, coords.yp[k[1]] - geo.ycenter)
        return r < geo.rplanet - 1.5 * hypot(coords.dx, coords.dy)
    end
    @test length(inside) >= 4 && maximum(abs, core.XWsolidm .- X_start) > 1.0e-3
    moved = map(inside) do k
        div = Erebus._darcy_divergence(
            g.vx, g.vy, k[1], k[2], coords, spherical, geo.xcenter, geo.ycenter
        )
        V = Erebus._flow_cell_volume(
            k[1],
            k[2],
            coords;
            spherical_flow=spherical,
            xcenter=geo.xcenter,
            ycenter=geo.ycenter,
        )
        return div * V * state.dt
    end
    @test isapprox(moved, grown[inside]; rtol=0.02)
end

@testset "The pore volume that a vent can drain" begin
    # Rock with 1 m^3 of pores
    X, phi = 0.3, 0.2
    n = (1.0 - phi) / (phi * RIV.solid_volume(X))
    drain(f; phimin=1.0e-3) = Erebus.drainable_pore_volume(n, X, phi, phimin, f)
    least(phimin) = phimin / (1.0 - phimin) * (1.0 - phi) / phi
    @testset "liquid fraction $f" for (f, V) in (
        (0.0, 0.0), (0.25, 0.25), (0.5, 0.5), (1.0, 1.0 - least(1.0e-3))
    )
        @test isapprox(drain(f), V; atol=1.0e-13)
        # The larger of the ice and the pores at the smallest porosity stays
        @test isapprox(1.0 - drain(f; phimin=0.1), max(1.0 - f, least(0.1)); rtol=1.0e-12)
    end
    @testset "a liquid fraction of $f is refused" for f in (-1.0e-9, 1.0 + 1.0e-9, NaN)
        @test_throws DomainError drain(f)
        @test isfinite(drain(0.5))
    end
end

@testset "The melted fraction of the pore water of the markers, $name" for (
    name, thermal, melted
) in (
    ("melting range", (;), (0.0, 0.0, 0.25, 0.5, 1.0, 1.0)),
    # Without the heat of fusion the ice melts at 1 temperature
    ("sharp melting", (; ice_latent_heat=false), (0.0, 0.0, 1.0, 1.0, 1.0, 1.0)),
    (
        "brine",
        (; brine_freezing_active=true, w_salt_brine=0.1),
        (0.0, 1.0, 1.0, 1.0, 1.0, 1.0),
    ),
)
    base = RIV.small_body_config()
    s = riv_state(riv_with(base; thermodynamics=riv_with(base.thermodynamics; thermal...)))
    core = s.state.markers.core
    core.tm[1:6] .= 1
    core.tkm[1:6] .= [170.0, 273.0, 273.5, 274.0, 275.0, 300.0]
    liquid = Erebus.pore_liquid_fractions!(Float64[], s.state.markers, s.cfg)
    @test isapprox(liquid[1:6], collect(melted); atol=1.0e-12)
    @test length(liquid) == length(core.tkm) && all(0.0 .<= liquid .<= 1.0)
end

const RIV_VENT = (; reaction=false, venting=true, dt_yr=3000.0, k_rock=1.0e-13)

@testset "A frozen body loses no water, $name" for (name, thermal) in (
    ("melting range", (;)), ("sharp melting", (; ice_latent_heat=false))
)
    function vented(T0)
        base = RIV.small_body_config(; RIV_VENT..., T0=T0)
        cfg = riv_with(base; thermodynamics=riv_with(base.thermodynamics; thermal...))
        rows = RIV.run_water_budget(cfg)
        return rows[end].vented / rows[1].water, rows[end].water / rows[1].water
    end
    out, left = vented(170.0)
    @test iszero(out)
    @test isapprox(left, 1.0; rtol=1.0e-12)
    # The same body above the melting range vents
    @test vented(300.0)[1] > 0.02
end

@testset "The conductance of a vent follows the liquid fraction, $name" for (name, crack) in
                                                                            (
    ("porous rock", (;)),
    (
        "open crack",
        (; hydrofracture=true, mode=:hydrofracture_gated, kappa_frac=1.0e3, gamma_frac=1.0),
    ),
)
    co = GridCoordinates(GridConfig(; Nx=11, Ny=11, xsize=2.0e4, ysize=2.0e4))
    grid(x) = fill(x, co.Ny1, co.Nx1)
    function vent(liquid)
        n = co.Ny1 * co.Nx1 * 6
        L, R, S = ExtendableSparseMatrix{Float64,Int64}(n, n), zeros(n), grid(0.0)
        Erebus.apply_venting_surface_boundary!(
            L,
            R,
            grid(260.0),
            co,
            7.0e3,
            1.0e4,
            1.0e4,
            10.0;
            crack...,
            k_vent=1.0e-14,
            pr=grid(0.0),
            pf=grid(1.0e6),
            TEN=grid(1.0e5),
            PHI=grid(0.2),
            dt=1.0,
            Kcont=1.0,
            S_vent_out=S,
            vent_liquid=liquid,
        )
        return (; S, R, diag=[L[k, k] for k in 6:6:n])
    end
    full, plain, half, none = vent(grid(1.0)),
    vent(nothing), vent(grid(0.5)),
    vent(grid(0.0))
    @test maximum(full.S) > 0.0 && isapprox(full.S, plain.S; rtol=1.0e-14)
    for name in (:S, :R, :diag)
        @test isapprox(getfield(half, name), 0.5 .* getfield(full, name); rtol=1.0e-12)
        @test all(iszero, getfield(none, name))
    end
end

# A body whose vents pull with a strong pressure, for a step of the vents alone
function riv_vent_state(T; thermal...)
    base = RIV.small_body_config(; RIV_VENT..., T0=300.0)
    s = riv_state(riv_with(base; thermodynamics=riv_with(base.thermodynamics; thermal...)))
    (; state, coords, cfg, ws) = s
    Erebus.interpolate_markers_to_grid!(state, coords, cfg)
    core, g = state.markers.core, state.grids
    for m in eachindex(core.tm)
        core.tm[m] < 3 && (core.tkm[m] = T(core.xm[m] - cfg.geometry.xcenter))
    end
    core.phinewm .= core.phim
    state.timestep, state.dt = 2, 1.0e13
    ws.hydromech.pf_presolve .= g.pf .= 1.0e8
    ws.hydromech.pr_presolve .= g.pr .= 1.0e8
    fill!(g.qxD, 0.0)
    fill!(g.qyD, 0.0)
    fill!(g.DT, 0.0)
    return s
end

# The vents take all that they can in 1 step
function riv_vent!(s)
    (; state, coords, cfg, ws) = s
    state.markers.core.phinewm .= state.markers.core.phim
    Erebus._set_vent_water!(ws.hydromech, state, coords, cfg)
    Erebus._set_solved_venting_rate!(state, coords, cfg, ws.hydromech)
    return Erebus.vent_and_degas!(
        state, coords, cfg; liquid_m=ws.hydromech.liquid_m, phi_before_melt=nothing
    )
end

riv_melted(T) = clamp((T - 273.0) / 2.0, 0.0, 1.0)

@testset "Frozen rock beside melted rock keeps its water" begin
    s = riv_vent_state(x -> x < 0.0 ? 170.0 : 300.0)
    core = s.state.markers.core
    volumes() = Erebus.marker_pore_volume.(core.n_rock_m, core.XWsolidm, core.phim)
    V0, T0 = volumes(), copy(core.tkm)
    riv_vent!(s)
    lost = V0 .- volumes()
    frozen = findall((core.tm .< 3) .& (T0 .< 273.0))
    warm = findall((core.tm .< 3) .& (T0 .> 275.0))
    @test maximum(abs, lost[frozen]) < 1.0e-12 * maximum(V0)
    @test sum(lost[warm]) > 0.05 * sum(V0[warm])
    @test isapprox(core.tkm, T0; rtol=1.0e-12)
    # A cell with rock of both sides gives the liquid part of its pore water
    hm = s.ws.hydromech
    mixed = findall((hm.vent_liquid .> 0.05) .& (hm.vent_liquid .< 0.95))
    @test length(mixed) >= 2 && maximum(s.state.grids.S_vent_grid[mixed]) > 0.0
end

@testset "Half melted rock gives its liquid water and keeps the heat balance" begin
    s = riv_vent_state(x -> 274.0)
    core = s.state.markers.core
    rock = findall(<(3), core.tm)
    volume(m) = Erebus.marker_pore_volume(core.n_rock_m[m], core.XWsolidm[m], core.phim[m])
    ice() = sum(m -> (1.0 - riv_melted(core.tkm[m])) * volume(m), rock)
    V0, ice0 = sum(volume, rock), ice()
    @test isapprox(ice0, 0.5 * V0; rtol=1.0e-12)
    steps = map(1:40) do _
        T0, V, frozen = copy(core.tkm), sum(volume, rock), ice()
        riv_vent!(s)
        # The heat that the rock gave up over the heat of fusion is the ice that melted
        cooled = sum(rock) do m
            bulk = core.n_rock_m[m] * riv_volume(core.XWsolidm[m], core.phim[m])
            return core.rhocptotalm[m] * bulk * (T0[m] - core.tkm[m])
        end
        return (; lost=V - sum(volume, rock), melt=frozen - ice(), heat=cooled / RIV_LATENT)
    end
    @test steps[1].lost > 0.05 * V0
    @test all(isapprox(r.melt, r.heat; atol=1.0e-9 * V0) for r in steps)
    # The rock can cool by 1 K at most, down to 273 K, and melts no more ice than this heat can
    @test minimum(core.tkm[rock]) >= 273.0 - 1.0e-9
    most = sum(rock) do m
        return core.rhocptotalm[m] * core.n_rock_m[m] * riv_volume(core.XWsolidm[m], 0.2) /
               RIV_LATENT
    end
    @test 0.0 <= ice0 - ice() <= most
    @test most < 0.12 * ice0
end

@testset "A sharp melting point leaves no heat of fusion to the vents" begin
    s = riv_vent_state(x -> 274.0; ice_latent_heat=false)
    core = s.state.markers.core
    T0, V0 = copy(core.tkm), RIV.M_WATER / RIV.V_WATER * sum(core.phim[core.tm .< 3])
    riv_vent!(s)
    @test isapprox(core.tkm, T0; rtol=1.0e-14)
    @test RIV.M_WATER / RIV.V_WATER * sum(core.phim[core.tm .< 3]) < 0.95 * V0
end

@testset "A body that thaws while it vents keeps the sum of its water" begin
    base = RIV.small_body_config(;
        RIV_VENT..., T0=272.0, heating=true, ratio_al=2.0e-4, n_steps=12
    )
    rows = RIV.run_water_budget(riv_with(base; venting=VentingConfig(; active=true)))
    @test rows[1].T_max < 273.0 && rows[end].T_max > 273.5
    @test maximum(abs, RIV.water_budget_error(rows)) < 1.0e-10
    @test 1.0e-4 < rows[end].vented / rows[1].water < 1.0
end
