using Erebus
using Test

isdefined(@__MODULE__, :WaterBudgetValidation) ||
    include(joinpath(@__DIR__, "..", "benchmarks", "validation_water_budget.jl"))

bd_quiet(f) = Base.CoreLogging.with_logger(f, Base.CoreLogging.NullLogger())

# The configuration or section `old` with other fields
function bd_with(old::T; fields...) where {T}
    names = fieldnames(T)
    return T(; merge(NamedTuple{names}(getfield.(Ref(old), names)), NamedTuple(fields))...)
end

# Small body of the water budget cases with other fields in some sections
function bd_config(; sections=(;), kwargs...)
    cfg = WaterBudgetValidation.small_body_config(; kwargs...)
    new = map(keys(sections), values(sections)) do name, fields
        return name => bd_with(getfield(cfg, name); fields...)
    end
    return bd_with(cfg; new...)
end

const BD_ON = (; body_diagnostics=true, track_hydration_temperature=true, profile_shells=5)

bd_run(cfg, dir; kw...) = bd_quiet(() -> simulation_loop(cfg; output_path=dir, kw...))

# Names of the snapshots of a run
bd_snapshots(cfg) = mktempdir() do dir
    bd_run(cfg, dir)
    return filter(endswith(".jld2"), readdir(dir))
end

# Value of a P node field at the point (x, y)
function bd_at_marker(A, xp, yp, x, y)
    j, i = searchsortedlast(xp, x), searchsortedlast(yp, y)
    u, v = (x - xp[j]) / (xp[j + 1] - xp[j]), (y - yp[i]) / (yp[i + 1] - yp[i])
    left = (1.0 - v) * A[i, j] + v * A[i + 1, j]
    right = (1.0 - v) * A[i, j + 1] + v * A[i + 1, j + 1]
    return (1.0 - u) * left + u * right
end

# State of a body before its first step
function bd_state(cfg)
    return mktempdir() do dir
        state, coords, = bd_quiet(() -> Erebus.init_simulation(cfg; output_path=dir))
        return (; state, coords, cfg)
    end
end

# Fill the rock again, with the share `x` of metal in the dry solid of each marker
function bd_fill_metal!(s, x)
    (; core, groups) = s.state.markers
    groups.metal.Xfe_bulk .= x
    core.n_rock_m .= 0.0
    core.v_metal_m .= 0.0
    (; xcenter, ycenter) = s.state.accumulators
    return Erebus.fill_rock_amounts!(
        core,
        s.coords;
        spherical_flow=s.cfg.geometry.spherical_flow,
        xcenter,
        ycenter,
        Xfe_bulk=groups.metal.Xfe_bulk,
    )
end

# Columns of a table by name
function bd_table(path)
    lines = split.(readlines(path), ",")
    return Dict(
        Symbol(name) => parse.(Float64, getindex.(lines[2:end], k)) for
        (k, name) in enumerate(lines[1])
    )
end

@testset "Metal volume and the first temperature of the rock" begin
    @testset "Metal in rock with dry or water-filled pores" begin
        metal = (; percolation_active=true, Xfe_bulk=0.2)
        for dry in (true, false)
            sections = if dry
                (; coreformation=metal, porosity=(; model=:henke2012, phi_init=0.4))
            else
                (; coreformation=metal)
            end
            cfg = bd_config(; phi0=dry ? 1.0e-4 : 0.4, reaction=false, sections)
            s = bd_state(cfg)
            dry && fill!(s.state.markers.groups.porosity.phi_d, 0.4)
            profile = radial_profile(s.state, s.coords, cfg; n=3)
            @test all(x -> isapprox(x.phi, 0.4; atol=1.0e-9), profile)
            # The dry solid occupies 60 % of the shell. A fifth of it is metal.
            expected = 0.12
            @test isapprox([x.metal for x in profile], fill(expected, 3); atol=1.0e-9)
        end
    end

    @testset "Rock that cools during its first step" begin
        cfg = bd_config(; T0=1400.0, reaction=false, sections=(; output=BD_ON))
        s = bd_state(cfg)
        m = s.state.markers
        rock = m.core.tm .< 3
        @test any(rock) && all(t -> isapprox(t, 1400.0; atol=1.0e-9), m.core.tkm[rock])
        m.core.tkm[rock] .= 900.0
        Erebus.record_hydration_history!(m)
        row = body_diagnostics(s.state, s.coords, cfg)
        @test isapprox(row.T_mean_rock_K, 900.0; atol=1.0e-8)
        @test isapprox(row.T_peak_mean_K, 1400.0; atol=1.0e-8)

        n = Erebus.advance_accretion_boundary!(
            7000.0, 1000.0, m; cfg, coords=s.coords, T_accreted=1100.0
        )
        added = .!rock .& (m.core.tm .< 3)
        @test count(added) == n && n > 0
        m.core.tkm[added] .= 800.0
        Erebus.record_hydration_history!(m)
        h = m.groups.hydration_history
        @test isapprox(h.T_peak_m[added], fill(1100.0, n); atol=1.0e-9)
    end

    @testset "A restart starts the history at each rock temperature" begin
        cfg = bd_config(; sections=(; output=BD_ON))
        core = Erebus.init_marker_arrays(3, cfg, GridCoordinates(cfg.grid)).core
        core.tm .= [1, 2, 3]
        core.tkm .= [1400.0, 850.0, 200.0]
        m = bd_quiet(() -> Erebus.restore_checkpoint_markers(Dict{String,Any}(), core, cfg))
        core.tkm .= 500.0
        Erebus.record_hydration_history!(m)
        h = m.groups.hydration_history
        @test isapprox(h.T_peak_m, [1400.0, 850.0, 0.0]; atol=1.0e-9)
        @test all(iszero, h.X_formed_m)
    end

    @testset "Dry metal mass in the core and in regional mineral sums" begin
        # Two markers of 1 m^3 each. Only the first belongs to the core.
        x, y, tm = [0.0, 0.9], zeros(2), [1, 2]
        fe = [0.5, 0.2]
        geom = (;
            xcenter=0.0,
            ycenter=0.0,
            rplanet=1.0,
            V_marker=1.0,
            w3d_m=ones(2),
            rho_metal=7000.0,
        )
        budget(phi; kw...) = Erebus.compute_core_volatile_budgets(
            x,
            y,
            tm,
            fe,
            fill(100.0, 2),
            nothing,
            nothing,
            nothing,
            2;
            geom...,
            phi_dry=phi,
            kw...,
        )
        modes(phi; kw...) = Erebus.compute_regional_mineral_modes(
            x,
            y,
            tm,
            fill(1200.0, 2),
            fe,
            nothing,
            nothing,
            nothing,
            2;
            geom...,
            phi_dry=phi,
            kw...,
        )
        for (name, measure) in (("Core budget", budget), ("Mineral masses", modes))
            @testset "$name" begin
                dry = measure([0.4, 0.0])
                @test isapprox(dry.M_core_metal, 2100.0; atol=1.0e-9)
                @test isapprox(dry.M_total_metal, 3500.0; atol=1.0e-9)
                wet = measure(nothing)
                @test isapprox(wet.M_total_metal, 4900.0; atol=1.0e-9)
                # An explicit solid share already excludes the pore volume.
                for phi in (nothing, [0.4, 0.0])
                    shared = measure(phi; solid_share_m=[0.6, 1.0])
                    @test isapprox(shared.M_core_metal, 2100.0; atol=1.0e-9)
                    @test isapprox(shared.M_total_metal, 3500.0; atol=1.0e-9)
                end
                @test_throws DimensionMismatch measure(nothing; solid_share_m=[0.6])
                @test_throws DimensionMismatch measure([0.4])
                @test_throws DomainError measure([NaN, 0.0])
                if measure === budget
                    @test isapprox(dry.M_core_H, 0.21; atol=1.0e-12)
                    @test isapprox(dry.V_core_total, 1.0; atol=1.0e-12)
                end
            end
        end
    end
end

@testset "Boiling temperature of water" begin
    # Check values of the IAPWS-IF97 release for the saturation temperature
    for (P, T) in ((0.1e6, 372.755919), (1.0e6, 453.035632), (10.0e6, 584.149488))
        @test isapprox(water_boiling_temperature(P), T; atol=1.0e-6)
    end
    @test isapprox(water_boiling_temperature(-5.0), 273.15; atol=0.01)
    @test isapprox(water_boiling_temperature(22.064e6), 647.096; atol=1.0e-3)
    @test isapprox(water_boiling_temperature(1.0e9), 647.096; atol=1.0e-3)
    @test issorted(water_boiling_temperature.(range(1.0e3, 2.2e7; length=200)))
    @test_throws DomainError water_boiling_temperature(NaN)
end

@testset "Heat and water flow through a sphere, $name" for (name, spherical) in (
    ("sphere", true), ("disc", false)
)
    s = bd_state(bd_config(; Nx=81, spherical=spherical))
    g, co = s.state.grids, s.coords
    c = 1.0e4
    k, B = 3.0, 2.0e5
    # Steady conduction around a source: B/r in a sphere, -B log(r) in a disc
    T(r) = spherical ? 300.0 + B / r : 300.0 - B * log(r / 7.0e3) / 7.0e3
    exact = spherical ? 4.0 * pi * k * B : 2.0 * pi * k * B / 7.0e3
    g.tk2 .= [T(max(hypot(x - c, y - c), 100.0)) for y in co.yp, x in co.xp]
    g.KX .= k
    g.KY .= k
    g.qxD .= 0.0
    g.qyD .= 0.0
    flow(r) = sphere_heat_flow(g, co, s.cfg, r, c, c)
    @testset "conduction at r = $r" for r in (7.0e3, 3.5e3)
        @test isapprox(flow(r).cond, exact; rtol=0.01)
        @test isapprox(flow(r).flow, 0.0; atol=1.0e-9 * exact)
    end

    # Water that leaves the body at 1 temperature carries no heat against that temperature
    q(r) = 1.0e-9 * (7.0e3 / r)^(spherical ? 2 : 1)
    rq(x, y) = max(hypot(x - c, y - c), 100.0)
    g.qxD .= [q(rq(x, y)) * (x - c) / rq(x, y) for y in co.yvx, x in co.xvx]
    g.qyD .= [q(rq(x, y)) * (y - c) / rq(x, y) for y in co.yvy, x in co.xvy]
    g.tk2 .= 350.0
    area = spherical ? 4.0 * pi * 7.0e3^2 : 2.0 * pi * 7.0e3
    kg_s = 1.0e-9 * area * s.cfg.materials.rhofluidm[1]
    heat = kg_s / s.cfg.materials.rhofluidm[1] * Erebus.fluid_heat_capacity(s.cfg)(350.0)
    @test isapprox(flow(7.0e3).water, kg_s; rtol=0.01)
    @test isapprox(flow(3.5e3).water, kg_s; rtol=0.01)
    @test isapprox(flow(7.0e3).flow, 0.0; atol=1.0e-6 * heat)
    @test isapprox(flow(7.0e3).cond, 0.0; atol=1.0e-9 * exact)

    # A uniform flow along a temperature gradient of 1 K per radius, integrated over the angle
    g.qxD .= 0.0
    g.qyD .= 1.0e-9
    g.tk2 .= [350.0 + (y - c) / 7.0e3 for y in co.yp, x in co.xp]
    ring = spherical ? 2.0 * 7.0e3 : 1.0
    up = 1.0e-9 * pi * 7.0e3 * ring * Erebus.fluid_heat_capacity(s.cfg)(350.0)
    @test isapprox(flow(7.0e3).flow, up; rtol=0.03)
    @test isapprox(flow(7.0e3).water, 0.0; atol=0.01 * kg_s)
    @test_throws DomainError flow(0.0)
    inside = [hypot(x - c, y - c) <= 7.0e3 for y in co.yp, x in co.xp]
    volume = spherical ? 4.0 / 3.0 * pi * 7.0e3^3 : pi * 7.0e3^2
    @test isapprox(
        Erebus._grid_volume_sum(2.0 .* inside, co, s.cfg, c, c), 2.0 * volume; rtol=0.01
    )
end

@testset "Sphere around 1 node, 4 faces with values of their own" begin
    # The mantle fluid is lighter than the pore water of the markers, which has 1000 kg/m^3
    fluid = (; rhofluidm=typeof(MaterialConfig().rhofluidm)(900.0, 900.0, 1.0))
    s = bd_state(bd_config(; Nx=21, sections=(; materials=fluid)))
    g, co = s.state.grids, s.coords
    i, j, h = 9, 12, co.dx
    foreach(A -> fill!(A, 1.0e9), (g.KX, g.KY, g.qxD, g.qyD))
    g.tk2 .= 1.0e9
    g.tk2[i, j] = 400.0
    g.tk2[i, j + 1], g.tk2[i, j - 1] = 390.0, 380.0
    g.tk2[i + 1, j], g.tk2[i - 1, j] = 370.0, 360.0
    g.KX[i, j], g.KX[i, j - 1] = 1.0, 2.0
    g.KY[i, j], g.KY[i - 1, j] = 4.0, 8.0
    # The fluxes point along x and y, so the west and the north one flow inward
    g.qxD[i, j], g.qxD[i, j - 1] = 1.0e-9, 2.0e-9
    g.qyD[i, j], g.qyD[i - 1, j] = 5.0e-9, 3.0e-9
    ring = 2.0 * (0.5 * h) * h
    out = sphere_heat_flow(g, co, s.cfg, 0.6 * h, co.xp[j], co.yp[i])
    @test isapprox(out.cond, ring / h * (10.0 + 40.0 + 120.0 + 320.0); rtol=1.0e-9)
    @test isapprox(out.water, ring * 1.0e-9 * 1000.0; rtol=1.0e-6)
    rhocp = Erebus.fluid_heat_capacity(s.cfg)
    faces = ((1.0, 395.0), (-2.0, 390.0), (5.0, 385.0), (-3.0, 380.0))
    heat = sum(((q, T),) -> q * rhocp(T) * (T - 387.5), faces)
    @test isapprox(out.flow, ring * 1.0e-9 * heat; rtol=1.0e-6)
    # A sphere that cuts the walls loses as much of a uniform flow as it gains
    g.qxD .= 1.0e-9
    g.qyD .= 1.0e-9
    through = 1.0e-9 * 1000.0 * pi * 1.0e4^2
    all_walls = sphere_heat_flow(g, co, s.cfg, 1.0e4, 1.0e4, 1.0e4).water
    @test isapprox(all_walls, 0.0; atol=1.0e-9 * through)
    # Outward flow only through the west and the east wall
    g.qxD[:, 2:(end - 2)] .= 0.0
    g.qyD .= 0.0
    g.qxD[:, 1] .= -1.0e-9
    both = sphere_heat_flow(g, co, s.cfg, 1.0e4, 1.0e4, 1.0e4).water
    @test both > 1.0e-3 * through
end

@testset "The water flow has the geometry of the water masses" begin
    # Spherical heat with planar flow: the masses are per metre, so the water flow is too
    s = bd_state(bd_config(; Nx=81, sections=(; geometry=(; spherical_flow=false))))
    g, co = s.state.grids, s.coords
    c, r = 1.0e4, 7.0e3
    rho = s.cfg.materials.rhofluidm[1]
    dist(x, y) = max(hypot(x - c, y - c), 100.0)
    g.qxD .= [1.0e-9 * (x - c) / dist(x, y) for y in co.yvx, x in co.xvx]
    g.qyD .= [1.0e-9 * (y - c) / dist(x, y) for y in co.yvy, x in co.xvy]
    water = sphere_heat_flow(g, co, s.cfg, r, c, c).water
    @test isapprox(water, 2.0 * pi * r * 1.0e-9 * rho; rtol=0.01)
    pore = body_diagnostics(s.state, co, s.cfg).M_pore_water_kg
    @test isapprox(pore, 0.2 * pi * r^2 * rho; rtol=0.02)
end

@testset "Hydration history of the markers" begin
    cfg = bd_config(; sections=(; output=(; track_hydration_temperature=true)))
    m = Erebus.init_marker_arrays(3, cfg, GridCoordinates(cfg.grid))
    core, h = m.core, m.groups.hydration_history
    core.tm .= [1, 2, 3]
    for (T, X) in ((300.0, 0.2), (400.0, 0.5), (700.0, 0.1), (350.0, 0.1))
        core.tkm .= T
        core.XWsolidm0 .= core.XWsolidm
        core.XWsolidm .= X
        T == 300.0 && (core.XWsolidm0 .= 0.0)
        @test Erebus.record_hydration_history!(m) === nothing
    end
    # 0.2 at 300 K and 0.3 at 400 K; the loss at 700 K does not count
    for k in 1:2
        @test isapprox(h.T_peak_m[k], 700.0; rtol=1.0e-12)
        @test isapprox(h.X_formed_m[k], 0.5; rtol=1.0e-12)
        @test isapprox(h.XT_formed_m[k] / h.X_formed_m[k], 360.0; rtol=1.0e-12)
        @test isapprox(h.X_formed_cold_m[k], 0.2; rtol=1.0e-12)
    end
    @test all(v -> iszero(v[3]), values(h))
    # Water that forms below 323.15 K counts as cold. The means weigh the moles of rock
    core.XWsolidm0 .= 0.0
    foreach(v -> fill!(v, 0.0), values(h))
    core.XWsolidm .= 0.5
    core.tkm .= [323.1, 323.2, 900.0]
    core.n_rock_m .= [3.0, 1.0, 50.0]
    Erebus.record_hydration_history!(m)
    @test isapprox(h.X_formed_cold_m, [0.5, 0.0, 0.0]; atol=1.0e-12)
    means = Erebus._marker_means(m)
    @test isapprox(means.formed_cold, 0.75; rtol=1.0e-12)
    @test isapprox(means.T_formed_mean_K, 323.125; rtol=1.0e-12)
    @test isapprox(means.T_peak_mean_K, 323.125; rtol=1.0e-12)
    # Metal binds no water, so it has no part in the water that formed
    core.v_metal_m .= [1.0, 7.0, 0.0] .* Erebus.VDˢ
    beside = Erebus._marker_means(m)
    @test isapprox(beside.formed_cold, 0.75; rtol=1.0e-12)
    @test isapprox(beside.T_formed_mean_K, 323.125; rtol=1.0e-12)
    @test isapprox(beside.T_peak_mean_K, (4.0 * 323.1 + 8.0 * 323.2) / 12.0; rtol=1.0e-12)
    without = Erebus.init_marker_arrays(3, bd_config(), GridCoordinates(cfg.grid))
    @test Erebus.record_hydration_history!(without) === nothing
    @test !haskey(without.groups, :hydration_history)
end

@testset "The hydration history follows the markers" begin
    cfg = bd_config(; sections=(; output=(; track_hydration_temperature=true)))
    co = GridCoordinates(cfg.grid)
    m = Erebus.init_marker_arrays(20, cfg, co)
    m.core.xm .= range(4.0e3, 1.6e4; length=20)
    m.core.ym .= m.core.xm
    m.core.tm .= 1
    history = m.groups.hydration_history
    for (k, v) in enumerate(values(history))
        v .= k .* range(301.0, 320.0; length=20)
    end
    mdis, mnum = Erebus.setup_marker_geometry_helpers(co)
    n = Erebus.replenish_markers!(m, mdis, mnum; coords=co, cfg=cfg)
    @test n > 20 && all(v -> length(v) == n, values(history))
    for (k, v) in enumerate(values(history))
        @test all(t -> 301.0 - 1.0e-9 <= t / k <= 320.0 + 1.0e-9, v)
    end
    before = map(copy, values(history))

    wide = GridCoordinates(15, 15; xsize=2.8e4, ysize=2.8e4)
    n_wide = Erebus.telescope_marker_arrays!(m; old_coords=co, new_coords=wide, cfg=cfg)
    @test n_wide > n && all(v -> length(v) == n_wide, values(history))
    @test all(v -> all(iszero, @view v[(n + 1):n_wide]), values(history))
    @test all(((v, old),) -> isequal(v[1:n], old), zip(values(history), before))
    m.core.tkm[1] = 1100.0
    Erebus._reset_accreted_transport_history!(m, 1)
    @test isapprox(history.T_peak_m[1], 1100.0; atol=1.0e-9)
    @test all(v -> iszero(v[1]) && !iszero(v[2]), Base.tail(values(history)))
end

@testset "New markers in empty cells keep the mass of each element" begin
    s = bd_state(bd_config(; Nx=21, reaction=false, sections=(; volatiles=(; active=true))))
    (; core, groups) = m = s.state.markers
    c, h = s.state.accumulators.xcenter, s.coords.dx
    groups.volatiles.XCm .= 1000.0 .+ core.xm
    groups.volatiles.XNm .= 100.0
    # The markers of 1 cell move into the next one
    moved = findall(
        m -> c <= core.xm[m] < c + h && c <= core.ym[m] < c + h, eachindex(core.xm)
    )
    core.xm[moved] .+= h
    row() = body_diagnostics(s.state, s.coords, s.cfg)
    before, n = row(), length(core.tm)
    mdis, mnum = Erebus.setup_marker_geometry_helpers(s.coords)
    n_new = Erebus.replenish_markers!(m, mdis, mnum; coords=s.coords, cfg=s.cfg)
    @test n_new > n
    after = row()
    @test isapprox(after.M_rock_kg, before.M_rock_kg; rtol=1.0e-12)
    @test isapprox(after.N_rock_kg, before.N_rock_kg; rtol=1.0e-12)
    @test isapprox(after.C_rock_kg, before.C_rock_kg; rtol=1.0e-12)
end

@testset "Times of the snapshots" begin
    out(; start_time=0.0, kw...) = bd_config(;
        n_steps=100,
        sections=(; time=(; start_time), output=(; savematstep=50, mode=:snapshots, kw...)),
    )
    year = out().time.yearlength
    saved(cfg, dt) = [
        k for k in 1:100 if Erebus._will_save_snapshot_this_step(
            k,
            cfg;
            t_start=(cfg.time.start_time + (k - 1) * dt) * year,
            t_end=(cfg.time.start_time + k * dt) * year,
        )
    ]
    periodic = saved(out(), 10.0)
    @test periodic == [50, 100]
    # 1 snapshot at the first state at or after each time, and the last state
    listed = saved(out(; snapshot_times=[70.0, 205.0, 208.0]), 10.0)
    @test listed == [7, 21, 50, 100]
    # A time that is a sum of rounded steps is not missed and not taken twice; the sum of
    # 83 steps falls short of 8.3 years by its rounding error
    steps = cumsum(fill(0.1 * year, 100))
    cfg = out(; snapshot_times=[0.7, 6.3, 8.3], savematstep=1000)
    hits = [
        k for k in 1:100 if Erebus._will_save_snapshot_this_step(
            k, cfg; t_start=k == 1 ? 0.0 : steps[k - 1], t_end=steps[k]
        )
    ]
    @test steps[83] < 8.3 * year
    @test hits == [7, 63, 83, 100]
    early = bd_with(cfg; time=bd_with(cfg.time; endtime=5.0))
    @test Erebus._will_save_snapshot_this_step(9, early; t_start=4.9year, t_end=5.1year)
    @test !Erebus._will_save_snapshot_this_step(9, early; t_start=4.8year, t_end=4.9year)
    @test !Erebus._will_save_snapshot_this_step(7, cfg)
    # Times before the start add no snapshot, so they do not add the last state either
    past(times) = out(; start_time=300.0, savematstep=30, snapshot_times=times)
    at_start = saved(past([70.0, 300.0]), 10.0)
    after_start = saved(past([70.0, 305.0]), 10.0)
    @test at_start == [30, 60, 90]
    @test after_start == [1, 30, 60, 90, 100]

    # The run saves the first state after each time, also when only the tables are wanted
    listed = bd_config(;
        n_steps=6,
        reaction=false,
        sections=(; output=(; savematstep=100, snapshot_times=[0.5015e6, 0.504e6])),
    )
    @test bd_snapshots(listed) == ["output_0000$k.jld2" for k in (0, 2, 4, 6)]
    # The step starts just before the time, and (t + dt) - dt rounds to a later start
    t0 = prevfloat(2.5e6 * year * (1.0 - 1.0e-12))
    dt0 = first(d for d in (3.0:0.01:9.0) .* 1.0e6 .* year if (t0 + d) - d > t0)
    mktempdir() do dir
        cfg = bd_config(;
            n_steps=100,
            sections=(; output=(; savematstep=1000, snapshot_times=[2.5e6], mode=:both)),
        )
        state, co, ws, io, _ = bd_quiet(() -> Erebus.init_simulation(cfg; output_path=dir))
        close(io)
        state.timestep, state.dt, state.timesum = 7, dt0, t0 + dt0
        bd_quiet() do
            Erebus.advance_step_diagnostics!(
                state, co, cfg, ws; output_path=dir, t_start=t0
            )
        end
        @test isfile(joinpath(dir, "output_00007.jld2"))
    end

    # The same rounding in the steps of a run: the first step passes the time. Beyond 2^46 s
    # the numbers have half the resolution, so the sum rounds
    start_yr = 2.0^46 / year - 500.0
    start = start_yr * year
    dt_yr = first(
        d for d in 1000.0 .+ 1.0e-4 .* (1:500) if (start + d * year) - d * year > start
    )
    late = (start + dt_yr * year) - dt_yr * year
    first_time = start_yr / (1.0 - 1.0e-12)
    time = first(
        t for t in first_time .+ eps(first_time) .* (-20:20) if
        start < t * year * (1.0 - 1.0e-12) <= late
    )
    cfg = bd_config(;
        dt_yr,
        n_steps=2,
        reaction=false,
        sections=(;
            time=(; start_time=start_yr), output=(; savematstep=1000, snapshot_times=[time])
        ),
    )
    @test bd_snapshots(cfg) == ["output_0000$k.jld2" for k in 0:2]

    @test_throws DomainError validate_config(out(; snapshot_times=[0.0]))
    @test_throws DomainError validate_config(out(; snapshot_times=[1.0, Inf]))
    @test_throws ArgumentError validate_config(out(; snapshot_times=[1.0], mode=:telemetry))
    @test_throws ArgumentError validate_config(out(; profile_shells=0))
    mktempdir() do dir
        path = joinpath(dir, "c.toml")
        times = OutputConfig(; snapshot_times=[0.7, 6.3])
        save_config(path, SimulationConfig(; output=times))
        @test load_config(path).output.snapshot_times ≈ [0.7, 6.3] rtol = 1.0e-15
        write(path, "[output]\nsnapshot_times = [1000, 2.5e6]\n")
        @test load_config(path).output.snapshot_times ≈ [1.0e3, 2.5e6] rtol = 1.0e-15
    end
end

@testset "Tables of a run that hydrates" begin
    body = (; X0=0.0, phi0=0.2, T0=300.0, n_steps=3, heating=true)
    on = bd_config(; body..., sections=(; output=BD_ON))
    mktempdir() do dir
        write(joinpath(dir, "body.csv"), "of an earlier run\n")
        a = bd_run(on, dir)
        b = mktempdir(d -> bd_run(bd_config(; body...), d))
        # The tables read the run and do not change it
        @test isequal(a.markers.core.tkm, b.markers.core.tkm)
        @test isequal(a.markers.core.XWsolidm, b.markers.core.XWsolidm)
        @test isequal(a.grids.qxD, b.grids.qxD)

        t = bd_table(joinpath(dir, "body.csv"))
        p = bd_table(joinpath(dir, "profile.csv"))
        core = a.markers.core
        water = Erebus.rock_water_mass(core, core.XWsolidm, core.phim)
        @test t[:step] ≈ 1:3 && length(p[:step]) == 3 * 5
        @test t[:M_bound_water_kg][3] + t[:M_pore_water_kg][3] ≈ water rtol = 1.0e-7
        @test all(<(0.0), diff(t[:M_pore_water_kg])) &&
            all(>(0.0), diff(t[:M_bound_water_kg]))
        # All water is liquid at 300 K
        @test t[:M_liquid_water_kg] ≈ t[:M_pore_water_kg] rtol = 1.0e-7
        # The last row is the state at the end of the run
        co = GridCoordinates(on.grid)
        for (column, value) in pairs(body_diagnostics(a, co, on))
            @test isapprox(t[column][3], value; rtol=1.0e-11, nans=true)
        end
        # At 300 K water boils below 3537 Pa, the saturation pressure of IAPWS-IF97
        rock = core.tm .< 3
        wet = Erebus.marker_pore_volume.(core.n_rock_m, core.XWsolidm, core.phim) .* 1000.0
        P = [
            bd_at_marker(a.grids.pf, co.xp, co.yp, x, y) for (x, y) in zip(core.xm, core.ym)
        ]
        boils = [T > water_boiling_temperature(p) for (T, p) in zip(core.tkm, P)]
        @test isapprox(
            t[:M_boiling_water_kg][3], sum(wet[rock .& boils]); rtol=1.0e-7, atol=1.0
        )
        @test all(<(1.0e-9), abs.(t[:water_budget_error]))
        volume = 4.0 / 3.0 * pi * 7.0e3^3
        th = on.thermodynamics
        rate = th.f_al * th.ratio_al * th.E_al * log(2.0) / th.t_half_al
        decay = 0.8 * volume * rate * on.materials.rhosolidm[1]
        age = 0.5^(0.5e6 * on.time.yearlength / th.t_half_al)
        # The 11 x 11 grid spreads the heat of the rim outward, where a ring is longer
        @test t[:decay_heat_W][1] ≈ decay * age rtol = 0.15
        # The rock takes up water from its start at 0, so all bound water formed in the run
        X = t[:M_bound_water_kg][3] / Erebus.MH₂O / (t[:M_rock_kg][3] / Erebus.MD)
        h = a.markers.groups.hydration_history
        @test sum(core.n_rock_m[rock] .* h.X_formed_m[rock]) / sum(core.n_rock_m[rock]) ≈ X rtol =
            1.0e-6
        # The rock stays below 323 K, so all its water formed cold
        @test all(T -> 299.0 < T < 304.0, t[:T_formed_mean_K])
        @test all(isapprox.(t[:formed_cold], 1.0; rtol=1.0e-7))
        # The highest temperature of a marker includes that of the last step
        @test all(h.T_peak_m[rock] .>= core.tkm[rock])
        @test all(t[:T_peak_mean_K] .>= t[:T_mean_rock_K] .* (1.0 - 1.0e-11))
        # The heat of the last step is that of the water that it bound
        bound = diff(t[:M_bound_water_kg])[2] / Erebus.MH₂O
        seconds = t[:dt_yr][3] * on.time.yearlength
        @test t[:reaction_heat_W][3] * seconds ≈ bound * Erebus.ΔHWD rtol = 0.1
        # The last shell of the profile ends at the surface, and the shells hold the mean
        last_rows = 11:15
        @test p[:r_m][last_rows] ≈ (1:5) .* 1.4e3 rtol = 1.0e-7
        @test minimum(p[:X_bound][last_rows]) <= X <= maximum(p[:X_bound][last_rows])
        @test maximum(p[:T_max_K][last_rows]) ≈ t[:T_max_rock_K][3] rtol = 1.0e-7

        # A restart keeps the history of the markers and adds rows to the tables
        half = joinpath(dir, "output_00002.jld2")
        c = bd_run(on, dir; restart_from=half)
        @test isequal(c.markers.groups.hydration_history.XT_formed_m, h.XT_formed_m)
        @test bd_table(joinpath(dir, "body.csv"))[:step] ≈ [1, 2, 3, 3]
    end
end

@testset "Hydration history from a checkpoint" begin
    cfg = bd_config(; sections=(; output=(; track_hydration_temperature=true)))
    names = string.(fieldnames(HydrationHistoryGroup))
    data = Dict{String,Any}(n => [k, k + 0.5] for (k, n) in enumerate(names))
    data["T_peak_m"] = [1400.0, 850.0]
    core = Erebus.init_marker_arrays(2, cfg, GridCoordinates(cfg.grid)).core
    core.tm .= 1
    core.tkm .= 500.0
    restored(d, c=cfg) = bd_quiet(() -> Erebus.restore_checkpoint_markers(d, core, c))
    m = restored(data)
    history = m.groups.hydration_history
    for n in names
        @test isapprox(getproperty(history, Symbol(n)), data[n]; rtol=1.0e-15)
    end
    Erebus.record_hydration_history!(m)
    @test isapprox(history.T_peak_m, [1400.0, 850.0]; atol=1.0e-12)
    @test !haskey(restored(data, bd_config()).groups, :hydration_history)
    # A file with only a part of the arrays is damaged
    @test_throws CheckpointError restored(delete!(copy(data), "XT_formed_m"))
    @test_throws CheckpointError restored(delete!(copy(data), "X_formed_m"))
    for bad in ([-1.0, 1.0], [1.0], [NaN, 1.0], "text")
        @test_throws CheckpointError restored(merge(data, Dict("XT_formed_m" => bad)))
    end
    off = bd_config()
    @test Erebus.compare_restart_configs(off, cfg) == ["output.track_hydration_temperature"]
end

@testset "Pore water above its boiling temperature" begin
    s = bd_state(bd_config(; T0=500.0, reaction=false))
    co, g = s.coords, s.state.grids
    # 500 K is the boiling temperature at 2.64 MPa: the outer half boils at 1 MPa
    r = [hypot(x - 1.0e4, y - 1.0e4) for y in co.yp, x in co.xp]
    g.pf .= ifelse.(r .< 3.5e3, 5.0e6, 1.0e6)
    row = body_diagnostics(s.state, co, s.cfg)
    @test 0.80 < row.M_boiling_water_kg / row.M_pore_water_kg < 0.95
    p = radial_profile(s.state, co, s.cfg; n=7)
    @test isapprox(p[1].boiling, 0.0; atol=1.0e-12) &&
        isapprox(p[7].boiling, 1.0; rtol=1.0e-12)
    @test all(x -> isapprox(x.liquid, 1.0; rtol=1.0e-12), p)
    @test isnan(row.T_formed_mean_K) && isnan(row.H_rock_kg) && isnan(row.H_core_kg)
    @test isnan(p[1].metal) && isnan(row.H_vented_kg)
    # Ice that melts: 1/4 of the pore water is liquid at 273.5 K, and only this part can boil
    s.state.markers.core.tkm .= 273.5
    g.pf .= 10.0
    mush = body_diagnostics(s.state, co, s.cfg)
    @test isapprox(mush.M_liquid_water_kg, 0.25 * mush.M_pore_water_kg; rtol=1.0e-9)
    @test isapprox(mush.M_boiling_water_kg, mush.M_liquid_water_kg; rtol=1.0e-9)
    # Without the heat of melting the pores hold liquid water from the melting temperature on
    sharp = bd_with(
        s.cfg; thermodynamics=bd_with(s.cfg.thermodynamics; ice_latent_heat=false)
    )
    liquid = body_diagnostics(s.state, co, sharp)
    @test isapprox(liquid.M_liquid_water_kg, liquid.M_pore_water_kg; rtol=1.0e-9)
    s.state.markers.core.tkm .= 200.0
    frozen = body_diagnostics(s.state, co, s.cfg)
    @test iszero(frozen.M_liquid_water_kg) && iszero(frozen.M_boiling_water_kg)
    @test isapprox(frozen.M_pore_water_kg, row.M_pore_water_kg; rtol=1.0e-12)
    @test_throws ArgumentError radial_profile(s.state, co, s.cfg; n=0)
    # The vented water is that of the water budget, which has the geometry of the pore water
    acc = s.state.accumulators
    acc.water_budget = (; acc.water_budget..., vented=7.0)
    acc.M_vent_total = 1.0e9
    @test isapprox(
        body_diagnostics(s.state, co, s.cfg).M_vented_water_kg, 7.0; rtol=1.0e-12
    )
    s.state.markers.core.tm .= 3
    air = body_diagnostics(s.state, co, s.cfg)
    @test isnan(air.T_max_rock_K) && isnan(air.T_mean_rock_K) && isnan(air.phi)
end

@testset "Dry porosity of a body without pore water" begin
    dry = (;
        porosity=(; model=:henke2012, phi_init=0.4),
        output=(; track_hydration_temperature=true, track_water_rock_ratio=true),
    )
    s = bd_state(bd_config(; phi0=1.0e-4, reaction=false, sections=dry))
    row = body_diagnostics(s.state, s.coords, s.cfg)
    @test isapprox(row.phi, 0.4; rtol=1.0e-9)
    @test iszero(row.M_pore_water_kg)
    profile = radial_profile(s.state, s.coords, s.cfg; n=3)
    @test all(x -> 0.2 < x.phi < 0.5, profile)
    # Compact hot rock inside, porous cold rock outside. A marker keeps its volume, and its
    # solid part is 1 - phi_d of it
    core = s.state.markers.core
    c = s.state.accumulators.xcenter
    inside = hypot.(core.xm .- c, core.ym .- c) .< 5.0e3
    s.state.markers.groups.porosity.phi_d .= ifelse.(inside, 0.0, 0.5)
    core.tkm .= ifelse.(inside, 1000.0, 300.0)
    core.XWsolidm0 .= -0.1
    Erebus.record_hydration_history!(s.state.markers)
    s.state.markers.groups.water_rock.WR_flux_m .= ifelse.(inside, 4.0, 0.0)
    two = body_diagnostics(s.state, s.coords, s.cfg)
    # The share of the markers in the volume, on a coarse grid 2 % from (5 / 7)^3
    rock = core.tm .< 3
    v_all = 4.0 / 3.0 * pi * 7.0e3^3
    v_in = v_all * sum(core.w3d_m[inside .& rock]) / sum(core.w3d_m[rock])
    @test isapprox(v_in / v_all, (5 / 7)^3; rtol=0.05)
    solid = v_in + 0.5 * (v_all - v_in)
    @test isapprox(two.phi, 1.0 - solid / v_all; rtol=1.0e-6)
    @test isapprox(two.M_rock_kg, solid * Erebus.MD / Erebus.VDˢ; rtol=0.02)
    T_mean = (1000.0 * v_in + 300.0 * 0.5 * (v_all - v_in)) / solid
    @test isapprox(two.T_mean_rock_K, T_mean; rtol=1.0e-6)
    # The rock has its highest temperature now, and all water formed now: 1 weight for all
    @test isapprox(two.T_peak_mean_K, two.T_mean_rock_K; rtol=1.0e-12)
    @test isapprox(two.T_formed_mean_K, two.T_mean_rock_K; rtol=1.0e-12)
    @test isapprox(two.formed_cold, 1.0 - v_in / solid; rtol=1.0e-6)
    @test isapprox(two.water_rock_length_m, 4.0 * v_in / solid; rtol=1.0e-6)
    # Replace half the silicate in the porous shell with the same volume of metal.
    # Mean and peak rock temperatures and flux length use both solids by dry volume.
    # T_formed_mean_K and formed_cold use the amount of water formed in the silicate.
    shell = .!inside .& rock
    core.n_rock_m[shell] .*= 0.5
    core.v_metal_m[shell] .= core.n_rock_m[shell] .* Erebus.VDˢ
    s.state.markers.groups.water_rock.WR_flux_m[shell] .= 1.0
    metal = body_diagnostics(s.state, s.coords, s.cfg)
    outer = solid - v_in
    silicate = v_in + 0.5 * outer
    T_formed = (1000.0 * v_in + 300.0 * 0.5 * outer) / silicate
    length_mean = (4.0 * v_in + outer) / solid
    @test isapprox(metal.phi, two.phi; rtol=1.0e-12)
    @test isapprox(metal.M_rock_kg, silicate * Erebus.MD / Erebus.VDˢ; rtol=0.02)
    @test isapprox(metal.T_mean_rock_K, T_mean; rtol=1.0e-6)
    @test isapprox(metal.T_peak_mean_K, T_mean; rtol=1.0e-6)
    @test isapprox(metal.water_rock_length_m, length_mean; rtol=1.0e-6)
    @test isapprox(metal.T_formed_mean_K, T_formed; rtol=1.0e-6)
    @test isapprox(metal.formed_cold, 1.0 - v_in / silicate; rtol=1.0e-6)
end

@testset "Hydrated rock counts in the means as the dry rock it was" begin
    history = (; output=(; track_hydration_temperature=true))
    s = bd_state(bd_config(; reaction=false, sections=history))
    core = s.state.markers.core
    hot = core.xm .< s.state.accumulators.xcenter
    core.XWsolidm .= ifelse.(hot, 1.0, 0.0)
    core.tkm .= ifelse.(hot, 500.0, 250.0)
    core.n_rock_m .= core.w3d_m
    Erebus.record_hydration_history!(s.state.markers)
    row = body_diagnostics(s.state, s.coords, s.cfg)
    @test isapprox(row.T_mean_rock_K, 375.0; rtol=0.02)
    # The cold half started at 300 K and the hot half reached 500 K.
    @test isapprox(row.T_peak_mean_K, 400.0; rtol=0.02)
end

@testset "A table keeps the digits of the time" begin
    mktempdir() do dir
        path = joinpath(dir, "t.csv")
        years = [2.25e6, 2.25000001e6]
        Erebus._append_csv_rows(
            path, [(; step=k, time_yr=t) for (k, t) in enumerate(years)]
        )
        @test isapprox(diff(bd_table(path)[:time_yr]), [0.01]; rtol=1.0e-3)
        @test bd_table(path)[:step] ≈ [1.0, 2.0]
    end
end

@testset "H, C, N and S per reservoir" begin
    s = bd_state(
        bd_config(;
            reaction=false,
            venting=true,
            sections=(; volatiles=(; active=true), retention=(; active=true)),
        ),
    )
    vols = s.state.markers.groups.volatiles
    vols.XH2Om .= 1.0
    vols.XCm .= 2000.0
    vols.X_graphite_m .= 0.001
    vols.XNm .= 100.0
    vols.XSm .= 400.0
    acc = s.state.accumulators
    # The carbon of the gas includes 3 kg of graphite that it left on the surface
    acc.M_atm_species = Dict(:H2O => 18.0, :CO => 28.0, :C_graphite => 3.0)
    acc.M_escaped_species = Dict(:N2 => 5.0)
    acc.M_vent_H2O_total = 36.0
    row = body_diagnostics(s.state, s.coords, s.cfg)
    # The rock is the dry solid, 80 % of the volume
    mass = 0.8 * 4.0 / 3.0 * pi * 7.0e3^3 * s.cfg.materials.rhosolidm[1]
    # 1 wt% of water holds 0.1119 wt% of hydrogen
    @test isapprox(row.H_rock_kg, 1.119e-3 * mass; rtol=0.02)
    @test isapprox(row.C_rock_kg, 3.0e-3 * mass; rtol=0.02)
    @test isapprox(row.N_rock_kg, 1.0e-4 * mass; rtol=0.02)
    @test isapprox(row.S_rock_kg, 4.0e-4 * mass; rtol=0.02)
    @test isapprox(row.H_gas_kg, 2.014; rtol=0.01) &&
        isapprox(row.C_gas_kg, 15.01; rtol=0.001)
    @test isapprox(row.N_space_kg, 5.0; rtol=1.0e-9)
    @test isapprox(row.H_vented_kg, 4.03; rtol=0.01)
    # The vents take these elements from the rock only with all 3 switches
    for (section, field) in
        ((:venting, :active), (:retention, :active), (:retention, :venting_drainage_active))
        part = bd_with(getfield(s.cfg, section); (field => false,)...)
        without = bd_with(s.cfg; (section => part,)...)
        @test isnan(body_diagnostics(s.state, s.coords, without).H_vented_kg)
    end
    delete!(acc.M_atm_species, :C_graphite)
    @test isapprox(body_diagnostics(s.state, s.coords, s.cfg).C_gas_kg, 12.01; rtol=0.001)

    # With an atmosphere the gas and its graphite are those of the atmosphere
    a = bd_state(
        bd_config(;
            reaction=false,
            surface_temperature=:sticky_air,
            sections=(; volatiles=(; active=true), atmosphere=(; active=true)),
        ),
    )
    a.state.atm.M_atm[:CO] = 28.0
    a.state.atm.m_graphite = 5.0
    gas = body_diagnostics(a.state, a.coords, a.cfg)
    @test isapprox(gas.C_gas_kg, 17.01; rtol=0.001)
    @test iszero(gas.N_gas_kg) && isnan(gas.C_vented_kg)

    # The redox group holds the graphite in moles of carbon per kg of silicate
    x = bd_state(
        bd_config(;
            reaction=false, sections=(; volatiles=(; active=true), redox=(; active=true))
        ),
    )
    x.state.markers.groups.volatiles.XCm .= 0.0
    x.state.markers.groups.redox.nC_graphite_m .= 0.001 / Erebus.M_C
    @test isapprox(
        body_diagnostics(x.state, x.coords, x.cfg).C_rock_kg, 1.0e-3 * mass; rtol=0.02
    )
    # Pyrolysis without redox coupling deposits 600 ppm in a separate graphite reservoir
    uncoupled = bd_with(x.cfg; redox=bd_with(x.cfg.redox; pyrolysis_redox=false))
    x.state.markers.groups.volatiles.X_graphite_m .= 0.0006
    residue = body_diagnostics(x.state, x.coords, uncoupled)
    @test isapprox(residue.C_rock_kg, 0.0016 * mass; rtol=0.02)
    x.state.markers.groups.volatiles.X_graphite_m .= 0.0
    # The reactions of the redox module move carbon from graphite to CO, CO2 and CH4
    rdx, dry = x.state.markers.groups.redox, body_diagnostics(x.state, x.coords, x.cfg)
    for gas in (rdx.nCO_m, rdx.nCO2_m, rdx.nCH4_m)
        gas .= 0.00025 / Erebus.M_C
    end
    rdx.nC_graphite_m .= 0.00025 / Erebus.M_C
    moved = body_diagnostics(x.state, x.coords, x.cfg)
    @test isapprox(moved.C_rock_kg, dry.C_rock_kg; rtol=1.0e-9)
    # Each mole of CH4 holds 4 moles of H
    H_CH4 = 0.00025 * 4 * Erebus.M_H / Erebus.M_C * mass
    @test isapprox(moved.H_rock_kg - dry.H_rock_kg, H_CH4; rtol=0.02)
    # Without the volatile group the rock holds only the carbon of the redox module
    o = bd_state(bd_config(; reaction=false, sections=(; redox=(; active=true))))
    alone = o.state.markers.groups.redox
    foreach(v -> fill!(v, 0.0), (alone.nC_graphite_m, alone.nCO_m, alone.nCO2_m))
    alone.nCH4_m .= 0.00025 / Erebus.M_C
    only_redox = body_diagnostics(o.state, o.coords, o.cfg)
    @test isapprox(only_redox.C_rock_kg, 0.00025 * mass; rtol=0.02)
    @test isapprox(only_redox.H_rock_kg, H_CH4; rtol=0.02)
    @test isnan(only_redox.N_rock_kg) && isnan(only_redox.S_rock_kg)
end

@testset "Metal and core of a body with 20 vol% metal" begin
    metal = (;
        volatiles=(; active=true),
        metal_partition=(; active=true),
        coreformation=(; percolation_active=true, Xfe_bulk=0.2),
    )
    s = bd_state(bd_config(; reaction=false, sections=metal))
    s.state.markers.groups.volatiles.XNm .= 100.0
    names = Tuple(
        Symbol(a, e, b) for (a, b) in (("M_total_", "_met"), ("M_core_", "")) for
        e in (:H, :C, :N, :S)
    )
    s.state.accumulators.core_budgets = NamedTuple{names}(Tuple(1.0:8.0))
    row = body_diagnostics(s.state, s.coords, s.cfg)
    in_metal = [row.H_metal_kg, row.C_metal_kg, row.N_metal_kg, row.S_metal_kg]
    in_core = [row.H_core_kg, row.C_core_kg, row.N_core_kg, row.S_core_kg]
    @test isapprox(in_metal, 1.0:4.0; rtol=1.0e-12)
    @test isapprox(in_core, 5.0:8.0; rtol=1.0e-12)
    # 80 % of the volume is solid, and 80 % of the solid is silicate, which holds the nitrogen
    mass = 0.8 * 0.8 * 4.0 / 3.0 * pi * 7.0e3^3 * s.cfg.materials.rhosolidm[1]
    @test isapprox(row.M_rock_kg, mass; rtol=0.02)
    @test isapprox(row.N_rock_kg, 1.0e-4 * row.M_rock_kg; rtol=1.0e-9)
    # An iron core holds no silicate
    core = s.state.markers.core
    rock = core.tm .< 3
    c = s.state.accumulators.xcenter
    iron = hypot.(core.xm .- c, core.ym .- c) .< 3.0e3
    bd_fill_metal!(s, ifelse.(iron, 1.0, 0.0))
    core.tkm .= ifelse.(iron, 1500.0, 500.0)
    split = body_diagnostics(s.state, s.coords, s.cfg)
    outer = sum(core.n_rock_m[rock .& .!iron]) * Erebus.MD
    @test isapprox(split.M_rock_kg, outer; rtol=1.0e-9)
    # The mean temperature weighs silicate and metal with their volume
    v_metal = sum(core.v_metal_m[rock])
    share = v_metal / (v_metal + outer / Erebus.MD * Erebus.VDˢ)
    @test 0.05 < share < 0.1
    @test isapprox(split.T_mean_rock_K, 500.0 + 1000.0 * share; rtol=1.0e-9)
    # 20 % of the solid is 16 % of the rock with its pores. Hydrated silicate alone binds water
    bd_fill_metal!(s, 0.2)
    core.XWsolidm .= 0.5
    profile = radial_profile(s.state, s.coords, s.cfg)
    @test all(x -> isapprox(x.X_bound, 0.5; rtol=1.0e-9), profile)
    core.XWsolidm .= 0.0
    profile = radial_profile(s.state, s.coords, s.cfg)
    @test all(x -> isapprox(x.metal, 0.16; rtol=1.0e-9), profile)
    @test all(x -> isapprox(x.phi, 0.2; rtol=1.0e-9), profile)
end

@testset "Names of the output tables" begin
    named(name) = override_config(default_config(), Dict("output.telemetry_file" => name))
    for name in ("body.csv", "profile.csv", "./body.csv", "PROFILE.csv")
        @test_throws "is the name of a table" named(name)
    end
    @test_throws "cannot be empty" named("")
    # A name that only ends in the same letters is free
    @test named("whole_body.csv").output.telemetry_file == "whole_body.csv"
end

@testset "Tables at the time limit between two reports" begin
    cfg = bd_config(;
        n_steps=5,
        reaction=false,
        sections=(;
            time=(; endtime=501500.0), output=(; BD_ON..., telemetrystep=4, mode=:telemetry)
        ),
    )
    mktempdir() do dir
        state = bd_run(cfg, dir)
        @test state.timestep == 2
        for (file, rows) in (("body.csv", 1), ("profile.csv", 5))
            path = joinpath(dir, file)
            @test isfile(path)
            isfile(path) || continue
            table = bd_table(path)
            @test table[:step] ≈ fill(2, rows) rtol = 1.0e-12
            @test table[:time_yr] ≈ fill(502000.0, rows) rtol = 1.0e-12
        end
        # The telemetry file keeps its own schedule and has only its header
        @test length(readlines(joinpath(dir, "telemetry.csv"))) == 1
    end
end

@testset "Melt fraction of silicate without air or metal" begin
    transport = (; active=true, track_depletion=true)
    s = bd_state(
        bd_config(;
            sections=(;
                thermodynamics=(; hr_fe=true),
                melting=(; active=true),
                volatiles=(; active=true),
                magma_transport=transport,
            ),
        ),
    )
    core, groups = s.state.markers.core, s.state.markers.groups
    melt(cfg=s.cfg) = body_diagnostics(s.state, s.coords, cfg).melt
    shell() = only(radial_profile(s.state, s.coords, s.cfg; n=1)).melt
    sol, liq = s.cfg.melting.T_solidus[1], s.cfg.melting.T_liquidus[1]
    rock = findall(<(3), core.tm)
    @test length(rock) < length(core.tm)
    core.pfm0 .= 0.0
    # The row has the melt at its temperature, not that of the start of the step
    core.Fm .= 0.9
    core.tkm .= liq + 100.0
    core.tkm[rock] .= sol + 0.25 * (liq - sol)
    @test isapprox(melt(), 0.25; rtol=1.0e-9)
    # Melt that left the rock does not count
    groups.volatiles.F_extract_m .= 0.1
    @test isapprox(melt(), 0.15; rtol=1.0e-9)
    for name in (:active, :track_depletion)
        transport_off = bd_with(s.cfg.magma_transport; (; name => false)...)
        still = bd_with(s.cfg; magma_transport=transport_off)
        @test isapprox(melt(still), 0.25; rtol=1.0e-9)
    end
    # No rock holds less than no melt. Melt that came in counts, also below the solidus
    groups.volatiles.F_extract_m .= 0.4
    @test isapprox(melt(), 0.0; atol=1.0e-12)
    groups.volatiles.F_extract_m .= -0.3
    @test isapprox(melt(), 0.55; rtol=1.0e-9)
    core.tkm[rock] .= sol - 1.0
    @test isapprox(melt(), 0.3; rtol=1.0e-9)
    groups.volatiles.F_extract_m .= 0.0
    # Two equal amounts of rock in one shell, half of the molten marker is metal
    a, b = rock[1:2]
    core.tm .= 3
    core.tm[[a, b]] .= 1
    core.n_rock_m[a], core.n_rock_m[b] = 0.5, 1.0
    core.v_metal_m[a], core.v_metal_m[b] = 0.5 * Erebus.VDˢ, 0.0
    groups.metal.Xfe_bulk[a], groups.metal.Xfe_bulk[b] = 0.5, 0.0
    core.tkm[a], core.tkm[b] = liq + 1.0, sol - 1.0
    @test isapprox(melt(), 1 / 3; rtol=1.0e-12)
    @test isapprox(shell(), 1 / 3; rtol=1.0e-12)
    # Without the melting module no array follows the melt
    solid = bd_with(s.cfg; melting=bd_with(s.cfg.melting; active=false))
    @test isnan(melt(solid))
    core.tm .= 3
    @test isnan(shell())
end

@testset "Nodes at a fixed temperature add no heat" begin
    s = bd_state(
        bd_config(;
            Nx=81,
            sections=(;
                thermodynamics=(; surface_temperature=:fixed), disk=(; enabled=true)
            ),
        ),
    )
    g, co, c = s.state.grids, s.coords, 1.0e4
    g.HR .= 2.0
    g.DHP .= -1.0
    g.fixed_tk .= [hypot(x - c, y - c) > 7.0e3 for y in co.yp, x in co.xp]
    row = body_diagnostics(s.state, co, s.cfg)
    volume = 4.0 / 3.0 * pi * 7.0e3^3
    @test isapprox(row.decay_heat_W, 2.0 * volume; rtol=0.01)
    @test isapprox(row.reaction_heat_W, -volume; rtol=0.01)
end

@testset "The vents carry all carbon that the rock loses, with and without metal arrays" begin
    # The redox module alone brings no metal arrays, 60Fe heat does
    for (hr_fe, redox) in ((false, false), (false, true), (true, false))
        s = bd_state(
            bd_config(;
                reaction=false,
                venting=true,
                sections=(;
                    thermodynamics=(; hr_fe),
                    redox=(; active=redox),
                    volatiles=(; active=true),
                    retention=(; active=true),
                ),
            ),
        )
        m, g = s.state.markers, s.state.grids
        @test haskey(m.groups, :metal) == hr_fe
        m.XCm .= 5000.0
        # Bound water swells the rock, so its volume is not that of the dry silicate
        m.phim .= 0.2
        m.XWsolidm .= 0.5
        m.n_rock_m .= 0.0
        m.v_metal_m .= 0.0
        Xfe_bulk = haskey(m.groups, :metal) ? m.Xfe_bulk : nothing
        (; xcenter, ycenter) = s.state.accumulators
        (; spherical_flow) = s.cfg.geometry
        Erebus.fill_rock_amounts!(
            m.core, s.coords; spherical_flow, xcenter, ycenter, Xfe_bulk
        )
        silicate = sum(m.n_rock_m) * Erebus.MD
        silicate *= s.cfg.materials.rhosolidm[1] / Erebus.ρDˢ
        before = body_diagnostics(s.state, s.coords, s.cfg)
        @test isapprox(before.C_rock_kg, 5.0e-3 * silicate; rtol=1.0e-12)
        result = Erebus.advance_marker_thermo_porosity_venting!(
            m.xm,
            m.ym,
            m.tm,
            m.tkm,
            m.phim,
            zero(g.tk2),
            fill(1200.0, size(g.tk2)),
            1.0,
            1,
            length(m);
            coords=s.coords,
            venting=true,
            S_vent_grid=fill(1.0, size(g.tk2)),
            ret_cfg=s.cfg.retention,
            XH2Om=m.XH2Om,
            XCm=m.XCm,
            rhosolid=s.cfg.materials.rhosolidm,
            w3d_m=m.w3d_m,
            Xfe_bulk,
            solid_share_m=Erebus.dry_solid_shares(m, s.coords; spherical_flow),
        )
        after = body_diagnostics(s.state, s.coords, s.cfg)
        loss = before.C_rock_kg - after.C_rock_kg
        @test loss > 0.1 * before.C_rock_kg
        @test isapprox(result.vented_vols.M_vent_C_3d, loss; rtol=1.0e-9)
    end
end
