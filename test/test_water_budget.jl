using Test
using Erebus
using JLD2
using Logging
using Random

isdefined(@__MODULE__, :WaterBudgetValidation) ||
    include(joinpath(@__DIR__, "..", "benchmarks", "validation_water_budget.jl"))

const WBV = WaterBudgetValidation

# Largest error of the water sum over all steps and the change of the hydrated fraction
function wb_summary(cfg::SimulationConfig)
    rows = WBV.run_water_budget(cfg)
    return (;
        rows,
        err=maximum(abs, WBV.water_budget_error(rows)),
        dX=rows[end].X_mean - rows[1].X_mean,
        vented=rows[end].vented / rows[1].water,
    )
end

wb_summary(; kwargs...) = wb_summary(WBV.small_body_config(; kwargs...))

const WB_DEHYDRATION = (; X0=0.9, phi0=0.05, T0=760.0)
const WB_VENT = (; reaction=false, venting=true, dt_yr=3000.0)

"""
Water per mole of silicate of 1 rock marker before and after 1 reaction step.

The marker starts with the hydrated fraction `X0` and the porosity `phi0` at the temperature `T`.
"""
function wb_react_marker(X0, phi0, T; dt=1.0e11)
    co = GridCoordinates(GridConfig(; Nx=5, Ny=5, xsize=1.0e4, ysize=1.0e4))
    grid() = zeros(co.Ny1, co.Nx1)
    X, phi = [X0], [phi0]
    Erebus.perform_thermochemical_reaction!(
        grid(),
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
        cfg=ReactionConfig(;
            hydration_mode=9,
            dehydration_mode=9,
            dtreaction_hydration=1.0e11,
            dtreaction_dehydration=1.0e11,
        ),
    )
    return (; X=X[1], w0=WBV.water_ratio(X0, phi0), w1=WBV.water_ratio(X[1], phi[1]))
end

@testset "The reaction of a marker keeps its water" begin
    @testset "$name" for (name, X0, phi0, T) in (
        ("dry rock takes up water", 0.0, 0.2, 400.0),
        ("fully hydrated rock frees water", 1.0, 0.1, 800.0),
        ("half hydrated rock takes up water", 0.5, 0.2, 400.0),
        ("half hydrated rock frees water", 0.5, 0.1, 800.0),
    )
        r = wb_react_marker(X0, phi0, T)
        @test 0.05 < abs(r.X - X0) < 1.0
        @test isapprox(r.w1, r.w0; rtol=1.0e-13)
    end
end

@testset "Water budget of a rock body" begin
    @testset "Closed cells: $name" for (name, kwargs, dX_min) in (
        ("hydration", (;), 0.02),
        ("hydration, incompressible", (; beta_solid=0.0, beta_fluid=0.0), 0.02),
        ("hydration, planar flow", (; spherical=false), 0.02),
        ("dehydration", WB_DEHYDRATION, 0.05),
        ("dehydration, dry start", (; WB_DEHYDRATION..., phi0=1.0e-4), 5.0e-5),
    )
        r = wb_summary(; kwargs...)
        @test abs(r.dX) > dX_min
        @test r.err < 1.0e-10
        @test iszero(r.vented)
    end

    @testset "Connected cells: $name" for (name, kwargs, dX_min, vented_min) in (
        ("hydration", (; k_rock=1.0e-13), 0.02, 0.0),
        ("vent of closed cells", WB_VENT, 0.0, 0.01),
        ("vent with inflow", (; WB_VENT..., k_rock=1.0e-13), 0.0, 0.02),
        (
            "vent with inflow and dehydration",
            (; WB_DEHYDRATION..., venting=true, k_rock=1.0e-13),
            0.015,
            0.01,
        ),
    )
        r = wb_summary(; kwargs...)
        @test abs(r.dX) >= dX_min
        @test r.vented >= vented_min
        @test r.err < 1.0e-10
    end

    @testset "The freed bound water of a heated body is found again" begin
        r = wb_summary(WBV.heated_body_config())
        @test r.rows[1].T_max < 667.0 < r.rows[end].T_max
        @test r.rows[end].X_mean < 0.1 * r.rows[1].X_mean
        @test 0.05 < r.vented < 1.0
        @test r.err < 5.0e-3
    end
end

# State of a small body after the setup, with its coordinates and workspaces
function wb_state(; kwargs...)
    cfg = WBV.small_body_config(; kwargs...)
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

# Pore volume of all rock markers [m^3, or m^2 with planar flow]
function wb_pore_volume(core)
    return sum(
        Erebus.marker_pore_volume(core.n_rock_m[m], core.XWsolidm[m], core.phim[m]) for
        m in eachindex(core.tm) if core.tm[m] < 3;
        init=0.0,
    )
end

# Move the pore water of all markers for the fluxes and the vent rate of the grid
function wb_move_pore_water!(s, dt; phimin=1.0e-4, phimax=0.9999)
    core, g, cfg = s.state.markers.core, s.state.grids, s.cfg
    loss = Erebus.pore_water_loss(
        core,
        g.qxD,
        g.qyD,
        g.S_vent_grid,
        dt;
        coords=s.coords,
        spherical_flow=cfg.geometry.spherical_flow,
        xcenter=cfg.geometry.xcenter,
        ycenter=cfg.geometry.ycenter,
    )
    res = advance_marker_thermo_porosity_venting!(
        core.xm,
        core.ym,
        core.tm,
        core.tkm,
        core.phim,
        g.DT,
        g.tk2,
        dt,
        2,
        length(core.tm);
        coords=s.coords,
        phimin=phimin,
        phimax=phimax,
        w3d_m=core.w3d_m,
        n_rock_m=core.n_rock_m,
        XWsolidm=core.XWsolidm,
        pore_loss=loss,
        spherical_flow=cfg.geometry.spherical_flow,
        transfer_log_mode=:none,
    )
    return (; loss, res)
end

@testset "Rock amount of the markers" begin
    @testset "$name" for (name, spherical, body) in (
        ("sphere", true, 4.0 / 3.0 * pi * 7.0e3^3), ("disc", false, pi * 7.0e3^2)
    )
        core = wb_state(; X0=0.3, phi0=0.2, spherical=spherical).state.markers.core
        rock = core.tm .< 3
        bulk = core.n_rock_m .* WBV.solid_volume.(core.XWsolidm) ./ (1.0 .- core.phim)
        @test isapprox(sum(bulk[rock]), body; rtol=0.02)
        @test all(iszero, core.n_rock_m[.!rock])
        # The markers of a disc have equal volumes, those of a sphere grow with the radius
        ring = spherical ? core.w3d_m[rock] : ones(count(rock))
        @test all(isapprox.(bulk[rock] ./ ring, bulk[rock][1] / ring[1]; rtol=1.0e-12))
    end

    @testset "A marker that is added takes half of the rock of its source" begin
        s = wb_state(; X0=0.3)
        core = s.state.markers.core
        n0, w0 = sum(core.n_rock_m), Erebus.rock_water_mass(core, core.XWsolidm, core.phim)
        gone = findall(m -> core.tm[m] < 3 && core.xm[m] < 8.0e3, eachindex(core.tm))
        n_gone = sum(core.n_rock_m[gone])
        # Leave a hole that the markers of the rim must fill
        core.xm[gone] .= 15.0e3
        n_old = length(core.tm)
        n_new = Erebus.replenish!(s.state, s.coords, s.cfg)
        @test n_new > n_old && 0.0 < n_gone < n0
        @test length(core.n_rock_m) == n_new
        @test isapprox(sum(core.n_rock_m), n0; rtol=1.0e-13)
        @test isapprox(
            Erebus.rock_water_mass(core, core.XWsolidm, core.phim), w0; rtol=1.0e-13
        )
    end
end

@testset "Pore water that flows between the markers" begin
    # Random fluxes over a body of random porosity, composition and amount of rock
    function random_state(rng; spherical=true)
        s = wb_state(; spherical=spherical)
        core, g = s.state.markers.core, s.state.grids
        for m in eachindex(core.tm)
            core.xm[m] += 200.0 * (rand(rng) - 0.5)
            core.tm[m] < 3 || continue
            core.phim[m] = 0.05 + 0.3 * rand(rng)
            core.XWsolidm[m] = rand(rng)
            core.n_rock_m[m] *= 0.5 + rand(rng)
        end
        g.qxD .= 1.0e-9 .* (rand(rng, size(g.qxD)...) .- 0.5)
        g.qyD .= 1.0e-9 .* (rand(rng, size(g.qyD)...) .- 0.5)
        g.S_vent_grid .= 2.0e-14 .* rand(rng, size(g.S_vent_grid)...)
        return s
    end

    @testset "sum of the water, $name" for (name, spherical, dt, cut) in (
        ("spherical flow", true, 1.0e10, false),
        ("planar flow", false, 1.0e10, false),
        ("more outflow than the pores hold", true, 4.0e12, true),
    )
        s = random_state(MersenneTwister(7); spherical=spherical)
        core = s.state.markers.core
        phi0, n0, V0 = copy(core.phim), copy(core.n_rock_m), wb_pore_volume(core)
        (; loss, res) = wb_move_pore_water!(s, dt)
        V1 = wb_pore_volume(core)
        @test 1.0e-3 < maximum(abs, core.phim .- phi0) < 1.0
        @test isapprox(V1 + loss.vented + loss.to_air - res.V_cutoff, V0; rtol=1.0e-12)
        @test xor(abs(res.V_cutoff) <= 1.0e-3 * V0, cut)
        @test isapprox(core.n_rock_m, n0; rtol=1.0e-15)
        @test all(1.0e-4 .<= core.phim[core.tm .< 3] .<= 0.9999)
        @test 0.0 < loss.vented < V0
    end

    @testset "equal markers follow the exact step" begin
        s = wb_state(; spherical=false, phi0=0.2)
        core, g = s.state.markers.core, s.state.grids
        co = s.coords
        # Markers on the regular lattice, so that each node holds 1 cell volume of them
        for m in eachindex(core.tm)
            j, i = fldmod1(m, (co.Ny - 1) * co.Nymc)
            core.xm[m] = (j - 0.5) * co.dxm
            core.ym[m] = (i - 0.5) * co.dym
        end
        core.tm .= 1
        core.phim .= 0.2
        fill!(core.n_rock_m, 0.0)
        Erebus.fill_rock_amounts!(
            core, co; spherical_flow=false, xcenter=co.xcenter, ycenter=co.ycenter
        )
        # Flow away from the centre with div q = 2c, and a vent rate in all cells
        c, S, dt = 1.0e-13, 1.0e-13, 1.0e11
        for j in 1:co.Nx1, i in 1:co.Ny1
            g.qxD[i, j] = c * (co.xvx[min(j, end)] - co.xcenter)
            g.qyD[i, j] = c * (co.yvy[min(i, end)] - co.ycenter)
        end
        fill!(g.S_vent_grid, S)
        wb_move_pore_water!(s, dt)
        loss = (2.0 * c + S) * dt
        inside = findall(
            m ->
                abs(core.xm[m] - co.xcenter) < 6.0e3 &&
                abs(core.ym[m] - co.ycenter) < 6.0e3,
            eachindex(core.tm),
        )
        exact = (0.2 - loss) / (1.0 - loss)
        @test length(inside) > 100
        @test all(isapprox.(core.phim[inside], exact; rtol=1.0e-12))
        # An exponential step with the same rate gives another porosity
        @test !isapprox(exact, 0.2 / (0.8 * exp(loss / 0.2) + 0.2); rtol=1.0e-3)
    end
end

@testset "Water budget of a run" begin
    @testset "telemetry columns" begin
        mktempdir() do dir
            cfg = WBV.small_body_config(;
                WB_DEHYDRATION..., venting=true, k_rock=1.0e-13, n_steps=4
            )
            state = with_logger(NullLogger()) do
                redirect_stderr(devnull) do
                    return simulation_loop(cfg; output_path=dir)
                end
            end
            lines = split.(readlines(joinpath(dir, "telemetry.csv")), ",")
            last_row = Dict(zip(lines[1], lines[end]))
            value(name) = parse(Float64, last_row[name])
            rows = WBV.water_budget_of_outputs(dir)
            @test length(lines) == 5
            @test isapprox(value("M_vent_H2O_pore"), rows[end].vented; rtol=1.0e-12)
            @test rows[end].vented > 1.0e-3 * rows[1].water
            @test isapprox(
                value("water_budget_error"), WBV.water_budget_error(rows)[end]; atol=1.0e-12
            )
            @test abs(value("M_H2O_cutoff")) < 1.0e-10 * rows[1].water
            @test abs(value("M_H2O_to_air")) < 1.0e-10 * rows[1].water
            @test isapprox(value("M_vent_H2O_dissolved"), 0.0; atol=1.0e-12)
            wb = state.accumulators.water_budget
            @test isapprox(wb.start, rows[1].water; rtol=1.0e-12)
            @test isapprox(wb.now, rows[end].water; rtol=1.0e-12)
        end
    end

    @testset "a run stops when water appears without a source" begin
        s = wb_state(; phi0=0.2)
        core, acc = s.state.markers.core, s.state.accumulators
        Erebus.vent_and_degas!(s.state, s.coords, s.cfg)
        @test isapprox(core.phim[core.tm .< 3], fill(0.2, count(<(3), core.tm)); rtol=1e-12)
        phi = copy(core.phinewm)
        # Before the step, in the reaction, and in the pore flow
        core.phim .= core.phinewm .= phi .* (1.0 + 1.0e-8)
        @test_throws "a step without a water source" Erebus.vent_and_degas!(
            s.state, s.coords, s.cfg
        )
        core.phim .= phi
        @test_throws "the reaction" Erebus.vent_and_degas!(s.state, s.coords, s.cfg)
        core.phinewm .= phi
        Erebus._count_reaction_water!(acc, core, s.cfg)
        loss = (; vented=1.0e-8 * wb_pore_volume(core), to_air=0.0)
        @test_throws "the pore flow" Erebus._count_moved_water!(acc, core, loss, 0.0)
    end
end

@testset "Restart from a file without rock amounts" begin
    file = joinpath(@__DIR__, "data", "restart_without_rock_amounts.jld2")
    cfg = WBV.small_body_config(;
        Nx=5, k_rock=1.0e-13, venting=true, X0=0.3, phi0=0.15, dt_yr=3000.0, n_steps=5
    )
    data = JLD2.load(file)
    @test !haskey(data, "n_rock_m") && data["timestep"] == 3
    mktempdir() do dir
        with_logger(NullLogger()) do
            state, coords, _ = Erebus.load_simulation_state(file; current_cfg=cfg)
            core = state.markers.core
            rock = core.tm .< 3
            volume = data["dxm"] * data["dym"] .* data["w3d_m"]
            n_rock = (1.0 .- data["phim"]) ./ WBV.solid_volume.(data["XWsolidm"]) .* volume
            @test isapprox(core.n_rock_m[rock], n_rock[rock]; rtol=1.0e-12)
            @test all(iszero, core.n_rock_m[.!rock])
            redirect_stderr(devnull) do
                return simulation_loop(cfg; output_path=dir, restart_from=file)
            end
        end
        rows = WBV.water_budget_of_outputs(dir)
        @test [r.step for r in rows] == [4, 5]
        # The water of both steps together, with the water that the file holds as the start
        wb = JLD2.load(joinpath(dir, "output_00005.jld2"), "accumulators").water_budget
        @test isapprox(rows[end].water, wb.now; rtol=1.0e-12)
        @test isapprox(wb.now + wb.vented, wb.start; rtol=1.0e-10)
        @test 1.0e-3 < rows[end].X_mean - rows[1].X_mean < 1.0
    end
end
