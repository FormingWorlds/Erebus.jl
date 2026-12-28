using Test
using Erebus
using JLD2: JLD2
using Logging: NullLogger, with_logger

isdefined(@__MODULE__, :RockWithMetalValidation) ||
    include(joinpath(@__DIR__, "..", "benchmarks", "validation_rock_with_metal.jl"))

isdefined(@__MODULE__, :RMV) || const RMV = RockWithMetalValidation

@testset "Pure metal does not react, porosity $phi0 at $T K" for (X0, phi0, T) in (
    (0.0, 0.1, 400.0), (0.0, 0.9, 400.0), (1.0, 0.1, 800.0)
)
    r = RMV.react_parcel(1.0, X0, phi0, T)
    @test isequal((r.X, r.phi), (X0, phi0))
    @test all(iszero, (r.water, r.solid, r.heat))
end

@testset "Rock with a trace of silicate binds water by its silicate, x = $x" for x in (
    1.0 - 1.0e-4, 1.0 - 1.0e-6
)
    X0, phi0 = 0.0, 0.3
    r = RMV.react_parcel(x, X0, phi0, 400.0)
    a, b = RMV.parts(x, X0, phi0), RMV.parts(x, r.X, 0.0)
    pores = a.pores - a.n * r.X * RMV.V_WATER
    @test isapprox(r.X, 1.0; atol=0.05)
    @test isapprox(r.phi, pores / (b.solid + pores); rtol=1.0e-13)
    # The heat is the small difference of 2 densities, which rounds at 1e-16 of their value
    heat = a.n * r.X * abs(ReactionConfig().delta_H) / (b.solid + pores)
    noise = 1.0e-15 * RMV.RHO_METAL * abs(ReactionConfig().delta_H) / RMV.M_WATER
    @test isapprox(r.heat, heat; atol=noise, rtol=1.0e-6)
end

@testset "Hydrated silicate dilutes the decay heat also without reactions" begin
    phi, x, hs, hm = 0.2, 0.2, [1.3e-7, 1.3e-7, 0.0], [4.1e-7, 4.1e-7, 0.0]
    for X in (0.0, 0.5, 1.0)
        p = RMV.parts(x, X, phi)
        # 1 m^3 of dry solid holds 0.8 m^3 of silicate and 0.2 m^3 of metal
        heat = (1.0 - x) * hs[1] + x * hm[1]
        off = RMV.marker_properties(
            x, X, phi, 400.0; hrsolid=hs, hrmetalm=hm, reaction_active=false
        )
        @test isapprox(off.hr * p.total, heat; rtol=1.0e-12)
        hr = [0.0]
        Erebus._populate_marker_radiogenic_heating!(
            hr,
            [1],
            [phi],
            [X],
            Erebus.SVector{3}(hs),
            Erebus.SVector{3}(0.0, 0.0, 0.0),
            Erebus.SVector{3}(hm);
            Xfe_bulk=[x],
            rhosolidm=Erebus.SVector(3300.0, 3300.0, 1.0),
            rho_metal=5450.0,
            reaction_active=false,
        )
        @test isapprox(hr[1] * p.total, heat; rtol=1.0e-12)
    end
end

@testset "Rock that lost its last metal keeps the decay heat of its silicate" begin
    phi, X, hs, hm = 0.2, 1.0, [1.3e-7, 1.3e-7, 0.0], [4.1e-7, 4.1e-7, 0.0]
    p = RMV.parts(0.0, X, phi)
    for x in (1.0e-14, 0.0)
        off = RMV.marker_properties(
            x, X, phi, 400.0; hrsolid=hs, hrmetalm=hm, reaction_active=false
        )
        @test isapprox(off.hr * p.total, hs[1]; rtol=1.0e-12)
        hr = [0.0]
        Erebus._populate_marker_radiogenic_heating!(
            hr,
            [1],
            [phi],
            [X],
            Erebus.SVector{3}(hs),
            Erebus.SVector{3}(0.0, 0.0, 0.0),
            Erebus.SVector{3}(hm);
            Xfe_bulk=[x],
            rhosolidm=Erebus.SVector(3300.0, 3300.0, 1.0),
            rho_metal=5450.0,
            reaction_active=false,
        )
        @test isapprox(hr[1] * p.total, hs[1]; rtol=1.0e-12)
    end
end

@testset "The body gives the heat of its 26Al and 60Fe at $(age) Myr" for age in
                                                                          (0.5, 2.0, 5.0)
    cfg = RMV.metal_body_config(; X0=0.3, phi0=0.2, heating=true)
    (; state, coords) = RMV.body_state(cfg)
    core, thermo = state.markers.core, cfg.thermodynamics
    state.timesum = age * 1.0e6 * RMV.YEAR_S
    state.dt = 0.0
    Erebus.radiogenic_heating!(state, coords, cfg)
    volume = Erebus.marker_area(coords) .* core.w3d_m
    rock = core.tm .< 3
    power = sum(core.hrtotalm[rock] .* volume[rock])
    # Specific power of an isotope: atoms per kg, share of the isotope, energy, decay rate
    function specific(atoms, ratio, energy, half_life)
        rate = log(2.0) / half_life
        return atoms * ratio * energy * rate * exp(-rate * state.timesum)
    end
    # CI rock holds 18.2 % of iron by weight, and all of the 26Al is in the rest
    al = specific(thermo.f_al, thermo.ratio_al, thermo.E_al, thermo.t_half_al) / 0.818
    fe = specific(thermo.f_fe, thermo.ratio_fe, thermo.E_fe, thermo.t_half_fe) / 0.182
    silicate = cfg.materials.rhosolidm[1] * RMV.V_DRY * sum(core.n_rock_m)
    metal = cfg.coreformation.rho_metal * sum(core.v_metal_m)
    @test isapprox(power, al * silicate + fe * metal; rtol=1.0e-9)
    @test fe * metal > 1.0e-4 * power
end

@testset "Budgets of dry porous rock count the solid of the marker" begin
    cfg = RMV.metal_body_config(; reaction=false, phi0=0.2)
    cfg = RMV.with_fields(
        cfg;
        porosity=PorosityConfig(; model=:henke2012, phi_init=0.45, phi_cap=0.45),
        poroelasticity=RMV.with_fields(cfg.poroelasticity; phimin=1.0e-4),
    )
    (; state, coords) = RMV.body_state(cfg)
    core, porosity = state.markers.core, state.markers.groups.porosity
    rock = findall(m -> core.tm[m] < 3 && core.w3d_m[m] > 0.0, eachindex(core.tm))
    porosity.phi_d[rock] .= 0.1 .* mod.(rock, 4)
    share = Erebus.dry_solid_shares(state.markers, coords; spherical_flow=true)
    @test isapprox(share[rock], 1.0 .- porosity.phi_d[rock]; rtol=1.0e-12)
    @test maximum(share[rock]) > 1.4 * minimum(share[rock])
end

@testset "A marker in the centre holds no rock and stays valid" begin
    s = RMV.body_state(RMV.metal_body_config(; X0=0.3, phi0=0.2))
    core, metal = s.state.markers.core, s.state.markers.groups.metal
    m, other = findall(<(3), core.tm)[1:2]
    core.n_rock_m[m] = core.v_metal_m[m] = 0.0
    X_new = copy(core.XWsolidm)
    # Rounding can lift a hydrated fraction above 1
    X_new[m], X_new[other] = 0.5, 1.0 + 2.0e-13
    metal.Xfe_bulk[m] = 0.4
    Erebus.trade_silicate_for_metal!(core, metal.Xfe_bulk, X_new)
    @test isapprox(core.phim[m], 0.2; rtol=1.0e-12)
    @test isapprox(core.phinewm[m], 0.2; rtol=1.0e-12)
    @test isapprox(core.XWsolidm[m], 0.5; rtol=1.0e-12)
    @test all(iszero, (core.n_rock_m[m], core.v_metal_m[m]))
    @test isapprox(core.XWsolidm[other], 1.0; rtol=1.0e-15) && core.XWsolidm[other] <= 1.0
end

@testset "A step that starts again starts with its water sums" begin
    s = RMV.body_state(RMV.metal_body_config(; X0=0.3, phi0=0.2))
    (; state, coords, ws) = s
    acc = state.accumulators
    start = (; acc.water_budget..., start=9.0, now=8.0, vented=1.0, cutoff=0.5)
    acc.water_budget = start
    snapshot = Erebus.snapshot_step_state(state, coords, ws)
    trial = (; start..., now=7.0, cutoff=2.0, new=3.0, melt_gas=4.0)
    acc.water_budget = trial
    Erebus.restore_step_state!(state, Ref(coords), ws, snapshot)
    @test isequal(acc.water_budget, start)
    acc.water_budget = (; start..., now=6.0)
    Erebus.snapshot_step_state!(snapshot, state, coords, ws)
    acc.water_budget = trial
    Erebus.restore_step_state!(state, Ref(coords), ws, snapshot)
    @test isapprox(acc.water_budget.now, 6.0; rtol=1.0e-15)
    @test isapprox(acc.water_budget.cutoff, 0.5; rtol=1.0e-15)
end

@testset "Markers that share their rock give the falling metal the same heat" begin
    function heat(; split=:none, empty_centre=false)
        s = RMV.body_state(RMV.metal_body_config(; flow=true, phi0=0.2, T0=1300.0))
        (; state, coords, cfg) = s
        (; core, groups) = state.markers
        geo = cfg.geometry
        if split !== :none
            # A split marker gets a twin at the same place, and both hold half of the rock
            r_m = hypot.(core.xm .- geo.xcenter, core.ym .- geo.ycenter)
            cell(m) = (fld(core.xm[m], coords.dx), fld(core.ym[m], coords.dy))
            outer = Dict{Tuple{Float64,Float64},Int}()
            for m in eachindex(r_m)
                r_m[m] > r_m[get!(outer, cell(m), m)] && (outer[cell(m)] = m)
            end
            pick = split === :all ? collect(eachindex(r_m)) : sort!(collect(values(outer)))
            core.n_rock_m[pick] ./= 2.0
            core.v_metal_m[pick] ./= 2.0
            for group in (core, groups.metal), name in fieldnames(typeof(group))
                v = getfield(group, name)
                v isa Vector && append!(v, v[pick])
            end
        end
        if empty_centre
            # The cell in the centre keeps 1 marker, and this marker holds no rock
            near = findall(eachindex(core.tm)) do m
                abs(core.xm[m] - geo.xcenter) < coords.dx &&
                    abs(core.ym[m] - geo.ycenter) < coords.dy
            end
            core.tm[near[2:end]] .= 3
            core.n_rock_m[near] .= core.v_metal_m[near] .= 0.0
        end
        core.phinewm .= core.phim
        Q = zero(state.grids.Q_seg_grid)
        r = Erebus.apply_metal_segregation!(
            core.xm,
            core.ym,
            core.tm,
            core.tkm,
            core.phim,
            groups.metal.Xfe_bulk,
            groups.metal.Xfem,
            length(core.tm),
            1.0e10,
            cfg.coreformation;
            coords,
            xcenter=geo.xcenter,
            ycenter=geo.ycenter,
            rplanet=geo.rplanet,
            gx=[-1.0e-5 * (x - geo.xcenter) for _ in 1:(coords.Ny1), x in coords.xvx],
            gy=[-1.0e-5 * (y - geo.ycenter) for y in coords.yvy, _ in 1:(coords.Nx1)],
            Q_seg_grid=Q,
            spherical_metric=true,
            w3d_m=core.w3d_m,
            Fm=core.Fm,
            solid_depth_m=Erebus.dry_solid_depths(
                core, coords; spherical_metric=true, spherical_flow=true
            ),
            rock_depth_m=Erebus.rock_depths(
                core, coords; spherical_metric=true, spherical_flow=true
            ),
        )
        return Q
    end
    one = heat(; split=:none)
    @test count(!iszero, one) > 4
    @test isapprox(heat(; split=:all), one; rtol=1.0e-10)
    @test isapprox(heat(; split=:outer), one; rtol=1.0e-10)
    hollow = heat(; empty_centre=true)
    @test all(isfinite, hollow)
    @test 0.5 * sum(one) < sum(hollow) < 1.5 * sum(one)
end

@testset "A forced restart can add metal to a file of rock without metal" begin
    mktempdir() do dir
        bare = RMV.small_body_config(; X0=0.3, phi0=0.2)
        s = RMV.body_state(bare)
        path = Erebus.save_state(joinpath(dir, "bare.jld2"), s.state, s.coords, bare)
        function load(x)
            cfg = RMV.metal_body_config(; x, X0=0.3, phi0=0.2)
            return Erebus.load_simulation_state(
                path; current_cfg=cfg, force_restart_config=true
            )
        end
        state, coords, _ = load(0.2)
        core, before = state.markers.core, s.state.markers.core
        rock = findall(m -> core.tm[m] < 3 && core.w3d_m[m] > 0.0, eachindex(core.tm))
        # The marker holds the parts of rock with 20 % of metal in its old volume
        p = RMV.parts(0.2, 0.3, 0.2)
        rocks = Erebus.marker_area(coords) .* core.w3d_m[rock] ./ p.total
        @test isapprox(core.n_rock_m[rock], p.n .* rocks; rtol=1.0e-9)
        @test isapprox(core.v_metal_m[rock], p.metal .* rocks; rtol=1.0e-9)
        @test isapprox(core.phim[rock], before.phim[rock]; rtol=1.0e-14)
        @test isnan(state.accumulators.water_budget.now)
        # A file of rock with metal must hold all amounts of its rock
        whole = joinpath(dir, "whole.jld2")
        full = RMV.metal_body_config(; x=0.2, X0=0.3, phi0=0.2)
        f = RMV.body_state(full)
        whole = Erebus.save_state(whole, f.state, f.coords, full)
        for name in ("n_rock_m", "v_metal_m", "Xfe_bulk")
            part = joinpath(dir, "without_$(name).jld2")
            JLD2.save(part, filter(p -> p.first != name, JLD2.load(whole)))
            @test_throws Erebus.CheckpointError Erebus.load_simulation_state(
                part; current_cfg=full
            )
        end
        @test Erebus.load_simulation_state(whole; current_cfg=full) isa Tuple
        # A metal share of 0 leaves the amounts of the file
        state, _, _ = load(0.0)
        @test isequal(state.markers.core.n_rock_m, before.n_rock_m)
        @test all(iszero, state.markers.core.v_metal_m)
    end
end

@testset "Rock with metal that stays in place needs valid metal data" begin
    function config(; metal...)
        return SimulationConfig(;
            thermodynamics=ThermalConfig(; hr_fe=true),
            coreformation=CoreFormationConfig(;
                percolation_active=false, settling_active=false, Xfe_bulk=0.2, metal...
            ),
        )
    end
    @test Erebus.validate_config(config()) === nothing ||
        Erebus.validate_config(config()) isa SimulationConfig
    @testset "$metal" for metal in (
        (; dT_metal=0.0),
        (; dT_metal=NaN),
        (; L_metal=-1.0),
        (; T_eutectic=0.0),
        (; sulfur_fraction=0.5),
        (; metal_density_mode=:unknown),
    )
        @test_throws ArgumentError Erebus.validate_config(config(; metal...))
    end
end

@testset "Limits of the surface and of the depths of the rock" begin
    s = RMV.body_state(RMV.metal_body_config(; phi0=0.2))
    (; coords, cfg, state) = s
    geo = cfg.geometry
    K0, T_surface, T_disk = 7.0, 300.0, 170.0
    KX, KY = fill(K0, coords.Ny1, coords.Nx1), fill(K0, coords.Ny1, coords.Nx1)
    Erebus.apply_radiative_surface_boundary!(
        KX,
        KY,
        fill(T_surface, coords.Ny1, coords.Nx1),
        coords,
        geo.rplanet,
        geo.xcenter,
        geo.ycenter,
        T_disk;
        k_metal=NaN,
    )
    changed = findall(!isapprox(K0), KX)
    # Half a cell of rock and a radiating surface stand in series
    k = Erebus.compute_ksolidm(T_surface, 1)
    radiation = 0.9 * 5.670374419e-8 * (T_surface^2 + T_disk^2) * (T_surface + T_disk)
    series = coords.dx / (0.5 * coords.dx / k + 1.0 / radiation)
    @test length(changed) > 4
    @test all(isapprox.(KX[changed], series; rtol=1.0e-9))
    @test_throws ArgumentError Erebus.dry_solid_depths(
        state.markers.core, coords; spherical_metric=false, spherical_flow=true
    )
    @test_throws ArgumentError Erebus.rock_depths(
        state.markers.core, coords; spherical_metric=false, spherical_flow=true
    )
end

@testset "The water to rock ratio counts the silicate" begin
    function flux_length(x)
        cfg = RMV.metal_body_config(; x, X0=0.5, phi0=0.2)
        cfg = RMV.with_fields(
            cfg; output=RMV.with_fields(cfg.output; track_water_rock_ratio=true)
        )
        (; state, coords) = RMV.body_state(cfg)
        flux = fill(1.0e-9, coords.Ny1, coords.Nx1)
        Erebus.accumulate_marker_water_rock_flux!(
            state.markers, flux, flux, coords, cfg, 1.0e10
        )
        core = state.markers.core
        m = findfirst(m -> core.tm[m] < 3 && core.w3d_m[m] > 0.0, eachindex(core.tm))
        return state.markers.groups.water_rock.WR_flux_m[m]
    end
    bare, half = flux_length(0.0), flux_length(0.5)
    p = RMV.parts(0.5, 0.5, 0.0)
    # Mass of water that passes 1 m^2 over the mass of silicate in 1 m^3
    passed = 1000.0 * hypot(1.0e-9, 1.0e-9) * 1.0e10
    @test isapprox(bare, passed / (0.8 * 3300.0); rtol=1.0e-9)
    @test isapprox(half / bare, p.solid / p.silicate; rtol=1.0e-12)
end

@testset "Bound water goes where the silicate goes" begin
    cfg = RMV.metal_body_config(; flow=true, reaction=false, phi0=0.2, T0=1300.0)
    s = RMV.body_state(cfg)
    core, metal = s.state.markers.core, s.state.markers.groups.metal
    geo = cfg.geometry
    r = hypot.(core.xm .- geo.xcenter, core.ym .- geo.ycenter) ./ geo.rplanet
    rock = core.tm .< 3
    # Metal in the inner half only, and hydrated silicate in its middle only
    metal.Xfe_bulk[rock .& (r .> 0.5)] .= 0.0
    X = ifelse.(rock .& (r .< 0.25), 0.6, 0.0)
    core.XWsolidm .= X
    core.XWsolidm0 .= X
    core.n_rock_m .= 0.0
    core.v_metal_m .= 0.0
    Erebus.fill_rock_amounts!(
        core,
        s.coords;
        spherical_flow=true,
        xcenter=geo.xcenter,
        ycenter=geo.ycenter,
        Xfe_bulk=metal.Xfe_bulk,
    )
    bound = core.n_rock_m .* core.XWsolidm
    beside, far = rock .& (0.3 .< r .< 0.5), rock .& (r .> 0.85)
    for _ in 1:2
        RMV.body_step!(s, 1000.0 * RMV.YEAR_S)
    end
    after = core.n_rock_m .* core.XWsolidm
    @test isapprox(sum(after), sum(bound); rtol=1.0e-10)
    # The silicate that the metal pushes out of the middle carries its water to the next rock
    @test sum(after[beside]) > 0.02 * sum(bound)
    # No metal comes or goes far from the metal, so no water comes with it
    @test sum(after[far]) < 1.0e-9 * sum(bound)
end

@testset "The water in the saved outputs of rock with metal stays the same" begin
    # The silicate binds water from pores that lie between silicate and metal
    WBV = RMV.RockAndIceVolumeValidation.WaterBudgetValidation
    X0, phi0 = 0.1, 0.2
    cfg = RMV.metal_body_config(;
        X0, phi0, venting=true, k_rock=1.0e-13, dt_yr=3000.0, n_steps=3
    )
    rows = with_logger(NullLogger()) do
        redirect_stderr(() -> WBV.run_water_budget(cfg), devnull)
    end
    @test length(rows) == 4
    # Pores counted without the metal would give an error of about 0.1 times this change
    @test 0.01 < rows[end].X_mean - rows[1].X_mean < 0.9
    @test maximum(abs, WBV.water_budget_error(rows)) < 1.0e-9
    pores = rows[1].water / RMV.M_WATER - X0 * rows[1].rock
    p = RMV.parts(0.2, X0, phi0)
    @test isapprox(pores / rows[1].rock, p.pores / RMV.V_WATER / p.n; rtol=1.0e-12)
end
