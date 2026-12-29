using Test
using Erebus

isdefined(@__MODULE__, :RockWithMetalValidation) ||
    include(joinpath(@__DIR__, "..", "benchmarks", "validation_rock_with_metal.jl"))

isdefined(@__MODULE__, :RMV) || const RMV = RockWithMetalValidation

const RMB_MELT = (;
    volatiles=VolatilesConfig(; active=true),
    magma_transport=MagmaTransportConfig(; active=true, exsolution_active=true),
)

"""
Volume of the metal of the markers over the volume of their dry solid [-], for the markers `rock`.
"""
function rmb_metal_share(core, rock)
    dry = core.n_rock_m[rock] .* RMV.V_DRY .+ core.v_metal_m[rock]
    return core.v_metal_m[rock] ./ dry
end

@testset "Each part of the code that needs metal gives the rock metal" begin
    has_metal(; percolation=false, settling=false, partitioning=false, fe60=false) =
        Erebus.has_metal(
            SimulationConfig(;
                coreformation=CoreFormationConfig(;
                    percolation_active=percolation, settling_active=settling
                ),
                metal_partition=MetalPartitionConfig(; active=partitioning),
                thermodynamics=ThermalConfig(; hr_fe=fe60),
            ),
        )
    @test !has_metal()
    @test has_metal(; percolation=true)
    @test has_metal(; settling=true)
    @test has_metal(; partitioning=true)
    @test has_metal(; fe60=true)
end

@testset "Pore volumes count the metal of the solid" begin
    # 1 m^3 of dry solid with 0.2 m^3 of metal, half hydrated, with 20 % of pores
    p = RMV.parts(0.2, 0.5, 0.2)
    least = p.solid * 0.01 / 0.99
    drainable = Erebus.drainable_pore_volume(p.n, 0.5, 0.2, 0.01, 1.0, p.metal)
    @test isapprox(drainable, p.pores - least; rtol=1.0e-12)
    # A flow that takes 99 % of the water leaves the smallest porosity
    phi, vented, added = Erebus._drained_porosity(
        p.n, 0.5, 0.2, 0.99, 0.0, 1.0; phimin=0.01, phimax=0.9, v_metal=p.metal
    )
    @test isapprox(phi, 0.01; rtol=1.0e-12)
    @test isapprox(vented, 0.0; atol=1.0e-15)
    @test isapprox(added, least - 0.01 * p.pores; rtol=1.0e-10)
end

@testset "A porosity limit counts the mass of the metal, coupling $coupling" for coupling in
                                                                                 (
    true, false
)
    # The freed water needs more than the largest porosity of 0.2
    a = RMV.parts(0.3, 1.0, 0.1)
    r = RMV.react_parcel(0.3, 1.0, 0.1, 800.0; coupling, phimax=0.2)
    b = RMV.parts(0.3, r.X, 0.2)
    @test isapprox(r.phi, 0.2; rtol=1.0e-12)
    rho_water = RMV.M_WATER / RMV.V_WATER
    density(p) = (p.mass + rho_water * p.pores) / p.total
    freed = a.mass / a.total * density(b) / density(a) - b.mass / b.total
    @test isapprox(r.water * rho_water, freed; rtol=1.0e-9)
    # Without the mass of the metal the result is another one
    bare(p) = p.mass - p.metal * RMV.RHO_METAL
    light(p) = (bare(p) + rho_water * p.pores) / p.total
    wrong = bare(a) / a.total * light(b) / light(a) - bare(b) / b.total
    @test !isapprox(wrong, freed; rtol=1.0e-3)
end

@testset "The density of liquid metal in the rock follows the pressure" begin
    x, phi, T, P = 0.2, 0.1, 1400.0, 2.0e9
    options = (; coreformation_active=true, metal_density_mode_val=:sanloup2000)
    deep = RMV.marker_properties(
        x, 0.0, phi, T; pm=[P], sulfur_fraction_val=0.2, options...
    )
    light = RMV.marker_properties(
        x, 0.0, phi, T; pm=[0.0], sulfur_fraction_val=0.2, options...
    )
    metal(p) = Erebus.compute_liquid_metal_density(0.2; T, P=p, law=:sanloup2000)
    @test metal(P) > 1.02 * metal(0.0)
    risen = (1.0 - phi) * x * (metal(P) - metal(0.0))
    @test isapprox(deep.rho - light.rho, risen; rtol=1.0e-9)
end

@testset "The geometric mean of the conductivities weights each part with its share" begin
    k = metal_blended_conductivity(2.0, 32.0, 0.25; mode=:geometric)
    # 2^0.75 * 32^0.25 = 2^(0.75 + 1.25)
    @test isapprox(k, 4.0; rtol=1.0e-13)
    @test metal_blended_conductivity(2.0, 32.0, 0.75; mode=:geometric) > 2.0 * k
end

@testset "The heat that moves with the metal stays in the volume of the rock" begin
    # 1 cell: 0.8 m^3 of solid with 0.2 of metal in 1 m^3 of rock with pores, 10 K warmer
    Q = zeros(1, 1)
    cell(v) = fill(v, 1, 1)
    dt, rhocp_s, rhocp_m = 2.0e9, 3.0e6, 4.0e6
    J = Erebus._deposit_metal_sensible_heat!(
        Q,
        cell(310.0),
        cell(300.0),
        cell(0.8),
        cell(0.8 * 0.2),
        1,
        1,
        1.0,
        1.0,
        dt;
        W_full_cell=cell(1.0),
        rhocp_s,
        rhocp_m,
    )
    @test isapprox(J, 0.8 * (0.8 * rhocp_s + 0.2 * rhocp_m) * 10.0; rtol=1.0e-12)
    @test isapprox(Q[1, 1] * dt, J; rtol=1.0e-12)
end

@testset "The surface takes the conductivity of its own wet rock with metal" begin
    cfg = RMV.metal_body_config(; phi0=0.2)
    # The outer rock (type 2) holds hydrated silicate, the inner rock does not
    cfg = RMV.with_fields(
        cfg;
        materials=RMV.with_fields(
            cfg.materials; XWsolidm_init=Erebus.SVector(0.0, 0.8, 0.0)
        ),
        thermodynamics=RMV.with_fields(
            cfg.thermodynamics; surface_radiation=true, surface_temperature=:sticky_air
        ),
    )
    (; state, coords) = RMV.body_state(cfg)
    (; grids, accumulators) = state
    grids.tk1 .= 300.0
    grids.KX .= 7.0
    grids.KY .= 7.0
    Erebus.apply_surface_radiation!(state, coords, cfg)
    p = RMV.parts(0.2, 0.8, 0.0)
    f = p.metal / p.solid
    solid = RMV.bruggeman(
        (Erebus.compute_ksolidm(300.0, Erebus.marker_property_mode), RMV.K_METAL),
        (1.0 - f, f),
    )
    k_rock = RMV.bruggeman((cfg.materials.kfluidm[2], solid), (0.2, 0.8))
    T_disk, _, _ = Erebus.compute_ambient_conditions(state.timesum, cfg.disk)
    KX, KY = fill(7.0, size(grids.KX)), fill(7.0, size(grids.KY))
    Erebus.apply_radiative_surface_boundary!(
        KX,
        KY,
        grids.tk1,
        coords,
        accumulators.rplanet,
        accumulators.xcenter,
        accumulators.ycenter,
        T_disk;
        cfg.thermodynamics.emissivity,
        cfg.thermodynamics.sigma_sb,
        k_rock,
    )
    changed = findall(!isapprox(7.0), KX)
    @test length(changed) > 4
    @test isapprox(grids.KX, KX; rtol=1.0e-10)
    @test isapprox(grids.KY, KY; rtol=1.0e-10)
end

@testset "Hydrated rock weighs on the start pressure with its smaller metal share" begin
    cfg = RMV.metal_body_config(; X0=0.8, phi0=0.2)
    (; state) = RMV.body_state(cfg)
    core, geo = state.markers.core, cfg.geometry
    p = RMV.parts(0.2, 0.8, 0.0)
    f = p.metal / p.solid
    rho_silicate = cfg.materials.rhosolidm[1]
    rho = 0.8 * ((1.0 - f) * rho_silicate + f * RMV.RHO_METAL)
    r_sq = (core.xm .- geo.xcenter) .^ 2 .+ (core.ym .- geo.ycenter) .^ 2
    rock = findall(<(3), core.tm)
    m, n = rock[argmin(r_sq[rock])], rock[argmax(r_sq[rock])]
    @test core.pfm0[m] > 1.0e4 + core.pfm0[n]
    # Enclosed mass: dP = 2/3 pi G rho^2 (R^2 - r^2)
    slope = 2.0 / 3.0 * pi * Erebus.G_GRAV * rho^2
    @test isapprox(core.pfm0[m] - core.pfm0[n], slope * (r_sq[n] - r_sq[m]); rtol=1.0e-9)
    # The pressure at the surface is that of the disk
    P_surface = max(geo.psurface, cfg.disk.p_amb_disk)
    P = P_surface .+ slope .* (geo.rplanet^2 .- r_sq[rock])
    @test isapprox(core.pfm0[rock], P; rtol=1.0e-9)
end

@testset "New markers share the metal and the start values of a step" begin
    s = RMV.body_state(RMV.metal_body_config(; X0=0.3, heating=true))
    (; state, coords, cfg, ws) = s
    core = state.markers.core
    Erebus.snapshot_radiogenic_step_start!(ws, state, cfg)
    metal, silicate, count0 = sum(core.v_metal_m), sum(core.n_rock_m), length(core.tm)
    # Empty the middle of the body: its rock lies on the markers of the next cells
    hole = coords.dx
    for m in eachindex(core.tm)
        x, y = core.xm[m] - 1.0e4, core.ym[m] - 1.0e4
        max(abs(x), abs(y)) < hole && (core.xm[m] += x < 0.0 ? -2.0 * hole : 2.0 * hole)
    end
    coords_ref = Ref(coords)
    Erebus._replenish_and_telescope_step!(state, coords_ref, cfg, ws, false)
    core = state.markers.core
    @test length(core.tm) > count0
    @test length(core.v_metal_m) == length(core.tm)
    @test length(ws.XWsolidm0_hr_step_start) == length(core.tm)
    @test isapprox(sum(core.v_metal_m), metal; rtol=1.0e-12)
    @test isapprox(sum(core.n_rock_m), silicate; rtol=1.0e-12)
    rock = findall(m -> core.tm[m] < 3 && core.n_rock_m[m] > 0.0, eachindex(core.tm))
    @test all(isapprox.(rmb_metal_share(core, rock), 0.2; atol=1.0e-12))
end

@testset "A larger domain keeps the metal of each marker" begin
    cfg = RMV.metal_body_config(; X0=0.3)
    cfg = RMV.with_fields(
        cfg; telescoping=TelescopingConfig(; active=true, r_threshold_fraction=0.7)
    )
    (; state, coords, ws) = RMV.body_state(cfg)
    metal, count0 = sum(state.markers.core.v_metal_m), length(state.markers.core.tm)
    coords_ref = Ref(coords)
    Erebus.telescope_domain!(state, coords_ref, cfg, ws; r_projected=9.0e3)
    core = state.markers.core
    @test coords_ref[].xsize > 1.5 * coords.xsize
    @test length(core.tm) > count0
    @test length(core.v_metal_m) == length(core.tm)
    @test isapprox(sum(core.v_metal_m[core.tm .< 3]), metal; rtol=1.0e-12)
end

@testset "Rock that accretes brings its metal and its water, melt gas $gas" for gas in (
    false, true
)
    cfg = RMV.metal_body_config(; phi0=0.2, reaction=false)
    accretion = AccretionConfig(;
        active=true,
        mode=:linear_radius,
        dR_dt_constant=2.0e-8,
        t_duration_myr=1.0e3,
        R_initial=7.0e3,
        phi_accreted=0.3,
        XWsolid_dry=0.4,
        Xfe_bulk_accreted=0.35,
    )
    cfg = RMV.with_fields(cfg; accretion, (gas ? RMB_MELT : (;))...)
    (; state, coords, ws) = RMV.body_state(cfg)
    core, acc = state.markers.core, state.accumulators
    Erebus.vent_and_degas!(state, coords, cfg)
    air = core.tm .== 3
    # Water of rock that is counted part by part from the amounts
    function water(m, phi)
        n, X = core.n_rock_m[m], core.XWsolidm[m]
        solid = n * ((1.0 - X) * RMV.V_DRY + X * RMV.V_HYDRATED) + core.v_metal_m[m]
        return n * X * RMV.M_WATER + solid * phi / (1.0 - phi) * RMV.M_WATER / RMV.V_WATER
    end
    snapshot = Erebus.snapshot_step_state(state, coords, ws)
    state.dt = 5.0e10
    Erebus.accrete!(state, coords, cfg)
    new = findall(air .& (core.tm .< 3))
    @test length(new) > 10
    @test all(isapprox.(rmb_metal_share(core, new), 0.35; atol=1.0e-12))
    @test isapprox(acc.water_budget.new, sum(m -> water(m, 0.3), new); rtol=1.0e-9)
    # The amounts fill the places of the markers: 1 m^3 of dry solid stands for p.total of rock
    p = RMV.parts(0.35, 0.4, 0.3)
    dry = Erebus.marker_area(coords) .* core.w3d_m[new] ./ p.total
    @test isapprox(core.v_metal_m[new], p.metal .* dry; rtol=1.0e-9)
    @test isapprox(core.n_rock_m[new], p.n .* dry; rtol=1.0e-9)
    if gas
        phi = copy(core.phim)
        gas_m = zeros(length(core.tm))
        gas_m[new] .= 0.01
        core.phinewm .= Erebus.porosity_with_gas.(core.phim, gas_m)
        melt_gas = sum(m -> water(m, core.phinewm[m]) - water(m, phi[m]), new)
        acc.water_budget = (; acc.water_budget..., melt_gas)
        state.dt = 2.0e10
        Erebus.reconcile_accretion_timestep!(state, snapshot, cfg; phi_before_melt=phi)
        kept = filter(m -> core.tm[m] < 3, new)
        @test 0 < length(kept) < length(new)
        held = sum(m -> water(m, core.phinewm[m]) - water(m, phi[m]), kept)
        @test isapprox(acc.water_budget.melt_gas, held; rtol=1.0e-9)
        @test isapprox(acc.water_budget.new, sum(m -> water(m, 0.3), kept); rtol=1.0e-9)
    end
end

@testset "Organic matter gives gas and heat per mass of silicate" begin
    coords = GridCoordinates(GridConfig(; Nx=5, Ny=5, xsize=1.0e4, ysize=1.0e4))
    cfg = RefractoryConfig(; active=true, kinetics_active=true)
    function heated(x)
        phim, gas_m, DHP = [0.2], [0.0], zeros(coords.Ny1, coords.Nx1)
        Erebus.update_marker_pyrolysis!(
            [900.0],
            1.0e13,
            phim,
            [0.01],
            [0.001],
            [0.001],
            cfg;
            tm=[1],
            rhosolidm=[3300.0, 3300.0, 1.0],
            xm=[5.0e3],
            ym=[5.0e3],
            coords,
            DHP,
            Xfe_bulk=[x],
            gas_m,
        )
        return (; gas=gas_m[1], heat=minimum(DHP))
    end
    bare, half = heated(0.0), heated(0.5)
    @test bare.gas > 1.0e-3 && bare.heat < 0.0
    @test isapprox(half.gas, 0.5 * bare.gas; rtol=1.0e-12)
    @test isapprox(half.heat, 0.5 * bare.heat; rtol=1.0e-12)
end

@testset "Metal that forms gets its volume in the same step" begin
    s = RMV.body_state(RMV.metal_body_config(; X0=0.4, phi0=0.2, T0=700.0))
    # The gas of organic matter
    cfg = RMV.with_fields(
        s.cfg; refractory=RefractoryConfig(; active=true, kinetics_active=true)
    )
    hot = RMV.body_state(cfg)
    core, metal = hot.state.markers.core, hot.state.markers.groups.metal
    rock = findall(<(3), core.tm)
    metal.Xfe_bulk[rock] .= 0.3
    hot.state.dt = 1.0e10
    Erebus.update_pyrolysis!(hot.state, hot.coords, cfg)
    @test all(isapprox.(rmb_metal_share(core, rock), 0.3; atol=1.0e-12))
    # The iron oxide of the silicate
    cfg = RMV.with_fields(s.cfg; redox=RedoxConfig(; active=true))
    red = RMV.body_state(cfg)
    (; core, groups) = red.state.markers
    rock = findall(<(3), core.tm)
    groups.metal.Xfe_bulk[rock] .= 0.3
    Erebus._preupdate_marker_redox!(
        groups.redox,
        core,
        cfg,
        length(core.tm);
        Xfe_bulk=groups.metal.Xfe_bulk,
        Xfem=groups.metal.Xfem,
    )
    @test isapprox(rmb_metal_share(core, rock), groups.metal.Xfe_bulk[rock]; atol=1.0e-12)
    @test all(isapprox.(groups.metal.Xfe_bulk[rock], 0.3; atol=0.05))
end

@testset "A shorter step takes the decay heat of the rock at its start" begin
    s = RMV.body_state(RMV.metal_body_config(; X0=0.3, heating=true))
    (; state, coords, cfg, ws) = s
    RMV.body_step!(s, 1000.0 * RMV.YEAR_S)
    core, metal = state.markers.core, state.markers.groups.metal
    rock = findall(<(3), core.tm)
    core.XWsolidm0[rock] .= 0.3
    core.XWsolidm[rock] .= 0.6
    Erebus.snapshot_radiogenic_step_start!(ws, state, cfg)
    Erebus.radiogenic_heating!(state, coords, cfg)
    at_start = copy(core.hrtotalm)
    # Metal forms, and the reaction changes the silicate
    metal.Xfe_bulk[rock] .= 0.4
    core.XWsolidm0[rock] .= 0.9
    core.phim[rock] .= 0.1
    Erebus.radiogenic_heating!(state, coords, cfg)
    @test !isapprox(core.hrtotalm, at_start; rtol=1.0e-2)
    Erebus._update_radiogenic_heating_for_dt!(state, coords, cfg, ws)
    @test isapprox(core.hrtotalm, at_start; rtol=1.0e-14)
    @test all(isapprox.(core.XWsolidm0[rock], 0.9; rtol=1.0e-15))
    @test all(isapprox.(metal.Xfe_bulk[rock], 0.4; rtol=1.0e-15))
end

@testset "Each outer iteration moves the metal from the start of the step" begin
    s = RMV.body_state(RMV.metal_body_config(; X0=0.3, phi0=0.2, T0=1300.0, flow=true))
    (; state, cfg, ws) = s
    (; core, groups) = state.markers
    Erebus.snapshot_step_start_inventories!(ws, state, cfg)
    names = (:n_rock_m, :v_metal_m, :XWsolidm, :XWsolidm0, :phim)
    held = map(name -> copy(getfield(core, name)), names)
    budget = state.accumulators.water_budget
    Erebus._keep_rock_before_exchange!(state, ws)
    foreach(name -> getfield(core, name) .*= 0.5, names)
    groups.metal.Xfe_bulk .*= 0.5
    state.accumulators.water_budget = (; budget..., new=7.0)
    Erebus._restore_rock_before_exchange!(state, cfg, ws)
    @test all(map((name, v) -> isequal(getfield(core, name), v), names, held))
    @test isequal(state.accumulators.water_budget, budget)
    rock = findall(<(3), core.tm)
    @test all(isapprox.(groups.metal.Xfe_bulk[rock], 0.2; atol=1.0e-15))
end

"""
Molten body with metal shares of 0 to 0.4 and porosities of 0.01 to 0.3, its dry solid shares and
the silicate mass of each marker [kg].
"""
function rmb_magma_ocean(; mode=:full)
    cfg = RMV.metal_body_config(; phi0=0.2, T0=1500.0, reaction=false)
    cfg = RMV.with_fields(
        cfg;
        volatiles=VolatilesConfig(; active=true),
        metal_partition=MetalPartitionConfig(; active=true),
        magma_degassing=MagmaOceanDegassingConfig(;
            active=true, degas_depth_fraction=0.3, F_melt_threshold=0.4
        ),
        output=RMV.with_fields(cfg.output; transfer_log_mode=mode),
    )
    s = RMV.body_state(cfg)
    (; state, coords) = s
    (; core, groups) = state.markers
    rock = findall(<(3), core.tm)
    groups.metal.Xfe_bulk[rock] .= 0.1 .* mod.(rock, 5)
    core.phim[rock] .= 0.01 .+ 0.29 .* mod.(7 .* rock, 11) ./ 10
    core.phinewm .= core.phim
    core.n_rock_m .= 0.0
    geo = cfg.geometry
    Erebus.fill_rock_amounts!(
        core,
        coords;
        spherical_flow=true,
        xcenter=geo.xcenter,
        ycenter=geo.ycenter,
        Xfe_bulk=groups.metal.Xfe_bulk,
    )
    core.tkm[rock] .= 1500.0 .+ 100.0 .* mod.(rock, 3)
    core.Fm[rock] .= 0.5 .+ 0.1 .* mod.(rock, 4)
    groups.volatiles.XCm[rock] .= 100.0 .* (1 .+ mod.(rock, 5))
    r = hypot.(core.xm .- geo.xcenter, core.ym .- geo.ycenter)
    zone = filter(m -> 0.3 * geo.rplanet <= r[m] <= geo.rplanet, rock)
    share = Erebus.dry_solid_shares(state.markers, coords; spherical_flow=true)
    silicate = cfg.materials.rhosolidm[1] * RMV.V_DRY .* core.n_rock_m
    return (; s..., rock, zone, share, silicate, area=Erebus.marker_area(coords))
end

@testset "The magma ocean weighs its silicate without the pores and the metal" begin
    b = rmb_magma_ocean()
    (; state, cfg, zone, silicate, share) = b
    (; core, groups) = state.markers
    geo, n = cfg.geometry, length(core.tm)
    melt = core.Fm[zone] .* silicate[zone]
    T = Erebus._compute_degas_zone_melt_temperature(
        state.markers,
        cfg,
        geo.xcenter,
        geo.ycenter,
        geo.rplanet,
        b.area,
        n;
        solid_share_m=share,
    )
    @test isapprox(T, sum(core.tkm[zone] .* melt) / sum(melt); rtol=1.0e-12)
    zone_sq = (0.3 * geo.rplanet)^2, geo.rplanet^2
    sums = Erebus._sum_degas_equilibrium_inventories(
        state.markers,
        cfg,
        geo.xcenter,
        geo.ycenter,
        zone_sq...,
        b.area,
        n;
        solid_share_m=share,
    )
    XC = groups.volatiles.XCm
    @test isapprox(sums.m_melt_tot, sum(melt); rtol=1.0e-12)
    @test isapprox(sums.m_C_melt, 1.0e-6 * sum(XC[zone] .* silicate[zone]); rtol=1.0e-12)
end

@testset "Rock that loses its last metal keeps its counted silicate mass" begin
    b = rmb_magma_ocean()
    (; state, coords, cfg, rock) = b
    (; core, groups) = state.markers
    geo, n = cfg.geometry, length(core.tm)
    # 20 % of pores, and metal in 1 marker only
    core.phim[rock] .= 0.2
    core.phinewm .= core.phim
    core.Fm[rock] .= 1.0
    groups.metal.Xfe_bulk[rock] .= 0.0
    groups.metal.Xfe_bulk[rock[end]] = 0.1
    core.n_rock_m .= 0.0
    Erebus.fill_rock_amounts!(
        core,
        coords;
        spherical_flow=true,
        xcenter=geo.xcenter,
        ycenter=geo.ycenter,
        Xfe_bulk=groups.metal.Xfe_bulk,
    )
    shares() = Erebus.dry_solid_shares(state.markers, coords; spherical_flow=true)
    # Molten rock, so the mass of the melt is the mass of the silicate
    counted() = Erebus._sum_degas_equilibrium_inventories(
        state.markers,
        cfg,
        geo.xcenter,
        geo.ycenter,
        0.0,
        Inf,
        b.area,
        n;
        solid_share_m=shares(),
    ).m_melt_tot
    with_metal = counted()
    @test any(>(0.0), core.v_metal_m)
    groups.metal.Xfe_bulk .= 0.0
    core.v_metal_m .= 0.0
    @test isapprox(counted(), with_metal; rtol=1.0e-12)
    M_rock_kg = Erebus.body_diagnostics(state, coords, cfg).M_rock_kg
    @test isapprox(counted(), M_rock_kg; rtol=1.0e-12)

    # A run without markers for metal weighs the gas that leaves its melt with the same mass
    XC = [core.tm[m] < 3 ? 1.0e3 : 0.0 for m in 1:n]
    before = copy(XC)
    degassed = Erebus.degas_magma_ocean_markers!(
        core.xm,
        core.ym,
        core.tm,
        core.tkm,
        core.Fm,
        core.Fm,
        zeros(n),
        XC,
        zeros(n),
        zeros(n),
        n,
        1.0e10,
        1.0e3,
        geo.rplanet,
        Erebus.MagmaOceanDegassingConfig(; active=true);
        xcenter=geo.xcenter,
        ycenter=geo.ycenter,
        w3d_m=core.w3d_m,
        rho_solid=cfg.materials.rhosolidm[1],
        marker_volume=b.area,
        Xfe_bulk=nothing,
        solid_share_m=shares(),
    )
    silicate = cfg.materials.rhosolidm[1] * RMV.V_DRY .* core.n_rock_m
    carbon = 1.0e-6 * sum(silicate .* (before .- XC))
    @test carbon > 1.0e-5 * sum(silicate)
    @test isapprox(degassed.dM_3D[:C], carbon; rtol=1.0e-9)
end

@testset "The log of an equilibrium magma ocean holds what the markers lose, $mode" for mode in
                                                                                        (
    :full, :summary
)
    b = rmb_magma_ocean(; mode)
    (; state, cfg, zone, silicate, share) = b
    core, vols = state.markers.core, state.markers.groups.volatiles
    geo = cfg.geometry
    carbon() = 1.0e-6 * sum(silicate .* vols.XCm)
    before, melt = carbon(), sum(core.Fm[zone] .* silicate[zone])
    # The melt keeps 40 % of the carbon
    solution = (;
        M_melt_H=0.0, M_melt_C=0.4 * before, M_graphite=0.0, M_melt_N=0.0, M_melt_S=0.0
    )
    empty!(state.transfers)
    Erebus._write_equilibrium_marker_volatiles!(
        state,
        cfg,
        solution,
        melt,
        (0.3 * geo.rplanet)^2,
        geo.rplanet^2,
        b.area,
        length(core.tm);
        solid_share_m=share,
    )
    lost = sum(r.dM3 for r in state.transfers if r.element === :C)
    @test lost > 0.3 * before
    @test isapprox(lost, before - carbon(); rtol=1.0e-10)
end

@testset "Graphite returns to the silicate of the markers that gave the carbon" begin
    b = rmb_magma_ocean()
    core, metal = b.state.markers.core, b.state.markers.groups.metal
    from = b.zone[1:7:end]
    records = [
        Erebus.TransferRecord(
            1, :degassing, :C, m, core.xm[m], core.ym[m], 2.0, 2.0 * core.w3d_m[m]
        ) for m in from
    ]
    total = sum(r.dM3 for r in records)
    sums(v) = Dict(:C => v)
    graphite = zeros(length(core.tm))
    rest = Erebus._return_precipitated_degas_graphite!(
        records,
        sums(2.0 * length(from)),
        sums(total),
        0.25 * total,
        total,
        b.cfg.materials.rhosolidm[1] * b.area,
        metal.Xfe_bulk,
        graphite,
        nothing,
        b.share,
    )
    @test isapprox(rest, 0.0; atol=1.0e-12)
    @test isapprox(sum(graphite .* b.silicate), 0.25 * total; rtol=1.0e-12)
    @test isapprox(sum(r.dM3 for r in records), 0.75 * total; rtol=1.0e-12)
end

@testset "The core and the minerals of a body count the metal of the markers" begin
    b = rmb_magma_ocean()
    (; state, coords, cfg, ws) = b
    core, acc = state.markers.core, state.accumulators
    # The body reaches a little farther, so that it holds the markers at its edge
    acc.rplanet *= 1.01
    rho = cfg.coreformation.rho_metal
    cfg = RMV.with_fields(cfg; hydrothermal=HydrothermalConfig(; active=true))
    mktempdir() do dir
        Erebus.advance_step_diagnostics!(state, coords, cfg, ws; output_path=dir)
    end
    @test isapprox(acc.core_budgets.M_total_metal, rho * sum(core.v_metal_m); rtol=1.0e-12)
    metal = state.markers.groups.metal
    none = zeros(length(core.tm))
    modes = Erebus.compute_regional_mineral_modes(
        core.xm,
        core.ym,
        core.tm,
        core.tkm,
        metal.Xfe_bulk,
        none,
        none,
        none,
        length(core.tm);
        coords,
        core.w3d_m,
        acc.rplanet,
        acc.xcenter,
        acc.ycenter,
        rho_metal=rho,
        solid_share_m=b.share,
    )
    @test isapprox(modes.M_total_metal, rho * sum(core.v_metal_m); rtol=1.0e-12)
end

@testset "Markers that share their rock count the volume of the core once" begin
    function core_radius(; split)
        s = RMV.body_state(RMV.metal_body_config(; flow=true, phi0=0.2, T0=1300.0))
        (; state, coords, cfg, ws) = s
        core, metal = state.markers.core, state.markers.groups.metal
        core.phinewm .= core.phim
        # The threshold lies below the metal of the rock, so that all rock is core
        part = RMV.with_fields(cfg.metal_partition; phi_core_threshold=0.1)
        cfg = RMV.with_fields(cfg; metal_partition=part)
        state.accumulators.rplanet *= 1.01
        whole = sum(core.w3d_m[core.tm .< 3]) * Erebus.marker_area(coords)
        if split
            pick = findall(<(3), core.tm)[1:2:end]
            core.n_rock_m[pick] ./= 2.0
            core.v_metal_m[pick] ./= 2.0
            for group in values(state.markers.groups), name in fieldnames(typeof(group))
                v = getfield(group, name)
                v isa Vector && append!(v, v[pick])
            end
            for name in fieldnames(typeof(core))
                v = getfield(core, name)
                v isa Vector && append!(v, v[pick])
            end
        end
        mktempdir() do dir
            Erebus.advance_step_diagnostics!(state, coords, cfg, ws; output_path=dir)
        end
        return state.accumulators.rcore, cbrt(3.0 * whole / (4.0 * pi))
    end
    r_core, r_rock = core_radius(; split=false)
    @test isapprox(r_core, r_rock; rtol=1.0e-10)
    @test isapprox(core_radius(; split=true)[1], r_rock; rtol=1.0e-10)
    budgets(; shares...) = Erebus.compute_core_volatile_budgets(
        [0.0, 1.0], zeros(2), [1, 1], [0.5, 0.5], fill(nothing, 4)..., 2; shares...
    )
    @test_throws DimensionMismatch budgets(; solid_share_m=[1.0])
    @test_throws DimensionMismatch budgets(; rock_share_m=[1.0])
    @test_throws DimensionMismatch Erebus.compute_regional_mineral_modes(
        [0.0, 1.0],
        zeros(2),
        [1, 1],
        [500.0, 500.0],
        [0.5, 0.5],
        fill(nothing, 3)...,
        2;
        solid_share_m=[1.0],
    )
end
