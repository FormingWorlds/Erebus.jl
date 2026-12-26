using Test
using Erebus

isdefined(@__MODULE__, :RockWithMetalValidation) ||
    include(joinpath(@__DIR__, "..", "benchmarks", "validation_rock_with_metal.jl"))

const RMV = RockWithMetalValidation

@testset "Rock without metal keeps its properties to the last bit" begin
    # 3 W/(m K) comes back exactly also from the mixing formula, 2.7 W/(m K) does not
    for k_silicate in (2.7, 3.0),
        X in (0.0, 0.4, 1.0), phi in (1.0e-6, 0.2),
        T in (200.0, 400.0)

        for on in (false, true)
            options = (; k_silicate, coreformation_active=on, hrsolid=[1.0e-7, 1.0e-7, 0.0])
            properties(x; kwargs...) = RMV.marker_properties(
                x, X, phi, T; hrmetalm=[2.0e-7, 2.0e-7, 0.0], options..., kwargs...
            )
            bare(; kwargs...) =
                RMV.marker_properties(nothing, X, phi, T; options..., kwargs...)
            # A run with metal counts the volume of hydrated silicate, as a run with reactions
            @test properties(0.0; reaction_active=true) === bare(; reaction_active=true)
            @test properties(0.0) === bare(; reaction_active=true)
            iszero(X) && @test properties(0.0) === bare()
            # The heat has no jump at the first trace of metal
            @test isapprox(properties(1.0e-9).hr, properties(0.0).hr; rtol=1.0e-7)
        end
    end
    @test metal_blended_conductivity(2.7, 40.0, 0.0) === 2.7
    @test metal_blended_conductivity(2.7, 40.0, 1.0) === 40.0
end

@testset "Conductivity of a mixture of silicate and metal" begin
    rule(f) = metal_blended_conductivity(RMV.HENKE_K_SILICATE, RMV.HENKE_K_METAL, f)
    @testset "published values" begin
        @test isapprox(rule.(RMV.HENKE_SHARE), RMV.HENKE_RULE; atol=1.0e-3)
        @test isapprox(rule(0.2), RMV.HENKE_NUMERICAL[1]; rtol=0.05)
        @test isapprox(rule(0.4), RMV.HENKE_NUMERICAL[2]; rtol=0.05)
        # Parallel plates lie outside this limit
        plates = metal_blended_conductivity(
            RMV.HENKE_K_SILICATE, RMV.HENKE_K_METAL, 0.2; mode=:arithmetic
        )
        @test plates > 1.3 * RMV.HENKE_NUMERICAL[1]
    end
    @testset "root of the implicit rule" begin
        for f in (1.0e-9, 0.05, 0.146, 0.2, 0.5, 0.9, 1.0 - 1.0e-9)
            k = metal_blended_conductivity(3.0, 40.0, f)
            @test isapprox(k, RMV.bruggeman((3.0, 40.0), (1.0 - f, f)); rtol=1.0e-10)
        end
        @test isapprox(metal_blended_conductivity(3.0, 40.0, 0.2), 5.34; atol=5.0e-3)
        # The metal of the model conducts 30 W/(m K)
        k_metal = CoreFormationConfig().k_metal
        @test isapprox(k_metal, RMV.K_METAL; rtol=1.0e-12)
        @test isapprox(metal_blended_conductivity(3.0, k_metal, 0.2), 5.04; atol=5.0e-3)
    end
    @testset "bounds of Hashin and Shtrikman" begin
        for f in 0.02:0.02:0.98
            low, high = RMV.hashin_shtrikman(3.0, 40.0, f)
            @test low < metal_blended_conductivity(3.0, 40.0, f) < high
        end
        _, high = RMV.hashin_shtrikman(3.0, 40.0, 0.2)
        @test metal_blended_conductivity(3.0, 40.0, 0.2; mode=:arithmetic) > high
    end
end

@testset "Conductivity of chondrites from their minerals" begin
    rule(mode) = (a, b, x) -> metal_blended_conductivity(a, b, x; mode)
    @testset "silicate and metal first, then the pores, $class" for class in (:H, :L)
        (; k, f) = RMV.HENKE_ROCK[class]
        k_pores, share = RMV.HENKE_K_PORES, collect(f ./ sum(f))
        silicate = RMV.bruggeman(k[1:5], share[1:5] ./ sum(share[1:5]))
        numerical = RMV.HENKE_ROCK_NUMERICAL[class]
        off(k_rock) = maximum(abs, k_rock.(RMV.HENKE_POROSITY) ./ numerical .- 1.0)
        source(phi) = RMV.conductivity_of_minerals(rule(:bruggeman), k, f; k_pores, phi)
        at_once(phi) = RMV.bruggeman((k..., k_pores), [share .* (1.0 - phi); phi])
        # The metal comes last, with its share of the rock with pores
        function pores_first(phi)
            metal = (1.0 - phi) * share[6]
            porous = Erebus.ktotal(silicate, k_pores, phi / (1.0 - metal))
            return rule(:bruggeman)(porous, k[6], metal)
        end
        @test off(source) < 0.02
        # Distance of the other 2 orders for the same rock
        @test isapprox(off(at_once), (H=0.0633, L=0.0366)[class]; atol=1.0e-4)
        @test isapprox(off(pores_first), (H=0.0998, L=0.0486)[class]; atol=1.0e-4)
    end
    @testset "measured stones without their pores, $class" for class in (:H, :L)
        (; k, f) = RMV.HENKE_ROCK[class]
        rock(mode) = RMV.conductivity_of_minerals(rule(mode), k, f)
        fit, error_of_fit = RMV.HENKE_STONES
        @test isapprox(rock(:bruggeman), fit; atol=error_of_fit)
        # 4 % of metal in an L chondrite is too little to tell parallel plates apart
        class === :H && @test rock(:arithmetic) > fit + 2.0 * error_of_fit
    end
end

@testset "Shares of silicate, metal and pores" begin
    @testset "x = $x, X = $X, porosity $phi" for x in (0.05, 0.2, 0.6, 1.0),
        X in (0.0, 0.5, 1.0),
        phi in (0.0, 0.2, 0.9)

        p = RMV.parts(x, X, phi)
        m = Erebus.present_metal_share(x, X)
        @test isapprox((1.0 - phi) * m, p.metal / p.total; atol=1.0e-14)
        @test isapprox((1.0 - phi) * (1.0 - m), p.silicate / p.total; atol=1.0e-14)
    end
    @test isapprox(Erebus.present_metal_share(0.2, 0.0), 0.2; atol=1.0e-15)
    @test isapprox(Erebus.present_metal_share(0.2, 1.0), 0.146; atol=5.0e-4)
    for bad in (-0.1, 1.1, NaN)
        @test_throws DomainError Erebus.present_metal_share(bad, 0.0)
        @test_throws DomainError Erebus.metal_molar_volume(bad)
        @test_throws DomainError Erebus.present_metal_share(0.2, bad)
    end
end

@testset "Rock with metal, x = $x, X = $X, porosity $phi" for x in (0.2, 0.6, 1.0),
    X in (0.0, 0.5, 1.0),
    phi in (1.0e-6, 0.2)

    T = 400.0
    p = RMV.parts(x, X, phi)
    C = (RMV.CP_SILICATE * p.silicate + RMV.CP_METAL * p.metal) / p.solid
    k_solid = RMV.bruggeman((3.0, RMV.K_METAL), (p.silicate, p.metal) ./ p.solid)
    k_water, C_water = Erebus.compute_kfluidm(T, 9), Erebus.compute_rhocpfluidm(T, 9)
    for on in (false, true)
        r = RMV.marker_properties(x, X, phi, T; coreformation_active=on)
        @test isapprox(r.rho, (p.mass + p.pores * 1000.0) / p.total; rtol=1.0e-12)
        @test isapprox(r.rhocp, (1.0 - phi) * C + phi * C_water; rtol=1.0e-12)
        # The pores come after the mixing of silicate and metal
        k = RMV.bruggeman((k_solid, k_water), (1.0 - phi, phi))
        @test isapprox(r.k, k; rtol=1.0e-10)
    end
end

@testset "Rock with 20 % of metal in numbers" begin
    rho(X) = RMV.marker_properties(0.2, X, 1.0e-6, 400.0).rho
    @test isapprox(rho(0.0), 3780.0; rtol=1.0e-5)
    @test isapprox(rho(1.0), 3053.28; rtol=1.0e-5)
    @test isapprox(metal_blended_conductivity(3.0, 40.0, 0.2), 5.34; atol=5.0e-3)
end

@testset "Dry pores take silicate and metal in the same share" begin
    x, phi = 0.2, 0.3
    options = (; phi_dry=[phi], hrsolid=[1.0, 1.0, 0.0], hrmetalm=[3.0, 3.0, 0.0])
    for on in (false, true)
        r = RMV.marker_properties(
            x, 0.0, 1.0e-4, 400.0; coreformation_active=on, options...
        )
        @test isapprox(r.rho, 0.7 * RMV.parts(x, 0.0, 0.0).mass; rtol=1.0e-12)
        @test isapprox(
            r.k,
            Erebus.k_porous(RMV.bruggeman((3.0, RMV.K_METAL), (0.8, 0.2)), phi);
            rtol=1.0e-10,
        )
        @test isapprox(r.hr, 0.7 * (0.8 * 1.0 + 0.2 * 3.0); rtol=1.0e-12)
    end
end

@testset "Only the silicate reacts, X from $X0, pores $phi0, coupling $coupling" for (
        X0, phi0, T
    ) in (
        (0.0, 0.3, 400.0), (0.0, 0.5, 400.0), (0.3, 0.4, 400.0), (1.0, 0.1, 800.0)
    ),
    coupling in (true, false)

    for x in (0.0, 0.05, 0.2, 0.6)
        r = RMV.react_parcel(x, X0, phi0, T; coupling)
        a, b = RMV.parts(x, X0, phi0), RMV.parts(x, r.X, 0.0)
        freed = a.n * (X0 - r.X) * RMV.V_WATER
        pores = a.pores + freed
        V1 = b.solid + pores
        @test abs(r.X - X0) > 0.1 * max(X0, 0.5)
        @test isapprox(r.phi, pores / V1; rtol=1.0e-10)
        @test isapprox(r.water * V1, freed; rtol=1.0e-10)
        growth = coupling ? b.solid - a.solid : V1 - a.total
        @test isapprox(r.solid * V1, growth; rtol=1.0e-9)
        # The hydration gives the heat of the bound water: delta_H is negative for it
        heat = a.n * (r.X - X0) * abs(ReactionConfig().delta_H)
        @test isapprox(r.heat * V1, heat; rtol=1.0e-6)
    end
end

@testset "Full hydration binds the water of the silicate only" begin
    # Twice the water that the silicate can bind
    dry = RMV.parts(0.2, 0.0, 0.0)
    pores = 2.0 * dry.n * RMV.V_WATER
    phi0 = pores / (1.0 + pores)
    r = RMV.react_parcel(0.2, 0.0, phi0, 400.0; dt=1.0e14)
    bound = dry.n * r.X * RMV.M_WATER
    @test isapprox(r.X, 1.0; atol=1.0e-3)
    @test isapprox(bound / r.X, 396.33; atol=0.01)
    V1 = RMV.parts(0.2, r.X, 0.0).solid + pores - dry.n * r.X * RMV.V_WATER
    @test isapprox(-r.water * V1 * 1000.0, bound; rtol=1.0e-10)
end

@testset "Decay heat of 1 parcel" begin
    phi = 0.2
    hs, hm, none = [1.3e-7, 1.3e-7, 0.0], [4.1e-7, 4.1e-7, 0.0], [0.0, 0.0, 0.0]
    for X in (0.0, 0.5, 1.0), x in (0.2, 0.6)
        p = RMV.parts(x, X, phi)
        options = (; reaction_active=true)
        al = RMV.marker_properties(x, X, phi, 400.0; hrsolid=hs, hrmetalm=none, options...)
        fe = RMV.marker_properties(x, X, phi, 400.0; hrsolid=none, hrmetalm=hm, options...)
        # 1 m^3 of dry solid holds (1 - x) of silicate and x of metal, whatever the water does
        @test isapprox(al.hr * p.total, (1.0 - x) * hs[1]; rtol=1.0e-12)
        @test isapprox(fe.hr * p.total, x * hm[1]; rtol=1.0e-12)
        hr = [0.0]
        Erebus._populate_marker_radiogenic_heating!(
            hr,
            [1],
            [phi],
            [X],
            Erebus.SVector{3}(hs),
            Erebus.SVector{3}(none),
            Erebus.SVector{3}(hm);
            Xfe_bulk=[x],
            rhosolidm=Erebus.SVector(3300.0, 3300.0, 1.0),
            rho_metal=5450.0,
            reaction_active=true,
        )
        @test isapprox(hr[1], al.hr + fe.hr; rtol=1.0e-12)
    end
end

@testset "The metal takes its heat of fusion once" begin
    x, L, width, T0 = 0.2, 2.7e5, 50.0, 1213.0
    T = range(T0 - 20.0, T0 + width + 20.0; length=200_001)
    options = (; coreformation_active=true, L_metal_val=L, dT_metal_val=width)
    for phi in (1.0e-6, 0.2)
        C(t) = RMV.marker_properties(x, 0.0, phi, t; options...).rhocp
        cold = C(T0 - 20.0)
        heat = sum(C, (T[1:(end - 1)] .+ T[2:end]) ./ 2) * step(T) - cold * (T[end] - T[1])
        p = RMV.parts(x, 0.0, phi)
        @test isapprox(heat * p.total, x * RMV.RHO_METAL * L; rtol=2.0e-5)
        # The heat stands in the solid without pores, where 1 m^3 holds 0.2 m^3 of metal
        phi < 0.1 && @test isapprox(heat, 0.2 * 5700.0 * 2.7e5; rtol=1.0e-4)
    end
end

@testset "Markers hold the amount of metal of their share" begin
    s = RMV.body_state(RMV.metal_body_config(; X0=0.3, phi0=0.2))
    core, metal = s.state.markers.core, s.state.markers.groups.metal
    rock = findall(<(3), core.tm)
    m = rock[argmax(core.w3d_m[rock])]
    V = Erebus.marker_area(s.coords) * core.w3d_m[m]
    p = RMV.parts(0.2, 0.3, 0.2)
    @test isapprox(core.n_rock_m[m], p.n * V / p.total; rtol=1.0e-12)
    @test isapprox(core.v_metal_m[m], p.metal * V / p.total; rtol=1.0e-12)
    @test all(isapprox.(metal.Xfe_bulk[rock], 0.2; atol=1.0e-15))
    pores = Erebus.marker_pore_volume(core.n_rock_m[m], 0.3, 0.2, core.v_metal_m[m])
    @test isapprox(pores, 0.2 * V; rtol=1.0e-12)
    @test all(iszero, core.v_metal_m[core.tm .>= 3])
end

@testset "Heated rock whose metal melts" begin
    r = RMV.melting_metal()
    # The 2 steps across the limits of the melting range take the heat capacity at their start
    edges = RMV.heat_of_step_edges(r.T)
    heat = RMV.heat_of_rock.(r.T) .- edges
    fusion = 0.8 * 0.2 * RMV.RHO_METAL * 2.7e5
    @test first(r.T) < 1213.0 && last(r.T) > 1263.0
    @test maximum(abs, heat .- r.Q) < 1.0e-6 * r.Q[end]
    # The metal as a share of the rock with its pores would take 1.25 times the heat of fusion
    @test 0.25 * fusion > 1.0e-2 * r.Q[end]
end

@testset "Sphere with decay heat against a 1-D model" begin
    steps = (4, 20, 40)
    reference = RMV.heated_sphere(steps)
    function errors(Nx)
        s = RMV.run_sphere(Nx, steps)
        T = RMV.on_radii(reference, s.r)
        rise = vec(maximum(T; dims=1)) .- RMV.SPHERE.T
        peak = vec(maximum(s.T; dims=1) .- maximum(T; dims=1)) ./ rise
        profile = sqrt.(vec(sum(abs2, s.T .- T; dims=1)) ./ length(s.r)) ./ rise
        return (; peak, profile)
    end
    coarse, fine = errors(33), errors(65)
    @test maximum(abs, fine.peak) < 0.01
    @test maximum(fine.profile) < 0.02
    @test all(fine.profile .< 0.7 .* coarse.profile)
    # Parallel layers of metal conduct more: their peak lies outside the limit of 1 % above
    layers = RMV.heated_sphere(steps; conductivity=(k, f) -> sum(k .* f))
    rise = maximum(reference.T[:, 3]) - RMV.SPHERE.T
    @test maximum(layers.T[:, 3]) < maximum(reference.T[:, 3]) - 0.015 * rise
    shells = RMV.heated_sphere(steps; shells=200)
    @test isapprox(shells.T[1, 3], reference.T[1, 3]; atol=1.0e-3 * rise)
end

@testset "Reaction and flow keep metal, silicate and water" begin
    s = RMV.body_state(RMV.metal_body_config(; X0=0.0, phi0=0.2, T0=300.0))
    a = RMV.amounts(s)
    for _ in 1:2
        RMV.body_step!(s, 1000.0 * RMV.YEAR_S)
    end
    b = RMV.amounts(s)
    @test b.bound > 1.0e-4 * b.silicate
    @test isapprox(b.metal, a.metal; rtol=1.0e-12)
    @test isapprox(b.silicate, a.silicate; rtol=1.0e-12)
    @test isapprox(b.bound + b.pores / RMV.V_WATER, a.pores / RMV.V_WATER; rtol=1.0e-10)
end

@testset "Markers without metal beside markers with metal" begin
    function first_properties(x; mixed)
        s = RMV.body_state(RMV.metal_body_config(; x, flow=true, X0=0.3, phi0=0.2))
        (; state, coords, ws, cfg) = s
        core, metal = state.markers.core, state.markers.groups.metal
        rock = findall(<(3), core.tm)
        if mixed
            metal.Xfe_bulk[rock[1:2:end]] .= 0.0
            Erebus.trade_silicate_for_metal!(core, metal.Xfe_bulk)
        end
        # Metal that becomes silicate changes the hydrated fraction and rounds the porosity
        core.XWsolidm[rock] .= 0.3
        core.phim[rock] .= 0.2
        core.XWsolidm0 .= core.XWsolidm
        state.dt = 1000.0 * RMV.YEAR_S
        Erebus.radiogenic_heating!(state, coords, cfg)
        Erebus.interpolate_markers_to_grid!(
            state,
            coords,
            cfg;
            p2m_workspace=ws.p2m,
            thread_buffers=ws.thread_buffers,
            interp_arrays=ws.interp_arrays,
            rock_sums=ws.rock_sums,
        )
        return core, rock
    end
    bare, rock = first_properties(0.0; mixed=false)
    beside, _ = first_properties(0.2; mixed=true)
    free, full = rock[1:2:end], rock[2:2:end]
    for name in (:rhototalm, :rhocptotalm, :ktotalm)
        a, b = getfield(bare, name), getfield(beside, name)
        @test isequal(a[free], b[free])
        @test all(b[full] .> 1.01 .* a[full])
    end
end

@testset "Metal at the surface and in the start pressure of a body" begin
    cfg = RMV.metal_body_config(; X0=0.0, phi0=0.2)
    s = RMV.body_state(cfg)
    core, geo = s.state.markers.core, cfg.geometry
    p = RMV.parts(0.2, 0.0, 0.2)
    rho = p.mass / p.total
    rock = findall(<(3), core.tm)
    depth_sq = [
        geo.rplanet^2 - (core.xm[m] - geo.xcenter)^2 - (core.ym[m] - geo.ycenter)^2 for
        m in rock
    ]
    P(m) = core.pfm0[m]
    slope = Erebus.G_GRAV * pi * rho^2
    load = maximum(P.(rock)) - minimum(P.(rock))
    share = load / (slope * (maximum(depth_sq) - minimum(depth_sq)))
    # The gravity of the enclosed mass of a sphere is 2/3 of this slope
    @test isapprox(share, 2.0 / 3.0; rtol=1.0e-9)
    @test minimum(depth_sq) >= -1.0e-6 * geo.rplanet^2

    coords = s.coords
    K = 7.0
    faces(; kw...) = begin
        KX, KY = fill(K, coords.Ny1, coords.Nx1), fill(K, coords.Ny1, coords.Nx1)
        Erebus.apply_radiative_surface_boundary!(
            KX,
            KY,
            fill(300.0, coords.Ny1, coords.Nx1),
            coords,
            geo.rplanet,
            geo.xcenter,
            geo.ycenter,
            170.0;
            kw...,
        )
        return KX
    end
    m = Erebus.present_metal_share(0.2, 0.5)
    k_silicate = Erebus.compute_ksolidm(300.0, 1)
    k_solid = RMV.bruggeman((k_silicate, RMV.K_METAL), (1.0 - m, m))
    with_metal = faces(; phi_fe=m, k_metal=RMV.K_METAL)
    by_hand = faces(; k_rock=k_solid)
    changed = findall(!isapprox(K), by_hand)
    @test length(changed) > 4
    @test isapprox(with_metal[changed], by_hand[changed]; rtol=1.0e-12)
end

@testset "Rock with metal needs valid metal properties, $field" for (field, value) in (
    (:Xfe_bulk, 1.2),
    (:k_metal, 0.0),
    (:rhocp_metal, -1.0),
    (:rho_metal_solid, NaN),
    (:rho_metal, -1.0),
)
    cfg = SimulationConfig(; thermodynamics=ThermalConfig(; hr_fe=true))
    bad = RMV.with_fields(
        cfg; coreformation=RMV.with_fields(cfg.coreformation; (field => value,)...)
    )
    @test Erebus.validate_config(cfg) === nothing
    @test_throws ArgumentError Erebus.validate_config(bad)
    # Without metal in the rock the field is not used
    off = RMV.with_fields(
        bad; thermodynamics=RMV.with_fields(bad.thermodynamics; hr_fe=false)
    )
    @test Erebus.validate_config(off) === nothing
end
