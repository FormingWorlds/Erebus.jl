using Test
using Erebus

include(joinpath(@__DIR__, "..", "benchmarks", "validation_serpentine.jl"))
using .SerpentineValidation:
    SERPENTINE_ROOTS, SERPENTINE_SLOPES, column_reaction, mineral_reaction
isdefined(@__MODULE__, :IceMeltingValidation) ||
    include(joinpath(@__DIR__, "..", "benchmarks", "validation_ice_melting.jl"))
isdefined(@__MODULE__, :PoreHeatValidation) ||
    include(joinpath(@__DIR__, "..", "benchmarks", "validation_pore_heat.jl"))
include(joinpath(@__DIR__, "..", "benchmarks", "validation_serpentine_bodies.jl"))
using .SerpentineBodies: body_1d, body_config, body_measures, sample_body

@testset "Serpentine equilibrium and reaction heat" begin
    @testset "The entropy cannot put the univariant transition outside 400 to 900 K" begin
        for t in (399.99, 400.0, 400.01, 899.99, 900.0, 900.01)
            r = Erebus.ReactionConfig(; delta_H=60t - 1e6 * Erebus.ΔVWD)
            cfg = Erebus.SimulationConfig(; reaction=r)
            if 400 <= t <= 900
                @test isnothing(Erebus.validate_config(cfg))
            else
                @test_throws ArgumentError Erebus.validate_config(cfg)
            end
        end
        @test Erebus.ReactionConfig().equilibrium_mode === :univariant
        @test_throws ArgumentError Erebus._check_boiling_available(
            Erebus.SimulationConfig(;
                reaction=Erebus.ReactionConfig(; delta_H_liquid=40000.0)
            ),
        )
    end
    @testset "Liquid heat in a file without boiling" begin
        cfg = Erebus.load_config("""
        [reaction]
        equilibrium_mode = "mineral_data"
        delta_H = 75000.0
        delta_H_liquid = 40000.0
        [thermodynamics]
        surface_temperature = "insulated"
        """)
        @test isnothing(Erebus._check_boiling_available(cfg))
        @test cfg.reaction.equilibrium_mode === :mineral_data
        mktempdir() do dir
            file = joinpath(dir, "mineral.toml")
            Erebus.save_config(file, cfg)
            r = Erebus.load_config(file).reaction
            @test isapprox(r.delta_H_liquid, 40000.0; atol=0.0)
            @test isapprox(r.delta_H, 75000.0; atol=0.0)
            @test r.equilibrium_mode === :mineral_data
        end
        @test_throws ArgumentError Erebus._check_boiling_available(
            Erebus.SimulationConfig(;
                reaction=cfg.reaction, boiling=Erebus.BoilingConfig(; mode=:rock_pressure)
            ),
        )
    end
    @testset "Gibbs roots and the two ends of the pressure table" begin
        temp = Erebus.serpentine_temperature
        for (p, t) in SERPENTINE_ROOTS
            @test isapprox(temp(p), t; atol=0.6)
            @test temp(p) > temp(p/2)
            @test 400 < temp(p) < 720
        end
        @test isapprox(temp(0.0), temp(1e3); atol=0.0, rtol=0.0)
        @test isapprox(temp(10.0), temp(1e3); atol=0.0, rtol=0.0)
        @test isapprox(temp(2e8), temp(1e8); atol=0.0, rtol=0.0)
        @test isapprox(temp(1e3), 406.508; atol=0.001)
        @test isapprox(temp(1e8), 711.959; atol=0.001)
        @test isapprox(temp(24484367.46822229), 686.75983659; atol=1e-6)
        @test isapprox(temp(40842386.52674518), 697.92536589; atol=1e-6)
        @test isapprox(
            temp(sqrt(1e6 * 1e6 * 10^(1/6))), (temp(1e6)+temp(1e6*10^(1/6)))/2; atol=1e-10
        )
        for bad in (NaN, Inf, -Inf, -1.0)
            @test_throws DomainError temp(bad)
        end
    end
    @testset "Clapeyron slope at every midpoint in log pressure" begin
        for (p, slope) in SERPENTINE_SLOPES
            temp=Erebus.serpentine_temperature
            measured=(temp(p*exp(0.001))-temp(p*exp(-0.001)))/0.002
            @test abs(measured/slope-1)<0.01
            @test temp(p*exp(0.001))>temp(p)
        end
    end
    @testset "The equilibrium constant crosses unity at the mineral temperature" begin
        for cfg in (mineral_reaction(), mineral_reaction(; delta_S=100.0))
            p = 1e6
            t = 570.6209220533777
            k(T) = Erebus.compute_reaction_constant(T, p, 0.0; cfg)
            @test isapprox(k(t), 1; atol=1e-8)
            @test isapprox(log(k(t+5)), 2; atol=1e-8)
            @test isapprox(log(k(t-5)), -2; atol=1e-8)
            @test abs(Erebus.compute_gibbs_free_energy(t, p, 0.5, 0.5, 1.0, 2.0; cfg)) <
                1e-6
            @test_throws DomainError k(NaN)
            @test_throws DomainError Erebus.compute_reaction_constant(t, -1.0, 0.0; cfg)
        end
    end
    @testset "Heat in liquid water and the heat when the key is absent" begin
        for (cfg, heat) in (
            (mineral_reaction(), 40000.0), (mineral_reaction(; delta_H_liquid=NaN), 75000.0)
        )
            h = Erebus.compute_relative_enthalpy(1.0, 1.0; cfg)
            @test isapprox(-h*0.138015, heat; rtol=1e-12)
            c = Erebus._marker_reaction_heat_capacity(
                570.6209220533777, 1e6, 0.5, 0.5, 0.5, 0.9, 1.0, 1.0, 1.0, 1, 1e-4, cfg
            )
            @test isapprox(c, heat/10; rtol=1e-12)
            # The wet fraction falls by 0.8, 10 K above equilibrium with a width of 10 K
            c = Erebus._marker_reaction_heat_capacity(
                580.6209220533777, 1e6, 0.9, 1e-4, 0.1, 0.9, 1.0, 1.0, 1.0, 1, 1e-4, cfg
            )
            @test isapprox(c, 0.8*heat/(10+10); rtol=1e-12)
        end
    end
end

@testset "Water in a sealed sample of silicate" begin
    @testset "The reaction needs a pressure for every marker" begin
        @test_throws ArgumentError column_reaction(570.0, 1e6, 0.3, 0.2; pressure=nothing)
        @test_throws DimensionMismatch column_reaction(
            570.0, 1e6, 0.3, 0.2; pressure=Float64[]
        )
        @test_throws DomainError column_reaction(570.0, NaN, 0.3, 0.2)
    end
    @testset "Pore ice blocks hydration" begin
        r = column_reaction(274.0, 1e6, 0.0, 0.2)
        @test iszero(r.wet)
        @test iszero(r.heat)
    end
    @testset "Calorimeter at 1 MPa, start at $start K" for (start, target, water) in (
        (280.0, 414.5016782512, 0.5043812934419957),
        (480.0, 572.2147449103, 0.3458052934137008),
    )
        # The calorimeter absorbs 150 J/K per mole of dry silicate. Balance the heat
        # from the marker against the sensible heat, with no external heat supply.
        lo, hi=start, 800.0
        for _ in 1:55
            T=(lo+hi)/2
            trial=column_reaction(T, 1e6, 0.0, 0.2; years=1e6)
            if trial.heat > 150*(T-start)
                lo=T
            else
                hi=T
            end
        end
        r=column_reaction(hi, 1e6, 0.0, 0.2; years=1e6)
        @test isapprox(hi, target; atol=0.01)
        @test isapprox(r.wet, water; atol=1e-12)
        @test isapprox(150*(hi-start), 40000*r.wet; rtol=1e-6)
        @test start < hi < 600
    end

    @testset "Half hydration on heating and cooling at $p Pa" for (p, t) in (
        (1e6, 570.6), (2.8e6, 606.6)
    )
        wet, phi=0.0, 0.4
        for temperatures in (540.0:1.0:640.0, 639.0:-1.0:540.0)
            up=step(temperatures)>0
            crossings=Float64[]
            for T in temperatures
                r=column_reaction(T, p, wet, phi)
                @test isapprox(r.pore, -1e6; atol=1e-8)
                @test isapprox(r.heat, 40000*(r.wet-wet); atol=1e-7)
                if up ? wet>=0.5>r.wet : wet<=0.5<r.wet
                    push!(crossings, T)
                end
                wet, phi=r.wet, r.phi
            end
            @test length(crossings)==1
            @test isapprox(only(crossings), t; atol=1)
            @test up ? wet<0.01 : wet>0.99
        end
        @test 0.99<wet<=1.0
    end
end

@testset "Hydrostatic pressure of a sphere with core density $inner kg/m³" for inner in (
    3000.0, 7000.0
)
    R = 50000.0
    a = R/2
    rho = 3000.0
    factor = 4pi*6.67430e-11/3
    # In the mantle, add the field of the excess core mass to that of a uniform sphere.
    shell = factor*rho*(rho*(R^2-a^2)/2 + (inner-rho)*a^3*(1/a-1/R))
    expected = [shell+factor*inner^2*a^2/2, shell]
    # Sample the centre of a marker cell, both face centres and a corner.
    # A shift changes which markers fall inside the core and the outer surface.
    errors = Vector{Float64}[]
    for n in (65, 129)
        coords=GridCoordinates(n, n)
        x=repeat(coords.xxm; inner=length(coords.yym))
        y=repeat(coords.yym; outer=length(coords.xxm))
        worst = zeros(2)
        for dx in (0.0, coords.dxm/2), dy in (0.0, coords.dym/2)
            xc, yc = coords.xcenter+dx, coords.ycenter+dy
            radius=hypot.(x .- xc, y .- yc)
            tm=ifelse.(radius .<= R, 1, 3)
            density=ifelse.(radius .<= a, inner, rho)
            profile=Erebus.rock_pressure_profile(
                x,
                y,
                density,
                tm,
                coords;
                rplanet=R,
                psurface=1000.0,
                xcenter=xc,
                ycenter=yc,
            )
            values=[Erebus.rock_pressure_at(profile, r) for r in (0.0, a, R, 2R)]
            @test values[1] > values[2] > values[3]
            @test abs(values[1]-1000-expected[1]/2)>0.4*expected[1]
            @test 1e6<values[2]<1e8
            @test isapprox(values[3:4], fill(1000.0, 2); atol=1e-8)
            @test_throws DomainError Erebus.rock_pressure_at(profile, NaN)
            worst = max.(worst, abs.((values[1:2] .- 1000) ./ expected .- 1))
        end
        push!(errors, worst)
    end
    @test maximum(last(errors)) < (inner>rho ? 0.02 : 0.01)
    @test all(last(errors) .< first(errors))
end

@testset "Empty shells, surface pressure and rock outside the nominal radius" begin
    coords=GridCoordinates(5, 5)
    x=[coords.xcenter + 50000.0]
    y=[coords.ycenter]
    profile(tm) = Erebus.rock_pressure_profile(
        x, y, [3000.0], [tm], coords; rplanet=25000.0, psurface=1000.0
    )
    air=profile(3)
    shell=profile(1)
    # The sole marker lies on the outer face. The empty interior takes the same
    # mean density at every radius, so gravity is linear and pressure is quadratic.
    R = 50000.0
    mass = 2R * coords.dxm * coords.dym * 3000.0
    central = 3 * 6.67430e-11 * mass^2 / (8pi * R^4)
    @test isapprox(Erebus.rock_pressure_at(shell, 0.0) - 1000, central; rtol=1e-12)
    @test isapprox(Erebus.rock_pressure_at(shell, R/2) - 1000, 0.75 * central; rtol=1e-12)
    @test isapprox(Erebus.rock_pressure_at(air, 0.0), 1000.0; atol=0.0)
    @test isapprox(Erebus.rock_pressure_at(shell, 50000.0), 1000.0; atol=0.0)
    @test Erebus.rock_pressure_at(shell, 25000.0)>Erebus.rock_pressure_at(air, 25000.0)
    @test_throws DomainError Erebus.rock_pressure_at(air, -1.0)
    @test_throws DomainError Erebus.rock_pressure_profile(
        x, y, [3000.0], [1], coords; rplanet=25000.0, psurface=NaN
    )
end

@testset "Rock pressure for fixed and growing wet spheres" for grow in (false, true)
    R = grow ? 25000.0 : 10000.0
    cfg = Erebus.override_config(
        Erebus.load_config(
            joinpath(@__DIR__, "..", "configs", "hydrothermal_reaction_on_32.toml")
        ),
        Dict{String,Any}(
            "geometry.rplanet"=>R,
            "geometry.rcrust"=>R,
            "geometry.spherical_metric"=>true,
            "geometry.spherical_flow"=>true,
            "geometry.gravity_mode"=>grow ? "enclosed_mass" : "poisson2d",
            "thermodynamics.surface_temperature"=>grow ? "sticky_air" : "fixed",
            "thermodynamics.pore_properties"=>"temperature",
            "thermodynamics.ice_latent_heat"=>true,
            "reaction.equilibrium_mode"=>"mineral_data",
            "reaction.delta_H"=>75000.0,
            "reaction.delta_H_liquid"=>40000.0,
            "reaction.hydration_mode"=>3,
            "reaction.fluid_overpressure_coupling"=>false,
            "coreformation.Xfe_bulk"=>0.2,
            "accretion.active"=>grow,
            "accretion.mode"=>"linear_radius",
            "accretion.R_initial"=>R,
            "accretion.R_target"=>50000.0,
            "accretion.t_duration_myr"=>0.5,
            "accretion.t_start_myr"=>1.5,
            "accretion.dR_dt_constant"=>25000.0/(500000*31557600),
            "solver.randomize_composition"=>false,
            "output.mode"=>"snapshots",
        ),
    )
    mktempdir() do dir
        state, coords, ws, io, step=Erebus.init_simulation(cfg; output_path=dir)
        try
            core=state.markers.core
            Erebus.interpolate_markers_to_grid!(
                state, coords, cfg; interp_arrays=ws.interp_arrays
            )
            rock=findall(<(3), core.tm)
            pressure=Erebus.marker_rock_pressure(state, coords, cfg)
            @test all(isfinite, pressure[rock])
            # Rock whose pores hold water, 20% of the volume at the start
            density(phi) = 3300.0 * (1 - phi) + 1000.0 * phi
            weight(r) = (2pi/3) * Erebus.G * density(0.2)^2 * (R^2 - r^2)
            r = hypot.(core.xm .- coords.xcenter, core.ym .- coords.ycenter)[rock]
            above = pressure[rock] .- cfg.geometry.psurface
            error = maximum(abs, above .- max.(weight.(r), 0.0)) / weight(0.0)
            @test error < (grow ? 0.01 : 0.04)
            fill!(state.grids.pf, -1e6)
            fill!(state.grids.tk2, grow ? 556.0 : 510.0)
            state.dt=1e3*31557600
            Erebus._step_thermochemical_reaction!(
                state, coords, cfg, ws, 1; rock_pressure=pressure
            )
            first_wet=copy(core.XWsolidm[rock])
            @test maximum(core.pfm0[rock]) < -9e5
            fill!(state.grids.pf, 1e8)
            Erebus._step_thermochemical_reaction!(
                state, coords, cfg, ws, 1; rock_pressure=pressure
            )
            @test isequal(first_wet, core.XWsolidm[rock])
            @test maximum(first_wet) > minimum(first_wet)
            # Below the critical pressure, only water in the outer shells boils at 350 K.
            core.tkm[rock] .= 350.0
            hot=Erebus._rock_shell_sums(state, coords, cfg, 1)
            @test 0 < only(hot.boiling) < only(hot.liquid)
            fill!(state.grids.pf, -1e6)
            cold=Erebus._rock_shell_sums(state, coords, cfg, 1)
            @test isequal(hot.boiling, cold.boiling)
            core.rhototalm[rock] .*= 1.1
            changed=Erebus.marker_rock_pressure(state, coords, cfg)
            @test maximum(changed[rock]) > maximum(pressure[rock])
            @test isapprox(
                maximum(changed[rock])-cfg.geometry.psurface,
                1.21*(maximum(pressure[rock])-cfg.geometry.psurface);
                rtol=1e-10,
            )
            if grow
                # The new shell of 5 km has more pores, so it is lighter than the old body.
                state.timesum = 1.5e6 * cfg.time.yearlength
                state.dt = 1.0e5 * cfg.time.yearlength
                Erebus.accrete!(state, coords, cfg)
                Erebus.interpolate_markers_to_grid!(
                    state, coords, cfg; interp_arrays=ws.interp_arrays
                )
                rock = findall(<(3), core.tm)
                outer = state.accumulators.rplanet
                @test isapprox(outer, 30000.0; rtol=1e-6)
                grown = Erebus.marker_rock_pressure(state, coords, cfg)[rock]
                inner, new = density.((0.2, cfg.accretion.phi_accreted))
                @test inner > new
                shell = new * (outer^2 - R^2) / 2 + (inner - new) * R^3 * (1/R - 1/outer)
                shell *= (4pi/3) * Erebus.G * new
                centre = cfg.geometry.psurface + shell + weight(0.0)
                @test isapprox(maximum(grown), centre; rtol=0.01)
            end
        finally
            isnothing(io) || close(io)
        end
    end
end

@testset "Measures of a history of temperature and wet fraction" begin
    t = 0.5 .+ 0.005 .* (1:500)
    peak = 700.0 .- abs.((1:500) .- 126)
    wet = [i <= 100 ? min((i - 1) / 100, 0.5) : 0.6 for i in 1:500]
    # Loss of water before the highest temperature, then a larger share on cooling
    wet[92], wet[100], wet[101:126] = 0.35, 0.30, fill(0.45, 26)
    m = body_measures(t, peak, wet)
    @test isapprox(m.release, 0.96; atol=1e-12)
    @test isapprox(m.lowest, 0.30; atol=1e-12)
    @test isapprox(m.final, 0.6; atol=1e-12)
    @test isapprox(m.highest, 700.0; atol=1e-12)
    @test isapprox(m.early, 604.0; atol=1e-9)
    dry = body_measures(t, peak, min.((1:500) ./ 1000, 0.4))
    @test isnan(dry.release)
    @test_throws ArgumentError body_measures(t, peak, wet[2:end])
    @test_throws ArgumentError body_measures(reverse(t), peak, wet)
end

@testset "Volume of the closed sphere while rock binds water" begin
    # The last step binds water, so the final radius must include that step.
    r = PoreHeatValidation.reacting_sphere_1d(
        Erebus.PoreFilling(273.0, 2.0, 1000.0, 1000.0);
        radius=1.0e4,
        porosity=0.2,
        start_yr=5.0e5,
        years=6.0e4,
        shells=12,
        every=1000.0,
        contract=true,
        breakdown=Erebus.serpentine_temperature,
    )
    @test isapprox(r.water, 1.0; atol=1e-10)
    @test r.bound > r.share[end - 1] + 0.01
    # Initial silicate mass per cubic metre times the volume lost per kg of dry rock.
    mass = 0.64 * 3300.0
    loss = (0.120 / 3300.0 + 0.018015 / 1000.0 - 0.138015 / 2600.0) / 0.120
    @test isapprox((r.outer / 1.0e4)^3, 1.0 - r.bound * mass * loss; atol=1e-10)
end

@testset "A closed sphere of 10 km in 1 dimension releases its water earlier with mineral data" begin
    default, mineral = (
        body_1d(; mineral, shells=60, every=1.0e3) for mineral in (false, true)
    )
    for run in (default, mineral)
        # Pore water and bound water of all shells, over the water at the start
        @test isapprox(run.water, 1.0; atol=1e-10)
        @test all(x -> 0.0 <= x <= 1.0, run.share)
    end
    old, new = (body_measures(r.t_yr ./ 1e6, r.peak, r.share) for r in (default, mineral))
    # Values of an implicit 1-D solution with 120 shells, steps of 250 yr and the heat capacity of
    # water of this model, 4181 J/(kg K) at 300 K and 5233 from 550 K. A constant 4190 raises the
    # peak with mineral data by 2.5 K.
    for (m, release, lowest, early, highest) in
        ((old, 0.8300, 0.4810, 581.58, 726.96), (new, 0.6260, 0.3526, 515.04, 722.68))
        @test isapprox(m.release, release; atol=0.01)
        @test isapprox(m.lowest, lowest; atol=0.02)
        @test isapprox(m.early, early; atol=1.0)
        @test isapprox(m.highest, highest; atol=1.0)
    end
    @test isapprox(new.highest - old.highest, -4.3; atol=1.0)
    @test new.release < old.release - 0.15
    @test new.early < old.early - 60.0
    # 1 mol of silicate that binds water takes less volume than its rock and water did. The body
    # contracts, its fixed surface stays at 10 km, and the hottest rock cools more slowly.
    packed = body_1d(; mineral=false, shells=60, every=1.0e3, contract=true)
    @test isapprox(packed.water, 1.0; atol=1e-10)
    @test isapprox(default.outer, 1.0e4; atol=1e-6)
    lost = 0.120 / 3300.0 + 0.018015 / 1000.0 - 0.138015 / 2600.0
    silicate = 0.8 * 0.8 / (0.120 / 3300.0)
    @test isapprox(
        packed.outer, 1.0e4 * cbrt(1.0 - packed.bound * silicate * lost); atol=0.01
    )
    # With 120 shells the radius is 9961.8 m
    @test isapprox(packed.outer, 9961.8; atol=2.0)
    @test isapprox(last(packed.peak) - last(default.peak), 1.8; atol=0.4)
    # Released water that leaves cannot be bound again
    dry = body_1d(; mineral=true, shells=60, every=1.0e3, drain=true)
    @test 0.5 < dry.water < 0.9
    @test isapprox(last(dry.share), minimum(dry.share[argmax(dry.share):end]); atol=1e-6)
    @test last(dry.share) < last(mineral.share) - 0.1
end

@testset "Binding of water at the pressure of the rock" begin
    # Dry rock at 490 K lies between the breakdown temperatures at the surface and at the centre
    cfg = Erebus.override_config(
        body_config(; Nx=17, mineral=true),
        Dict{String,Any}(
            "materials.tkm0" => [490.0, 490.0, 170.0],
            "time.n_steps" => 1,
            "time.dt_initial" => 1.0e3,
            "time.DTmax" => 500.0,
            "solver.dphimax" => 1.0,
            "reaction.dphi_reaction_max" => 1.0,
        ),
    )
    misses, shares = Float64[], Float64[]
    function probe(state)
        core, acc = state.markers.core, state.accumulators
        R = acc.rplanet
        for m in findall(<(3), core.tm)
            r = hypot(core.xm[m] - acc.xcenter, core.ym[m] - acc.ycenter)
            r < 0.6 * R || continue
            X, T = core.XWsolidm[m], core.tkm[m]
            # Silicate, metal and pore water of 80%, 20% and 20/80 of the volume of the solid
            density = 0.8 * (0.8 * 3300.0 + 0.2 * 5700.0) + 0.2 * 1000.0
            pressure = 1000.0 + (2pi/3) * Erebus.G * density^2 * (R^2 - r^2)
            # Half of the silicate is wet at this temperature if X is in equilibrium at T
            half_wet = T + 10.0 / 4 * log(X / (1 - X))
            push!(misses, half_wet - Erebus.serpentine_temperature(pressure))
        end
        sums = Erebus._rock_shell_sums(state, GridCoordinates(cfg), cfg, 1)
        return push!(shares, only(sums.bound) / only(sums.silicate))
    end
    history = mktempdir(dir -> sample_body(cfg, joinpath(dir, "case"); probe))
    # 20% more pressure would raise these temperatures by 5 K
    @test length(misses) > 500
    @test maximum(abs, misses) < 0.5
    @test 0.1 < only(shares) < 0.3
    @test isapprox(only(history.share), only(shares); rtol=1e-6)
end

@testset "Configuration and samples of the spheres that lose water" begin
    cfg = body_config(; Nx=17, mineral=true)
    @test cfg.reaction.equilibrium_mode === :mineral_data
    @test !cfg.reaction.fluid_overpressure_coupling && !cfg.venting.active
    @test !cfg.accretion.active && isapprox(cfg.geometry.rplanet, 1.0e4; rtol=1e-12)
    half = body_config(; Nx=17, mineral=true, grow=true, step=0.5)
    full = body_config(; Nx=17, mineral=true, grow=true)
    @test !full.melting.active && !half.melting.active
    for (group, field) in (
        (:time, :dt_longest),
        (:time, :DTmax),
        (:time, :dxymax),
        (:time, :dxymax_fluid),
        (:solver, :dphimax),
        (:reaction, :dphi_reaction_max),
    )
        limits = (getfield(getfield(c, group), field) for c in (full, half))
        @test isapprox(last(collect(limits)), first(limits) / 2; rtol=1e-12)
    end
    air = Erebus._effective_dxymax_air.((full.time, half.time))
    @test isapprox(air[2], air[1] / 2; rtol=1e-12)
    @test_throws DomainError body_config(; Nx=17, mineral=true, step=0.0)
    short = Erebus.override_config(cfg, Dict("time.n_steps" => 2))
    history = mktempdir(dir -> sample_body(short, joinpath(dir, "case")))
    @test length(history.t_myr) == 2
    @test isapprox(history.t_myr, [0.505, 0.51]; atol=1e-9)
    @test all(iszero, history.share)
    @test isapprox(history.dt_yr, [5.0e3, 5.0e3]; rtol=1e-6)
    @test 170.0 < history.peak[1] < history.peak[2] < 200.0
    later = Erebus.override_config(
        short, Dict("time.n_steps" => 1, "time.start_time" => 2.0e6)
    )
    @test isapprox(
        only(mktempdir(dir -> sample_body(later, joinpath(dir, "case"))).dt_yr),
        5.0e3;
        rtol=1e-6,
    )
end
