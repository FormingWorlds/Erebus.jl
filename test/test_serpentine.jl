using Test
using Erebus
using Logging

# Gibbs roots for 5 lizardite = 6 forsterite + talc + 9 water, ds62 and IAPWS-95.
# The pressure samples in Pa lie between table entries. Temperatures are in K.
const SERPENTINE_ROOTS = (
    (1154.781984689, 408.946850348),
    (1539.926526059, 413.915075083),
    (2053.525026457, 419.007766473),
    (2738.419634264, 424.229783695),
    (3651.741272548, 429.586238992),
    (4869.675251659, 435.082511974),
    (6493.816315762, 440.724264140),
    (8659.643233601, 446.517453370),
    (11547.81984689, 452.468348015),
    (15399.26526059, 458.583540040),
    (20535.25026457, 464.869956503),
    (27384.19634264, 471.334868371),
    (36517.41272548, 477.985895286),
    (48696.75251659, 484.831004444),
    (64938.16315762, 491.878501063),
    (86596.43233601, 499.137007050),
    (115478.1984689, 506.615423280),
    (153992.6526059, 514.322869289),
    (205352.5026457, 522.268591964),
    (273841.9634264, 530.461831782),
    (365174.1272548, 538.911630929),
    (486967.5251659, 547.626561689),
    (649381.6315762, 556.614345018),
    (865964.3233601, 565.881316975),
    (1154781.984689, 575.431682517),
    (1539926.526059, 585.266468771),
    (2053525.026457, 595.382047230),
    (2738419.634264, 605.768025873),
    (3651741.272548, 616.404197927),
    (4869675.251659, 627.256034241),
    (6493816.315762, 638.267836298),
    (8659643.233601, 649.351931567),
    (11547819.84689, 660.370690979),
    (15399265.26059, 671.104218562),
    (20535250.26457, 681.185280733),
    (27384196.34264, 689.944478154),
    (36517412.72548, 696.182338041),
    (48696752.51659, 700.445459418),
    (64938163.15762, 704.647389163),
    (86596432.33601, 709.342619662),
)

"""
Build a reaction with liquid and steam heats of 40 and 75 kJ/mol.

# Arguments
- `kw`: overrides for the reaction settings.

# Returns
- A reaction configuration with fast hydration and breakdown.

# Throws
- `MethodError` for unknown keywords.
"""
function mineral_reaction(; kw...)
    return Erebus.ReactionConfig(;
        equilibrium_mode=:mineral_data,
        delta_H=75000.0,
        delta_H_liquid=40000.0,
        hydration_mode=3,
        dehydration_mode=3,
        fluid_overpressure_coupling=false,
        kw...,
    )
end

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
        # The reaction volume and enthalpy give P T ΔV/ΔH in K at each midpoint.
        for (p, slope) in (
            (1211.5276586285884, 17.11999609077093),
            (1778.2794100389228, 17.692926045927713),
            (2610.157215682537, 18.295871003591632),
            (3831.186849557288, 18.930934688365475),
            (5623.413251903491, 19.60037870558999),
            (8254.041852680184, 20.30662399009774),
            (12115.276586285881, 21.052245621846634),
            (17782.79410038923, 21.83995718955482),
            (26101.572156825372, 22.67257905640787),
            (38311.868495572875, 23.552982194391863),
            (56234.13251903491, 24.48399527985081),
            (82540.41852680186, 25.468256822437795),
            (121152.76586285888, 26.507985189184083),
            (177827.94100389228, 27.60462579623291),
            (261015.7215682536, 28.758313662328145),
            (383118.6849557289, 29.96705612282641),
            (562341.325190349, 31.225486190906302),
            (825404.1852680182, 32.52294585672166),
            (1211527.6586285888, 33.840499450511565),
            (1778279.410038923, 35.14618612238038),
            (2610157.215682536, 36.38725713530166),
            (3831186.849557289, 37.47697445264256),
            (5623413.251903491, 38.27089680422245),
            (8254041.852680182, 38.52083935494283),
            (12115276.586285876, 37.77465660607742),
            (17782794.100389227, 35.11575595887319),
            (22967361.76338634, 31.284705489269985),
            (26101572.156825386, 28.26861711627074),
            (29663488.391777314, 24.14392038006661),
            (33711476.77550962, 19.15818138517109),
            (38311868.49557285, 15.6365341596513),
            (43540046.53656653, 14.34146158007913),
            (56234132.51903491, 14.536988621738079),
            (82540418.5268019, 17.064636104889694),
        )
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
        end
    end
end

"""
React a marker at imposed temperature in a column with a prescribed rock pressure.

# Arguments
- `T`, `p`: temperature [K] and rock pressure [Pa].
- `wet`, `phi`: initial wet fraction and porosity.
- `years`, `pf`: duration [yr] and imposed pore pressure [Pa].
- `pressure`: rock pressure by marker [Pa].

# Returns
- Final wet fraction, porosity, energy per mol of rock [J/mol] and pore pressure [Pa].

# Throws
- `DomainError` for invalid reaction inputs.
"""
function column_reaction(T, p, wet, phi; years=1000.0, pf=-1e6, pressure=[p])
    coords=GridCoordinates(5, 5)
    dt=years*31557600
    x=[wet]
    por=[phi]
    pore=[pf]
    arrays=ntuple(_->zeros(6, 6), 5)
    with_logger(NullLogger()) do
        return Erebus.perform_thermochemical_reaction!(
            arrays...,
            fill(pf, 6, 6),
            fill(T, 6, 6),
            [1],
            [coords.xcenter],
            [coords.ycenter],
            [wet],
            x,
            [phi],
            por,
            pore,
            1,
            dt,
            2,
            1;
            coords,
            cfg=mineral_reaction(),
            rock_pressure=pressure,
            ice_latent_heat=true,
            phimin=1e-4,
            phimax=0.9999,
        )
    end
    v = ((1-x[1])*0.120/3300 + x[1]*0.138015/2600)/(1-por[1])
    heat = sum(arrays[4])*dt*v
    return (; wet=x[1], phi=por[1], heat, pore=pore[1])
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
            # Even a sphere of solid metal gives an upper bound on the central pressure.
            metal = (2pi/3) * Erebus.G * (cfg.coreformation.rho_metal_solid * R)^2
            @test 1e4 < maximum(pressure[rock]) < cfg.geometry.psurface + metal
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
        finally
            isnothing(io) || close(io)
        end
    end
end
