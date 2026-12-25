using Test
using Erebus
using Random

# IAPWS SR1-86(1992), Table 1: p [Pa], dp/dT [Pa/K], density of liquid and vapour [kg/m^3],
# heat of boiling h'' - h' [J/kg]; each value with half a unit of its last printed digit.
const SR1_86_TABLE_1 = (
    (
        T=273.16,
        p=(611.657, 5e-4),
        slope=(44.436693, 5e-7),
        liquid=(999.789, 5e-4),
        vapour=(0.00485426, 5e-9),
        heat=(2500.5e3 - 0.611786, 50.0),
    ),
    (
        T=373.1243,
        p=(0.101325e6, 0.5),
        slope=(3.616e3, 0.5),
        liquid=(958.365, 5e-4),
        vapour=(0.597586, 5e-7),
        heat=(2675.7e3 - 419.05e3, 55.0),
    ),
    (
        T=647.096,
        p=(22.064e6, 0.5),
        slope=(268e3, 0.5e3),
        liquid=(322.0, 1e-9),
        vapour=(322.0, 1e-9),
        heat=(0.0, 1e-6),
    ),
)

boiling_toml(; mode="fixed_pressure", pressure="1.0e3", liquid="40.0e3", extra="") = """
$extra
[reaction]
delta_H = 75.0e3
$(liquid === nothing ? "" : "delta_H_liquid = $liquid")
[boiling]
mode = "$mode"
pressure = $pressure
"""

"""
Return the error message of a refused configuration, or `nothing` if it loads.
"""
function refusal(toml)
    try
        load_config(toml)
        return nothing
    catch err
        err isa ArgumentError || rethrow()
        return err.msg
    end
end

@testset "Boiling of pore water" begin
    @testset "Saturated water, IAPWS SR1-86(1992) Table 1, T = $(row.T) K" for row in
                                                                               SR1_86_TABLE_1

        T = row.T
        @test isapprox(Erebus.water_vapour_pressure(T), row.p[1]; rtol=0, atol=row.p[2])
        @test isapprox(
            Erebus.water_vapour_pressure_slope(T), row.slope[1]; rtol=0, atol=row.slope[2]
        )
        @test isapprox(
            Erebus.saturated_liquid_density(T), row.liquid[1]; rtol=0, atol=row.liquid[2]
        )
        @test isapprox(
            Erebus.saturated_vapour_density(T), row.vapour[1]; rtol=0, atol=row.vapour[2]
        )
        @test isapprox(Erebus.heat_of_boiling(T), row.heat[1]; rtol=0, atol=row.heat[2])
    end

    @testset "Vapour pressure and boiling point, IAPWS-IF97 Tables 35 and 36" begin
        # The 2 formulations differ by up to 1.2e-4 in pressure
        for (T, p) in
            ((300.0, 0.353658941e4), (500.0, 0.263889776e7), (600.0, 0.123443146e8))
            @test isapprox(Erebus.water_vapour_pressure(T), p; rtol=2e-4)
        end
        for (p, T) in ((0.1e6, 372.755919), (1.0e6, 453.035632), (10.0e6, 584.149488))
            dT = 2e-4 * p / Erebus.water_vapour_pressure_slope(T)
            @test isapprox(Erebus.boiling_temperature(p), T; rtol=0, atol=dT)
        end
        # Wrong laws: boiling at 373 K at each pressure, and a constant heat of boiling
        @test !isapprox(Erebus.boiling_temperature(1.0e6), 373.1243; atol=79.0)
        constant_heat(T) = 101325.0 * exp(2.2567e6 / 461.52 * (1 / 373.1243 - 1 / T))
        @test !isapprox(constant_heat(600.0), 0.123443146e8; rtol=0.05)
    end

    @testset "Boiling temperature inverts the vapour pressure" begin
        p_triple, p_crit = 611.657, 22.064e6
        ends = [611.6571, 700.0, 1.0e3, prevfloat(p_crit), p_crit * (1 - 1e-9)]
        p = sort!(
            vcat(ends, exp.(range(log(611.6571), log(p_crit * (1 - 1e-6)); length=4001)))
        )
        T = Erebus.boiling_temperature.(p)
        @test all(diff(T) .>= 0.0)
        @test all(273.16 .<= T .<= 647.096)
        @test maximum(abs.(Erebus.water_vapour_pressure.(T) ./ p .- 1)) < 1e-13
        @test isapprox(Erebus.boiling_temperature(101325), 373.1243; rtol=0, atol=5e-5)
        @test isapprox(Erebus.boiling_temperature(p_triple), 273.16; rtol=0, atol=1e-6)
    end

    @testset "No boiling at or above the critical pressure" begin
        for p in (22.064e6, nextfloat(22.064e6), 1.0e8)
            @test Erebus.boiling_temperature(p) === Inf
        end
        T = range(273.16, 647.096; length=2001)
        L = Erebus.heat_of_boiling.(T)
        @test all(diff(L) .< 0.0)
        @test iszero(L[end])
    end

    @testset "Boiling point and heat quoted in the documentation" begin
        for (p, T_b, L) in ((1.0e3, 280.0, 2.48e6), (1.7e6, 477.0, 1.92e6))
            @test isapprox(Erebus.boiling_temperature(p), T_b; rtol=0, atol=0.5)
            @test isapprox(Erebus.heat_of_boiling(T_b), L; rtol=0, atol=0.005e6)
        end
    end

    @testset "Slope is the derivative of the vapour pressure" begin
        for T in (280.0, 373.0, 478.5, 600.0, 640.0)
            h = 1e-3
            central =
                (
                    Erebus.water_vapour_pressure(T + h) -
                    Erebus.water_vapour_pressure(T - h)
                ) / (2h)
            slope = Erebus.water_vapour_pressure_slope(T)
            @test isapprox(slope, central; rtol=1e-7)
            @test !isapprox(slope, Erebus.water_vapour_pressure(T) / T; rtol=0.5)
        end
    end

    @testset "Water properties refuse input without liquid and vapour" begin
        for p in (NaN, -Inf, Inf, -1.0, 0.0, 1.0e-4, 611.0, 611.6569)
            @test_throws DomainError Erebus.boiling_temperature(p)
        end
        for f in (
                Erebus.water_vapour_pressure,
                Erebus.water_vapour_pressure_slope,
                Erebus.saturated_liquid_density,
                Erebus.saturated_vapour_density,
                Erebus.heat_of_boiling,
            ),
            T in (NaN, Inf, -Inf, 0.0, -300.0, 273.15, 647.1)

            @test_throws DomainError f(T)
        end
    end
end

@testset "Configuration of boiling" begin
    @testset "Off by default, and a file round trip keeps each value" begin
        cfg = default_config()
        @test cfg.boiling.mode === :off
        @test isnan(cfg.reaction.delta_H_liquid)
        @test load_config("[boiling]\nmode = \"off\"").boiling === cfg.boiling
        on = load_config(boiling_toml(; pressure="5.0e4"))
        @test on.boiling.mode === :fixed_pressure
        @test isapprox(on.boiling.pressure, 5.0e4)
        @test isapprox(on.reaction.delta_H_liquid, 40.0e3)
        for c in (cfg, on)
            back = parse_config_string(serialize_config(c))
            @test back.boiling === c.boiling
            @test isequal(Erebus.config_to_dict(back), Erebus.config_to_dict(c))
        end
    end

    @testset "Boiling needs the heat of the reaction with liquid water" begin
        for mode in ("rock_pressure", "fixed_pressure"), active in ("true", "false")
            toml = "[reaction]\nactive = $active\ndelta_H = 75.0e3\n[boiling]\nmode = \"$mode\""
            @test occursin("delta_H_liquid", something(refusal(toml), "loads"))
            with_key = replace(toml, "[boiling]" => "delta_H_liquid = 40.0e3\n[boiling]")
            @test refusal(with_key) === nothing
        end
        # With steam the reaction gives more heat than with liquid water
        for liquid in ("75.0e3", "80.0e3")
            @test occursin("delta_H", something(refusal(boiling_toml(; liquid)), "loads"))
        end
    end

    @testset "Heat of the reaction with liquid water: accepted and refused values" begin
        for bad in ("0.0", "-40.0e3", "inf", "-inf", "true", "\"warm\"")
            msg = refusal("[reaction]\ndelta_H_liquid = $bad")
            @test occursin("delta_H_liquid", something(msg, "loads"))
        end
        for good in ("40.0e3", "1.0", "40000", "nan")
            @test refusal("[reaction]\ndelta_H_liquid = $good") === nothing
        end
    end

    @testset "Boiling mode: only the 3 names" begin
        for bad in ("on", "", "Off", "rock", "steam")
            @test occursin(
                "boiling.mode", something(refusal(boiling_toml(; mode=bad)), "loads")
            )
        end
        for bad in ("1", "true", "1.0e3", "[\"off\"]")
            @test_throws Exception load_config("[boiling]\nmode = $bad")
        end
        @test occursin("p_steam", something(refusal("[boiling]\np_steam = 1.0"), "loads"))
    end

    @testset "Steam pressure: accepted when water boils after its ice is gone" begin
        # Ice is gone at 275 K, where the vapour pressure is 698.4 Pa
        for bad in
            ("0.0", "-1.0e3", "698.0", "22.064e6", "1.0e9", "inf", "nan", "true", "\"x\"")
            msg = refusal(boiling_toml(; pressure=bad))
            @test occursin("pressure", something(msg, "loads"))
        end
        for good in ("699.0", "1000", "22.0639e6")
            @test refusal(boiling_toml(; pressure=good)) === nothing
        end
        rng = Xoshiro(20261225)
        p = 10.0 .^ (12 .* rand(rng, 200) .- 2)
        loads = [refusal(boiling_toml(; pressure=string(x))) === nothing for x in p]
        @test isequal(loads, [698.44 <= x < 22.064e6 for x in p])
        @test 20 < count(loads) < 180
        # A melting interval of 7.5 K ends at 280.5 K; water at 1 kPa boils at 280.1 K
        ice(p, keys) = refusal(boiling_toml(; pressure=p, extra="[thermodynamics]\n$keys"))
        @test occursin("280.5", something(ice("1.0e3", "dT_ice = 7.5"), "loads"))
        @test ice("1.1e3", "dT_ice = 7.5") === nothing
        @test ice("612.0", "ice_latent_heat = false") === nothing
        # Without boiling the pressure is not used
        @test refusal("[boiling]\npressure = 1.0") === nothing
    end

    @testset "Rock pressure needs a surface pressure with liquid water" begin
        surface(p) = boiling_toml(; mode="rock_pressure", extra="[geometry]\npsurface = $p")
        for bad in ("0.0", "698.0", "3.0e7")
            @test occursin("psurface", something(refusal(surface(bad)), "loads"))
        end
        for good in ("699.0", "1.0e3", "1.0e5")
            @test refusal(surface(good)) === nothing
        end
    end

    @testset "A true or false is not a number in any section" begin
        for toml in (
            "[boiling]\npressure = true",
            "[reaction]\ndelta_H = true",
            "[grid]\nNx = true",
            "[geometry]\nrplanet = false",
        )
            field = match(r"(\w+) = (true|false)", toml)[1]
            @test occursin(field, something(refusal(toml), "loads"))
        end
        @test load_config("[reaction]\nactive = false").reaction.active === false
    end

    @testset "The setup of a run refuses boiling before it writes output" begin
        @test Erebus._check_boiling_available(default_config()) === nothing
        # A configuration built in Julia does not pass the checks of a file
        built = SimulationConfig(; boiling=BoilingConfig(; mode=:fixed_pressure))
        @test_throws "does not boil pore water" Erebus._check_boiling_available(built)
        mktempdir() do dir
            for toml in (
                boiling_toml(),
                boiling_toml(; mode="rock_pressure"),
                "[reaction]\ndelta_H_liquid = 40.0e3",
            )
                out = joinpath(dir, "run")
                @test_throws "does not boil pore water" init_simulation(
                    load_config(toml); output_path=out
                )
                @test !ispath(out)
            end
        end
    end
end
