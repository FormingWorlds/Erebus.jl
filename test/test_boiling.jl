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

# IAPWS R6-95(2018), Table 8, another formulation: T [K], p [Pa], density of liquid and vapour
# [kg/m^3], heat of boiling [J/kg], and the largest relative difference allowed
const R6_95_TABLE_8 = (
    (275.0, 698.451167, 999.887406, 0.00550664919, 2504.28995e3 - 7.75972202e3, 1.5e-4),
    (450.0, 0.932203564e6, 890.341250, 4.81200360, 2774.41078e3 - 749.161585e3, 1.5e-4),
    (625.0, 16.9082693e6, 567.090385, 118.290280, 2550.71625e3 - 1686.26976e3, 6e-4),
)

boiling_toml(; mode="fixed_pressure", pressure="1.0e3", liquid="40.0e3", extra="") = """
$extra
[reaction]
delta_H = 75.0e3
delta_H_liquid = $liquid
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

    @testset "Saturated water, IAPWS R6-95(2018) Table 8, T = $T K" for (
            T, p, ρ_l, ρ_v, L, rtol
        ) in R6_95_TABLE_8

        @test isapprox(Erebus.water_vapour_pressure(T), p; rtol=5e-5)
        @test isapprox(Erebus.saturated_liquid_density(T), ρ_l; rtol)
        @test isapprox(Erebus.saturated_vapour_density(T), ρ_v; rtol)
        @test isapprox(Erebus.heat_of_boiling(T), L; rtol)
        # Wrong law: steam as an ideal gas without the volume of the liquid
        L_ideal = 461.52 * T^2 * Erebus.water_vapour_pressure_slope(T) / p
        T > 300.0 && @test !isapprox(L_ideal, L; rtol=0.05)
    end

    @testset "Heat of boiling just below the critical point" begin
        # Leading terms of SR1-86, Eqs. 1 to 3 for τ = 1 - T / T_c towards 0
        for T in (prevfloat(647.096), 647.096 .- (1e-12, 1e-10, 1e-8, 1e-6)...)
            τ = (647.096 - T) / 647.096
            L = 7.85951783 * 22.064e6 / 322.0 * (1.99274064 + 2.03150240) * cbrt(τ)
            @test isapprox(Erebus.heat_of_boiling(T), L; rtol=1e-3)
            @test Erebus.saturated_vapour_density(T) <
                322.0 <
                Erebus.saturated_liquid_density(T)
        end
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
        @test !isapprox(
            Erebus.water_vapour_pressure(600.0), constant_heat(600.0); rtol=0.05
        )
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
        # Eq. 1 gives 611.65707 Pa at 273.16 K; lower pressures boil at 273.16 K too
        for p in (p_triple, 611.65705)
            @test isapprox(Erebus.boiling_temperature(p), 273.16; rtol=0, atol=1e-12)
        end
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
            heat = Erebus.heat_of_boiling(Erebus.boiling_temperature(p))
            @test isapprox(heat, L; rtol=0, atol=0.005e6)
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
        @test isapprox(load_config("[boiling]\npressure = 1.0").boiling.pressure, 1.0)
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

    @testset "Heats of the documented file keep the dehydration temperature" begin
        example = "delta_H = 75.0e3\ndelta_S = 112.5\ndelta_H_liquid = 40.0e3"
        dehydration(r) = r.delta_H / r.delta_S
        @test isapprox(dehydration(default_config().reaction), 667.0; rtol=0, atol=0.5)
        documented = load_config("[reaction]\n$example").reaction
        @test isapprox(dehydration(documented), 667.0; rtol=0, atol=0.5)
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
        for bad in ("1", "true", "1.0e3", "[\"off\"]", "{}")
            msg = refusal("[boiling]\nmode = $bad")
            @test occursin(
                "'mode' in [BoilingConfig] needs a text", something(msg, "loads")
            )
        end
        @test occursin("p_steam", something(refusal("[boiling]\np_steam = 1.0"), "loads"))
    end

    @testset "Lowest pressure in the mode $mode: water boils after its ice is gone" for (
        mode, name
    ) in (
        ("fixed_pressure", "boiling.pressure"), ("rock_pressure", "geometry.psurface")
    )
        # The pressure that the mode does not use is 1 bar and never decides
        function toml(p; keys="")
            fixed, surface = mode == "fixed_pressure" ? (p, "1.0e5") : ("1.0e5", p)
            extra = "[geometry]\npsurface = $surface\n[thermodynamics]\n$keys"
            return boiling_toml(; mode, pressure=fixed, extra)
        end
        accepted(p; keys="") = refusal(toml(repr(p); keys)) === nothing

        # Default: ice is gone at 275 K
        p_min = Erebus.water_vapour_pressure(275.0)
        @test isapprox(p_min, 698.44; rtol=0, atol=0.005)
        @test accepted(p_min)
        @test !accepted(prevfloat(p_min))
        @test accepted(prevfloat(22.064e6))
        @test !accepted(22.064e6)
        rng = Xoshiro(20261225)
        p = 10.0 .^ (12 .* rand(rng, 200) .- 2)
        @test isequal(accepted.(p), [p_min <= x < 22.064e6 for x in p])
        @test 20 < count(accepted.(p)) < 180
        for bad in ("0.0", "-1.0e3", "inf", "nan", "true", "\"x\"", "[]")
            @test occursin(split(name, ".")[2], something(refusal(toml(bad)), "loads"))
        end
        @test occursin(name, something(refusal(toml("600.0")), "loads"))
        # A melting interval of 7.5 K ends at 280.5 K; water at 1 kPa boils at 280.1 K
        @test occursin(
            "280.5", something(refusal(toml("1.0e3"; keys="dT_ice = 7.5")), "loads")
        )
        @test accepted(1.1e3; keys="dT_ice = 7.5")
        # Ice that is gone below 273.16 K: the pressure of the triple point is the limit
        for keys in
            ("ice_latent_heat = false", "brine_freezing_active = true\nw_salt_brine = 0.2")
            @test accepted(612.0; keys)
            @test !accepted(611.0; keys)
        end
        # Ice that lasts to the critical temperature leaves no pressure
        hot = "tmfluidphase = 650.0"
        @test occursin(name, something(refusal(toml("22.0e6"; keys=hot)), "loads"))
    end

    @testset "Dry pores of the sintering model hold no water to boil" begin
        dry(mode) = """
        [porosity]
        model = "henke2012"
        [reaction]
        active = false
        delta_H = 75.0e3
        delta_H_liquid = 40.0e3
        [materials]
        XWsolidm_init = [0.0, 0.0, nan]
        [boiling]
        mode = "$mode"
        """
        @test refusal(dry("off")) === nothing
        for mode in ("fixed_pressure", "rock_pressure")
            @test occursin("henke2012", something(refusal(dry(mode)), "loads"))
        end
    end

    @testset "A true or false is not a number in any section" begin
        for (section, key, bad, good) in (
            ("boiling", "pressure", "true", "\"1.0e3\""),
            ("reaction", "delta_H", "true", "1.0"),
            ("time", "n_steps", "true", "1"),
            ("geometry", "rplanet", "false", "50.0e3"),
            ("materials", "rhosolidm", "[3300.0, 3300.0, true]", "[3300.0, 3300.0, 1.0]"),
            ("materials", "rhosolidm", "[\"3300\", 3300, 1]", "[3300, 3300, 1]"),
            ("atmosphere", "opacities", "{ H2O = true }", "{ H2O = 1.0 }"),
        )
            msg = something(refusal("[$section]\n$key = $bad"), "loads")
            @test occursin("'$key' in", msg) && occursin("needs a number", msg)
            @test refusal("[$section]\n$key = $good") === nothing
        end
        @test load_config("[reaction]\nactive = false").reaction.active === false
        @test load_config("[escape]\nspecies_list = [\"H2O\"]").escape.species_list ==
            [:H2O]
    end

    @testset "The setup of a run refuses boiling before it writes output" begin
        @test Erebus._check_boiling_available(default_config()) === nothing
        # A configuration built in Julia does not pass the checks of a file
        built = SimulationConfig(; boiling=BoilingConfig(; mode=:fixed_pressure))
        mktempdir() do dir
            tomls = (
                boiling_toml(),
                boiling_toml(; mode="rock_pressure"),
                "[reaction]\ndelta_H_liquid = 40.0e3",
            )
            out = joinpath(dir, "run")
            for cfg in (built, load_config.(tomls)...)
                @test_throws "does not boil pore water" init_simulation(
                    cfg; output_path=out
                )
                @test !ispath(out)
            end
            # A refused run keeps the log of an earlier run in the same folder
            mkpath(out)
            log = joinpath(out, "Erebus_run.log")
            write(log, "earlier run")
            for (k, toml) in enumerate(tomls)
                file = joinpath(dir, "boiling_$k.toml")
                write(file, "[output]\noutput_dir = $(repr(out))\n" * toml)
                @test_throws "does not boil pore water" run_simulation(file)
                @test read(log, String) == "earlier run"
            end
        end
    end
end
