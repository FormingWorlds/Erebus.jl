using Test
using Erebus
using TOML: TOML

isdefined(@__MODULE__, :MetalMixSphere2D) ||
    include(joinpath(@__DIR__, "..", "benchmarks", "metal_mix_sphere_2d.jl"))
using .MetalMixSphere2D: K_METAL_REF, REF, run_sphere

const CORE_ROCK = (; iron=12.0, sulfide=8.0, FeO=7.0)

@testset "2 codes give the same melt of iron and FeS, $(100 * w_S) % sulfur" for (
    w_S, limit
) in (
    (0.0, 1.0e-9),
    # Next to iron and next to FeS each code draws its own line for the last melt of the metal
    (0.01, 0.03),
    (0.0521, 1.0e-9),
    (0.1459, 1.0e-9),
    (0.2432, 1.0e-9),
    (0.33, 1.0e-9),
    (0.36, 0.03),
    (REF.S_FES, 1.0e-9),
)
    for T in 1250.0:7.0:1870.0
        here, there = iron_sulfide_melt(T, w_S; dT_metal=50.0), REF.metal_state(T, w_S)
        @test isapprox(here.F, there.F; atol=limit)
        @test isapprox(here.F * here.w_S, there.F * there.w_S_melt; atol=limit * REF.S_FES)
    end
end

@testset "A drained sphere keeps its solid iron and $(100 * crit) % of melt" for crit in (
    0.05, 0.02
)

    # By hand: rock of 1313 K holds 6.53 % melt and 5.06 % solid iron by volume. The core packs
    # its metal to 65 %, and the rock outside keeps `crit` of the melt.
    melt, solid, R = 0.06534, 0.05063, 2.0e4
    by_hand = R * cbrt((melt - crit) / (0.65 - solid - crit))
    sphere = REF.solve_metal_mix_isothermal(;
        CORE_ROCK.iron,
        CORE_ROCK.sulfide,
        T_iso=1313.0,
        R_p=R,
        Nr=200,
        k_metal_ref=1.0e-7,
        t_yr=1.0e5,
        phi_crit_perc=crit,
    )
    @test abs(sphere.rcore - by_hand) < 1.1 * R / 200
    # With solid iron that sinks too it would have 9.6 or 10.7 km, and not 6.1 or 8.6 km
    @test sphere.rcore < R * cbrt((melt + solid - crit) / (0.65 - crit)) - 2.0e3
    @test max(sphere.iron_rel_error, sphere.sulfide_rel_error) < 1.0e-12
end

@testset "Core of a sphere that heats up, in 2-D and in 1-D" begin
    ref = REF.solve_metal_mix_sphere(;
        CORE_ROCK.iron,
        CORE_ROCK.sulfide,
        R_p=REF.CF.R_PLANET_PERC,
        phi_init=REF.CF.PHI_INIT_CASE,
        t_form_yr=REF.CF.T_FORM_YR_PERC,
        t_end_yr=1.2e6,
        dt_yr=1.0e4,
        Nr=200,
        k_metal_ref=K_METAL_REF,
    )
    @test ref.energy_residual < REF.CF.ENERGY_RESIDUAL_LIMIT
    @test ref.enthalpy_residual < REF.CF.ENTHALPY_RESIDUAL_LIMIT
    (; core, profile) = run_sphere(CORE_ROCK, mktempdir(); Nx=33)
    last_2d = last(core)
    @test isapprox(last_2d.time_yr, 1.2e6; atol=1.1e4)
    # A cell has 1500 m. With 2 % as limit of the flow the core has 7.0 km, and not 5.4 km.
    @test abs(last_2d.rcore - ref.rcore) < 750.0
    @test isapprox(last_2d.w_S, last(ref.core_sulfur); atol=0.005)
    # The cells at the edge hold metal that is not packed, so the core lacks 28 % of the mass of
    # the 1-D model. A flow limit of 4 % in place of 5 % would give 40 % more mass.
    @test isapprox(last_2d.mass, 0.72 * last(ref.core_mass_hist); rtol=0.05)
    # The time at which the core has half of its last mass
    half(mass) = findfirst(>=(0.5 * last(mass)), mass)
    time_2d = core[half([c.mass for c in core])].time_yr
    @test abs(time_2d - half(ref.core_mass_hist) * ref.dt_yr) <= 8.0e4
    # The cold rock near the surface keeps the metal and the sulfur of the start
    rim = profile.r .> 0.93 * REF.CF.R_PLANET_PERC
    @test isapprox(profile.share[rim], fill(0.115974, count(rim)); atol=1.0e-4)
    @test isapprox(profile.w_S[rim], fill(0.145885, count(rim)); atol=1.0e-5)
end

@testset "The tutorial on iron and FeS prints the numbers of the default rock" begin
    dir = mktempdir()
    input = TOML.parsefile(joinpath(@__DIR__, "..", "configs", "rock_mix_tutorial.toml"))
    input["output"]["output_dir"] = dir
    open(io -> TOML.print(io, input), joinpath(dir, "tutorial.toml"), "w")
    run_simulation(load_config(joinpath(dir, "tutorial.toml")))
    data = load_state(joinpath(dir, "output_00030.jld2"))
    rock = data["tm"] .< 3
    @test isapprox(data["rcore"], 14.3e3; atol=300.0)
    @test isapprox(maximum(data["Xfe_bulk"][rock]), 0.65; atol=1.0e-6)
    lowest, highest = extrema(data["Xfe_S_m"][rock]) ./ 1.0e4
    @test isapprox(lowest, 12.6; atol=0.2)
    @test isapprox(highest, 27.9; atol=0.2)
    # The balance of the page: 6.63 % melt, 4.97 % solid iron, and a cell of 4.4 km
    by_hand = 50.0e3 * cbrt((0.0663 - 0.05) / (0.65 - 0.0497 - 0.05))
    @test abs(data["rcore"] - by_hand) < 0.5 * 140.0e3 / 32
    # telemetry.csv has a header and 1 row for each of the 30 steps
    @test countlines(joinpath(dir, "telemetry.csv")) == 31
end
