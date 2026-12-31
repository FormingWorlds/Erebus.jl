using Erebus
using StaticArrays
using Test

# Small dry-rock disc in air on 17 x 17 nodes: no isotopes, no flow, no reaction. A planar
# body conserves the heat that is summed over its markers.
function ib_config(;
    surface_temperature=:sticky_air,
    surface_radiation=false,
    emissivity=0.9,
    hr_al=false,
    T_rock=400.0,
    T_air=170.0,
    disk=DiskConfig(; enabled=false, t_ambient=170.0),
    atmosphere=AtmosphereConfig(; active=false),
    n_steps=1,
    dt_yr=2.0e4,
    savematstep=100,
    output=OutputConfig(; savematstep=savematstep),
)
    sv3(a, b, c) = SVector{3,Float64}(a, b, c)
    return SimulationConfig(;
        grid=GridConfig(; Nx=17, Ny=17, xsize=28_000.0, ysize=28_000.0),
        geometry=GeometryConfig(;
            rplanet=10_000.0,
            rcrust=10_000.0,
            xcenter=14_000.0,
            ycenter=14_000.0,
            spherical_metric=false,
            spherical_flow=false,
        ),
        time=TimeConfig(;
            n_steps=n_steps,
            dt_initial=dt_yr,
            dt_longest=dt_yr,
            DTmax=1.0e4,
            start_time=1.0e6,
            endtime=1.0e9,
        ),
        materials=MaterialConfig(;
            alphasolidm=sv3(0.0, 0.0, 0.0),
            alphafluidm=sv3(0.0, 0.0, 0.0),
            kphim0=sv3(1.0e-30, 1.0e-30, 1.0e-30),
            tkm0=sv3(T_rock, T_rock, T_air),
        ),
        thermodynamics=ThermalConfig(;
            hr_al=hr_al,
            hr_fe=false,
            phim0=1.0e-4,
            ice_latent_heat=false,
            thermal_buoyancy=false,
            surface_radiation=surface_radiation,
            emissivity=emissivity,
            surface_temperature=surface_temperature,
        ),
        poroelasticity=PoroelasticConfig(; hydrofracture=false),
        reaction=ReactionConfig(; active=false),
        melting=MeltingConfig(; active=false),
        venting=VentingConfig(; active=false),
        disk=disk,
        atmosphere=atmosphere,
        output=output,
    )
end

ib_quiet(f) = Base.CoreLogging.with_logger(f, Base.CoreLogging.NullLogger())

# Run `cfg` in a folder of its own and return the final state.
ib_run(cfg) = mktempdir(d -> ib_quiet(() -> simulation_loop(cfg; output_path=d)))

# Error message of `f()`, or "" when it does not throw an ArgumentError.
function ib_message(f)
    try
        ib_quiet(f)
        return ""
    catch e
        e isa ArgumentError || rethrow()
        return sprint(showerror, e)
    end
end

const IB_SWITCHES = (
    "disk.enabled", "atmosphere.active", "thermodynamics.surface_radiation"
)

@testset "A run that cannot lose heat" begin
    @testset "The loop stops before step 1 and names the 3 switches" begin
        for cfg in (ib_config(), ib_config(; T_rock=1500.0), ib_config(; hr_al=true))
            @test Erebus.validate_config(cfg) === nothing
            mktempdir() do d
                out = joinpath(d, "run")
                msg = ib_message(() -> simulation_loop(cfg; output_path=out))
                @test all(s -> occursin(s, msg), IB_SWITCHES)
                @test occursin("insulated", msg)
                @test !isdir(out)
            end
        end
        @test occursin("insulated", ib_message(() -> run_simulation(ib_config())))
        # An output folder alone gives no configuration, so the error names a file to start from
        mktempdir() do d
            out = joinpath(d, "run")
            for start in (run_simulation, simulation_loop)
                @test occursin("configs/default.toml", ib_message(() -> start(out)))
                @test !ispath(out)
            end
            # The same holds without any argument; `run_simulation` then reads the command line
            args = copy(ARGS)
            empty!(ARGS)
            try
                for start in (run_simulation, simulation_loop)
                    msg = cd(() -> ib_message(start), d)
                    @test occursin("configs/default.toml", msg)
                    @test isempty(readdir(d))
                end
            finally
                append!(ARGS, args)
            end
        end
    end

    @testset "A refused configuration file leaves the output folder as it is" begin
        mktempdir() do d
            out = joinpath(d, "run")
            toml = joinpath(d, "run.toml")
            write(toml, "[output]\noutput_dir = \"$(escape_string(out))\"\n")
            for start in (run_simulation, simulation_loop)
                @test occursin("insulated", ib_message(() -> start(toml)))
                @test !ispath(out)
            end
            # The log of an earlier run stays as it is
            mkpath(out)
            log = joinpath(out, "Erebus_run.log")
            write(log, "earlier run")
            @test occursin("insulated", ib_message(() -> run_simulation(toml)))
            @test read(log, String) == "earlier run"
            @test readdir(out) == ["Erebus_run.log"]
        end
    end

    @testset "The file value \"insulated\" is read, an unknown one is refused" begin
        mktempdir() do d
            toml = joinpath(d, "box.toml")
            write(toml, "[thermodynamics]\nsurface_temperature = \"insulated\"\n")
            cfg = load_config(toml)
            @test cfg.thermodynamics.surface_temperature === :insulated
            @test Erebus.check_surface_heat_loss(cfg) === nothing
        end
        unknown = ib_config(; surface_temperature=:bogus)
        @test occursin("bogus", ib_message(() -> Erebus.check_surface_heat_loss(unknown)))
        @test occursin("bogus", ib_message(() -> Erebus.init_simulation(unknown)))
    end

    @testset "A surface that radiates with emissivity 0 lets no heat out" begin
        for disk in (false, true)
            cfg = ib_config(;
                surface_radiation=true, disk=DiskConfig(; enabled=disk), emissivity=0.0
            )
            msg = ib_message(() -> Erebus.check_surface_heat_loss(cfg))
            @test occursin("emissivity", msg)
        end
        # Without surface radiation the emissivity has no effect
        cfg = ib_config(; disk=DiskConfig(; enabled=true), emissivity=0.0)
        @test Erebus.check_surface_heat_loss(cfg) === nothing
    end

    @testset "A restart without heat loss stops too" begin
        closed = ib_config(; surface_temperature=:insulated, savematstep=1)
        mktempdir() do d
            ib_quiet(() -> simulation_loop(closed; output_path=d))
            ckpt = last(sort(filter(endswith(".jld2"), readdir(d; join=true))))
            for force in (false, true)
                out = joinpath(d, "restart")
                msg = ib_message() do
                    simulation_loop(
                        ib_config(; n_steps=2);
                        output_path=out,
                        restart_from=ckpt,
                        force_restart_config=force,
                    )
                end
                @test occursin("cannot lose heat", msg)
                @test !ispath(out)
            end
            out = joinpath(d, "cli")
            toml = joinpath(d, "restart.toml")
            output = OutputConfig(; output_dir=out, restart_from=ckpt)
            save_config(toml, ib_config(; n_steps=2, output))
            for force in (false, true)
                msg = ib_message(() -> run_simulation(toml; force_restart_config=force))
                @test occursin("cannot lose heat", msg)
                @test occursin("configs/default.toml", msg)
                @test !ispath(out)
            end
            # The same file runs on from step 1 once it asks for the closed box
            save_config(
                toml, ib_config(; surface_temperature=:insulated, n_steps=2, output)
            )
            @test run_simulation(toml).timestep == 2
            log = read(joinpath(out, "Erebus_run.log"), String)
            @test occursin("Resumed simulation from checkpoint", log)
            next = ib_config(; surface_temperature=:insulated, n_steps=2)
            st = ib_quiet() do
                simulation_loop(next; output_path=d, restart_from=ckpt)
            end
            @test st.timestep == 2
        end
    end

    @testset "Each switch alone is a heat loss" begin
        cases = (
            ib_config(; disk=DiskConfig(; enabled=true)),
            ib_config(; surface_radiation=true),
            ib_config(; atmosphere=AtmosphereConfig(; active=true)),
        )
        for cfg in cases
            @test Erebus.check_surface_heat_loss(cfg) === nothing
            st = ib_run(cfg)
            @test st.timestep == 1
            @test all(isfinite, st.markers.core.tkm)
        end
    end

    @testset "The default and the reaction files cool to a disk of 170 K" begin
        dir = joinpath(@__DIR__, "..", "configs")
        reaction = filter(startswith("hydrothermal_reaction_"), readdir(dir))
        @test length(reaction) == 8
        for file in ("default.toml", reaction...)
            cfg = load_config(joinpath(dir, file))
            @test Erebus.check_surface_heat_loss(cfg) === nothing
            @test cfg.disk.enabled && cfg.disk.model === :fixed
            @test isapprox(cfg.disk.t_ambient, 170.0; atol=1.0e-9)
        end
    end

    @testset "\"insulated\" together with a switch is an error" begin
        on = (
            (; disk=DiskConfig(; enabled=true)),
            (; atmosphere=AtmosphereConfig(; active=true)),
            (; surface_radiation=true),
        )
        for (name, kw) in zip(IB_SWITCHES, on)
            cfg = ib_config(; surface_temperature=:insulated, kw...)
            @test occursin(name, ib_message(() -> Erebus.validate_config(cfg)))
            @test_throws ArgumentError Erebus.check_surface_heat_loss(cfg)
        end
        closed = ib_config(; surface_temperature=:insulated)
        @test Erebus.validate_config(closed) === nothing
        @test Erebus.check_surface_heat_loss(closed) === nothing
    end

    @testset "The insulated box keeps the decay heat, each switch removes it" begin
        body = (; hr_al=true, T_rock=170.0, n_steps=10)
        box = ib_config(; surface_temperature=:insulated, body...)
        st = ib_run(box)
        # 26Al heat of the rock between the start and the end [J/m], from its activity
        th = box.thermodynamics
        tau = th.t_half_al / log(2.0)
        t0 = box.time.start_time * box.time.yearlength
        n_rock = count(<(3), st.markers.core.tm)
        cell = box.grid.xsize * box.grid.ysize / length(st.markers.core.tm)
        m = box.materials
        # The Al abundance is per kg of bulk rock, which is silicate and chondritic metal
        w_fe = Erebus.X_FE_REF_CHONDRITE
        rho_bulk =
            1.0 / (w_fe / box.coreformation.rho_metal + (1.0 - w_fe) / m.rhosolidm[1])
        q0 = th.f_al * th.ratio_al * th.E_al * rho_bulk
        decay =
            (1.0 - th.phim0) *
            n_rock *
            cell *
            q0 *
            (exp(-t0 / tau) - exp(-st.timesum / tau))
        rhocp(t) = (1.0 - th.phim0) * m.rhocpsolidm[t] + th.phim0 * m.rhocpfluidm[t]
        gain(s) = sum(cell * rhocp(s.tm[k]) * (s.tkm[k] - 170.0) for k in eachindex(s.tm))
        @test isapprox(gain(st.markers.core), decay; rtol=1.5e-2)
        for kw in (
            (; disk=DiskConfig(; enabled=true)),
            (; surface_radiation=true),
            (; atmosphere=AtmosphereConfig(; active=true)),
        )
            heat = gain(ib_run(ib_config(; kw..., body...)).markers.core)
            # Rounding alone gives a small positive gain, so the lower limit is not 0
            @test 0.01 * decay < heat < 0.9 * decay
        end
    end

    @testset "With the disk a hot body cools to the disk temperature" begin
        cfg = ib_config(; disk=DiskConfig(; enabled=true), n_steps=60, dt_yr=1.0e5)
        T_open = ib_run(cfg).markers.core.tkm
        @test all(T -> isapprox(T, 170.0; atol=0.5), T_open)
        # Without a sink the same body and its air reach the mean of their start temperatures
        box = ib_config(; surface_temperature=:insulated, n_steps=60, dt_yr=1.0e5)
        st = ib_run(box)
        core = st.markers.core
        m, phi = box.materials, box.thermodynamics.phim0
        capacity = [
            (1.0 - phi) * m.rhocpsolidm[t] + phi * m.rhocpfluidm[t] for t in core.tm
        ]
        T_mean = sum(capacity .* ifelse.(core.tm .< 3, 400.0, 170.0)) / sum(capacity)
        @test all(T -> isapprox(T, T_mean; atol=0.5), st.grids.tk2)
        # A few air markers next to the surface trail the grid by up to 3 K
        @test isapprox(sum(capacity .* core.tkm) / sum(capacity), T_mean; atol=0.5)
        @test all(T -> isapprox(T, T_mean; atol=5.0), core.tkm)
    end
end
