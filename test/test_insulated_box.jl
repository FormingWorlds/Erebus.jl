using Erebus
using StaticArrays
using Test

# Small dry-rock disc in air on 17 x 17 nodes: no isotopes, no flow, no reaction. A planar
# body conserves the heat that is summed over its markers.
function ib_config(;
    surface_temperature=:sticky_air,
    surface_radiation=false,
    hr_al=false,
    T_rock=400.0,
    T_air=170.0,
    disk=DiskConfig(; enabled=false, t_ambient=170.0),
    atmosphere=AtmosphereConfig(; active=false),
    n_steps=1,
    dt_yr=2.0e4,
    savematstep=100,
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
            surface_temperature=surface_temperature,
        ),
        poroelasticity=PoroelasticConfig(; hydrofracture=false),
        reaction=ReactionConfig(; active=false),
        melting=MeltingConfig(; active=false),
        venting=VentingConfig(; active=false),
        disk=disk,
        atmosphere=atmosphere,
        output=OutputConfig(; savematstep=savematstep),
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
    end

    @testset "A restart without heat loss stops too" begin
        closed = ib_config(; surface_temperature=:insulated, savematstep=1)
        mktempdir() do d
            ib_quiet(() -> simulation_loop(closed; output_path=d))
            ckpt = last(sort(filter(endswith(".jld2"), readdir(d; join=true))))
            msg = ib_message() do
                simulation_loop(
                    ib_config(; n_steps=2);
                    output_path=d,
                    restart_from=ckpt,
                    force_restart_config=true,
                )
            end
            @test occursin("insulated", msg)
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

    @testset "The insulated box keeps the decay heat, the disk removes it" begin
        body = (; hr_al=true, T_rock=170.0, n_steps=10)
        box = ib_config(; surface_temperature=:insulated, body...)
        open = ib_config(; disk=DiskConfig(; enabled=true), body...)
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
        @test gain(ib_run(open).markers.core) < 0.9 * decay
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
