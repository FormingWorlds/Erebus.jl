using Erebus
using Logging
using StaticArrays
using Test

# Cooling body of radius R without heat sources, water or flow, in a box 2.8 R wide.
function _cooling_body_config(;
    dt_yr=1.0e3,
    DTmax=1.0e4,
    n_steps=30,
    R=10.0e3,
    nodes=17,
    spherical=true,
    surface=:sticky_air,
    kw...,
)
    L = 2.8 * R
    v3(a, b, c) = SVector(Float64(a), Float64(b), Float64(c))
    return SimulationConfig(;
        grid=GridConfig(; Nx=nodes, Ny=nodes, xsize=L, ysize=L),
        geometry=GeometryConfig(;
            rplanet=R,
            rcrust=R,
            xcenter=L / 2,
            ycenter=L / 2,
            spherical_metric=spherical,
            spherical_flow=spherical,
        ),
        time=TimeConfig(;
            dt_initial=dt_yr,
            dt_longest=dt_yr,
            DTmax,
            start_time=1.0e6,
            endtime=1.0e9,
            n_steps,
        ),
        solver=SolverConfig(; seed=42),
        disk=DiskConfig(; enabled=true),
        materials=MaterialConfig(;
            alphasolidm=v3(0, 0, 0),
            alphafluidm=v3(0, 0, 0),
            kphim0=v3(1e-30, 1e-30, 1e-30),
            tkm0=v3(400, 400, 170),
            XWsolidm_init=v3(0, 0, 0),
        ),
        thermodynamics=ThermalConfig(;
            phim0=1e-4,
            hr_al=false,
            hr_fe=false,
            ice_latent_heat=false,
            thermal_buoyancy=false,
            surface_temperature=surface,
        ),
        poroelasticity=PoroelasticConfig(; hydrofracture=false),
        reaction=ReactionConfig(; active=false),
        melting=MeltingConfig(; active=false),
        venting=VentingConfig(; active=false),
        output=OutputConfig(; savematstep=100000),
        kw...,
    )
end

function _warnings_of(f)
    log = Test.TestLogger(; min_level=Logging.Warn)
    with_logger(f, log)
    return filter(m -> occursin("spherical heat term", m), [r.message for r in log.logs])
end

@testset "Step bound of the explicit spherical heat term" begin
    @testset "The bound is the heat capacity of the box over the heat that the term moves" begin
        bound(; kw...) = Erebus.spherical_term_step_bound(_cooling_body_config(; kw...))
        b = bound()
        # Box 28 km wide, 3.0e6 J/m^3/K and 3000 W/m/K: 2.4955e11 s
        @test isapprox(b, 2.4955e11 / Erebus.SECONDS_PER_YEAR; rtol=1e-3)
        # It grows with the area of the box and does not depend on the number of nodes
        @test isapprox(bound(; R=20.0e3), 4 * b; rtol=1e-12)
        @test isapprox(bound(; nodes=33), b; rtol=1e-12)
        # Without the term, or with the rock conductivity at the surface, there is no bound
        @test bound(; spherical=false) == Inf
        @test bound(; surface=:fixed) == Inf
    end

    @testset "The configuration warns above the bound and is silent below it" begin
        b = Erebus.spherical_term_step_bound(_cooling_body_config())
        at(dt; kw...) =
            _warnings_of(() -> validate_config(_cooling_body_config(; dt_yr=dt, kw...)))
        @test isempty(at(0.99 * b))
        above = at(1.01 * b)
        @test length(above) == 1
        @test occursin("time.dt_longest", only(above))
        # The default limit of 20 K bounds the size of a swing but does not stop it
        @test length(at(1.01 * b; DTmax=20.0)) == 1
    end

    @testset "A conductivity closure warns when the temperature limit is above 20 K" begin
        melt = MeltingConfig(; active=true, soft_turbulence=true)
        at(DTmax; kw...) =
            _warnings_of(() -> validate_config(_cooling_body_config(; DTmax, kw...)))
        @test isempty(at(20.0; melting=melt))
        above = at(20.1; melting=melt)
        @test length(above) == 1
        @test occursin("time.DTmax", only(above))
        # Without a closure the conductivity of the rock is uniform and the term is stable
        @test isempty(at(500.0))
        @test isempty(at(500.0; melting=melt, spherical=false))
    end

    @testset "A cooling body never warms below the bound, and swings far above it" begin
        b = Erebus.spherical_term_step_bound(_cooling_body_config())
        function rock_range(dt_yr, n_steps)
            st = mktempdir() do dir
                simulation_loop(_cooling_body_config(; dt_yr, n_steps); output_path=dir)
            end
            m = st.markers.core
            return extrema(m.tkm[m.tm .< 3])
        end
        T_disk = 170.0
        lo, hi = rock_range(0.95 * b, 30)
        @test hi <= 400.0 + 0.01
        @test lo >= T_disk - 0.5
        # With 17 steps of 1e5 yr the surface heats itself above the start temperature of 400 K
        @test isapprox(rock_range(1.0e5, 17)[2], 743.0; atol=150.0)
    end
end
