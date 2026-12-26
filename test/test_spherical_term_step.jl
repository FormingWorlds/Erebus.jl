using Erebus
using Logging
using StaticArrays
using Test

# Cooling body of radius R without heat sources, water or flow, in a box `width` R wide.
function _cooling_body_config(;
    dt_yr=1.0e3,
    DTmax=1.0e4,
    n_steps=30,
    R=10.0e3,
    nodes=17,
    spherical=true,
    surface=:sticky_air,
    width=2.8,
    stretch=1,
    reg_cells=0.5,
    kw...,
)
    L = width * R
    v3(a, b, c) = SVector(Float64(a), Float64(b), Float64(c))
    return SimulationConfig(;
        grid=GridConfig(;
            Nx=stretch * (nodes - 1) + 1, Ny=nodes, xsize=stretch * L, ysize=L
        ),
        geometry=GeometryConfig(;
            rplanet=R,
            rcrust=R,
            xcenter=stretch * L / 2,
            ycenter=L / 2,
            spherical_metric=spherical,
            spherical_flow=spherical,
            metric_regularization_cells=reg_cells,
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
        # One step spreads the heat over the short side of a long box only
        @test isapprox(bound(; stretch=3), b; rtol=1e-12)
        # In a wide box the air next to the body cools more than the mean of the box
        mean_only = b * (10.0 / 2.8)^2
        extra = 0.5 * log(10.0 / sqrt(pi)) - 0.375
        @test isapprox(bound(; width=10.0), mean_only * (1.0 - extra); rtol=1e-12)
        # Beyond 10 radii of air the size of the box does not matter
        @test isapprox(bound(; width=40.0), bound(; width=30.0); rtol=1e-12)
        @test bound(; width=30.0) > bound(; width=10.0)
    end

    @testset "The configuration warns above the bound and is silent below it" begin
        b = Erebus.spherical_term_step_bound(_cooling_body_config())
        at(dt; DTmax=20.0) =
            _warnings_of(() -> validate_config(_cooling_body_config(; dt_yr=dt, DTmax)))
        @test isempty(at(0.99 * b))
        above = at(1.01 * b)
        @test length(above) == 1
        @test occursin("time.dt_longest", only(above))
        # Below the bound a sudden step of the surface temperature still undershoots, so a
        # limit above 20 K warns on its own
        dip = at(0.99 * b; DTmax=20.1)
        @test length(dip) == 1
        @test occursin("time.DTmax", only(dip))
        @test length(at(1.01 * b; DTmax=20.1)) == 2
    end

    @testset "A regularization of less than a quarter of a cell warns" begin
        at(reg_cells) = _warnings_of(
            () -> validate_config(
                _cooling_body_config(; DTmax=20.0, surface=:fixed, reg_cells)
            ),
        )
        @test isempty(at(0.25))
        low = at(0.2)
        @test length(low) == 1
        @test occursin("metric_regularization_cells", only(low))
    end

    @testset "A conductivity closure warns when the temperature limit is above 20 K" begin
        melt = MeltingConfig(; active=true, soft_turbulence=true)
        at(DTmax; surface=:fixed, kw...) = _warnings_of(
            () -> validate_config(_cooling_body_config(; DTmax, surface, kw...))
        )
        @test isempty(at(20.0; melting=melt))
        above = at(20.1; melting=melt)
        @test length(above) == 1
        @test occursin("time.DTmax", only(above))
        # With rock of one conductivity up to a fixed surface the term is stable
        @test isempty(at(500.0))
        @test isempty(at(500.0; melting=melt, spherical=false))
    end

    @testset "In a wide box the undershoot below the bound stays below the jump" begin
        T_rock, T_disk = 400.0, 170.0
        b = Erebus.spherical_term_step_bound(_cooling_body_config(; width=8.0, nodes=33))
        function lowest(dt_yr, n_steps)
            st = mktempdir() do dir
                cfg = _cooling_body_config(; dt_yr, n_steps, width=8.0, nodes=33)
                simulation_loop(cfg; output_path=dir)
            end
            m = st.markers.core
            return minimum(m.tkm[m.tm .< 3])
        end
        first_lo = lowest(0.95 * b, 1)
        @test T_disk - (T_rock - T_disk) <= first_lo <= T_disk - 20.0
        @test T_disk - lowest(0.95 * b, 40) <= 0.1 * (T_disk - first_lo)
    end

    @testset "Below the bound a swing dies out, above it a swing grows" begin
        b = Erebus.spherical_term_step_bound(_cooling_body_config())
        function rock_range(dt_yr, n_steps)
            st = mktempdir() do dir
                simulation_loop(_cooling_body_config(; dt_yr, n_steps); output_path=dir)
            end
            m = st.markers.core
            return extrema(m.tkm[m.tm .< 3])
        end
        T_rock, T_disk = 400.0, 170.0
        first_lo, first_hi = rock_range(0.95 * b, 1)
        late_lo, late_hi = rock_range(0.95 * b, 60)
        # The sudden step of 230 K at the surface undershoots by less than 0.95 of its size
        @test T_disk - 0.95 * (T_rock - T_disk) <= first_lo <= T_disk - 20.0
        @test T_disk - late_lo <= 0.05 * (T_disk - first_lo)
        @test max(first_hi, late_hi) <= T_rock + 0.01
        # A tenth of the bound cools without an undershoot
        @test rock_range(0.1 * b, 10)[1] >= T_disk - 0.01
        # 18 steps of 1e5 yr, 13 times the bound: the surface heats itself above 400 K
        @test isapprox(rock_range(1.0e5, 18)[2], 1067.0; atol=300.0)
    end
end
