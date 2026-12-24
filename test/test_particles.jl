using Test
using Erebus
using Random
using StaticArrays

include("test_helpers.jl")

@testset "Particles" begin
    coords_test = test_grid_coordinates()
    Nx = coords_test.Nx
    Ny = coords_test.Ny
    dx = coords_test.dx
    dy = coords_test.dy
    xsize = coords_test.xsize
    ysize = coords_test.ysize
    xcenter = coords_test.xcenter
    ycenter = coords_test.ycenter
    x = coords_test.x
    y = coords_test.y
    xp = coords_test.xp
    yp = coords_test.yp
    xvx = coords_test.xvx
    yvx = coords_test.yvx
    xvy = coords_test.xvy
    yvy = coords_test.yvy
    Nx1 = coords_test.Nx1
    Ny1 = coords_test.Ny1
    start_marknum = coords_test.start_marknum
    jmin_basic = coords_test.jmin_basic
    imin_basic = coords_test.imin_basic
    jmax_basic = coords_test.jmax_basic
    imax_basic = coords_test.imax_basic
    jmin_vx = coords_test.jmin_vx
    imin_vx = coords_test.imin_vx
    jmax_vx = coords_test.jmax_vx
    imax_vx = coords_test.imax_vx
    jmin_vy = coords_test.jmin_vy
    imin_vy = coords_test.imin_vy
    jmax_vy = coords_test.jmax_vy
    imax_vy = coords_test.imax_vy
    jmin_p = coords_test.jmin_p
    imin_p = coords_test.imin_p
    jmax_p = coords_test.jmax_p
    imax_p = coords_test.imax_p
    Nxmc = coords_test.Nxmc
    Nymc = coords_test.Nymc
    Nxm = coords_test.Nxm
    Nym = coords_test.Nym
    dxm = coords_test.dxm
    dym = coords_test.dym
    xxm = coords_test.xxm
    yym = coords_test.yym
    jmin_m = coords_test.jmin_m
    imin_m = coords_test.imin_m
    jmax_m = coords_test.jmax_m
    imax_m = coords_test.imax_m
    rng = MersenneTwister(42)
    etamin = 1.0e+12

    @testset "setup_interpolated_properties(): dimensions and zero-initialization" begin
        props = Erebus.setup_interpolated_properties(coords_test)
        (
            ETA0SUM,
            ETASUM,
            GGGSUM,
            SXYSUM,
            COHSUM,
            TENSUM,
            FRISUM,
            WTSUM,
            RHOXSUM,
            RHOFXSUM,
            KXSUM,
            PHIXSUM,
            RXSUM,
            WTXSUM,
            RHOYSUM,
            RHOFYSUM,
            KYSUM,
            PHIYSUM,
            RYSUM,
            WTYSUM,
            RHOSUM,
            RHOCPSUM,
            ALPHASUM,
            ALPHAFSUM,
            HRSUM,
            GGGPSUM,
            SXXSUM,
            TKSUM,
            PHISUM,
            DMPSUM,
            DHPSUM,
            XWSSUM,
            WTPSUM,
        ) = props

        # 1. Basic grid accumulation tensors: (Ny, Nx)
        for arr in [ETA0SUM, ETASUM, GGGSUM, SXYSUM, COHSUM, TENSUM, FRISUM, WTSUM]
            @test size(arr) == (Ny, Nx)
            @test all(iszero, arr)
        end

        # 2. Staggered grid accumulation tensors: (Ny1, Nx1)
        staggered_accum = [
            RHOXSUM,
            RHOFXSUM,
            KXSUM,
            PHIXSUM,
            RXSUM,
            WTXSUM,
            RHOYSUM,
            RHOFYSUM,
            KYSUM,
            PHIYSUM,
            RYSUM,
            WTYSUM,
            RHOSUM,
            RHOCPSUM,
            ALPHASUM,
            ALPHAFSUM,
            HRSUM,
            GGGPSUM,
            SXXSUM,
            TKSUM,
            PHISUM,
            DMPSUM,
            DHPSUM,
            XWSSUM,
            WTPSUM,
        ]
        for arr in staggered_accum
            @test size(arr) == (Ny1, Nx1)
            @test all(iszero, arr)
        end
    end # testset "setup_interpolated_properties()"

    @testset "reset_interpolated_properties!(): zeroing guarantees" begin
        props = Erebus.setup_interpolated_properties(coords_test)
        (
            ETA0SUM,
            ETASUM,
            GGGSUM,
            SXYSUM,
            COHSUM,
            TENSUM,
            FRISUM,
            WTSUM,
            RHOXSUM,
            RHOFXSUM,
            KXSUM,
            PHIXSUM,
            RXSUM,
            WTXSUM,
            RHOYSUM,
            RHOFYSUM,
            KYSUM,
            PHIYSUM,
            RYSUM,
            WTYSUM,
            RHOSUM,
            RHOCPSUM,
            ALPHASUM,
            ALPHAFSUM,
            HRSUM,
            GGGPSUM,
            SXXSUM,
            TKSUM,
            PHISUM,
            DMPSUM,
            DHPSUM,
            XWSSUM,
            WTPSUM,
        ) = props

        # Fill with non-zero values
        for arr in [
            ETA0SUM,
            ETASUM,
            GGGSUM,
            SXYSUM,
            COHSUM,
            TENSUM,
            FRISUM,
            WTSUM,
            RHOXSUM,
            RHOFXSUM,
            KXSUM,
            PHIXSUM,
            RXSUM,
            WTXSUM,
            RHOYSUM,
            RHOFYSUM,
            KYSUM,
            PHIYSUM,
            RYSUM,
            WTYSUM,
            RHOSUM,
            RHOCPSUM,
            ALPHASUM,
            ALPHAFSUM,
            HRSUM,
            GGGPSUM,
            SXXSUM,
            TKSUM,
            PHISUM,
            WTPSUM,
        ]
            fill!(arr, 42.0)
        end
        @test any(!iszero, ETA0SUM)
        @test any(!iszero, WTPSUM)

        Erebus.reset_interpolated_properties!(
            ETA0SUM,
            ETASUM,
            GGGSUM,
            SXYSUM,
            COHSUM,
            TENSUM,
            FRISUM,
            WTSUM,
            RHOXSUM,
            RHOFXSUM,
            KXSUM,
            PHIXSUM,
            RXSUM,
            WTXSUM,
            RHOYSUM,
            RHOFYSUM,
            KYSUM,
            PHIYSUM,
            RYSUM,
            WTYSUM,
            RHOSUM,
            RHOCPSUM,
            ALPHASUM,
            ALPHAFSUM,
            HRSUM,
            GGGPSUM,
            SXXSUM,
            TKSUM,
            PHISUM,
            WTPSUM,
        )

        for arr in [
            ETA0SUM,
            ETASUM,
            GGGSUM,
            SXYSUM,
            COHSUM,
            TENSUM,
            FRISUM,
            WTSUM,
            RHOXSUM,
            RHOFXSUM,
            KXSUM,
            PHIXSUM,
            RXSUM,
            WTXSUM,
            RHOYSUM,
            RHOFYSUM,
            KYSUM,
            PHIYSUM,
            RYSUM,
            WTYSUM,
            RHOSUM,
            RHOCPSUM,
            ALPHASUM,
            ALPHAFSUM,
            HRSUM,
            GGGPSUM,
            SXXSUM,
            TKSUM,
            PHISUM,
            WTPSUM,
        ]
            @test all(iszero, arr)
        end
    end # testset "reset_interpolated_properties!()"

    @testset "reset_thermochemical_properties!(): thermochemical zeroing" begin
        DMPSUM = fill(1.0e-5, Ny1, Nx1)
        DHPSUM = fill(2.0e-3, Ny1, Nx1)
        WTPSUM = fill(4.0, Ny1, Nx1)

        Erebus.reset_thermochemical_properties!(DMPSUM, DHPSUM, WTPSUM)
        @test all(iszero, DMPSUM)
        @test all(iszero, DHPSUM)
        @test all(iszero, WTPSUM)
    end # testset "reset_thermochemical_properties!()"

    @testset "setup_marker_properties() & helpers: vector allocation and types" begin
        n_markers = 500
        (xm, ym, tm, tkm, sxxm, sxym, etavpm, phim, phinewm, pfm0, XWsolidm, XWsolidm0, Fm) = Erebus.setup_marker_properties(
            n_markers
        )

        for v in
            [xm, ym, tkm, sxxm, sxym, etavpm, phim, phinewm, pfm0, XWsolidm, XWsolidm0, Fm]
            @test length(v) == n_markers
            @test eltype(v) == Float64
            @test all(iszero, v)
        end
        @test length(tm) == n_markers
        @test eltype(tm) == Int
        @test all(iszero, tm)

        helpers = Erebus.setup_marker_properties_helpers(n_markers)
        for h in helpers
            @test length(h) == n_markers
            @test eltype(h) == Float64
            @test all(iszero, h)
        end

        mdis, mnum = Erebus.setup_marker_geometry_helpers()
        @test size(mdis) == (Nym, Nxm)
        @test size(mnum) == (Nym, Nxm)
        @test eltype(mdis) == Float64
        @test eltype(mnum) == Int
    end # testset "setup_marker_properties()"

    @testset "define_markers!() & compute_marker_properties!(): planetary zoning and bounds" begin
        marknum = start_marknum
        (xm, ym, tm, tkm, sxxm, sxym, etavpm, phim, phinewm, pfm0, XWsolidm, XWsolidm0, Fm) = Erebus.setup_marker_properties(
            marknum
        )
        (rhototalm, rhocptotalm, etatotalm, hrtotalm, ktotalm, tkm_rhocptotalm, etafluidcur_inv_kphim, inv_gggtotalm, fricttotalm, cohestotalm, tenstotalm, rhofluidcur, alphasolidcur, alphafluidcur) = Erebus.setup_marker_properties_helpers(
            marknum
        )

        Erebus.define_markers!(
            xm,
            ym,
            tm,
            phim,
            etavpm,
            rhototalm,
            rhocptotalm,
            etatotalm,
            hrtotalm,
            ktotalm,
            tkm,
            inv_gggtotalm,
            fricttotalm,
            cohestotalm,
            tenstotalm,
            rhofluidcur,
            alphasolidcur,
            alphafluidcur,
            XWsolidm0;
            randomized=false,
            rcrust_val=40_000.0,
            rplanet_val=50_000.0,
        )

        # 1. Planetary spatial zoning invariant: 3-zone core, crust, sticky-air discrimination
        @test count(==(1), tm) > 0
        @test count(==(2), tm) > 0
        @test count(==(3), tm) > 0

        cx, cy = xcenter, ycenter
        r_crust_test = 40_000.0
        r_planet_test = 50_000.0
        for m in 1:marknum
            r = Erebus.distance(xm[m], ym[m], cx, cy)
            if r < r_planet_test
                if r > r_crust_test
                    @test tm[m] == 2  # Crust
                else
                    @test tm[m] == 1  # Core / mantle
                end
            else
                @test tm[m] == 3  # Sticky air / space
            end
        end

        # 2. Marker property computation
        hrsolidm, hrfluidm = start_hrsolidm, start_hrfluidm
        for m in 1:marknum
            Erebus.compute_marker_properties!(
                m,
                tm,
                tkm,
                rhototalm,
                rhocptotalm,
                etatotalm,
                hrtotalm,
                ktotalm,
                tkm_rhocptotalm,
                etafluidcur_inv_kphim,
                hrsolidm,
                hrfluidm,
                phim,
                XWsolidm0,
                marker_property_mode,
            )
        end

        # 3. Physical property bounds across all markers
        for m in 1:marknum
            # Density positivity
            @test rhototalm[m] > 0.0
            @test 1.0 <= rhototalm[m] <= 5000.0

            # Heat capacity positivity
            @test rhocptotalm[m] > 0.0

            # Thermal conductivity positivity
            @test ktotalm[m] > 0.0

            # Viscosity floor
            @test etatotalm[m] >= etamin

            # Porosity bounds
            @test phimin <= phim[m] <= phimax

            # Sticky air has zero radiogenic heating
            if tm[m] == 3
                @test isapprox(hrtotalm[m], 0.0; atol=1e-12)
            else
                @test hrtotalm[m] >= 0.0
            end
        end

        # 4. Thermal buoyancy and fluid density integration
        rhof_test = zeros(3)
        tm_test = [1, 2, 3]
        tk_test = [200.0, 373.0, 300.0]
        rhotot_test = zeros(3)
        rhocptot_test = zeros(3)
        etatot_test = zeros(3)
        hrtot_test = zeros(3)
        ktot_test = zeros(3)
        tkm_rhocptot_test = zeros(3)
        eta_inv_k_test = zeros(3)
        phi_test = [0.1, 0.1, phimin]
        xw_test = [0.0, 0.0, 0.0]

        for idx in 1:3
            Erebus.compute_marker_properties!(
                idx,
                tm_test,
                tk_test,
                rhotot_test,
                rhocptot_test,
                etatot_test,
                hrtot_test,
                ktot_test,
                tkm_rhocptot_test,
                eta_inv_k_test,
                hrsolidm,
                hrfluidm,
                phi_test,
                xw_test,
                marker_property_mode,
                rhof_test;
                thermal_buoyancy=true,
                alphafluid=2.0e-4,
                tmfluidphase_val=273.0,
            )
        end

        # Sub-freezing marker (T = 200 K) -> default mass-conserving pore-ice density (1000 kg/m^3)
        @test isapprox(rhof_test[1], 1000.0; rtol=1e-12)
        # Explicit crystalline ice density override (917 kg/m^3)
        Erebus.compute_marker_properties!(
            1,
            tm_test,
            tk_test,
            rhotot_test,
            rhocptot_test,
            etatot_test,
            hrtot_test,
            ktot_test,
            tkm_rhocptot_test,
            eta_inv_k_test,
            hrsolidm,
            hrfluidm,
            phi_test,
            xw_test,
            marker_property_mode,
            rhof_test;
            thermal_buoyancy=true,
            alphafluid=2.0e-4,
            tmfluidphase_val=273.0,
            rho_ice_val=917.0,
        )
        @test isapprox(rhof_test[1], 917.0; rtol=1e-12)
        # Mode 1 fluid heat capacity also honors rho_ice and rejects non-positive rho_ice
        @test isapprox(
            Erebus.compute_rhocpfluidm(200.0, 1; rho_ice=1000.0),
            1000.0 * 7.67 * 200.0;
            rtol=1e-12,
        )
        @test isapprox(
            Erebus.compute_rhocpfluidm(200.0, 1; rho_ice=917.0),
            917.0 * 7.67 * 200.0;
            rtol=1e-12,
        )
        @test_throws DomainError Erebus.compute_rhocpfluidm(200.0, 1; rho_ice=0.0)
        # Hot rock marker (T = 373 K) -> thermal expansion (density drops below 1000)
        @test rhof_test[2] < 1000.0
        @test isapprox(rhof_test[2], 1000.0 * (1.0 - 2.0e-4 * 100.0); rtol=1e-12)
        # Sticky air marker -> density is 1.0
        @test isapprox(rhof_test[3], 1.0; rtol=1e-12)
        @test isapprox(hrtot_test[3], 0.0; atol=1e-12)
        # Direct compute_marker_properties! with compute_hr=true and reaction_active=true scales hrsolidm by f_D(XW)
        xw_test[2] = 0.6
        Erebus.compute_marker_properties!(
            2,
            tm_test,
            tk_test,
            rhotot_test,
            rhocptot_test,
            etatot_test,
            hrtot_test,
            ktot_test,
            tkm_rhocptot_test,
            eta_inv_k_test,
            hrsolidm,
            hrfluidm,
            phi_test,
            xw_test,
            marker_property_mode,
            rhof_test;
            compute_hr=true,
            reaction_active=true,
        )
        @test isapprox(
            hrtot_test[2],
            (1.0 - phi_test[2]) *
            hrsolidm[2] *
            Erebus.anhydrous_silicate_volume_fraction(0.6) + phi_test[2] * hrfluidm[2];
            rtol=1e-13,
        )
    end

    @testset "Marker Initialization Clamping and Uniform Composition Option" begin
        # 1. High XWsolidm_init (0.85) and phim0 (0.80) with randomized = true clamp cleanly to bounds
        cfg_high = SimulationConfig(;
            grid=GridConfig(; Nx=17, Ny=17, xsize=40_000.0, ysize=40_000.0),
            geometry=GeometryConfig(;
                spherical_metric=true,
                spherical_flow=true,
                gravity_mode=:enclosed_mass,
                rplanet=15_000.0,
                rcrust=15_000.0,
                xcenter=20_000.0,
                ycenter=20_000.0,
            ),
            time=TimeConfig(; n_steps=1, dt_initial=0.01, dt_longest=0.01),
            solver=SolverConfig(;
                hydromech_solver=:direct, randomize_composition=true, seed=42
            ),
            thermodynamics=ThermalConfig(; phim0=0.80, surface_temperature=:insulated),
            materials=MaterialConfig(;
                tkm0=SVector{3,Float64}([300.0, 300.0, 300.0]),
                XWsolidm_init=SVector{3,Float64}([0.85, 0.85, NaN]),
            ),
            reaction=ReactionConfig(; active=true),
            output=OutputConfig(; savematstep=0, save_final=false, telemetrystep=1000),
        )
        mktempdir() do outdir
            st_init, _, _, tio_i, _ = Erebus.init_simulation(cfg_high; output_path=outdir)
            tio_i !== nothing && close(tio_i)
            rock_init = findall(
                m -> st_init.markers.core.tm[m] < 3, 1:length(st_init.markers)
            )
            @test all(
                m ->
                    cfg_high.poroelasticity.phimin <=
                    st_init.markers.core.phim[m] <=
                    cfg_high.poroelasticity.phimax,
                rock_init,
            )
            @test all(m -> 0.0 <= st_init.markers.core.XWsolidm0[m] <= 1.0, rock_init)

            st_hi = Erebus.simulation_loop(cfg_high; output_path=outdir)
            core_hi = st_hi.markers.core
            rock_hi = findall(m -> core_hi.tm[m] < 3, 1:length(st_hi.markers))
            @test length(rock_hi) > 50
            @test all(
                m ->
                    cfg_high.poroelasticity.phimin <=
                    core_hi.phim[m] <=
                    cfg_high.poroelasticity.phimax,
                rock_hi,
            )
            @test all(m -> 0.0 <= core_hi.XWsolidm0[m] <= 1.0, rock_hi)
        end
        @test_throws ArgumentError validate_config(
            SimulationConfig(;
                materials=MaterialConfig(;
                    XWsolidm_init=SVector{3,Float64}([1.2, 0.5, NaN])
                ),
            ),
        )
        @test_throws ArgumentError validate_config(
            SimulationConfig(;
                materials=MaterialConfig(;
                    XWsolidm_init=SVector{3,Float64}([-0.1, 0.5, NaN])
                ),
            ),
        )

        # 2. randomize_composition = false sets uniform phim0 and XWsolidm_init while keeping position jitter
        cfg_unif = SimulationConfig(;
            grid=cfg_high.grid,
            geometry=cfg_high.geometry,
            time=cfg_high.time,
            solver=SolverConfig(;
                hydromech_solver=:direct, randomize_composition=false, seed=42
            ),
            thermodynamics=ThermalConfig(; phim0=0.35),
            materials=MaterialConfig(;
                tkm0=SVector{3,Float64}([200.0, 200.0, 170.0]),
                XWsolidm_init=SVector{3,Float64}([0.25, 0.25, NaN]),
            ),
            reaction=ReactionConfig(; active=true),
            output=cfg_high.output,
        )
        mktempdir() do outdir
            st_u, crd_u, _, tio_u, _ = Erebus.init_simulation(cfg_unif; output_path=outdir)
            tio_u !== nothing && close(tio_u)
            core_u = st_u.markers.core
            rock_u = findall(m -> core_u.tm[m] < 3, 1:length(st_u.markers))
            @test all(m -> isapprox(core_u.phim[m], 0.35; atol=1e-15), rock_u)
            @test all(m -> isapprox(core_u.XWsolidm0[m], 0.25; atol=1e-15), rock_u)
            # Sub-cell position jitter remains active
            offsets = [mod(core_u.xm[m], crd_u.dxm) / crd_u.dxm for m in rock_u]
            @test 0.5 < (maximum(offsets) - minimum(offsets)) <= 1.0
        end
    end

    @testset "Config-Driven Marker Initialization (phim0_val and XWsolidm_init_val)" begin
        marknum = start_marknum
        (xm, ym, tm, tkm, sxxm, sxym, etavpm, phim, phinewm, pfm0, XWsolidm, XWsolidm0, Fm) = Erebus.setup_marker_properties(
            marknum
        )
        (rhototalm, rhocptotalm, etatotalm, hrtotalm, ktotalm, tkm_rhocptotalm, etafluidcur_inv_kphim, inv_gggtotalm, fricttotalm, cohestotalm, tenstotalm, rhofluidcur, alphasolidcur, alphafluidcur) = Erebus.setup_marker_properties_helpers(
            marknum
        )

        custom_phim0 = 0.35
        custom_XW = SVector{3,Float64}([0.0, 0.0, 0.0])

        Erebus.define_markers!(
            xm,
            ym,
            tm,
            phim,
            etavpm,
            rhototalm,
            rhocptotalm,
            etatotalm,
            hrtotalm,
            ktotalm,
            tkm,
            inv_gggtotalm,
            fricttotalm,
            cohestotalm,
            tenstotalm,
            rhofluidcur,
            alphasolidcur,
            alphafluidcur,
            XWsolidm0;
            randomized=false,
            rcrust_val=40_000.0,
            rplanet_val=50_000.0,
            phim0_val=custom_phim0,
            XWsolidm_init_val=custom_XW,
        )

        planet_markers = findall(m -> tm[m] in (1, 2), 1:marknum)
        @test length(planet_markers) > 100
        @test isapprox(phim[planet_markers[1]], custom_phim0; atol=1e-12)
        for m in planet_markers
            @test isapprox(phim[m], custom_phim0; atol=1e-12)
            @test isapprox(XWsolidm0[m], 0.0; atol=1e-12)
        end
    end

    @testset "fix(), fix_distances(), and fix_weights(): bilinear interpolation axioms" begin
        # 1. Coordinate clamping outside domain
        # Far left and above domain: must clamp to (imin, jmin)
        i_cl, j_cl = Erebus.fix(
            -10.0 * dx,
            -10.0 * dy,
            x,
            y,
            dx,
            dy,
            jmin_basic,
            jmax_basic,
            imin_basic,
            imax_basic,
        )
        @test j_cl == jmin_basic
        @test i_cl == imin_basic

        # Far right and below domain: must clamp to (imax, jmax) across all staggered grids
        # Basic grid clamp
        i_cr, j_cr = Erebus.fix(
            xsize + 10.0 * dx,
            ysize + 10.0 * dy,
            x,
            y,
            dx,
            dy,
            jmin_basic,
            jmax_basic,
            imin_basic,
            imax_basic,
        )
        @test j_cr == jmax_basic
        @test i_cr == imax_basic

        # Vx grid clamp
        i_vx, j_vx = Erebus.fix(
            xsize + 10.0 * dx,
            ysize + 10.0 * dy,
            xvx,
            yvx,
            dx,
            dy,
            jmin_vx,
            jmax_vx,
            imin_vx,
            imax_vx,
        )
        @test j_vx == jmax_vx
        @test i_vx == imax_vx

        # Vy grid clamp
        i_vy, j_vy = Erebus.fix(
            xsize + 10.0 * dx,
            ysize + 10.0 * dy,
            xvy,
            yvy,
            dx,
            dy,
            jmin_vy,
            jmax_vy,
            imin_vy,
            imax_vy,
        )
        @test j_vy == jmax_vy
        @test i_vy == imax_vy

        # P grid clamp
        i_p, j_p = Erebus.fix(
            xsize + 10.0 * dx,
            ysize + 10.0 * dy,
            xp,
            yp,
            dx,
            dy,
            jmin_p,
            jmax_p,
            imin_p,
            imax_p,
        )
        @test j_p == jmax_p
        @test i_p == imax_p

        # 2. fix_distances(): bilinear distance decomposition axioms
        cx_dist, cy_dist = 0.35 * xsize, 0.65 * ysize
        i_d, j_d, dxmj, dymi = Erebus.fix_distances(
            cx_dist, cy_dist, x, y, dx, dy, jmin_basic, jmax_basic, imin_basic, imax_basic
        )
        @test isapprox(dxmj, cx_dist - x[j_d]; rtol=1e-12)
        @test isapprox(dymi, cy_dist - y[i_d]; rtol=1e-12)
        @test 0.0 <= dxmj <= dx
        @test 0.0 <= dymi <= dy

        # 3. Partition of unity: sum of weights equals 1.0 across all grid types
        coords_test = [
            (0.23 * xsize, 0.45 * ysize),
            (0.78 * xsize, 0.12 * ysize),
            (0.50 * xsize, 0.50 * ysize),
        ]
        for (cx, cy) in coords_test
            # Basic grid
            _, _, w_b = Erebus.fix_weights(
                cx, cy, x, y, dx, dy, jmin_basic, jmax_basic, imin_basic, imax_basic
            )
            @test isapprox(sum(w_b), 1.0; rtol=1e-12)
            @test all(0.0 .<= w_b .<= 1.0)

            # Pressure grid
            _, _, w_p = Erebus.fix_weights(
                cx, cy, xp, yp, dx, dy, jmin_p, jmax_p, imin_p, imax_p
            )
            @test isapprox(sum(w_p), 1.0; rtol=1e-12)
            @test all(0.0 .<= w_p .<= 1.0)

            # Vx grid
            _, _, w_vx = Erebus.fix_weights(
                cx, cy, xvx, yvx, dx, dy, jmin_vx, jmax_vx, imin_vx, imax_vx
            )
            @test isapprox(sum(w_vx), 1.0; rtol=1e-12)
            @test all(0.0 .<= w_vx .<= 1.0)

            # Vy grid
            _, _, w_vy = Erebus.fix_weights(
                cx, cy, xvy, yvy, dx, dy, jmin_vy, jmax_vy, imin_vy, imax_vy
            )
            @test isapprox(sum(w_vy), 1.0; rtol=1e-12)
            @test all(0.0 .<= w_vy .<= 1.0)
        end

        # 3. Exact nodal reproduction: marker placed exactly at node (x[j], y[i])
        i_node, j_node = 3, 4
        _, _, w_exact = Erebus.fix_weights(
            x[j_node],
            y[i_node],
            x,
            y,
            dx,
            dy,
            jmin_basic,
            jmax_basic,
            imin_basic,
            imax_basic,
        )
        @test isapprox(w_exact[1], 1.0; atol=1e-12)  # Top-left node weight is 1.0
        @test isapprox(w_exact[2], 0.0; atol=1e-12)
        @test isapprox(w_exact[3], 0.0; atol=1e-12)
        @test isapprox(w_exact[4], 0.0; atol=1e-12)

        # 4. Cell center symmetry: marker at center of cell has equal 0.25 weights
        cx_mid = x[j_node] + 0.5 * dx
        cy_mid = y[i_node] + 0.5 * dy
        _, _, w_mid = Erebus.fix_weights(
            cx_mid, cy_mid, x, y, dx, dy, jmin_basic, jmax_basic, imin_basic, imax_basic
        )
        for k in 1:4
            @test isapprox(w_mid[k], 0.25; rtol=1e-12)
        end

        # 5. Cell edge linearity: marker on horizontal edge has 2 non-zero weights summing to 1
        cx_edge = x[j_node] + 0.3 * dx
        cy_edge = y[i_node]
        _, _, w_edge = Erebus.fix_weights(
            cx_edge, cy_edge, x, y, dx, dy, jmin_basic, jmax_basic, imin_basic, imax_basic
        )
        @test isapprox(w_edge[1], 0.7; rtol=1e-12)
        @test isapprox(w_edge[3], 0.3; rtol=1e-12)
        @test isapprox(w_edge[2], 0.0; atol=1e-12)
        @test isapprox(w_edge[4], 0.0; atol=1e-12)
    end # testset "fix(), fix_distances(), and fix_weights()"

    @testset "reduce_add_3darray!() & interpolate_add_to_grid!(): conservation" begin
        # 1. 3D array reduction sum conservation
        ny_t, nx_t, nth = 5, 5, 4
        src_3d = rand(rng, ny_t, nx_t, nth)
        expected_sum = sum(src_3d)
        Erebus.reduce_add_3darray!(src_3d)
        reduced = src_3d[:, :, 1]
        @test isapprox(sum(reduced), expected_sum; rtol=1e-12)
        @test size(reduced) == (ny_t, nx_t)

        # 2. Interpolate add to grid conservation: partition of unity ensures total added equals input
        grid_target = zeros(6, 6)
        weights = @SVector [0.2, 0.3, 0.1, 0.4]  # sum == 1.0
        val_add = 125.0
        Erebus.interpolate_add_to_grid!(2, 2, weights, val_add, grid_target)
        @test isapprox(sum(grid_target), val_add; rtol=1e-12)
        @test grid_target[2, 2] ≈ 0.2 * val_add
        @test grid_target[3, 2] ≈ 0.3 * val_add
        @test grid_target[2, 3] ≈ 0.1 * val_add
        @test grid_target[3, 3] ≈ 0.4 * val_add
    end # testset "reduce_add_3darray!()"

    @testset "interpolate_to_marker!(): convex hull and constant reproduction" begin
        grid_vals = rand(rng, 6, 6)
        weights = @SVector [0.15, 0.25, 0.35, 0.25]
        marker_prop = zeros(1)

        Erebus.interpolate_to_marker!(1, 2, 3, weights, marker_prop, grid_vals)

        # Convex hull: interpolated value must lie within extrema of the 4 nodes
        cell_vals = [grid_vals[2, 3], grid_vals[3, 3], grid_vals[2, 4], grid_vals[3, 4]]
        @test minimum(cell_vals) <= marker_prop[1] <= maximum(cell_vals)

        # Constant field reproduction
        c_val = 137.0
        grid_const = fill(c_val, 6, 6)
        Erebus.interpolate_to_marker!(1, 2, 3, weights, marker_prop, grid_const)
        @test isapprox(marker_prop[1], c_val; rtol=1e-12)

        # interpolate_add_to_marker! accumulates correctly
        Erebus.interpolate_add_to_marker!(1, 2, 3, weights, marker_prop, grid_const)
        @test isapprox(marker_prop[1], 2.0 * c_val; rtol=1e-12)
    end # testset "interpolate_to_marker!()"

    @testset "marker_to_*_nodes!(): weight and property accumulation" begin
        marknum = 100
        xm = rand(rng, (0.1 * xsize):0.01:(0.9 * xsize), marknum)
        ym = rand(rng, (0.1 * ysize):0.01:(0.9 * ysize), marknum)
        tm = fill(1, marknum)  # All rocks

        # Basic nodes accumulation
        ETA0SUM = zeros(Ny, Nx)
        ETASUM = zeros(Ny, Nx)
        GGGSUM = zeros(Ny, Nx)
        SXYSUM = zeros(Ny, Nx)
        COHSUM = zeros(Ny, Nx)
        TENSUM = zeros(Ny, Nx)
        FRISUM = zeros(Ny, Nx)
        WTSUM = zeros(Ny, Nx)
        etatotalm = fill(1.0e20, marknum)
        etavpm = fill(1.0e20, marknum)
        inv_gggtotalm = fill(1.0e-10, marknum)
        sxym = zeros(marknum)
        cohestotalm = fill(1.0e7, marknum)
        tenstotalm = fill(1.0e7, marknum)
        fricttotalm = fill(0.6, marknum)

        for m in 1:marknum
            Erebus.marker_to_basic_nodes!(
                m,
                xm[m],
                ym[m],
                etatotalm,
                etavpm,
                inv_gggtotalm,
                sxym,
                cohestotalm,
                tenstotalm,
                fricttotalm,
                ETA0SUM,
                ETASUM,
                GGGSUM,
                SXYSUM,
                COHSUM,
                TENSUM,
                FRISUM,
                WTSUM,
            )
        end

        # Total weights accumulated must equal number of interior markers
        @test isapprox(sum(WTSUM), Float64(marknum); rtol=1e-10)
        # Viscosity average on nodes where markers exist must equal constant value
        for j in 1:Nx, i in 1:Ny
            if WTSUM[i, j] > 0.0
                @test isapprox(ETASUM[i, j] / WTSUM[i, j], 1.0e20; rtol=1e-12)
            end
        end

        # P nodes accumulation
        GGGPSUM = zeros(Ny1, Nx1)
        SXXSUM = zeros(Ny1, Nx1)
        RHOSUM = zeros(Ny1, Nx1)
        RHOCPSUM = zeros(Ny1, Nx1)
        ALPHASUM = zeros(Ny1, Nx1)
        ALPHAFSUM = zeros(Ny1, Nx1)
        HRSUM = zeros(Ny1, Nx1)
        PHISUM = zeros(Ny1, Nx1)
        TKSUM = zeros(Ny1, Nx1)
        WTPSUM = zeros(Ny1, Nx1)
        rhototalm = fill(3200.0, marknum)
        rhocptotalm = fill(4.0e6, marknum)
        alphasolidcur = fill(3.0e-5, marknum)
        alphafluidcur = fill(2.0e-4, marknum)
        hrtotalm = fill(1.0e-7, marknum)
        phim = fill(0.1, marknum)
        tkm_rhocptotalm = fill(300.0 * 4.0e6, marknum)
        sxxm = zeros(marknum)

        for m in 1:marknum
            Erebus.marker_to_p_nodes!(
                m,
                xm[m],
                ym[m],
                inv_gggtotalm,
                sxxm,
                rhototalm,
                rhocptotalm,
                alphasolidcur,
                alphafluidcur,
                hrtotalm,
                phim,
                tkm_rhocptotalm,
                GGGPSUM,
                SXXSUM,
                RHOSUM,
                RHOCPSUM,
                ALPHASUM,
                ALPHAFSUM,
                HRSUM,
                PHISUM,
                TKSUM,
                WTPSUM,
            )
        end
        @test isapprox(sum(WTPSUM), Float64(marknum); rtol=1e-10)
        for j in 1:Nx1, i in 1:Ny1
            if WTPSUM[i, j] > 0.0
                @test isapprox(RHOSUM[i, j] / WTPSUM[i, j], 3200.0; rtol=1e-12)
            end
        end
    end # testset "marker_to_*_nodes!()"

    @testset "compute_velocities!(): staggered averaging and boundary conditions" begin
        vx = rand(rng, Ny1, Nx1)
        vy = rand(rng, Ny1, Nx1)
        vxf = rand(rng, Ny1, Nx1)
        vyf = rand(rng, Ny1, Nx1)
        vxp = zeros(Ny1, Nx1)
        vyp = zeros(Ny1, Nx1)
        vxpf = zeros(Ny1, Nx1)
        vypf = zeros(Ny1, Nx1)

        Erebus.compute_velocities!(vx, vy, vxf, vyf, vxp, vyp, vxpf, vypf)

        # 1. Interior midpoint averaging: vxp[i, j] = 0.5 * (vx[i, j] + vx[i, j-1])
        for j in 2:Nx, i in 2:Ny
            @test isapprox(vxp[i, j], 0.5 * (vx[i, j] + vx[i, j - 1]); rtol=1e-12)
            @test isapprox(vyp[i, j], 0.5 * (vy[i, j] + vy[i - 1, j]); rtol=1e-12)
            @test isapprox(vxpf[i, j], 0.5 * (vxf[i, j] + vxf[i, j - 1]); rtol=1e-12)
            @test isapprox(vypf[i, j], 0.5 * (vyf[i, j] + vyf[i - 1, j]); rtol=1e-12)
        end

        # 2. Free-slip boundary condition relations:
        # Top boundary vxp[1, :] = -bctop * vxp[2, :]
        for j in 2:(Nx - 1)
            @test isapprox(vxp[1, j], -bctop * vxp[2, j]; rtol=1e-12)
            @test isapprox(vxpf[1, j], -bcftop * vxpf[2, j]; rtol=1e-12)
        end
    end # testset "compute_velocities!()"

    @testset "compute_rotation_rate!(): rigid body and irrotational flow" begin
        wyx = zeros(Ny, Nx)

        # 1. Rigid body rotation: vx = -Omega * y, vy = Omega * x
        # Rotation rate wyx = 0.5 * (dvy/dx - dvx/dy) = 0.5 * (Omega - (-Omega)) = Omega
        Omega = 2.5e-5
        vx_rot = zeros(Ny1, Nx1)
        vy_rot = zeros(Ny1, Nx1)
        for j in 1:Nx1, i in 1:Ny1
            vx_rot[i, j] = -Omega * yvx[i]
            vy_rot[i, j] = Omega * xvy[j]
        end

        Erebus.compute_rotation_rate!(vx_rot, vy_rot, wyx)
        for j in 1:Nx, i in 1:Ny
            @test isapprox(wyx[i, j], Omega; rtol=1e-10)
        end

        # 2. Irrotational flow: vx = c * x, vy = -c * y (pure shear / extension)
        # dvy/dx = 0, dvx/dy = 0 -> wyx = 0 identically
        vx_irrot = zeros(Ny1, Nx1)
        vy_irrot = zeros(Ny1, Nx1)
        rate = 1.0e-6
        for j in 1:Nx1, i in 1:Ny1
            vx_irrot[i, j] = rate * xvx[j]
            vy_irrot[i, j] = -rate * yvy[i]
        end

        Erebus.compute_rotation_rate!(vx_irrot, vy_irrot, wyx)
        for j in 1:Nx, i in 1:Ny
            @test isapprox(wyx[i, j], 0.0; atol=1e-12)
        end
    end # testset "compute_rotation_rate!()"

    @testset "move_markers_rk4!(): advective translation and zero-velocity invariance" begin
        marknum = 20
        xm_init = fill(xsize / 2.0, marknum)
        ym_init = fill(ysize / 2.0, marknum)
        xm = copy(xm_init)
        ym = copy(ym_init)
        sxym = zeros(marknum)
        sxxm = zeros(marknum)
        wyx = zeros(Ny, Nx)
        dt_adv = 100.0

        # 1. Zero velocity field: markers must remain stationary
        Erebus.move_markers_rk4!(
            xm, ym, sxym, sxxm, zeros(Ny1, Nx1), zeros(Ny1, Nx1), wyx, marknum, dt_adv
        )
        @test isapprox(xm, xm_init; rtol=1e-12)
        @test isapprox(ym, ym_init; rtol=1e-12)

        # 2. Uniform velocity field: exact displacement dx = U * dt, dy = V * dt
        U_val = 1.0e-6
        V_val = -5.0e-7
        vx_uniform = fill(U_val, Ny1, Nx1)
        vy_uniform = fill(V_val, Ny1, Nx1)

        Erebus.move_markers_rk4!(
            xm, ym, sxym, sxxm, vx_uniform, vy_uniform, wyx, marknum, dt_adv
        )
        expected_xm = xm_init .+ U_val * dt_adv
        expected_ym = ym_init .+ V_val * dt_adv
        @test isapprox(xm, expected_xm; rtol=1e-10)
        @test isapprox(ym, expected_ym; rtol=1e-10)

        # 3. Analytical hyperbolic trajectory: exact closed-form solution discriminating RK4 from explicit Euler
        # For vx = γ * y and vy = γ * x with symmetric initial coordinates x0 = y0,
        # the exact continuous trajectory is x(t) = y(t) = x0 * exp(γ * t).
        # Multi-stage RK4 integrates this to 4th-order accuracy O((γ*dt)⁵),
        # while explicit Euler produces only x0 * (1 + γ * dt), missing higher-order terms by ~3.5 m.
        γ_rate = 1.0e-4
        dt_rk4 = 100.0
        vx_grad = [γ_rate * yvx[i] for i in 1:Ny1, j in 1:Nx1]
        vy_grad = [γ_rate * xvy[j] for i in 1:Ny1, j in 1:Nx1]

        x0_sym = 70_000.0
        y0_sym = 70_000.0
        xm_sym = [x0_sym]
        ym_sym = [y0_sym]
        sxym_sym = [0.0]
        sxxm_sym = [0.0]

        Erebus.move_markers_rk4!(
            xm_sym, ym_sym, sxym_sym, sxxm_sym, vx_grad, vy_grad, wyx, 1, dt_rk4
        )

        dx_disp = xm_sym[1] - x0_sym
        dy_disp = ym_sym[1] - y0_sym
        exact_disp = x0_sym * (exp(γ_rate * dt_rk4) - 1.0)
        euler_disp = x0_sym * γ_rate * dt_rk4

        # RK4 matches exact analytical solution to within 1 cm (order of 58 nm error)
        @test isapprox(dx_disp, exact_disp; atol=1e-2)
        @test isapprox(dy_disp, exact_disp; atol=1e-2)

        # Discrimination guard: RK4 displacement strictly exceeds explicit Euler step by > 3.0 m
        @test abs(dx_disp - euler_disp) > 3.0
        @test abs(dy_disp - euler_disp) > 3.0
        @test dx_disp > euler_disp
        @test dy_disp > euler_disp
    end # testset "move_markers_rk4!()"

    @testset "backtrace_pressures_rk4!(): zero-velocity pressure invariance" begin
        pr = rand(rng, Ny1, Nx1) .* 1.0e7
        ps = rand(rng, Ny1, Nx1) .* 1.0e7
        pf = rand(rng, Ny1, Nx1) .* 1.0e7
        pr0 = zeros(Ny1, Nx1)
        ps0 = zeros(Ny1, Nx1)
        pf0 = zeros(Ny1, Nx1)
        dt_val = 10.0

        # With zero velocity, backtracing pressure nodes should reproduce current pressure
        Erebus.backtrace_pressures_rk4!(
            pr,
            pr0,
            ps,
            ps0,
            pf,
            pf0,
            zeros(Ny1, Nx1),
            zeros(Ny1, Nx1),
            zeros(Ny1, Nx1),
            zeros(Ny1, Nx1),
            dt_val,
        )
        for j in 2:Nx, i in 2:Ny
            @test isapprox(pr0[i, j], pr[i, j]; rtol=1e-10)
            @test isapprox(ps0[i, j], ps[i, j]; rtol=1e-10)
            @test isapprox(pf0[i, j], pf[i, j]; rtol=1e-10)
        end
    end # testset "backtrace_pressures_rk4!()"

    @testset "replenish_markers!(): population recovery and domain bounds" begin
        marknum = 100
        # Concentrate markers in one quadrant to simulate a depleted void elsewhere
        xm = rand(rng, 0.0:0.1:(xsize / 2.0), marknum)
        ym = rand(rng, 0.0:0.1:(ysize / 2.0), marknum)
        tm = fill(1, marknum)
        tkm = fill(300.0, marknum)
        sxxm = zeros(marknum)
        sxym = zeros(marknum)
        etavpm = fill(1.0e21, marknum)
        phim = fill(0.1, marknum)
        phinewm = copy(phim)
        pfm0 = fill(1.0e7, marknum)
        XWsolidm = fill(0.5, marknum)
        XWsolidm0 = copy(XWsolidm)
        (rhototalm, rhocptotalm, etatotalm, hrtotalm, ktotalm, tkm_rhocptotalm, etafluidcur_inv_kphim, inv_gggtotalm, fricttotalm, cohestotalm, tenstotalm, rhofluidcur, alphasolidcur, alphafluidcur) = Erebus.setup_marker_properties_helpers(
            marknum
        )
        mdis, mnum = Erebus.setup_marker_geometry_helpers()

        hcnspo_test = (X_ice_H2O_m=fill(0.05, marknum), X_refr_Fe_m=fill(0.20, marknum))

        marknum_new = Erebus.replenish_markers!(
            xm,
            ym,
            tm,
            tkm,
            phim,
            sxxm,
            sxym,
            etavpm,
            phinewm,
            pfm0,
            XWsolidm,
            XWsolidm0,
            rhototalm,
            rhocptotalm,
            etatotalm,
            hrtotalm,
            ktotalm,
            inv_gggtotalm,
            fricttotalm,
            cohestotalm,
            tenstotalm,
            rhofluidcur,
            alphasolidcur,
            alphafluidcur,
            tkm_rhocptotalm,
            etafluidcur_inv_kphim,
            mdis,
            mnum;
            randomized=false,
            hcnspo_props=hcnspo_test,
        )

        # 1. Population recovery: new markers added to depleted cells
        @test marknum_new > marknum
        @test length(xm) == marknum_new
        @test length(ym) == marknum_new
        @test length(hcnspo_test.X_ice_H2O_m) == marknum_new
        @test length(hcnspo_test.X_refr_Fe_m) == marknum_new
        @test all(x -> isapprox(x, 0.05; rtol=1e-12), hcnspo_test.X_ice_H2O_m)
        @test all(x -> isapprox(x, 0.20; rtol=1e-12), hcnspo_test.X_refr_Fe_m)

        # 2. Newly added marker coordinates are strictly within physical domain
        for m in 1:marknum_new
            @test -dx <= xm[m] <= xsize + dx
            @test -dy <= ym[m] <= ysize + dy
            @test tm[m] in (1, 2, 3)
            @test isfinite(tkm[m])
            @test isfinite(phim[m])
        end
    end # testset "replenish_markers!()"

    @testset "update_marker_porosity!(): compaction, dilation, and clamp bounds" begin
        xm_p = [0.5 * xsize, 0.5 * xsize, 0.5 * xsize, 0.5 * xsize]
        ym_p = [0.5 * ysize, 0.5 * ysize, 0.5 * ysize, 0.5 * ysize]
        tm_p = [1, 1, 1, 3]
        phi_0 = 0.20
        phim_p = [phi_0, phi_0, phi_0, phi_0]
        dt_p = 1.0e4

        # 1. Compaction: positive volumetric strain rate APHI > 0 strictly decreases porosity
        APHI_compact = fill(1.0e-5, Ny1, Nx1)
        phim_compact = copy(phim_p)
        Erebus.update_marker_porosity!(
            xm_p, ym_p, tm_p, phim_compact, APHI_compact, dt_p, 4
        )
        @test phim_compact[1] < phi_0
        expected_compact = phi_0 / ((1.0 - phi_0) * exp(1.0e-5 * dt_p) + phi_0)
        @test isapprox(phim_compact[1], expected_compact; rtol=1e-12)
        @test phim_compact[4] == phi_0  # Sticky air marker remains unchanged

        # 2. Dilation: negative volumetric strain rate APHI < 0 strictly increases porosity
        APHI_dilate = fill(-1.0e-5, Ny1, Nx1)
        phim_dilate = copy(phim_p)
        Erebus.update_marker_porosity!(xm_p, ym_p, tm_p, phim_dilate, APHI_dilate, dt_p, 4)
        @test phim_dilate[1] > phi_0
        expected_dilate = phi_0 / ((1.0 - phi_0) * exp(-1.0e-5 * dt_p) + phi_0)
        @test isapprox(phim_dilate[1], expected_dilate; rtol=1e-12)

        # 3. Discrimination guard: sign flip test
        # If exp(-aphim*dt) was computed instead of exp(aphim*dt), compaction and dilation would invert
        @test phim_compact[1] < phi_0 < phim_dilate[1]
        @test abs(phim_compact[1] - phim_dilate[1]) > 1.0e-3

        # 4. Extreme clamping bounds: phimin and phimax
        APHI_extreme_compact = fill(1.0, Ny1, Nx1)
        phim_min_test = [0.20]
        Erebus.update_marker_porosity!(
            [0.5 * xsize],
            [0.5 * ysize],
            [1],
            phim_min_test,
            APHI_extreme_compact,
            1.0e3,
            1;
            phimin=0.01,
            phimax=0.50,
        )
        @test phim_min_test[1] ≈ 0.01

        APHI_extreme_dilate = fill(-1.0, Ny1, Nx1)
        phim_max_test = [0.20]
        Erebus.update_marker_porosity!(
            [0.5 * xsize],
            [0.5 * ysize],
            [1],
            phim_max_test,
            APHI_extreme_dilate,
            1.0e3,
            1;
            phimin=0.01,
            phimax=0.50,
        )
        @test phim_max_test[1] ≈ 0.50
    end # testset "update_marker_porosity!()"

    @testset "update_marker_temperature!(): timestep initialization and incremental heating" begin
        xm_t = [0.5 * xsize]
        ym_t = [0.5 * ysize]
        tkm_t = [0.0]
        tk2_t = fill(350.0, Ny1, Nx1)
        DT_t = fill(5.0, Ny1, Nx1)

        # 1. Timestep 1: initializes tkm directly from tk2 grid
        Erebus.update_marker_temperature!(xm_t, ym_t, tkm_t, DT_t, tk2_t, 1, 1)
        @test isapprox(tkm_t[1], 350.0; rtol=1e-12)

        # 2. Timestep > 1: increments tkm by interpolated DT
        Erebus.update_marker_temperature!(xm_t, ym_t, tkm_t, DT_t, tk2_t, 2, 1)
        @test isapprox(tkm_t[1], 355.0; rtol=1e-12)

        # Repeated step
        Erebus.update_marker_temperature!(xm_t, ym_t, tkm_t, DT_t, tk2_t, 3, 1)
        @test isapprox(tkm_t[1], 360.0; rtol=1e-12)
    end # testset "update_marker_temperature!()"

    @testset "apply_subgrid_temperature_diffusion!(): relaxation and scalar scoping" begin
        coords = GridCoordinates(GridConfig(Nx=10, Ny=10, xsize=100000.0, ysize=100000.0))
        Ny1_p, Nx1_p = coords.Ny1, coords.Nx1
        marknum_p = 8
        xm_p = fill(0.5 * coords.xsize, marknum_p)
        ym_p = fill(0.5 * coords.ysize, marknum_p)
        tm_p = fill(1, marknum_p)
        tkm_p = fill(400.0, marknum_p)
        phim_p = fill(0.05, marknum_p)
        tk1_p = fill(300.0, Ny1_p, Nx1_p)
        DT_p = zeros(Ny1_p, Nx1_p)
        TKSUM_p = zeros(Ny1_p, Nx1_p)
        RHOCPSUM_p = zeros(Ny1_p, Nx1_p)
        dt_sub = 1.0e8
        mode_p = 1

        # 1. With dsubgridt = 0.0: no diffusion or modification occurs
        tkm_init = copy(tkm_p)
        Erebus.apply_subgrid_temperature_diffusion!(
            xm_p,
            ym_p,
            tm_p,
            tkm_p,
            phim_p,
            tk1_p,
            DT_p,
            TKSUM_p,
            RHOCPSUM_p,
            dt_sub,
            marknum_p,
            mode_p;
            coords=coords,
            dsubgridt=0.0,
        )
        @test tkm_p == tkm_init
        @test all(iszero, DT_p)

        # 2. With dsubgridt = 1.0: markers relax toward grid temperature, no UndefVarError
        Erebus.apply_subgrid_temperature_diffusion!(
            xm_p,
            ym_p,
            tm_p,
            tkm_p,
            phim_p,
            tk1_p,
            DT_p,
            TKSUM_p,
            RHOCPSUM_p,
            dt_sub,
            marknum_p,
            mode_p;
            coords=coords,
            dsubgridt=1.0,
        )
        # Markers should have cooled toward 300 K
        @test all(tkm_p .< 400.0)
        @test all(tkm_p .> 300.0)
        # Grid DT should have warmed due to heat transfer from markers
        @test any(DT_p .> 0.0)
        @test all(isfinite, DT_p)
    end

    @testset "limit_marker_temperature_increment!(): cold bound and heat budget" begin
        coords_l = GridCoordinates(GridConfig(Nx=10, Ny=10, xsize=100000.0, ysize=100000.0))
        Ny1_l, Nx1_l = coords_l.Ny1, coords_l.Nx1
        TKSUM_l = zeros(Ny1_l, Nx1_l)
        RHOCPSUM_l = zeros(Ny1_l, Nx1_l)
        n_l = 8
        xm_l = 0.5 * coords_l.xsize .+ collect(1:n_l) .* 150.0
        ym_l = 0.5 * coords_l.ysize .+ collect(1:n_l) .* 110.0
        tm_l = fill(1, n_l)
        # Receivers differ in heat capacity, so the share depends on the weighting.
        capacity_l = 3.0e6 .+ collect(1:n_l) .* 1.0e5
        limit!(tkm, tm, DT, tk2) = Erebus.limit_marker_temperature_increment!(
            xm_l,
            ym_l,
            tm,
            tkm,
            capacity_l,
            DT,
            tk2,
            TKSUM_l,
            RHOCPSUM_l,
            n_l;
            coords=coords_l,
        )

        # Nodes cool from 500 K to 495 K. Marker 1 is colder than every node.
        tk2_l = fill(495.0, Ny1_l, Nx1_l)
        DT_l = fill(-5.0, Ny1_l, Nx1_l)
        tkm_0 = fill(570.0, n_l)
        tkm_0[1] = 20.0
        tkm_l = copy(tkm_0)
        result = limit!(tkm_l, tm_l, DT_l, tk2_l)
        after = tkm_l .- 5.0
        @test result.n_limited == 1
        @test result.heat_lost ≈ 0.0 atol = 1.0e-6
        # The cold marker keeps its temperature after the grid increment.
        @test after[1] ≈ 20.0 atol = 1.0e-9
        # The other markers take its share of the cooling, so the total stays equal.
        @test all(after[2:end] .< tkm_0[2:end] .- 5.0)
        @test all(after[2:end] .> 495.0)
        @test sum(capacity_l .* (after .- tkm_0)) ≈ sum(capacity_l .* -5.0) rtol = 1.0e-10

        # A marker that would fall below every node stops at the coldest node.
        tkm_u = fill(570.0, n_l)
        tkm_u[1] = 497.0
        limit!(tkm_u, tm_l, DT_l, tk2_l)
        @test tkm_u[1] - 5.0 ≈ 495.0 atol = 1.0e-9

        # A sticky-air marker neither limits nor receives: the next step resets it.
        tm_a = copy(tm_l)
        tm_a[2] = 3
        tm_a[3] = 3
        tkm_a = copy(tkm_0)
        tkm_a[3] = 20.0
        limit!(tkm_a, tm_a, DT_l, tk2_l)
        @test tkm_a[2] ≈ tkm_0[2] rtol = 1.0e-14
        @test tkm_a[3] ≈ 20.0 rtol = 1.0e-14
        rock = tm_a .< 3
        @test sum(capacity_l[rock] .* (tkm_a[rock] .- 5.0 .- tkm_0[rock])) ≈
            sum(capacity_l[rock] .* -5.0) rtol = 1.0e-10

        # A marker hotter than every node still takes heating from a source.
        tkm_h = fill(440.0, n_l)
        tkm_h[1] = 900.0
        tkm_h_0 = copy(tkm_h)
        limit!(tkm_h, tm_l, fill(5.0, Ny1_l, Nx1_l), fill(505.0, Ny1_l, Nx1_l))
        @test tkm_h ≈ tkm_h_0 rtol = 1.0e-14

        # With no marker out of range the temperatures do not change.
        tkm_in = fill(500.0, n_l)
        result_in = limit!(tkm_in, tm_l, DT_l, tk2_l)
        @test result_in.n_limited == 0
        @test tkm_in ≈ fill(500.0, n_l) rtol = 1.0e-14

        # With every marker colder than the nodes no marker can take the share. The
        # markers stay at their temperature, and the undelivered heat is reported.
        tkm_all = fill(20.0, n_l)
        result_all = limit!(tkm_all, tm_l, DT_l, tk2_l)
        @test all(tkm_all .- 5.0 .≈ 20.0)
        @test result_all.heat_lost ≈ sum(capacity_l .* 5.0) rtol = 1.0e-10

        # The rejected cooling stays at the nodes of the limited marker.
        xm_far = copy(xm_l)
        xm_far[end] = 0.2 * coords_l.xsize
        tkm_far = copy(tkm_0)
        Erebus.limit_marker_temperature_increment!(
            xm_far,
            ym_l,
            tm_l,
            tkm_far,
            capacity_l,
            DT_l,
            tk2_l,
            TKSUM_l,
            RHOCPSUM_l,
            n_l;
            coords=coords_l,
        )
        @test tkm_far[end] ≈ tkm_0[end] rtol = 1.0e-14
        @test tkm_far[2] < tkm_0[2]

        # A share that takes receivers out of range on the last pass ends at their
        # bound, and the undelivered heat is reported.
        tkm_last = fill(500.2, n_l)
        tkm_last[1] = 20.0
        result_last = Erebus.limit_marker_temperature_increment!(
            xm_l,
            ym_l,
            tm_l,
            tkm_last,
            capacity_l,
            DT_l,
            tk2_l,
            TKSUM_l,
            RHOCPSUM_l,
            n_l;
            coords=coords_l,
            max_passes=1,
        )
        @test all(tkm_last[2:end] .- 5.0 .≈ 495.0)
        # Marker 1 rejects 5 K of cooling; the receivers can give up only 0.2 K of it.
        expected_lost = 5.0 * capacity_l[1] - 0.2 * sum(capacity_l[2:end])
        @test result_last.heat_lost ≈ expected_lost rtol = 1.0e-10

        # With more passes the same heat moves on, so it counts once as rejected.
        tkm_more = fill(500.2, n_l)
        tkm_more[1] = 20.0
        result_more = limit!(tkm_more, tm_l, DT_l, tk2_l)
        @test result_more.heat_rejected ≈ 5.0 * capacity_l[1] rtol = 1.0e-10
        @test result_more.heat_lost ≈ expected_lost rtol = 1.0e-10
        @test result_more.n_limited == n_l

        # A receiver that runs out of range passes its share on to the others.
        tkm_pass = fill(570.0, n_l)
        tkm_pass[1] = 20.0
        tkm_pass[2] = 500.2
        tkm_pass_0 = copy(tkm_pass)
        result_pass = limit!(tkm_pass, tm_l, DT_l, tk2_l)
        @test tkm_pass[2] - 5.0 ≈ 495.0 rtol = 1.0e-12
        @test sum(capacity_l .* (tkm_pass .- tkm_pass_0)) ≈ 0.0 atol = 1.0e-3
        @test result_pass.heat_lost ≈ 0.0 atol = 1.0e-3
        @test result_pass.heat_rejected ≈ 5.0 * capacity_l[1] rtol = 1.0e-10
        @test result_pass.n_limited == 2

        # Under the spherical metric a marker stands for a volume, so the heat closes
        # with that weight and not without it.
        volume_l = 1.0e5 .* collect(1:n_l) .^ 2
        tkm_vol = copy(tkm_0)
        result_vol = Erebus.limit_marker_temperature_increment!(
            xm_l,
            ym_l,
            tm_l,
            tkm_vol,
            capacity_l,
            DT_l,
            tk2_l,
            TKSUM_l,
            RHOCPSUM_l,
            n_l;
            coords=coords_l,
            w3d=volume_l,
        )
        @test tkm_vol[1] - 5.0 ≈ 20.0 rtol = 1.0e-12
        @test sum(volume_l .* capacity_l .* (tkm_vol .- tkm_0)) ≈ 0.0 atol = 1.0
        @test result_vol.heat_rejected ≈ 5.0 * capacity_l[1] * volume_l[1] rtol = 1.0e-10

        # The bound acts on the conduction part of the increment only.
        relax!(tkm, dt_conduction) = Erebus.limit_marker_temperature_increment!(
            xm_l,
            ym_l,
            tm_l,
            tkm,
            capacity_l,
            DT_l,
            tk2_l,
            TKSUM_l,
            RHOCPSUM_l,
            n_l;
            coords=coords_l,
            DT_conduction=dt_conduction,
        )
        tkm_rel = copy(tkm_0)
        result_rel = relax!(tkm_rel, zeros(Ny1_l, Nx1_l))
        @test tkm_rel ≈ tkm_0 rtol = 1.0e-14
        @test result_rel.n_limited == 0
        @test result_rel.heat_rejected ≈ 0.0 atol = 1.0e-12
        tkm_mix = copy(tkm_0)
        result_mix = relax!(tkm_mix, fill(-1.0, Ny1_l, Nx1_l))
        @test tkm_mix[1] ≈ 21.0 rtol = 1.0e-12
        @test result_mix.heat_rejected ≈ capacity_l[1] rtol = 1.0e-10

        # An undefined marker temperature stays with that marker.
        tkm_nan = copy(tkm_0)
        tkm_nan[3] = NaN
        limit!(tkm_nan, tm_l, DT_l, tk2_l)
        @test isnan(tkm_nan[3])
        finite_l = setdiff(1:n_l, 3)
        @test all(isfinite, tkm_nan[finite_l])
        @test sum(capacity_l[finite_l] .* (tkm_nan[finite_l] .- tkm_0[finite_l])) ≈ 0.0 atol =
            1.0e-3

        limit_args(n, passes, cap, dt) = Erebus.limit_marker_temperature_increment!(
            xm_l,
            ym_l,
            tm_l,
            copy(tkm_0),
            cap,
            dt,
            tk2_l,
            TKSUM_l,
            RHOCPSUM_l,
            n;
            coords=coords_l,
            max_passes=passes,
        )
        @test_throws DomainError limit_args(-1, 4, capacity_l, DT_l)
        @test_throws DomainError limit_args(n_l, 0, capacity_l, DT_l)
        @test_throws ArgumentError limit_args(n_l, 4, capacity_l[1:(n_l - 1)], DT_l)
        @test_throws ArgumentError limit_args(n_l, 4, capacity_l, zeros(2, 2))
        small = zeros(2, 2)
        @test_throws ArgumentError Erebus.limit_marker_temperature_increment!(
            xm_l,
            ym_l,
            tm_l,
            copy(tkm_0),
            capacity_l,
            small,
            small,
            small,
            small,
            n_l;
            coords=coords_l,
        )
        @test_throws ArgumentError Erebus.limit_marker_temperature_increment!(
            xm_l,
            ym_l,
            tm_l,
            copy(tkm_0),
            capacity_l,
            DT_l,
            tk2_l,
            TKSUM_l,
            RHOCPSUM_l,
            n_l;
            coords=coords_l,
            w3d=ones(n_l - 1),
        )
    end

    @testset "apply_subgrid_stress_diffusion!(): Maxwell viscoelastic relaxation" begin
        coords_s = GridCoordinates(GridConfig(Nx=10, Ny=10, xsize=100000.0, ysize=100000.0))
        Ny1_s, Nx1_s = coords_s.Ny1, coords_s.Nx1
        Ny_s, Nx_s = coords_s.Ny, coords_s.Nx
        marknum_s = 4
        xm_s = fill(0.5 * coords_s.xsize, marknum_s)
        ym_s = fill(0.5 * coords_s.ysize, marknum_s)
        tm_s = fill(1, marknum_s)
        inv_ggg_s = fill(1.0e-10, marknum_s)
        eta_val = 1.0e21
        etavpm_s = fill(eta_val, marknum_s)
        sxx0_val = 1.0e6
        sxy0_val = 5.0e5
        sxxm_s = fill(sxx0_val, marknum_s)
        sxym_s = fill(sxy0_val, marknum_s)
        SXX0_s = zeros(Ny1_s, Nx1_s)
        SXY0_s = zeros(Ny_s, Nx_s)
        DSXX_s = zeros(Ny1_s, Nx1_s)
        DSXY_s = zeros(Ny_s, Nx_s)
        SXXSUM_s = zeros(Ny1_s, Nx1_s)
        SXYSUM_s = zeros(Ny_s, Nx_s)
        WTPSUM_s = zeros(Ny1_s, Nx1_s)
        WTSUM_s = zeros(Ny_s, Nx_s)
        dt_s = 1.0e11

        Erebus.apply_subgrid_stress_diffusion!(
            xm_s,
            ym_s,
            tm_s,
            inv_ggg_s,
            sxxm_s,
            sxym_s,
            SXX0_s,
            SXY0_s,
            DSXX_s,
            DSXY_s,
            SXXSUM_s,
            SXYSUM_s,
            WTPSUM_s,
            WTSUM_s,
            dt_s,
            marknum_s;
            coords=coords_s,
            dsubgrids=1.0,
            etavpm=etavpm_s,
        )

        # Analytical Maxwell decay factor exp(-dsubgrids * dt * G / eta) = exp(-1.0)
        decay_expected = exp(-1.0)
        delta_sxx_expected = sxx0_val * (decay_expected - 1.0)
        delta_sxy_expected = sxy0_val * (decay_expected - 1.0)
        for m in 1:marknum_s
            @test isapprox(sxxm_s[m], sxx0_val * decay_expected; rtol=1e-12)
            @test isapprox(sxym_s[m], sxy0_val * decay_expected; rtol=1e-12)
        end
        @test isapprox(maximum(DSXX_s), -delta_sxx_expected; rtol=1e-12)
        @test isapprox(maximum(DSXY_s), -delta_sxy_expected; rtol=1e-12)

        # Test fallback when etavpm=nothing or etavpm[m] == 0.0 (falls back to etasolidm[tm[m]])
        fill!(sxxm_s, sxx0_val)
        fill!(sxym_s, sxy0_val)
        fill!(etavpm_s, 0.0)
        etasolidm_custom = [eta_val, eta_val, eta_val]
        Erebus.apply_subgrid_stress_diffusion!(
            xm_s,
            ym_s,
            tm_s,
            inv_ggg_s,
            sxxm_s,
            sxym_s,
            SXX0_s,
            SXY0_s,
            DSXX_s,
            DSXY_s,
            SXXSUM_s,
            SXYSUM_s,
            WTPSUM_s,
            WTSUM_s,
            dt_s,
            marknum_s;
            coords=coords_s,
            dsubgrids=1.0,
            etavpm=etavpm_s,
            etasolidm=etasolidm_custom,
        )
        for m in 1:marknum_s
            @test isapprox(sxxm_s[m], sxx0_val * decay_expected; rtol=1e-12)
            @test isapprox(sxym_s[m], sxy0_val * decay_expected; rtol=1e-12)
        end
    end
end
