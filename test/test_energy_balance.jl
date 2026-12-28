using Erebus
using StaticArrays
using Test

@testset "Energy Balance Consolidation" begin
    @testset "F16: Serpentinization Latent Heat Linear Scaling & Magnitude" begin
        cfg = SimulationConfig(
            reaction=ReactionConfig(
                active=true,
                hydration_active=true,
                dehydration_active=true,
                equilibrium_mode=:solid_solution,
                hydration_mode=9,
                dtreaction_hydration=1.0e6,
                delta_H=40000.0, # 40 kJ / mol H2O
            ),
        )
        coords = GridCoordinates(cfg.grid)
        dx, dy = coords.dx, coords.dy
        cell_vol = dx * dy
        Ny1, Nx1 = coords.Ny1, coords.Nx1

        function run_reaction(dt_val)
            DMP = zeros(Ny1, Nx1)
            DHP = zeros(Ny1, Nx1)
            DMPSUM = zeros(Ny1, Nx1)
            DHPSUM = zeros(Ny1, Nx1)
            WTPSUM = zeros(Ny1, Nx1)
            DQPF = zeros(Ny1, Nx1)
            DQPFSUM = zeros(Ny1, Nx1)

            pf = fill(5.0e7, Ny1, Nx1)
            tk2 = fill(500.0, Ny1, Nx1) # Within hydration stability window
            tm = [1]
            xm = [coords.xp[2] + dx / 2.0]
            ym = [coords.yp[2] + dy / 2.0]
            XW0_val = 0.05
            XW0 = [XW0_val]
            XW = [XW0_val]
            phim = [0.10]
            phinewm = [0.10]
            pfm0 = [5.0e7]
            marknum = 1
            timestep = 2
            titer = 1

            Erebus.perform_thermochemical_reaction!(
                DMP,
                DHP,
                DMPSUM,
                DHPSUM,
                WTPSUM,
                pf,
                tk2,
                tm,
                xm,
                ym,
                XW0,
                XW,
                phim,
                phinewm,
                pfm0,
                marknum,
                dt_val,
                timestep,
                titer;
                coords=coords,
                DQPF=DQPF,
                DQPFSUM=DQPFSUM,
                cfg=cfg.reaction,
                backload_step1=false,
            )

            delta_XW = XW[1] - XW0_val
            # Staggered cell P-nodes: 4 corner nodes each represent 1/4 of cell volume
            Q_code = (sum(DHP) / 4.0) * cell_vol * dt_val

            # Theoretical physical energy from reacted moles:
            # Molar mass of wet silicate rock = MD + MH2O * XW
            MD = Erebus.MD
            MH2O = Erebus.MH2O
            molar_mass_rock = MD + MH2O * XW0_val
            rho_solid = 3000.0 # kg/m^3
            solid_mass = rho_solid * (1.0 - phim[1]) * cell_vol
            moles_rock = solid_mass / molar_mass_rock
            moles_H2O_bound = moles_rock * delta_XW
            Q_phys = moles_H2O_bound * cfg.reaction.delta_H

            return (; dt=dt_val, delta_XW=delta_XW, Q_code=Q_code, Q_phys=Q_phys)
        end

        r1 = run_reaction(1000.0)
        r2 = run_reaction(500.0)

        # Ratio scales linearly with dt (2.0)
        ratio_dt = r1.Q_code / r2.Q_code
        @test isapprox(ratio_dt, 2.0; atol=0.005)

        # Released energy matches physical reaction enthalpy n_H2O * delta_H
        ratio_phys = r1.Q_code / r1.Q_phys
        @test isapprox(ratio_phys, 1.0; atol=0.10)
    end

    @testset "F15: Serpentinization WTPSUM Grid Weighting" begin
        cfg = SimulationConfig(
            grid=GridConfig(Nx=4, Ny=4, xsize=4000.0, ysize=4000.0),
            reaction=ReactionConfig(active=true),
        )
        coords = GridCoordinates(cfg.grid)
        Nx1, Ny1 = coords.Nx1, coords.Ny1
        dx, dy = coords.dx, coords.dy

        DMP = zeros(Ny1, Nx1)
        DHP = zeros(Ny1, Nx1)
        DMPSUM = zeros(Ny1, Nx1)
        DHPSUM = zeros(Ny1, Nx1)
        WTPSUM = zeros(Ny1, Nx1)

        pf = fill(1.0e6, Ny1, Nx1)
        tk2 = fill(600.0, Ny1, Nx1)

        # 4 markers in cell (1, 1): 1 rock marker that reacts, 3 air markers (tm = 3)
        marknum = 4
        xm = [
            coords.xp[1] + 0.25 * dx,
            coords.xp[1] + 0.75 * dx,
            coords.xp[1] + 0.25 * dx,
            coords.xp[1] + 0.75 * dx,
        ]
        ym = [
            coords.yp[1] + 0.25 * dy,
            coords.yp[1] + 0.25 * dy,
            coords.yp[1] + 0.75 * dy,
            coords.yp[1] + 0.75 * dy,
        ]
        tm = [1, 3, 3, 3]

        XWsolidm0 = [0.5, 0.0, 0.0, 0.0]
        XWsolidm = copy(XWsolidm0)
        phim = [0.1, 0.0, 0.0, 0.0]
        phinewm = copy(phim)
        pfm0 = fill(1.0e6, marknum)

        dt = 1.0e5
        timestep = 1
        titer = 1

        Erebus.perform_thermochemical_reaction!(
            DMP,
            DHP,
            DMPSUM,
            DHPSUM,
            WTPSUM,
            pf,
            tk2,
            tm,
            xm,
            ym,
            XWsolidm0,
            XWsolidm,
            phim,
            phinewm,
            pfm0,
            marknum,
            dt,
            timestep,
            titer;
            coords=coords,
            cfg=cfg.reaction,
        )

        # Total weight of all 4 markers across the 4 cell nodes must sum to 4.0
        sum_wt = sum(WTPSUM)
        @test isapprox(sum_wt, 4.0; atol=1e-10)
        @test isapprox(sum(WTPSUM[1:2, 1:2]), 4.0; atol=1e-10)
    end

    @testset "F10: Melt Segregation Sensible Heat Conservation" begin
        cfg_grid = GridConfig(xsize=10000.0, ysize=10000.0, Nx=7, Ny=7)
        coords = GridCoordinates(cfg_grid)
        dx, dy = coords.dx, coords.dy
        cell_vol = dx * dy

        xm = Float64[]
        ym = Float64[]
        tm = Int[]
        tkm = Float64[]
        Fm = Float64[]

        for j in 1:(coords.Nx - 1)
            for i in 1:(coords.Ny - 1)
                xc = coords.x[j] + dx / 2
                yc = coords.y[i] + dy / 2
                for ox in (-dx / 4, dx / 4), oy in (-dy / 4, dy / 4)
                    push!(xm, xc + ox)
                    push!(ym, yc + oy)
                    push!(tm, 1)
                    # Temperature gradient: deeper is hotter
                    push!(tkm, 1500.0 + 300.0 * (yc / coords.ysize))
                    push!(Fm, 0.25)
                end
            end
        end
        marknum = length(xm)

        gx = zeros(coords.Ny, coords.Nx)
        gy = fill(1.0, coords.Ny, coords.Nx) # 1 m/s^2 downward
        Q_seg_grid = zeros(coords.Ny, coords.Nx)

        cfg_magma = MagmaTransportConfig(
            active=true,
            sensible_heat_transport=true,
            segregation_heating=false,
            latent_crystallization=false,
            k_melt_ref=1.0e-9,
            cp_melt=1200.0,
        )

        dt = 1.0e5
        Erebus.apply_silicate_melt_segregation!(
            xm,
            ym,
            tm,
            tkm,
            Fm,
            marknum,
            dt,
            cfg_magma;
            coords=coords,
            gx=gx,
            gy=gy,
            Q_seg_grid=Q_seg_grid,
            rho_melt=2800.0,
        )

        # Receiver cells gain sensible heat (+dQ_sens) and donor cells lose (-dQ_sens)
        @test isapprox(minimum(Q_seg_grid), -0.0367; rtol=0.01)
        @test isapprox(maximum(Q_seg_grid), 0.0367; rtol=0.01)

        # Net domain-integrated sensible heat source is identically zero
        total_sens_energy = sum(Q_seg_grid) * cell_vol * dt
        @test isapprox(total_sens_energy, 0.0; atol=1e-10)

        # Horizontal sensible heat transport (flux_x)
        tkm_x = [
            1500.0 + 300.0 * ((floor(x / dx) * dx + dx / 2) / coords.xsize) for x in xm
        ]
        Fm_x = fill(0.25, marknum)
        gx_x = fill(1.0, coords.Ny, coords.Nx)
        gy_x = zeros(coords.Ny, coords.Nx)
        Q_seg_x = zeros(coords.Ny, coords.Nx)
        Erebus.apply_silicate_melt_segregation!(
            xm,
            ym,
            tm,
            tkm_x,
            Fm_x,
            marknum,
            dt,
            cfg_magma;
            coords=coords,
            gx=gx_x,
            gy=gy_x,
            Q_seg_grid=Q_seg_x,
            rho_melt=2800.0,
        )
        @test isapprox(minimum(Q_seg_x), -0.0367; rtol=0.01)
        @test isapprox(maximum(Q_seg_x), 0.0367; rtol=0.01)
        @test isapprox(sum(Q_seg_x), 0.0; atol=1e-14)
    end

    @testset "F12 & F33: 26Al/60Fe Power & Volume Weighting" begin
        cfg = SimulationConfig(; coreformation=CoreFormationConfig(; Xfe_bulk=0.20))
        coords = GridCoordinates(cfg.grid)
        marknum = 1000
        xm = collect(range(0.0, 1000.0; length=marknum))
        ym = collect(range(0.0, 1000.0; length=marknum))
        Vm = 1.0 # m^3
        tm = fill(1, marknum)
        phim = fill(0.0, marknum)
        timesum = 0.0

        tau_al = cfg.thermodynamics.t_half_al / log(2.0)
        Q_al = Erebus.Q_radiogenic(
            cfg.thermodynamics.f_al,
            cfg.thermodynamics.ratio_al,
            cfg.thermodynamics.E_al,
            tau_al,
            timesum,
        )

        rho_silicate = cfg.materials.rhosolidm[1]
        rho_metal = cfg.coreformation.rho_metal
        Xfe_val = cfg.coreformation.Xfe_bulk
        w_metal_val = Erebus.metal_volume_to_mass_fraction(Xfe_val, rho_metal, rho_silicate)

        hrsolidm, hrfluidm, hrmetalm = Erebus.calculate_radioactive_heating(
            true,
            false,
            timesum;
            ratio_al=cfg.thermodynamics.ratio_al,
            E_al=cfg.thermodynamics.E_al,
            f_al=cfg.thermodynamics.f_al,
            tau_al=tau_al,
            rho_metal=rho_metal,
            rhosolidm=cfg.materials.rhosolidm,
            rhofluidm=cfg.materials.rhofluidm,
            w_metal_ref=w_metal_val,
        )

        # Case 1: With metal group; 20 vol% metal holds more iron than CI
        phi_fe_ref = Xfe_val
        Xfe_bulk = fill(phi_fe_ref, marknum)
        rho_marker = (1.0 - phi_fe_ref) * rho_silicate + phi_fe_ref * rho_metal
        M_bulk_1 = marknum * Vm * rho_marker

        hrtotalm_1 = zeros(marknum)
        for m in 1:marknum
            phi_fe = Xfe_bulk[m]
            hr_solid = (1.0 - phi_fe) * hrsolidm[tm[m]] + phi_fe * hrmetalm[tm[m]]
            hrtotalm_1[m] = (1.0 - phim[m]) * hr_solid + phim[m] * hrfluidm[tm[m]]
        end
        total_power_1 = sum(hrtotalm_1 .* Vm)
        # Al per kg silicate stays at the CI value above the CI iron content
        expected_power_1 = M_bulk_1 * (1.0 - w_metal_val) * Q_al / 0.818
        ratio_1 = total_power_1 / expected_power_1
        @test isapprox(ratio_1, 1.0; rtol=1e-12)

        # Case 2: Without metal group (chondritic reference mixture)
        hr_sol_chon, _, hr_met_chon = Erebus.calculate_radioactive_heating(
            true,
            false,
            timesum;
            ratio_al=cfg.thermodynamics.ratio_al,
            E_al=cfg.thermodynamics.E_al,
            f_al=cfg.thermodynamics.f_al,
            tau_al=tau_al,
            rho_metal=rho_metal,
            rhosolidm=cfg.materials.rhosolidm,
            rhofluidm=cfg.materials.rhofluidm,
            w_metal_ref=Erebus.X_FE_REF_CHONDRITE,
        )
        phi_fe_2 = Erebus.chondritic_phi_fe(rho_silicate, rho_metal)
        hr_rock_2 = (1.0 - phi_fe_2) * hr_sol_chon[1] + phi_fe_2 * hr_met_chon[1]
        hr_vol_2 = (1.0 - phim[1]) * hr_rock_2 + phim[1] * hrfluidm[1]
        v_fe = Erebus.X_FE_REF_CHONDRITE / rho_metal
        v_si = (1.0 - Erebus.X_FE_REF_CHONDRITE) / rho_silicate
        rho_bulk_chondrite = 1.0 / (v_fe + v_si)
        expected_power_2 = rho_bulk_chondrite * Q_al
        @test isapprox(hr_vol_2, expected_power_2; rtol=1e-5)
    end

    @testset "F30: DTmax Convergence & Timestep Consistency" begin
        # When maxDTcurrent exceeds DTmax, the step rejects convergence
        DTmax = 20.0
        maxDTcurrent_exceeded = 50.0
        maxDTcurrent_ok = 15.0

        DMP = zeros(5, 5)
        pf = zeros(5, 5)
        pf0 = zeros(5, 5)
        titer = 1

        outcome_exceeded = Erebus.compute_thermochemical_iteration_outcome(
            DMP,
            pf,
            pf0,
            titer;
            pferrmax=1.0e5,
            maxDTcurrent=maxDTcurrent_exceeded,
            DTmax=DTmax,
        )
        @test outcome_exceeded == false

        outcome_ok = Erebus.compute_thermochemical_iteration_outcome(
            DMP, pf, pf0, titer; pferrmax=1.0e5, maxDTcurrent=maxDTcurrent_ok, DTmax=DTmax
        )
        @test outcome_ok == true

        # Timestep limiter reduces dt and honors dt_min clamp
        dt_reduced = Erebus.finalize_thermochemical_iteration_pass(
            50.0, 100.0, 1, 20.0; dt_min_val=10.0
        )
        @test isapprox(dt_reduced, 40.0; atol=1e-10)

        dt_clamped = Erebus.finalize_thermochemical_iteration_pass(
            100.0, 10.0, 1, 20.0; dt_min_val=5.0
        )
        @test isapprox(dt_clamped, 5.0; atol=1e-10)

        dt_unchanged = Erebus.finalize_thermochemical_iteration_pass(
            15.0, 100.0, 1, 20.0; dt_min_val=5.0
        )
        @test isapprox(dt_unchanged, 100.0; atol=1e-10)
    end

    @testset "F12 & F33: Marker Radiogenic Property Isolation (compute_hr)" begin
        @test iszero(Erebus.chondritic_phi_fe(0.0, 5450.0))
        @test iszero(Erebus.chondritic_phi_fe(-1.0, 5450.0))
        v_fe = Erebus.X_FE_REF_CHONDRITE / 5450.0
        v_si = (1.0 - Erebus.X_FE_REF_CHONDRITE) / 3000.0
        expected_phi = v_fe / (v_fe + v_si)
        @test isapprox(Erebus.chondritic_phi_fe(3000.0, 0.0), expected_phi; atol=1e-10)
        @test isapprox(Erebus.chondritic_phi_fe(3000.0, -10.0), expected_phi; atol=1e-10)

        marknum = 3
        (xm, ym, tm, tkm, sxxm, sxym, etavpm, phim, phinewm, pfm0, XWsolidm, XWsolidm0, Fm) = Erebus.setup_marker_properties(
            marknum
        )
        (rhototalm, rhocptotalm, etatotalm, hrtotalm, ktotalm, tkm_rhocptotalm, etafluidcur_inv_kphim, inv_gggtotalm, fricttotalm, cohestotalm, tenstotalm, rhofluidcur, alphasolidcur, alphafluidcur) = Erebus.setup_marker_properties_helpers(
            marknum
        )
        (Xfem, Xfem0, Xfe_bulk) = Erebus.setup_marker_metal_properties(marknum)

        tm .= 1
        phim .= 0.1
        tkm .= 500.0
        hrsolid = [100.0, 100.0, 0.0]
        hrfluid = [0.0, 0.0, 0.0]
        hrmetal = [50.0, 50.0, 0.0]

        # Case 1: coreformation_active = true: 0.9 of solid, which holds 0.25 of metal
        Xfe_bulk[1] = 0.25
        Erebus.compute_marker_properties!(
            1,
            tm,
            tkm,
            rhototalm,
            rhocptotalm,
            etatotalm,
            hrtotalm,
            ktotalm,
            tkm_rhocptotalm,
            etafluidcur_inv_kphim,
            hrsolid,
            hrfluid,
            phim,
            XWsolidm0,
            9,
            rhofluidcur;
            compute_hr=true,
            coreformation_active=true,
            Xfe_bulk=Xfe_bulk,
            Xfem=Xfem,
            hrmetalm=hrmetal,
        )
        @test isapprox(hrtotalm[1], 78.75; atol=1e-10)

        # Case 2: !coreformation_active with Xfe_bulk array
        Xfe_bulk[2] = 0.25
        Erebus.compute_marker_properties!(
            2,
            tm,
            tkm,
            rhototalm,
            rhocptotalm,
            etatotalm,
            hrtotalm,
            ktotalm,
            tkm_rhocptotalm,
            etafluidcur_inv_kphim,
            hrsolid,
            hrfluid,
            phim,
            XWsolidm0,
            9,
            rhofluidcur;
            compute_hr=true,
            coreformation_active=false,
            Xfe_bulk=Xfe_bulk,
            Xfem=Xfem,
            hrmetalm=hrmetal,
        )
        @test isapprox(hrtotalm[2], 78.75; atol=1e-10)

        # Case 3: !coreformation_active with chondritic reference fallback
        Erebus.compute_marker_properties!(
            3,
            tm,
            tkm,
            rhototalm,
            rhocptotalm,
            etatotalm,
            hrtotalm,
            ktotalm,
            tkm_rhocptotalm,
            etafluidcur_inv_kphim,
            hrsolid,
            hrfluid,
            phim,
            XWsolidm0,
            9,
            rhofluidcur;
            compute_hr=true,
            coreformation_active=false,
            Xfe_bulk=nothing,
            Xfem=Xfem,
            hrmetalm=hrmetal,
        )
        phi_fe_3 = Erebus.chondritic_phi_fe(3300.0, 5450.0)
        expected_3 = (1.0 - 0.1) * ((1.0 - phi_fe_3) * 100.0 + phi_fe_3 * 50.0)
        @test isapprox(hrtotalm[3], expected_3; atol=1e-10)

        # Case 4: compute_hr = false leaves hrtotalm unchanged
        hrtotalm[1] = -999.0
        Erebus.compute_marker_properties!(
            1,
            tm,
            tkm,
            rhototalm,
            rhocptotalm,
            etatotalm,
            hrtotalm,
            ktotalm,
            tkm_rhocptotalm,
            etafluidcur_inv_kphim,
            hrsolid,
            hrfluid,
            phim,
            XWsolidm0,
            9,
            rhofluidcur;
            compute_hr=false,
            coreformation_active=true,
            Xfe_bulk=Xfe_bulk,
            Xfem=Xfem,
            hrmetalm=hrmetal,
        )
        @test isapprox(hrtotalm[1], -999.0; atol=1e-10)
    end

    @testset "Adiabatic 0D Multi-Nuclide Step-Integral Energy Conservation" begin
        # 5-point Gauss-Legendre nodes and weights on [-1, 1]
        gl5_xi = [
            -sqrt(5.0 + 2.0 * sqrt(10.0 / 7.0)) / 3.0,
            -sqrt(5.0 - 2.0 * sqrt(10.0 / 7.0)) / 3.0,
            0.0,
            sqrt(5.0 - 2.0 * sqrt(10.0 / 7.0)) / 3.0,
            sqrt(5.0 + 2.0 * sqrt(10.0 / 7.0)) / 3.0,
        ]
        gl5_w = [
            (322.0 - 13.0 * sqrt(70.0)) / 900.0,
            (322.0 + 13.0 * sqrt(70.0)) / 900.0,
            128.0 / 225.0,
            (322.0 + 13.0 * sqrt(70.0)) / 900.0,
            (322.0 - 13.0 * sqrt(70.0)) / 900.0,
        ]

        function _gl5_decay_integral(Q0::Float64, tau::Float64, t_edges::Vector{Float64})
            total = 0.0
            for k in 1:(length(t_edges) - 1)
                a = t_edges[k]
                b = t_edges[k + 1]
                half_len = 0.5 * (b - a)
                mid = 0.5 * (a + b)
                sub = 0.0
                for q in 1:5
                    t_q = mid + half_len * gl5_xi[q]
                    sub += gl5_w[q] * Q0 * exp(-t_q / tau)
                end
                total += half_len * sub
            end
            return total
        end

        function _make_subinterval_edges(dt_hist::Vector{Float64})
            edges = Float64[0.0]
            t_cur = 0.0
            for dt_k in dt_hist
                push!(edges, t_cur + 0.5 * dt_k)
                t_cur += dt_k
                push!(edges, t_cur)
            end
            return edges
        end

        function _run_adiabatic_0d_box(
            nsteps::Int;
            hr_al::Bool=true,
            hr_fe::Bool=true,
            dt_yr::Float64=500_000.0,
            DTmax::Float64=1.0e6,
        )
            yr = Erebus.SECONDS_PER_YEAR
            T0 = 200.0
            # Volume share of the metal that holds all iron of a CI chondrite
            phi_fe_chond = Erebus.chondritic_phi_fe(3300.0, CoreFormationConfig().rho_metal)
            sv3(a, b, c) = Erebus.SVector{3,Float64}([a, b, c])
            cfg = SimulationConfig(;
                grid=GridConfig(; Nx=9, Ny=9, xsize=200_000.0, ysize=200_000.0),
                geometry=GeometryConfig(;
                    rplanet=90_000.0,
                    rcrust=90_000.0,
                    xcenter=100_000.0,
                    ycenter=100_000.0,
                    spherical_metric=false,
                    gravity_mode=:poisson2d,
                ),
                time=TimeConfig(;
                    n_steps=nsteps,
                    dt_initial=dt_yr,
                    dt_longest=dt_yr,
                    DTmax=DTmax,
                    yearlength=yr,
                ),
                materials=MaterialConfig(;
                    alphasolidm=sv3(0.0, 0.0, 0.0),
                    alphafluidm=sv3(0.0, 0.0, 0.0),
                    kphim0=sv3(1.0e-30, 1.0e-30, 1.0e-30),
                    tkm0=sv3(T0, T0, T0),
                    XWsolidm_init=sv3(0.0, 0.0, 0.0),
                ),
                thermodynamics=ThermalConfig(;
                    hr_al=hr_al,
                    hr_fe=hr_fe,
                    phim0=1.0e-4,
                    ice_latent_heat=false,
                    thermal_buoyancy=false,
                    surface_radiation=false,
                ),
                poroelasticity=PoroelasticConfig(;
                    phimin=1.0e-4, phimax=0.9999, hydrofracture=false
                ),
                reaction=ReactionConfig(; active=false),
                melting=MeltingConfig(; active=false),
                coreformation=CoreFormationConfig(;
                    percolation_active=false, settling_active=false, Xfe_bulk=phi_fe_chond
                ),
                venting=VentingConfig(; active=false),
                disk=DiskConfig(; enabled=false, model=:fixed, t_ambient=T0),
                solver=SolverConfig(;
                    dsubgridt=0.0, dsubgrids=0.0, p2m_mode=:tiled, max_plastic_iterations=4
                ),
                output=OutputConfig(;
                    mode=:telemetry, savematstep=100, visstep=100, save_final=false
                ),
            )
            Erebus.Config.validate_config(cfg)
            state, coords, ws = mktempdir() do tmpdir
                st, co, w, tel_io, _ = Erebus.init_simulation(cfg; output_path=tmpdir)
                tel_io !== nothing && close(tel_io)
                return st, co, w
            end

            fill!(state.markers.core.tm, Int8(1))
            if haskey(state.markers.groups, :metal)
                fill!(state.markers.groups.metal.Xfe_bulk, phi_fe_chond)
            end
            fill!(state.markers.core.phim, cfg.thermodynamics.phim0)
            fill!(state.markers.core.phinewm, cfg.thermodynamics.phim0)
            fill!(state.markers.core.pfm0, 0.0)
            fill!(state.markers.core.tkm, T0)
            fill!(state.grids.tk1, T0)
            fill!(state.grids.tk2, T0)
            fill!(state.grids.pr, 0.0)
            fill!(state.grids.pf, 0.0)
            fill!(state.grids.ps, 0.0)
            fill!(state.grids.pr0, 0.0)
            fill!(state.grids.pf0, 0.0)
            fill!(state.grids.ps0, 0.0)
            fill!(state.grids.gx, 0.0)
            fill!(state.grids.gy, 0.0)

            t0 = 2.0e6 * yr
            state.timesum = t0
            state.dt = dt_yr * yr
            dt_hist = Float64[]
            t_hist = Float64[t0]

            for step in 1:nsteps
                state.timestep = step
                dt_step_target = state.dt
                Erebus.prepare_step_ambient!(state, coords, cfg, ws)
                Erebus.radiogenic_heating!(state, coords, cfg)
                Erebus.interpolate_markers_to_grid!(
                    state,
                    coords,
                    cfg;
                    p2m_workspace=ws.p2m,
                    thread_buffers=ws.thread_buffers,
                    interp_arrays=ws.interp_arrays,
                )
                state.grids.gx .= 0.0
                state.grids.gy .= 0.0
                Erebus.snapshot_step_start_inventories!(ws, state, cfg)
                Erebus.update_step_start_pressures!(state)
                res = Base.CoreLogging.with_logger(Base.CoreLogging.NullLogger()) do
                    Erebus.solve_thermomechanical_iterations!(
                        state, coords, cfg, ws; dt_step_initial=dt_step_target
                    )
                end
                Erebus.diffuse_and_update_markers!(state, coords, cfg, ws)
                Erebus.vent_and_degas!(state, coords, cfg; Fm_step_start=ws.Fm_step_start)
                state.timesum += state.dt
                push!(dt_hist, state.dt)
                push!(t_hist, state.timesum)
                if res.dt_reduced_by_maxDT
                    state.dt = res.dt_next
                else
                    state.dt = min(state.dt * cfg.time.dtcoefup, cfg.time.dt_longest * yr)
                end
            end

            dT_center = state.grids.tk2[5, 5] - T0
            return (; cfg, t0, t_end=state.timesum, dt_hist, t_hist, dT_center)
        end

        function _analytical_0d_oracles(cfg, t0::Float64, dt_hist::Vector{Float64})
            phim0 = cfg.thermodynamics.phim0
            rho_sol = cfg.materials.rhosolidm[1]
            rho_met = cfg.coreformation.rho_metal
            X_fe = Erebus.X_FE_REF_CHONDRITE
            phi_fe = clamp(
                (X_fe / rho_met) / (X_fe / rho_met + (1.0 - X_fe) / rho_sol), 0.0, 1.0
            )
            # The rock holds its metal as a part of its own with 60Fe heating
            share = cfg.thermodynamics.hr_fe ? phi_fe : 0.0
            rhocp_solid =
                (1.0 - share) * cfg.materials.rhocpsolidm[1] +
                share * cfg.coreformation.rhocp_metal
            rhocp_eff = (1.0 - phim0) * rhocp_solid + phim0 * cfg.materials.rhocpfluidm[1]
            tau_al = cfg.thermodynamics.t_half_al / log(2.0)
            tau_fe = cfg.thermodynamics.t_half_fe / log(2.0)

            H0_al = if cfg.thermodynamics.hr_al
                Q0_al =
                    cfg.thermodynamics.f_al *
                    cfg.thermodynamics.ratio_al *
                    cfg.thermodynamics.E_al / tau_al
                (1.0 - phim0) *
                (1.0 - phi_fe) *
                (Q0_al / (1.0 - X_fe)) *
                rho_sol *
                exp(-t0 / tau_al)
            else
                0.0
            end
            H0_fe = if cfg.thermodynamics.hr_fe
                Q0_fe =
                    cfg.thermodynamics.f_fe *
                    cfg.thermodynamics.ratio_fe *
                    cfg.thermodynamics.E_fe / tau_fe
                (1.0 - phim0) * phi_fe * (Q0_fe / X_fe) * rho_met * exp(-t0 / tau_fe)
            else
                0.0
            end

            t_total = sum(dt_hist)
            edges = _make_subinterval_edges(dt_hist)
            E_gl5 =
                _gl5_decay_integral(H0_al, tau_al, edges) +
                _gl5_decay_integral(H0_fe, tau_fe, edges)
            E_closed =
                H0_al * tau_al * (-expm1(-t_total / tau_al)) +
                H0_fe * tau_fe * (-expm1(-t_total / tau_fe))

            E_start = 0.0
            E_end = 0.0
            E_wrong_lambda = 0.0
            t_cur = 0.0
            for dt_k in dt_hist
                H_t = H0_al * exp(-t_cur / tau_al) + H0_fe * exp(-t_cur / tau_fe)
                E_start += H_t * dt_k
                E_end +=
                    (
                        H0_al * exp(-(t_cur + dt_k) / tau_al) +
                        H0_fe * exp(-(t_cur + dt_k) / tau_fe)
                    ) * dt_k
                tau_al_w = tau_al / log(2.0)
                tau_fe_w = tau_fe / log(2.0)
                E_wrong_lambda +=
                    H0_al * exp(-t_cur / tau_al) * tau_al_w * (-expm1(-dt_k / tau_al_w)) +
                    H0_fe * exp(-t_cur / tau_fe) * tau_fe_w * (-expm1(-dt_k / tau_fe_w))
                t_cur += dt_k
            end

            return (;
                dT_gl5=E_gl5 / rhocp_eff,
                dT_closed=E_closed / rhocp_eff,
                dT_start=E_start / rhocp_eff,
                dT_end=E_end / rhocp_eff,
                dT_wrong_lambda=E_wrong_lambda / rhocp_eff,
            )
        end

        # 1. 20-step uniform dt = 0.5 Myr (26Al + 60Fe)
        res_both = _run_adiabatic_0d_box(20; hr_al=true, hr_fe=true, dt_yr=5.0e5)
        or_both = _analytical_0d_oracles(res_both.cfg, res_both.t0, res_both.dt_hist)
        @test isapprox(or_both.dT_gl5, or_both.dT_closed; atol=10 * eps(or_both.dT_closed))
        @test isapprox(res_both.dT_center, or_both.dT_gl5; rtol=1e-12)
        @test !isapprox(res_both.dT_center, or_both.dT_start; rtol=0.1)
        @test !isapprox(res_both.dT_center, or_both.dT_end; rtol=0.1)
        @test !isapprox(res_both.dT_center, or_both.dT_wrong_lambda; rtol=0.05)

        # 2. 20-step uniform dt = 0.5 Myr (26Al only)
        res_al = _run_adiabatic_0d_box(20; hr_al=true, hr_fe=false, dt_yr=5.0e5)
        or_al = _analytical_0d_oracles(res_al.cfg, res_al.t0, res_al.dt_hist)
        @test isapprox(res_al.dT_center, or_al.dT_gl5; rtol=1e-12)

        # 3. 5-step variable-dt with valid DTmax = 20.0 K mid-step dt cut
        res_cut = _run_adiabatic_0d_box(5; hr_al=true, hr_fe=true, dt_yr=5.0e5, DTmax=20.0)
        or_cut = _analytical_0d_oracles(res_cut.cfg, res_cut.t0, res_cut.dt_hist)
        @test res_cut.dt_hist[1] < 500_000.0 * Erebus.SECONDS_PER_YEAR
        @test isapprox(res_cut.dT_center, or_cut.dT_gl5; rtol=1e-12)
    end

    @testset "Pore-Ice Fusion Enthalpy Conservation, Solver Parity, and Rollback" begin
        # 1. compute_ice_liquid_fraction unit contracts and 3-class discrimination guards
        @test isapprox(
            Erebus.compute_ice_liquid_fraction(270.0; tmfluidphase=273.0, dT_ice=2.0),
            0.0;
            atol=1e-15,
        )
        @test isapprox(
            Erebus.compute_ice_liquid_fraction(273.0; tmfluidphase=273.0, dT_ice=2.0),
            0.0;
            atol=1e-15,
        )
        @test isapprox(
            Erebus.compute_ice_liquid_fraction(274.0; tmfluidphase=273.0, dT_ice=2.0),
            0.5;
            rtol=1e-14,
        )
        @test isapprox(
            Erebus.compute_ice_liquid_fraction(275.0; tmfluidphase=273.0, dT_ice=2.0),
            1.0;
            rtol=1e-14,
        )
        @test isapprox(
            Erebus.compute_ice_liquid_fraction(300.0; tmfluidphase=273.0, dT_ice=2.0),
            1.0;
            rtol=1e-14,
        )
        @test_throws DomainError Erebus.compute_ice_liquid_fraction(0.0)
        @test_throws DomainError Erebus.compute_ice_liquid_fraction(
            274.0; tmfluidphase=0.0, dT_ice=2.0
        )
        @test_throws DomainError Erebus.compute_ice_liquid_fraction(
            274.0; tmfluidphase=273.0, dT_ice=0.0
        )
        @test_throws DomainError Erebus.compute_ice_liquid_fraction(NaN)

        # Helper: uniform adiabatic 0-D box traversing [273, 275] K with pore-ice fusion active
        function _run_ice_fusion_box(;
            T0::Float64=270.0,
            dt_yr::Float64=60_000.0,
            nsteps::Int=1,
            DTmax::Float64=200.0,
            ice_on::Bool=true,
            solver_mode::Symbol=:direct,
            Q_vol::Union{Nothing,Float64}=nothing,
        )
            yr = Erebus.SECONDS_PER_YEAR
            sv3(a, b, c) = SVector{3,Float64}([a, b, c])
            cfg = SimulationConfig(;
                grid=GridConfig(; Nx=8, Ny=8, xsize=160_000.0, ysize=160_000.0),
                geometry=GeometryConfig(;
                    rplanet=70_000.0,
                    rcrust=70_000.0,
                    xcenter=80_000.0,
                    ycenter=80_000.0,
                    spherical_metric=false,
                    gravity_mode=:enclosed_mass,
                ),
                time=TimeConfig(;
                    n_steps=nsteps,
                    start_time=1.0e6,
                    dt_initial=dt_yr,
                    dt_longest=dt_yr,
                    dtcoefup=1.0,
                    DTmax=DTmax,
                    yearlength=yr,
                ),
                materials=MaterialConfig(;
                    alphasolidm=sv3(0.0, 0.0, 0.0),
                    alphafluidm=sv3(0.0, 0.0, 0.0),
                    kphim0=sv3(1.0e-30, 1.0e-30, 1.0e-30),
                    rhocpfluidm=sv3(4.2e6, 4.2e6, 3.0e6),
                    tkm0=sv3(T0, T0, T0),
                ),
                thermodynamics=ThermalConfig(;
                    hr_al=(Q_vol === nothing),
                    hr_fe=false,
                    phim0=0.35,
                    rho_ice=1000.0,
                    Lᶠ=333.55e3,
                    tmfluidphase=273.0,
                    ice_latent_heat=ice_on,
                    dT_ice=2.0,
                    thermal_buoyancy=false,
                    surface_radiation=false,
                ),
                reaction=ReactionConfig(; active=false),
                solver=SolverConfig(;
                    dsubgridt=0.0,
                    dsubgrids=0.0,
                    randomize_composition=false,
                    hydromech_solver=solver_mode,
                    darcy_elimination=(solver_mode === :matrix_free),
                    experimental=(solver_mode !== :direct),
                    krylov_rtol=1.0e-10,
                    krylov_atol=1.0e-12,
                ),
                output=OutputConfig(; savematstep=100, save_final=false),
            )
            Erebus.validate_config(cfg)
            st, co, ws = mktempdir() do tmpdir
                s, c, w, tio, _ = Erebus.init_simulation(cfg; output_path=tmpdir)
                tio !== nothing && close(tio)
                return s, c, w
            end
            fill!(st.markers.core.tm, Int8(1))
            fill!(st.markers.core.phim, 0.35)
            fill!(st.markers.core.phinewm, 0.35)
            fill!(st.markers.core.tkm, T0)
            st.timesum = 1.0e6 * yr
            st.dt = dt_yr * yr
            E_in = 0.0
            T_steps = Float64[]
            for step in 1:nsteps
                st.timestep = step
                Erebus.prepare_step_ambient!(st, co, cfg, ws)
                Erebus.radiogenic_heating!(st, co, cfg)
                if Q_vol !== nothing
                    fill!(st.markers.core.hrtotalm, Q_vol)
                end
                Erebus.snapshot_radiogenic_step_start!(ws, st, cfg)
                Erebus.interpolate_markers_to_grid!(
                    st,
                    co,
                    cfg;
                    p2m_workspace=ws.p2m,
                    thread_buffers=ws.thread_buffers,
                    interp_arrays=ws.interp_arrays,
                )
                st.grids.gx .= 0.0
                st.grids.gy .= 0.0
                Erebus.snapshot_step_start_inventories!(ws, st, cfg)
                Erebus.update_step_start_pressures!(st)
                res = Base.CoreLogging.with_logger(Base.CoreLogging.NullLogger()) do
                    Erebus.solve_thermomechanical_iterations!(
                        st, co, cfg, ws; dt_step_initial=st.dt
                    )
                end
                @test res.thermochemical_converged == true
                E_in += st.grids.HR[5, 5] * st.dt
                push!(T_steps, st.grids.tk2[5, 5])
                Erebus.diffuse_and_update_markers!(st, co, cfg, ws)
                Erebus.vent_and_degas!(st, co, cfg; Fm_step_start=ws.Fm_step_start)
                st.timesum += st.dt
                st.dt = res.dt_next
            end
            return (;
                T_end=st.grids.tk2[5, 5],
                T_steps,
                RHOCP=st.grids.RHOCP[5, 5],
                E_in,
                cfg,
                st,
                ws,
            )
        end

        # 2. Coarse 1-step leap right across [273, 275] K (270 K -> > 276 K): exact enthalpy conservation
        r_leap = _run_ice_fusion_box(; T0=270.0, dt_yr=140_000.0, nsteps=1, ice_on=true)
        r_off = _run_ice_fusion_box(; T0=270.0, dt_yr=140_000.0, nsteps=1, ice_on=false)
        L_vol_expected = 0.35 * 1000.0 * 333.55e3
        @test 276.0 < r_leap.T_end < 420.0
        # 3-class discrimination against lagged/disabled latent heat (~46 K higher!)
        @test 25.0 < (r_off.T_end - r_leap.T_end) < 70.0
        dH_total_leap = r_leap.RHOCP * (r_leap.T_end - 270.0) + L_vol_expected
        @test isapprox(dH_total_leap, r_leap.E_in; rtol=1e-12)

        # 3. Multi-step sub-band telescoping (8 steps of 6 kyr: >= 3 steps inside (273, 275) K -> > 276 K)
        r_multi = _run_ice_fusion_box(; T0=272.0, dt_yr=6_000.0, nsteps=8, ice_on=true)
        @test count(T -> 273.05 < T < 274.95, r_multi.T_steps) >= 3
        @test 276.0 < r_multi.T_end < 320.0
        dH_total_multi = r_multi.RHOCP * (r_multi.T_end - 272.0) + L_vol_expected
        @test isapprox(dH_total_multi, r_multi.E_in; rtol=1e-11)

        # 4. Partial-melt enthalpy conservation and solver parity (:direct == :iterative == :matrix_free)
        r_dir = _run_ice_fusion_box(;
            T0=272.0, dt_yr=15_000.0, nsteps=1, solver_mode=:direct
        )
        r_itr = _run_ice_fusion_box(;
            T0=272.0, dt_yr=15_000.0, nsteps=1, solver_mode=:iterative
        )
        r_mf = _run_ice_fusion_box(;
            T0=272.0, dt_yr=15_000.0, nsteps=1, solver_mode=:matrix_free
        )
        @test 273.1 < r_dir.T_end < 274.9
        f_dir = Erebus.compute_ice_liquid_fraction(
            r_dir.T_end; tmfluidphase=273.0, dT_ice=2.0
        )
        dH_dir = r_dir.RHOCP * (r_dir.T_end - 272.0) + L_vol_expected * f_dir
        @test isapprox(dH_dir, r_dir.E_in; rtol=1e-11)
        @test !isapprox(r_dir.RHOCP * (r_dir.T_end - 272.0), r_dir.E_in; rtol=0.1)
        @test !isapprox(
            r_dir.RHOCP * (r_dir.T_end - 272.0) + L_vol_expected, r_dir.E_in; rtol=0.1
        )
        @test isapprox(r_itr.T_end, r_dir.T_end; rtol=1e-7)
        @test isapprox(r_mf.T_end, r_dir.T_end; rtol=1e-7)

        # 4b. Exothermic refreezing across [273, 275] K (276 K -> < 272 K) & cycle-prone straddles + DTmax kinks
        r_freeze = _run_ice_fusion_box(; T0=276.0, dt_yr=60_000.0, nsteps=1, Q_vol=-8.0e-5)
        @test 255.0 < r_freeze.T_end < 272.0
        dH_freeze = r_freeze.RHOCP * (r_freeze.T_end - 276.0) - L_vol_expected
        @test isapprox(dH_freeze, r_freeze.E_in; rtol=1e-12)

        for (T0_cyc, dt_cyc, DT_cap) in (
            (266.0, 8_000.0, 20.0),
            (270.0, 5_000.0, 20.0),
            (271.5, 3_500.0, 20.0),
            (255.0, 22_000.0, 200.0),
            (253.0001, 30_000.0, 20.0),
            (270.0, 25_000.0, 3.0),
            (274.9, 3_000.0, 1.0),
        )
            r_c = _run_ice_fusion_box(; T0=T0_cyc, dt_yr=dt_cyc, nsteps=1, DTmax=DT_cap)
            @test abs(r_c.T_end - T0_cyc) <= DT_cap + 1.0e-12
            f0_c = Erebus.compute_ice_liquid_fraction(
                T0_cyc; tmfluidphase=273.0, dT_ice=2.0
            )
            f1_c = Erebus.compute_ice_liquid_fraction(
                r_c.T_end; tmfluidphase=273.0, dT_ice=2.0
            )
            dH_c = r_c.RHOCP * (r_c.T_end - T0_cyc) + L_vol_expected * (f1_c - f0_c)
            @test isapprox(dH_c, r_c.E_in; rtol=1e-11)
        end

        # 5. Sticky-air nodes (tm = 3) carry zero pore-ice latent heat
        cfg_air = SimulationConfig(;
            grid=GridConfig(; Nx=9, Ny=9, xsize=140_000.0, ysize=140_000.0),
            geometry=GeometryConfig(;
                rplanet=30_000.0, rcrust=30_000.0, xcenter=70_000.0, ycenter=70_000.0
            ),
            materials=MaterialConfig(; tkm0=SVector{3,Float64}([272.0, 272.0, 272.0])),
            thermodynamics=ThermalConfig(;
                ice_latent_heat=true, dT_ice=2.0, phim0=0.35, rho_ice=1000.0
            ),
            reaction=ReactionConfig(; active=false),
            output=OutputConfig(; savematstep=100, save_final=false),
        )
        mktempdir() do tmpdir
            st_a, co_a, ws_a, tio_a, _ = Erebus.init_simulation(cfg_air; output_path=tmpdir)
            tio_a !== nothing && close(tio_a)
            Erebus.prepare_step_ambient!(st_a, co_a, cfg_air, ws_a)
            Erebus.radiogenic_heating!(st_a, co_a, cfg_air)
            Erebus.interpolate_markers_to_grid!(
                st_a,
                co_a,
                cfg_air;
                p2m_workspace=ws_a.p2m,
                thread_buffers=ws_a.thread_buffers,
                interp_arrays=ws_a.interp_arrays,
            )
            st_a.dt = 1.0e10
            st_a.grids.ETAP .= 1.0e19
            st_a.grids.ETAPHI .= 1.0e20
            ws_a.hydromech.rx_eff .= 1.0e15
            ws_a.hydromech.ry_eff .= 1.0e15
            Erebus.solve_thermal_energy!(st_a, co_a, cfg_air, ws_a; titer=1)
            st_a.grids.tk2 .= 274.0
            Erebus.solve_thermal_energy!(st_a, co_a, cfg_air, ws_a; titer=2)
            # Corner interior P-node (2, 2) is pure sticky air outside rplanet = 30 km
            @test isapprox(ws_a.thermal.C_ice[2, 2], 0.0; atol=1e-15)
            @test isapprox(ws_a.thermal.Q_ice[2, 2], 0.0; atol=1e-15)
            # Center node (5, 5) is pure rock inside rplanet = 30 km
            @test 1.0e7 < ws_a.thermal.C_ice[5, 5] < 1.0e9
            # Non-positive trial temperature triggers retry residual rather than DomainError
            st_a.grids.tk2[5, 5] = -5.0
            tk_bad, ph_bad, nl_bad = Erebus._assess_thermal_nonlinear_state(
                st_a.grids, ws_a.thermal, co_a, cfg_air, nothing, true, st_a.dt
            )
            @test isinf(tk_bad) && isinf(ph_bad) && nl_bad
        end

        # 6. Snapshot rollback verification (retry at dt/2 matches fresh dt/2 run) & ThermochemicalConvergenceError
        cfg_retry = SimulationConfig(;
            grid=GridConfig(; Nx=9, Ny=9, xsize=140_000.0, ysize=140_000.0),
            geometry=GeometryConfig(;
                rplanet=50_000.0,
                rcrust=50_000.0,
                xcenter=70_000.0,
                ycenter=70_000.0,
                spherical_metric=false,
            ),
            time=TimeConfig(;
                n_steps=1, start_time=1.0e6, dt_initial=1_000.0, dt_longest=1_000.0
            ),
            materials=MaterialConfig(;
                tkm0=SVector{3,Float64}([272.4, 272.4, 272.4]),
                kphim0=SVector{3,Float64}([1.0e-30, 1.0e-30, 1.0e-30]),
            ),
            thermodynamics=ThermalConfig(;
                hr_al=true,
                ice_latent_heat=true,
                dT_ice=2.0,
                phim0=0.35,
                surface_temperature=:insulated,
            ),
            reaction=ReactionConfig(; active=false),
            solver=SolverConfig(;
                max_thermochemical_iterations=2,
                max_dt_reductions=3,
                randomize_composition=false,
            ),
            output=OutputConfig(; savematstep=100, save_final=false),
        )
        st_ret = mktempdir() do d_ret
            Base.CoreLogging.with_logger(Base.CoreLogging.NullLogger()) do
                Erebus.simulation_loop(cfg_retry; output_path=d_ret)
            end
        end
        dt_ret_yr = st_ret.dt / Erebus.SECONDS_PER_YEAR
        @test isapprox(dt_ret_yr, 250.0; rtol=1e-12)
        cfg_half_fresh = Erebus.override_config(
            cfg_retry,
            Dict{String,Any}(
                "time.dt_initial" => dt_ret_yr,
                "time.dt_longest" => dt_ret_yr,
                "solver.max_thermochemical_iterations" => 50,
            ),
        )
        st_fr = mktempdir() do d_fr
            Base.CoreLogging.with_logger(Base.CoreLogging.NullLogger()) do
                Erebus.simulation_loop(cfg_half_fresh; output_path=d_fr)
            end
        end
        @test isapprox(st_ret.grids.tk2, st_fr.grids.tk2; rtol=1e-13)
        @test isapprox(st_ret.markers.core.tkm, st_fr.markers.core.tkm; rtol=1e-13)

        cfg_rb = SimulationConfig(;
            grid=GridConfig(; Nx=9, Ny=9, xsize=140_000.0, ysize=140_000.0),
            geometry=GeometryConfig(;
                rplanet=50_000.0,
                rcrust=50_000.0,
                xcenter=70_000.0,
                ycenter=70_000.0,
                spherical_metric=false,
            ),
            time=TimeConfig(;
                n_steps=1, start_time=0.5e6, dt_initial=15_000.0, dt_longest=15_000.0
            ),
            materials=MaterialConfig(; tkm0=SVector{3,Float64}([272.5, 272.5, 170.0])),
            thermodynamics=ThermalConfig(;
                hr_al=true,
                ice_latent_heat=true,
                dT_ice=2.0,
                phim0=0.35,
                surface_temperature=:insulated,
            ),
            reaction=ReactionConfig(; active=false),
            solver=SolverConfig(;
                max_thermochemical_iterations=1,
                max_dt_reductions=1,
                randomize_composition=false,
            ),
            output=OutputConfig(; savematstep=100, save_final=false),
        )
        mktempdir() do tmpdir
            err_caught = nothing
            try
                Base.CoreLogging.with_logger(Base.CoreLogging.NullLogger()) do
                    Erebus.simulation_loop(cfg_rb; output_path=tmpdir)
                end
            catch e
                err_caught = e
            end
            @test err_caught isa Erebus.ThermochemicalConvergenceError
            @test err_caught.step == 1
            @test isapprox(err_caught.dt, 7_500.0 * Erebus.SECONDS_PER_YEAR; rtol=1e-12)
            msg_str = sprint(showerror, err_caught)
            @test occursin("ThermochemicalConvergenceError", msg_str)

            # Workspace grid resize check (telescope_domain! support)
            st_t, co_t, ws_t, tio_t, _ = Erebus.init_simulation(cfg_rb; output_path=tmpdir)
            tio_t !== nothing && close(tio_t)
            co_big = GridCoordinates(
                GridConfig(; Nx=17, Ny=17, xsize=140_000.0, ysize=140_000.0)
            )
            Erebus.reset_workspaces_for_grid!(ws_t, co_big, cfg_rb, length(st_t.markers))
            @test size(ws_t.thermal.C_rxn) == (co_big.Ny1, co_big.Nx1)
            @test size(ws_t.thermal.C_ice) == (co_big.Ny1, co_big.Nx1)
            @test size(ws_t.thermal.Q_ice) == (co_big.Ny1, co_big.Nx1)
            @test size(ws_t.thermal.tk2_prev_iter) == (co_big.Ny1, co_big.Nx1)
            @test size(ws_t.thermal.w_rock_sum) == (co_big.Ny1, co_big.Nx1)
            @test size(ws_t.thermal.ice_regime) == (co_big.Ny1, co_big.Nx1)

            # 7. Unit contracts on assemble_thermal_lse!, MatrixFreeThermalOperator, and convergence helpers
            co_u = GridCoordinates(GridConfig(; Nx=5, Ny=5, xsize=10_000.0, ysize=10_000.0))
            ny1, nx1 = co_u.Ny1, co_u.Nx1
            tk1_u = fill(274.0, ny1, nx1)
            rhocp_u = fill(3.3e6, ny1, nx1)
            kx_u = fill(3.0, ny1, co_u.Nx)
            ky_u = fill(3.0, co_u.Ny, nx1)
            zero_p = zeros(Float64, ny1, nx1)
            rt_u = zeros(Float64, ny1 * nx1)
            c_ext_u = fill(2.5e7, ny1, nx1)
            q_ice_u = fill(-1.0e-3, ny1, nx1)
            @test_throws ArgumentError Erebus.assemble_thermal_lse!(
                tk1_u,
                rhocp_u,
                kx_u,
                ky_u,
                zero_p,
                zero_p,
                zero_p,
                zero_p,
                rt_u,
                1.0e9;
                coords=co_u,
                C_extra=zeros(2, 2),
                tk_iter=tk1_u,
            )
            @test_throws ArgumentError Erebus.assemble_thermal_lse!(
                tk1_u,
                rhocp_u,
                kx_u,
                ky_u,
                zero_p,
                zero_p,
                zero_p,
                zero_p,
                rt_u,
                1.0e9;
                coords=co_u,
                C_extra=c_ext_u,
            )
            @test_throws ArgumentError Erebus.assemble_thermal_lse!(
                tk1_u,
                rhocp_u,
                kx_u,
                ky_u,
                zero_p,
                zero_p,
                zero_p,
                zero_p,
                rt_u,
                1.0e9;
                coords=co_u,
                Q_ice=zeros(2, 2),
            )
            @test_throws ArgumentError Erebus.MatrixFreeThermalOperator(
                rhocp_u, kx_u, ky_u, 1.0e9; coords=co_u, C_extra=zeros(2, 2)
            )
            LT_u = Erebus.assemble_thermal_lse!(
                tk1_u,
                rhocp_u,
                kx_u,
                ky_u,
                zero_p,
                zero_p,
                zero_p,
                zero_p,
                rt_u,
                1.0e9;
                coords=co_u,
                C_extra=c_ext_u,
                tk_iter=tk1_u,
                Q_ice=q_ice_u,
            )
            op_u = Erebus.MatrixFreeThermalOperator(
                rhocp_u, kx_u, ky_u, 1.0e9; coords=co_u, C_extra=c_ext_u
            )
            x_probe = collect(range(250.0, 310.0; length=ny1 * nx1))
            y_mf = zeros(Float64, ny1 * nx1)
            Erebus.apply_thermal_A!(y_mf, op_u, x_probe)
            y_sp = LT_u.cscmatrix * x_probe
            @test isapprox(y_mf, y_sp; rtol=1e-13)
            diag_mf = Erebus.compute_operator_diagonal(op_u)
            diag_sp = [LT_u.cscmatrix[k, k] for k in 1:(ny1 * nx1)]
            @test isapprox(diag_mf, diag_sp; rtol=1e-13)

            @test !Erebus.compute_thermochemical_iteration_outcome(
                zero_p,
                zero_p,
                zero_p,
                1;
                thermal_nonlinear_active=true,
                tkerr=0.0,
                tkerrmax=1.0e-3,
            )
            @test !Erebus.compute_thermochemical_iteration_outcome(
                zero_p,
                zero_p,
                zero_p,
                2;
                thermal_nonlinear_active=true,
                tkerr=5.0e-3,
                tkerrmax=1.0e-3,
            )
            @test Erebus.compute_thermochemical_iteration_outcome(
                zero_p,
                zero_p,
                zero_p,
                2;
                thermal_nonlinear_active=true,
                tkerr=5.0e-4,
                tkerrmax=1.0e-3,
                pferr=10.0,
                pferrmax=100.0,
            )
            dt_sec_cut = Base.CoreLogging.with_logger(Base.CoreLogging.NullLogger()) do
                Erebus.finalize_thermochemical_iteration_pass(
                    20.506, 1.4598e11, 3, 20.0; dt_prev_cut=1.5000e11, maxDT_prev_cut=20.550
                )
            end
            @test 0.8e11 < dt_sec_cut < 1.1e11
            dt_large_ov = Base.CoreLogging.with_logger(Base.CoreLogging.NullLogger()) do
                Erebus.finalize_thermochemical_iteration_pass(
                    1000.0, 1.0e11, 3, 20.0; dt_prev_cut=2.0e11, maxDT_prev_cut=1001.0
                )
            end
            @test isapprox(dt_large_ov, 1.0e11 * (20.0 / 1000.0); rtol=1e-12)
            dt_concave_ov = Base.CoreLogging.with_logger(Base.CoreLogging.NullLogger()) do
                Erebus.finalize_thermochemical_iteration_pass(
                    70.0, 6.7315e8, 3, 20.0; dt_prev_cut=1.2262e10, maxDT_prev_cut=364.3
                )
            end
            @test isapprox(dt_concave_ov, 6.7315e8 * (20.0 / 70.0); rtol=1e-12)
        end
    end
end
