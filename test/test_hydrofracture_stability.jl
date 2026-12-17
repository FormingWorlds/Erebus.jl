using Test
using Erebus
using LinearAlgebra
using JLD2

@testset "Hydrofracture Stability and Limiters" begin
    @testset "Darcy Resistance Under-Relaxation Recurrence" begin
        rx_new = 5.0e8
        rx_0 = 1.0e10
        theta = 0.3

        # Iteration sequence: rx^{(k)} = theta * rx_new + (1 - theta) * rx^{(k-1)}
        rx_k = rx_0
        e0 = rx_0 - rx_new
        for k in 1:5
            rx_k = theta * rx_new + (1.0 - theta) * rx_k
            analytic_diff = (1.0 - theta)^k * e0
            curr_diff = rx_k - rx_new
            @test isapprox(curr_diff, analytic_diff; rtol=1.0e-12)
        end

        # Neutral identity: theta = 1.0 matches undamped sequence bitwise
        theta_neutral = 1.0
        rx_undamped = theta_neutral * rx_new + (1.0 - theta_neutral) * rx_0
        @test rx_undamped === rx_new
    end

    @testset "C1 Overpressure Regularisation Ramp" begin
        delta = 0.05
        kappa = 1000.0
        gamma = 1.0

        # Exact zero for non-positive normalised overpressures
        @test Erebus.hydrofracture_overpressure_ramp(-1.0, delta) === 0.0
        @test Erebus.hydrofracture_overpressure_ramp(0.0, delta) === 0.0
        @test isnan(Erebus.hydrofracture_overpressure_ramp(NaN, delta))
        @test Erebus.hydrofracture_overpressure_ramp(Inf, delta) == Inf

        # DomainError validation for invalid ramp_width
        @test_throws DomainError Erebus.hydrofracture_overpressure_ramp(0.5, -0.05)
        @test_throws DomainError Erebus.hydrofracture_overpressure_ramp(0.5, NaN)

        # Quadratic transition regime: 0 < x < delta
        sigma_t = 1.0e7
        x_mid = 0.5 * delta
        val_mid = Erebus.hydrofracture_overpressure_ramp(x_mid, delta)
        @test isapprox(val_mid, (x_mid^2) / (2.0 * delta); rtol=1.0e-12)
        f_mid = Erebus.compute_hydrofracture_factor(
            -sigma_t * (1.0 + x_mid),
            sigma_t;
            active=true,
            kappa_frac=kappa,
            gamma=gamma,
            ramp_width=delta,
        )
        @test isapprox(f_mid, 1.0 + kappa * val_mid^gamma; rtol=1.0e-12)

        # Continuity of value at x = delta
        val_at_delta = Erebus.hydrofracture_overpressure_ramp(delta, delta)
        @test isapprox(val_at_delta, 0.5 * delta; atol=1.0e-15)

        # Peak log-slope law for gamma = 1: sqrt(kappa/(2*delta)) for delta >= 2/kappa,
        # and kappa / (1 + kappa*delta/2) at x = delta for 0 < delta < 2/kappa.
        h_fd = 1.0e-7
        x_pk_large = sqrt(2.0 * delta / kappa)
        f_plus =
            1.0 + kappa * Erebus.hydrofracture_overpressure_ramp(x_pk_large + h_fd, delta)
        f_minus =
            1.0 + kappa * Erebus.hydrofracture_overpressure_ramp(x_pk_large - h_fd, delta)
        @test isapprox(
            (log(f_plus) - log(f_minus)) / (2.0 * h_fd),
            sqrt(kappa / (2.0 * delta));
            rtol=1.0e-6,
        )
        delta_small = 1.0e-3
        h_one = 1.0e-9
        f_s_0 =
            1.0 + kappa * Erebus.hydrofracture_overpressure_ramp(delta_small, delta_small)
        f_s_plus =
            1.0 +
            kappa * Erebus.hydrofracture_overpressure_ramp(delta_small + h_one, delta_small)
        f_s_minus =
            1.0 +
            kappa * Erebus.hydrofracture_overpressure_ramp(delta_small - h_one, delta_small)
        peak_small = kappa / (1.0 + 0.5 * kappa * delta_small)
        @test isapprox((log(f_s_plus) - log(f_s_0)) / h_one, peak_small; rtol=1.0e-5)
        @test isapprox((log(f_s_0) - log(f_s_minus)) / h_one, peak_small; rtol=1.0e-5)

        # C1 Continuity: left and right numerical derivatives at x = delta
        h = 1.0e-7
        d_left =
            (val_at_delta - Erebus.hydrofracture_overpressure_ramp(delta - h, delta)) / h
        d_right =
            (Erebus.hydrofracture_overpressure_ramp(delta + h, delta) - val_at_delta) / h
        @test isapprox(d_left, 1.0; atol=1.0e-5)
        @test isapprox(d_right, 1.0; atol=1.0e-5)
        @test isapprox(d_left, d_right; atol=1.0e-5)

        # Asymptotic linearity at large overpressure: s(x) - x == -delta / 2
        x_large = 10.0 * delta
        s_large = Erebus.hydrofracture_overpressure_ramp(x_large, delta)
        @test isapprox(s_large - x_large, -0.5 * delta; atol=1.0e-12)

        # Exact reproduction of hard kink law when delta = 0.0
        @test Erebus.hydrofracture_overpressure_ramp(-0.5, 0.0) === 0.0
        @test Erebus.hydrofracture_overpressure_ramp(0.0, 0.0) === 0.0
        @test Erebus.hydrofracture_overpressure_ramp(0.42, 0.0) === 0.42

        # Compressive / intact state -> factor 1.0
        f_intact = Erebus.compute_hydrofracture_factor(
            1.0e7, sigma_t; active=true, kappa_frac=kappa, gamma=gamma, ramp_width=delta
        )
        @test f_intact === 1.0

        # Overpressured state with ramp
        peff_over = -1.5e7
        norm_over = (-peff_over - sigma_t) / sigma_t # 0.5
        s_expected = Erebus.hydrofracture_overpressure_ramp(norm_over, delta)
        f_ramp = Erebus.compute_hydrofracture_factor(
            peff_over, sigma_t; active=true, kappa_frac=kappa, gamma=gamma, ramp_width=delta
        )
        @test isapprox(f_ramp, 1.0 + kappa * s_expected^gamma; rtol=1.0e-12)
    end

    @testset "Stokes-Darcy Assembly and Flux Reconstruction Relaxation Integration" begin
        Nx, Ny = 5, 5
        Nx1, Ny1 = Nx + 1, Ny + 1
        coords = GridCoordinates(GridConfig(Nx=Nx, Ny=Ny, xsize=1000.0, ysize=1000.0))

        eta_f = 1.0e-3
        k_perm = 1.0e-12
        sigma_t_val = 1.0e6
        ETA = fill(1e20, Ny, Nx)
        ETAP = fill(1e20, Ny1, Nx1)
        GGG = fill(1e10, Ny, Nx)
        GGGP = fill(1e10, Ny1, Nx1)
        SXY0 = zeros(Ny, Nx)
        SXX0 = zeros(Ny, Nx)
        RHOX = fill(3000.0, Ny1, Nx1)
        RHOY = fill(3000.0, Ny1, Nx1)
        RHOFX = fill(1000.0, Ny1, Nx1)
        RHOFY = fill(1000.0, Ny1, Nx1)
        RX = fill(eta_f / k_perm, Ny1, Nx1)
        RY = fill(eta_f / k_perm, Ny1, Nx1)
        KX = fill(k_perm, Ny1, Nx1)
        KY = fill(k_perm, Ny1, Nx1)
        ETAPHI = fill(1e24, Ny1, Nx1)
        BETAPHI = fill(1e-10, Ny1, Nx1)
        PHI = fill(0.1, Ny1, Nx1)
        phim0_val = 0.1
        gx = zeros(Ny1, Nx1)
        gy = fill(10.0, Ny1, Nx1)
        pr0 = zeros(Ny1, Nx1)
        pf0 = zeros(Ny1, Nx1)
        DMP = zeros(Ny1, Nx1)
        dt = 1.0e6
        R = zeros(Nx1 * Ny1 * 6)
        pr = fill(1.0e6, Ny1, Nx1)
        pf = fill(3.0e6, Ny1, Nx1) # Pf > Pr -> tensile overpressure Peff = -2e6 Pa
        TEN = fill(sigma_t_val, Ny, Nx)

        rx_eff_out = zeros(Ny1, Nx1)
        ry_eff_out = zeros(Ny1, Nx1)
        rx_eff_prev = fill(2.0 * eta_f / k_perm, Ny1, Nx1)
        ry_eff_prev = fill(2.0 * eta_f / k_perm, Ny1, Nx1)

        L = Erebus.assemble_hydromechanical_lse!(
            ETA,
            ETAP,
            GGG,
            GGGP,
            SXY0,
            SXX0,
            RHOX,
            RHOY,
            RHOFX,
            RHOFY,
            RX,
            RY,
            ETAPHI,
            BETAPHI,
            PHI,
            gx,
            gy,
            pr0,
            pf0,
            DMP,
            dt,
            R;
            pr=pr,
            pf=pf,
            TEN=TEN,
            KX=KX,
            KY=KY,
            kphim0=k_perm,
            phim0_val=phim0_val,
            hydrofracture=true,
            theta_frac=0.5,
            ramp_width=0.05,
            rx_eff_prev=rx_eff_prev,
            ry_eff_prev=ry_eff_prev,
            rx_eff_out=rx_eff_out,
            ry_eff_out=ry_eff_out,
            coords=coords,
        )

        @test all(rx_eff_out .> 0.0)
        @test all(ry_eff_out .> 0.0)
        # Boundary nodes must match unrelaxed RX
        @test rx_eff_out[1, 1] == RX[1, 1]
        @test ry_eff_out[1, 1] == RY[1, 1]
        # Relaxed resistance must match analytic 0.5 * r_target + 0.5 * r_prev
        r_target_ana = 1.0e-3 / 9.76e-10
        r_relaxed_ana = 0.5 * r_target_ana + 0.5 * (2.0 * eta_f / k_perm)
        @test isapprox(rx_eff_out[2, 2], r_relaxed_ana; rtol=1.0e-12)
        @test isapprox(ry_eff_out[2, 2], r_relaxed_ana; rtol=1.0e-12)

        # Neutral identity: theta = 1.0 with Inf in rx_eff_prev does not produce NaN
        rx_eff_out_inf = zeros(Ny1, Nx1)
        rx_eff_prev_inf = fill(Inf, Ny1, Nx1)
        Erebus.assemble_hydromechanical_lse!(
            ETA,
            ETAP,
            GGG,
            GGGP,
            SXY0,
            SXX0,
            RHOX,
            RHOY,
            RHOFX,
            RHOFY,
            RX,
            RY,
            ETAPHI,
            BETAPHI,
            PHI,
            gx,
            gy,
            pr0,
            pf0,
            DMP,
            dt,
            R;
            pr=pr,
            pf=pf,
            TEN=TEN,
            KX=KX,
            KY=KY,
            kphim0=k_perm,
            phim0_val=phim0_val,
            hydrofracture=true,
            theta_frac=1.0,
            ramp_width=0.05,
            rx_eff_prev=rx_eff_prev_inf,
            ry_eff_prev=rx_eff_prev_inf,
            rx_eff_out=rx_eff_out_inf,
            ry_eff_out=zeros(Ny1, Nx1),
            coords=coords,
        )
        @test all(!isnan, rx_eff_out_inf)
        @test rx_eff_out_inf[2, 2] == r_target_ana

        # Darcy flux reconstruction must not produce NaN or Inf
        qxD = zeros(Ny1, Nx1)
        qyD = zeros(Ny1, Nx1)
        Erebus.reconstruct_darcy_fluxes!(
            qxD,
            qyD,
            pf,
            RHOFX,
            RHOFY,
            RX,
            RY,
            gx,
            gy,
            coords;
            hydrofracture=true,
            pr=pr,
            TEN=TEN,
            KX=KX,
            KY=KY,
            PHI=PHI,
            kphim0=k_perm,
            phim0_val=phim0_val,
            rx_eff=rx_eff_out,
            ry_eff=ry_eff_out,
        )
        @test all(isfinite, qxD)
        @test all(isfinite, qyD)
    end

    @testset "4-Variable Stokes-Darcy Assembly Hydrofracture Integration" begin
        Nx, Ny = 5, 5
        Nx1, Ny1 = Nx + 1, Ny + 1
        coords = GridCoordinates(GridConfig(Nx=Nx, Ny=Ny, xsize=1000.0, ysize=1000.0))

        eta_f = 1.0e-3
        k_perm = 1.0e-12
        sigma_t_val = 1.0e6
        ETA = fill(1e20, Ny, Nx)
        ETAP = fill(1e20, Ny1, Nx1)
        GGG = fill(1e10, Ny, Nx)
        GGGP = fill(1e10, Ny1, Nx1)
        SXY0 = zeros(Ny, Nx)
        SXX0 = zeros(Ny, Nx)
        RHOX = fill(3000.0, Ny1, Nx1)
        RHOY = fill(3000.0, Ny1, Nx1)
        RHOFX = fill(1000.0, Ny1, Nx1)
        RHOFY = fill(1000.0, Ny1, Nx1)
        RX = fill(eta_f / k_perm, Ny1, Nx1)
        RY = fill(eta_f / k_perm, Ny1, Nx1)
        KX = fill(k_perm, Ny1, Nx1)
        KY = fill(k_perm, Ny1, Nx1)
        ETAPHI = fill(1e24, Ny1, Nx1)
        BETAPHI = fill(1e-10, Ny1, Nx1)
        PHI = fill(0.1, Ny1, Nx1)
        phim0_val = 0.1
        gx = zeros(Ny1, Nx1)
        gy = fill(10.0, Ny1, Nx1)
        pr0 = zeros(Ny1, Nx1)
        pf0 = zeros(Ny1, Nx1)
        DMP = zeros(Ny1, Nx1)
        dt = 1.0e6
        R4 = zeros(Nx1 * Ny1 * 4)
        pr = fill(1.0e6, Ny1, Nx1)
        pf = fill(3.0e6, Ny1, Nx1)
        TEN = fill(sigma_t_val, Ny, Nx)

        rx_eff_out_4 = zeros(Ny1, Nx1)
        ry_eff_out_4 = zeros(Ny1, Nx1)
        rx_eff_prev = fill(2.0 * eta_f / k_perm, Ny1, Nx1)
        ry_eff_prev = fill(2.0 * eta_f / k_perm, Ny1, Nx1)

        L4 = Erebus.assemble_hydromechanical_4var_lse!(
            ETA,
            ETAP,
            GGG,
            GGGP,
            SXY0,
            SXX0,
            RHOX,
            RHOY,
            RHOFX,
            RHOFY,
            RX,
            RY,
            ETAPHI,
            BETAPHI,
            PHI,
            gx,
            gy,
            pr0,
            pf0,
            DMP,
            dt,
            R4;
            pr=pr,
            pf=pf,
            TEN=TEN,
            KX=KX,
            KY=KY,
            kphim0=k_perm,
            phim0_val=phim0_val,
            hydrofracture=true,
            theta_frac=0.5,
            ramp_width=0.05,
            rx_eff_prev=rx_eff_prev,
            ry_eff_prev=ry_eff_prev,
            rx_eff_out=rx_eff_out_4,
            ry_eff_out=ry_eff_out_4,
            coords=coords,
        )

        @test all(rx_eff_out_4 .> 0.0)
        @test all(ry_eff_out_4 .> 0.0)
        r_target_ana = 1.0e-3 / 9.76e-10
        r_relaxed_ana = 0.5 * r_target_ana + 0.5 * (2.0 * eta_f / k_perm)
        Nx_val = Nx1 - 1
        Ny_val = Ny1 - 1
        for j in 2:(Nx_val - 1), i in 2:(Ny1 - 1)
            @test isapprox(rx_eff_out_4[i, j], r_relaxed_ana; rtol=1.0e-12)
        end
        for j in 2:(Nx1 - 1), i in 2:(Ny_val - 1)
            @test isapprox(ry_eff_out_4[i, j], r_relaxed_ana; rtol=1.0e-12)
        end

        # Neutral identity: theta = 1.0 with Inf in rx_eff_prev does not produce NaN
        rx_eff_out_inf = zeros(Ny1, Nx1)
        ry_eff_out_inf = zeros(Ny1, Nx1)
        rx_eff_prev_inf = fill(Inf, Ny1, Nx1)
        Erebus.assemble_hydromechanical_4var_lse!(
            ETA,
            ETAP,
            GGG,
            GGGP,
            SXY0,
            SXX0,
            RHOX,
            RHOY,
            RHOFX,
            RHOFY,
            RX,
            RY,
            ETAPHI,
            BETAPHI,
            PHI,
            gx,
            gy,
            pr0,
            pf0,
            DMP,
            dt,
            R4;
            pr=pr,
            pf=pf,
            TEN=TEN,
            KX=KX,
            KY=KY,
            kphim0=k_perm,
            phim0_val=phim0_val,
            hydrofracture=true,
            theta_frac=1.0,
            ramp_width=0.05,
            rx_eff_prev=rx_eff_prev_inf,
            ry_eff_prev=rx_eff_prev_inf,
            rx_eff_out=rx_eff_out_inf,
            ry_eff_out=ry_eff_out_inf,
            coords=coords,
        )
        @test all(!isnan, rx_eff_out_inf)
        @test all(!isnan, ry_eff_out_inf)
        @test rx_eff_out_inf[2, 2] == r_target_ana

        # Reconstructed fluxes with 4-var effective resistances
        qxD = zeros(Ny1, Nx1)
        qyD = zeros(Ny1, Nx1)
        Erebus.reconstruct_darcy_fluxes!(
            qxD,
            qyD,
            pf,
            RHOFX,
            RHOFY,
            RX,
            RY,
            gx,
            gy,
            coords;
            hydrofracture=true,
            pr=pr,
            TEN=TEN,
            KX=KX,
            KY=KY,
            PHI=PHI,
            kphim0=k_perm,
            phim0_val=phim0_val,
            rx_eff=rx_eff_out_4,
            ry_eff=ry_eff_out_4,
        )
        @test all(isfinite, qxD)
        @test all(isfinite, qyD)
    end

    @testset "Configuration Schema and Parameter Bounds" begin
        # Valid default configuration validation
        cfg_def = default_config()
        @test validate_config(cfg_def) === nothing

        # PoroelasticConfig validation
        @test_throws DomainError PoroelasticConfig(; theta_frac=0.0)
        @test_throws DomainError PoroelasticConfig(; theta_frac=-0.1)
        @test_throws DomainError PoroelasticConfig(; theta_frac=1.5)
        @test_throws DomainError PoroelasticConfig(; ramp_width=-0.1)
        @test_throws DomainError PoroelasticConfig(; ramp_width=1.5)
        @test_throws DomainError PoroelasticConfig(; rx_floor_prefactor=0.0)
        @test_throws DomainError PoroelasticConfig(; rx_floor_prefactor=-1.0)

        # CoreFormationConfig limiter validation
        @test_throws DomainError CoreFormationConfig(; droplet_radius_min=-1.0e-4)
        @test_throws DomainError CoreFormationConfig(;
            droplet_radius_min=0.1, droplet_radius_max=0.05
        )
        @test_throws DomainError CoreFormationConfig(; settling_drhog_floor=0.0)
        @test_throws DomainError CoreFormationConfig(; g_acc_floor_settling=0.0)
        @test_throws DomainError CoreFormationConfig(; v_rel_floor=0.0)

        # MagmaTransportConfig limiter validation
        @test_throws DomainError MagmaTransportConfig(; eta_solid_floor=0.0)
        @test_throws DomainError MagmaTransportConfig(; eta_solid_floor=-1.0)
    end

    @testset "Precomputed Effective Resistance Assembly (6-var and 4-var)" begin
        # Non-square grid with anisotropic gradients discriminates x/y stencils and TEN offsets.
        coords = GridCoordinates(6, 5; xsize=1.2e5, ysize=1.0e5)
        Ny, Nx, Ny1, Nx1 = coords.Ny, coords.Nx, coords.Ny1, coords.Nx1
        ETA = fill(1.0e18, Ny, Nx)
        ETAP = fill(1.0e18, Ny1, Nx1)
        GGG = fill(1.0e10, Ny, Nx)
        GGGP = fill(1.0e10, Ny1, Nx1)
        SXY0 = zeros(Ny, Nx)
        SXX0 = zeros(Ny1, Nx1)
        RHOX = fill(3000.0, Ny1, Nx1)
        RHOY = fill(3000.0, Ny1, Nx1)
        RHOFX = fill(1000.0, Ny1, Nx1)
        RHOFY = fill(1000.0, Ny1, Nx1)
        eta_f = 1.0e-3
        k_perm = 1.0e-12
        RX = [eta_f / k_perm * (1.0 + 0.1 * i + 0.25 * j) for i in 1:Ny1, j in 1:Nx1]
        RY = [eta_f / k_perm * (1.0 + 0.2 * i + 0.15 * j) for i in 1:Ny1, j in 1:Nx1]
        ETAPHI = fill(1.0e18, Ny1, Nx1)
        BETAPHI = fill(1.0e-10, Ny1, Nx1)
        PHI = [0.15 + 0.01 * i + 0.015 * j for i in 1:Ny1, j in 1:Nx1]
        PHIX = [0.14 + 0.012 * i + 0.018 * j for i in 1:Ny1, j in 1:Nx1]
        PHIY = [0.16 + 0.017 * i + 0.011 * j for i in 1:Ny1, j in 1:Nx1]
        gx = zeros(Ny1, Nx1)
        gy = fill(0.05, Ny1, Nx1)
        pr0 = fill(1.0e6, Ny1, Nx1)
        pf0 = fill(1.0e6, Ny1, Nx1)
        DMP = zeros(Ny1, Nx1)
        pr = [1.0e6 + 1.5e4 * i + 2.5e4 * j for i in 1:Ny1, j in 1:Nx1]
        pf = [1.15e6 + 3.0e4 * i + 1.0e4 * j for i in 1:Ny1, j in 1:Nx1]
        TEN = [4.0e4 + 5.0e3 * i + 9.0e3 * j for i in 1:Ny, j in 1:Nx]
        KX = fill(k_perm, Ny1, Nx1)
        KY = fill(k_perm, Ny1, Nx1)
        dt = 1.0e9

        # Evaluate raw hydrofracture resistances via shared helper and check parity with assemblers.
        rx_raw = copy(RX)
        ry_raw = copy(RY)
        Erebus._fill_raw_hydrofracture_resistances!(
            rx_raw,
            ry_raw,
            RX,
            RY,
            pr,
            pf,
            TEN,
            PHIX,
            PHIY;
            kphim0=k_perm,
            phim0_val=0.2,
            phimin_val=1.0e-4,
            kappa_frac=1.0e3,
            gamma_frac=1.0,
            k_frac_max=1.0e-9,
            ramp_width=0.05,
            rx_floor_prefactor=1.0e-5,
        )

        # 6-var parity and precomputed-mode equivalence
        R6_ref = zeros(6 * Ny1 * Nx1)
        rx6_ref = zeros(Ny1, Nx1)
        ry6_ref = zeros(Ny1, Nx1)
        L6_ref = Erebus.assemble_hydromechanical_lse!(
            ETA,
            ETAP,
            GGG,
            GGGP,
            SXY0,
            SXX0,
            RHOX,
            RHOY,
            RHOFX,
            RHOFY,
            RX,
            RY,
            ETAPHI,
            BETAPHI,
            PHI,
            gx,
            gy,
            pr0,
            pf0,
            DMP,
            dt,
            R6_ref;
            coords=coords,
            hydrofracture=true,
            pr=pr,
            pf=pf,
            TEN=TEN,
            KX=KX,
            KY=KY,
            PHIX=PHIX,
            PHIY=PHIY,
            kphim0=k_perm,
            phim0_val=0.2,
            ramp_width=0.05,
            theta_frac=1.0,
            rx_eff_out=rx6_ref,
            ry_eff_out=ry6_ref,
        )
        @test isapprox(rx_raw, rx6_ref; rtol=1.0e-14)
        @test isapprox(ry_raw, ry6_ref; rtol=1.0e-14)

        rx_pre = copy(rx6_ref) .* 1.3
        ry_pre = copy(ry6_ref) .* 1.3
        rx_pre_copy = copy(rx_pre)
        ry_pre_copy = copy(ry_pre)
        R6_pre = zeros(6 * Ny1 * Nx1)
        L6_pre = Erebus.assemble_hydromechanical_lse!(
            ETA,
            ETAP,
            GGG,
            GGGP,
            SXY0,
            SXX0,
            RHOX,
            RHOY,
            RHOFX,
            RHOFY,
            RX,
            RY,
            ETAPHI,
            BETAPHI,
            PHI,
            gx,
            gy,
            pr0,
            pf0,
            DMP,
            dt,
            R6_pre;
            coords=coords,
            hydrofracture=true,
            pr=pr,
            pf=pf,
            TEN=TEN,
            KX=KX,
            KY=KY,
            PHIX=PHIX,
            PHIY=PHIY,
            kphim0=k_perm,
            phim0_val=0.2,
            ramp_width=0.05,
            theta_frac=1.0,
            rx_eff_out=rx_pre,
            ry_eff_out=ry_pre,
            use_precomputed_r_eff=true,
        )
        R6_man = zeros(6 * Ny1 * Nx1)
        L6_man = Erebus.assemble_hydromechanical_lse!(
            ETA,
            ETAP,
            GGG,
            GGGP,
            SXY0,
            SXX0,
            RHOX,
            RHOY,
            RHOFX,
            RHOFY,
            rx_pre_copy,
            ry_pre_copy,
            ETAPHI,
            BETAPHI,
            PHI,
            gx,
            gy,
            pr0,
            pf0,
            DMP,
            dt,
            R6_man;
            coords=coords,
            hydrofracture=false,
        )
        @test isequal(rx_pre, rx_pre_copy)
        @test isequal(ry_pre, ry_pre_copy)
        @test isapprox(Matrix(L6_pre), Matrix(L6_man); rtol=1.0e-14, atol=1.0e-14)
        @test isapprox(R6_pre, R6_man; rtol=1.0e-14, atol=1.0e-14)

        # 4-var parity and precomputed-mode equivalence
        R4_ref = zeros(4 * Ny1 * Nx1)
        rx4_ref = zeros(Ny1, Nx1)
        ry4_ref = zeros(Ny1, Nx1)
        L4_ref = Erebus.assemble_hydromechanical_4var_lse!(
            ETA,
            ETAP,
            GGG,
            GGGP,
            SXY0,
            SXX0,
            RHOX,
            RHOY,
            RHOFX,
            RHOFY,
            RX,
            RY,
            ETAPHI,
            BETAPHI,
            PHI,
            gx,
            gy,
            pr0,
            pf0,
            DMP,
            dt,
            R4_ref;
            coords=coords,
            hydrofracture=true,
            pr=pr,
            pf=pf,
            TEN=TEN,
            KX=KX,
            KY=KY,
            PHIX=PHIX,
            PHIY=PHIY,
            kphim0=k_perm,
            phim0_val=0.2,
            ramp_width=0.05,
            theta_frac=1.0,
            rx_eff_out=rx4_ref,
            ry_eff_out=ry4_ref,
        )
        @test isapprox(rx_raw, rx4_ref; rtol=1.0e-14)
        @test isapprox(ry_raw, ry4_ref; rtol=1.0e-14)

        R4_pre = zeros(4 * Ny1 * Nx1)
        L4_pre = Erebus.assemble_hydromechanical_4var_lse!(
            ETA,
            ETAP,
            GGG,
            GGGP,
            SXY0,
            SXX0,
            RHOX,
            RHOY,
            RHOFX,
            RHOFY,
            RX,
            RY,
            ETAPHI,
            BETAPHI,
            PHI,
            gx,
            gy,
            pr0,
            pf0,
            DMP,
            dt,
            R4_pre;
            coords=coords,
            hydrofracture=true,
            pr=pr,
            pf=pf,
            TEN=TEN,
            KX=KX,
            KY=KY,
            PHIX=PHIX,
            PHIY=PHIY,
            kphim0=k_perm,
            phim0_val=0.2,
            ramp_width=0.05,
            theta_frac=1.0,
            rx_eff_out=rx_pre,
            ry_eff_out=ry_pre,
            use_precomputed_r_eff=true,
        )
        R4_man = zeros(4 * Ny1 * Nx1)
        L4_man = Erebus.assemble_hydromechanical_4var_lse!(
            ETA,
            ETAP,
            GGG,
            GGGP,
            SXY0,
            SXX0,
            RHOX,
            RHOY,
            RHOFX,
            RHOFY,
            rx_pre_copy,
            ry_pre_copy,
            ETAPHI,
            BETAPHI,
            PHI,
            gx,
            gy,
            pr0,
            pf0,
            DMP,
            dt,
            R4_man;
            coords=coords,
            hydrofracture=false,
        )
        @test isequal(rx_pre, rx_pre_copy)
        @test isapprox(Matrix(L4_pre), Matrix(L4_man); rtol=1.0e-14, atol=1.0e-14)
        @test isapprox(R4_pre, R4_man; rtol=1.0e-14, atol=1.0e-14)

        # Missing rx_eff_out / ry_eff_out throws ArgumentError under use_precomputed_r_eff=true.
        @test_throws ArgumentError Erebus.assemble_hydromechanical_lse!(
            ETA,
            ETAP,
            GGG,
            GGGP,
            SXY0,
            SXX0,
            RHOX,
            RHOY,
            RHOFX,
            RHOFY,
            RX,
            RY,
            ETAPHI,
            BETAPHI,
            PHI,
            gx,
            gy,
            pr0,
            pf0,
            DMP,
            dt,
            R6_pre;
            coords=coords,
            hydrofracture=true,
            use_precomputed_r_eff=true,
        )
        @test_throws ArgumentError Erebus.assemble_hydromechanical_4var_lse!(
            ETA,
            ETAP,
            GGG,
            GGGP,
            SXY0,
            SXX0,
            RHOX,
            RHOY,
            RHOFX,
            RHOFY,
            RX,
            RY,
            ETAPHI,
            BETAPHI,
            PHI,
            gx,
            gy,
            pr0,
            pf0,
            DMP,
            dt,
            R4_pre;
            coords=coords,
            hydrofracture=true,
            use_precomputed_r_eff=true,
        )

        # 4-var workspace fallback supplies rx_eff / ry_eff without throwing.
        ws4 = HydromechanicalLSEWorkspace(coords; dof_per_node=4)
        ws4.rx_eff .= rx_pre_copy
        ws4.ry_eff .= ry_pre_copy
        R4_ws = zeros(4 * Ny1 * Nx1)
        L4_ws = Erebus.assemble_hydromechanical_4var_lse!(
            ETA,
            ETAP,
            GGG,
            GGGP,
            SXY0,
            SXX0,
            RHOX,
            RHOY,
            RHOFX,
            RHOFY,
            RX,
            RY,
            ETAPHI,
            BETAPHI,
            PHI,
            gx,
            gy,
            pr0,
            pf0,
            DMP,
            dt,
            R4_ws;
            coords=coords,
            hydrofracture=true,
            workspace=ws4,
            use_precomputed_r_eff=true,
        )
        @test isapprox(Matrix(L4_ws), Matrix(L4_man); rtol=1.0e-14, atol=1.0e-14)
        @test isequal(ws4.rx_eff, rx_pre_copy)
    end

    @testset "Coupled Hydrofracture-Plasticity Adaptive Loop (6-var, 4-var, dt-cut, Venting)" begin
        function run_coupled_hf_case(;
            darcy_elim::Bool=false,
            dt::Float64=2.0e4,
            max_iter::Int=200,
            venting::Bool=false,
            cold_lid::Bool=false,
            ramp_width::Float64=0.0,
            hf_tol::Union{Float64,Nothing}=nothing,
        )
            cfg = override_config(
                load_config(
                    joinpath(@__DIR__, "..", "configs", "hydrothermal_benchmark.toml")
                ),
                Dict{String,Any}(
                    "grid.Nx" => 9,
                    "grid.Ny" => 9,
                    "solver.darcy_elimination" => darcy_elim,
                    "solver.max_plastic_iterations" => max_iter,
                    "solver.anderson_depth" => 5,
                    "poroelasticity.hydrofracture" => true,
                    "poroelasticity.ramp_width" => ramp_width,
                    "poroelasticity.theta_frac" => 1.0,
                    "venting.active" => venting,
                ),
            )
            state, coords, ws, _, _ = init_simulation(cfg)
            Erebus.prepare_step_ambient!(state, coords, cfg, ws)
            xc, yc = state.accumulators.xcenter, state.accumulators.ycenter
            rp = state.accumulators.rplanet
            for m in 1:length(state.markers)
                if state.markers.core.tm[m] != 3
                    if cold_lid
                        r = hypot(
                            state.markers.core.xm[m] - xc, state.markers.core.ym[m] - yc
                        )
                        state.markers.core.tkm[m] = r < 0.7 * rp ? 350.0 : 180.0
                    else
                        state.markers.core.tkm[m] = 350.0
                    end
                end
            end
            Erebus.radiogenic_heating!(state, coords, cfg)
            Erebus.snapshot_radiogenic_step_start!(ws, state, cfg)
            Erebus.interpolate_markers_to_grid!(
                state,
                coords,
                cfg;
                p2m_workspace=ws.p2m,
                thread_buffers=ws.thread_buffers,
                interp_arrays=ws.interp_arrays,
            )
            Erebus.solve_gravity!(state, coords, cfg; F_grav=ws.F_grav, RP=ws.RP, SP=ws.SP)
            Erebus.apply_surface_radiation!(state, coords, cfg)
            Erebus.snapshot_step_start_inventories!(ws, state, cfg)
            Erebus.solve_stokes_darcy!(
                state, coords, cfg, ws; titer=1, dt_step_initial=state.dt
            )
            Erebus.update_step_start_pressures!(state)
            state.timestep = 2
            state.dt = dt
            g = state.grids
            fill!(g.TEN, 5.0e4)
            fill!(g.COH, 2.0e5)
            g.pf0[5, 5] = g.pr0[5, 5] + 5.0e4 + 2.0e5
            g.pf .= g.pf0
            g.pr .= g.pr0
            res = Erebus.solve_stokes_darcy!(
                state,
                coords,
                cfg,
                ws;
                titer=1,
                dt_step_initial=state.dt,
                hf_tol=hf_tol === nothing ? 0.05 : hf_tol,
            )
            Erebus._evaluate_raw_hf_resistances!(ws, g, cfg)
            dlnR = Erebus.hydrofracture_resistance_residual(
                ws.hydromech.rx_raw,
                ws.hydromech.ry_raw,
                ws.hydromech.rx_eff,
                ws.hydromech.ry_eff,
                g.RX,
                g.RY,
            )
            return res, state, ws, cfg, dlnR
        end

        # Direct dispatch checks for _use_coupled_hf_solver across all 4 gate conditions.
        cfg_base = load_config(
            joinpath(@__DIR__, "..", "configs", "hydrothermal_benchmark.toml")
        )
        @test Erebus._use_coupled_hf_solver(
            override_config(
                cfg_base,
                Dict{String,Any}(
                    "poroelasticity.hydrofracture" => true,
                    "poroelasticity.theta_frac" => 1.0,
                    "solver.anderson_depth" => 5,
                ),
            ),
            true,
        )
        @test !Erebus._use_coupled_hf_solver(
            override_config(
                cfg_base, Dict{String,Any}("poroelasticity.hydrofracture" => false)
            ),
            true,
        )
        @test !Erebus._use_coupled_hf_solver(
            override_config(
                cfg_base, Dict{String,Any}("poroelasticity.hydrofracture" => true)
            ),
            false,
        )
        @test !Erebus._use_coupled_hf_solver(
            override_config(cfg_base, Dict{String,Any}("solver.anderson_depth" => 0)), true
        )
        @test !Erebus._use_coupled_hf_solver(
            override_config(cfg_base, Dict{String,Any}("poroelasticity.theta_frac" => 0.5)),
            true,
        )

        # 6-var and 4-var both run adaptive coupled log-relaxation and match within yield tolerance.
        r6, s6, ws6, _, dlnR6 = run_coupled_hf_case(; darcy_elim=false)
        r4, s4, ws4, _, dlnR4 = run_coupled_hf_case(; darcy_elim=true)
        @test r6.plastic_converged
        @test r4.plastic_converged
        @test dlnR6 < 0.05
        @test dlnR4 < 0.05
        @test any(ws6.hydromech.rx_eff .< s6.grids.RX)
        @test any(ws4.hydromech.rx_eff .< s4.grids.RX)
        @test ws6.hf_relax.has_prev && ws4.hf_relax.has_prev
        @test ws6.anderson.ncol == 0 && ws4.anderson.ncol == 0
        @test ws6.hydromech.hf_warm_ready && ws6.hydromech.hf_warm_timestep == 2
        @test ws4.hydromech.hf_warm_ready && ws4.hydromech.hf_warm_timestep == 2
        n_eta_hf = length(s6.grids.ETA)
        @test all(
            b -> isapprox(b, 0.5; atol=1.0e-15, rtol=0.0),
            ws6.hf_relax.beta_init[1:n_eta_hf],
        )
        @test all(
            b -> isapprox(b, 0.3; atol=1.0e-15, rtol=0.0),
            ws6.hf_relax.beta_init[(n_eta_hf + 1):end],
        )
        @test all(
            b -> isapprox(b, 1.0; atol=1.0e-15, rtol=0.0), ws6.hf_relax.beta_max[1:n_eta_hf]
        )
        @test all(
            b -> isapprox(b, 0.6; atol=1.0e-15, rtol=0.0),
            ws6.hf_relax.beta_max[(n_eta_hf + 1):end],
        )
        @test all(c -> isapprox(c, 1.5; atol=1.0e-15, rtol=0.0), ws6.hf_relax.cap)
        @test isapprox(ws4.hf_relax.beta_init[end], 0.3; atol=1.0e-15, rtol=0.0)
        @test isapprox(s6.grids.pr, s4.grids.pr; rtol=1.0e-4, atol=20.0)
        @test isapprox(s6.grids.pf, s4.grids.pf; rtol=1.0e-4, atol=20.0)
        @test isapprox(s6.grids.vx, s4.grids.vx; rtol=2.0e-3, atol=1.0e-10)
        @test isapprox(s6.grids.vy, s4.grids.vy; rtol=2.0e-3, atol=1.0e-10)

        # At hydrothermal dt, 6-var and 4-var match to solver precision with identical pass counts.
        r6_h, s6_h, ws6_h, cfg_h, dlnR6_h = run_coupled_hf_case(;
            darcy_elim=false, dt=1.0e11
        )
        r4_h, s4_h, ws4_h, _, dlnR4_h = run_coupled_hf_case(; darcy_elim=true, dt=1.0e11)
        @test r6_h.plastic_converged && r4_h.plastic_converged
        @test r6_h.n_plastic_passes == r4_h.n_plastic_passes
        @test dlnR6_h < 0.05 && dlnR4_h < 0.05
        @test isapprox(s6_h.grids.pr, s4_h.grids.pr; rtol=1.0e-9, atol=1.0e-4)
        @test isapprox(s6_h.grids.pf, s4_h.grids.pf; rtol=1.0e-9, atol=1.0e-4)
        @test isapprox(s6_h.grids.vx, s4_h.grids.vx; rtol=1.0e-8, atol=1.0e-12)
        @test isapprox(s6_h.grids.vy, s4_h.grids.vy; rtol=1.0e-8, atol=1.0e-12)
        @test isapprox(
            ws6_h.hydromech.rx_eff, ws4_h.hydromech.rx_eff; rtol=1.0e-10, atol=0.0
        )
        @test isapprox(
            ws6_h.hydromech.ry_eff, ws4_h.hydromech.ry_eff; rtol=1.0e-10, atol=0.0
        )

        # Flux and pressure accuracy at hf_tol = 0.05 versus a tight hf_tol = 1e-5 fixed point
        # on the strongly fracturing dt = 2e4 s case, plus stationarity under one Picard pass.
        r_tig, s_tig, ws_tig, cfg_tig, dlnR_tig = run_coupled_hf_case(;
            darcy_elim=false, dt=2.0e4, hf_tol=1.0e-5
        )
        @test r_tig.plastic_converged
        @test 1.0e-5 < dlnR6 < 0.05
        @test dlnR_tig < 1.0e-5
        @test r_tig.n_plastic_passes > r6.n_plastic_passes
        @test isapprox(s6.grids.pr, s_tig.grids.pr; rtol=1.0e-3, atol=10.0)
        @test isapprox(s6.grids.pf, s_tig.grids.pf; rtol=1.0e-3, atol=10.0)
        @test isapprox(s6.grids.qxD, s_tig.grids.qxD; rtol=2.0e-2, atol=1.0e-12)
        @test isapprox(s6.grids.qyD, s_tig.grids.qyD; rtol=2.0e-2, atol=1.0e-12)
        @test isapprox(s6.grids.vx, s_tig.grids.vx; rtol=5.0e-3, atol=1.0e-12)

        pr_fp = copy(s_tig.grids.pr)
        pf_fp = copy(s_tig.grids.pf)
        qx_fp = copy(s_tig.grids.qxD)
        c_tig = GridCoordinates(
            cfg_tig.grid.Nx,
            cfg_tig.grid.Ny;
            xsize=cfg_tig.grid.xsize,
            ysize=cfg_tig.grid.ysize,
        )
        Erebus.assemble_and_solve_hydromechanical!(
            s_tig,
            c_tig,
            cfg_tig,
            ws_tig;
            titer=1,
            iplast=1,
            cur_betasolid=cfg_tig.poroelasticity.betasolid,
            cur_betafluid=cfg_tig.poroelasticity.betafluid,
            use_precomputed_r_eff=false,
        )
        Erebus.postprocess_hydromechanical_solution!(
            s_tig,
            c_tig,
            cfg_tig,
            ws_tig;
            titer=1,
            iplast=1,
            dt_step_initial=s_tig.dt,
            cur_betasolid=cfg_tig.poroelasticity.betasolid,
            cur_betafluid=cfg_tig.poroelasticity.betafluid,
            use_precomputed_r_eff=false,
        )
        @test isapprox(s_tig.grids.pr, pr_fp; rtol=1.0e-5, atol=1.0)
        @test isapprox(s_tig.grids.pf, pf_fp; rtol=1.0e-5, atol=1.0)
        @test isapprox(s_tig.grids.qxD, qx_fp; rtol=1.0e-4, atol=1.0e-12)
        @test_throws DomainError run_coupled_hf_case(; dt=1.0e11, hf_tol=0.0)
        @test_throws DomainError run_coupled_hf_case(; dt=1.0e11, hf_tol=NaN)

        # Mid-pass dt reduction resets adaptive relaxation cleanly and converges without dt collapse.
        r_dt, s_dt, _, _, dlnR_dt = run_coupled_hf_case(; dt=1.0e13, ramp_width=0.05)
        @test r_dt.plastic_converged
        @test 1.0e3 <= s_dt.dt < 1.0e13
        @test dlnR_dt < 0.05

        # Non-converged exit matches exact max(YERRNOD[n], yerrmax * dlnR / 0.05) and clears warm-start.
        r_nc, _, ws_nc, cfg_nc, dlnR_nc = run_coupled_hf_case(; max_iter=2)
        @test !r_nc.plastic_converged
        @test r_nc.n_plastic_passes == 2
        @test !ws_nc.hydromech.hf_warm_ready && ws_nc.hydromech.hf_warm_timestep == -1
        @test isapprox(
            r_nc.last_plastic_residual,
            max(ws_nc.YERRNOD[2], cfg_nc.solver.yerrmax * (dlnR_nc / 0.05));
            rtol=1.0e-12,
            atol=1.0e-9,
        )

        # Cold-lid venting with coupled hydrofracture converges cleanly and refreshes S_vent_grid.
        r_v, s_v, _, cfg_v, dlnR_v = run_coupled_hf_case(;
            venting=true, cold_lid=true, ramp_width=0.05
        )
        @test r_v.plastic_converged
        @test dlnR_v < 0.05
        @test all(isfinite, s_v.grids.S_vent_grid)
        S_vent_actual = copy(s_v.grids.S_vent_grid)
        coords_v = GridCoordinates(
            cfg_v.grid.Nx, cfg_v.grid.Ny; xsize=cfg_v.grid.xsize, ysize=cfg_v.grid.ysize
        )
        Erebus._refresh_venting_rate!(s_v, coords_v, cfg_v)
        @test isapprox(S_vent_actual, s_v.grids.S_vent_grid; rtol=1.0e-14, atol=0.0)
        @test 1.0e-13 < maximum(S_vent_actual) < 1.0e-6

        # Direct unit checks of _hf_relax_pass_update!: finalize under adjustment_ok, dt-cut reset, dlnR stall, non-finite stop.
        ws6.hf_relax = Erebus.AdaptiveRelaxationState(0)
        r_floor_u = Erebus._start_hf_relax!(ws6, s6, cfg_nc)
        @test length(ws6.hf_relax.x) ==
            length(s6.grids.ETA) + length(s6.grids.RX) + length(s6.grids.RY)
        @test isapprox(
            r_floor_u,
            cfg_nc.poroelasticity.rx_floor_prefactor / cfg_nc.poroelasticity.k_frac_max;
            rtol=1.0e-14,
            atol=0.0,
        )
        cf_u = Erebus._start_plastic_cycle!(
            s6.grids, cfg_nc, ws6; pore_water=true, use_hf=true
        )
        fill!(s6.grids.YNY, 0)
        s6.grids.ETA .= s6.grids.ETA0
        s6.grids.ETA5 .= 0.5 .* s6.grids.ETA0
        s6.grids.YNY5 .= 1
        ws6.YERRNOD[1] = 10.0
        # adjustment_ok=true with large dlnR still finalizes ETA5/YNY5 and records merit dominated by dlnR.
        @test !Erebus._hf_relax_pass_update!(
            ws6, cf_u, s6, cfg_nc, 1, true, 0.5, r_floor_u; hf_tol=0.05
        )
        @test any(==(1), s6.grids.YNY)
        @test isapprox(ws6.hf_relax.best, 10.0; rtol=1.0e-12)
        # Decreasing dlnR while YERRNOD stays flat resets nstall via the unified merit.
        ws6.hf_relax.nstall = 4
        ws6.YERRNOD[2] = 10.0
        @test !Erebus._hf_relax_pass_update!(
            ws6, cf_u, s6, cfg_nc, 2, false, 0.25, r_floor_u; hf_tol=0.05
        )
        @test ws6.hf_relax.nstall == 0
        @test isapprox(ws6.hf_relax.best, 5.0; rtol=1.0e-12)
        # dt-cut resets adaptive damping, trust radii, best merit, and stall counter without stopping.
        ws6.hf_relax.nstall = 3
        ws6.hf_relax.beta .= 0.05
        ws6.hf_relax.step_cap .= 0.02
        ws6.hf_relax.same_count .= 5
        s6.dt *= 0.5
        @test !Erebus._hf_relax_pass_update!(
            ws6, cf_u, s6, cfg_nc, 3, false, 0.5, r_floor_u; hf_tol=0.05
        )
        @test ws6.hf_relax.nstall == 0
        @test isinf(ws6.hf_relax.best)
        @test !ws6.hf_relax.pending
        @test isapprox(ws6.hf_relax.beta, ws6.hf_relax.beta_init; atol=1.0e-15, rtol=0.0)
        @test isapprox(ws6.hf_relax.step_cap, ws6.hf_relax.cap; atol=1.0e-15, rtol=0.0)
        @test all(==(0), ws6.hf_relax.same_count)
        # Non-finite dlnR (e.g. NaN in rx_raw) and non-finite ETA0 stop immediately as not converged.
        @test Erebus._hf_relax_pass_update!(
            ws6, cf_u, s6, cfg_nc, 4, false, Inf, r_floor_u; hf_tol=0.05
        )
        eta0_saved = s6.grids.ETA0[4, 4]
        s6.grids.ETA0[4, 4] = NaN
        @test Erebus._hf_relax_pass_update!(
            ws6, cf_u, s6, cfg_nc, 4, false, 0.2, r_floor_u; hf_tol=0.05
        )
        s6.grids.ETA0[4, 4] = eta0_saved
        # Tracking step_cap and beta in cycle_fields avoids false cycle stops during trust-radius recovery
        # while catching a true stationary limit cycle at plastic_cycle_window.
        Erebus.reset_adaptive_relax!(ws6.hf_relax)
        ws6.hf_relax.dt = s6.dt
        cf_rec = Erebus._start_plastic_cycle!(
            s6.grids, cfg_nc, ws6; pore_water=true, use_hf=true
        )
        idx_r = length(s6.grids.ETA) + (5 - 1) * size(s6.grids.RX, 1) + 5
        ws6.hf_relax.has_prev = true
        ws6.hf_relax.f_prev[idx_r] = -1.0
        ws6.hf_relax.same_count[idx_r] = 3
        ws6.hf_relax.step_cap[idx_r] = 1.0e-10
        ws6.hydromech.rx_eff .= s6.grids.RX
        ws6.hydromech.rx_raw .= s6.grids.RX
        ws6.hydromech.rx_raw[5, 5] = max(r_floor_u, s6.grids.RX[5, 5] * exp(-1.0))
        ws6.YERRNOD[1:25] .= 1.0
        rec_stopped = false
        for p in 1:18
            if Erebus._hf_relax_pass_update!(
                ws6, cf_rec, s6, cfg_nc, p, false, 1.0 - 1.0e-4 * p, r_floor_u; hf_tol=0.05
            )
                rec_stopped = true
                break
            end
        end
        @test !rec_stopped
        @test isapprox(ws6.hf_relax.step_cap[idx_r], 1.0e-10 * 1.5^18; rtol=1.0e-12)
        # Stationary state with saturated step_cap and beta triggers the cycle stop at plastic_cycle_window.
        Erebus.reset_adaptive_relax!(ws6.hf_relax)
        ws6.hf_relax.dt = s6.dt
        ws6.hydromech.rx_eff .= s6.grids.RX
        ws6.hydromech.rx_raw .= s6.grids.RX
        ws6.hydromech.ry_eff .= s6.grids.RY
        ws6.hydromech.ry_raw .= s6.grids.RY
        fill!(s6.grids.YNY, 0)
        s6.grids.ETA .= s6.grids.ETA0
        Erebus._hf_pack!(
            ws6.hf_relax.x, s6.grids, ws6.hydromech.rx_eff, ws6.hydromech.ry_eff, r_floor_u
        )
        cf_cyc = Erebus._start_plastic_cycle!(
            s6.grids, cfg_nc, ws6; pore_water=true, use_hf=true
        )
        ws6.YERRNOD[1:20] .= 1.0
        cyc_stopped = 0
        for p in 1:20
            if Erebus._hf_relax_pass_update!(
                ws6, cf_cyc, s6, cfg_nc, p, false, 0.5 - 1.0e-3 * p, r_floor_u; hf_tol=0.05
            )
                cyc_stopped = p
                break
            end
        end
        @test cyc_stopped == cfg_nc.solver.plastic_cycle_window + 1
        # Isolated check: frozen physical fields with only step_cap or beta evolving must not trigger cycle stop.
        for vary in (:step_cap, :beta)
            Erebus.reset_adaptive_relax!(ws6.hf_relax)
            cf_iso = Erebus._start_plastic_cycle!(
                s6.grids, cfg_nc, ws6; pore_water=true, use_hf=true
            )
            iso_stopped = false
            for p in 1:(cfg_nc.solver.plastic_cycle_window + 5)
                if vary === :step_cap
                    ws6.hf_relax.step_cap[1] = 1.0e-6 * 1.5^p
                else
                    ws6.hf_relax.beta[1] = 1.0e-3 * 1.25^p
                end
                if Erebus._plastic_cycle_stop!(ws6, cf_iso, s6, cfg_nc, p)
                    iso_stopped = true
                    break
                end
            end
            @test !iso_stopped
        end
        # dlnR-dominated stagnation triggers the stall stop at plastic_stall_passes.
        cfg_stall = override_config(
            cfg_nc,
            Dict{String,Any}(
                "solver.plastic_stall_passes" => 10,
                "solver.yerrmax" => 1.0e6,
                "solver.plastic_cycle_window" => 0,
            ),
        )
        cf_stall = Erebus._start_plastic_cycle!(
            s6.grids, cfg_stall, ws6; pore_water=true, use_hf=true
        )
        ws6.YERRNOD[1:12] .= 1.0
        Erebus.reset_adaptive_relax!(ws6.hf_relax)
        ws6.hf_relax.dt = s6.dt
        stopped_pass = 0
        for p in 1:12
            if Erebus._hf_relax_pass_update!(
                ws6, cf_stall, s6, cfg_stall, p, false, 0.4, r_floor_u; hf_tol=0.05
            )
                stopped_pass = p
                break
            end
        end
        @test stopped_pass == 11

        # Strong-fracture warm-start discrimination (dt = 2e4 s): titer = 2 warm-starts in 1 pass,
        # stale timestep runs cold (> 1 pass), closing fracture converges, and exceptions clear readiness.
        r_w1, s_w, ws_w, cfg_w, _ = run_coupled_hf_case(; darcy_elim=false, dt=2.0e4)
        @test r_w1.plastic_converged && ws_w.hydromech.hf_warm_ready
        @test r_w1.n_plastic_passes == r6.n_plastic_passes
        @test ws_w.hydromech.hf_warm_timestep == 2
        rx_after_t1 = copy(ws_w.hydromech.rx_eff)
        coords_w = GridCoordinates(
            cfg_w.grid.Nx, cfg_w.grid.Ny; xsize=cfg_w.grid.xsize, ysize=cfg_w.grid.ysize
        )
        # Re-clamping when g.RX shrinks below carried rx_eff.
        rx_55_orig = s_w.grids.RX[5, 5]
        s_w.grids.RX[5, 5] = min(rx_55_orig, 0.5 * ws_w.hydromech.rx_eff[5, 5])
        r_floor_w =
            cfg_w.poroelasticity.rx_floor_prefactor / cfg_w.poroelasticity.k_frac_max
        Erebus._start_hf_relax!(ws_w, s_w, cfg_w; warm_hf=true)
        @test ws_w.hydromech.rx_eff[5, 5] <=
            max(s_w.grids.RX[5, 5], r_floor_w) * (1.0 + 1.0e-12)
        s_w.grids.RX[5, 5] = rx_55_orig
        ws_w.hydromech.rx_eff .= rx_after_t1
        # Warm titer = 2 starts at the converged fixed point and exits in 1 pass.
        r_w2 = Erebus.solve_stokes_darcy!(
            s_w, coords_w, cfg_w, ws_w; titer=2, dt_step_initial=s_w.dt
        )
        @test r_w2.plastic_converged
        @test r_w2.n_plastic_passes == 1
        @test isapprox(ws_w.hydromech.rx_eff, rx_after_t1; rtol=1.0e-12, atol=0.0)
        @test ws_w.hydromech.hf_warm_ready && ws_w.hydromech.hf_warm_timestep == 2
        # Stale hf_warm_timestep forces a cold start (matching cold pass count > 10) even when hf_warm_ready is true.
        s_w.timestep = 3
        r_stale = Erebus.solve_stokes_darcy!(
            s_w, coords_w, cfg_w, ws_w; titer=2, dt_step_initial=s_w.dt
        )
        @test r_stale.plastic_converged
        @test 10 < r_stale.n_plastic_passes <= r_w1.n_plastic_passes + 10
        @test ws_w.hydromech.hf_warm_ready && ws_w.hydromech.hf_warm_timestep == 3
        # Warm-start fracture closure: removing overpressure at titer = 2 closes faces back to RX.
        s_w.grids.pf0[5, 5] = s_w.grids.pr0[5, 5]
        r_close = Erebus.solve_stokes_darcy!(
            s_w, coords_w, cfg_w, ws_w; titer=2, dt_step_initial=s_w.dt
        )
        @test r_close.plastic_converged
        Erebus._evaluate_raw_hf_resistances!(ws_w, s_w.grids, cfg_w)
        dlnR_close = Erebus.hydrofracture_resistance_residual(
            ws_w.hydromech.rx_raw,
            ws_w.hydromech.ry_raw,
            ws_w.hydromech.rx_eff,
            ws_w.hydromech.ry_eff,
            s_w.grids.RX,
            s_w.grids.RY,
        )
        @test dlnR_close < 0.05
        # Thrown solver exception clears warm-start readiness instead of leaving stale state armed.
        sxy0_saved = s_w.grids.SXY0[5, 5]
        s_w.grids.SXY0[5, 5] = NaN
        @test_throws Exception Erebus.solve_stokes_darcy!(
            s_w, coords_w, cfg_w, ws_w; titer=2, dt_step_initial=s_w.dt
        )
        @test !ws_w.hydromech.hf_warm_ready && ws_w.hydromech.hf_warm_timestep == -1
        s_w.grids.SXY0[5, 5] = sxy0_saved
        # Force an early-return skip on a quiescent step to confirm titer == 1 clears warm flag.
        cfg_skip = override_config(
            load_config(joinpath(@__DIR__, "..", "configs", "hydrothermal_benchmark.toml")),
            Dict{String,Any}(
                "grid.Nx" => 9, "grid.Ny" => 9, "poroelasticity.hydrofracture" => true
            ),
        )
        s_sk, c_sk, ws_sk, _, _ = init_simulation(cfg_skip)
        Erebus.prepare_step_ambient!(s_sk, c_sk, cfg_skip, ws_sk)
        Erebus.interpolate_markers_to_grid!(
            s_sk, c_sk, cfg_skip; p2m_workspace=ws_sk.p2m, interp_arrays=ws_sk.interp_arrays
        )
        Erebus.solve_gravity!(
            s_sk, c_sk, cfg_skip; F_grav=ws_sk.F_grav, RP=ws_sk.RP, SP=ws_sk.SP
        )
        Erebus.solve_stokes_darcy!(
            s_sk, c_sk, cfg_skip, ws_sk; titer=1, dt_step_initial=s_sk.dt
        )
        ws_sk.hydromech.hf_warm_ready = true
        ws_sk.hydromech.hf_warm_timestep = s_sk.timestep
        r_sk = Erebus.solve_stokes_darcy!(
            s_sk,
            c_sk,
            cfg_skip,
            ws_sk;
            titer=1,
            dt_step_initial=s_sk.dt,
            skip_lse_solve=true,
        )
        @test r_sk.did_skip_lse
        @test !ws_sk.hydromech.hf_warm_ready && ws_sk.hydromech.hf_warm_timestep == -1
    end

    @testset "Coupled HF Checkpoint Restart Equivalence and Thread Determinism" begin
        mktempdir() do tmpdir
            dir_cont = joinpath(tmpdir, "cont")
            dir_res = joinpath(tmpdir, "res")
            cfg_2 = override_config(
                load_config(
                    joinpath(@__DIR__, "..", "configs", "hydrothermal_benchmark.toml")
                ),
                Dict{String,Any}(
                    "grid.Nx" => 9,
                    "grid.Ny" => 9,
                    "time.n_steps" => 2,
                    "output.savematstep" => 1,
                    "output.output_dir" => dir_cont,
                    "poroelasticity.hydrofracture" => true,
                    "poroelasticity.theta_frac" => 1.0,
                    "solver.anderson_depth" => 5,
                    "materials.tenssolidm" => [5.0e4, 5.0e4, 5.0e4],
                ),
            )
            s_cont = run_simulation(cfg_2; output_path=dir_cont)
            ckpt1 = joinpath(dir_cont, "output_00001.jld2")
            @test isfile(ckpt1)
            cfg_r = override_config(
                cfg_2,
                Dict{String,Any}(
                    "output.output_dir" => dir_res, "output.restart_from" => ckpt1
                ),
            )
            s_res = run_simulation(cfg_r; output_path=dir_res, restart_from=ckpt1)
            @test isequal(s_cont.grids.pr, s_res.grids.pr)
            @test isequal(s_cont.grids.pf, s_res.grids.pf)
            @test isequal(s_cont.grids.vx, s_res.grids.vx)
            @test isequal(s_cont.grids.vy, s_res.grids.vy)
            @test isequal(s_cont.grids.ETA, s_res.grids.ETA)
            @test isequal(s_cont.grids.tk2, s_res.grids.tk2)

            # Bitwise determinism across -t 1 and -t 4 subprocesses on the coupled HF path.
            script = joinpath(tmpdir, "hf_thread_det.jl")
            out_t1 = joinpath(tmpdir, "t1.jld2")
            out_t4 = joinpath(tmpdir, "t4.jld2")
            proj_dir = normpath(joinpath(@__DIR__, ".."))
            cfg_path = joinpath(proj_dir, "configs", "hydrothermal_benchmark.toml")
            write(
                script,
                """
                using Erebus, JLD2
                out_file = ARGS[1]
                cfg = override_config(
                    load_config($(repr(cfg_path))),
                    Dict{String,Any}(
                        "grid.Nx" => 9,
                        "grid.Ny" => 9,
                        "solver.max_plastic_iterations" => 200,
                        "solver.anderson_depth" => 5,
                        "poroelasticity.hydrofracture" => true,
                        "poroelasticity.theta_frac" => 1.0,
                    ),
                )
                state, coords, ws, _, _ = init_simulation(cfg)
                Erebus.prepare_step_ambient!(state, coords, cfg, ws)
                for m in 1:length(state.markers)
                    state.markers.core.tm[m] != 3 && (state.markers.core.tkm[m] = 350.0)
                end
                Erebus.radiogenic_heating!(state, coords, cfg)
                Erebus.snapshot_radiogenic_step_start!(ws, state, cfg)
                Erebus.interpolate_markers_to_grid!(
                    state, coords, cfg;
                    p2m_workspace=ws.p2m,
                    thread_buffers=ws.thread_buffers,
                    interp_arrays=ws.interp_arrays,
                )
                Erebus.solve_gravity!(state, coords, cfg; F_grav=ws.F_grav, RP=ws.RP, SP=ws.SP)
                Erebus.apply_surface_radiation!(state, coords, cfg)
                Erebus.snapshot_step_start_inventories!(ws, state, cfg)
                Erebus.solve_stokes_darcy!(state, coords, cfg, ws; titer=1, dt_step_initial=state.dt)
                Erebus.update_step_start_pressures!(state)
                state.timestep = 2
                state.dt = 2.0e4
                g = state.grids
                fill!(g.TEN, 5.0e4)
                fill!(g.COH, 2.0e5)
                g.pf0[5, 5] = g.pr0[5, 5] + 5.0e4 + 2.0e5
                g.pf .= g.pf0
                g.pr .= g.pr0
                res = Erebus.solve_stokes_darcy!(state, coords, cfg, ws; titer=1, dt_step_initial=state.dt)
                res2 = Erebus.solve_stokes_darcy!(state, coords, cfg, ws; titer=2, dt_step_initial=state.dt)
                jldsave(
                    out_file;
                    conv=res.plastic_converged && res2.plastic_converged,
                    p1=res.n_plastic_passes,
                    p2=res2.n_plastic_passes,
                    x=copy(ws.hf_relax.x),
                    rx=copy(ws.hydromech.rx_eff),
                    ry=copy(ws.hydromech.ry_eff),
                    pr=copy(g.pr),
                    pf=copy(g.pf),
                )
                """,
            )
            julia_exe = Base.julia_cmd()[1]
            run(`$julia_exe --project=$proj_dir -t 1 $script $out_t1`)
            run(`$julia_exe --project=$proj_dir -t 4 $script $out_t4`)
            d1 = JLD2.load(out_t1)
            d4 = JLD2.load(out_t4)
            @test d1["conv"] && d4["conv"]
            @test d1["p1"] == d4["p1"] && d1["p2"] == d4["p2"]
            @test isequal(d1["x"], d4["x"])
            @test isequal(d1["rx"], d4["rx"])
            @test isequal(d1["ry"], d4["ry"])
            @test isequal(d1["pr"], d4["pr"])
            @test isequal(d1["pf"], d4["pf"])
        end
    end
end
