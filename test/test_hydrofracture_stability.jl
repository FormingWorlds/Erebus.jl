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
        ws6_rescue_orig = ws6.hf_relax.rescue
        r4, s4, ws4, _, dlnR4 = run_coupled_hf_case(; darcy_elim=true)
        @test !ws6_rescue_orig && !ws4.hf_relax.rescue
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
        ws6.YERRNOD[3] = 10.0
        s6.dt *= 0.5
        @test !Erebus._hf_relax_pass_update!(
            ws6, cf_u, s6, cfg_nc, 3, false, 0.5, r_floor_u; hf_tol=0.05
        )
        @test ws6.hf_relax.nstall == 0
        @test isapprox(ws6.hf_relax.best, 10.0; rtol=1.0e-12)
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

        # Unrescued default fixtures keep rescue inactive; verify _start_hf_relax! defaults and overrides.
        @test !ws6_rescue_orig && !ws4.hf_relax.rescue
        @test !ws6_h.hf_relax.rescue && !ws4_h.hf_relax.rescue
        @test !ws_tig.hf_relax.rescue
        @test r6.n_plastic_passes == 49
        @test r6_h.n_plastic_passes == 25
        @test r_tig.n_plastic_passes == 71
        @test ws6_h.hf_relax.rescue_after == 100
        @test isapprox(ws6_h.hf_relax.lambda_max, 1.0e6; atol=1.0e-12, rtol=0.0)
        n_eta_h = length(s6_h.grids.ETA)
        @test all(
            x -> isapprox(x, 1.0; atol=1.0e-15, rtol=0.0),
            ws6_h.hf_relax.flip_decay[1:n_eta_h],
        )
        @test all(
            x -> isapprox(x, 0.8; atol=1.0e-15, rtol=0.0),
            ws6_h.hf_relax.flip_decay[(n_eta_h + 1):end],
        )
        @test all(
            x -> isapprox(x, 1.0e-3; atol=1.0e-15, rtol=0.0),
            ws6_h.hf_relax.decay_floor[1:n_eta_h],
        )
        @test all(
            x -> isapprox(x, 0.002; atol=1.0e-15, rtol=0.0),
            ws6_h.hf_relax.decay_floor[(n_eta_h + 1):end],
        )
        # Non-default rescue overrides propagate across cold, warm, and resized initializations, and invalid values throw.
        ws_w.hf_relax = Erebus.AdaptiveRelaxationState(0)
        Erebus._start_hf_relax!(
            ws_w,
            s_w,
            cfg_w;
            warm_hf=true,
            rescue_after=17,
            lambda_max=2.5e5,
            flip_decay_r=0.75,
            decay_floor_r=0.005,
        )
        n_eta_w = length(s_w.grids.ETA)
        @test ws_w.hf_relax.rescue_after == 17
        @test isapprox(ws_w.hf_relax.lambda_max, 2.5e5; atol=1.0e-12, rtol=0.0)
        @test all(
            x -> isapprox(x, 1.0; atol=1.0e-15, rtol=0.0),
            ws_w.hf_relax.flip_decay[1:n_eta_w],
        )
        @test all(
            x -> isapprox(x, 0.75; atol=1.0e-15, rtol=0.0),
            ws_w.hf_relax.flip_decay[(n_eta_w + 1):end],
        )
        @test all(
            x -> isapprox(x, 0.005; atol=1.0e-15, rtol=0.0),
            ws_w.hf_relax.decay_floor[(n_eta_w + 1):end],
        )
        @test_throws DomainError Erebus._start_hf_relax!(ws_w, s_w, cfg_w; rescue_after=0)
        @test_throws DomainError Erebus._start_hf_relax!(ws_w, s_w, cfg_w; flip_decay_r=0.0)
        @test_throws DomainError Erebus._start_hf_relax!(ws_w, s_w, cfg_w; lambda_max=0.0)
        @test_throws DomainError Erebus._start_hf_relax!(ws_w, s_w, cfg_w; lambda_max=NaN)
        @test_throws DomainError Erebus._start_hf_relax!(
            ws_w, s_w, cfg_w; decay_floor_r=0.0
        )
        @test_throws DomainError Erebus._start_hf_relax!(
            ws_w, s_w, cfg_w; decay_floor_r=1.5
        )
        Erebus._start_hf_relax!(ws_w, s_w, cfg_w; warm_hf=true)
        @test ws_w.hf_relax.rescue_after == 100
        @test isapprox(ws_w.hf_relax.lambda_max, 1.0e6; atol=1.0e-12, rtol=0.0)
        @test all(
            x -> isapprox(x, 0.8; atol=1.0e-15, rtol=0.0),
            ws_w.hf_relax.flip_decay[(n_eta_w + 1):end],
        )
        @test all(
            x -> isapprox(x, 0.002; atol=1.0e-15, rtol=0.0),
            ws_w.hf_relax.decay_floor[(n_eta_w + 1):end],
        )

        # Integrated _plastic_cycle_fields rescue_sig: cap-only decay, beta-only decay, viscosity, and saturation.
        Erebus._start_hf_relax!(ws6, s6, cfg_nc)
        ws6.hf_relax.dt = s6.dt
        ws6.hydromech.rx_eff .= s6.grids.RX
        ws6.hydromech.rx_raw .= s6.grids.RX
        ws6.hydromech.ry_eff .= s6.grids.RY
        ws6.hydromech.ry_raw .= s6.grids.RY
        fill!(s6.grids.YNY, 0)
        s6.grids.ETA .= s6.grids.ETA0
        ws6.YERRNOD[1:30] .= 1.0
        cf_sig = Erebus._start_plastic_cycle!(
            s6.grids, cfg_nc, ws6; pore_water=true, use_hf=true
        )
        @test any(f -> f === ws6.hf_relax.rescue_sig, cf_sig[1])
        ws6.hf_relax.rescue = true
        ws6.hf_relax.has_prev = true
        idx_r_sig = n_eta_hf + (5 - 1) * size(s6.grids.RX, 1) + 5
        # At flip 26 beta ceiling is 0.002 while step_cap ceiling still decays through flip 30 (saturated at >= 30).
        ws6.hf_relax.flips[idx_r_sig] = 25
        sig_deltas = Float64[]
        for p in 1:7
            s_before = ws6.hf_relax.rescue_sig[1]
            ws6.hf_relax.f_prev[idx_r_sig] = isodd(p) ? 1.0 : -1.0
            ws6.hf_relax.g .= ws6.hf_relax.x
            ws6.hf_relax.g[idx_r_sig] = ws6.hf_relax.x[idx_r_sig] + (isodd(p) ? -1.0 : 1.0)
            Erebus.adaptive_relax_step!(ws6.hf_relax.xn, ws6.hf_relax, ws6.hf_relax.g)
            Erebus.adaptive_relax_commit!(ws6.hf_relax)
            push!(sig_deltas, ws6.hf_relax.rescue_sig[1] - s_before)
        end
        @test isapprox(
            sig_deltas, [1.0, 1.0, 1.0, 1.0, 1.0, 0.0, 0.0]; atol=1.0e-15, rtol=0.0
        )
        # Beta-only ceiling decrease (cap ceiling already fixed at decay_floor = 1e-3) also increments rescue_sig.
        Erebus._start_hf_relax!(ws6, s6, cfg_nc; cap=1.0e-3, decay_floor_r=1.0e-3)
        ws6.hf_relax.rescue = true
        ws6.hf_relax.has_prev = true
        ws6.hf_relax.f_prev[idx_r_sig] = 1.0
        ws6.hf_relax.g .= ws6.hf_relax.x
        ws6.hf_relax.g[idx_r_sig] = ws6.hf_relax.x[idx_r_sig] - 1.0
        Erebus.adaptive_relax_step!(ws6.hf_relax.xn, ws6.hf_relax, ws6.hf_relax.g)
        Erebus.adaptive_relax_commit!(ws6.hf_relax)
        @test isapprox(ws6.hf_relax.rescue_sig[1], 1.0; atol=1.0e-15, rtol=0.0)
        # Active resistance ceiling decay prevents premature cycle stop over plastic_cycle_window + 5 passes.
        Erebus._start_hf_relax!(ws6, s6, cfg_nc)
        ws6.hf_relax.rescue = true
        ws6.hf_relax.has_prev = true
        cf_sig2 = Erebus._start_plastic_cycle!(
            s6.grids, cfg_nc, ws6; pore_water=true, use_hf=true
        )
        sig_stopped = false
        for p in 1:(cfg_nc.solver.plastic_cycle_window + 5)
            ws6.hf_relax.f_prev[idx_r_sig] = isodd(p) ? 1.0 : -1.0
            ws6.hf_relax.g .= ws6.hf_relax.x
            ws6.hf_relax.g[idx_r_sig] = ws6.hf_relax.x[idx_r_sig] + (isodd(p) ? -1.0 : 1.0)
            Erebus.adaptive_relax_step!(ws6.hf_relax.xn, ws6.hf_relax, ws6.hf_relax.g)
            Erebus.adaptive_relax_commit!(ws6.hf_relax)
            ws6.hf_relax.beta .= ws6.hf_relax.beta_init
            ws6.hf_relax.step_cap .= ws6.hf_relax.cap
            if Erebus._plastic_cycle_stop!(ws6, cf_sig2, s6, cfg_nc, p)
                sig_stopped = true
                break
            end
        end
        @test !sig_stopped
        @test isapprox(
            ws6.hf_relax.rescue_sig[1],
            Float64(cfg_nc.solver.plastic_cycle_window + 5);
            atol=1.0e-15,
            rtol=0.0,
        )
        # Viscosity-only flips (flip_decay == 1.0) keep rescue_sig constant and stop at window + 1.
        Erebus._start_hf_relax!(ws6, s6, cfg_nc)
        ws6.hf_relax.rescue = true
        ws6.hf_relax.has_prev = true
        cf_visc = Erebus._start_plastic_cycle!(
            s6.grids, cfg_nc, ws6; pore_water=true, use_hf=true
        )
        visc_stop = 0
        for p in 1:(cfg_nc.solver.plastic_cycle_window + 5)
            ws6.hf_relax.f_prev[1] = isodd(p) ? 1.0 : -1.0
            ws6.hf_relax.g .= ws6.hf_relax.x
            ws6.hf_relax.g[1] = ws6.hf_relax.x[1] + (isodd(p) ? -1.0 : 1.0)
            Erebus.adaptive_relax_step!(ws6.hf_relax.xn, ws6.hf_relax, ws6.hf_relax.g)
            Erebus.adaptive_relax_commit!(ws6.hf_relax)
            ws6.hf_relax.beta .= ws6.hf_relax.beta_init
            ws6.hf_relax.step_cap .= ws6.hf_relax.cap
            if Erebus._plastic_cycle_stop!(ws6, cf_visc, s6, cfg_nc, p)
                visc_stop = p
                break
            end
        end
        @test visc_stop == cfg_nc.solver.plastic_cycle_window + 1
        @test ws6.hf_relax.flips[1] == visc_stop
        @test isapprox(ws6.hf_relax.rescue_sig[1], 0.0; atol=1.0e-15, rtol=0.0)
        # Resistance flips after both ceilings hit decay_floor (flips >= 30) keep rescue_sig constant.
        Erebus._start_hf_relax!(ws6, s6, cfg_nc)
        ws6.hf_relax.rescue = true
        ws6.hf_relax.has_prev = true
        ws6.hf_relax.flips[idx_r_sig] = 30
        cf_sat = Erebus._start_plastic_cycle!(
            s6.grids, cfg_nc, ws6; pore_water=true, use_hf=true
        )
        sat_stop = 0
        for p in 1:(cfg_nc.solver.plastic_cycle_window + 5)
            ws6.hf_relax.f_prev[idx_r_sig] = isodd(p) ? 1.0 : -1.0
            ws6.hf_relax.g .= ws6.hf_relax.x
            ws6.hf_relax.g[idx_r_sig] = ws6.hf_relax.x[idx_r_sig] + (isodd(p) ? -1.0 : 1.0)
            Erebus.adaptive_relax_step!(ws6.hf_relax.xn, ws6.hf_relax, ws6.hf_relax.g)
            Erebus.adaptive_relax_commit!(ws6.hf_relax)
            ws6.hf_relax.beta .= ws6.hf_relax.beta_init
            ws6.hf_relax.step_cap .= ws6.hf_relax.cap
            if Erebus._plastic_cycle_stop!(ws6, cf_sat, s6, cfg_nc, p)
                sat_stop = p
                break
            end
        end
        @test sat_stop == cfg_nc.solver.plastic_cycle_window + 1
        @test isapprox(ws6.hf_relax.rescue_sig[1], 0.0; atol=1.0e-15, rtol=0.0)

        # Tiny dt cut (> 1e-12, < 1e-9 cycle tol) resets relaxation and cycle tracker before cycle stop,
        # and records the new merit on the same pass so both trackers stay synchronized with 0 heap allocs.
        Erebus._start_hf_relax!(ws6, s6, cfg_nc)
        s6.dt = 8.0e4
        ws6.hf_relax.dt = s6.dt
        ws6.hf_relax.rescue = true
        ws6.hf_relax.rescue_sig[1] = 7.0
        ws6.hf_relax.flips .= 12
        ws6.hf_relax.nstall = 105
        ws6.hf_relax.best = 1.0
        cf_dt_r = Erebus._start_plastic_cycle!(
            s6.grids, cfg_nc, ws6; pore_water=true, use_hf=true
        )
        for p in 1:cfg_nc.solver.plastic_cycle_window
            @test !Erebus._plastic_cycle_stop!(ws6, cf_dt_r, s6, cfg_nc, p)
        end
        s6.dt = 8.0e4 * (1.0 - 1.0e-10)
        @test !Erebus._hf_relax_pass_update!(
            ws6,
            cf_dt_r,
            s6,
            cfg_nc,
            cfg_nc.solver.plastic_cycle_window + 1,
            false,
            0.5,
            r_floor_u;
            hf_tol=0.05,
        )
        @test ws6.plastic_cycle.npass == 1 && isfinite(ws6.hf_relax.best)
        @test !ws6.hf_relax.rescue &&
            isapprox(ws6.hf_relax.rescue_sig[1], 0.0; atol=1.0e-15, rtol=0.0)
        @test all(==(0), ws6.hf_relax.flips) && ws6.hf_relax.nstall == 0
        # Repeat tiny dt cut with rescue inactive and zero rescue_sig so cycle reset alone prevents false stop.
        Erebus._start_hf_relax!(ws6, s6, cfg_nc)
        s6.dt = 8.0e4
        ws6.hf_relax.dt = s6.dt
        cf_dt_zero = Erebus._start_plastic_cycle!(
            s6.grids, cfg_nc, ws6; pore_water=true, use_hf=true
        )
        for p in 1:cfg_nc.solver.plastic_cycle_window
            @test !Erebus._plastic_cycle_stop!(ws6, cf_dt_zero, s6, cfg_nc, p)
        end
        s6.dt = 8.0e4 * (1.0 - 1.0e-10)
        @test !Erebus._hf_relax_pass_update!(
            ws6,
            cf_dt_zero,
            s6,
            cfg_nc,
            cfg_nc.solver.plastic_cycle_window + 1,
            false,
            0.5,
            r_floor_u;
            hf_tol=0.05,
        )
        @test ws6.plastic_cycle.npass == 1 &&
            !ws6.hf_relax.rescue &&
            isfinite(ws6.hf_relax.best)
        # Non-finite residual, yield residual, solution field, or merit overflow while rescue is active
        # (including on a cycle-closing pass) clears both relaxation and cycle history.
        ws6.hf_relax.rescue = true
        ws6.hf_relax.rescue_sig[1] = 12.0
        ws6.hf_relax.flips .= 9
        ws6.hf_relax.nstall = 110
        @test Erebus._hf_relax_pass_update!(
            ws6, cf_dt_zero, s6, cfg_nc, 2, false, Inf, r_floor_u; hf_tol=0.05
        )
        @test !ws6.hf_relax.rescue &&
            isapprox(ws6.hf_relax.rescue_sig[1], 0.0; atol=1.0e-15, rtol=0.0)
        @test all(==(0), ws6.hf_relax.flips) && ws6.plastic_cycle.npass == 0
        # Coincident cycle-closing pass and merit overflow still clears both trackers.
        Erebus._start_hf_relax!(ws6, s6, cfg_nc)
        ws6.hf_relax.dt = s6.dt
        ws6.hf_relax.rescue = true
        ws6.hf_relax.rescue_sig[1] = 7.0
        ws6.hf_relax.nstall = 105
        cf_ov_cyc = Erebus._start_plastic_cycle!(
            s6.grids, cfg_nc, ws6; pore_water=true, use_hf=true
        )
        for p in 1:cfg_nc.solver.plastic_cycle_window
            @test !Erebus._plastic_cycle_stop!(ws6, cf_ov_cyc, s6, cfg_nc, p)
        end
        @test Erebus._hf_relax_pass_update!(
            ws6,
            cf_ov_cyc,
            s6,
            cfg_nc,
            cfg_nc.solver.plastic_cycle_window + 1,
            false,
            floatmax(),
            r_floor_u;
            hf_tol=0.05,
        )
        @test !ws6.hf_relax.rescue &&
            isapprox(ws6.hf_relax.rescue_sig[1], 0.0; atol=1.0e-15, rtol=0.0)
        @test ws6.plastic_cycle.npass == 0 && ws6.hf_relax.nstall == 0
        # Non-finite yield residuals (-Inf, Inf, NaN) and solution fields (vx, vy, pr, pf, qxD, qyD) clear histories.
        for bad_y in (-Inf, Inf, NaN)
            ws6.hf_relax.dt = s6.dt
            ws6.hf_relax.rescue = true
            ws6.hf_relax.rescue_sig[1] = 4.0
            ws6.plastic_cycle.npass = 3
            y_sav = ws6.YERRNOD[2]
            ws6.YERRNOD[2] = bad_y
            @test Erebus._hf_relax_pass_update!(
                ws6, cf_dt_zero, s6, cfg_nc, 2, false, 0.2, r_floor_u; hf_tol=0.05
            )
            ws6.YERRNOD[2] = y_sav
            @test !ws6.hf_relax.rescue && ws6.plastic_cycle.npass == 0
        end
        for arr_nf in
            (s6.grids.vx, s6.grids.vy, s6.grids.pr, s6.grids.pf, s6.grids.qxD, s6.grids.qyD)
            ws6.hf_relax.dt = s6.dt
            ws6.hf_relax.rescue = true
            ws6.plastic_cycle.npass = 2
            val_sav = arr_nf[5, 5]
            arr_nf[5, 5] = NaN
            @test Erebus._hf_relax_pass_update!(
                ws6, cf_dt_zero, s6, cfg_nc, 2, false, 0.2, r_floor_u; hf_tol=0.05
            )
            arr_nf[5, 5] = val_sav
            @test !ws6.hf_relax.rescue && ws6.plastic_cycle.npass == 0
        end
        # Pending step throws ArgumentError at _hf_relax_pass_update! entry without mutating cycle count.
        ws6.hf_relax.pending = true
        ws6.plastic_cycle.npass = 0
        @test_throws ArgumentError Erebus._hf_relax_pass_update!(
            ws6, cf_dt_zero, s6, cfg_nc, 2, false, 0.2, r_floor_u; hf_tol=0.05
        )
        @test ws6.plastic_cycle.npass == 0 && ws6.hf_relax.pending
        ws6.hf_relax.pending = false
        # Non-default hf_tol=0.01 controls merit denominator (rejects hard-coded 0.05).
        Erebus._start_hf_relax!(ws6, s6, cfg_nc)
        ws6.hf_relax.dt = s6.dt
        ws6.YERRNOD[2] = 5.0 * cfg_nc.solver.yerrmax
        cf_tol = Erebus._start_plastic_cycle!(
            s6.grids, cfg_nc, ws6; pore_water=true, use_hf=true
        )
        @test !Erebus._hf_relax_pass_update!(
            ws6, cf_tol, s6, cfg_nc, 2, false, 0.1, r_floor_u; hf_tol=0.01
        )
        @test isapprox(ws6.hf_relax.best, 10.0; rtol=1.0e-12, atol=0.0)
        # Active-rescue resistance ceiling decrease resets plastic_cycle.npass through _hf_relax_pass_update!.
        Erebus._start_hf_relax!(ws6, s6, cfg_nc)
        ws6.hf_relax.dt = s6.dt
        ws6.hf_relax.rescue = true
        ws6.hf_relax.rescue_sig[1] = 7.0
        ws6.hf_relax.has_prev = true
        ws6.hf_relax.f_prev[idx_r_sig] = 1.0
        ws6.hydromech.rx_raw[5, 5] = ws6.hydromech.rx_eff[5, 5] * exp(-0.5)
        cf_gen = Erebus._start_plastic_cycle!(
            s6.grids, cfg_nc, ws6; pore_water=true, use_hf=true
        )
        ws6.plastic_cycle.npass = 4
        @test !Erebus._hf_relax_pass_update!(
            ws6, cf_gen, s6, cfg_nc, 2, false, 0.2, r_floor_u; hf_tol=0.05
        )
        @test isapprox(ws6.hf_relax.rescue_sig[1], 8.0; atol=1.0e-15, rtol=0.0)
        @test ws6.plastic_cycle.npass == 0
        ws6.hydromech.rx_raw .= s6.grids.RX
        # Non-finite st.x triggers adaptive_relax_step! failure and clears cycle history.
        ws6.hf_relax.dt = s6.dt
        ws6.hf_relax.x[1] = Inf
        @test Erebus._hf_relax_pass_update!(
            ws6, cf_dt_zero, s6, cfg_nc, 2, false, 0.2, r_floor_u; hf_tol=0.05
        )
        @test !ws6.hf_relax.rescue && ws6.plastic_cycle.npass == 0
        ws6.hf_relax.x[1] = 0.0
        # Warmed specialized dt-cut call through _hf_relax_pass_update! allocates 0 bytes.
        _measure_dtcut_alloc(w, cf, st_s, c_s, rf) =
            @allocated Erebus._hf_relax_pass_update!(
                w, cf, st_s, c_s, 2, false, 0.2, rf; hf_tol=0.05
            )
        s6.dt = 8.0e4
        ws6.hf_relax.dt = 8.0e4
        _measure_dtcut_alloc(ws6, cf_dt_zero, s6, cfg_nc, r_floor_u)
        s6.dt = 4.0e4
        alloc_dtcut = _measure_dtcut_alloc(ws6, cf_dt_zero, s6, cfg_nc, r_floor_u)
        @test alloc_dtcut == 0 && ws6.plastic_cycle.npass == 1

        # Exact cycle-vs-rescue boundary: cycle check precedes stall record, so a stationary period-1
        # state with rescue_after = 25 stops before rescue for window <= 25 (24, 25) and enters rescue
        # at window == 26 (pass 26 activates rescue, resets cycle history, and stops at pass 53).
        for (cw, expect_rescue, expect_stop) in
            ((24, false, 25), (25, false, 26), (26, true, 53))
            cfg_cw = override_config(
                cfg_nc,
                Dict{String,Any}(
                    "solver.plastic_stall_passes" => 200,
                    "solver.yerrmax" => 1.0e6,
                    "solver.plastic_cycle_window" => cw,
                    "solver.max_plastic_iterations" => 100,
                ),
            )
            ws_cw = deepcopy(ws6)
            resize!(ws_cw.YERRNOD, 100)
            s_cw = deepcopy(s6)
            ws_cw.hydromech.rx_eff .= s_cw.grids.RX
            ws_cw.hydromech.rx_raw .= s_cw.grids.RX
            ws_cw.hydromech.ry_eff .= s_cw.grids.RY
            ws_cw.hydromech.ry_raw .= s_cw.grids.RY
            fill!(s_cw.grids.YNY, 0)
            s_cw.grids.ETA .= s_cw.grids.ETA0
            ws_cw.YERRNOD .= 1.0
            Erebus._start_hf_relax!(ws_cw, s_cw, cfg_cw; warm_hf=true, rescue_after=25)
            ws_cw.hf_relax.dt = s_cw.dt
            cf_cw = Erebus._start_plastic_cycle!(
                s_cw.grids, cfg_cw, ws_cw; pore_water=true, use_hf=true
            )
            cw_stop = 0
            for p in 1:100
                if Erebus._hf_relax_pass_update!(
                    ws_cw, cf_cw, s_cw, cfg_cw, p, false, 0.4, r_floor_u; hf_tol=0.05
                )
                    cw_stop = p
                    break
                end
            end
            @test cw_stop == expect_stop
            @test ws_cw.hf_relax.rescue == expect_rescue
            if expect_rescue
                @test isapprox(ws_cw.hf_relax.rescue_sig[1], 1.0; atol=1.0e-15, rtol=0.0)
            end
        end

        # Stagnation stop at plastic_stall_passes == 100 stops on pass 101 before rescue can activate;
        # plastic_stall_passes == 101 activates rescue on pass 101 and stops on pass 102.
        for (st_lim, expect_res_s, expect_stop_s) in ((100, false, 101), (101, true, 102))
            cfg_st = override_config(
                cfg_nc,
                Dict{String,Any}(
                    "solver.plastic_stall_passes" => st_lim,
                    "solver.yerrmax" => 1.0e6,
                    "solver.plastic_cycle_window" => 0,
                    "solver.max_plastic_iterations" => 150,
                ),
            )
            ws_st = deepcopy(ws6)
            resize!(ws_st.YERRNOD, 150)
            s_st = deepcopy(s6)
            Erebus._start_hf_relax!(ws_st, s_st, cfg_st)
            ws_st.hf_relax.dt = s_st.dt
            ws_st.YERRNOD .= 1.0
            cf_st = Erebus._start_plastic_cycle!(
                s_st.grids, cfg_st, ws_st; pore_water=true, use_hf=true
            )
            st_stop = 0
            for p in 1:110
                if Erebus._hf_relax_pass_update!(
                    ws_st, cf_st, s_st, cfg_st, p, false, 0.4, r_floor_u; hf_tol=0.05
                )
                    st_stop = p
                    break
                end
            end
            @test st_stop == expect_stop_s
            @test ws_st.hf_relax.rescue == expect_res_s
        end

        """
            run_hf_direct(; darcy_elim, dt, hf_tol, max_iter, rescue_after, kappa_frac, dp_extra, yerrmax, patch3x3)

        Run a single-step 9x9 coupled hydrofracture-plasticity solve with explicit loop parameters
        (`dt` [s], `dp_extra` [Pa], `yerrmax` [Pa], `patch3x3` 3x3 overpressure core vs single cell,
        with output redirected to an isolated temporary directory).

        # Returns
        - `(res_d, st_d, ws_d, cfg_d, dlnR_d)`: loop result, simulation state, workspaces, config, and residual

        # Throws
        - `DomainError`: invalid `hf_tol` or `rescue_after`
        """
        function run_hf_direct(;
            darcy_elim=false,
            dt=8.0e4,
            hf_tol=1.0e-5,
            max_iter=200,
            rescue_after=100,
            kappa_frac=1000.0,
            dp_extra=2.0e5,
            yerrmax=100.0,
            patch3x3=false,
        )
            tmp_out = mktempdir()
            cfg_d = override_config(
                load_config(
                    joinpath(@__DIR__, "..", "configs", "hydrothermal_benchmark.toml")
                ),
                Dict{String,Any}(
                    "grid.Nx" => 9,
                    "grid.Ny" => 9,
                    "output.output_dir" => tmp_out,
                    "output.savematstep" => 10_000,
                    "solver.max_plastic_iterations" => max_iter,
                    "solver.yerrmax" => yerrmax,
                    "solver.anderson_depth" => 5,
                    "solver.darcy_elimination" => darcy_elim,
                    "poroelasticity.hydrofracture" => true,
                    "poroelasticity.theta_frac" => 1.0,
                    "poroelasticity.kappa_frac" => kappa_frac,
                ),
            )
            st_d, cd_d, ws_d, _, _ = init_simulation(cfg_d)
            Erebus.prepare_step_ambient!(st_d, cd_d, cfg_d, ws_d)
            for m in 1:length(st_d.markers)
                st_d.markers.core.tm[m] != 3 && (st_d.markers.core.tkm[m] = 350.0)
            end
            Erebus.radiogenic_heating!(st_d, cd_d, cfg_d)
            Erebus.snapshot_radiogenic_step_start!(ws_d, st_d, cfg_d)
            Erebus.interpolate_markers_to_grid!(
                st_d,
                cd_d,
                cfg_d;
                p2m_workspace=ws_d.p2m,
                thread_buffers=ws_d.thread_buffers,
                interp_arrays=ws_d.interp_arrays,
            )
            Erebus.solve_gravity!(
                st_d, cd_d, cfg_d; F_grav=ws_d.F_grav, RP=ws_d.RP, SP=ws_d.SP
            )
            Erebus.apply_surface_radiation!(st_d, cd_d, cfg_d)
            Erebus.snapshot_step_start_inventories!(ws_d, st_d, cfg_d)
            Erebus.solve_stokes_darcy!(
                st_d, cd_d, cfg_d, ws_d; titer=1, dt_step_initial=st_d.dt
            )
            Erebus.update_step_start_pressures!(st_d)
            st_d.timestep = 2
            st_d.dt = dt
            gd = st_d.grids
            fill!(gd.TEN, 5.0e4)
            fill!(gd.COH, 2.0e5)
            if patch3x3
                for i in 4:6, j in 4:6
                    gd.pf0[i, j] = gd.pr0[i, j] + 5.0e4 + dp_extra
                end
            else
                gd.pf0[5, 5] = gd.pr0[5, 5] + 5.0e4 + dp_extra
            end
            gd.pf .= gd.pf0
            gd.pr .= gd.pr0
            res_d = Erebus._solve_stokes_darcy_hf_loop!(
                st_d,
                cd_d,
                cfg_d,
                ws_d;
                titer=1,
                dt_step_initial=st_d.dt,
                cur_betasolid=cfg_d.poroelasticity.betasolid,
                cur_betafluid=cfg_d.poroelasticity.betafluid,
                hf_tol=hf_tol,
                warm_hf=false,
                rescue_after=rescue_after,
            )
            Erebus._evaluate_raw_hf_resistances!(ws_d, gd, cfg_d)
            dlnR_d = Erebus.hydrofracture_resistance_residual(
                ws_d.hydromech.rx_raw,
                ws_d.hydromech.ry_raw,
                ws_d.hydromech.rx_eff,
                ws_d.hydromech.ry_eff,
                gd.RX,
                gd.RY,
            )
            return res_d, st_d, ws_d, cfg_d, dlnR_d
        end

        # Final-pass merit overflow clears relaxation and cycle history even at max_plastic_iterations;
        # a 5-pass control with the same hf_tol proves history was populated right before pass 6 overflows.
        r_fmo5, _, ws_fmo5, _, _ = run_hf_direct(;
            dt=8.0e4,
            dp_extra=2.0e5,
            hf_tol=2.9825344788222317e-308,
            max_iter=5,
            rescue_after=100,
        )
        @test !r_fmo5.plastic_converged && r_fmo5.n_plastic_passes == 5
        @test ws_fmo5.hf_relax.has_prev &&
            ws_fmo5.plastic_cycle.npass == 4 &&
            isfinite(ws_fmo5.hf_relax.best)
        r_fmo, _, ws_fmo, _, _ = run_hf_direct(;
            dt=8.0e4,
            dp_extra=2.0e5,
            hf_tol=2.9825344788222317e-308,
            max_iter=6,
            rescue_after=100,
        )
        @test !r_fmo.plastic_converged && r_fmo.n_plastic_passes == 6
        @test !ws_fmo.hf_relax.has_prev && ws_fmo.plastic_cycle.npass == 0
        @test isinf(ws_fmo.hf_relax.best) && !ws_fmo.hf_relax.rescue

        # Converged pass that cuts dt inside postprocess clears relaxation and cycle history on exit.
        r_cdt, s_cdt, ws_cdt, _, _ = run_hf_direct(;
            dt=1.0e13, hf_tol=100.0, yerrmax=1.0e6, max_iter=8, rescue_after=100
        )
        @test r_cdt.plastic_converged && s_cdt.dt < 1.0e12
        @test isnan(ws_cdt.hf_relax.dt) && ws_cdt.plastic_cycle.npass == 0

        # Solver-level rescue_after error contract and override propagation (disabled vs 1 vs 25).
        @test_throws DomainError run_hf_direct(; rescue_after=0, max_iter=10)
        @test_throws DomainError run_hf_direct(; rescue_after=-3, max_iter=10)
        r_ov_off, _, ws_ov_off, _, _ = run_hf_direct(;
            dt=8.0e4, hf_tol=1.0e-5, max_iter=120, rescue_after=typemax(Int)
        )
        r_ov_1, _, ws_ov_1, _, dlnR_ov_1 = run_hf_direct(;
            dt=8.0e4, hf_tol=1.0e-5, max_iter=120, rescue_after=1
        )
        @test !r_ov_off.plastic_converged && !ws_ov_off.hf_relax.rescue
        @test r_ov_1.plastic_converged && ws_ov_1.hf_relax.rescue && dlnR_ov_1 < 1.0e-5
        @test r_ov_1.n_plastic_passes < 95

        # Stagnant 3x3 overpressured patch at production tolerance hf_tol = 0.05:
        # both 6-variable and 4-variable unrescued solves fail at 550 passes; default rescue_after=100
        # converges in both formulations with active ceiling decay, matches across formulations
        # (including flow signs), and reproduces a fresh 6-variable fixed-resistance replay.
        for elim_off in (false, true)
            r_p_off, _, ws_p_off, _, _ = run_hf_direct(;
                darcy_elim=elim_off,
                dt=8.0e5,
                dp_extra=5.0e5,
                kappa_frac=1.0e5,
                hf_tol=0.05,
                max_iter=550,
                rescue_after=typemax(Int),
                patch3x3=true,
            )
            @test !r_p_off.plastic_converged && !ws_p_off.hf_relax.rescue
        end
        p_results = Dict{Bool,Any}()
        for elim_p in (false, true)
            r_p, s_p, ws_p, cfg_p, dlnR_p = run_hf_direct(;
                darcy_elim=elim_p,
                dt=8.0e5,
                dp_extra=5.0e5,
                kappa_frac=1.0e5,
                hf_tol=0.05,
                max_iter=550,
                rescue_after=100,
                patch3x3=true,
            )
            @test r_p.plastic_converged && ws_p.hf_relax.rescue
            @test dlnR_p < 0.05 && ws_p.YERRNOD[r_p.n_plastic_passes] < cfg_p.solver.yerrmax
            @test 10 <= maximum(ws_p.hf_relax.flips) <= 200
            @test 10.0 <= ws_p.hf_relax.rescue_sig[1] <= 200.0
            p_results[elim_p] = s_p
            # Independent 6-variable (darcy_elimination=false) fixed-resistance replay check.
            pr_r0 = copy(s_p.grids.pr)
            pf_r0 = copy(s_p.grids.pf)
            vx_r0 = copy(s_p.grids.vx)
            vy_r0 = copy(s_p.grids.vy)
            qx_r0 = copy(s_p.grids.qxD)
            qy_r0 = copy(s_p.grids.qyD)
            cfg_rep6 = override_config(
                cfg_p, Dict{String,Any}("solver.darcy_elimination" => false)
            )
            s_rep6, c_rep6, ws_rep6, _, _ = init_simulation(cfg_rep6)
            s_rep6 = deepcopy(s_p)
            ws_rep6.hydromech.rx_eff .= ws_p.hydromech.rx_eff
            ws_rep6.hydromech.ry_eff .= ws_p.hydromech.ry_eff
            Erebus.assemble_and_solve_hydromechanical!(
                s_rep6,
                c_rep6,
                cfg_rep6,
                ws_rep6;
                titer=1,
                iplast=1,
                cur_betasolid=cfg_rep6.poroelasticity.betasolid,
                cur_betafluid=cfg_rep6.poroelasticity.betafluid,
                use_precomputed_r_eff=true,
            )
            fill!(s_rep6.grids.pr, NaN)
            fill!(s_rep6.grids.pf, NaN)
            fill!(s_rep6.grids.vx, NaN)
            fill!(s_rep6.grids.vy, NaN)
            fill!(s_rep6.grids.qxD, NaN)
            fill!(s_rep6.grids.qyD, NaN)
            Erebus.postprocess_hydromechanical_solution!(
                s_rep6,
                c_rep6,
                cfg_rep6,
                ws_rep6;
                titer=1,
                iplast=1,
                dt_step_initial=s_rep6.dt,
                cur_betasolid=cfg_rep6.poroelasticity.betasolid,
                cur_betafluid=cfg_rep6.poroelasticity.betafluid,
                use_precomputed_r_eff=true,
            )
            @test ws_rep6.hydromech.dof_per_node == 6 &&
                size(ws_rep6.hydromech.L, 1) ==
                  6 * (cfg_rep6.grid.Nx + 1) * (cfg_rep6.grid.Ny + 1)
            @test isapprox(s_rep6.grids.pr, pr_r0; rtol=1.0e-10, atol=1.0e-4)
            @test isapprox(s_rep6.grids.pf, pf_r0; rtol=1.0e-10, atol=1.0e-4)
            @test isapprox(s_rep6.grids.vx, vx_r0; rtol=1.0e-10, atol=1.0e-14)
            @test isapprox(s_rep6.grids.vy, vy_r0; rtol=1.0e-10, atol=1.0e-14)
            @test isapprox(s_rep6.grids.qxD, qx_r0; rtol=1.0e-10, atol=1.0e-14)
            @test isapprox(s_rep6.grids.qyD, qy_r0; rtol=1.0e-10, atol=1.0e-14)
        end
        s_p6, s_p4 = p_results[false], p_results[true]
        @test isapprox(s_p6.grids.pr, s_p4.grids.pr; rtol=5.0e-3, atol=50.0)
        @test isapprox(s_p6.grids.pf, s_p4.grids.pf; rtol=5.0e-3, atol=50.0)
        @test isapprox(s_p6.grids.qxD, s_p4.grids.qxD; rtol=5.0e-2, atol=1.0e-11)
        @test isapprox(s_p6.grids.qyD, s_p4.grids.qyD; rtol=5.0e-2, atol=1.0e-11)
        # Elementwise active-face flow-direction and flux agreement across 6-var and 4-var solves.
        n_checked_x = 0
        for idx in eachindex(s_p6.grids.qxD)
            qref = s_p4.grids.qxD[idx]
            if abs(qref) > 1.0e-10
                n_checked_x += 1
                @test signbit(s_p6.grids.qxD[idx]) == signbit(qref)
                @test abs(s_p6.grids.qxD[idx] - qref) <= 0.05 * abs(qref)
            end
        end
        n_checked_y = 0
        for idx in eachindex(s_p6.grids.qyD)
            qref = s_p4.grids.qyD[idx]
            if abs(qref) > 1.0e-10
                n_checked_y += 1
                @test signbit(s_p6.grids.qyD[idx]) == signbit(qref)
                @test abs(s_p6.grids.qyD[idx] - qref) <= 0.05 * abs(qref)
            end
        end
        @test n_checked_x >= 2 && n_checked_y >= 2

        # Non-regression across permeability regimes, finite budgets, high-kappa_frac physical branch
        # preservation (both default rescue_after=100 and forced early rescue_after=25), and overpressure flux.
        for (dt_c, dp_c, k_c, tol_c, mi_c) in (
            (5.0e6, 1.0e6, 1.0e3, 0.05, 150),
            (8.0e4, 2.0e6, 1.0e3, 0.05, 120),
            (2.0e6, 2.0e5, 1.0e3, 0.05, 80),
            (2.0e5, 5.0e6, 10.0, 1.0e-6, 200),
            (2.0e5, 2.0e6, 1.0e6, 1.0e-6, 200),
        )
            r_nr, _, ws_nr, _, dlnR_nr = run_hf_direct(;
                dt=dt_c, dp_extra=dp_c, kappa_frac=k_c, hf_tol=tol_c, max_iter=mi_c
            )
            @test r_nr.plastic_converged && !ws_nr.hf_relax.rescue && dlnR_nr < tol_c
        end
        # High-kappa_frac first-reversal bracket preservation: converges in 94 passes and matches the
        # unrescued physical fracture branch even when rescue is forced early at rescue_after=25.
        for ra_hk in (100, 25)
            r_hk4, _, ws_hk4, _, dlnR_hk4 = run_hf_direct(;
                dt=1.0e4,
                dp_extra=2.0e6,
                kappa_frac=1.0e6,
                hf_tol=0.05,
                max_iter=120,
                rescue_after=ra_hk,
            )
            @test r_hk4.plastic_converged && r_hk4.n_plastic_passes == 94 && dlnR_hk4 < 0.05
            @test ws_hk4.hf_relax.rescue_after == ra_hk
            @test ws_hk4.hf_relax.rescue == (ra_hk == 25)
            if ra_hk == 25
                @test 5 <= maximum(ws_hk4.hf_relax.flips) <= 50
            end
        end
        r_br_off, s_br_off, _, _, _ = run_hf_direct(;
            dt=1.3e4,
            dp_extra=2.0e6,
            kappa_frac=1.0e6,
            hf_tol=1.0e-8,
            yerrmax=1.0e-3,
            max_iter=450,
            rescue_after=typemax(Int),
        )
        @test r_br_off.plastic_converged
        for ra_br in (100, 25)
            r_br, s_br, ws_br, _, dlnR_br = run_hf_direct(;
                dt=1.3e4,
                dp_extra=2.0e6,
                kappa_frac=1.0e6,
                hf_tol=1.0e-8,
                yerrmax=1.0e-3,
                max_iter=450,
                rescue_after=ra_br,
            )
            @test r_br.plastic_converged && dlnR_br < 1.0e-8
            @test ws_br.hf_relax.rescue_after == ra_br
            @test ws_br.hf_relax.rescue == (ra_br == 25)
            if ra_br == 25
                @test 10 <= maximum(ws_br.hf_relax.flips) <= 200
            end
            @test isapprox(s_br.grids.qyD, s_br_off.grids.qyD; rtol=1.0e-4, atol=1.0e-12)
            @test isapprox(
                s_br.grids.qyD[5, 5], s_br_off.grids.qyD[5, 5]; rtol=1.0e-4, atol=0.0
            )
        end
        # Strong overpressure production tolerance (dt = 99,500 s, dp_extra = 2 MPa, hf_tol = 0.05)
        # preserves the unrescued Darcy flux accuracy and sign instead of degrading to >50% error.
        r_ref99, s_ref99, ws_ref99, _, _ = run_hf_direct(;
            dt=9.95e4,
            dp_extra=2.0e6,
            hf_tol=1.0e-7,
            yerrmax=1.0e-2,
            max_iter=500,
            rescue_after=typemax(Int),
        )
        @test r_ref99.plastic_converged && !ws_ref99.hf_relax.rescue
        q_ref99 = s_ref99.grids.qyD[4, 5]
        @test 1.0e-8 < abs(q_ref99) < 1.0e-4
        for elim99 in (false, true)
            r_99_off, s_99_off, _, _, _ = run_hf_direct(;
                darcy_elim=elim99,
                dt=9.95e4,
                dp_extra=2.0e6,
                hf_tol=0.05,
                max_iter=260,
                rescue_after=typemax(Int),
            )
            r_99, s_99, ws_99, _, dlnR_99 = run_hf_direct(;
                darcy_elim=elim99,
                dt=9.95e4,
                dp_extra=2.0e6,
                hf_tol=0.05,
                max_iter=260,
                rescue_after=100,
            )
            @test r_99.plastic_converged && !ws_99.hf_relax.rescue && dlnR_99 < 0.05
            @test r_99.n_plastic_passes == r_99_off.n_plastic_passes
            @test isequal(s_99.grids.qyD, s_99_off.grids.qyD)
            @test signbit(s_99.grids.qyD[4, 5]) == signbit(q_ref99)
            @test abs(s_99.grids.qyD[4, 5] - q_ref99) <= 0.25 * abs(q_ref99)
        end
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
