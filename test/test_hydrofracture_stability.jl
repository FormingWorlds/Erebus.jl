using Test
using Erebus
using LinearAlgebra
using SparseArrays
using StaticArrays
using JLD2
include("test_helpers.jl")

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
            newton_after::Int=typemax(Int),
            joint_newton::Bool=true,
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
                        # The lid holds liquid water, the only water that a vent takes
                        state.markers.core.tkm[m] = r < 0.7 * rp ? 350.0 : 280.0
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
            average_rock_and_air!(state, coords)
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
                newton_after=newton_after,
                joint_newton=joint_newton,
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
        r_nc, _, ws_nc, cfg_nc, dlnR_nc = run_coupled_hf_case(;
            max_iter=2, joint_newton=false
        )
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
        set_vent_rates!(s_v, coords_v, cfg_v)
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

        Run a single-step 9x9 coupled hydrofracture-plasticity solve that uses the ordinary passes
        only (no joint solve), with explicit loop parameters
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
            newton_after=typemax(Int),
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
            average_rock_and_air!(st_d, cd_d)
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
                newton_after=newton_after,
                joint_newton=false,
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
        # Largest error of the flux at a face, relative to the largest flux of the converged solution
        function flux_error(s)
            g, r = s.grids, s_ref99.grids
            peak = max(norm(r.qxD, Inf), norm(r.qyD, Inf))
            return max(norm(g.qxD .- r.qxD, Inf), norm(g.qyD .- r.qyD, Inf)) / peak
        end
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
            @test flux_error(s_99) <= 0.01
            # This face carries 1.5 % of the largest flux, so its own error needs a finer tolerance
            r_fine, s_fine, _, _, _ = run_hf_direct(;
                darcy_elim=elim99,
                dt=9.95e4,
                dp_extra=2.0e6,
                hf_tol=0.01,
                max_iter=260,
                rescue_after=100,
            )
            @test r_fine.plastic_converged
            @test abs(s_fine.grids.qyD[4, 5] - q_ref99) <= 0.1 * abs(q_ref99)
        end
        # A rescue after 5 passes converges to another state of the crack; the limit refuses its flux
        r_other, s_other, _, _, _ = run_hf_direct(;
            dt=9.95e4, dp_extra=2.0e6, hf_tol=0.05, max_iter=260, rescue_after=5
        )
        @test r_other.plastic_converged && flux_error(s_other) > 0.25
        @test abs(s_other.grids.qyD[4, 5]) > 10.0 * abs(q_ref99)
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

    @testset "Monolithic Hydrofracture Derivative and Error Contracts" begin
        r_base = 1.0e10
        sigma_t = 5.0e4
        phi_f = 0.01
        kphim0_s = 1.0e-13
        kphim0_v = SVector(1.0e-13, 1.0e-10, 1.0e-9)
        phim0 = 0.01
        phimin = 1.0e-4
        kappa = 1.0e3
        kmax = 1.0e-9
        rpref = 1.0e-5

        # Sharp ramp (ramp_width = 0.0): zero on intact/threshold, exact FD on open branch.
        @test iszero(
            Erebus._hydrofracture_dlnr_dPeff(
                r_base,
                -0.5 * sigma_t,
                sigma_t,
                phi_f;
                kphim0=kphim0_s,
                phim0_val=phim0,
                phimin_val=phimin,
                kappa_frac=kappa,
                gamma_frac=1.0,
                k_frac_max=kmax,
                ramp_width=0.0,
                rx_floor_prefactor=rpref,
            ),
        )
        @test iszero(
            Erebus._hydrofracture_dlnr_dPeff(
                r_base,
                -sigma_t,
                sigma_t,
                phi_f;
                kphim0=kphim0_s,
                phim0_val=phim0,
                phimin_val=phimin,
                kappa_frac=kappa,
                gamma_frac=1.0,
                k_frac_max=kmax,
                ramp_width=0.0,
                rx_floor_prefactor=rpref,
            ),
        )
        peff_open = -1.25 * sigma_t
        h_p = 1.0e-2
        r_p = Erebus.evaluate_hydrofracture_resistance(
            r_base,
            peff_open + h_p,
            sigma_t,
            phi_f;
            kphim0=kphim0_s,
            phim0_val=phim0,
            phimin_val=phimin,
            kappa_frac=kappa,
            gamma_frac=1.0,
            k_frac_max=kmax,
            ramp_width=0.0,
            rx_floor_prefactor=rpref,
        )
        r_m = Erebus.evaluate_hydrofracture_resistance(
            r_base,
            peff_open - h_p,
            sigma_t,
            phi_f;
            kphim0=kphim0_s,
            phim0_val=phim0,
            phimin_val=phimin,
            kappa_frac=kappa,
            gamma_frac=1.0,
            k_frac_max=kmax,
            ramp_width=0.0,
            rx_floor_prefactor=rpref,
        )
        fd_open = (log(r_p) - log(r_m)) / (2.0 * h_p)
        an_open = Erebus._hydrofracture_dlnr_dPeff(
            r_base,
            peff_open,
            sigma_t,
            phi_f;
            kphim0=kphim0_v,
            phim0_val=phim0,
            phimin_val=phimin,
            kappa_frac=kappa,
            gamma_frac=1.0,
            k_frac_max=kmax,
            ramp_width=0.0,
            rx_floor_prefactor=rpref,
        )
        @test 1.0e-6 < an_open < 1.0e-3
        @test isapprox(an_open, fd_open; rtol=1.0e-7, atol=0.0)
        @test !isapprox(-an_open, fd_open; rtol=1.0e-2, atol=0.0)
        @test !isapprox(2.0 * an_open, fd_open; rtol=1.0e-2, atol=0.0)

        # C1 ramp (quadratic segment, exact transition, linear segment) and gamma in {0.25, 1.5, 2.0}.
        for (rw_t, gam_t, x_t) in (
            (0.05, 1.0, 0.025),
            (0.05, 1.0, 0.05),
            (0.05, 1.0, 0.20),
            (0.05, 2.0, 0.03),
            (0.05, 1.5, 0.12),
            (0.0, 0.25, 0.20),
        )
            peff_t = -sigma_t * (1.0 + x_t)
            rp_t = Erebus.evaluate_hydrofracture_resistance(
                r_base,
                peff_t + h_p,
                sigma_t,
                phi_f;
                kphim0=kphim0_s,
                phim0_val=phim0,
                phimin_val=phimin,
                kappa_frac=kappa,
                gamma_frac=gam_t,
                k_frac_max=kmax,
                ramp_width=rw_t,
                rx_floor_prefactor=rpref,
            )
            rm_t = Erebus.evaluate_hydrofracture_resistance(
                r_base,
                peff_t - h_p,
                sigma_t,
                phi_f;
                kphim0=kphim0_s,
                phim0_val=phim0,
                phimin_val=phimin,
                kappa_frac=kappa,
                gamma_frac=gam_t,
                k_frac_max=kmax,
                ramp_width=rw_t,
                rx_floor_prefactor=rpref,
            )
            fd_t = (log(rp_t) - log(rm_t)) / (2.0 * h_p)
            an_t = Erebus._hydrofracture_dlnr_dPeff(
                r_base,
                peff_t,
                sigma_t,
                phi_f;
                kphim0=kphim0_s,
                phim0_val=phim0,
                phimin_val=phimin,
                kappa_frac=kappa,
                gamma_frac=gam_t,
                k_frac_max=kmax,
                ramp_width=rw_t,
                rx_floor_prefactor=rpref,
            )
            @test isapprox(an_t, fd_t; rtol=1.0e-5, atol=0.0)
        end

        # Separate k_frac_max saturation, positive-permeability r_floor saturation, zero-kphim0 fallback,
        # default kphim0/phim0_val with active enhancement, and invalid-input error contracts.
        @test iszero(
            Erebus._hydrofracture_dlnr_dPeff(
                r_base,
                -100.0 * sigma_t,
                sigma_t,
                phi_f;
                kphim0=kphim0_s,
                phim0_val=phim0,
                phimin_val=phimin,
                kappa_frac=1.0e6,
                gamma_frac=1.0,
                k_frac_max=kmax,
                ramp_width=0.0,
                rx_floor_prefactor=rpref,
            ),
        )
        # Positive-permeability r_floor saturation (distinct from k_frac_max saturation).
        @test iszero(
            Erebus._hydrofracture_dlnr_dPeff(
                1.0e6,
                peff_open,
                sigma_t,
                phi_f;
                kphim0=kphim0_s,
                phim0_val=phim0,
                phimin_val=phimin,
                kappa_frac=kappa,
                gamma_frac=1.0,
                k_frac_max=kmax,
                ramp_width=0.0,
                rx_floor_prefactor=rpref,
            ),
        )
        an_above_floor = Erebus._hydrofracture_dlnr_dPeff(
            1.0e10,
            peff_open,
            sigma_t,
            phi_f;
            kphim0=kphim0_s,
            phim0_val=phim0,
            phimin_val=phimin,
            kappa_frac=kappa,
            gamma_frac=1.0,
            k_frac_max=kmax,
            ramp_width=0.0,
            rx_floor_prefactor=rpref,
        )
        @test isapprox(an_above_floor, 1000.0 / (5.0e4 * (1.0 + 250.0)); rtol=1.0e-12)
        # Zero-kphim0 fallback: unsaturated returns exact derivative; below r_floor returns zero.
        an_k0 = Erebus._hydrofracture_dlnr_dPeff(
            1.0e10,
            peff_open,
            sigma_t,
            phi_f;
            kphim0=0.0,
            phim0_val=phim0,
            phimin_val=phimin,
            kappa_frac=kappa,
            gamma_frac=1.0,
            k_frac_max=kmax,
            ramp_width=0.0,
            rx_floor_prefactor=rpref,
        )
        @test isapprox(an_k0, an_above_floor; rtol=1.0e-12)
        @test iszero(
            Erebus._hydrofracture_dlnr_dPeff(
                1.0e3,
                peff_open,
                sigma_t,
                phi_f;
                kphim0=0.0,
                phim0_val=phim0,
                phimin_val=phimin,
                kappa_frac=kappa,
                gamma_frac=1.0,
                k_frac_max=kmax,
                ramp_width=0.0,
                rx_floor_prefactor=rpref,
            ),
        )
        # Default kphim0/phim0_val with active enhancement returns exact nonzero derivative.
        an_def = Erebus._hydrofracture_dlnr_dPeff(
            1.0e10,
            peff_open,
            sigma_t,
            phi_f;
            kphim0=nothing,
            phim0_val=nothing,
            phimin_val=phimin,
            kappa_frac=kappa,
            gamma_frac=1.0,
            k_frac_max=kmax,
            ramp_width=0.0,
            rx_floor_prefactor=rpref,
        )
        @test isapprox(an_def, an_above_floor; rtol=1.0e-12)
        @test iszero(
            Erebus._hydrofracture_dlnr_dPeff(
                r_base,
                peff_open,
                sigma_t,
                phi_f;
                kphim0=kphim0_s,
                phim0_val=phim0,
                phimin_val=phimin,
                kappa_frac=0.0,
                gamma_frac=1.0,
                k_frac_max=kmax,
                ramp_width=0.0,
                rx_floor_prefactor=rpref,
            ),
        )
        # Non-finite Peff, phi_face, and kphim0 return zero; negative kphim0 and bad ramp_width throw DomainError.
        @test iszero(
            Erebus._hydrofracture_dlnr_dPeff(
                r_base,
                NaN,
                sigma_t,
                phi_f;
                kphim0=kphim0_s,
                phim0_val=phim0,
                phimin_val=phimin,
                kappa_frac=kappa,
                gamma_frac=1.0,
                k_frac_max=kmax,
                ramp_width=0.0,
                rx_floor_prefactor=rpref,
            ),
        )
        @test iszero(
            Erebus._hydrofracture_dlnr_dPeff(
                r_base,
                peff_open,
                sigma_t,
                NaN;
                kphim0=kphim0_s,
                phim0_val=phim0,
                phimin_val=phimin,
                kappa_frac=kappa,
                gamma_frac=1.0,
                k_frac_max=kmax,
                ramp_width=0.0,
                rx_floor_prefactor=rpref,
            ),
        )
        @test iszero(
            Erebus._hydrofracture_dlnr_dPeff(
                r_base,
                peff_open,
                sigma_t,
                -Inf;
                kphim0=kphim0_s,
                phim0_val=phim0,
                phimin_val=phimin,
                kappa_frac=kappa,
                gamma_frac=1.0,
                k_frac_max=kmax,
                ramp_width=0.0,
                rx_floor_prefactor=rpref,
            ),
        )
        @test iszero(
            Erebus._hydrofracture_dlnr_dPeff(
                r_base,
                peff_open,
                sigma_t,
                phi_f;
                kphim0=NaN,
                phim0_val=phim0,
                phimin_val=phimin,
                kappa_frac=kappa,
                gamma_frac=1.0,
                k_frac_max=kmax,
                ramp_width=0.0,
                rx_floor_prefactor=rpref,
            ),
        )
        @test iszero(
            Erebus._hydrofracture_dlnr_dPeff(
                r_base,
                -sigma_t,
                sigma_t,
                phi_f;
                kphim0=kphim0_s,
                phim0_val=phim0,
                phimin_val=phimin,
                kappa_frac=kappa,
                gamma_frac=0.25,
                k_frac_max=kmax,
                ramp_width=0.0,
                rx_floor_prefactor=rpref,
            ),
        )
        @test_throws DomainError Erebus._hydrofracture_dlnr_dPeff(
            r_base,
            peff_open,
            sigma_t,
            phi_f;
            kphim0=-1.0e-12,
            phim0_val=phim0,
            phimin_val=phimin,
            kappa_frac=kappa,
            gamma_frac=1.0,
            k_frac_max=kmax,
            ramp_width=0.0,
            rx_floor_prefactor=rpref,
        )
        for bad_rw in (-0.01, NaN, Inf)
            @test_throws DomainError Erebus._hydrofracture_dlnr_dPeff(
                r_base,
                peff_open,
                sigma_t,
                phi_f;
                kphim0=kphim0_s,
                phim0_val=phim0,
                phimin_val=phimin,
                kappa_frac=kappa,
                gamma_frac=1.0,
                k_frac_max=kmax,
                ramp_width=bad_rw,
                rx_floor_prefactor=rpref,
            )
        end
        # Exact onset Peff arithmetic matches raw evaluator bit-for-bit (asymmetric pressures).
        u_onset = zeros(12)
        u_onset[3] = 1.9999999999999998e6 / Erebus.Kcont
        u_onset[9] = 2.0000000000000005e6 / Erebus.Kcont
        u_onset[4] = 2.0499999999999995e6 / Erebus.Kcont
        u_onset[10] = 2.0500000000000005e6 / Erebus.Kcont
        peff_onset = Erebus._hf_face_peff_from_u(u_onset, 0, 6, 4)
        peff_raw =
            0.5 * (
                u_onset[3] * Erebus.Kcont + u_onset[9] * Erebus.Kcont -
                u_onset[4] * Erebus.Kcont - u_onset[10] * Erebus.Kcont
            )
        @test isequal(peff_onset, peff_raw)
        @test iszero(
            Erebus._hydrofracture_dlnr_dPeff(
                r_base,
                -5.0e4,
                5.0e4,
                phi_f;
                kphim0=kphim0_s,
                phim0_val=phim0,
                phimin_val=phimin,
                kappa_frac=kappa,
                gamma_frac=0.25,
                k_frac_max=kmax,
                ramp_width=0.0,
                rx_floor_prefactor=rpref,
            ),
        )
        # Just-past-onset rounding (1 + kappa*s == 1.0 in Float64) still matches BigFloat derivative.
        peff_eps = prevfloat(-5.0e4)
        dl_eps = Erebus._hydrofracture_dlnr_dPeff(
            r_base,
            peff_eps,
            5.0e4,
            phi_f;
            kphim0=kphim0_s,
            phim0_val=phim0,
            phimin_val=phimin,
            kappa_frac=1.0e-4,
            gamma_frac=1.0,
            k_frac_max=kmax,
            ramp_width=0.0,
            rx_floor_prefactor=rpref,
        )
        dl_eps_big = Float64(
            big(1.0e-4) / (
                big(5.0e4) *
                (big(1.0) + big(1.0e-4) * ((-big(peff_eps) - big(5.0e4)) / big(5.0e4)))
            ),
        )
        @test isapprox(dl_eps, dl_eps_big; rtol=1.0e-12)
        # Domain validation fires before intact early return for phim0_val, phimin_val, empty kphim0.
        for peff_chk in (1.0e5, peff_open)
            @test_throws DomainError Erebus._hydrofracture_dlnr_dPeff(
                r_base,
                peff_chk,
                sigma_t,
                phi_f;
                kphim0=kphim0_s,
                phim0_val=1.0,
                phimin_val=phimin,
                kappa_frac=kappa,
                gamma_frac=1.0,
                k_frac_max=kmax,
                ramp_width=0.0,
                rx_floor_prefactor=rpref,
            )
            @test_throws DomainError Erebus._hydrofracture_dlnr_dPeff(
                r_base,
                peff_chk,
                sigma_t,
                phi_f;
                kphim0=kphim0_s,
                phim0_val=phim0,
                phimin_val=NaN,
                kappa_frac=kappa,
                gamma_frac=1.0,
                k_frac_max=kmax,
                ramp_width=0.0,
                rx_floor_prefactor=rpref,
            )
            @test_throws DomainError Erebus._hydrofracture_dlnr_dPeff(
                r_base,
                peff_chk,
                sigma_t,
                phi_f;
                kphim0=Float64[],
                phim0_val=phim0,
                phimin_val=phimin,
                kappa_frac=kappa,
                gamma_frac=1.0,
                k_frac_max=kmax,
                ramp_width=0.0,
                rx_floor_prefactor=rpref,
            )
        end
    end

    @testset "Monolithic Sparse Jacobian and Coupled Schur RHS Accuracy" begin
        """
            build_jacobian_fixture(; darcy_elim=true, spherical=false, venting=false, Nx=11, Ny=11, ramp_width=0.05)

        Build an isolated hydromechanical fixture with smooth interior overpressures spanning
        open and intact Darcy faces for verifying exact sparse Jacobian and Schur RHS assembly
        against finite differences of `F(u, z) = L(e^z) u - R(e^z)` (coupled Stokes-Darcy).

        # Arguments
        - `darcy_elim`: `true` for 4-variable condensed system, `false` for 6-variable full system
        - `spherical`: enable spherical flow geometry metrics
        - `venting`: enable surface venting coupling
        - `Nx`, `Ny`: staggered grid dimensions
        - `ramp_width`: C1 hydrofracture onset ramp half-width [-]

        # Returns
        - Tuple `(st, cd, cfg, ws, cb_s, cb_f)` in an isolated temporary output directory
        """
        function build_jacobian_fixture(;
            darcy_elim::Bool=true,
            spherical::Bool=false,
            venting::Bool=false,
            Nx::Int=11,
            Ny::Int=11,
            ramp_width::Float64=0.05,
        )
            tmpdir = mktempdir()
            overrides = Dict{String,Any}(
                "grid.Nx" => Nx,
                "grid.Ny" => Ny,
                "solver.darcy_elimination" => darcy_elim,
                "solver.direct_solver" => "umfpack",
                "poroelasticity.hydrofracture" => true,
                "poroelasticity.kappa_frac" => 500.0,
                "poroelasticity.gamma_frac" => 1.5,
                "poroelasticity.ramp_width" => ramp_width,
                "poroelasticity.theta_frac" => 1.0,
                "geometry.spherical_metric" => spherical,
                "geometry.spherical_flow" => spherical,
                "venting.active" => venting,
                "output.output_dir" => tmpdir,
                "output.savematstep" => 99999,
            )
            cfg = override_config(
                load_config(
                    joinpath(@__DIR__, "..", "configs", "hydrothermal_benchmark.toml")
                ),
                overrides,
            )
            st, cd, ws, _, _ = init_simulation(cfg; output_path=tmpdir)
            Erebus.prepare_step_ambient!(st, cd, cfg, ws)
            if spherical
                st.accumulators.xcenter = 0.43 * cd.xsize
                st.accumulators.ycenter = 0.57 * cd.ysize
            end
            for m in 1:length(st.markers)
                st.markers.core.tm[m] != 3 && (st.markers.core.tkm[m] = 350.0)
            end
            Erebus.radiogenic_heating!(st, cd, cfg)
            Erebus.snapshot_radiogenic_step_start!(ws, st, cfg)
            Erebus.interpolate_markers_to_grid!(
                st,
                cd,
                cfg;
                p2m_workspace=ws.p2m,
                thread_buffers=ws.thread_buffers,
                interp_arrays=ws.interp_arrays,
            )
            Erebus.solve_gravity!(st, cd, cfg; F_grav=ws.F_grav, RP=ws.RP, SP=ws.SP)
            Erebus.apply_surface_radiation!(st, cd, cfg)
            Erebus.snapshot_step_start_inventories!(ws, st, cfg)
            Erebus.solve_stokes_darcy!(st, cd, cfg, ws; titer=1, dt_step_initial=st.dt)
            Erebus.update_step_start_pressures!(st)
            st.timestep = 2
            st.dt = 5.0e4
            g = st.grids
            for j in axes(g.TEN, 2), i in axes(g.TEN, 1)
                g.TEN[i, j] = 4.0e4 + 5.0e3 * sin(0.7 * i + 0.4 * j)
            end
            fill!(g.COH, 2.0e5)
            # Create smooth interior overpressures spanning active and intact faces.
            for j in 3:(cd.Nx - 1), i in 3:(cd.Ny - 1)
                g.pr[i, j] = 1.0e6 + 1.0e4 * i - 5.0e3 * j
                if 4 <= i <= 7 && 4 <= j <= 7
                    g.pf[i, j] = g.pr[i, j] + 1.8 * g.TEN[i, j] + 1.0e4 * cos(0.5 * i)
                else
                    g.pf[i, j] = g.pr[i, j] - 1.5e5
                end
            end
            g.pr0 .= g.pr
            g.pf0 .= g.pf
            ws.hydromech.pr_presolve .= g.pr
            ws.hydromech.pf_presolve .= g.pf
            Erebus._evaluate_raw_hf_resistances!(ws, g, cfg)
            copyto!(ws.hydromech.rx_eff, ws.hydromech.rx_raw)
            copyto!(ws.hydromech.ry_eff, ws.hydromech.ry_raw)
            cb_s = cfg.poroelasticity.betasolid
            cb_f = cfg.poroelasticity.betafluid
            L0 = Erebus._assemble_hm_for_hf_newton!(st, cd, cfg, ws, cb_s, cb_f, nothing)
            ws.hydromech_cache = Erebus._solve_direct_lse!(
                ws.S, L0, ws.R, ws.hydromech_cache, cfg.solver, :hydromech
            )
            Erebus._unpack_hydromechanical_solution!(st, cd, cfg, ws)
            # Re-impose smooth overpressure patch directly in u so active faces sit far from x=0.
            dof = ws.hydromech.dof_per_node
            pf_off = dof == 4 ? 4 : 6
            for j in 3:(cd.Nx - 1), i in 3:(cd.Ny - 1)
                k = ((j - 1) * cd.Ny1 + (i - 1)) * dof
                if 4 <= i <= 7 && 4 <= j <= 7
                    ws.S[k + pf_off] =
                        ws.S[k + 3] +
                        (1.6 * g.TEN[i, j] + 8.0e3 * sin(0.6 * i + j)) / Erebus.Kcont
                end
            end
            if dof == 4
                Erebus.process_hydromechanical_4var_solution!(
                    ws.S, g.vx, g.vy, g.pr, g.pf; coords=cd
                )
            else
                Erebus.process_hydromechanical_solution!(
                    ws.S, g.vx, g.vy, g.pr, g.qxD, g.qyD, g.pf; coords=cd
                )
            end
            ws.hydromech.pr_presolve .= g.pr
            ws.hydromech.pf_presolve .= g.pf
            return st, cd, cfg, ws, cb_s, cb_f
        end

        """
            check_reduced_and_schur_fd!(st, cd, cfg, ws, cb_s, cb_f; dry_nodes=nothing, tol_j=1e-6, tol_rhs=1e-6)

        Verify the assembled hydrofracture Jacobian `L + J_hf` across all rows (including expected
        zero rows and separate x/y directional checks) and the coupled Schur RHS `-F_z * dz_raw`
        against independent central finite differences. Mutates workspace assembly buffers.

        # Arguments
        - `st`, `cd`, `cfg`, `ws`: simulation state, coordinates, config, and workspaces
        - `cb_s`, `cb_f`: solid and fluid compressibilities [1/Pa]
        - `dry_nodes`: optional dry-node mask
        - `tol_j`, `tol_rhs`: relative error tolerances for Jacobian and Schur RHS checks

        # Returns
        - `SparseMatrixCSC{Float64,Int64}`: assembled `J_hf`
        """
        function check_reduced_and_schur_fd!(
            st, cd, cfg, ws, cb_s, cb_f; dry_nodes=nothing, tol_j=1.0e-6, tol_rhs=1.0e-6
        )
            g = st.grids
            hm = ws.hydromech
            dof = hm.dof_per_node
            u = copy(ws.S)
            n_u = length(u)
            if dof == 4
                Erebus.process_hydromechanical_4var_solution!(
                    u, g.vx, g.vy, g.pr, g.pf; coords=cd
                )
            else
                Erebus.process_hydromechanical_solution!(
                    u, g.vx, g.vy, g.pr, g.qxD, g.qyD, g.pf; coords=cd
                )
            end
            Erebus._evaluate_raw_hf_resistances!(ws, g, cfg)
            copyto!(hm.rx_eff, hm.rx_raw)
            copyto!(hm.ry_eff, hm.ry_raw)
            L0 = copy(
                Erebus._assemble_hm_for_hf_newton!(st, cd, cfg, ws, cb_s, cb_f, dry_nodes)
            )
            R0 = copy(ws.R)
            r0 = L0 * u .- R0
            row_s = Erebus._hf_newton_row_scales(L0, u, R0; dof_stride=dof)
            rhs_buf = zeros(n_u)
            dz_x = zeros(size(g.RX))
            dz_y = zeros(size(g.RY))
            dl_x = zeros(size(g.RX))
            dl_y = zeros(size(g.RY))
            J_hf = Erebus._assemble_hf_jacobian_and_rhs!(
                rhs_buf,
                dz_x,
                dz_y,
                dl_x,
                dl_y,
                u,
                r0,
                st,
                cd,
                cfg,
                ws;
                dry_nodes=dry_nodes,
                include_dz_rhs=false,
            )

            # Dimensionally scaled pressure perturbation v (in S-units).
            v = zeros(n_u)
            pf_off = dof == 4 ? 4 : 6
            for k in 0:dof:(n_u - dof)
                v[k + 3] = (1.0e3 * sin(0.37 * (k + 1))) / Erebus.Kcont
                v[k + pf_off] = (1.0e3 * cos(0.53 * (k + 1))) / Erebus.Kcont
            end
            h_fd = 1.0e-4

            function eval_H!(u_vec)
                if dof == 4
                    Erebus.process_hydromechanical_4var_solution!(
                        u_vec, g.vx, g.vy, g.pr, g.pf; coords=cd
                    )
                else
                    Erebus.process_hydromechanical_solution!(
                        u_vec, g.vx, g.vy, g.pr, g.qxD, g.qyD, g.pf; coords=cd
                    )
                end
                Erebus._evaluate_raw_hf_resistances!(ws, g, cfg)
                copyto!(hm.rx_eff, hm.rx_raw)
                copyto!(hm.ry_eff, hm.ry_raw)
                Lt = Erebus._assemble_hm_for_hf_newton!(
                    st, cd, cfg, ws, cb_s, cb_f, dry_nodes
                )
                return Lt * u_vec .- ws.R
            end

            Hp = eval_H!(u .+ h_fd .* v)
            Hm = eval_H!(u .- h_fd .* v)
            jv_fd = (Hp .- Hm) ./ (2.0 * h_fd)
            jv_an = (L0 + J_hf) * v
            jv_noJ = L0 * v
            # Compare ALL rows (including expected zeros) using independent FD coupling rows.
            fd_diff = abs.(jv_fd .- jv_noJ) ./ row_s
            fd_coupled = findall(x -> x > 1.0e-12, fd_diff)
            @test length(fd_coupled) >= 4
            err_all = norm((jv_an .- jv_fd) ./ row_s) / max(norm(jv_fd ./ row_s), 1.0e-30)
            err_an =
                norm((jv_an[fd_coupled] .- jv_fd[fd_coupled]) ./ row_s[fd_coupled]) /
                max(norm(jv_fd[fd_coupled] ./ row_s[fd_coupled]), 1.0e-30)
            err_noJ =
                norm((jv_noJ[fd_coupled] .- jv_fd[fd_coupled]) ./ row_s[fd_coupled]) /
                max(norm(jv_fd[fd_coupled] ./ row_s[fd_coupled]), 1.0e-30)
            @test err_all < tol_j
            @test err_an < tol_j
            @test err_an < 1.0e-4 * err_noJ
            @test 1.0e-3 < err_noJ < 1.0e6
            if dof == 6
                qx_rows = [r for r in fd_coupled if mod(r - 1, 6) == 3]
                qy_rows = [r for r in fd_coupled if mod(r - 1, 6) == 4]
                @test length(qx_rows) >= 2 && length(qy_rows) >= 2
                @test any(r -> !iszero(norm(Vector(J_hf[r, :]))), qx_rows)
                @test any(r -> !iszero(norm(Vector(J_hf[r, :]))), qy_rows)
            else
                @test any(x -> x > 0.0, dl_x) && any(x -> x > 0.0, dl_y)
            end

            # Schur RHS FD test at deliberately inconsistent (u, z) using independent dz_ref.
            if dof == 4
                Erebus.process_hydromechanical_4var_solution!(
                    u, g.vx, g.vy, g.pr, g.pf; coords=cd
                )
            else
                Erebus.process_hydromechanical_solution!(
                    u, g.vx, g.vy, g.pr, g.qxD, g.qyD, g.pf; coords=cd
                )
            end
            Erebus._evaluate_raw_hf_resistances!(ws, g, cfg)
            r_floor = cfg.poroelasticity.rx_floor_prefactor / cfg.poroelasticity.k_frac_max
            rx_raw_ref = copy(hm.rx_raw)
            ry_raw_ref = copy(hm.ry_raw)
            rx_base = copy(rx_raw_ref)
            ry_base = copy(ry_raw_ref)
            ix, jx, iy, jy = Erebus.active_darcy_face_ranges(cd.Ny1, cd.Nx1)
            dz_ref_x = zeros(size(g.RX))
            dz_ref_y = zeros(size(g.RY))
            for j in jx, i in ix
                Erebus._dry_face(dry_nodes, i, j, i, j + 1) && continue
                rx_base[i, j] = clamp(
                    rx_base[i, j] * exp(0.25 * sin(0.4 * i + 0.3 * j)),
                    r_floor,
                    max(g.RX[i, j], r_floor),
                )
                dz_ref_x[i, j] = log(rx_raw_ref[i, j] / rx_base[i, j])
            end
            for j in jy, i in iy
                Erebus._dry_face(dry_nodes, i, j, i + 1, j) && continue
                ry_base[i, j] = clamp(
                    ry_base[i, j] * exp(0.25 * cos(0.3 * i + 0.5 * j)),
                    r_floor,
                    max(g.RY[i, j], r_floor),
                )
                dz_ref_y[i, j] = log(ry_raw_ref[i, j] / ry_base[i, j])
            end
            copyto!(hm.rx_eff, rx_base)
            copyto!(hm.ry_eff, ry_base)
            Lz = copy(
                Erebus._assemble_hm_for_hf_newton!(st, cd, cfg, ws, cb_s, cb_f, dry_nodes)
            )
            Rz = copy(ws.R)
            r_Fz = Lz * u .- Rz
            Erebus._assemble_hf_jacobian_and_rhs!(
                rhs_buf,
                dz_x,
                dz_y,
                dl_x,
                dl_y,
                u,
                r_Fz,
                st,
                cd,
                cfg,
                ws;
                dry_nodes=dry_nodes,
                include_dz_rhs=true,
            )
            @test isapprox(dz_x, dz_ref_x; rtol=1.0e-12, atol=1.0e-12)
            @test isapprox(dz_y, dz_ref_y; rtol=1.0e-12, atol=1.0e-12)
            corr_an = rhs_buf .+ r_Fz
            hz = 1.0e-5
            @. hm.rx_eff = rx_base * exp(hz * dz_ref_x)
            @. hm.ry_eff = ry_base * exp(hz * dz_ref_y)
            Lpz = Erebus._assemble_hm_for_hf_newton!(st, cd, cfg, ws, cb_s, cb_f, dry_nodes)
            Fpz = Lpz * u .- ws.R
            @. hm.rx_eff = rx_base * exp(-hz * dz_ref_x)
            @. hm.ry_eff = ry_base * exp(-hz * dz_ref_y)
            Lmz = Erebus._assemble_hm_for_hf_newton!(st, cd, cfg, ws, cb_s, cb_f, dry_nodes)
            Fmz = Lmz * u .- ws.R
            corr_fd = -(Fpz .- Fmz) ./ (2.0 * hz)
            nz_rhs = findall(i -> abs(corr_fd[i]) / row_s[i] > 1.0e-12, 1:n_u)
            @test length(nz_rhs) >= 4
            err_rhs_all =
                norm((corr_an .- corr_fd) ./ row_s) / max(norm(corr_fd ./ row_s), 1.0e-30)
            err_rhs =
                norm((corr_an[nz_rhs] .- corr_fd[nz_rhs]) ./ row_s[nz_rhs]) /
                max(norm(corr_fd[nz_rhs] ./ row_s[nz_rhs]), 1.0e-30)
            err_rhs_flip =
                norm((-corr_an[nz_rhs] .- corr_fd[nz_rhs]) ./ row_s[nz_rhs]) /
                max(norm(corr_fd[nz_rhs] ./ row_s[nz_rhs]), 1.0e-30)
            @test err_rhs_all < tol_rhs
            @test err_rhs < tol_rhs
            @test err_rhs < 1.0e-4 * err_rhs_flip
            return J_hf
        end

        for (elim_t, sph_t, nx_t, ny_t) in (
            (true, false, 11, 11),
            (true, true, 13, 11),
            (false, false, 11, 11),
            (false, true, 13, 11),
        )
            st, cd, cfg, ws, cb_s, cb_f = build_jacobian_fixture(;
                darcy_elim=elim_t, spherical=sph_t, Nx=nx_t, Ny=ny_t
            )
            check_reduced_and_schur_fd!(st, cd, cfg, ws, cb_s, cb_f)
        end

        # Mixed dry_nodes mask: dry faces give zero Jacobian, zero dz/dl, zero 4-var/6-var flux,
        # and dry-face resistance perturbations do not affect candidate verification.
        for elim_d in (true, false)
            st, cd, cfg, ws, cb_s, cb_f = build_jacobian_fixture(;
                darcy_elim=elim_d, spherical=false
            )
            dry_mask = falses(cd.Ny1, cd.Nx1)
            dry_mask[5, 5] = true
            J_dry = check_reduced_and_schur_fd!(
                st, cd, cfg, ws, cb_s, cb_f; dry_nodes=dry_mask
            )
            dof_d = ws.hydromech.dof_per_node
            k55 = ((5 - 1) * cd.Ny1 + (5 - 1)) * dof_d
            if dof_d == 4
                @test iszero(norm(Vector(J_dry[k55 + 4, :])))
            else
                @test iszero(norm(Vector(J_dry[k55 + 4, :])))
                @test iszero(norm(Vector(J_dry[k55 + 5, :])))
            end
            # Candidate verification with mixed dry_nodes zeros dry-interface fluxes and ignores dry resistance.
            ix_d, jx_d, iy_d, jy_d = Erebus.active_darcy_face_ranges(cd.Ny1, cd.Nx1)
            ctx_d = (;
                state=st,
                coords=cd,
                cfg=cfg,
                ws=ws,
                cb_s=cb_s,
                cb_f=cb_f,
                dry_nodes=dry_mask,
                r_floor=cfg.poroelasticity.rx_floor_prefactor /
                        cfg.poroelasticity.k_frac_max,
                hf_tol=0.05,
                ix=ix_d,
                jx=jx_d,
                iy=iy_d,
                jy=jy_d,
                temp_caches=nothing,
            )
            vref_d = Ref{Any}(nothing)
            rx_d = copy(st.grids.RX)
            ry_d = copy(st.grids.RY)
            rx_d[5, 4] = 1.0e-50
            ry_d[5, 5] = 1.0e-50
            try
                _, d_dry1 = Erebus._hf_newton_verify_candidate!(ctx_d, rx_d, ry_d, vref_d)
                @test iszero(st.grids.qxD[5, 4]) && iszero(st.grids.qxD[5, 5])
                @test iszero(st.grids.qyD[4, 5]) && iszero(st.grids.qyD[5, 5])
                @test isfinite(d_dry1)
                @test Erebus._hf_fields_finite(
                    st.grids, ws.hydromech, 0.0; dry_nodes=ctx_d.dry_nodes
                )
                # Non-finite resistance on a masked dry face is rejected to protect Darcy heating.
                ry_d[5, 5] = NaN
                ok_dry_nan, _ = Erebus._hf_newton_verify_candidate!(
                    ctx_d, rx_d, ry_d, vref_d
                )
                @test !ok_dry_nan
                rx_d[5, 4] = st.grids.RX[5, 4]
                ry_d[5, 5] = st.grids.RY[5, 5]
                _, d_dry2 = Erebus._hf_newton_verify_candidate!(ctx_d, rx_d, ry_d, vref_d)
                @test isapprox(d_dry1, d_dry2; rtol=1.0e-12, atol=1.0e-12)
                # Mixed dry mask Schur-Newton reduces a measurable wet-face mismatch.
                rx_dm_in = copy(st.grids.RX)
                ry_dm_in = copy(st.grids.RY)
                d_dm_before = Erebus._hf_newton_dlnR(
                    ws.hydromech.rx_raw, ws.hydromech.ry_raw, rx_dm_in, ry_dm_in, ctx_d
                )
                @test 0.1 < d_dm_before < 50.0
                u_dm = copy(ws.S)
                bufs_dm = (;
                    r=zeros(length(u_dm)),
                    r_t=zeros(length(u_dm)),
                    u_t=zeros(length(u_dm)),
                    rhs=zeros(length(u_dm)),
                    du=zeros(length(u_dm)),
                    rx_t=copy(rx_dm_in),
                    ry_t=copy(ry_dm_in),
                    dz_raw_x=zeros(size(rx_dm_in)),
                    dz_raw_y=zeros(size(ry_dm_in)),
                    dl_x=zeros(size(rx_dm_in)),
                    dl_y=zeros(size(ry_dm_in)),
                    dz_step_x=zeros(size(rx_dm_in)),
                    dz_step_y=zeros(size(ry_dm_in)),
                )
                nref_d = Ref{Any}(nothing)
                try
                    rx_sd, ry_sd = Erebus._hf_newton_schur!(
                        u_dm, rx_dm_in, ry_dm_in, ctx_d, bufs_dm, nref_d; max_it=8
                    )
                    _, d_dm_after = Erebus._hf_newton_verify_candidate!(
                        ctx_d, rx_sd, ry_sd, vref_d
                    )
                    @test Erebus._hf_resistances_valid(rx_sd, ry_sd, ctx_d)
                    @test all(isfinite, u_dm)
                    @test d_dm_after < d_dm_before
                finally
                    nref_d[] !== nothing && Erebus._release_direct_solver_cache!(nref_d[])
                end
            finally
                vref_d[] !== nothing && Erebus._release_direct_solver_cache!(vref_d[])
            end
        end

        # Frozen venting invariance for both 4-var and 6-var formulations.
        for elim_v in (true, false)
            st_v, cd_v, cfg_v, ws_v, cb_sv, cb_fv = build_jacobian_fixture(;
                darcy_elim=elim_v, spherical=false, venting=true
            )
            fill!(st_v.grids.PHI, 0.25)
            st_v.grids.pf .= st_v.grids.pr .+ 2.0e5
            # Vents of each state, whose rows the Jacobian must hold
            vents = ws_v.hydromech.vents
            fill!(vents.pores, 0.1)
            set_vent_rates!(st_v, cd_v, cfg_v; vents)
            open = findall(>(0.0), st_v.grids.S_vent_grid)
            @test length(open) > 5
            vents.state[open] .= Int8.(mod.(eachindex(open), 3))
            elim_v && check_reduced_and_schur_fd!(
                st_v, cd_v, cfg_v, ws_v, cb_sv, cb_fv; tol_j=1.0e-5
            )
            function newton_system()
                L = Erebus._assemble_hm_for_hf_newton!(
                    st_v, cd_v, cfg_v, ws_v, cb_sv, cb_fv, nothing
                )
                return copy(L.nzval), copy(ws_v.R)
            end
            L_v1, R_v1 = newton_system()
            st_v.grids.pr .= 0.0
            st_v.grids.pf .= 0.0
            L_v2, R_v2 = newton_system()
            @test isequal(L_v2, L_v1) && isequal(R_v2, R_v1)
            fill!(vents.state, Erebus.VENT_CLOSED)
            L_v3, R_v3 = newton_system()
            @test !isequal(L_v3, L_v1) && !isequal(R_v3, R_v1)
        end
    end

    @testset "Monolithic Three-Stage Newton Convergence, Rollback, and Loop Contracts" begin
        """
            build_stiff_newton_state(; darcy_elim=true, yerrmax=100.0, max_plastic_iterations=200, venting=false, k_frac_max=1e-9)

        Construct an isolated hydrofracture-dominated timestep-2 state with open interior faces
        and finite overpressure forcing for monolithic Newton solver and loop contract tests.

        # Arguments
        - `darcy_elim`: `true` for 4-variable condensed system, `false` for 6-variable full system
        - `yerrmax`: RMS yield-stress convergence threshold [Pa]
        - `max_plastic_iterations`: plastic iteration cap
        - `venting`: enable surface venting
        - `k_frac_max`: maximum hydrofractured permeability ceiling [m^2]

        # Returns
        - Tuple `(st, cd, cfg, ws, cb_s, cb_f)` in an isolated temporary output directory
        """
        function build_stiff_newton_state(;
            darcy_elim::Bool=true,
            yerrmax::Float64=100.0,
            max_plastic_iterations::Int=200,
            venting::Bool=false,
            k_frac_max::Float64=1.0e-9,
            kappa_frac::Float64=1000.0,
        )
            tmpdir = mktempdir()
            cfg = override_config(
                load_config(
                    joinpath(@__DIR__, "..", "configs", "hydrothermal_benchmark.toml")
                ),
                Dict{String,Any}(
                    "grid.Nx" => 9,
                    "grid.Ny" => 9,
                    "solver.darcy_elimination" => darcy_elim,
                    "solver.max_plastic_iterations" => max_plastic_iterations,
                    "solver.anderson_depth" => 5,
                    "solver.yerrmax" => yerrmax,
                    "poroelasticity.hydrofracture" => true,
                    "poroelasticity.theta_frac" => 1.0,
                    "poroelasticity.kappa_frac" => kappa_frac,
                    "poroelasticity.k_frac_max" => k_frac_max,
                    "venting.active" => venting,
                    "output.output_dir" => tmpdir,
                    "output.savematstep" => 99999,
                ),
            )
            st, cd, ws, _, _ = init_simulation(cfg; output_path=tmpdir)
            Erebus.prepare_step_ambient!(st, cd, cfg, ws)
            for m in 1:length(st.markers)
                st.markers.core.tm[m] != 3 && (st.markers.core.tkm[m] = 350.0)
            end
            Erebus.radiogenic_heating!(st, cd, cfg)
            Erebus.snapshot_radiogenic_step_start!(ws, st, cfg)
            Erebus.interpolate_markers_to_grid!(
                st,
                cd,
                cfg;
                p2m_workspace=ws.p2m,
                thread_buffers=ws.thread_buffers,
                interp_arrays=ws.interp_arrays,
            )
            average_rock_and_air!(st, cd)
            Erebus.solve_gravity!(st, cd, cfg; F_grav=ws.F_grav, RP=ws.RP, SP=ws.SP)
            Erebus.apply_surface_radiation!(st, cd, cfg)
            Erebus.snapshot_step_start_inventories!(ws, st, cfg)
            Erebus.solve_stokes_darcy!(st, cd, cfg, ws; titer=1, dt_step_initial=st.dt)
            Erebus.update_step_start_pressures!(st)
            st.timestep = 2
            st.dt = 8.0e4
            g = st.grids
            fill!(g.TEN, 5.0e4)
            fill!(g.COH, 2.0e5)
            for i in 4:6, j in 4:6
                g.pf0[i, j] = g.pr0[i, j] + 5.0e4 + 4.0e5
            end
            g.pf .= g.pf0
            g.pr .= g.pr0
            copyto!(ws.hydromech.rx_eff, g.RX)
            copyto!(ws.hydromech.ry_eff, g.RY)
            cb_s = cfg.poroelasticity.betasolid
            cb_f = cfg.poroelasticity.betafluid
            Erebus.assemble_and_solve_hydromechanical!(
                st,
                cd,
                cfg,
                ws;
                titer=1,
                iplast=1,
                cur_betasolid=cb_s,
                cur_betafluid=cb_f,
                use_precomputed_r_eff=true,
            )
            Erebus._unpack_hydromechanical_solution!(st, cd, cfg, ws)
            Erebus._evaluate_raw_hf_resistances!(ws, g, cfg)
            return st, cd, cfg, ws, cb_s, cb_f
        end

        """
            assert_verified_newton_solution!(st, cd, cfg, ws, cbs, cbf, hf_tol)

        Independently verify a converged monolithic Newton state: resistance residual `< hf_tol`,
        row-scaled LSE residual `< 1.0e-8`, constitutive floor/ceiling resistance bounds, nonzero
        Darcy fluxes in both coordinate directions, positive Darcy dissipation on x and y faces,
        and Darcy momentum balance `r_eff * qD == rho_f * g - grad P_f`.

        # Arguments
        - `st`, `cd`, `cfg`, `ws`: simulation state, coordinates, config, and workspaces
        - `cbs`, `cbf`: solid and fluid compressibilities [1/Pa]
        - `hf_tol`: log-resistance convergence tolerance [-]

        # Returns
        - `nothing`
        """
        function assert_verified_newton_solution!(st, cd, cfg, ws, cbs, cbf, hf_tol)
            g = st.grids
            hm = ws.hydromech
            Erebus._evaluate_raw_hf_resistances!(ws, g, cfg)
            d_fin = Erebus.hydrofracture_resistance_residual(
                hm.rx_raw, hm.ry_raw, hm.rx_eff, hm.ry_eff, g.RX, g.RY
            )
            @test d_fin < hf_tol
            L_v = Erebus._assemble_hm_for_hf_newton!(st, cd, cfg, ws, cbs, cbf, nothing)
            lse_res = Erebus._relative_lse_residual(
                L_v, ws.S, ws.R; dof_stride=hm.dof_per_node
            )
            @test lse_res < 1.0e-8
            r_floor = cfg.poroelasticity.rx_floor_prefactor / cfg.poroelasticity.k_frac_max
            ix, jx, iy, jy = Erebus.active_darcy_face_ranges(cd.Ny1, cd.Nx1)
            ctx_chk = (;
                state=st,
                coords=cd,
                cfg=cfg,
                ws=ws,
                cb_s=cbs,
                cb_f=cbf,
                dry_nodes=nothing,
                r_floor=r_floor,
                hf_tol=hf_tol,
                ix=ix,
                jx=jx,
                iy=iy,
                jy=jy,
                temp_caches=nothing,
            )
            @test Erebus._hf_resistances_valid(hm.rx_eff, hm.ry_eff, ctx_chk)
            min_diss_x = Inf
            min_diss_y = Inf
            max_qx = 0.0
            max_qy = 0.0
            max_darcy_err = 0.0
            for j in jx, i in ix
                fx = g.RHOFX[i, j] * g.gx[i, j] - (g.pf[i, j + 1] - g.pf[i, j]) / cd.dx
                qx = g.qxD[i, j]
                min_diss_x = min(min_diss_x, qx * fx)
                max_qx = max(max_qx, abs(qx))
                max_darcy_err = max(
                    max_darcy_err, abs(hm.rx_eff[i, j] * qx - fx) / max(abs(fx), 1.0)
                )
            end
            for j in jy, i in iy
                fy = g.RHOFY[i, j] * g.gy[i, j] - (g.pf[i + 1, j] - g.pf[i, j]) / cd.dy
                qy = g.qyD[i, j]
                min_diss_y = min(min_diss_y, qy * fy)
                max_qy = max(max_qy, abs(qy))
                max_darcy_err = max(
                    max_darcy_err, abs(hm.ry_eff[i, j] * qy - fy) / max(abs(fy), 1.0)
                )
            end
            @test min_diss_x >= -1.0e-18 && min_diss_y >= -1.0e-18
            @test 1.0e-15 < max_qx < 1.0e3 && 1.0e-15 < max_qy < 1.0e3
            @test max_darcy_err < 1.0e-6
            return nothing
        end

        for elim_c in (true, false)
            # Direct-only (:s1), pure Schur-only (:s2 with polish disabled), pure adaptive (:s3).
            st1, cd1, cfg1, ws1, cbs1, cbf1 = build_stiff_newton_state(; darcy_elim=elim_c)
            d_init = Erebus.hydrofracture_resistance_residual(
                ws1.hydromech.rx_raw,
                ws1.hydromech.ry_raw,
                ws1.hydromech.rx_eff,
                ws1.hydromech.ry_eff,
                st1.grids.RX,
                st1.grids.RY,
            )
            @test 0.5 < d_init < 50.0
            hm_cache_before = ws1.hydromech_cache
            ok1, stg1 = Erebus._solve_monolithic_hf_newton!(
                st1, cd1, cfg1, ws1, cbs1, cbf1; hf_tol=1.0e-5, allow_heavy=false
            )
            @test ok1 && stg1 === :s1
            @test ws1.hydromech_cache === hm_cache_before
            assert_verified_newton_solution!(st1, cd1, cfg1, ws1, cbs1, cbf1, 1.0e-5)

            # Pure Schur-only (direct polish and adaptive disabled) converges strictly via Schur.
            st2, cd2, cfg2, ws2, cbs2, cbf2 = build_stiff_newton_state(;
                darcy_elim=elim_c, kappa_frac=2.0
            )
            d_init2 = Erebus.hydrofracture_resistance_residual(
                ws2.hydromech.rx_raw,
                ws2.hydromech.ry_raw,
                ws2.hydromech.rx_eff,
                ws2.hydromech.ry_eff,
                st2.grids.RX,
                st2.grids.RY,
            )
            @test 0.5 < d_init2 < 20.0
            ok2, stg2 = Erebus._solve_monolithic_hf_newton!(
                st2,
                cd2,
                cfg2,
                ws2,
                cbs2,
                cbf2;
                hf_tol=0.05,
                allow_heavy=true,
                max_direct_iters=0,
                max_direct_polish=0,
                adaptive_bursts=0,
            )
            @test ok2 && stg2 === :s2
            assert_verified_newton_solution!(st2, cd2, cfg2, ws2, cbs2, cbf2, 0.05)

            # Pure adaptive-only (direct and Schur polish disabled) + end-of-burst verification.
            st3, cd3, cfg3, ws3, cbs3, cbf3 = build_stiff_newton_state(; darcy_elim=elim_c)
            hf_relax_before = copy(ws3.hf_relax.beta)
            ok3, stg3 = Erebus._solve_monolithic_hf_newton!(
                st3,
                cd3,
                cfg3,
                ws3,
                cbs3,
                cbf3;
                hf_tol=0.05,
                allow_heavy=true,
                max_direct_iters=0,
                max_schur_iters=0,
                max_direct_polish=0,
                max_schur_polish=0,
            )
            @test ok3 && stg3 === :s3
            @test isequal(ws3.hf_relax.beta, hf_relax_before)
            assert_verified_newton_solution!(st3, cd3, cfg3, ws3, cbs3, cbf3, 0.05)

            # Adaptive burst >= 2 Schur polish and exhausted-burst failure coverage.
            st3p, cd3p, cfg3p, ws3p, cbs3p, cbf3p = build_stiff_newton_state(;
                darcy_elim=elim_c, kappa_frac=5.0
            )
            ok3p, stg3p = Erebus._solve_monolithic_hf_newton!(
                st3p,
                cd3p,
                cfg3p,
                ws3p,
                cbs3p,
                cbf3p;
                hf_tol=1.0e-5,
                allow_heavy=true,
                max_direct_iters=0,
                max_schur_iters=0,
                adaptive_bursts=2,
                adaptive_burst_len=3,
                max_direct_polish=0,
                max_schur_polish=10,
            )
            @test ok3p && stg3p === :s3
            assert_verified_newton_solution!(st3p, cd3p, cfg3p, ws3p, cbs3p, cbf3p, 1.0e-5)

            st3f, cd3f, cfg3f, ws3f, cbs3f, cbf3f = build_stiff_newton_state(;
                darcy_elim=elim_c
            )
            ok3f, stg3f = Erebus._solve_monolithic_hf_newton!(
                st3f,
                cd3f,
                cfg3f,
                ws3f,
                cbs3f,
                cbf3f;
                hf_tol=0.0,
                allow_heavy=true,
                max_direct_iters=0,
                max_schur_iters=0,
                adaptive_bursts=2,
                adaptive_burst_len=1,
                max_direct_polish=1,
                max_schur_polish=1,
            )
            @test !ok3f && stg3f === :fail

            # Atomic rollback with active venting and cold uninitialized matrix workspace.
            str, cdr, cfgr, wsr, cbsr, cbfr = build_stiff_newton_state(;
                darcy_elim=elim_c, venting=true
            )
            fill!(str.grids.PHI, 0.25)
            wsr.hydromech.pr_presolve .= str.grids.pr
            wsr.hydromech.pf_presolve .= str.grids.pr .+ 2.0e5
            Erebus._assemble_hm_for_hf_newton!(str, cdr, cfgr, wsr, cbsr, cbfr, nothing)
            @test any(s -> s > 0.0, str.grids.S_vent_grid)
            # Seed a distinct initial venting sink and reset matrix workspace to uninitialized.
            str.grids.S_vent_grid .*= 2.0
            n_dof_r = length(wsr.S)
            wsr.hydromech.L = Erebus.ExtendableSparseMatrix(n_dof_r, n_dof_r)
            wsr.hydromech.is_initialized = false
            wsr.hydromech.pattern_sig = UInt64(0)
            S_b = copy(wsr.S)
            R_b = copy(wsr.R)
            rxe_b = copy(wsr.hydromech.rx_eff)
            rye_b = copy(wsr.hydromech.ry_eff)
            rxr_b = copy(wsr.hydromech.rx_raw)
            ryr_b = copy(wsr.hydromech.ry_raw)
            vx_b = copy(str.grids.vx)
            vy_b = copy(str.grids.vy)
            pr_b = copy(str.grids.pr)
            pf_b = copy(str.grids.pf)
            qx_b = copy(str.grids.qxD)
            qy_b = copy(str.grids.qyD)
            sv_b = copy(str.grids.S_vent_grid)
            cache_b = wsr.hydromech_cache
            ok_rb, stg_rb = Erebus._solve_monolithic_hf_newton!(
                str,
                cdr,
                cfgr,
                wsr,
                cbsr,
                cbfr;
                hf_tol=0.0,
                allow_heavy=false,
                max_direct_iters=1,
            )
            @test !ok_rb && stg_rb === :fail
            @test wsr.hydromech.is_initialized == false
            @test isempty(wsr.hydromech.L.cscmatrix.nzval)
            @test wsr.hydromech.pattern_sig == UInt64(0)
            @test isequal(wsr.S, S_b) && isequal(wsr.R, R_b)
            @test isequal(wsr.hydromech.rx_eff, rxe_b) &&
                isequal(wsr.hydromech.ry_eff, rye_b)
            @test isequal(wsr.hydromech.rx_raw, rxr_b) &&
                isequal(wsr.hydromech.ry_raw, ryr_b)
            @test isequal(str.grids.vx, vx_b) && isequal(str.grids.vy, vy_b)
            @test isequal(str.grids.pr, pr_b) && isequal(str.grids.pf, pf_b)
            @test isequal(str.grids.qxD, qx_b) && isequal(str.grids.qyD, qy_b)
            @test isequal(str.grids.S_vent_grid, sv_b)
            @test wsr.hydromech_cache === cache_b
        end

        # Constitutive permeability ceiling in Schur: accepted resistances never fall below r_min.
        st_c, cd_c, cfg_c, ws_c, cbs_c, cbf_c = build_stiff_newton_state(;
            darcy_elim=true, k_frac_max=2.0e-12
        )
        fill!(st_c.grids.RX, 1.0e9)
        fill!(st_c.grids.RY, 1.0e9)
        copyto!(ws_c.hydromech.rx_eff, st_c.grids.RX)
        copyto!(ws_c.hydromech.ry_eff, st_c.grids.RY)
        ok_c, stg_c = Erebus._solve_monolithic_hf_newton!(
            st_c,
            cd_c,
            cfg_c,
            ws_c,
            cbs_c,
            cbf_c;
            hf_tol=0.05,
            allow_heavy=true,
            max_direct_iters=0,
            max_direct_polish=0,
            adaptive_bursts=0,
        )
        @test ok_c && stg_c === :s2
        assert_verified_newton_solution!(st_c, cd_c, cfg_c, ws_c, cbs_c, cbf_c, 0.05)

        # Tight-tolerance pure Schur does not exit early at dz_inf < 1e-3 when hf_tol = 1e-8.
        st_tt, cd_tt, cfg_tt, ws_tt, cbs_tt, cbf_tt = build_stiff_newton_state(;
            darcy_elim=true, kappa_frac=1.0e-4
        )
        ok_tt, stg_tt = Erebus._solve_monolithic_hf_newton!(
            st_tt,
            cd_tt,
            cfg_tt,
            ws_tt,
            cbs_tt,
            cbf_tt;
            hf_tol=1.0e-8,
            allow_heavy=true,
            max_direct_iters=0,
            max_direct_polish=0,
            adaptive_bursts=0,
        )
        @test ok_tt && stg_tt === :s2
        assert_verified_newton_solution!(
            st_tt, cd_tt, cfg_tt, ws_tt, cbs_tt, cbf_tt, 1.0e-8
        )

        # Row equilibration floor, overflow/underflow norms, log-difference stability, and DimensionMismatch.
        L_tiny = sparse([1], [1], [1.0], 1, 1)
        rs_tiny = Erebus._hf_newton_row_scales(L_tiny, [1.0e-18], [0.0])
        @test isequal(rs_tiny[1], eps(Float64))
        rn_tiny, rinf_tiny = Erebus._hf_newton_norms([1.0e-18], rs_tiny)
        @test isapprox(rinf_tiny, 1.0e-18 / eps(Float64); rtol=1.0e-12)
        @test 1.0e-4 < rn_tiny < 1.0e-1
        rn_big, rinf_big = Erebus._hf_newton_norms([1.0e200, 1.0e200], [1.0, 1.0])
        @test isapprox(rn_big, sqrt(2.0) * 1.0e200; rtol=1.0e-12)
        @test isapprox(rinf_big, 1.0e200; rtol=1.0e-12)
        rn_sub, rinf_sub = Erebus._hf_newton_norms([1.0e-200, 1.0e-200], [1.0, 1.0])
        @test isapprox(rn_sub, sqrt(2.0) * 1.0e-200; rtol=1.0e-12)
        @test isapprox(rinf_sub, 1.0e-200; rtol=1.0e-12)
        @test_throws DimensionMismatch Erebus._hf_newton_row_scales(
            L_tiny, [1.0, 2.0], [1.0]
        )
        @test_throws DimensionMismatch Erebus._hf_newton_norms([1.0, 2.0], [1.0])
        rs_inf = Erebus._hf_newton_row_scales(L_tiny, [1.0], [Inf])
        @test isinf(rs_inf[1])
        rn_inf, rinf_inf = Erebus._hf_newton_norms([1.0], rs_inf)
        @test isinf(rn_inf) && isinf(rinf_inf)
        rn_nan_s, rinf_nan_s = Erebus._hf_newton_norms([1.0], [NaN])
        @test isinf(rn_nan_s) && isinf(rinf_nan_s)
        L_huge = sparse(1:4, 1:4, fill(1.0e308, 4), 4, 4)
        @test isinf(
            Erebus._relative_lse_residual(L_huge, ones(4), fill(9.0e307, 4); dof_stride=4)
        )

        # Recoverable solver errors vs arbitrary ErrorException, interrupts, and programming errors.
        @test Erebus._is_recoverable_hf_newton_error(SingularException(1))
        @test Erebus._is_recoverable_hf_newton_error(
            ErrorException("Direct UMFPACK solver produced non-finite solution")
        )
        @test Erebus._is_recoverable_hf_newton_error(
            ErrorException("Direct MKL PARDISO solver failed (phase22=-4)")
        )
        @test Erebus._is_recoverable_hf_newton_error(
            ErrorException("MKL pardiso_64 symbolic factorization (phase 11) failed")
        )
        @test !Erebus._is_recoverable_hf_newton_error(
            ErrorException("Direct UMFPACK solver internal invariant failed")
        )
        @test !Erebus._is_recoverable_hf_newton_error(ErrorException("broken invariant"))
        @test !Erebus._is_recoverable_hf_newton_error(InterruptException())
        @test !Erebus._is_recoverable_hf_newton_error(BoundsError())
        @test !Erebus._is_recoverable_hf_newton_error(MethodError(+, ()))

        # Resistance validation rejects negative/zero baseline, sub-floor, sub-ceiling, above-base, NaN.
        st_e, cd_e, cfg_e, ws_e, cbs_e, cbf_e = build_stiff_newton_state(;
            darcy_elim=true, k_frac_max=2.0e-12
        )
        fill!(st_e.grids.RX, 1.0e9)
        fill!(st_e.grids.RY, 1.0e9)
        ix_b, jx_b, iy_b, jy_b = Erebus.active_darcy_face_ranges(cd_e.Ny1, cd_e.Nx1)
        rf_b = cfg_e.poroelasticity.rx_floor_prefactor / cfg_e.poroelasticity.k_frac_max
        ctx_b = (;
            state=st_e,
            coords=cd_e,
            cfg=cfg_e,
            ws=ws_e,
            cb_s=cbs_e,
            cb_f=cbf_e,
            dry_nodes=nothing,
            r_floor=rf_b,
            hf_tol=0.05,
            ix=ix_b,
            jx=jx_b,
            iy=iy_b,
            jy=jy_b,
            temp_caches=nothing,
        )
        k0_b = Erebus._hf_kphim0_scalar(cfg_e.materials.kphim0)
        r_min_55 = Erebus._hf_face_min_resistance(
            st_e.grids.RX[5, 5],
            st_e.grids.PHIX[5, 5],
            rf_b,
            k0_b,
            Float64(cfg_e.thermodynamics.phim0),
            Float64(cfg_e.poroelasticity.phimin),
            Float64(cfg_e.poroelasticity.k_frac_max),
        )
        @test rf_b < r_min_55 < st_e.grids.RX[5, 5]
        rx_bad = copy(st_e.grids.RX)
        ry_bad = copy(st_e.grids.RY)
        @test Erebus._hf_resistances_valid(rx_bad, ry_bad, ctx_b)
        # Intermediate resistance strictly between r_floor and r_min is rejected and clamped cleanly.
        rx_bad[5, 5] = 0.5 * (rf_b + r_min_55)
        @test !Erebus._hf_resistances_valid(rx_bad, ry_bad, ctx_b)
        Erebus._clamp_hf_face_resistances!(rx_bad, ry_bad, ctx_b)
        @test isapprox(rx_bad[5, 5], r_min_55; rtol=1.0e-12)
        @test Erebus._hf_resistances_valid(rx_bad, ry_bad, ctx_b)
        # Non-finite or non-positive entries are not fabricated into r_min by clamping.
        rx_bad[5, 5] = -1.0
        Erebus._clamp_hf_face_resistances!(rx_bad, ry_bad, ctx_b)
        @test !Erebus._hf_resistances_valid(rx_bad, ry_bad, ctx_b)
        rx_bad[5, 5] = 0.0
        @test !Erebus._hf_resistances_valid(rx_bad, ry_bad, ctx_b)
        rx_bad[5, 5] = 0.5 * rf_b
        @test !Erebus._hf_resistances_valid(rx_bad, ry_bad, ctx_b)
        rx_bad[5, 5] = 1.01 * max(st_e.grids.RX[5, 5], rf_b)
        @test !Erebus._hf_resistances_valid(rx_bad, ry_bad, ctx_b)
        rx_bad[5, 5] = NaN
        @test !Erebus._hf_resistances_valid(rx_bad, ry_bad, ctx_b)
        rx_bad[5, 5] = st_e.grids.RX[5, 5]
        ry_bad[5, 5] = -1.0
        @test !Erebus._hf_resistances_valid(rx_bad, ry_bad, ctx_b)
        ry_bad[5, 5] = st_e.grids.RY[5, 5]
        # Log-difference handles extreme resistance ratios without quotient overflow.
        rx_ext_raw = copy(st_e.grids.RX)
        rx_ext_cur = copy(st_e.grids.RX)
        rx_ext_raw[5, 5] = 1.0e200
        rx_ext_cur[5, 5] = 1.0e-200
        d_ext = Erebus._hf_newton_dlnR(rx_ext_raw, ry_bad, rx_ext_cur, ry_bad, ctx_b)
        @test isapprox(d_ext, log(1.0e200) - log(1.0e-200); rtol=1.0e-12)
        rx_orig_55 = st_e.grids.RX[5, 5]
        st_e.grids.RX[5, 5] = -1.0e9
        @test !Erebus._hf_resistances_valid(rx_bad, ry_bad, ctx_b)
        @test isinf(Erebus._hf_newton_dlnR(rx_bad, ry_bad, rx_bad, ry_bad, ctx_b))
        st_e.grids.RX[5, 5] = rx_orig_55
        # Closed-form constitutive lower bound at phi_face = phim0 (kphi == k0): r_min = r_base * (k0 / k_frac_max).
        r_min_closed = 1.0e9 * (1.0e-13 / 2.0e-12)
        @test isapprox(
            Erebus._hf_face_min_resistance(
                1.0e9, 0.05, 5.0e6, 1.0e-13, 0.05, 1.0e-4, 2.0e-12
            ),
            r_min_closed;
            rtol=1.0e-14,
        )
        # Non-finite porosity/permeability never silently falls back to finite zero-k0 resistance;
        # zero k0 or zero effective porosity preserves the finite analytical limit.
        @test_throws DomainError Erebus.evaluate_hydrofracture_resistance(
            1.0e10, -2.0e5, 1.0e5, NaN
        )
        @test_throws DomainError Erebus.evaluate_hydrofracture_resistance(
            1.0e10, -2.0e5, 1.0e5, Inf
        )
        @test isnan(
            Erebus.evaluate_hydrofracture_resistance(1.0e10, -2.0e5, 1.0e5, 0.2; kphim0=Inf)
        )
        @test isnan(
            Erebus.evaluate_hydrofracture_resistance(1.0e10, -2.0e5, 1.0e5, 0.2; kphim0=NaN)
        )
        @test isnan(
            Erebus.evaluate_hydrofracture_resistance(
                1.0e10, -2.0e5, 1.0e5, 0.2; kphim0=[NaN, 1.0e-13]
            ),
        )
        @test_throws DomainError Erebus.evaluate_hydrofracture_resistance(
            1.0e10, -2.0e5, 1.0e5, 0.2; kphim0=NaN, ramp_width=-1.0
        )
        @test_throws DomainError Erebus.evaluate_hydrofracture_resistance(
            1.0e10, -2.0e5, 1.0e5, 0.2; kphim0=Inf, ramp_width=-1.0
        )
        @test_throws DomainError Erebus.evaluate_hydrofracture_resistance(
            1.0e10, -2.0e5, 1.0e5, 0.2; kphim0=0.0, phim0_val=0.0
        )
        @test_throws DomainError Erebus._hydrofracture_dlnr_dPeff(
            1.0e10, 0.0, 1.0e5, 0.2; kphim0=-1.0e-13
        )
        for bad_phi in (NaN, Inf, -Inf)
            @test isnan(
                Erebus._hf_effective_matrix_permeability(bad_phi, 0.0, 0.01, 1.0e-4)
            )
            @test isinf(
                Erebus._hf_face_min_resistance(
                    1.0e10, bad_phi, 100.0, 0.0, 0.01, 1.0e-4, 1.0e-9
                ),
            )
        end
        @test iszero(Erebus._hf_effective_matrix_permeability(0.01, 0.0, 1.0e-110, 1.0e-4))
        @test isapprox(
            Erebus._hf_face_min_resistance(
                1.0e10, 0.01, 100.0, 0.0, 1.0e-110, 1.0e-4, 1.0e-9
            ),
            100.0;
            rtol=1.0e-14,
        )
        @test isapprox(
            Erebus._hydrofracture_dlnr_dPeff(
                1.0e10, -2.0e5, 1.0e5, 0.01; kphim0=0.0, phim0_val=1.0e-110
            ),
            1.0e3 / (1.0e5 * (1.0 + 1.0e3));
            rtol=1.0e-12,
        )
        @test iszero(Erebus._hf_effective_matrix_permeability(0.0, 1.0e-13, 1.0e-310, 0.0))
        @test isapprox(
            Erebus.evaluate_hydrofracture_resistance(
                1.0e10,
                -2.0e5,
                1.0e5,
                0.0;
                kphim0=1.0e-13,
                phim0_val=1.0e-310,
                phimin_val=0.0,
            ),
            1.0e10 / (1.0 + 1.0e3);
            rtol=1.0e-14,
        )
        @test isapprox(
            Erebus._hf_face_min_resistance(
                1.0e10, 0.0, 100.0, 1.0e-13, 1.0e-310, 0.0, 1.0e-9
            ),
            100.0;
            rtol=1.0e-14,
        )
        @test isapprox(
            Erebus._hydrofracture_dlnr_dPeff(
                1.0e10,
                -2.0e5,
                1.0e5,
                0.0;
                kphim0=1.0e-13,
                phim0_val=1.0e-310,
                phimin_val=0.0,
            ),
            1.0e3 / (1.0e5 * (1.0 + 1.0e3));
            rtol=1.0e-12,
        )
        # Stable log-ratio matches BigFloat for adjacent floats and extreme ratios.
        r_adj = 9.113346821323758e8
        @test isapprox(
            Erebus._stable_log_ratio(prevfloat(r_adj), r_adj),
            Float64(log(big(prevfloat(r_adj)) / big(r_adj)));
            rtol=1.0e-12,
        )
        @test isapprox(
            Erebus._stable_log_ratio(1.0e200, 1.0e-200),
            log(1.0e200) - log(1.0e-200);
            rtol=1.0e-14,
        )
        # DimensionMismatch guard on mismatched resistance matrices.
        @test_throws DimensionMismatch Erebus._hf_resistances_valid(
            zeros(2, 2), ry_bad, ctx_b
        )
        @test_throws DimensionMismatch Erebus._clamp_hf_face_resistances!(
            zeros(2, 2), ry_bad, ctx_b
        )
        @test_throws DimensionMismatch Erebus._hf_newton_dlnR(
            zeros(2, 2), ry_bad, rx_bad, ry_bad, ctx_b
        )
        # Warm-start _start_hf_relax! projects finite positive sub-ceiling resistance up to r_min
        # and refuses to repair invalid (0.0 / NaN) warm-start resistances.
        ws_e.hydromech.rx_eff .= st_e.grids.RX
        ws_e.hydromech.ry_eff .= st_e.grids.RY
        ws_e.hydromech.rx_eff[5, 5] = 0.5 * (rf_b + r_min_55)
        Erebus._start_hf_relax!(ws_e, st_e, cfg_e; warm_hf=true)
        @test isapprox(ws_e.hydromech.rx_eff[5, 5], r_min_55; rtol=1.0e-12)
        ws_e.hydromech.rx_eff[5, 5] = NaN
        Erebus._start_hf_relax!(ws_e, st_e, cfg_e; warm_hf=true)
        @test isnan(ws_e.hydromech.rx_eff[5, 5])
        # Verify candidate rejects non-finite pf_presolve relative to a passing finite control.
        st_pf, cd_pf, cfg_pf, ws_pf, cbs_pf, cbf_pf = build_stiff_newton_state(;
            darcy_elim=true
        )
        ok_pf0, _ = Erebus._solve_monolithic_hf_newton!(
            st_pf, cd_pf, cfg_pf, ws_pf, cbs_pf, cbf_pf; hf_tol=0.05, allow_heavy=false
        )
        @test ok_pf0
        ix_p, jx_p, iy_p, jy_p = Erebus.active_darcy_face_ranges(cd_pf.Ny1, cd_pf.Nx1)
        ctx_pf = (;
            state=st_pf,
            coords=cd_pf,
            cfg=cfg_pf,
            ws=ws_pf,
            cb_s=cbs_pf,
            cb_f=cbf_pf,
            dry_nodes=nothing,
            r_floor=cfg_pf.poroelasticity.rx_floor_prefactor /
                    cfg_pf.poroelasticity.k_frac_max,
            hf_tol=0.05,
            ix=ix_p,
            jx=jx_p,
            iy=iy_p,
            jy=jy_p,
            temp_caches=nothing,
        )
        vref_nf = Ref{Any}(nothing)
        try
            ok_pf_ok, d_pf_ok = Erebus._hf_newton_verify_candidate!(
                ctx_pf, copy(ws_pf.hydromech.rx_eff), copy(ws_pf.hydromech.ry_eff), vref_nf
            )
            @test ok_pf_ok && d_pf_ok < 0.05
            pf_ps_bak = copy(ws_pf.hydromech.pf_presolve)
            ws_pf.hydromech.pf_presolve[5, 5] = NaN
            ok_pf_nf, d_pf_nf = Erebus._hf_newton_verify_candidate!(
                ctx_pf, copy(ws_pf.hydromech.rx_eff), copy(ws_pf.hydromech.ry_eff), vref_nf
            )
            @test !ok_pf_nf && isapprox(d_pf_nf, d_pf_ok; rtol=1.0e-12, atol=1.0e-12)
            copyto!(ws_pf.hydromech.pf_presolve, pf_ps_bak)

            # A failed verification must leave the next Newton stage its initial state.
            snap = Erebus._snapshot_hf_newton(st_pf, ws_pf)
            buffers = (; r=similar(ws_pf.S))
            drop = SparseArrays.UMFPACK.JL_UMFPACK_DROPTOL
            stats = ws_pf.umfpack
            vref_nf[].control[drop] = 0.01
            for stage in (:direct, :adaptive)
                nref = Ref{Any}(nothing)
                before = (stats.solves, stats.refused)
                corrected = stats.corrected
                stats.max_before = stats.max_after = 0.0
                accepted, rx, ry = if stage === :direct
                    Erebus._hf_newton_try_direct!(snap, ctx_pf, buffers, nref, vref_nf, 0)
                else
                    Erebus._hf_newton_try_adaptive!(
                        snap,
                        ctx_pf,
                        buffers,
                        nref,
                        vref_nf,
                        copy(snap.rxe),
                        copy(snap.rye);
                        n_bursts=0,
                        burst_len=0,
                        max_direct_polish=0,
                        max_schur_polish=0,
                    )
                end
                @test !accepted && isnothing(nref[])
                @test (stats.solves, stats.refused) == before .+ 1
                @test stats.corrected == corrected
                @test 1.0e-8 < stats.max_before < Inf && 1.0e-8 < stats.max_after < Inf
                @test isequal(rx, snap.rxe) && isequal(ry, snap.rye)
                @test isequal(Erebus._snapshot_hf_newton(st_pf, ws_pf), snap)
            end
            @test_throws "Direct UMFPACK solver failed (" Erebus._hf_newton_verify_candidate!(
                ctx_pf, copy(snap.rxe), copy(snap.rye), vref_nf
            )
            Erebus._restore_hf_newton!(st_pf, ws_pf, snap)
        finally
            vref_nf[] !== nothing && Erebus._release_direct_solver_cache!(vref_nf[])
        end
        @testset "A refused $stage Jacobian solve restores the state" for stage in
                                                                          (:direct, :schur)
            # Zero velocity and pressure require a Newton step. Seed the matching
            # sparse factor, then drop small entries on reuse.
            fill!(ws_pf.S, 0.0)
            snap = Erebus._snapshot_hf_newton(st_pf, ws_pf)
            n_u = length(snap.S)
            bufs = (;
                r=zeros(n_u),
                r_t=zeros(n_u),
                u_t=zeros(n_u),
                rhs=zeros(n_u),
                du=zeros(n_u),
                rx_t=copy(snap.rxe),
                ry_t=copy(snap.rye),
                dz_raw_x=zero(snap.rxe),
                dz_raw_y=zero(snap.rye),
                dl_x=zero(snap.rxe),
                dl_y=zero(snap.rye),
                dz_step_x=zero(snap.rxe),
                dz_step_y=zero(snap.rye),
            )
            nref = Ref{Any}(nothing)
            vref = Ref{Any}(nothing)
            stats = ws_pf.umfpack
            try
                before = (stats.solves, stats.refused)
                if stage === :direct
                    Erebus._hf_newton_direct!(copy(snap.S), ctx_pf, bufs, nref; max_it=1)
                else
                    Erebus._hf_newton_schur!(
                        copy(snap.S), snap.rxe, snap.rye, ctx_pf, bufs, nref; max_it=1
                    )
                end
                @test (stats.solves, stats.refused) == before .+ (1, 0)
                Erebus._restore_hf_newton!(st_pf, ws_pf, snap)
                nref[].control[SparseArrays.UMFPACK.JL_UMFPACK_DROPTOL] = 0.01
                corrected = stats.corrected
                stats.max_before = stats.max_after = 0.0
                accepted, rx, ry = if stage === :direct
                    Erebus._hf_newton_try_direct!(snap, ctx_pf, bufs, nref, vref, 1)
                else
                    Erebus._hf_newton_try_schur!(
                        snap,
                        ctx_pf,
                        bufs,
                        nref,
                        vref,
                        copy(snap.rxe),
                        copy(snap.rye),
                        Inf,
                        1,
                        0,
                    )
                end
                @test !accepted && isnothing(vref[])
                @test (stats.solves, stats.refused) == before .+ (2, 1)
                @test stats.corrected == corrected
                @test 1.0e-8 < stats.max_before < Inf && 1.0e-8 < stats.max_after < Inf
                @test isequal(rx, snap.rxe) && isequal(ry, snap.rye)
                @test isequal(Erebus._snapshot_hf_newton(st_pf, ws_pf), snap)
            finally
                for ref in (nref, vref)
                    isnothing(ref[]) || Erebus._release_direct_solver_cache!(ref[])
                end
            end
        end
        sv_bak = copy(st_e.grids.S_vent_grid)
        st_e.grids.S_vent_grid[5, 5] = NaN
        @test !Erebus._hf_fields_finite(st_e.grids, ws_e.hydromech, 0.0)
        copyto!(st_e.grids.S_vent_grid, sv_bak)
        # Rollback preserves pending ExtendableSparseMatrix xmatrix entries, uninitialized CSC, and dry_nodes.
        ws_e.hydromech.is_initialized = false
        L_pop_bak = copy(ws_e.hydromech.L.cscmatrix)
        @test !isempty(L_pop_bak.nzval)
        ws_e.hydromech.L[1, 2] = 123.0
        @test isapprox(ws_e.hydromech.L.xmatrix[1, 2], 123.0; rtol=0.0, atol=0.0)
        ws_e.hydromech.dry_nodes .= false
        ws_e.hydromech.dry_nodes[3, 3] = true
        snap_pop = Erebus._snapshot_hf_newton(st_e, ws_e)
        ws_e.hydromech.L = Erebus.ExtendableSparseMatrix(
            size(L_pop_bak, 1), size(L_pop_bak, 2)
        )
        ws_e.hydromech.L[2, 3] = 999.0
        ws_e.hydromech.dry_nodes .= false
        Erebus._restore_hf_newton!(st_e, ws_e, snap_pop)
        @test ws_e.hydromech.is_initialized == false
        @test isapprox(ws_e.hydromech.L[1, 2], 123.0; rtol=0.0, atol=0.0)
        @test iszero(ws_e.hydromech.L[2, 3])
        @test isequal(ws_e.hydromech.L.cscmatrix.nzval, L_pop_bak.nzval)
        @test ws_e.hydromech.dry_nodes[3, 3] == true

        # Outer loop rejects invalid active baseline RX=0.0 and non-finite TEN cleanly.
        st_zr, cd_zr, cfg_zr, ws_zr, cbs_zr, cbf_zr = build_stiff_newton_state(;
            darcy_elim=true, yerrmax=1.0e6, max_plastic_iterations=5
        )
        ws_zr.hydromech.rx_eff .= st_zr.grids.RX
        ws_zr.hydromech.ry_eff .= st_zr.grids.RY
        st_zr.grids.RX[5, 5] = 0.0
        r_zr = Erebus._solve_stokes_darcy_hf_loop!(
            st_zr,
            cd_zr,
            cfg_zr,
            ws_zr;
            titer=1,
            dt_step_initial=st_zr.dt,
            cur_betasolid=cbs_zr,
            cur_betafluid=cbf_zr,
            hf_tol=0.05,
            warm_hf=true,
        )
        @test !r_zr.plastic_converged && isinf(r_zr.last_plastic_residual)
        st_ten, cd_ten, cfg_ten, ws_ten, cbs_ten, cbf_ten = build_stiff_newton_state(;
            darcy_elim=true, yerrmax=1.0e6, max_plastic_iterations=5
        )
        st_ten.grids.TEN[5, 5] = NaN
        r_ten = Erebus._solve_stokes_darcy_hf_loop!(
            st_ten,
            cd_ten,
            cfg_ten,
            ws_ten;
            titer=1,
            dt_step_initial=st_ten.dt,
            cur_betasolid=cbs_ten,
            cur_betafluid=cbf_ten,
            hf_tol=0.05,
        )
        @test !r_ten.plastic_converged && isinf(r_ten.last_plastic_residual)
        # Non-finite active face porosity returns clean nonconvergence on both cold and warm starts.
        for warm_flag in (false, true),
            phi_field in (:PHIX, :PHIY),
            bad_phi in (NaN, Inf, -Inf)

            st_bp, cd_bp, cfg_bp, ws_bp, cbs_bp, cbf_bp = build_stiff_newton_state(;
                darcy_elim=true, yerrmax=1.0e6, max_plastic_iterations=5
            )
            ws_bp.hydromech.rx_eff .= st_bp.grids.RX
            ws_bp.hydromech.ry_eff .= st_bp.grids.RY
            getfield(st_bp.grids, phi_field)[5, 5] = bad_phi
            r_bp = Erebus._solve_stokes_darcy_hf_loop!(
                st_bp,
                cd_bp,
                cfg_bp,
                ws_bp;
                titer=1,
                dt_step_initial=st_bp.dt,
                cur_betasolid=cbs_bp,
                cur_betafluid=cbf_bp,
                hf_tol=0.05,
                warm_hf=warm_flag,
            )
            @test !r_bp.plastic_converged &&
                isinf(r_bp.last_plastic_residual) &&
                r_bp.n_plastic_passes == 0
        end

        # Public solve_stokes_darcy! exercises default Newton acceleration vs disabled control.
        st_pub, cd_pub, cfg_pub, ws_pub, _, _ = build_stiff_newton_state(;
            darcy_elim=true, yerrmax=1.0e6, max_plastic_iterations=60
        )
        r_pub_on = Erebus.solve_stokes_darcy!(
            st_pub,
            cd_pub,
            cfg_pub,
            ws_pub;
            titer=1,
            dt_step_initial=st_pub.dt,
            hf_tol=1.0e-6,
        )
        st_pub2, cd_pub2, cfg_pub2, ws_pub2, _, _ = build_stiff_newton_state(;
            darcy_elim=true, yerrmax=1.0e6, max_plastic_iterations=60
        )
        r_pub_off = Erebus.solve_stokes_darcy!(
            st_pub2,
            cd_pub2,
            cfg_pub2,
            ws_pub2;
            titer=1,
            dt_step_initial=st_pub2.dt,
            hf_tol=1.0e-6,
            newton_after=typemax(Int),
            joint_newton=false,
        )
        @test r_pub_on.plastic_converged && r_pub_on.n_plastic_passes == 21
        @test !r_pub_off.plastic_converged && r_pub_off.n_plastic_passes == 60

        # End-of-burst adaptive exact update count: 1 burst of 23 updates vs 22-update control.
        st_ab, cd_ab, cfg_ab, ws_ab, cbs_ab, cbf_ab = build_stiff_newton_state(;
            darcy_elim=true
        )
        ok_ab_hi, stg_ab_hi = Erebus._solve_monolithic_hf_newton!(
            st_ab,
            cd_ab,
            cfg_ab,
            ws_ab,
            cbs_ab,
            cbf_ab;
            hf_tol=0.05,
            allow_heavy=true,
            max_direct_iters=0,
            max_schur_iters=0,
            adaptive_bursts=1,
            adaptive_burst_len=23,
            max_direct_polish=0,
            max_schur_polish=0,
        )
        st_ab0, cd_ab0, cfg_ab0, ws_ab0, cbs_ab0, cbf_ab0 = build_stiff_newton_state(;
            darcy_elim=true
        )
        ok_ab_lo, stg_ab_lo = Erebus._solve_monolithic_hf_newton!(
            st_ab0,
            cd_ab0,
            cfg_ab0,
            ws_ab0,
            cbs_ab0,
            cbf_ab0;
            hf_tol=0.05,
            allow_heavy=true,
            max_direct_iters=0,
            max_schur_iters=0,
            adaptive_bursts=1,
            adaptive_burst_len=22,
            max_direct_polish=0,
            max_schur_polish=0,
        )
        @test ok_ab_hi && stg_ab_hi === :s3
        @test !ok_ab_lo && stg_ab_lo === :fail

        # Invalid newton_after throws DomainError.
        @test_throws DomainError Erebus._solve_stokes_darcy_hf_loop!(
            st_e,
            cd_e,
            cfg_e,
            ws_e;
            titer=1,
            dt_step_initial=st_e.dt,
            cur_betasolid=cbs_e,
            cur_betafluid=cbf_e,
            newton_after=0,
        )
        @test_throws DomainError Erebus._solve_stokes_darcy_hf_loop!(
            st_e,
            cd_e,
            cfg_e,
            ws_e;
            titer=1,
            dt_step_initial=st_e.dt,
            cur_betasolid=cbs_e,
            cur_betafluid=cbf_e,
            newton_after=-5,
        )

        # Default newton_after=20 fires on pass 20 and closes on pass 21, beating disabled control.
        st_n, cd_n, cfg_n, ws_n, cbs_n, cbf_n = build_stiff_newton_state(;
            darcy_elim=true, yerrmax=1.0e6, max_plastic_iterations=60
        )
        attempts_def = Tuple{Int,Bool,Symbol}[]
        hook_synced_ok = Ref(false)
        r_newt = Erebus._solve_stokes_darcy_hf_loop!(
            st_n,
            cd_n,
            cfg_n,
            ws_n;
            titer=1,
            dt_step_initial=st_n.dt,
            cur_betasolid=cbs_n,
            cur_betafluid=cbf_n,
            hf_tol=1.0e-6,
            warm_hf=false,
            rescue_after=100,
            newton_hook=(ip, ok, stg) -> begin
                push!(attempts_def, (ip, ok, stg))
                hook_synced_ok[] =
                    !ws_n.hf_relax.has_prev && ws_n.plastic_cycle.npass == 0
            end,
        )
        @test r_newt.plastic_converged
        @test length(attempts_def) == 1
        @test attempts_def[1][1] == 20 && attempts_def[1][2] == true
        @test hook_synced_ok[]
        @test r_newt.n_plastic_passes == 21
        st_off, cd_off, cfg_off, ws_off, cbs_off, cbf_off = build_stiff_newton_state(;
            darcy_elim=true, yerrmax=1.0e6, max_plastic_iterations=60
        )
        r_off = Erebus._solve_stokes_darcy_hf_loop!(
            st_off,
            cd_off,
            cfg_off,
            ws_off;
            titer=1,
            dt_step_initial=st_off.dt,
            cur_betasolid=cbs_off,
            cur_betafluid=cbf_off,
            hf_tol=1.0e-6,
            warm_hf=false,
            rescue_after=100,
            newton_after=typemax(Int),
            joint_newton=false,
        )
        @test !r_off.plastic_converged && r_off.n_plastic_passes == 60

        # Exponential retry backoff schedule (3 -> +6 -> +12) on repeated failed attempts.
        st_bo, cd_bo, cfg_bo, ws_bo, cbs_bo, cbf_bo = build_stiff_newton_state(;
            darcy_elim=true, yerrmax=1.0e6, max_plastic_iterations=25, kappa_frac=50.0
        )
        attempts_bo = Tuple{Int,Bool,Symbol}[]
        Erebus._solve_stokes_darcy_hf_loop!(
            st_bo,
            cd_bo,
            cfg_bo,
            ws_bo;
            titer=1,
            dt_step_initial=st_bo.dt,
            cur_betasolid=cbs_bo,
            cur_betafluid=cbf_bo,
            hf_tol=1.0e-18,
            warm_hf=false,
            rescue_after=100,
            newton_after=3,
            newton_hook=(ip, ok, stg) -> push!(attempts_bo, (ip, ok, stg)),
        )
        @test [a[1] for a in attempts_bo] == [3, 9, 21]
        @test all(a -> a[2] == false && a[3] === :fail, attempts_bo)

        # Enabled Newton across mid-loop dt cut resets schedule (pass 1 cut shifts 20 -> 21).
        st_dt, cd_dt, cfg_dt, ws_dt, cbs_dt, cbf_dt = build_stiff_newton_state(;
            darcy_elim=true, yerrmax=1.0e6, max_plastic_iterations=40
        )
        st_dt.dt = 1.0e12
        attempts_dt = Tuple{Int,Bool,Symbol}[]
        r_dt = Erebus._solve_stokes_darcy_hf_loop!(
            st_dt,
            cd_dt,
            cfg_dt,
            ws_dt;
            titer=1,
            dt_step_initial=st_dt.dt,
            cur_betasolid=cbs_dt,
            cur_betafluid=cbf_dt,
            hf_tol=1.0e-6,
            warm_hf=false,
            rescue_after=100,
            newton_after=20,
            newton_hook=(ip, ok, stg) -> push!(attempts_dt, (ip, ok, stg)),
        )
        @test r_dt.plastic_converged
        @test st_dt.dt < 1.0e12
        @test length(attempts_dt) == 1 &&
            attempts_dt[1][1] == 21 &&
            attempts_dt[1][2] == true
        @test r_dt.n_plastic_passes == 22

        # Timestep cut on the final pass still resets ws.hf_relax.dt before exiting.
        st_f1, cd_f1, cfg_f1, ws_f1, cbs_f1, cbf_f1 = build_stiff_newton_state(;
            darcy_elim=true, yerrmax=1.0e6, max_plastic_iterations=1
        )
        st_f1.dt = 1.0e12
        r_f1 = Erebus._solve_stokes_darcy_hf_loop!(
            st_f1,
            cd_f1,
            cfg_f1,
            ws_f1;
            titer=1,
            dt_step_initial=st_f1.dt,
            cur_betasolid=cbs_f1,
            cur_betafluid=cbf_f1,
            hf_tol=1.0e-6,
            warm_hf=false,
            rescue_after=100,
            newton_after=1,
            joint_newton=false,
        )
        @test !r_f1.plastic_converged
        @test st_f1.dt < 1.0e12
        @test isapprox(ws_f1.hf_relax.dt, st_f1.dt; rtol=0.0, atol=0.0)

        # Iterative solver with settled plasticity and unresolved hydrofracture never invokes Newton.
        tmpdir_it = mktempdir()
        cfg_it = override_config(
            load_config(joinpath(@__DIR__, "..", "configs", "hydrothermal_benchmark.toml")),
            Dict{String,Any}(
                "grid.Nx" => 7,
                "grid.Ny" => 7,
                "solver.experimental" => true,
                "solver.hydromech_solver" => "iterative",
                "solver.krylov_maxiter" => 1000,
                "solver.krylov_rtol" => 1.0e-6,
                "solver.darcy_elimination" => true,
                "solver.anderson_depth" => 5,
                "solver.yerrmax" => 1.0e6,
                "solver.max_plastic_iterations" => 4,
                "geometry.spherical_metric" => false,
                "geometry.spherical_flow" => false,
                "poroelasticity.hydrofracture" => true,
                "poroelasticity.theta_frac" => 1.0,
                "poroelasticity.kappa_frac" => 1000.0,
                "output.output_dir" => tmpdir_it,
                "output.savematstep" => 99999,
            ),
        )
        st_i, cd_i, ws_i, _, _ = init_simulation(cfg_it; output_path=tmpdir_it)
        Erebus.prepare_step_ambient!(st_i, cd_i, cfg_it, ws_i)
        Erebus.radiogenic_heating!(st_i, cd_i, cfg_it)
        Erebus.snapshot_radiogenic_step_start!(ws_i, st_i, cfg_it)
        Erebus.interpolate_markers_to_grid!(
            st_i,
            cd_i,
            cfg_it;
            p2m_workspace=ws_i.p2m,
            thread_buffers=ws_i.thread_buffers,
            interp_arrays=ws_i.interp_arrays,
        )
        Erebus.solve_gravity!(
            st_i, cd_i, cfg_it; F_grav=ws_i.F_grav, RP=ws_i.RP, SP=ws_i.SP
        )
        Erebus.apply_surface_radiation!(st_i, cd_i, cfg_it)
        Erebus.snapshot_step_start_inventories!(ws_i, st_i, cfg_it)
        fill!(st_i.grids.ETA, 1.0e19)
        fill!(st_i.grids.ETA0, 1.0e19)
        fill!(st_i.grids.ETAP, 1.0e19)
        fill!(st_i.grids.ETAPHI, 1.0e19)
        fill!(st_i.grids.TEN, 5.0e4)
        for i in 3:5, j in 3:5
            st_i.grids.pf0[i, j] = st_i.grids.pr0[i, j] + 5.0e4 + 4.0e5
        end
        st_i.grids.pf .= st_i.grids.pf0
        st_i.grids.pr .= st_i.grids.pr0
        st_i.timestep = 2
        st_i.dt = 1.0e5
        attempts_it = Tuple{Int,Bool,Symbol}[]
        res_it = Erebus._solve_stokes_darcy_hf_loop!(
            st_i,
            cd_i,
            cfg_it,
            ws_i;
            titer=1,
            dt_step_initial=st_i.dt,
            cur_betasolid=cfg_it.poroelasticity.betasolid,
            cur_betafluid=cfg_it.poroelasticity.betafluid,
            hf_tol=1.0e-6,
            newton_after=1,
            newton_hook=(ip, ok, stg) -> push!(attempts_it, (ip, ok, stg)),
        )
        @test 2 <= res_it.n_plastic_passes <= 4
        @test isempty(attempts_it)
        @test all(isfinite, st_i.grids.pf)

        # Overflow-safe scheduling and backoff capping.
        @test Erebus._safe_newton_next_ip(20, typemax(Int)) == typemax(Int)
        @test Erebus._safe_newton_next_ip(10, 25) == 35
        @test Erebus._double_newton_backoff(20) == 40
        @test Erebus._double_newton_backoff(200) == 250

        # Complete sync contract: syncs x/x_prev, zeroes dx/f_prev/same_count, resets cycle,
        # preserves beta/step_cap/flips/rescue/nstall/best/merit_finite, rejects pending step.
        ws_n.hf_relax.x .= -99.0
        ws_n.hf_relax.x_prev .= -88.0
        ws_n.hf_relax.dx .= 1.25
        ws_n.hf_relax.f_prev .= -0.75
        ws_n.hf_relax.same_count .= 4
        ws_n.hf_relax.flips .= 3
        ws_n.hf_relax.has_prev = true
        ws_n.hf_relax.nstall = 17
        ws_n.hf_relax.best = 2.5
        ws_n.hf_relax.merit_finite = true
        ws_n.hf_relax.rescue = true
        beta_keep = copy(ws_n.hf_relax.beta)
        cap_keep = copy(ws_n.hf_relax.step_cap)
        flips_keep = copy(ws_n.hf_relax.flips)
        cyc_f = Erebus._start_plastic_cycle!(
            st_n.grids, cfg_n, ws_n; pore_water=true, use_hf=true
        )
        Erebus.plastic_cycle_record!(ws_n.plastic_cycle, cyc_f..., st_n.dt, 1, 1)
        @test ws_n.plastic_cycle.npass == 1
        Erebus._sync_hf_relax_after_newton!(ws_n, cyc_f, st_n, cfg_n, rf_b)
        x_expected = similar(ws_n.hf_relax.x)
        Erebus._hf_pack!(
            x_expected, st_n.grids, ws_n.hydromech.rx_eff, ws_n.hydromech.ry_eff, rf_b
        )
        @test isequal(ws_n.hf_relax.x, x_expected)
        @test isequal(ws_n.hf_relax.x_prev, x_expected)
        @test iszero(ws_n.hf_relax.dx) && iszero(ws_n.hf_relax.f_prev)
        @test !ws_n.hf_relax.has_prev && iszero(ws_n.hf_relax.same_count)
        @test ws_n.plastic_cycle.npass == 0
        @test ws_n.hf_relax.nstall == 17 &&
            isapprox(ws_n.hf_relax.best, 2.5; rtol=0.0, atol=0.0)
        @test ws_n.hf_relax.merit_finite && ws_n.hf_relax.rescue
        @test isequal(ws_n.hf_relax.beta, beta_keep)
        @test isequal(ws_n.hf_relax.step_cap, cap_keep)
        @test isequal(ws_n.hf_relax.flips, flips_keep)
        ws_n.hf_relax.pending = true
        @test_throws ArgumentError Erebus._sync_hf_relax_after_newton!(
            ws_n, cyc_f, st_n, cfg_n, rf_b
        )
        ws_n.hf_relax.pending = false
    end
end
