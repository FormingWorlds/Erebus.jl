
using Test
using Erebus
using ExtendableSparse
using LinearAlgebra
using LinearSolve
using Random
using StaticArrays

include("test_helpers.jl")

@testset "Numerics" begin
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
    rng = MersenneTwister(42)
    dphimax = 0.1
    dtcoefdn = 0.5
    dtcoefup = 1.2
    dxymax = 0.05
    max_plastic_iterations = 10_000
    dtstep = 200
    dt_longest = 1.0e11 / 3.15576e7
    DTmax = 20.0
    etamin = 1.0e+12
    @testset "assemble_gravitational_lse!(): operator structure and discrete Poisson invariants" begin
        RP = zeros(Float64, Nx1 * Ny1)
        RHO = zeros(Float64, Ny1, Nx1)
        LP = Erebus.assemble_gravitational_lse!(RHO, RP)

        # 1. Zero-density invariant: when rho = 0, RHS must be zero everywhere
        @test all(iszero, RP)

        # 2. Boundary condition rows: on boundaries, LP[gk, gk] = 1.0 and off-diagonals are 0.0
        xc_val = xcenter
        yc_val = ycenter
        r_limit = min(xc_val, yc_val)
        boundary_nodes = 0
        interior_nodes = 0
        for j in 1:Nx1, i in 1:Ny1
            gk = (j - 1) * Ny1 + i
            if Erebus.is_gravitational_boundary(
                i, j, Ny1, Nx1, xp, yp, xc_val, yc_val, r_limit
            )
                boundary_nodes += 1
                @test isapprox(LP[gk, gk], 1.0; rtol=1e-12)
                @test isapprox(RP[gk], 0.0; atol=1e-12)
            else
                interior_nodes += 1
                # 3. Interior diagonal is negative: -2*(1/dx^2 + 1/dy^2)
                expected_diag = -2.0 * (inv(dx^2) + inv(dy^2))
                @test isapprox(LP[gk, gk], expected_diag; rtol=1e-12)
                # 4. Sum of coefficients on interior rows is zero (harmonic null space for constant potential)
                row_sum =
                    LP[gk, gk - Ny1] +
                    LP[gk, gk - 1] +
                    LP[gk, gk] +
                    LP[gk, gk + 1] +
                    LP[gk, gk + Ny1]
                @test isapprox(row_sum, 0.0; atol=1e-12)
            end
        end
        @test boundary_nodes > 0
        @test interior_nodes > 0

        # 5. Symmetry of interior Laplacian couplings
        for j in 2:(Nx1 - 1), i in 2:(Ny1 - 1)
            gk = (j - 1) * Ny1 + i
            if !Erebus.is_gravitational_boundary(
                i, j, Ny1, Nx1, xp, yp, xc_val, yc_val, r_limit
            )
                # Check vertical coupling if neighbor is also interior
                if !Erebus.is_gravitational_boundary(
                    i + 1, j, Ny1, Nx1, xp, yp, xc_val, yc_val, r_limit
                )
                    gk_next = gk + 1
                    @test isapprox(LP[gk, gk_next], LP[gk_next, gk]; rtol=1e-12)
                end
                # Check horizontal coupling if neighbor is also interior
                if !Erebus.is_gravitational_boundary(
                    i, j + 1, Ny1, Nx1, xp, yp, xc_val, yc_val, r_limit
                )
                    gk_next = gk + Ny1
                    @test isapprox(LP[gk, gk_next], LP[gk_next, gk]; rtol=1e-12)
                end
            end
        end

        # 6. RHS linearity with density
        RHO1 = fill(3000.0, Ny1, Nx1)
        RP1 = zeros(Float64, Nx1 * Ny1)
        Erebus.assemble_gravitational_rhs!(RHO1, RP1)
        RHO2 = fill(6000.0, Ny1, Nx1)
        RP2 = zeros(Float64, Nx1 * Ny1)
        Erebus.assemble_gravitational_rhs!(RHO2, RP2)
        @test isapprox(RP2, 2.0 .* RP1; rtol=1e-12)

        # 7. Physical prefactor verification against independently derived constant (8πG/3)
        RP_unit = zeros(Float64, Nx1 * Ny1)
        Erebus.assemble_gravitational_rhs!(fill(1.0, Ny1, Nx1), RP_unit)
        gk_mid = (div(Nx1, 2) - 1) * Ny1 + div(Ny1, 2)
        # Independently derived 8πG/3 with G = 6.67430e-11 m^3/(kg s^2) (CODATA 2018)
        expected_prefactor = 5.59144849276116e-10
        @test isapprox(RP_unit[gk_mid], expected_prefactor; rtol=1e-10)
        @test abs(RP_unit[gk_mid] - (4.0 * π * G)) > 1e-10 # prefactor discrimination (not 4πG)
        @test abs(RP_unit[gk_mid] - (4.0 / 3.0 * π * G)) > 1e-10 # prefactor discrimination (not 4πG/3)
    end

    @testset "process_gravitational_solution!(): gradient operator invariants" begin
        FI = zeros(Float64, Ny1, Nx1)
        gx = zeros(Float64, Ny1, Nx1)
        gy = zeros(Float64, Ny1, Nx1)
        SP = zeros(Float64, Nx1 * Ny1)

        # 1. Linear potential along x: Φ(x) = -g0 * x => gx = g0, gy = 0
        g0 = 0.05
        for j in 1:Nx1, i in 1:Ny1
            FI[i, j] = -g0 * xp[j]
        end
        SP .= vec(FI)
        Erebus.process_gravitational_solution!(SP, FI, gx, gy)
        @test all(isapprox.(gx[:, 1:Nx], g0; rtol=1e-12))
        @test all(isapprox.(gy[1:Ny, :], 0.0; atol=1e-12))

        # 2. Linear potential along y: Φ(y) = -g0 * y => gx = 0, gy = g0
        for j in 1:Nx1, i in 1:Ny1
            FI[i, j] = -g0 * yp[i]
        end
        SP .= vec(FI)
        Erebus.process_gravitational_solution!(SP, FI, gx, gy)
        @test all(isapprox.(gx[:, 1:Nx], 0.0; atol=1e-12))
        @test all(isapprox.(gy[1:Ny, :], g0; rtol=1e-12))

        # 3. Gauge invariance: uniform shift in potential does not alter gravitational acceleration
        SP_shifted = SP .+ 1.2345e5
        gx_shift = zeros(Float64, Ny1, Nx1)
        gy_shift = zeros(Float64, Ny1, Nx1)
        Erebus.process_gravitational_solution!(SP_shifted, FI, gx_shift, gy_shift)
        @test isapprox(gx_shift, gx; rtol=1e-12)
        @test isapprox(gy_shift, gy; rtol=1e-12)
    end

    @testset "compute_gravity_solution!(): planetary radial benchmark and symmetry" begin
        SP = zeros(Float64, Nx1 * Ny1)
        RP = zeros(Float64, Nx1 * Ny1)
        FI = zeros(Float64, Ny1, Nx1)
        gx = zeros(Float64, Ny1, Nx1)
        gy = zeros(Float64, Ny1, Nx1)

        # Construct a symmetric uniform planetesimal core centered in domain
        RHO = zeros(Float64, Ny1, Nx1)
        r_planet = 40000.0
        rho_planet = 3300.0
        r_limit = min(xcenter, ycenter)
        for j in 1:Nx1, i in 1:Ny1
            r_dist = sqrt((xp[j] - xcenter)^2 + (yp[i] - ycenter)^2)
            if r_dist <= r_planet
                RHO[i, j] = rho_planet
            end
        end

        Erebus.compute_gravity_solution!(SP, RP, RHO, FI, gx, gy)

        # 1. Attractor direction invariant:
        # Gravity must point inward towards center (xcenter, ycenter) inside the active domain
        for j in 1:Nx, i in 1:Ny1
            x_mid = 0.5 * (xp[j] + xp[j + 1])
            r_node = hypot(x_mid - xcenter, yp[i] - ycenter)
            if r_node < (r_limit - 2.0 * dx)
                if x_mid > xcenter + dx
                    @test gx[i, j] < 0.0 # points left toward center
                elseif x_mid < xcenter - dx
                    @test gx[i, j] > 0.0 # points right toward center
                end
            end
        end
        for j in 1:Nx1, i in 1:Ny
            y_mid = 0.5 * (yp[i] + yp[i + 1])
            r_node = hypot(xp[j] - xcenter, y_mid - ycenter)
            if r_node < (r_limit - 2.0 * dy)
                if y_mid > ycenter + dy
                    @test gy[i, j] < 0.0 # points up toward center
                elseif y_mid < ycenter - dy
                    @test gy[i, j] > 0.0 # points down toward center
                end
            end
        end

        # 2. Quadrant reflection anti-symmetry: gx(x_c + d) = -gx(x_c - d)
        j_center = div(Nx1 + 1, 2)
        i_center = div(Ny1 + 1, 2)
        for dj in 1:(div(Nx1, 2) - 2)
            j_right = j_center + dj
            j_left = j_center - dj
            if j_right <= Nx && j_left >= 1
                @test isapprox(gx[i_center, j_right], -gx[i_center, j_left]; rtol=1e-6)
            end
        end

        # 3. Scale and magnitude discrimination guard
        g_max = maximum(hypot.(gx[1:Ny, 1:Nx], gy[1:Ny, 1:Nx]))
        @test 0.005 < g_max < 0.1 # order of magnitude for 40 km body at 3300 kg/m^3
    end

    @testset "recompute_bulk_viscosity!(): harmonic averaging and compaction scaling" begin
        ETAP = zeros(Ny1, Nx1)
        ETAPHI = zeros(Ny1, Nx1)
        PHI = fill(0.15, Ny1, Nx1)

        # 1. Constant field invariance: harmonic mean of uniform ETA is identical to ETA
        eta0 = 1.0e18
        ETA_const = fill(eta0, Ny, Nx)
        Erebus.recompute_bulk_viscosity!(ETA_const, ETAP, ETAPHI, PHI, etaphikoef)
        for j in 2:Nx, i in 2:Ny
            @test isapprox(ETAP[i, j], eta0; rtol=1e-12)
            expected_etaphi = etaphikoef * eta0 / PHI[i, j]
            @test isapprox(ETAPHI[i, j], expected_etaphi; rtol=1e-12)
        end

        # Exercise non-unity etaphikoef to pin coefficient scaling
        etaphikoef_val = 2.5
        ETAP_val = zeros(Ny1, Nx1)
        ETAPHI_val = zeros(Ny1, Nx1)
        Erebus.recompute_bulk_viscosity!(
            ETA_const, ETAP_val, ETAPHI_val, PHI, etaphikoef_val
        )
        for j in 2:Nx, i in 2:Ny
            @test isapprox(ETAP_val[i, j], eta0; rtol=1e-12)
            @test isapprox(ETAPHI_val[i, j], etaphikoef_val * eta0 / PHI[i, j]; rtol=1e-12)
        end

        # 2. Extremum bounding: min(ETA_4) <= ETAP[i, j] <= max(ETA_4)
        ETA_var = 1.0e17 .+ rand(rng, Ny, Nx) * 1.0e18
        Erebus.recompute_bulk_viscosity!(ETA_var, ETAP, ETAPHI, PHI, etaphikoef)
        for j in 2:Nx, i in 2:Ny
            eta_min = min(
                ETA_var[i - 1, j - 1], ETA_var[i, j - 1], ETA_var[i - 1, j], ETA_var[i, j]
            )
            eta_max = max(
                ETA_var[i - 1, j - 1], ETA_var[i, j - 1], ETA_var[i - 1, j], ETA_var[i, j]
            )
            @test ETAP[i, j] >= eta_min * (1.0 - 1e-12)
            @test ETAP[i, j] <= eta_max * (1.0 + 1e-12)
        end

        # 3. Compaction resistance porosity inverse scaling: eta_phi ~ 1/phi
        PHI_low = fill(0.05, Ny1, Nx1)
        PHI_high = fill(0.20, Ny1, Nx1)
        ETAPHI_low = zeros(Ny1, Nx1)
        ETAPHI_high = zeros(Ny1, Nx1)
        Erebus.recompute_bulk_viscosity!(ETA_const, ETAP, ETAPHI_low, PHI_low, etaphikoef)
        Erebus.recompute_bulk_viscosity!(ETA_const, ETAP, ETAPHI_high, PHI_high, etaphikoef)
        for j in 2:Nx, i in 2:Ny
            @test ETAPHI_low[i, j] > ETAPHI_high[i, j] # strict monotonicity
            @test isapprox(ETAPHI_low[i, j] / ETAPHI_high[i, j], 0.20 / 0.05; rtol=1e-12)
        end
    end

    @testset "get_viscosities_stresses_density_gradients!(): Maxwell viscoelastic asymptotes" begin
        dt_test = 1.0e10
        ETAcomp = zeros(Ny, Nx)
        ETAPcomp = zeros(Ny1, Nx1)
        SXYcomp = zeros(Ny, Nx)
        SXXcomp = zeros(Ny1, Nx1)
        SYYcomp = zeros(Ny1, Nx1)
        dRHOXdx = zeros(Ny1, Nx1)
        dRHOXdy = zeros(Ny1, Nx1)
        dRHOYdx = zeros(Ny1, Nx1)
        dRHOYdy = zeros(Ny1, Nx1)

        # 1. Viscous limit: G*dt >> ETA => ETAcomp -> ETA, SXXcomp -> 0
        ETA_fluid = fill(1.0e12, Ny, Nx)
        ETAP_fluid = fill(1.0e12, Ny1, Nx1)
        GGG_high = fill(1.0e11, Ny, Nx) # G*dt = 1e21 >> 1e12
        GGGP_high = fill(1.0e11, Ny1, Nx1)
        SXY0 = fill(1.0e6, Ny, Nx)
        SXX0 = fill(1.0e6, Ny1, Nx1)
        RHOX = fill(3000.0, Ny1, Nx1)
        RHOY = fill(3000.0, Ny1, Nx1)

        Erebus.get_viscosities_stresses_density_gradients!(
            ETA_fluid,
            ETAP_fluid,
            GGG_high,
            GGGP_high,
            SXY0,
            SXX0,
            RHOX,
            RHOY,
            dt_test,
            ETAcomp,
            ETAPcomp,
            SXYcomp,
            SXXcomp,
            SYYcomp,
            dRHOXdx,
            dRHOXdy,
            dRHOYdx,
            dRHOYdy,
        )
        for j in 2:Nx, i in 2:Ny
            @test isapprox(ETAcomp[i, j], ETA_fluid[i, j]; rtol=1e-6)
            @test isapprox(ETAPcomp[i, j], ETAP_fluid[i, j]; rtol=1e-6)
            @test isapprox(SXYcomp[i, j], 0.0; atol=1e-2)
            @test isapprox(SXXcomp[i, j], 0.0; atol=1e-2)
            @test isapprox(SYYcomp[i, j], 0.0; atol=1e-2)
        end

        # 2. Elastic limit: ETA >> G*dt => ETAcomp -> G*dt, SXXcomp -> SXX0
        ETA_solid = fill(1.0e24, Ny, Nx)
        ETAP_solid = fill(1.0e24, Ny1, Nx1)
        GGG_low = fill(1.0e9, Ny, Nx) # G*dt = 1e19 << 1e24
        GGGP_low = fill(1.0e9, Ny1, Nx1)
        Erebus.get_viscosities_stresses_density_gradients!(
            ETA_solid,
            ETAP_solid,
            GGG_low,
            GGGP_low,
            SXY0,
            SXX0,
            RHOX,
            RHOY,
            dt_test,
            ETAcomp,
            ETAPcomp,
            SXYcomp,
            SXXcomp,
            SYYcomp,
            dRHOXdx,
            dRHOXdy,
            dRHOYdx,
            dRHOYdy,
        )
        for j in 2:Nx, i in 2:Ny
            @test isapprox(ETAcomp[i, j], GGG_low[i, j] * dt_test; rtol=1e-4)
            @test isapprox(ETAPcomp[i, j], GGGP_low[i, j] * dt_test; rtol=1e-4)
            @test isapprox(SXYcomp[i, j], SXY0[i, j]; rtol=1e-4)
            @test isapprox(SXXcomp[i, j], SXX0[i, j]; rtol=1e-4)
            @test isapprox(SYYcomp[i, j], -SXX0[i, j]; rtol=1e-4)
        end

        # 3. Density gradient antisymmetry on centered symmetric profile
        RHOX_sym = zeros(Ny1, Nx1)
        RHOY_sym = zeros(Ny1, Nx1)
        for j in 1:Nx1, i in 1:Ny1
            RHOX_sym[i, j] = 3000.0 + 300.0 * cos(π * (xp[j] - xcenter) / xsize)
            RHOY_sym[i, j] = 3000.0 + 300.0 * cos(π * (yp[i] - ycenter) / ysize)
        end
        Erebus.get_viscosities_stresses_density_gradients!(
            ETA_fluid,
            ETAP_fluid,
            GGG_high,
            GGGP_high,
            SXY0,
            SXX0,
            RHOX_sym,
            RHOY_sym,
            dt_test,
            ETAcomp,
            ETAPcomp,
            SXYcomp,
            SXXcomp,
            SYYcomp,
            dRHOXdx,
            dRHOXdy,
            dRHOYdx,
            dRHOYdy,
        )
        j_c = div(Nx1, 2) # 17 for Nx1 = 34
        i_c = div(Ny1, 2) # 17 for Ny1 = 34
        for k in 0:(j_c - 2)
            @test dRHOXdx[i_c, j_c - k] > 0.0
            @test dRHOXdx[i_c, j_c + 1 + k] < 0.0
            @test isapprox(dRHOXdx[i_c, j_c - k], -dRHOXdx[i_c, j_c + 1 + k]; rtol=1e-12)
        end
        for k in 0:(i_c - 2)
            @test dRHOYdy[i_c - k, j_c] > 0.0
            @test dRHOYdy[i_c + 1 + k, j_c] < 0.0
            @test isapprox(dRHOYdy[i_c - k, j_c], -dRHOYdy[i_c + 1 + k, j_c]; rtol=1e-12)
        end
    end

    @testset "setup_*_lse() constructors: dimensions and dynamic coordinates" begin
        # 1. Default grid sizes
        coords_lse = test_grid_coordinates()
        R_h, S_h = Erebus.setup_hydromechanical_lse(coords_lse)
        @test size(R_h) == (coords_lse.Nx1 * coords_lse.Ny1 * 6,)
        @test size(S_h) == (coords_lse.Nx1 * coords_lse.Ny1 * 6,)
        @test eltype(R_h) === Float64
        @test eltype(S_h) === Float64

        RP_t, SP_t = Erebus.setup_thermal_lse(coords_lse)
        @test size(RP_t) == (coords_lse.Nx1 * coords_lse.Ny1,)
        @test size(SP_t) == (coords_lse.Nx1 * coords_lse.Ny1,)

        RT_g, ST_g = Erebus.setup_gravitational_lse(coords_lse)
        @test size(RT_g) == (coords_lse.Nx1 * coords_lse.Ny1,)
        @test size(ST_g) == (coords_lse.Nx1 * coords_lse.Ny1,)

        # 2. Dynamic grid coordinates
        dyn_coords = Erebus.GridCoordinates(15, 15; xsize=100000.0, ysize=100000.0)
        R_dyn, S_dyn = Erebus.setup_hydromechanical_lse(dyn_coords)
        @test size(R_dyn) == (dyn_coords.Nx1 * dyn_coords.Ny1 * 6,)
        @test size(S_dyn) == (dyn_coords.Nx1 * dyn_coords.Ny1 * 6,)
    end

    @testset "assemble_hydromechanical_lse!(): Stokes null space, fluid conservation, compaction balance" begin
        dt = dt_longest
        ETA = fill(1.0e18, Ny, Nx)
        ETAP = fill(1.0e18, Ny1, Nx1)
        GGG = fill(1.0e10, Ny, Nx)
        GGGP = fill(1.0e10, Ny1, Nx1)
        SXY0 = zeros(Ny, Nx)
        SXX0 = zeros(Ny1, Nx1)
        RHOX = fill(3300.0, Ny1, Nx1)
        RHOY = fill(3300.0, Ny1, Nx1)
        RHOFX = fill(1000.0, Ny1, Nx1)
        RHOFY = fill(1000.0, Ny1, Nx1)
        RX = fill(1.0e10, Ny1, Nx1)
        RY = fill(1.0e10, Ny1, Nx1)
        ETAPHI = fill(1.0e16, Ny1, Nx1)
        BETTAPHI = fill(1.0e-10, Ny1, Nx1)
        PHI = fill(0.1, Ny1, Nx1)
        gx = zeros(Ny1, Nx1)
        gy = zeros(Ny1, Nx1)
        pr0 = zeros(Ny1, Nx1)
        pf0 = zeros(Ny1, Nx1)
        DMP = zeros(Ny1, Nx1)
        R = zeros(Nx1 * Ny1 * 6)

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
            BETTAPHI,
            PHI,
            gx,
            gy,
            pr0,
            pf0,
            DMP,
            dt,
            R;
            betasolid=0.0,
            betafluid=0.0,
        )

        # 1. Discrete Laplacian row-sum consistency: sum of solid velocity stencil on interior Vx rows is 0
        # (null space for uniform viscosity and zero gravity)
        for j in 3:(Nx - 2), i in 3:(Ny - 2)
            kvx = ((j - 1) * Ny1 + i - 1) * 6 + 1
            vx_sum =
                L[kvx, kvx - 6 * Ny1] +
                L[kvx, kvx - 6] +
                L[kvx, kvx] +
                L[kvx, kvx + 6] +
                L[kvx, kvx + 6 * Ny1]
            @test isapprox(vx_sum, 0.0; atol=1e-12)
        end

        # 2. Discrete Laplacian row-sum consistency: sum of solid velocity stencil on interior Vy rows is 0
        # (null space for uniform viscosity and zero gravity)
        for j in 3:(Nx - 2), i in 3:(Ny - 2)
            kvy = ((j - 1) * Ny1 + i - 1) * 6 + 2
            vy_sum =
                L[kvy, kvy - 6 * Ny1] +
                L[kvy, kvy - 6] +
                L[kvy, kvy] +
                L[kvy, kvy + 6] +
                L[kvy, kvy + 6 * Ny1]
            @test isapprox(vy_sum, 0.0; atol=1e-12)
        end

        # 3. Discrete Fluid Mass Conservation: Darcy divergence coefficients sum to 0 in row kpf
        for j in 3:(Nx - 2), i in 3:(Ny - 2)
            kvx = ((j - 1) * Ny1 + i - 1) * 6 + 1
            kpf = kvx + 5
            kqx = kvx + 3
            kqy = kvx + 4
            qx_sum = L[kpf, kqx - Ny1 * 6] + L[kpf, kqx]
            @test isapprox(qx_sum, 0.0; atol=1e-12)
            qy_sum = L[kpf, kqy - 6] + L[kpf, kqy]
            @test isapprox(qy_sum, 0.0; atol=1e-12)
        end

        # 4. Discrete Continuity Divergence Operator Magnitudes
        for j in 3:(Nx - 2), i in 3:(Ny - 2)
            kvx = ((j - 1) * Ny1 + i - 1) * 6 + 1
            kvy = kvx + 1
            kpm = kvx + 2
            kqx = kvx + 3
            kqy = kvx + 4
            kpf = kvx + 5
            # Solid continuity (div v_s)
            @test isapprox(L[kpm, kvx - 6 * Ny1], -1.0 / dx; rtol=1e-12)
            @test isapprox(L[kpm, kvx], 1.0 / dx; rtol=1e-12)
            @test isapprox(L[kpm, kvy - 6], -1.0 / dy; rtol=1e-12)
            @test isapprox(L[kpm, kvy], 1.0 / dy; rtol=1e-12)
            # Fluid continuity (div q_D)
            @test isapprox(L[kpf, kqx - 6 * Ny1], -1.0 / dx; rtol=1e-12)
            @test isapprox(L[kpf, kqx], 1.0 / dx; rtol=1e-12)
            @test isapprox(L[kpf, kqy - 6], -1.0 / dy; rtol=1e-12)
            @test isapprox(L[kpf, kqy], 1.0 / dy; rtol=1e-12)
        end

        # 5. Momentum Pressure Gradient, Darcy Resistance, and Stokes Viscous Stencil Magnitudes
        etac = ETA[1, 1] * GGG[1, 1] * dt / (GGG[1, 1] * dt + ETA[1, 1])
        for j in 3:(Nx - 2), i in 3:(Ny - 2)
            kvx = ((j - 1) * Ny1 + i - 1) * 6 + 1
            kvy = kvx + 1
            kpm = kvx + 2
            kqx = kvx + 3
            kqy = kvx + 4
            kpf = kvx + 5
            # Stokes pressure gradient
            @test isapprox(L[kvx, kpm], Kcont / dx; rtol=1e-12)
            @test isapprox(L[kvx, kpm + 6 * Ny1], -Kcont / dx; rtol=1e-12)
            @test isapprox(L[kvy, kpm], Kcont / dy; rtol=1e-12)
            @test isapprox(L[kvy, kpm + 6], -Kcont / dy; rtol=1e-12)
            # Stokes viscous stencil
            @test isapprox(L[kvx, kvx + 6 * Ny1], etac / dx^2; rtol=1e-12)
            @test isapprox(L[kvx, kvx - 6 * Ny1], etac / dx^2; rtol=1e-12)
            @test isapprox(L[kvx, kvx + 6], etac / dy^2; rtol=1e-12)
            @test isapprox(L[kvx, kvx - 6], etac / dy^2; rtol=1e-12)
            @test isapprox(L[kvx, kvx], -2.0 * etac / dx^2 - 2.0 * etac / dy^2; rtol=1e-12)
            # Darcy momentum resistance and pressure gradient
            @test isapprox(L[kqx, kqx], RX[i, j]; rtol=1e-12)
            @test isapprox(L[kqx, kpf], -Kcont / dx; rtol=1e-12)
            @test isapprox(L[kqx, kpf + 6 * Ny1], Kcont / dx; rtol=1e-12)
            @test isapprox(L[kqy, kqy], RY[i, j]; rtol=1e-12)
            @test isapprox(L[kqy, kpf], -Kcont / dy; rtol=1e-12)
            @test isapprox(L[kqy, kpf + 6], Kcont / dy; rtol=1e-12)
        end

        # 6. Two-Phase Volume Balance: solid compaction rate equals fluid expulsion rate
        for j in 3:(Nx - 2), i in 3:(Ny - 2)
            kvx = ((j - 1) * Ny1 + i - 1) * 6 + 1
            kpm = kvx + 2
            kpf = kvx + 5
            @test isapprox(L[kpm, kpm], -L[kpm, kpf]; rtol=1e-12)
            @test isapprox(L[kpf, kpf], -L[kpf, kpm]; rtol=1e-12)
            @test isapprox(L[kpm, kpm], -L[kpf, kpm]; rtol=1e-12)
        end

        # 7. Boundary Condition Rows: ghost and external rows have 1.0 on diagonal
        for j in 1:Nx1, i in 1:Ny1
            kvx = ((j - 1) * Ny1 + i - 1) * 6 + 1
            if i == 1 || i == Ny1 || j == 1 || j == Nx || j == Nx1
                @test isapprox(L[kvx, kvx], 1.0; rtol=1e-12)
            end
        end

        # 8. Active Gravity, Density Variation, and Boundary RHS Verification
        gx_act = fill(0.04, Ny1, Nx1)
        gy_act = fill(0.06, Ny1, Nx1)
        RHOX_var = zeros(Ny1, Nx1)
        for jj in 1:Nx1, ii in 1:Ny1
            RHOX_var[ii, jj] = 3000.0 + 10.0 * (jj - 1)
        end
        R_act = zeros(Nx1 * Ny1 * 6)
        L_act = Erebus.assemble_hydromechanical_lse!(
            ETA,
            ETAP,
            GGG,
            GGGP,
            SXY0,
            SXX0,
            RHOX_var,
            RHOY,
            RHOFX,
            RHOFY,
            RX,
            RY,
            ETAPHI,
            BETTAPHI,
            PHI,
            gx_act,
            gy_act,
            pr0,
            pf0,
            DMP,
            dt,
            R_act;
            betasolid=0.0,
            betafluid=0.0,
        )
        for j in 3:(Nx - 2), i in 3:(Ny - 2)
            kvx = ((j - 1) * Ny1 + i - 1) * 6 + 1
            kvy = kvx + 1
            kqx = kvx + 3
            kqy = kvx + 4
            @test isapprox(R_act[kvx], -RHOX_var[i, j] * gx_act[i, j]; rtol=1e-12)
            @test isapprox(R_act[kvy], -RHOY[i, j] * gy_act[i, j]; rtol=1e-12)
            @test isapprox(R_act[kqx], RHOFX[i, j] * gx_act[i, j]; rtol=1e-12)
            @test isapprox(R_act[kqy], RHOFY[i, j] * gy_act[i, j]; rtol=1e-12)
            drho_dx = 0.5 * (RHOX_var[i, j + 1] - RHOX_var[i, j - 1]) / dx
            expected_diag_vx =
                -2.0 * etac / dx^2 - 2.0 * etac / dy^2 - drho_dx * gx_act[i, j] * dt
            @test isapprox(L_act[kvx, kvx], expected_diag_vx; rtol=1e-12)
        end
        for j in 1:Nx1, i in 1:Ny1
            kvy = ((j - 1) * Ny1 + i - 1) * 6 + 2
            if i == 1
                @test isapprox(R_act[kvy], 0.0; atol=1e-12)
            elseif i == Ny
                @test isapprox(R_act[kvy], 0.0; atol=1e-12)
            end
            kpm = ((j - 1) * Ny1 + i - 1) * 6 + 3
            kpf = ((j - 1) * Ny1 + i - 1) * 6 + 6
            if (i == 2 && 2 <= j <= Nx) ||
                (j == 2 && 2 < i < Ny) ||
                (i == Ny && 2 <= j <= Nx) ||
                (j == Nx && 2 < i < Ny)
                @test isapprox(R_act[kpm], psurface; rtol=1e-12)
                @test isapprox(R_act[kpf], psurface; rtol=1e-12)
            end
        end
    end

    @testset "process_hydromechanical_solution!(): round-trip injection preservation" begin
        vx_in = zeros(Ny1, Nx1)
        vy_in = zeros(Ny1, Nx1)
        pr_in = zeros(Ny1, Nx1)
        qxD_in = zeros(Ny1, Nx1)
        qyD_in = zeros(Ny1, Nx1)
        pf_in = zeros(Ny1, Nx1)
        for j in 1:Nx1, i in 1:Ny1
            vx_in[i, j] = 1.0e-9 * (i + 2 * j)
            vy_in[i, j] = 2.0e-9 * (3 * i - j)
            pr_in[i, j] = 1.0e6 * (i * j)
            qxD_in[i, j] = 5.0e-10 * (i^2 + j)
            qyD_in[i, j] = 7.0e-10 * (j^2 - i)
            pf_in[i, j] = 0.5e6 * (i + j^2)
        end

        # Pack into algebraic vector S with Kcont pressure scaling
        S = zeros(Float64, Nx1 * Ny1 * 6)
        for j in 1:Nx1, i in 1:Ny1
            kvx = ((j - 1) * Ny1 + i - 1) * 6 + 1
            S[kvx] = vx_in[i, j]
            S[kvx + 1] = vy_in[i, j]
            S[kvx + 2] = pr_in[i, j] / Kcont
            S[kvx + 3] = qxD_in[i, j]
            S[kvx + 4] = qyD_in[i, j]
            S[kvx + 5] = pf_in[i, j] / Kcont
        end

        vx_out = zeros(Ny1, Nx1)
        vy_out = zeros(Ny1, Nx1)
        pr_out = zeros(Ny1, Nx1)
        qxD_out = zeros(Ny1, Nx1)
        qyD_out = zeros(Ny1, Nx1)
        pf_out = zeros(Ny1, Nx1)

        Erebus.process_hydromechanical_solution!(
            S, vx_out, vy_out, pr_out, qxD_out, qyD_out, pf_out
        )

        # 1. Round-trip bit-for-bit extraction equality
        @test isapprox(vx_out, vx_in; rtol=1e-12)
        @test isapprox(vy_out, vy_in; rtol=1e-12)
        @test isapprox(pr_out, pr_in; rtol=1e-12)
        @test isapprox(qxD_out, qxD_in; rtol=1e-12)
        @test isapprox(qyD_out, qyD_in; rtol=1e-12)
        @test isapprox(pf_out, pf_in; rtol=1e-12)

        # 2. Component isolation: pure fluid pressure perturbation does not bleed into velocities
        S_pf_only = zeros(Float64, Nx1 * Ny1 * 6)
        for j in 1:Nx1, i in 1:Ny1
            kpf = ((j - 1) * Ny1 + i - 1) * 6 + 6
            S_pf_only[kpf] = 1.0e6 / Kcont
        end
        Erebus.process_hydromechanical_solution!(
            S_pf_only, vx_out, vy_out, pr_out, qxD_out, qyD_out, pf_out
        )
        @test all(iszero, vx_out)
        @test all(iszero, vy_out)
        @test all(iszero, pr_out)
        @test all(iszero, qxD_out)
        @test all(iszero, qyD_out)
        @test all(isapprox.(pf_out, 1.0e6; rtol=1e-12))
    end

    @testset "compute_Aϕ!(): compaction rate equilibrium and sign invariants" begin
        dt = dt_longest
        APHI = zeros(Ny1, Nx1)
        ETAPHI = fill(1.0e16, Ny1, Nx1)
        BETAPHI = fill(1.0e-10, Ny1, Nx1)
        PHI = fill(0.15, Ny1, Nx1)

        # 1. Compaction Equilibrium: when pr == pf and steady state, Aphi = 0
        pr_eq = fill(5.0e6, Ny1, Nx1)
        pf_eq = fill(5.0e6, Ny1, Nx1)
        aphimax = Erebus.compute_Aϕ!(
            APHI, ETAPHI, BETAPHI, PHI, pr_eq, pf_eq, pr_eq, pf_eq, dt
        )
        @test isapprox(aphimax, 0.0; atol=1e-12)
        @test all(isapprox.(APHI[2:Ny, 2:Nx], 0.0; atol=1e-12))

        # 2. Overpressure: pr > pf drives positive compaction rate Aphi > 0 with exact incompressible formula
        pr_high = fill(10.0e6, Ny1, Nx1)
        pf_low = fill(2.0e6, Ny1, Nx1)
        aphimax = Erebus.compute_Aϕ!(
            APHI, ETAPHI, BETAPHI, PHI, pr_high, pf_low, pr_high, pf_low, dt
        )
        expected_aphi = (10.0e6 - 2.0e6) / (ETAPHI[2, 2] * (1.0 - PHI[2, 2]) * PHI[2, 2])
        @test isapprox(aphimax, expected_aphi; rtol=1e-12)
        @test all(isapprox.(APHI[2:Ny, 2:Nx], expected_aphi; rtol=1e-12))

        # 3. Underpressure: pr < pf drives dilation rate Aphi < 0
        aphimax = Erebus.compute_Aϕ!(
            APHI, ETAPHI, BETAPHI, PHI, pf_low, pr_high, pf_low, pr_high, dt
        )
        @test all(APHI[2:Ny, 2:Nx] .< 0.0)

        # 4. Poroelastic compaction benchmark with nonzero betasolid
        betasolid = 2.5e-11
        pr_t = fill(10.0e6, Ny1, Nx1)
        pf_t = fill(2.0e6, Ny1, Nx1)
        pr0_t = fill(9.0e6, Ny1, Nx1)
        pf0_t = fill(1.5e6, Ny1, Nx1)
        aphimax_poro = Erebus.compute_Aϕ!(
            APHI, ETAPHI, BETAPHI, PHI, pr_t, pf_t, pr0_t, pf0_t, dt; betasolid=betasolid
        )
        for j in 2:Nx, i in 2:Ny
            bd = (BETAPHI[i, j] + betasolid) / (1.0 - PHI[i, j])
            kbw = 1.0 - betasolid / bd
            comp =
                (pr_t[i, j] - pf_t[i, j]) / (ETAPHI[i, j] * (1.0 - PHI[i, j])) +
                bd * ((pr_t[i, j] - pr0_t[i, j]) - kbw * (pf_t[i, j] - pf0_t[i, j])) / dt
            @test isapprox(APHI[i, j], comp / PHI[i, j]; rtol=1e-12)
        end
        @test aphimax_poro != aphimax

        # 5. Anchor cell exclusion: spike at anchor cell (2, 2) is excluded from returned aphimax (N7)
        pr_spike = fill(5.0e6, Ny1, Nx1)
        pf_spike = fill(5.0e6, Ny1, Nx1)
        # Induce a large compaction rate specifically at anchor cell (2, 2)
        pr_spike[2, 2] = 50.0e6
        pf_spike[2, 2] = 1.0e6
        # And a modest, known rate at cell (3, 3)
        pr_spike[3, 3] = 6.0e6
        pf_spike[3, 3] = 5.0e6
        aphimax_spike = Erebus.compute_Aϕ!(
            APHI, ETAPHI, BETAPHI, PHI, pr_spike, pf_spike, pr_spike, pf_spike, dt
        )
        expected_interior = abs(APHI[3, 3])
        @test isapprox(aphimax_spike, expected_interior; rtol=1e-12)
        @test abs(APHI[2, 2]) > 10.0 * aphimax_spike

        # 6. Closed cell: the pores expand by the volume of the water that the reaction frees,
        # which is already in the porosity, so no water leaves the cell
        DQPF = fill(2.0e-13, Ny1, Nx1)
        pr_closed = pf_eq .- DQPF .* ETAPHI .* (1.0 .- PHI)
        aphimax_closed = Erebus.compute_Aϕ!(
            APHI, ETAPHI, BETAPHI, PHI, pr_closed, pf_eq, pr_closed, pf_eq, dt; DQPF=DQPF
        )
        @test isapprox(aphimax_closed, 0.0; atol=1.0e-24)
        @test all(isapprox.(APHI[2:Ny, 2:Nx], 0.0; atol=1.0e-24))
        # A vent that takes a part of this water leaves the rest as flow to the other cells
        S_vent = fill(5.0e-14, Ny1, Nx1)
        Erebus.compute_Aϕ!(
            APHI,
            ETAPHI,
            BETAPHI,
            PHI,
            pr_eq,
            pf_eq,
            pr_eq,
            pf_eq,
            dt;
            S_vent=S_vent,
            DQPF=DQPF,
        )
        @test all(isapprox.(APHI[2:Ny, 2:Nx], 1.5e-13 / 0.15; rtol=1.0e-12))
    end

    @testset "compute_fluid_velocities!(): two-phase relative velocity and Galilean invariance" begin
        PHIX = fill(0.2, Ny1, Nx1)
        PHIY = fill(0.2, Ny1, Nx1)
        qxD = zeros(Ny1, Nx1)
        qyD = zeros(Ny1, Nx1)
        vx = zeros(Ny1, Nx1)
        vy = zeros(Ny1, Nx1)
        vxf = zeros(Ny1, Nx1)
        vyf = zeros(Ny1, Nx1)

        # 1. Synchronous limit: zero Darcy flux implies v_fluid == v_solid
        vx_val = 1.5e-9
        vy_val = -2.5e-9
        vx .= vx_val
        vy .= vy_val
        Erebus.compute_fluid_velocities!(PHIX, PHIY, qxD, qyD, vx, vy, vxf, vyf)
        @test isapprox(vxf[1:Ny1, 1:Nx], vx[1:Ny1, 1:Nx]; rtol=1e-12)
        @test isapprox(vyf[1:Ny, 1:Nx1], vy[1:Ny, 1:Nx1]; rtol=1e-12)

        # 2. Pure Darcy seepage with stationary solid matrix: v_fluid = qD / phi
        vx .= 0.0
        vy .= 0.0
        qxD .= 2.0e-10
        qyD .= 4.0e-10
        Erebus.compute_fluid_velocities!(PHIX, PHIY, qxD, qyD, vx, vy, vxf, vyf)
        for j in 1:Nx, i in 2:Ny
            @test isapprox(vxf[i, j], qxD[i, j] / PHIX[i, j]; rtol=1e-12)
        end
        for j in 2:Nx, i in 1:Ny
            @test isapprox(vyf[i, j], qyD[i, j] / PHIY[i, j]; rtol=1e-12)
        end

        # 3. Galilean invariance: translating both solid and fluid by V0 shifts fluid velocity by V0
        V0 = 5.0e-9
        vx_shifted = vx .+ V0
        vy_shifted = vy .+ V0
        vxf_shifted = zeros(Ny1, Nx1)
        vyf_shifted = zeros(Ny1, Nx1)
        Erebus.compute_fluid_velocities!(
            PHIX, PHIY, qxD, qyD, vx_shifted, vy_shifted, vxf_shifted, vyf_shifted
        )
        @test isapprox(vxf_shifted[1:Ny1, 1:Nx], vxf[1:Ny1, 1:Nx] .+ V0; rtol=1e-12)
        @test isapprox(vyf_shifted[1:Ny, 1:Nx1], vyf[1:Ny, 1:Nx1] .+ V0; rtol=1e-12)
    end

    @testset "compute_displacement_timestep(): CFL and porosity-rate constraints" begin
        dt = dt_longest

        # 1. Zero velocity and zero porosity rate: timestep preserved exactly
        dt_zero = Erebus.compute_displacement_timestep(
            zeros(Ny1, Nx1), zeros(Ny1, Nx1), zeros(Ny1, Nx1), zeros(Ny1, Nx1), dt, 0.0
        )
        @test dt_zero ≈ dt rtol=1e-12

        # 2. Solid velocity CFL constraint: dt * max(|vx|) <= dxymax * dx
        U_fast = 100.0 * (dxymax * dx / dt)
        vx_fast = fill(U_fast, Ny1, Nx1)
        dt_vx = Erebus.compute_displacement_timestep(
            vx_fast, zeros(Ny1, Nx1), zeros(Ny1, Nx1), zeros(Ny1, Nx1), dt, 0.0
        )
        @test dt_vx * U_fast ≈ dxymax * dx rtol=1e-12
        @test dt_vx < dt

        # 3. Fluid velocity CFL constraint: dt * max(|vxf|) <= dxymax_fluid * dx
        dxymax_fluid = TimeConfig().dxymax_fluid
        @test dxymax_fluid ≈ 0.15 rtol=1e-12
        V_fast = 200.0 * (dxymax_fluid * dx / dt)
        vxf_fast = fill(V_fast, Ny1, Nx1)
        # dx != dy, so a line that uses the wrong spacing fails
        dt_vxf = Erebus.compute_displacement_timestep(
            zeros(Ny1, Nx1),
            zeros(Ny1, Nx1),
            vxf_fast,
            zeros(Ny1, Nx1),
            dt,
            0.0;
            dx_val=dx,
            dy_val=2.0 * dx,
        )
        @test dt_vxf * V_fast ≈ dxymax_fluid * dx rtol=1e-12
        @test dt_vxf < dt
        dt_vxf_strict = Erebus.compute_displacement_timestep(
            zeros(Ny1, Nx1),
            zeros(Ny1, Nx1),
            vxf_fast,
            zeros(Ny1, Nx1),
            dt,
            0.0;
            dx_val=dx,
            dy_val=2.0 * dx,
            dxymax_fluid_val=0.07,
        )
        @test dt_vxf_strict * V_fast ≈ 0.07 * dx rtol=1e-12

        # 3b. The y fluid line uses dy and the fluid limit; the solid limit does not change it
        vyf_fast = fill(V_fast, Ny1, Nx1)
        dt_vyf = Erebus.compute_displacement_timestep(
            zeros(Ny1, Nx1),
            zeros(Ny1, Nx1),
            zeros(Ny1, Nx1),
            vyf_fast,
            dt,
            0.0;
            dx_val=2.0 * dy,
            dy_val=dy,
            dxymax_val=0.9,
        )
        @test dt_vyf * V_fast ≈ dxymax_fluid * dy rtol=1e-12

        # 3c. Solid limit binds alone: the fluid limit does not change it
        dt_vy_solid = Erebus.compute_displacement_timestep(
            zeros(Ny1, Nx1),
            vxf_fast,
            zeros(Ny1, Nx1),
            zeros(Ny1, Nx1),
            dt,
            0.0;
            dx_val=2.0 * dy,
            dy_val=dy,
            dxymax_fluid_val=1.0e-3,
        )
        @test dt_vy_solid * V_fast ≈ dxymax * dy rtol=1e-12

        # 3d. The adaptive step passes the fluid limit on, with the config default as its default
        dt_adapt = Erebus.compute_adaptive_timestep(
            zeros(Ny1, Nx1), zeros(Ny1, Nx1), vxf_fast, zeros(Ny1, Nx1), dt, 0.0; dt_min=0.0
        )
        @test dt_adapt * V_fast ≈ dxymax_fluid * dx rtol=1e-12
        dt_adapt_strict = Erebus.compute_adaptive_timestep(
            zeros(Ny1, Nx1),
            zeros(Ny1, Nx1),
            vxf_fast,
            zeros(Ny1, Nx1),
            dt,
            0.0;
            dxymax_fluid_val=0.07,
            dt_min=0.0,
        )
        @test dt_adapt_strict * V_fast ≈ 0.07 * dx rtol=1e-12

        # 3e. The fluid heat inflow rate limits dt to 1 / rate; 0 (the default) adds no limit
        dt_heat = Erebus.compute_adaptive_timestep(
            zeros(Ny1, Nx1),
            zeros(Ny1, Nx1),
            zeros(Ny1, Nx1),
            zeros(Ny1, Nx1),
            dt,
            0.0;
            fluid_heat_rate=4.0 / dt,
            dt_min=0.0,
        )
        @test dt_heat ≈ 0.25 * dt rtol=1e-12
        dt_heat_loose = Erebus.compute_adaptive_timestep(
            zeros(Ny1, Nx1),
            zeros(Ny1, Nx1),
            zeros(Ny1, Nx1),
            zeros(Ny1, Nx1),
            dt,
            0.0;
            fluid_heat_rate=0.5 / dt,
            dt_min=0.0,
        )
        @test dt_heat_loose ≈ dt rtol=1e-12

        # 4. Porosity rate constraint: dt * aphimax <= dphimax
        aphi_fast = 50.0 * (dphimax / dt)
        dt_phi = Erebus.compute_displacement_timestep(
            zeros(Ny1, Nx1),
            zeros(Ny1, Nx1),
            zeros(Ny1, Nx1),
            zeros(Ny1, Nx1),
            dt,
            aphi_fast,
        )
        @test dt_phi * aphi_fast ≈ dphimax rtol=1e-12
        @test dt_phi < dt

        # 4b. Binding check for dphimax = 0.1 (N3)
        dt_test = 1.0e11
        dt_bound = Erebus.compute_displacement_timestep(
            zeros(Ny1, Nx1),
            zeros(Ny1, Nx1),
            zeros(Ny1, Nx1),
            zeros(Ny1, Nx1),
            dt_test,
            1.0e-11;
            dphimax_val=0.1,
        )
        @test isapprox(dt_bound, 0.1 / 1.0e-11; rtol=1e-12)
        @test dt_bound < dt_test
        dt_unbound = Erebus.compute_displacement_timestep(
            zeros(Ny1, Nx1),
            zeros(Ny1, Nx1),
            zeros(Ny1, Nx1),
            zeros(Ny1, Nx1),
            dt_test,
            1.0e-13;
            dphimax_val=0.1,
        )
        @test isapprox(dt_unbound, dt_test; rtol=1e-12)

        # 5. Monotonicity and positivity under combined random loads
        aphimax = rand(rng)
        vx = rand(rng, Ny1, Nx1)
        vy = rand(rng, Ny1, Nx1)
        vxf = 1.0e5 .* rand(rng, Ny1, Nx1)
        vyf = 1.0e5 .* rand(rng, Ny1, Nx1)
        dtm = Erebus.compute_displacement_timestep(vx, vy, vxf, vyf, dt, aphimax)
        @test 0.0 < dtm <= dt
        @test dtm * maximum(abs, vx) <= dxymax * dx + 1e-12
        @test dtm * maximum(abs, vy) <= dxymax * dy + 1e-12
        @test dtm * maximum(abs, vxf) <= dxymax_fluid * dx * (1 + 1e-12)
        @test dtm * maximum(abs, vyf) <= dxymax_fluid * dy * (1 + 1e-12)
        # The fluid limit binds in this field
        @test dtm ≈ dxymax_fluid * min(dx / maximum(abs, vxf), dy / maximum(abs, vyf)) rtol=1e-12
        @test dtm * aphimax <= dphimax + 1e-12
    end # testset "compute_displacement_timestep()"

    @testset "compute_stress_strainrate!(): continuum rotation and shear invariants" begin
        dtm = dt_longest
        vx = zeros(Ny1, Nx1)
        vy = zeros(Ny1, Nx1)
        ETA = fill(1.0e18, Ny, Nx)
        GGG = fill(1.0e10, Ny, Nx)
        ETAP = fill(1.0e18, Ny1, Nx1)
        GGGP = fill(1.0e10, Ny1, Nx1)
        SXX0 = zeros(Ny1, Nx1)
        SXY0 = zeros(Ny, Nx)
        EXX = zeros(Ny1, Nx1)
        EXY = zeros(Ny, Nx)
        SXX = zeros(Ny1, Nx1)
        SXY = zeros(Ny, Nx)
        DSXX = zeros(Ny1, Nx1)
        DSXY = zeros(Ny, Nx)
        EII = zeros(Ny1, Nx1)
        SII = zeros(Ny1, Nx1)

        # 1. Rigid Body Rotation Invariant: v = (-omega*y, omega*x) produces zero strain rate and zero stress
        omega = 1.0e-14
        for j in 1:Nx1, i in 1:Ny1
            vx[i, j] = -omega * (yp[i] - ycenter)
            vy[i, j] = omega * (xp[j] - xcenter)
        end
        Erebus.compute_stress_strainrate!(
            vx,
            vy,
            ETA,
            GGG,
            ETAP,
            GGGP,
            SXX0,
            SXY0,
            EXX,
            EXY,
            SXX,
            SXY,
            DSXX,
            DSXY,
            EII,
            SII,
            dtm,
        )
        @test all(isapprox.(EXY[2:Ny, 2:Nx], 0.0; atol=1e-18))
        @test all(isapprox.(EXX[2:Ny, 2:Nx], 0.0; atol=1e-18))
        @test all(isapprox.(EII[2:Ny, 2:Nx], 0.0; atol=1e-18))
        @test all(isapprox.(SII[2:Ny, 2:Nx], 0.0; atol=1e-4)) # stress zero within float tolerance

        # 2. Simple Shear Benchmark: v = (gamma_dot * y, 0) => EXY = 0.5 * gamma_dot, EXX = 0
        gamma_dot = 1.0e-12
        for j in 1:Nx1, i in 1:Ny1
            vx[i, j] = gamma_dot * yp[i]
            vy[i, j] = 0.0
        end
        Erebus.compute_stress_strainrate!(
            vx,
            vy,
            ETA,
            GGG,
            ETAP,
            GGGP,
            SXX0,
            SXY0,
            EXX,
            EXY,
            SXX,
            SXY,
            DSXX,
            DSXY,
            EII,
            SII,
            dtm,
        )
        for j in 2:Nx, i in 2:Ny
            @test isapprox(EXY[i, j], 0.5 * gamma_dot; rtol=1e-6)
            @test isapprox(EXX[i, j], 0.0; atol=1e-18)
        end

        # 3. Second Invariant Exact Magnitude Benchmark on Simple Shear:
        # E_II = 0.5 * gamma_dot, S_II = 2 * eta_eff * (0.5 * gamma_dot) = eta_eff * gamma_dot
        etac_shear = ETA[1, 1] * GGG[1, 1] * dtm / (GGG[1, 1] * dtm + ETA[1, 1])
        for j in 3:(Nx - 1), i in 3:(Ny - 1)
            @test isapprox(EII[i, j], 0.5 * gamma_dot; rtol=1e-6)
            @test isapprox(SII[i, j], etac_shear * gamma_dot; rtol=1e-6)
        end
    end

    @testset "symmetrize_p_node_observables!(): Neumann symmetry and idempotence" begin
        SXX = 1.0e6 .* rand(rng, Ny1, Nx1)
        APHI = 1.0e-12 .* rand(rng, Ny1, Nx1)
        PHI = 0.1 .+ 0.1 .* rand(rng, Ny1, Nx1)
        pr = 1.0e6 .* rand(rng, Ny1, Nx1)
        pf = 0.5e6 .* rand(rng, Ny1, Nx1)
        ps = zeros(Ny1, Nx1)

        # Record interior values before symmetrization
        interior_pr_before = copy(pr[2:Ny, 2:Nx])
        interior_pf_before = copy(pf[2:Ny, 2:Nx])

        Erebus.symmetrize_p_node_observables!(SXX, APHI, PHI, pr, pf, ps)

        # 1. Interior preservation: internal values must be unmodified
        @test isapprox(pr[2:Ny, 2:Nx], interior_pr_before; rtol=1e-12)
        @test isapprox(pf[2:Ny, 2:Nx], interior_pf_before; rtol=1e-12)

        # 2. Neumann zero-gradient boundary conditions on ghost nodes for all 5 observables
        for arr in (SXX, APHI, PHI, pr, pf)
            @test isapprox(arr[1, 2:Nx], arr[2, 2:Nx]; rtol=1e-12) # top
            @test isapprox(arr[Ny1, 2:Nx], arr[Ny, 2:Nx]; rtol=1e-12) # bottom
            @test isapprox(arr[:, 1], arr[:, 2]; rtol=1e-12) # left
            @test isapprox(arr[:, Nx1], arr[:, Nx]; rtol=1e-12) # right
        end

        # 3. Solid pressure formula exact verification
        ps_expected = (pr .- pf .* PHI) ./ (1.0 .- PHI)
        @test isapprox(ps, ps_expected; rtol=1e-12)

        # 4. Idempotence: applying symmetrization a second time yields identical results
        pr_pass1 = copy(pr)
        Erebus.symmetrize_p_node_observables!(SXX, APHI, PHI, pr, pf, ps)
        @test isapprox(pr, pr_pass1; rtol=1e-12)
    end

    @testset "positive_max(): non-negativity and upper bound axioms" begin
        A = rand(rng, -100:0.1:100, 50, 50)
        B = rand(rng, -100:0.1:100, 50, 50)
        R = zeros(50, 50)
        Erebus.positive_max!(A, B, R)

        # Axiom 1: Non-negativity everywhere
        @test all(r -> r >= 0.0, R)

        # Axiom 2: Upper bound (R >= A and R >= B everywhere)
        @test all(R .>= A)
        @test all(R .>= B)

        # Axiom 3: Negative saturation: strictly negative inputs produce exact zero
        A_neg = fill(-10.0, 10, 10)
        B_neg = fill(-25.0, 10, 10)
        R_neg = fill(99.0, 10, 10)
        Erebus.positive_max!(A_neg, B_neg, R_neg)
        @test all(iszero, R_neg)

        # Axiom 4: Positive maximum selection
        A_pos = [2.0 5.0; 8.0 1.0]
        B_pos = [3.0 1.0; 6.0 4.0]
        R_pos = zeros(2, 2)
        Erebus.positive_max!(A_pos, B_pos, R_pos)
        @test R_pos ≈ [3.0 5.0; 8.0 4.0] rtol=1e-12

        # Axiom 5: Commutativity / symmetry: positive_max(A, B) == positive_max(B, A)
        R_sym = zeros(50, 50)
        Erebus.positive_max!(B, A, R_sym)
        @test R ≈ R_sym rtol=1e-12
    end # testset "positive_max()"

    @testset "compute_nodal_adjustment!(): Drucker-Prager plasticity and pore pressure trigger" begin
        dt = dt_longest
        iplast = 1
        ETA = fill(1.0e20, Ny, Nx)
        ETA0 = fill(1.0e20, Ny, Nx)
        ETA5 = zeros(Ny, Nx)
        GGG = fill(1.0e10, Ny, Nx)
        SXX = fill(1.0e7, Ny1, Nx1)
        SXY = fill(1.0e7, Ny, Nx)
        COH = fill(1.0e7, Ny, Nx)
        TEN = fill(6.0e7, Ny, Nx)
        FRI = fill(0.6, Ny, Nx) # friction coeff
        YNY = zeros(Bool, Ny, Nx)
        YNY5 = zeros(Bool, Ny, Nx)
        DSY = zeros(Ny, Nx)
        YERRNOD = zeros(max_plastic_iterations)

        # 1. Stable Regime: very high confining pressure (pr = 300 MPa, pf = 0) suppresses yielding (syield >= siiel)
        pr_high = fill(3.0e8, Ny1, Nx1)
        pf_zero = fill(0.0, Ny1, Nx1)
        complete = Erebus.compute_nodal_adjustment!(
            ETA,
            ETA0,
            ETA5,
            GGG,
            SXX,
            SXY,
            pr_high,
            pf_zero,
            COH,
            TEN,
            FRI,
            YNY,
            YNY5,
            YERRNOD,
            DSY,
            dt,
            iplast,
        )
        @test complete # no yield, iteration is complete
        @test all(.!YNY5[2:(Ny - 1), 2:(Nx - 1)]) # no yielding in interior
        @test all(
            isapprox.(
                ETA5[2:(Ny - 1), 2:(Nx - 1)], ETA0[2:(Ny - 1), 2:(Nx - 1)]; rtol=1e-12
            ),
        ) # viscosity unchanged

        # 2. Plastic Yielding Regime: elevated pore pressure (pf = 299.9 MPa) reduces effective pressure
        # P_eff = pr - pf = 0.1 MPa => yield strength sigma_y drops, triggering failure
        pf_elevated = fill(2.999e8, Ny1, Nx1)
        complete = Erebus.compute_nodal_adjustment!(
            ETA,
            ETA0,
            ETA5,
            GGG,
            SXX,
            SXY,
            pr_high,
            pf_elevated,
            COH,
            TEN,
            FRI,
            YNY,
            YNY5,
            YERRNOD,
            DSY,
            dt,
            iplast,
        )
        @test !complete # plastic yielding occurred, iteration not complete
        @test any(YNY5) # yielding flags triggered
        @test any(ETA5 .< ETA0) # apparent viscosity reduced to bring stress to envelope
        @test all(ETA5 .> 0.0) # apparent viscosity remains positive

        # 3. Persistent yielding node single-counting invariant:
        # Verify that already yielding nodes (YNY > 0) are not double-counted in ynpl or YERRNOD.
        COH_high = fill(1.0e14, Ny, Nx)
        COH_high[2, 2] = 1.0e6
        COH_high[2, 3] = 2.0e6
        YNY_mixed = zeros(Bool, Ny, Nx)
        YNY_mixed[2, 2] = true   # persistent yielding node
        YNY_mixed[2, 3] = false  # newly yielding node
        YNY5_mixed = zeros(Bool, Ny, Nx)
        DSY_mixed = zeros(Ny, Nx)
        YERRNOD_mixed = zeros(max_plastic_iterations)
        Erebus.compute_nodal_adjustment!(
            ETA,
            ETA0,
            ETA5,
            GGG,
            SXX,
            SXY,
            pr_high,
            pf_elevated,
            COH_high,
            TEN,
            FRI,
            YNY_mixed,
            YNY5_mixed,
            YERRNOD_mixed,
            DSY_mixed,
            dt,
            iplast,
        )
        # Expected error: root-mean-square of exactly 2 yielding nodes
        expected_rms = sqrt((DSY_mixed[2, 2]^2 + DSY_mixed[2, 3]^2) / 2.0)
        double_count_rms = sqrt((2.0 * DSY_mixed[2, 2]^2 + DSY_mixed[2, 3]^2) / 3.0)
        @test isapprox(YERRNOD_mixed[iplast], expected_rms; rtol=1e-12)
        @test abs(YERRNOD_mixed[iplast] - double_count_rms) > 1e-4
    end

    @testset "finalize_plastic_iteration_pass!(): convergence vs stalled recovery" begin
        dt_init = dt_longest
        ETA = zeros(Ny, Nx)
        ETA5 = fill(1.0e17, Ny, Nx)
        ETA00 = fill(1.0e19, Ny, Nx)
        YNY = zeros(Bool, Ny, Nx)
        YNY5 = fill(true, Ny, Nx)
        YNY00 = fill(false, Ny, Nx)
        YNY_inv_ETA = zeros(Ny, Nx)

        # 1. Normal convergence pass (iplast % dtstep != 0)
        iplast_normal = 1
        dt_out = Erebus.finalize_plastic_iteration_pass!(
            ETA, ETA5, ETA00, YNY, YNY5, YNY00, YNY_inv_ETA, dt_init, iplast_normal
        )
        @test isapprox(dt_out, dt_init; rtol=1e-12) # dt preserved
        @test isapprox(ETA, ETA5; rtol=1e-12) # new viscosity adopted
        @test all(YNY .== YNY5)
        @test isapprox(YNY_inv_ETA, YNY5 ./ ETA5; rtol=1e-12)

        # 2. Iteration pass at dtstep (iplast % dtstep == 0) preserves dt and adopts ETA5 (no internal halving/rollback)
        iplast_stalled = dtstep
        dt_out_stalled = Erebus.finalize_plastic_iteration_pass!(
            ETA, ETA5, ETA00, YNY, YNY5, YNY00, YNY_inv_ETA, dt_init, iplast_stalled
        )
        @test isapprox(dt_out_stalled, dt_init; rtol=1e-12) # dt preserved
        @test isapprox(ETA, ETA5; rtol=1e-12) # new viscosity adopted without rollback
        @test all(YNY .== YNY5)
    end

    @testset "finalize_thermochemical_iteration_pass(): thermal relaxation step control" begin
        # 1. First iteration (titer == 1) with sub-threshold temperature change: dt unchanged
        dt_sub = Erebus.finalize_thermochemical_iteration_pass(DTmax * 0.5, dt_longest, 1)
        @test dt_sub ≈ dt_longest rtol=1e-12

        # 2. First iteration (titer == 1) with excessive temperature change: dt scaled proportionally
        maxDT_large = DTmax * 4.0
        dt_cut = Erebus.finalize_thermochemical_iteration_pass(maxDT_large, dt_longest, 1)
        @test dt_cut ≈ dt_longest * (DTmax / maxDT_large) rtol=1e-12
        @test dt_cut < dt_longest

        # 3. Subsequent iterations (titer > 1): dt is reduced on any titer when exceeding DTmax
        dt_iter2 = Erebus.finalize_thermochemical_iteration_pass(maxDT_large, dt_longest, 2)
        dt_iter3 = Erebus.finalize_thermochemical_iteration_pass(maxDT_large, dt_longest, 3)
        @test dt_iter2 ≈ dt_longest * (DTmax / maxDT_large) rtol=1e-12
        @test dt_iter3 ≈ dt_longest * (DTmax / maxDT_large) rtol=1e-12

        # 4. Positivity and monotonicity: larger excess DT produces strictly smaller dt in titer 1
        dt_cut_larger = Erebus.finalize_thermochemical_iteration_pass(
            DTmax * 8.0, dt_longest, 1
        )
        @test dt_cut_larger < dt_cut
        @test dt_cut_larger > 0.0
    end # testset "finalize_thermochemical_iteration_pass()"

    @testset "compute_thermochemical_iteration_outcome: convergence decision boundaries" begin
        # 1. Converged case: small pressure error and past titer threshold (titer > 2)
        pf_converged = rand(rng, Ny1, Nx1)
        pf0 = copy(pf_converged) # zero pressure error
        DMP_active = fill(1.0e-5, Ny1, Nx1)
        @test Erebus.compute_thermochemical_iteration_outcome(
            DMP_active, pf_converged, pf0, 3
        ) == true

        # 2. Converged case: small pressure error and zero mass reaction (DMP <= 0) even at titer 1
        DMP_zero = zeros(Ny1, Nx1)
        @test Erebus.compute_thermochemical_iteration_outcome(
            DMP_zero, pf_converged, pf0, 1
        ) == true

        # 3. Non-converged case: excessive pressure error (pferrcur >= pferrmax)
        pf_diverged = copy(pf0)
        pf_diverged[2, 2] += pferrmax * 2.0
        @test Erebus.compute_thermochemical_iteration_outcome(
            DMP_active, pf_diverged, pf0, 3
        ) == false
        @test Erebus.compute_thermochemical_iteration_outcome(
            DMP_zero, pf_diverged, pf0, 1
        ) == false

        # 4. Non-converged case: active reaction (DMP > 0) at early iterations (titer <= 2)
        @test Erebus.compute_thermochemical_iteration_outcome(
            DMP_active, pf_converged, pf0, 1
        ) == false
        @test Erebus.compute_thermochemical_iteration_outcome(
            DMP_active, pf_converged, pf0, 2
        ) == false
    end # testset "compute_thermochemical_iteration_outcome"

    @testset "assemble_thermal_lse!(): operator symmetry, diagonal dominance, isothermal state" begin
        dt = 1.0e11
        tk1 = fill(300.0, Ny1, Nx1)
        RHOCP = fill(3.3e6, Ny1, Nx1)
        KX = fill(3.0, Ny1, Nx1)
        KY = fill(3.0, Ny1, Nx1)
        HR = zeros(Ny1, Nx1)
        HA = zeros(Ny1, Nx1)
        HS = zeros(Ny1, Nx1)
        DHP = zeros(Ny1, Nx1)
        RT = zeros(Ny1 * Nx1)

        LT = Erebus.assemble_thermal_lse!(tk1, RHOCP, KX, KY, HR, HA, HS, DHP, RT, dt)

        # 1. Symmetry of interior thermal conductance with spatially varying conductivities
        KX_var = zeros(Ny1, Nx1)
        KY_var = zeros(Ny1, Nx1)
        for j in 1:Nx1, i in 1:Ny1
            KX_var[i, j] = 2.0 + 1.0 * sin(xp[j] / xsize * π)
            KY_var[i, j] = 2.0 + 1.0 * cos(yp[i] / ysize * π)
        end
        LT_var = Erebus.assemble_thermal_lse!(
            tk1, RHOCP, KX_var, KY_var, HR, HA, HS, DHP, zeros(Ny1 * Nx1), dt
        )
        for j in 2:(Nx1 - 2), i in 2:(Ny1 - 2)
            gk = (j - 1) * Ny1 + i
            gk_right = gk + Ny1
            gk_down = gk + 1
            @test isapprox(LT_var[gk, gk_right], LT_var[gk_right, gk]; rtol=1e-12)
            @test isapprox(LT_var[gk, gk_down], LT_var[gk_down, gk]; rtol=1e-12)
        end

        # 2. Strict diagonal dominance & M-matrix property on interior rows
        for j in 2:Nx, i in 2:Ny
            gk = (j - 1) * Ny1 + i
            diag_val = LT[gk, gk]
            off_diag_sum =
                abs(LT[gk, gk - Ny1]) +
                abs(LT[gk, gk - 1]) +
                abs(LT[gk, gk + 1]) +
                abs(LT[gk, gk + Ny1])
            @test diag_val > off_diag_sum # strictly dominant
            @test isapprox(diag_val - off_diag_sum, RHOCP[i, j] / dt; rtol=1e-12)
        end

        # 3. Isothermal Stationary Invariant: uniform T0 with zero heat sources satisfies LT * T0 == RT
        T_vec = fill(300.0, Nx1 * Ny1)
        LT_dense = collect(LT)
        L_dot_T = LT_dense * T_vec
        for j in 2:Nx, i in 2:Ny
            gk = (j - 1) * Ny1 + i
            @test isapprox(L_dot_T[gk], RT[gk]; rtol=1e-12)
        end

        # 4. Linear superposition of metric heat source
        Q_metric = fill(1.5e-4, Ny1, Nx1)
        RT_metric = zeros(Ny1 * Nx1)
        LT_m = Erebus.assemble_thermal_lse!(
            tk1, RHOCP, KX, KY, HR, HA, HS, DHP, RT_metric, dt; Q_metric=Q_metric
        )
        for j in 2:Nx, i in 2:Ny
            gk = (j - 1) * Ny1 + i
            @test isapprox(RT_metric[gk], RT[gk] + Q_metric[i, j]; rtol=1e-12)
        end
    end

    @testset "poroelastic hydromechanical coupling" begin
        coords_poro = test_grid_coordinates()
        Ny, Nx = coords_poro.Ny, coords_poro.Nx
        Ny1, Nx1 = coords_poro.Ny1, coords_poro.Nx1
        dt = 10.0

        ETA = fill(1e22, Ny, Nx)
        ETAP = fill(1e22, Ny1, Nx1)
        GGG = fill(1e10, Ny, Nx)
        GGGP = fill(1e10, Ny1, Nx1)
        SXY0 = zeros(Ny, Nx)
        SXX0 = zeros(Ny, Nx)
        RHOX = fill(3000.0, Ny1, Nx1)
        RHOY = fill(3000.0, Ny1, Nx1)
        RHOFX = fill(1000.0, Ny1, Nx1)
        RHOFY = fill(1000.0, Ny1, Nx1)
        RX = fill(1e-3 / 1e-13, Ny1, Nx1)
        RY = fill(1e-3 / 1e-13, Ny1, Nx1)
        PHI = fill(0.1, Ny1, Nx1)
        ETAPHI = fill(1e22 / 0.1, Ny1, Nx1)
        BETAPHI = fill(0.1 / 1e10, Ny1, Nx1)
        gx = zeros(Ny1, Nx1)
        gy = zeros(Ny1, Nx1)
        pr0 = zeros(Ny1, Nx1)
        pf0 = fill(1e6, Ny1, Nx1)
        DMP = zeros(Ny1, Nx1)
        R = zeros(Nx1*Ny1*6)

        betasolid = 2.5e-11
        betafluid = 4.0e-10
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
            betasolid=betasolid,
            betafluid=betafluid,
        )

        # Independent theoretical coefficients (calculated without calling solver functions)
        bd_th = (0.1 / 1e10 + betasolid) / (1.0 - 0.1)
        kbw_th = 1.0 - betasolid / bd_th
        ksk_th = (bd_th - betasolid) / ((bd_th - betasolid) + 0.1 * (betafluid - betasolid))
        C_expected = -Kcont * (inv(1e22 / 0.1) / (1.0 - 0.1) + bd_th * kbw_th / dt)
        D_pm_expected = Kcont * (inv(1e22 / 0.1) / (1.0 - 0.1) + bd_th / dt)
        D_pf_expected =
            Kcont * (inv(1e22 / 0.1) / (1.0 - 0.1) + bd_th * kbw_th / ksk_th / dt)

        # Verify each matrix block independently against theoretical values
        for j in 4:(Nx - 2), i in 4:(Ny - 2)
            kvx = ((j - 1) * Ny1 + i - 1) * 6 + 1
            kpm = kvx + 2
            kpf = kvx + 5
            @test L[kpm, kpf] ≈ C_expected rtol=1e-10
            @test L[kpf, kpm] ≈ C_expected rtol=1e-10
            @test L[kpm, kpm] ≈ D_pm_expected rtol=1e-10
            @test L[kpf, kpf] ≈ D_pf_expected rtol=1e-10
            # Compressibility introduces asymmetry: D_pm != -C_expected
            @test abs(L[kpm, kpm] + L[kpm, kpf]) > 1.0
            # Poroelastic RHS verification
            R_pm_expected = bd_th * (pr0[i, j] - kbw_th * pf0[i, j]) / dt + DMP[i, j]
            R_pf_expected = -bd_th * kbw_th * (pr0[i, j] - (1.0 / ksk_th) * pf0[i, j]) / dt
            @test isapprox(R[kpm], R_pm_expected; rtol=1e-10)
            @test isapprox(R[kpf], R_pf_expected; rtol=1e-10)
        end

        # Verify solution solvability and finiteness
        prob = LinearProblem(L, R)
        sol = solve(prob, UMFPACKFactorization())
        @test !any(isnan, sol.u)
        @test !any(isinf, sol.u)
    end # testset "poroelastic hydromechanical coupling"

    @testset "Terzaghi 1D consolidation numerical simulation verification" begin
        coords_terz = test_grid_coordinates()
        Ny, Nx = coords_terz.Ny, coords_terz.Nx
        Ny1, Nx1 = coords_terz.Ny1, coords_terz.Nx1
        dy = coords_terz.dy

        # Height between draining boundary anchors i=2 and i=Ny
        H = (Ny - 2) * dy
        k_perm = 1e-13
        eta_f = 1e-3
        betasolid = 2.5e-11
        betafluid = 4.0e-10
        G_p = 1e10
        phi_0 = 0.1
        beta_phi = phi_0 / G_p

        bd = Erebus.compute_drained_compressibility(beta_phi, phi_0, betasolid)
        kbw = Erebus.compute_biot_willis_coefficient(bd, betasolid)
        ksk = Erebus.compute_skempton_coefficient(bd, phi_0, betasolid, betafluid)
        S = bd * kbw / ksk
        c_v = k_perm / (eta_f * S)

        u0 = 1.0e6
        dt = 2.0e7 # Timestep [s] scaled with column height (H^2/cv)

        ETA = fill(1e25, Ny, Nx)
        ETAP = fill(1e25, Ny1, Nx1)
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
        PHI = fill(phi_0, Ny1, Nx1)
        ETAPHI = fill(1e25, Ny1, Nx1)
        BETAPHI = fill(beta_phi, Ny1, Nx1)
        gx = zeros(Ny1, Nx1)
        gy = zeros(Ny1, Nx1)
        pr0 = zeros(Ny1, Nx1)
        pf0 = fill(u0, Ny1, Nx1)
        DMP = zeros(Ny1, Nx1)
        R = zeros(Nx1*Ny1*6)

        vx = zeros(Ny1, Nx1)
        vy = zeros(Ny1, Nx1)
        pr = zeros(Ny1, Nx1)
        qxD = zeros(Ny1, Nx1)
        qyD = zeros(Ny1, Nx1)
        pf = zeros(Ny1, Nx1)

        nsteps = 3
        t_total = nsteps * dt

        # Step Erebus numerical solver forward in time
        for step in 1:nsteps
            R .= 0.0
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
                betasolid=betasolid,
                betafluid=betafluid,
            )
            prob = LinearProblem(L, R)
            sol = solve(prob, UMFPACKFactorization())
            Erebus.process_hydromechanical_solution!(sol.u, vx, vy, pr, qxD, qyD, pf)
            pf0 .= pf
        end

        # Analytical 1D consolidation Fourier series solution
        function analytical_2drain(y, t, H_col, c_coeff, p0; nterms=100)
            val = 0.0
            for m in 0:nterms
                M = (2m + 1) * pi
                val +=
                    (4.0 * p0 / M) * sin(M * y / H_col) * exp(-M^2 * c_coeff * t / H_col^2)
            end
            return val
        end

        # Verify numerical solution against analytical solution across column depth
        # Account for psurface boundary condition at draining anchors
        mid_col = div(Nx1, 2)
        for i in 3:(Ny - 1)
            y = (i - 2) * dy
            u_ana = analytical_2drain(y, t_total, H, c_v, u0 - psurface) + psurface
            u_num = pf[i, mid_col]
            rel_err = abs(u_num - u_ana) / u0
            @test rel_err < 0.035
        end

        # Physical Invariant 1: Peak excess pore pressure decays monotonically over consolidation
        @test maximum(pf[:, mid_col]) < u0

        # Physical Invariant 2: Positivity and bounded pressure profile inside column
        @test all(pf[3:(Ny - 1), mid_col] .>= psurface - 1e-6)
        @test all(isfinite, pf)

        # Physical Invariant 3: Spatial symmetry of pressure profile across draining boundaries
        top_idx = 3
        bot_idx = Ny - 1
        @test isapprox(pf[top_idx, mid_col], pf[bot_idx, mid_col]; rtol=0.05)
    end # testset "Terzaghi 1D consolidation numerical simulation verification"

    @testset "assemble_hydromechanical_lse!() dynamic hydrofracture integration" begin
        eta_f = 1.0e-3
        k_perm = 1.0e-12
        k_frac_max = 1.0e-9
        kappa_frac = 100.0
        gamma_frac = 1.0
        sigma_t_val = 5.0e6
        phim0_val = 0.1

        ETA = fill(1e22, Ny, Nx)
        ETAP = fill(1e22, Ny1, Nx1)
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
        PHI = fill(0.1, Ny1, Nx1)
        ETAPHI = fill(1e25, Ny1, Nx1)
        BETAPHI = fill(1e-10, Ny1, Nx1)
        gx = zeros(Ny1, Nx1)
        gy = zeros(Ny1, Nx1)
        pr0 = zeros(Ny1, Nx1)
        pf0 = zeros(Ny1, Nx1)
        DMP = zeros(Ny1, Nx1)
        dt = 1e8
        R = zeros(Nx1*Ny1*6)

        pr = fill(1.0e7, Ny1, Nx1)
        TEN = fill(sigma_t_val, Ny, Nx)

        L_base = Erebus.assemble_hydromechanical_lse!(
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
            hydrofracture=false,
        )

        pf_intact = fill(5.0e6, Ny1, Nx1)
        rx_int = zeros(Ny1, Nx1)
        ry_int = zeros(Ny1, Nx1)
        L_intact = Erebus.assemble_hydromechanical_lse!(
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
            hydrofracture=true,
            pr=pr,
            pf=pf_intact,
            rx_eff_out=rx_int,
            ry_eff_out=ry_int,
            TEN=TEN,
            KX=KX,
            KY=KY,
            kphim0=k_perm,
            phim0_val=phim0_val,
            kappa_frac=kappa_frac,
            gamma_frac=gamma_frac,
            k_frac_max=k_frac_max,
        )
        i_test, j_test = 5, 5
        kqx = ((j_test - 1)*Ny1 + i_test - 1) * 6 + 4
        kqy = kqx + 1
        @test L_intact[kqx, kqx] ≈ L_base[kqx, kqx]
        @test L_intact[kqy, kqy] ≈ L_base[kqy, kqy]

        pf_frac = fill(2.0e7, Ny1, Nx1)
        rx_frac = zeros(Ny1, Nx1)
        ry_frac = zeros(Ny1, Nx1)
        L_frac = Erebus.assemble_hydromechanical_lse!(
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
            hydrofracture=true,
            pr=pr,
            pf=pf_frac,
            rx_eff_out=rx_frac,
            ry_eff_out=ry_frac,
            TEN=TEN,
            KX=KX,
            KY=KY,
            kphim0=k_perm,
            phim0_val=phim0_val,
            kappa_frac=kappa_frac,
            gamma_frac=gamma_frac,
            k_frac_max=k_frac_max,
        )
        expected_keff = k_perm * 101.0
        expected_rx = RX[i_test, j_test] * (k_perm / expected_keff)
        @test L_frac[kqx, kqx] < L_base[kqx, kqx]
        @test L_frac[kqx, kqx] ≈ expected_rx rtol=1e-12
        @test L_frac[kqy, kqy] ≈ expected_rx rtol=1e-12

        pf_extreme = fill(2.0e8, Ny1, Nx1)
        L_extreme = Erebus.assemble_hydromechanical_lse!(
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
            hydrofracture=true,
            pr=pr,
            pf=pf_extreme,
            TEN=TEN,
            KX=KX,
            KY=KY,
            kphim0=k_perm,
            phim0_val=phim0_val,
            kappa_frac=kappa_frac,
            gamma_frac=gamma_frac,
            k_frac_max=k_frac_max,
        )
        expected_ceiling_rx = eta_f / k_frac_max
        @test L_extreme[kqx, kqx] ≈ expected_ceiling_rx rtol=1e-12
        @test L_extreme[kqy, kqy] ≈ expected_ceiling_rx rtol=1e-12

        HS_intact = zeros(Ny1, Nx1)
        HS_frac = zeros(Ny1, Nx1)
        SXY_test = fill(1e5, Ny, Nx)
        SXX_test = fill(1e5, Ny1, Nx1)
        # Distinct x and y fluxes that vary along the faces, so a swap of the axes fails.
        qxD_test = [1e-6 * (1 + 0.1 * i + 0.01 * j) for i in 1:Ny1, j in 1:Nx1]
        qyD_test = [2e-6 * (1 + 0.01 * i + 0.1 * j) for i in 1:Ny1, j in 1:Nx1]
        Erebus.compute_shear_heating!(
            HS_intact,
            ETA,
            SXY_test,
            ETAP,
            SXX_test,
            rx_int,
            ry_int,
            qxD_test,
            qyD_test,
            PHI,
            ETAPHI,
            pr,
            pf_intact,
        )
        Erebus.compute_shear_heating!(
            HS_frac,
            ETA,
            SXY_test,
            ETAP,
            SXX_test,
            rx_frac,
            ry_frac,
            qxD_test,
            qyD_test,
            PHI,
            ETAPHI,
            pr,
            pf_frac,
        )
        @test HS_frac[5, 5] < HS_intact[5, 5]
        # The Darcy part of the heating is half of r q^2 of the four faces of the node.
        HS_dry = zeros(Ny1, Nx1)
        Erebus.compute_shear_heating!(
            HS_dry,
            ETA,
            SXY_test,
            ETAP,
            SXX_test,
            rx_frac,
            ry_frac,
            zeros(Ny1, Nx1),
            zeros(Ny1, Nx1),
            PHI,
            ETAPHI,
            pr,
            pf_frac,
        )
        darcy =
            0.5 * (
                rx_frac[5, 4] * qxD_test[5, 4]^2 +
                rx_frac[5, 5] * qxD_test[5, 5]^2 +
                ry_frac[4, 5] * qyD_test[4, 5]^2 +
                ry_frac[5, 5] * qyD_test[5, 5]^2
            )
        # Canary: the fluxes at the node change the heating.
        @test !isapprox(HS_frac[5, 5], HS_dry[5, 5]; rtol=1e-6)
        @test isapprox(HS_frac[5, 5] - HS_dry[5, 5], darcy; rtol=1e-10)
    end # testset "assemble_hydromechanical_lse!() dynamic hydrofracture integration"

    @testset "assemble_hydromechanical_lse!() Darcy thermal buoyancy integration" begin
        g_accel = 10.0
        rho0_f = 1000.0
        alpha_f = 2.0e-4
        delta_T = 50.0
        eta_f = 1.0e-3
        k_perm = 1.0e-13

        ETA = fill(1e22, Ny, Nx)
        ETAP = fill(1e22, Ny1, Nx1)
        GGG = fill(1e10, Ny, Nx)
        GGGP = fill(1e10, Ny1, Nx1)
        SXY0 = zeros(Ny, Nx)
        SXX0 = zeros(Ny, Nx)
        RHOX = fill(3000.0, Ny1, Nx1)
        RHOY = fill(3000.0, Ny1, Nx1)
        PHI = fill(0.1, Ny1, Nx1)
        ETAPHI = fill(1e25, Ny1, Nx1)
        BETAPHI = fill(1e-10, Ny1, Nx1)
        gx = zeros(Ny1, Nx1)
        gy = fill(g_accel, Ny1, Nx1)
        pr0 = zeros(Ny1, Nx1)
        pf0 = zeros(Ny1, Nx1)
        DMP = zeros(Ny1, Nx1)
        dt = 1e8
        R_const = zeros(Nx1*Ny1*6)
        R_buoy = zeros(Nx1*Ny1*6)

        RX = fill(eta_f / k_perm, Ny1, Nx1)
        RY = fill(eta_f / k_perm, Ny1, Nx1)

        RHOFX_const = fill(rho0_f, Ny1, Nx1)
        RHOFY_const = fill(rho0_f, Ny1, Nx1)
        Erebus.assemble_hydromechanical_lse!(
            ETA,
            ETAP,
            GGG,
            GGGP,
            SXY0,
            SXX0,
            RHOX,
            RHOY,
            RHOFX_const,
            RHOFY_const,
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
            R_const,
        )

        rho_f_hot = rho0_f * (1.0 - alpha_f * delta_T)
        RHOFX_buoy = copy(RHOFX_const)
        RHOFY_buoy = copy(RHOFY_const)
        RHOFY_buoy[Ny - 2, 5] = rho_f_hot

        Erebus.assemble_hydromechanical_lse!(
            ETA,
            ETAP,
            GGG,
            GGGP,
            SXY0,
            SXX0,
            RHOX,
            RHOY,
            RHOFX_buoy,
            RHOFY_buoy,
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
            R_buoy,
        )

        kqy_test = ((5 - 1)*Ny1 + (Ny-2) - 1) * 6 + 5
        delta_R = R_const[kqy_test] - R_buoy[kqy_test]
        expected_delta_R = (rho0_f - rho_f_hot) * g_accel
        @test delta_R ≈ expected_delta_R rtol=1e-12
        @test delta_R ≈ (rho0_f * alpha_f * delta_T * g_accel) rtol=1e-12
    end # testset "assemble_hydromechanical_lse!() Darcy thermal buoyancy integration"

    @testset "perform_thermal_iterations!(): subcycling temperature advance and conservation" begin
        coords = GridCoordinates(GridConfig(Nx=7, Ny=7, xsize=50000.0, ysize=50000.0))
        Ny1, Nx1 = coords.Ny1, coords.Nx1
        tk0 = fill(300.0, Ny1, Nx1)
        tk1 = fill(300.0, Ny1, Nx1)
        tk2 = zeros(Ny1, Nx1)
        DT = zeros(Ny1, Nx1)
        DT0 = zeros(Ny1, Nx1)
        RHOCP = fill(3.3e6, Ny1, Nx1)
        KX = fill(3.0, Ny1, Nx1)
        KY = fill(3.0, Ny1, Nx1)
        HR = fill(100.0, Ny1, Nx1)
        HA = zeros(Ny1, Nx1)
        HS = zeros(Ny1, Nx1)
        DHP = zeros(Ny1, Nx1)
        RT = zeros(Ny1 * Nx1)
        ST = zeros(Ny1 * Nx1)
        dt = 1.0e6
        DTmax = 5.0

        Erebus.perform_thermal_iterations!(
            tk0,
            tk1,
            tk2,
            DT,
            DT0,
            RHOCP,
            KX,
            KY,
            HR,
            HA,
            HS,
            DHP,
            RT,
            ST,
            dt;
            coords=coords,
            DTmax_val=DTmax,
        )

        # 1. Monotonic heating across subcycles
        @test all(tk2 .> tk0)
        # 2. Conservation: overall DT matches tk2 .- tk0
        @test isapprox(DT, tk2 .- tk0; rtol=1e-12)
        # 3. DT0 equals DT
        @test isapprox(DT0, DT; rtol=1e-12)
        # 4. Temperature advance invariant: tk1 updated across subcycles to match final tk2
        @test isapprox(tk1, tk2; rtol=1e-12)
        # 5. Total heating exceeds DTmax (verifying subcycling occurred)
        @test maximum(DT) > DTmax
    end

    @testset "perform_thermal_iterations!(): DTmax enforcement on every substep and closed-box energy balance (N4)" begin
        coords = GridCoordinates(GridConfig(Nx=7, Ny=7, xsize=50000.0, ysize=50000.0))
        Ny1, Nx1 = coords.Ny1, coords.Nx1
        Ny, Nx = coords.Ny, coords.Nx
        dx, dy = coords.dx, coords.dy

        tk0 = fill(300.0, Ny1, Nx1)
        tk1 = fill(300.0, Ny1, Nx1)
        tk2 = zeros(Ny1, Nx1)
        DT = zeros(Ny1, Nx1)
        DT0 = zeros(Ny1, Nx1)
        RHOCP = fill(3.3e6, Ny1, Nx1)
        KX = fill(3.0, Ny1, Nx1)
        KY = fill(3.0, Ny1, Nx1)
        HR = fill(50.0, Ny1, Nx1)
        HA = zeros(Ny1, Nx1)
        HS = zeros(Ny1, Nx1)
        DHP = zeros(Ny1, Nx1)
        RT = zeros(Ny1 * Nx1)
        ST = zeros(Ny1 * Nx1)
        dt = 2.0e6
        DTmax = 5.0

        Erebus.perform_thermal_iterations!(
            tk0,
            tk1,
            tk2,
            DT,
            DT0,
            RHOCP,
            KX,
            KY,
            HR,
            HA,
            HS,
            DHP,
            RT,
            ST,
            dt;
            coords=coords,
            DTmax_val=DTmax,
        )

        # 1. Total temperature change exceeds DTmax (subcycling occurred)
        @test maximum(DT) > DTmax

        # 2. Closed-box energy balance: sum(RHOCP * DT * V) == sum(HR * V * dt) to 1e-10
        vol = dx * dy
        delta_E = sum(RHOCP[2:Ny, 2:Nx] .* DT[2:Ny, 2:Nx]) * vol
        Q_input = sum(HR[2:Ny, 2:Nx]) * vol * dt
        @test isapprox(delta_E, Q_input; rtol=1e-10)

        # 3. finalize_thermochemical_iteration_pass reduces dt unconditionally on any titer
        dt_cand = 1000.0
        dt_reduced_titer1 = Erebus.finalize_thermochemical_iteration_pass(
            50.0, dt_cand, 1, 10.0
        )
        @test isapprox(dt_reduced_titer1, 1000.0 * (10.0 / 50.0); rtol=1e-12)
        dt_reduced_titer2 = Erebus.finalize_thermochemical_iteration_pass(
            50.0, dt_cand, 2, 10.0
        )
        @test isapprox(dt_reduced_titer2, 1000.0 * (10.0 / 50.0); rtol=1e-12)
    end

    @testset "assemble_hydromechanical_lse!() and compute_adaptive_timestep: DQPF coupling and reaction CFL" begin
        coords = GridCoordinates(GridConfig(Nx=7, Ny=7, xsize=50000.0, ysize=50000.0))
        Ny, Nx = coords.Ny, coords.Nx
        Ny1, Nx1 = coords.Ny1, coords.Nx1

        ETA = fill(1e22, Ny, Nx)
        ETAP = fill(1e22, Ny1, Nx1)
        GGG = fill(1e10, Ny, Nx)
        GGGP = fill(1e10, Ny1, Nx1)
        SXY0 = zeros(Ny, Nx)
        SXX0 = zeros(Ny, Nx)
        RHOX = fill(3000.0, Ny1, Nx1)
        RHOY = fill(3000.0, Ny1, Nx1)
        RHOFX = fill(1000.0, Ny1, Nx1)
        RHOFY = fill(1000.0, Ny1, Nx1)
        RX = fill(1e-3 / 1e-13, Ny1, Nx1)
        RY = fill(1e-3 / 1e-13, Ny1, Nx1)
        PHI = fill(0.1, Ny1, Nx1)
        ETAPHI = fill(1e25, Ny1, Nx1)
        BETAPHI = fill(1e-10, Ny1, Nx1)
        gx = zeros(Ny1, Nx1)
        gy = fill(0.1, Ny1, Nx1)
        pr0 = zeros(Ny1, Nx1)
        pf0 = zeros(Ny1, Nx1)
        DMP = zeros(Ny1, Nx1)
        dt = 1e8
        R_no_dqpf = zeros(Nx1 * Ny1 * 6)
        R_with_dqpf = zeros(Nx1 * Ny1 * 6)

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
            R_no_dqpf;
            coords=coords,
        )

        DQPF = zeros(Ny1, Nx1)
        i_int, j_int = 4, 4
        dqpf_val = 2.5e-12
        DQPF[i_int, j_int] = dqpf_val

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
            R_with_dqpf;
            coords=coords,
            DQPF=DQPF,
        )

        # Invariant 1: DQPF appears unscaled on fluid continuity RHS at interior node
        kpf_int = ((j_int - 1) * Ny1 + i_int - 1) * 6 + 6
        @test isapprox(R_with_dqpf[kpf_int] - R_no_dqpf[kpf_int], dqpf_val; rtol=1e-12)

        # Invariant 2: Other RHS entries remain unchanged
        for k in 1:length(R_no_dqpf)
            if k != kpf_int
                @test isapprox(R_with_dqpf[k], R_no_dqpf[k]; atol=1e-14)
            end
        end

        # Invariant 3: Reaction CFL in compute_adaptive_timestep
        vx = zeros(Ny1, Nx)
        vy = zeros(Ny, Nx1)
        vxf = zeros(Ny1, Nx)
        vyf = zeros(Ny, Nx1)
        aphimax = 0.0
        cfl_rxn = 0.5
        dphimax_test = 0.01
        dqpf_rxn = 1.0e-9
        DQPF_cfl = zeros(Ny1, Nx1)
        DQPF_cfl[i_int, j_int] = dqpf_rxn
        dt_adaptive_no_dqpf = compute_adaptive_timestep(
            vx, vy, vxf, vyf, dt, aphimax; coords=coords, dphimax_val=dphimax_test
        )
        dt_adaptive_dqpf = compute_adaptive_timestep(
            vx,
            vy,
            vxf,
            vyf,
            dt,
            aphimax;
            coords=coords,
            dphimax_val=dphimax_test,
            DQPF=DQPF_cfl,
            cfl_reaction=cfl_rxn,
        )
        expected_dt_rxn = cfl_rxn * dphimax_test / dqpf_rxn
        @test isapprox(dt_adaptive_dqpf, expected_dt_rxn; rtol=1e-12)
        @test dt_adaptive_dqpf < dt_adaptive_no_dqpf
    end

    @testset "compute_mean_surface_temperature(): surface boundary extraction" begin
        coords = GridCoordinates(GridConfig(Nx=11, Ny=11, xsize=50000.0, ysize=50000.0))
        Ny1, Nx1 = coords.Ny1, coords.Nx1
        rplanet = 15000.0
        xcenter = coords.xcenter
        ycenter = coords.ycenter

        # Uniform temperature field
        tk_uniform = fill(450.0, Ny1, Nx1)
        T_mean = compute_mean_surface_temperature(
            tk_uniform, coords, rplanet, xcenter, ycenter
        )
        @test isapprox(T_mean, 450.0; rtol=1e-12)

        # Fallback when planet radius is zero
        T_default = 300.0
        T_fallback = compute_mean_surface_temperature(
            tk_uniform, coords, 0.0, xcenter, ycenter; T_default=T_default
        )
        @test isapprox(T_fallback, T_default; rtol=1e-12)

        # Radial temperature gradient
        tk_grad = zeros(Ny1, Nx1)
        for j in 1:Nx1, i in 1:Ny1
            r = sqrt((coords.xp[j] - xcenter)^2 + (coords.yp[i] - ycenter)^2)
            tk_grad[i, j] = 300.0 + 200.0 * max(0.0, 1.0 - r / rplanet)
        end
        T_surf = compute_mean_surface_temperature(
            tk_grad, coords, rplanet, xcenter, ycenter
        )
        @test isapprox(T_surf, 300.0; atol=30.0)
    end

    @testset "Plastic iteration convergence sentinel tests (N1)" begin
        cfg = Erebus.default_config()
        Ny, Nx = 9, 9
        ETA = fill(1e22, Ny, Nx)
        ETA0 = fill(1e22, Ny, Nx)
        ETA5 = fill(1e22, Ny, Nx)
        GGG = fill(1e10, Ny, Nx)
        SXX = fill(1e8, Ny+1, Nx+1)
        SXY = fill(1e8, Ny, Nx)
        pr = fill(1e6, Ny+1, Nx+1)
        pf = fill(1e5, Ny+1, Nx+1)
        COH = fill(1e6, Ny, Nx)
        TEN = fill(1e7, Ny, Nx)
        FRI = fill(0.5, Ny, Nx)
        YNY = zeros(Int, Ny, Nx)
        YNY5 = zeros(Int, Ny, Nx)
        YERRNOD = zeros(cfg.solver.max_plastic_iterations)
        DSY = zeros(Ny, Nx)
        YNY_inv_ETA = zeros(Float64, Ny, Nx)
        dt_initial = 1e6
        max_iters = 100

        # At max iterations with non-converged residual (yerrmax=1e-15), compute_nodal_adjustment! must return false
        res = Erebus.compute_nodal_adjustment!(
            ETA,
            ETA0,
            ETA5,
            GGG,
            SXX,
            SXY,
            pr,
            pf,
            COH,
            TEN,
            FRI,
            YNY,
            YNY5,
            YERRNOD,
            DSY,
            dt_initial,
            max_iters;
            yerrmax=1e-15,
            max_plastic_iterations=max_iters,
        )
        @test res == false

        # finalize_plastic_iteration_pass! never reduces dt or rolls back ETA
        dt_pass = Erebus.finalize_plastic_iteration_pass!(
            ETA,
            ETA5,
            ETA0,
            YNY,
            YNY5,
            YNY,
            YNY_inv_ETA,
            dt_initial,
            200;
            dtstep=200,
            dtcoefdn=0.5,
        )
        @test dt_pass == dt_initial
        @test isapprox(ETA, ETA5; rtol=1e-12)
    end

    @testset "PlasticCycleTracker: one common period over every tracked quantity" begin
        # First pass at which the tracker flags a cycle, or 0; fields(k) and scaled(k)
        # return the tuples of per-node and field-scaled arrays.
        function first_flag(fields, Y, dt, npass; window=10, scaled=k -> ())
            tr = Erebus.PlasticCycleTracker()
            Erebus.reset_plastic_cycle!(tr, fields(1), scaled(1), window)
            for k in 1:npass
                Erebus.plastic_cycle_record!(
                    tr, fields(k), scaled(k), Y(k), dt(k), window
                ) && return k
            end
            return 0
        end
        flat(v) = k -> v
        base = [3449.88, 803.96, 2415.1, 2574.79, 1006.14]
        tail5(k, amp) = base[mod1(k, 5)] * (1.0 + amp * sin(sqrt(2.0) * k))
        y5(amp) = k -> k <= 2 ? 5000.0 * k : tail5(k, amp)
        f5(amp) = k -> (fill(k <= 2 ? 1.0e21 : 1.0e19 * tail5(k, amp), 3, 3),)
        # Period-5 tail from pass 3 with 1e-12 aperiodic noise: max(10, 15) passes plus lag 5, pass 22.
        n1 = first_flag(f5(1.0e-12), y5(1.0e-12), flat(1.0e3), 60)
        @test n1 == 22
        n2 = first_flag(f5(1.0e-12), y5(1.0e-12), flat(1.0e3), 60; window=0)
        @test n2 == 0
        # Noise above the tolerance, in the residual or in the field, is not a cycle.
        n3 = first_flag(f5(1.0e-12), y5(1.0e-7), flat(1.0e3), 60)
        @test n3 == 0
        n4 = first_flag(f5(1.0e-7), y5(1.0e-12), flat(1.0e3), 60)
        @test n4 == 0
        # A constant tail from pass 3 is period 1: window 10 plus lag 1, pass 13.
        c1 = k -> k <= 2 ? 9.0 - k : 4.0
        n5 = first_flag(k -> ([c1(k)],), c1, flat(1.0), 30)
        @test n5 == 13
        # One node of 65x65 relaxing by 1e-4 per pass under a flat residual is not a cycle.
        function relax(amp)
            return k -> begin
                e = fill(1.0e21, 65, 65)
                e[33, 33] = 1.0e19 * (1.0 - amp)^k
                (e,)
            end
        end
        n6 = first_flag(relax(1.0e-4), flat(1.0e5), flat(1.0), 60)
        @test n6 == 0
        n7 = first_flag(relax(1.0e-12), flat(1.0e5), flat(1.0), 60)
        @test n7 == 11
        # Residual period 3 and field period 2: joint period 6, max(10, 18) + 6 = pass 24.
        y3 = k -> [1.0, 2.0, 3.0][mod1(k, 3)]
        f2 = k -> ([[5.0, 7.0][mod1(k, 2)]],)
        n8 = first_flag(f2, y3, flat(1.0), 40)
        @test n8 == 24
        # A second field or the time step that still relaxes blocks the stop.
        hidden = k -> (fill(1.0e19, 2, 2), fill(1.0 + 0.01 * k, 2, 2))
        n9 = first_flag(hidden, flat(1.0e5), flat(1.0), 60)
        @test n9 == 0
        n10 = first_flag(k -> (fill(1.0e19, 2),), flat(1.0e5), k -> 1.0 + 0.01 * k, 60)
        @test n10 == 0
        # Zero and Inf entries repeat exactly; NaN never matches.
        n11 = first_flag(k -> ([0.0, Inf, 1.0],), flat(1.0), flat(1.0), 30)
        @test n11 == 11
        n12 = first_flag(k -> ([NaN, 1.0],), flat(1.0), flat(1.0), 30)
        @test n12 == 0
        # A drift below rtol per pass that adds up above rtol over the run is not a cycle.
        decay = k -> 1.0e5 * (1.0 - 0.9e-9)^k
        n24 = first_flag(k -> ([1.0],), decay, flat(1.0), 60)
        @test n24 == 0
        n25 = first_flag(k -> ([decay(k)],), flat(1.0), flat(1.0), 60)
        @test n25 == 0
        # Period 8 drifting by 1e-10 per pass: 8e-10 per period, 1.6e-9 over 2 periods.
        drift8 = k -> ([Float64(mod1(k, 8)) * (1.0 + 1.0e-10 * k)],)
        n26 = first_flag(drift8, flat(1.0), flat(1.0), 80)
        @test n26 == 0
        # Drift slower than rtol over 16 passes but above rtol over the run: in the residual
        # (period 1 and period 9), in a per-node array, and with a 20-pass window.
        one_v = k -> ([1.0],)
        n27 = first_flag(one_v, k -> 1.0e5 * (1.0 - 1.05e-10)^k, flat(1.0), 80)
        @test n27 == 0
        y9 = k -> (1.0 + 0.1 * mod1(k, 9)) * (1.0 - 0.9e-9)^((k - 1) ÷ 9)
        n28 = first_flag(one_v, y9, flat(1.0), 80)
        @test n28 == 0
        n29 = first_flag(k -> ([1.0e5 * (1.0 - 1.05e-10)^k],), flat(1.0), flat(1.0), 80)
        @test n29 == 0
        # Blocks of 4 passes at 1, 1 + 0.99e-9 and 1 - 0.99e-9: every pass is within rtol
        # of pass 1, but the step at pass 9 (1.98e-9) breaks the match with the pass before.
        blocks = k -> ([1.0 + 0.99e-9 * (0.0, 1.0, -1.0)[(k - 1) ÷ 4 + 1]],)
        n33 = first_flag(blocks, flat(1.0), flat(1.0), 12)
        @test n33 == 0
        # Drift in a scaled array, and beside an Inf in a per-node array.
        sdrift = k -> (fill(1.0e3 * (1.0 - 1.05e-10)^k, 4),)
        n31 = first_flag(one_v, flat(1.0), flat(1.0), 80; scaled=sdrift)
        @test n31 == 0
        inf_drift = k -> ([Inf, 1.0e5 * (1.0 - 1.05e-10)^k],)
        n32 = first_flag(inf_drift, flat(1.0), flat(1.0), 80)
        @test n32 == 0
        n30 = first_flag(one_v, k -> 1.0e5 * (1.0 - 6.2e-11)^k, flat(1.0), 80; window=20)
        @test n30 == 0
        # Period 10: max(10, 30) + 10 = pass 40; period 11 lies beyond the longest period.
        n13 = first_flag(k -> ([Float64(mod1(k, 10))],), flat(1.0), flat(1.0), 80)
        @test n13 == 40
        n14 = first_flag(k -> ([Float64(mod1(k, 11))],), flat(1.0), flat(1.0), 120)
        @test n14 == 0
        # Inf never matches a finite value, in a per-node or a field-scaled array.
        inf_odd = k -> ([isodd(k) ? Inf : Float64(k)],)
        n15 = first_flag(inf_odd, flat(1.0), flat(1.0), 40)
        @test n15 == 0
        @test !Erebus._cycle_match(Inf, -Inf, 1.0e-9, 1.0)
        @test Erebus._cycle_match(-Inf, -Inf, 1.0e-9)
        inf_scaled = k -> ([Inf, 1.0 + 0.01 * k],)
        n16 = first_flag(k -> (), flat(1.0), flat(1.0), 40; scaled=inf_scaled)
        @test n16 == 0
        # 1e-7 noise on a node at 1e-6 of its field maximum: a cycle when the array is
        # field-scaled, not when it is tested node by node.
        tiny(k) = [-1.0, 1.0e-6 * (1.0 + 1.0e-7 * sin(sqrt(2.0) * k))]
        n17 = first_flag(k -> (), flat(1.0), flat(1.0), 40; scaled=k -> (tiny(k),))
        @test n17 == 11
        n17b = first_flag(
            k -> (), flat(1.0), flat(1.0), 40; scaled=k -> (reverse(tiny(k)),)
        )
        @test n17b == 11
        n18 = first_flag(k -> (tiny(k),), flat(1.0), flat(1.0), 40)
        @test n18 == 0
        # A yielding node at 1e15 Pa s in a 1e23 Pa s background relaxing by 1e-4 per pass.
        yielding = k -> begin
            e = fill(1.0e23, 65, 65)
            e[33, 33] = 1.0e15 * (1.0 - 1.0e-4)^k
            (e,)
        end
        n19 = first_flag(yielding, flat(1.0e5), flat(1.0), 60)
        @test n19 == 0
        # Each scaled array has its own scale: a pressure relaxing by 100 Pa per pass is
        # seen beside a large flux array.
        pr_relax = k -> (fill(1.0e3, 9), fill(1.0e6, 9) .- 100.0 * k)
        n20 = first_flag(k -> (), flat(1.0), flat(1.0), 40; scaled=pr_relax)
        @test n20 == 0
        small_noise = k -> (fill(1.0e6, 9), fill(1.0 + 1.0e-5 * sin(sqrt(2.0) * k), 9))
        n22 = first_flag(k -> (), flat(1.0), flat(1.0), 40; scaled=small_noise)
        @test n22 == 0
        # A reset clears the run counters; a state of the wrong length is refused.
        tr = Erebus.PlasticCycleTracker()
        one = ([1.0],)
        Erebus.reset_plastic_cycle!(tr, one, (), 4)
        hits = [Erebus.plastic_cycle_record!(tr, one, (), 1.0, 1.0, 4) for _ in 1:5]
        @test hits == [false, false, false, false, true]
        Erebus.reset_plastic_cycle!(tr, one, (), 4)
        @test !Erebus.plastic_cycle_record!(tr, one, (), 1.0, 1.0, 4)
        @test_throws ArgumentError Erebus.plastic_cycle_record!(
            tr, ([1.0, 2.0],), (), 1.0, 1.0, 4
        )
        @test_throws ArgumentError Erebus.plastic_cycle_record!(tr, (), one, 1.0, 1.0, 4)
        Erebus.reset_plastic_cycle!(tr, one, ([1.0, 2.0],), 4)
        @test_throws ArgumentError Erebus.plastic_cycle_record!(tr, one, one, 1.0, 1.0, 4)
        @test_throws DomainError Erebus.PlasticCycleTracker(; max_period=0)
        # A window larger than the one the ring was sized for is refused.
        Erebus.reset_plastic_cycle!(tr, one, (), 4)
        @test length(tr.ring) == 41
        @test_throws ArgumentError Erebus.plastic_cycle_record!(tr, one, (), 1.0, 1.0, 31)
        @test_throws ArgumentError Erebus.plastic_cycle_record!(tr, one, (), 1.0, 1.0, 5)
        @test_throws DomainError Erebus.reset_plastic_cycle!(tr, one, (), -1)
        @test_throws DomainError Erebus.plastic_cycle_record!(
            tr, one, (), 1.0, 1.0, 4; rtol=NaN
        )
        Erebus.reset_plastic_cycle!(tr, one, (), 4)
        hits0 = [
            Erebus.plastic_cycle_record!(tr, one, (), 1.0, 1.0, 4; rtol=0.0) for _ in 1:5
        ]
        @test hits0 == [false, false, false, false, true]
        # A drift below rtol per pass in the time step adds up over the run.
        n34 = first_flag(one_v, flat(1.0), k -> 1.0e5 * (1.0 + 1.05e-10 * k), 80)
        @test n34 == 0
        # One period only: a constant tail stops, a period-2 tail does not.
        tr1 = Erebus.PlasticCycleTracker(; max_period=1)
        Erebus.reset_plastic_cycle!(tr1, one, (), 10)
        @test length(tr1.ring) == 12
        hits1 = [Erebus.plastic_cycle_record!(tr1, one, (), 1.0, 1.0, 10) for _ in 1:11]
        @test findfirst(hits1) == 11
        Erebus.reset_plastic_cycle!(tr1, one, (), 10)
        alt1 = [
            Erebus.plastic_cycle_record!(tr1, ([Float64(isodd(k))],), (), 1.0, 1.0, 10) for
            k in 1:30
        ]
        @test !any(alt1)
        # A used tracker grows for a larger window.
        Erebus.reset_plastic_cycle!(tr, one, (), 50)
        @test length(tr.ring) == 61
        hits50 = [Erebus.plastic_cycle_record!(tr, one, (), 1.0, 1.0, 50) for _ in 1:51]
        @test findfirst(hits50) == 51
        Erebus.reset_plastic_cycle!(tr, one, (), 4)
        # Recording on after a stop never compares a pass with itself.
        for _ in 1:45
            Erebus.plastic_cycle_record!(tr, one, (), 1.0, 1.0, 4)
        end
        @test !Erebus.plastic_cycle_record!(tr, ([999.0],), (), 1.0, 1.0, 4)
        # After a stop, a ramp of 3e-11 per pass matches the pass before but leaves the
        # anchor 40 passes back by more than rtol at pass 34 of the ramp.
        Erebus.reset_plastic_cycle!(tr, one, (), 4)
        for _ in 1:45
            Erebus.plastic_cycle_record!(tr, one, (), 1.0, 1.0, 4)
        end
        ramp = [
            Erebus.plastic_cycle_record!(tr, ([1.0 + 3.0e-11 * j],), (), 1.0, 1.0, 4) for
            j in 1:40
        ]
        @test !ramp[34]
        Erebus.reset_plastic_cycle!(tr, one, ([1.0, 2.0],), 4)
        @test_throws DomainError Erebus.plastic_cycle_record!(
            tr, one, ([1.0, 2.0],), 1.0, 1.0, 4; rtol=-1.0
        )
        @test_throws DomainError Erebus.plastic_cycle_record!(
            tr, one, ([1.0, 2.0],), 1.0, 1.0, 4; rtol=Inf
        )
        @test_throws DomainError Erebus.plastic_cycle_record!(
            tr, one, ([1.0, 2.0],), 1.0, 1.0, -1
        )
        # A reset loop does not compare with states left from the previous loop.
        Erebus.reset_plastic_cycle!(tr, one, (), 4)
        for _ in 1:45
            Erebus.plastic_cycle_record!(tr, one, (), 1.0, 1.0, 4)
        end
        Erebus.reset_plastic_cycle!(tr, one, (), 4)
        hits = [Erebus.plastic_cycle_record!(tr, one, (), 1.0, 1.0, 4) for _ in 1:5]
        @test hits == [false, false, false, false, true]
        # The scale of a scaled array comes from that array, not from the per-node arrays.
        big = (fill(1.0e20, 2),)
        drift = k -> ([1.0 - 1.0e-4 * k],)
        n21 = first_flag(k -> big, flat(1.0), flat(1.0), 40; scaled=drift)
        @test n21 == 0
        # No allocation per pass once the ring is sized, also with Bool yield flags.
        eta = fill(1.0e21, 33, 33)
        yny = fill(false, 33, 33)
        vel = fill(1.0e-9, 33, 33)
        Erebus.reset_plastic_cycle!(tr, (eta, yny), (vel, vel), 10)
        Erebus.plastic_cycle_record!(tr, (eta, yny), (vel, vel), 1.0, 1.0, 10)
        bytes = @allocated Erebus.plastic_cycle_record!(
            tr, (eta, yny), (vel, vel), 1.0, 1.0, 10
        )
        @test bytes == 0
        # A mismatch restarts the run: 9 equal passes, 1 change, 5 equal passes is no cycle.
        steps = vcat(fill(1.0, 9), [2.0], fill(2.0, 5))
        n_restart = first_flag(k -> ([steps[k]],), flat(1.0), flat(1.0), length(steps))
        @test n_restart == 0
    end

    @testset "simulation_loop: plastic non-convergence retry and PlasticConvergenceError (N1)" begin
        cfg_path = joinpath(
            @__DIR__, "..", "configs", "magma_ocean_cooling_turb_on_32.toml"
        )
        cfg_base = load_config(cfg_path)
        tmpdir = mktempdir()
        cfg = SimulationConfig(
            grid=cfg_base.grid,
            geometry=cfg_base.geometry,
            time=TimeConfig(
                dt_initial=cfg_base.time.dt_initial,
                dt_longest=cfg_base.time.dt_longest,
                dtcoefdn=cfg_base.time.dtcoefdn,
                dtcoefup=cfg_base.time.dtcoefup,
                dtstep=cfg_base.time.dtstep,
                dxymax=cfg_base.time.dxymax,
                dxymax_fluid=cfg_base.time.dxymax_fluid,
                vpratio=cfg_base.time.vpratio,
                DTmax=cfg_base.time.DTmax,
                start_time=cfg_base.time.start_time,
                endtime=cfg_base.time.endtime,
                start_step=1,
                n_steps=2,
            ),
            solver=SolverConfig(
                max_plastic_iterations=1, max_dt_reductions=3, yerrmax=1e-20
            ),
            poroelasticity=cfg_base.poroelasticity,
            thermodynamics=cfg_base.thermodynamics,
            reaction=cfg_base.reaction,
            materials=cfg_base.materials,
            output=OutputConfig(mode=:off, output_dir=tmpdir),
            disk=cfg_base.disk,
            melting=cfg_base.melting,
            volatiles=VolatilesConfig(initial_water_wtpct=2.0),
            magma_degassing=MagmaOceanDegassingConfig(active=true, mode=:dynamic_flux),
        )
        err = try
            simulation_loop(cfg; output_path=tmpdir)
            nothing
        catch e
            e
        end
        @test err isa PlasticConvergenceError
        @test err.step == 2
        @test isfinite(err.residual)
        @test isfinite(err.dt)
        @test occursin("Plastic iterations failed to converge", sprint(showerror, err))
        @test occursin("at step 2", sprint(showerror, err))
    end

    @testset "compute_fluid_velocities!(): ghost boundary reset idempotence" begin
        c_fv = GridCoordinates(GridConfig(Nx=8, Ny=8, xsize=80000.0, ysize=80000.0))
        PHIX_fv = fill(0.1, c_fv.Ny1, c_fv.Nx1)
        PHIY_fv = fill(0.1, c_fv.Ny1, c_fv.Nx1)
        qxD_fv = fill(1.0e-10, c_fv.Ny1, c_fv.Nx1)
        qyD_fv = fill(-2.0e-10, c_fv.Ny1, c_fv.Nx1)
        vx_fv = fill(3.0e-9, c_fv.Ny1, c_fv.Nx1)
        vy_fv = fill(-4.0e-9, c_fv.Ny1, c_fv.Nx1)
        vxf_fv = fill(99.0, c_fv.Ny1, c_fv.Nx1)
        vyf_fv = fill(-99.0, c_fv.Ny1, c_fv.Nx1)

        Erebus.compute_fluid_velocities!(
            PHIX_fv, PHIY_fv, qxD_fv, qyD_fv, vx_fv, vy_fv, vxf_fv, vyf_fv; coords=c_fv
        )
        vxf_pass1 = copy(vxf_fv)
        vyf_pass1 = copy(vyf_fv)

        Erebus.compute_fluid_velocities!(
            PHIX_fv, PHIY_fv, qxD_fv, qyD_fv, vx_fv, vy_fv, vxf_fv, vyf_fv; coords=c_fv
        )
        @test isapprox(vxf_fv, vxf_pass1; rtol=1e-12, atol=1e-20)
        @test isapprox(vyf_fv, vyf_pass1; rtol=1e-12, atol=1e-20)
        @test all(x -> isapprox(x, 3.0e-9; rtol=1e-12), vxf_fv[:, c_fv.Nx1])
        @test all(x -> isapprox(x, -4.0e-9; rtol=1e-12), vyf_fv[c_fv.Ny1, :])
    end

    @testset "compute_adiabatic_heating!(): zero pressure gradient and ghost reset" begin
        c_ha = GridCoordinates(GridConfig(Nx=8, Ny=8, xsize=80000.0, ysize=80000.0))
        HA_test = fill(42.0, c_ha.Ny1, c_ha.Nx1)
        tk1_ha = fill(1200.0, c_ha.Ny1, c_ha.Nx1)
        ALPHA_ha = fill(3.0e-5, c_ha.Ny1, c_ha.Nx1)
        ALPHAF_ha = fill(2.0e-4, c_ha.Ny1, c_ha.Nx1)
        PHI_ha = fill(0.05, c_ha.Ny1, c_ha.Nx1)
        vx_ha = [1.0e-8 * j for i in 1:c_ha.Ny1, j in 1:c_ha.Nx1]
        vy_ha = [-2.0e-8 * i for i in 1:c_ha.Ny1, j in 1:c_ha.Nx1]
        vxf_ha = 2.0 .* vx_ha
        vyf_ha = 2.0 .* vy_ha
        ps_ha = fill(1.0e7, c_ha.Ny1, c_ha.Nx1)
        pf_ha = fill(5.0e6, c_ha.Ny1, c_ha.Nx1)

        ret_ha = Erebus.compute_adiabatic_heating!(
            HA_test,
            tk1_ha,
            ALPHA_ha,
            ALPHAF_ha,
            PHI_ha,
            vx_ha,
            vy_ha,
            vxf_ha,
            vyf_ha,
            ps_ha,
            pf_ha;
            coords=c_ha,
        )
        @test ret_ha === nothing
        @test all(iszero, HA_test)
    end
    @testset "Anderson acceleration: known answers of the type II update" begin
        # Period-2 Picard map G(x) = c - x: the second update lands on the fixed point c / 2.
        c = [2.0, -4.0, 6.0]
        h = Erebus.AndersonHistory(3, 3)
        x = [10.0, 3.0, -1.0]
        xn = similar(x)
        @test !Erebus.anderson_mix!(xn, x, c .- x, h, ones(3))
        @test isapprox(xn, c .- x; rtol=0, atol=0)
        x = copy(xn)
        @test Erebus.anderson_mix!(xn, x, c .- x, h, ones(3))
        @test isapprox(xn, c ./ 2; atol=1.0e-12)
        # Plain Picard stays on the 2-cycle: x and c - x never meet c / 2.
        @test !isapprox(x, c ./ 2; atol=1.0)

        # Linear contraction, 3 unknowns, depth 3: exact at update 4 (Walker and Ni 2011).
        A = [0.8 0.1 0.0; 0.0 0.5 0.1; 0.0 0.0 -0.7]
        b = [1.0, -2.0, 3.0]
        xstar = (I - A) \ b
        h = Erebus.AndersonHistory(3, 3)
        x = zeros(3)
        xp = zeros(3)
        for _ in 1:4
            Erebus.anderson_mix!(xn, x, A * x + b, h, ones(3))
            x .= xn
            xp .= A * xp + b
        end
        @test norm(x - xstar) < 1.0e-12
        @test !isapprox(xp, xstar; atol=0.4)
        @test 1.0 < norm(xstar) < 10.0
    end

    @testset "Anderson acceleration: weighted least squares and history ring" begin
        # Reference: Walker and Ni (2011, Section 3) update, solved on the stored iterates.
        n, depth = 5, 2
        Gmap(x) = 0.5 .* sin.(x) .+ [1.0, 2.0, 3.0, 4.0, 5.0] .+ 0.3 .* circshift(x, 1)
        w = [1.0, 2.0, 0.5, 1.0, 3.0]
        h = Erebus.AndersonHistory(depth, n)
        xs = [zeros(n)]
        xn = zeros(n)
        for _ in 1:4
            Erebus.anderson_mix!(xn, xs[end], Gmap(xs[end]), h, w)
            push!(xs, copy(xn))
        end
        # Update 5 uses only the last 2 difference columns (ring of depth 2).
        f = [Gmap(x) - x for x in xs]
        dX = hcat(xs[4] - xs[3], xs[5] - xs[4])
        dF = hcat(f[4] - f[3], f[5] - f[4])
        gam = (w .* dF) \ (w .* f[5])
        ref = Gmap(xs[5]) - (dX + dF) * gam
        @test Erebus.anderson_mix!(xn, xs[5], Gmap(xs[5]), h, w)
        @test isapprox(xn, ref; rtol=1.0e-10)
        # The weights change the answer: unit weights give a different update.
        gam1 = dF \ f[5]
        @test !isapprox(Gmap(xs[5]) - (dX + dF) * gam1, ref; atol=1.0e-8)
        # All-zero history column: the update falls back to G and keeps the iteration going.
        h = Erebus.AndersonHistory(2, 2)
        x0 = [1.0, 1.0]
        Erebus.anderson_mix!(xn[1:2], x0, x0 .+ 1.0, h, ones(2))
        x1 = [2.0, 2.0]
        xz = zeros(2)
        @test !Erebus.anderson_mix!(xz, x1, x1 .+ 1.0, h, ones(2))
        @test isapprox(xz, x1 .+ 1.0; atol=0)
        # The zero column is dropped beside an independent one.
        x2 = [3.0, 2.5]
        @test Erebus.anderson_mix!(xz, x2, [5.0, 2.0], h, ones(2))
        @test all(isfinite, xz)
    end

    @testset "Anderson acceleration: fallbacks and contracts" begin
        h = Erebus.AndersonHistory(2, 3)
        xn = zeros(3)
        Erebus.anderson_mix!(xn, zeros(3), ones(3), h, ones(3))
        Erebus.anderson_mix!(xn, ones(3), [2.0, 3.0, 1.5], h, ones(3))
        @test h.ncol == 1
        # A non-finite G returns G and clears the history.
        Gbad = [1.0, NaN, 1.0]
        @test !Erebus.anderson_mix!(xn, ones(3), Gbad, h, ones(3))
        @test isnan(xn[2])
        @test h.ncol == 0
        # Nearly parallel difference columns give a huge gamma: return G, clear history.
        h = Erebus.AndersonHistory(2, 3)
        v = [1.0, 0.0, 0.0]
        u = [0.0, 1.0, 0.0]
        x0 = zeros(3)
        Erebus.anderson_mix!(xn, x0, x0 .+ u, h, ones(3))
        Erebus.anderson_mix!(xn, x0, x0 .+ u .+ v, h, ones(3))
        Gl = x0 .+ (1.0 + 1.0e-9) .* u .+ 2 .* v
        @test !Erebus.anderson_mix!(xn, x0, Gl, h, ones(3))
        @test isapprox(xn, Gl; atol=0)
        @test h.ncol == 0
        # Depth 0 returns G.
        h0 = Erebus.AndersonHistory(0, 3)
        @test !Erebus.anderson_mix!(xn, ones(3), [4.0, 5.0, 6.0], h0, ones(3))
        @test isapprox(xn, [4.0, 5.0, 6.0]; atol=0)
        # Contracts.
        @test_throws DomainError Erebus.AndersonHistory(-1, 3)
        @test_throws DomainError Erebus.AndersonHistory(4, 3)
        @test_throws DimensionMismatch Erebus.anderson_mix!(
            zeros(2), ones(3), ones(3), h, ones(3)
        )
        @test_throws DimensionMismatch Erebus.anderson_mix!(
            xn, ones(3), ones(3), h, ones(2)
        )
        @test_throws DomainError Erebus.anderson_mix!(
            xn, ones(3), ones(3), h, [1.0, -1.0, 1.0]
        )
        @test_throws DomainError Erebus.anderson_mix!(
            xn, ones(3), ones(3), h, [1.0, Inf, 1.0]
        )
    end

    @testset "Anderson acceleration: stagnation stop of the plastic loop" begin
        h = Erebus.AndersonHistory(2, 3)
        Erebus.reset_anderson!(h)
        # Minimum at pass 2, then a plateau: stop at pass 2 + 3 with a window of 3.
        Ys = [5.0, 3.0, 3.0, 4.0, 3.0, 3.5, 2.0]
        stops = [Erebus.anderson_stall_record!(h, Y, 1.0, 3) for Y in Ys]
        @test stops == [false, false, false, false, true, true, false]
        @test findfirst(stops) == 5
        # Round-off jitter below the relative threshold does not count as progress.
        Erebus.reset_anderson!(h)
        jit = [1.0, 1.0 - 1.0e-15, 1.0 - 2.0e-15, 1.0 - 3.0e-15]
        @test isequal(
            [Erebus.anderson_stall_record!(h, Y, 1.0, 3) for Y in jit],
            [false, false, false, true],
        )
        # A time step change restarts the count; NaN is no progress.
        Erebus.reset_anderson!(h)
        @test !Erebus.anderson_stall_record!(h, 1.0, 1.0, 2)
        @test !Erebus.anderson_stall_record!(h, 1.0, 1.0, 2)
        @test !Erebus.anderson_stall_record!(h, 1.0, 0.5, 2)
        @test !Erebus.anderson_stall_record!(h, NaN, 0.5, 2)
        @test Erebus.anderson_stall_record!(h, 1.0, 0.5, 2)
        @test_throws DomainError Erebus.anderson_stall_record!(h, 1.0, 1.0, 0)
    end

    @testset "Anderson acceleration: viscosity ratio packing keeps yield flags" begin
        ETA0 = [1.0e19 1.0e21; 1.0e20 3.3e19]
        ETA = [1.0e19 1.0e15; 2.0e18 3.3e19]
        s = zeros(4)
        Erebus.anderson_pack_viscosity!(s, ETA, ETA0, ETA .< ETA0)
        # Unyielded nodes pack to exactly 0, yielded nodes below 0.
        @test count(iszero, s) == 2
        @test isapprox(s[3], log(1.0e15 / 1.0e21); rtol=1.0e-12)
        @test isapprox(s[2], log(2.0e18 / 1.0e20); rtol=1.0e-12)
        E = similar(ETA)
        Y = zeros(Bool, 2, 2)
        Yi = zeros(2, 2)
        Erebus.anderson_unpack_viscosity!(E, Y, Yi, s, ETA0, 1.0e12, 1.0e23)
        @test isapprox(E, ETA; rtol=1.0e-12)
        @test Y == [false true; true false]
        @test isapprox(Yi[1, 2], 1.0e15^-1; rtol=1.0e-12)
        @test iszero(Yi[1, 1])
        # Extrapolated values: s > 0 is unyielded at ETA0, s = -Inf clamps to etamin.
        s2 = [0.3, -Inf, -1.0e-14, -50.0]
        Erebus.anderson_unpack_viscosity!(E, Y, Yi, s2, ETA0, 1.0e12, 1.0e23)
        @test isapprox(E[1, 1], 1.0e19; rtol=0)
        @test isapprox(E[2, 1], 1.0e12; rtol=0)
        @test !Y[1, 2] && isapprox(E[1, 2], 1.0e21; rtol=0)
        @test Y[2, 2] && isapprox(E[2, 2], 1.0e12; rtol=0)
        # etamax below ETA0: unyielded nodes keep ETA0, yielded nodes cap at etamax.
        Erebus.anderson_unpack_viscosity!(
            E, Y, Yi, [0.0, -1.0, 0.0, -1.0], ETA0, 1.0e12, 1.0e19
        )
        @test isapprox(E[1, 2], 1.0e21; rtol=0) && !Y[1, 2]
        @test isapprox(E[2, 2], 1.0e19; rtol=0) && Y[2, 2]
        # Invariants: no ETA above ETA0, no ETA below ETA0 without a yield flag.
        @test !any(E .> ETA0)
        @test !any((E .< ETA0) .& .!Y)
        @test_throws DimensionMismatch Erebus.anderson_pack_viscosity!(
            zeros(3), ETA, ETA0, ETA .< ETA0
        )
    end

    @testset "Anderson acceleration: yield flags at the viscosity limits" begin
        # Yielding nodes clamped to etamin at or above ETA0 keep their flag, as in the plain loop.
        etamin, etamax = 1.0e12, 1.0e23
        ETA0 = [1.0e12, 1.0e11, 1.0e19, 1.0e12]
        ETA = [1.0e12, 1.0e12, 1.0e19, 1.0e12]
        YNY = [true, true, false, false]
        s = zeros(4)
        Erebus.anderson_pack_viscosity!(s, ETA, ETA0, YNY)
        @test all(<(-1.0e-12), s[1:2]) && iszero(s[3]) && iszero(s[4])
        E, Y, Yi = zeros(4), falses(4), zeros(4)
        Erebus.anderson_unpack_viscosity!(E, Y, Yi, s, ETA0, etamin, etamax)
        @test Y == YNY
        @test isapprox(E, ETA; rtol=0, atol=0)
        @test isapprox(Yi[1:2], [1.0, 1.0] ./ etamin; rtol=0) && iszero(Yi[3])
        # A mixed value below ETA0 < etamin still yields at etamin.
        Erebus.anderson_unpack_viscosity!(
            E, Y, Yi, [-3.0, -3.0, -3.0, -3.0], ETA0, etamin, etamax
        )
        @test isapprox(E[2], etamin; rtol=0, atol=0) && Y[2]
        @test_throws DimensionMismatch Erebus.anderson_pack_viscosity!(
            s, ETA, ETA0, YNY[1:3]
        )
    end

    @testset "Anderson acceleration: time step round-off and argument checks" begin
        # A time step drift far below 1e-12 does not restart the stall count.
        h = Erebus.AndersonHistory(2, 3)
        Erebus.reset_anderson!(h)
        dt = 1.0e10
        stops = Bool[]
        for _ in 1:6
            push!(stops, Erebus.anderson_stall_record!(h, 500.0, dt, 3))
            dt = prevfloat(dt)
        end
        @test stops == [false, false, false, true, true, true]
        @test !Erebus.anderson_dt_changed(prevfloat(1.0e10), 1.0e10)
        @test Erebus.anderson_dt_changed(0.5e10, 1.0e10)
        @test Erebus.anderson_dt_changed(1.0e10, NaN)
        # The same non-finite time step on every pass still counts toward the stop.
        @test !Erebus.anderson_dt_changed(NaN, NaN)
        Erebus.reset_anderson!(h)
        nan_stops = [Erebus.anderson_stall_record!(h, 500.0, NaN, 3) for _ in 1:4]
        @test findfirst(nan_stops) == 4
        # A drift below 1e-12 per pass that adds up over passes does not restart the count.
        Erebus.reset_anderson!(h)
        dt = 1.0e10
        stops = Bool[]
        for _ in 1:8
            push!(stops, Erebus.anderson_stall_record!(h, 500.0, dt, 3))
            dt *= 1.0 - 6.0e-13
        end
        @test findfirst(stops) == 4
        # The next iterate must not share memory with the iterate or the map value.
        x, G, w = [1.0, 2.0, 3.0], [2.0, 2.0, 2.0], ones(3)
        @test_throws ArgumentError Erebus.anderson_mix!(x, x, G, h, w)
        @test_throws ArgumentError Erebus.anderson_mix!(G, x, G, h, w)
        @test_throws ArgumentError Erebus.anderson_mix!(w, x, G, h, w)
        # An overflowing difference column is dropped, not kept for the next pass.
        Erebus.reset_anderson!(h)
        xn = zeros(3)
        wz = [0.0, 1.0, 1.0]
        Erebus.anderson_mix!(xn, zeros(3), [-1.0e308, 1.0, 1.0], h, wz)
        @test !Erebus.anderson_mix!(xn, [0.0, 1.0, 1.0], [1.0e308, 3.0, 2.5], h, wz)
        @test h.ncol == 0
        Erebus.anderson_mix!(xn, [0.0, 3.0, 2.5], [0.0, 3.5, 2.6], h, wz)
        @test h.ncol == 1 && all(isfinite, view(h.dF, :, 1:h.ncol))
        @test all(isfinite, xn)
        # An overflowing iterate difference is dropped as well.
        Erebus.reset_anderson!(h)
        Erebus.anderson_mix!(xn, [-1.0e308, 0.0, 0.0], [-1.0e308, 0.0, 0.0], h, wz)
        Erebus.anderson_mix!(xn, [1.0e308, 1.0, 1.0], [1.0e308, 1.0, 1.0], h, wz)
        @test h.ncol == 0
    end

    @testset "Damped Type II Anderson and Log-Resistance Helpers" begin
        # Default beta=1.0, residual_cap=Inf matches undamped branch bit-for-bit across pass 1 and pass 2+.
        h_leg = Erebus.AndersonHistory(2, 2)
        h_def = Erebus.AndersonHistory(2, 2)
        xn_leg = zeros(2)
        xn_def = zeros(2)
        w2 = ones(2)
        @test !Erebus.anderson_mix!(xn_leg, [1.0e16, 2.0], [1.0, 3.0], h_leg, w2)
        @test !Erebus.anderson_mix!(
            xn_def, [1.0e16, 2.0], [1.0, 3.0], h_def, w2; beta=1.0, residual_cap=Inf
        )
        @test isequal(xn_leg, xn_def)
        @test isequal(xn_def[1], 1.0)
        # Multi-pass undamped check exercises _anderson_apply! with ncol >= 1 against exact G - (dX+dF)*gamma.
        Erebus.reset_anderson!(h_leg)
        Erebus.reset_anderson!(h_def)
        x0, G0 = [0.0, 0.0], [1.0, -2.0]
        x1, G1 = [1.0, -2.0], [1.5, -1.0]
        x2, G2 = [1.2, -1.4], [1.3, -1.2]
        Erebus.anderson_mix!(xn_leg, x0, G0, h_leg, w2)
        Erebus.anderson_mix!(xn_def, x0, G0, h_def, w2; beta=1.0, residual_cap=Inf)
        @test Erebus.anderson_mix!(xn_leg, x1, G1, h_leg, w2)
        @test Erebus.anderson_mix!(xn_def, x1, G1, h_def, w2; beta=1.0, residual_cap=Inf)
        @test isequal(xn_leg, xn_def)
        dX1 = x1 - x0
        dF1 = (G1 - x1) - (G0 - x0)
        gamma1 = dot(dF1, G1 - x1) / dot(dF1, dF1)
        @test isapprox(xn_def, G1 - (dX1 + dF1) * gamma1; atol=1.0e-14, rtol=0.0)
        @test Erebus.anderson_mix!(xn_leg, x2, G2, h_leg, w2)
        @test Erebus.anderson_mix!(xn_def, x2, G2, h_def, w2; beta=1.0, residual_cap=Inf)
        @test isequal(xn_leg, xn_def)
        @test h_def.ncol == 2

        # Pass-1 damped fallback applies x + clamp(beta * f, -residual_cap, residual_cap).
        h_fb = Erebus.AndersonHistory(2, 2)
        xn_fb = zeros(2)
        beta_v = [1.0, 0.2]
        cap_v = [1.5, 1.5]
        @test !Erebus.anderson_mix!(
            xn_fb, [0.0, 0.0], [-10.0, -5.0], h_fb, w2; beta=beta_v, residual_cap=cap_v
        )
        @test isapprox(xn_fb, [-1.5, -1.0]; atol=1.0e-15, rtol=0.0)
        # Pass-2 damped Anderson step matches exact analytical xb + clamp(beta * fb, -cap, cap).
        @test Erebus.anderson_mix!(
            xn_fb, [1.0, -1.0], [2.0, -2.0], h_fb, w2; beta=beta_v, residual_cap=cap_v
        )
        gamma_exact = 7.0 / 137.0
        xb_exact = [1.0, -1.0] - gamma_exact * [1.0, -1.0]
        fb_exact = [1.0, -1.0] - gamma_exact * [11.0, 4.0]
        xnext_exact = xb_exact + clamp.(beta_v .* fb_exact, -cap_v, cap_v)
        @test h_fb.ncol == 1
        @test isapprox(xn_fb, xnext_exact; atol=1.0e-14, rtol=0.0)
        # Pass-2 with binding residual_cap on component 1 only (both + and - sides) keeps xb exact.
        h_cap = Erebus.AndersonHistory(2, 2)
        xn_cap = zeros(2)
        Erebus.anderson_mix!(
            xn_cap,
            [0.0, 0.0],
            [3.0, 1.0],
            h_cap,
            w2;
            beta=[1.0, 0.5],
            residual_cap=[0.5, 5.0],
        )
        @test Erebus.anderson_mix!(
            xn_cap,
            [1.0, 0.0],
            [5.0, 4.0],
            h_cap,
            w2;
            beta=[1.0, 0.5],
            residual_cap=[0.5, 5.0],
        )
        dXc = [1.0, 0.0]
        dFc = [1.0, 3.0]
        gc = dot(dFc, [4.0, 4.0]) / dot(dFc, dFc)
        xbc = [1.0, 0.0] - gc * dXc
        fbc = [4.0, 4.0] - gc * dFc
        @test isapprox(fbc[1], 2.4; atol=1.0e-14, rtol=0.0)
        @test isapprox(fbc[2], -0.8; atol=1.0e-14, rtol=0.0)
        @test isapprox(xn_cap, xbc + [0.5, 0.5 * fbc[2]]; atol=1.0e-14, rtol=0.0)
        # Negative-side binding clamp on component 1 verifies two-sided clamping in _anderson_apply!.
        h_cap_neg = Erebus.AndersonHistory(2, 2)
        xn_cap_neg = zeros(2)
        Erebus.anderson_mix!(
            xn_cap_neg,
            [0.0, 0.0],
            [-3.0, -1.0],
            h_cap_neg,
            w2;
            beta=[1.0, 0.5],
            residual_cap=[0.5, 5.0],
        )
        @test Erebus.anderson_mix!(
            xn_cap_neg,
            [1.0, 0.0],
            [-3.0, -4.0],
            h_cap_neg,
            w2;
            beta=[1.0, 0.5],
            residual_cap=[0.5, 5.0],
        )
        fbc_neg = [-4.0, -4.0] - gc * [-1.0, -3.0]
        @test isapprox(fbc_neg[1], -2.4; atol=1.0e-14, rtol=0.0)
        @test isapprox(xn_cap_neg, xbc + [-0.5, 0.5 * fbc_neg[2]]; atol=1.0e-14, rtol=0.0)

        # Fixed point x = G(x) stays invariant even with non-empty history.
        h_fp = Erebus.AndersonHistory(2, 2)
        xn_fp = zeros(2)
        Erebus.anderson_mix!(
            xn_fp, [0.0, 0.0], [1.0, -2.0], h_fp, w2; beta=beta_v, residual_cap=cap_v
        )
        Erebus.anderson_mix!(
            xn_fp, [0.5, -0.5], [1.0, -1.0], h_fp, w2; beta=beta_v, residual_cap=cap_v
        )
        Erebus.anderson_mix!(
            xn_fp, [0.25, -0.25], [0.25, -0.25], h_fp, w2; beta=beta_v, residual_cap=cap_v
        )
        @test isapprox(xn_fp, [0.25, -0.25]; atol=1.0e-14, rtol=0.0)

        # Contraction on a stiff non-contractive coupled map (L = 15, where undamped Picard diverges).
        A_stiff = [-14.0 1.0; 1.0 -14.0]
        x_star = [-2.0, -3.0]
        G_stiff(x) = x_star + A_stiff * (x - x_star)
        h_stiff = Erebus.AndersonHistory(2, 2)
        x_it = [0.0, 0.0]
        xn_it = zeros(2)
        mixed_any = false
        for _ in 1:40
            m_ok = Erebus.anderson_mix!(
                xn_it, x_it, G_stiff(x_it), h_stiff, w2; beta=0.2, residual_cap=1.5
            )
            mixed_any |= m_ok
            copyto!(x_it, xn_it)
        end
        @test mixed_any
        @test isapprox(x_it, x_star; atol=1.0e-10, rtol=1.0e-10)

        # Input domain, dimension, and aliasing contracts for beta and residual_cap.
        h_err = Erebus.AndersonHistory(2, 2)
        x_e, G_e, xn_e = [0.0, 0.0], [1.0, 1.0], zeros(2)
        @test_throws DomainError Erebus.anderson_mix!(xn_e, x_e, G_e, h_err, w2; beta=0.0)
        @test_throws DomainError Erebus.anderson_mix!(xn_e, x_e, G_e, h_err, w2; beta=1.2)
        @test_throws DomainError Erebus.anderson_mix!(xn_e, x_e, G_e, h_err, w2; beta=NaN)
        @test_throws DomainError Erebus.anderson_mix!(
            xn_e, x_e, G_e, h_err, w2; residual_cap=0.0
        )
        @test_throws DomainError Erebus.anderson_mix!(
            xn_e, x_e, G_e, h_err, w2; residual_cap=NaN
        )
        @test_throws DimensionMismatch Erebus.anderson_mix!(
            xn_e, x_e, G_e, h_err, w2; beta=[0.2]
        )
        @test_throws DimensionMismatch Erebus.anderson_mix!(
            xn_e, x_e, G_e, h_err, w2; residual_cap=[1.5]
        )
        @test_throws DomainError Erebus.anderson_mix!(
            xn_e, x_e, G_e, h_err, w2; beta=[0.2, 0.0]
        )
        @test_throws DomainError Erebus.anderson_mix!(
            xn_e, x_e, G_e, h_err, w2; residual_cap=[1.5, -0.1]
        )
        @test_throws ArgumentError Erebus.anderson_mix!(
            beta_v, x_e, G_e, h_err, w2; beta=beta_v
        )
        @test_throws ArgumentError Erebus.anderson_mix!(
            cap_v, x_e, G_e, h_err, w2; residual_cap=cap_v
        )
        # Non-finite damped Anderson update falls back to damped Picard and clears history.
        h_nf = Erebus.AndersonHistory(2, 2)
        xn_nf = zeros(2)
        Erebus.anderson_mix!(
            xn_nf, [0.0, 0.0], [1.0, 2.0], h_nf, w2; beta=0.2, residual_cap=1.5
        )
        Erebus.anderson_mix!(
            xn_nf, [1.0, 2.0], [3.0, 5.0], h_nf, w2; beta=0.2, residual_cap=1.5
        )
        h_nf.dX[1, 1] = NaN
        @test !Erebus.anderson_mix!(
            xn_nf, [2.0, 3.0], [12.0, 4.0], h_nf, w2; beta=0.2, residual_cap=1.5
        )
        @test h_nf.ncol == 0
        @test isapprox(xn_nf, [3.5, 3.2]; atol=1.0e-14, rtol=0.0)

        # Log-resistance pack, unpack, clamping, and residual helpers on internal faces only.
        Ny1, Nx1 = 5, 5
        r_floor = 1.0e4
        RX_base = fill(1.0e12, Ny1, Nx1)
        @test_throws DimensionMismatch Erebus.anderson_pack_resistance!(
            zeros(4), RX_base, RX_base, r_floor, 2:4, 2:3
        )
        @test_throws DimensionMismatch Erebus.anderson_pack_resistance!(
            zeros(25), zeros(4, 4), RX_base, r_floor, 2:4, 2:3
        )
        @test_throws DomainError Erebus.anderson_pack_resistance!(
            zeros(25), RX_base, RX_base, 0.0, 2:4, 2:3
        )
        @test_throws DimensionMismatch Erebus.anderson_unpack_resistance!(
            zeros(4, 4), zeros(25), RX_base, r_floor, 2:4, 2:3
        )
        @test_throws DimensionMismatch Erebus.anderson_unpack_resistance!(
            zeros(5, 5), zeros(4), RX_base, r_floor, 2:4, 2:3
        )
        @test_throws DomainError Erebus.anderson_unpack_resistance!(
            zeros(5, 5), zeros(25), RX_base, -1.0, 2:4, 2:3
        )
        @test_throws DimensionMismatch Erebus.hydrofracture_resistance_residual(
            zeros(4, 4), RX_base, RX_base, RX_base, RX_base, RX_base
        )
        RX_base[2, 2] = 5.0e3 # below r_floor
        RX_base[3, 2] = 0.0 # non-positive face
        RX_cur = copy(RX_base)
        RX_cur[2, 2] = r_floor
        RX_cur[2, 3] = 1.0e6 # low-porosity drop below 1e-5 * RX_base
        RX_cur[1, 1] = 1.0e8 # ghost face must be ignored
        s_rx = zeros(length(RX_base))
        i_rng = 2:(Ny1 - 1)
        j_rng = 2:(Nx1 - 2)
        Erebus.anderson_pack_resistance!(s_rx, RX_cur, RX_base, r_floor, i_rng, j_rng)
        @test isequal(s_rx[1], 0.0)
        @test isapprox(s_rx[2 + (3 - 1) * Ny1], log(1.0e-6); atol=1.0e-14, rtol=0.0)
        @test isapprox(s_rx[2 + (2 - 1) * Ny1], log(2.0); atol=1.0e-14, rtol=0.0)
        @test isequal(s_rx[3 + (2 - 1) * Ny1], 0.0)

        # Unpack enforces [r_floor, max(r0, r_floor)] and preserves ghost/non-positive faces.
        s_test = copy(s_rx)
        s_test[2 + (3 - 1) * Ny1] = -40.0 # below floor
        s_test[2 + (2 - 1) * Ny1] = -5.0 # below floor when r0 < r_floor
        s_test[3 + (3 - 1) * Ny1] = 5.0 # above r0
        RX_out = zeros(Ny1, Nx1)
        Erebus.anderson_unpack_resistance!(RX_out, s_test, RX_base, r_floor, i_rng, j_rng)
        @test isapprox(RX_out[2, 3], r_floor; rtol=1.0e-14)
        @test isapprox(RX_out[2, 2], r_floor; rtol=1.0e-14)
        @test isapprox(RX_out[3, 3], RX_base[3, 3]; rtol=1.0e-14)
        @test isequal(RX_out[1, 1], RX_base[1, 1])
        @test isequal(RX_out[3, 2], 0.0)

        # Resistance consistency residual checks active internal faces only.
        RY_base = fill(1.0e10, Ny1, Nx1)
        RY_cur = copy(RY_base)
        RX_raw = copy(RX_cur)
        RY_raw = copy(RY_cur)
        RX_raw[1, 1] = 1.0e2 # ghost perturbation ignored
        RY_raw[2, 2] = RY_cur[2, 2] * exp(-0.12)
        dlnR = Erebus.hydrofracture_resistance_residual(
            RX_raw, RY_raw, RX_cur, RY_cur, RX_base, RY_base
        )
        @test isapprox(dlnR, 0.12; atol=1.0e-14, rtol=0.0)
        RY_raw[2, 2] = RY_cur[2, 2]
        @test isequal(
            Erebus.hydrofracture_resistance_residual(
                RX_raw, RY_raw, RX_cur, RY_cur, RX_base, RY_base
            ),
            0.0,
        )
        # Non-finite raw or current resistance on any active x- or y-face returns Inf.
        RX_nan = copy(RX_raw)
        RX_nan[2, 3] = NaN
        @test isinf(
            Erebus.hydrofracture_resistance_residual(
                RX_nan, RY_raw, RX_cur, RY_cur, RX_base, RY_base
            ),
        )
        RY_nan = copy(RY_raw)
        RY_nan[2, 2] = NaN
        @test isinf(
            Erebus.hydrofracture_resistance_residual(
                RX_raw, RY_nan, RX_cur, RY_cur, RX_base, RY_base
            ),
        )
        RX_cur_bad = copy(RX_cur)
        RX_cur_bad[2, 3] = Inf
        @test isinf(
            Erebus.hydrofracture_resistance_residual(
                RX_raw, RY_raw, RX_cur_bad, RY_cur, RX_base, RY_base
            ),
        )

        # compute_nodal_adjustment! zeroes YERRNOD[iplast] when no nodes yield (ynpl == 0).
        ETA_z = fill(1.0e19, 3, 3)
        ETA0_z = copy(ETA_z)
        ETA5_z = copy(ETA_z)
        GGG_z = fill(1.0e10, 3, 3)
        SXX_z = zeros(4, 4)
        SXY_z = zeros(3, 3)
        pr_z = fill(1.0e6, 4, 4)
        pf_z = fill(1.0e5, 4, 4)
        COH_z = fill(1.0e8, 3, 3)
        TEN_z = fill(1.0e7, 3, 3)
        FRI_z = fill(0.6, 3, 3)
        YNY_z = zeros(Int, 3, 3)
        YNY5_z = zeros(Int, 3, 3)
        YERR_z = fill(999.0, 5)
        DSY_z = zeros(3, 3)
        ok_z = Erebus.compute_nodal_adjustment!(
            ETA_z,
            ETA0_z,
            ETA5_z,
            GGG_z,
            SXX_z,
            SXY_z,
            pr_z,
            pf_z,
            COH_z,
            TEN_z,
            FRI_z,
            YNY_z,
            YNY5_z,
            YERR_z,
            DSY_z,
            1.0e6,
            2,
        )
        @test ok_z
        @test isequal(YERR_z[2], 0.0)
        @test isequal(YERR_z[1], 999.0)
    end

    @testset "Adaptive Sign-Flip Trust-Radius Log-Relaxation" begin
        # Constructor defaults (0.65, 1.25, 1e-12), zero-length support, and invalid scalar guards.
        st0 = Erebus.AdaptiveRelaxationState(0)
        @test length(st0.x) == 0
        @test isapprox(st0.shrink, 0.65; atol=1.0e-15, rtol=0.0)
        @test isapprox(st0.grow, 1.25; atol=1.0e-15, rtol=0.0)
        @test isapprox(st0.bisect_tol, 1.0e-12; atol=1.0e-24, rtol=0.0)
        @test !st0.has_prev && !st0.pending && isinf(st0.best) && st0.nstall == 0
        @test_throws DomainError Erebus.AdaptiveRelaxationState(-1)
        @test_throws DomainError Erebus.AdaptiveRelaxationState(2; shrink=0.0)
        @test_throws DomainError Erebus.AdaptiveRelaxationState(2; shrink=1.0)
        @test_throws DomainError Erebus.AdaptiveRelaxationState(2; grow=1.0)
        @test_throws DomainError Erebus.AdaptiveRelaxationState(2; grow=NaN)
        @test_throws DomainError Erebus.AdaptiveRelaxationState(2; bisect_tol=0.0)
        @test_throws DomainError Erebus.AdaptiveRelaxationState(2; bisect_tol=-1.0)

        st = Erebus.AdaptiveRelaxationState(3)
        st.beta_init .= (0.5, 0.3, 0.3)
        st.beta_min .= 1.0e-3
        st.beta_max .= (1.0, 0.6, 0.6)
        st.cap .= 1.5
        Erebus.reset_adaptive_relax!(st)
        @test isapprox(st.beta[1], 0.5; atol=1.0e-15, rtol=0.0)
        @test isapprox(st.beta[2], 0.3; atol=1.0e-15, rtol=0.0)
        @test isapprox(st.step_cap[1], 1.5; atol=1.0e-15, rtol=0.0)
        # Invalid per-component bounds in reset_adaptive_relax! throw DomainError.
        st_bad = Erebus.AdaptiveRelaxationState(1)
        st_bad.beta_init[1] = NaN
        @test_throws DomainError Erebus.reset_adaptive_relax!(st_bad)
        st_bad.beta_init[1] = 0.5
        st_bad.beta_min[1] = 0.8
        st_bad.beta_max[1] = 0.6
        @test_throws DomainError Erebus.reset_adaptive_relax!(st_bad)
        st_bad.beta_min[1] = 1.0e-3
        st_bad.cap[1] = -1.0
        @test_throws DomainError Erebus.reset_adaptive_relax!(st_bad)

        # Length, 1-based indexing, aliasing, pending-protocol, overflow, and non-finite guards.
        xn = zeros(3)
        @test_throws DimensionMismatch Erebus.adaptive_relax_step!(zeros(2), st, zeros(3))
        @test_throws DimensionMismatch Erebus.adaptive_relax_step!(xn, st, zeros(2))
        off_out = view(zeros(4), Base.IdentityUnitRange(2:4))
        @test_throws ArgumentError Erebus.adaptive_relax_step!(off_out, st, zeros(3))
        @test_throws ArgumentError Erebus.adaptive_relax_step!(xn, st, off_out)
        @test_throws ArgumentError Erebus.adaptive_relax_step!(st.x, st, zeros(3))
        @test_throws ArgumentError Erebus.adaptive_relax_step!(st.x_prev, st, zeros(3))
        @test_throws ArgumentError Erebus.adaptive_relax_step!(st.f_prev, st, zeros(3))
        @test_throws ArgumentError Erebus.adaptive_relax_step!(
            xn, st, view(st.f_prev, 3:-1:1)
        )
        @test_throws ArgumentError Erebus.adaptive_relax_step!(
            reinterpret(Float64, st.same_count), st, zeros(3)
        )
        @test_throws ArgumentError Erebus.adaptive_relax_step!(xn, st, xn)
        @test_throws ArgumentError Erebus.adaptive_relax_commit!(st)

        # Non-finite G, non-finite st.x, residual overflow, and trial overflow all return false.
        st.x .= (-1.0, -2.0, -3.0)
        @test !Erebus.adaptive_relax_step!(xn, st, [NaN, 0.0, 0.0])
        @test !st.pending && !st.has_prev
        @test isapprox(xn, st.x; atol=1.0e-15, rtol=0.0)
        st.x[2] = Inf
        @test !Erebus.adaptive_relax_step!(xn, st, zeros(3))
        @test !st.pending && !st.has_prev
        st.x .= (-floatmax(), 0.0, 0.0)
        @test !Erebus.adaptive_relax_step!(xn, st, [floatmax(), 0.0, 0.0])
        @test !st.pending && !st.has_prev
        st_ov = Erebus.AdaptiveRelaxationState(1)
        st_ov.cap[1] = floatmax()
        Erebus.reset_adaptive_relax!(st_ov)
        st_ov.x[1] = 3.0 * 2.0^970
        @test !Erebus.adaptive_relax_step!(st_ov.xn, st_ov, [floatmax()])
        @test !st_ov.pending && !st_ov.has_prev
        @test isequal(st_ov.xn[1], st_ov.x[1])
        st.x .= 0.0
        Erebus.reset_adaptive_relax!(st)

        # Valid step sets pending=true; double step throws; commit clears pending and records realized dx.
        @test Erebus.adaptive_relax_step!(xn, st, [-10.0, -10.0, 0.0])
        @test st.pending && st.has_prev
        @test_throws ArgumentError Erebus.adaptive_relax_step!(xn, st, zeros(3))
        # Simulate external physical clamping before commit.
        st.x .= (max(xn[1], -0.4), xn[2], xn[3])
        Erebus.adaptive_relax_commit!(st)
        @test !st.pending
        @test isapprox(st.dx[1], -0.4; atol=1.0e-15, rtol=0.0)
        @test isapprox(st.dx[2], -0.45; atol=1.0e-15, rtol=0.0)

        # Sign-flip branches: (1) self-overshoot midpoint bisection, (2) |dx| <= bisect_tol, (3) neighbor flip dx*fk >= 0.
        st_b = Erebus.AdaptiveRelaxationState(3; shrink=0.65, grow=1.25, bisect_tol=1.0e-12)
        st_b.beta_init .= 0.5
        st_b.beta_min .= 1.0e-3
        st_b.beta_max .= 1.0
        st_b.cap .= 1.5
        Erebus.reset_adaptive_relax!(st_b)
        st_b.has_prev = true
        st_b.x .= (-1.0, -1.0, -1.0)
        st_b.f_prev .= (-2.0, -2.0, -2.0)
        st_b.dx .= (-0.8, -1.0e-14, 0.4)
        xn_b = zeros(3)
        @test Erebus.adaptive_relax_step!(xn_b, st_b, [1.0, 1.0, 1.0])
        # Component 1: dx=-0.8, fk=+2.0 -> dx*fk < 0 -> exact midpoint step +0.4 and trust cap tightened to 0.4.
        @test isapprox(xn_b[1] - (-1.0), 0.4; atol=1.0e-15, rtol=0.0)
        @test isapprox(st_b.step_cap[1], 0.4; atol=1.0e-15, rtol=0.0)
        @test isapprox(st_b.beta[1], 0.325; atol=1.0e-15, rtol=0.0)
        # Component 2 (|dx| <= bisect_tol) and Component 3 (dx*fk > 0): halve step_cap and relax by 0.325 * 1.5.
        @test isapprox(st_b.step_cap[2], 0.75; atol=1.0e-15, rtol=0.0)
        @test isapprox(st_b.step_cap[3], 0.75; atol=1.0e-15, rtol=0.0)
        @test isapprox(xn_b[2] - (-1.0), 0.325 * 1.5; atol=1.0e-15, rtol=0.0)
        @test isapprox(xn_b[3] - (-1.0), 0.325 * 1.5; atol=1.0e-15, rtol=0.0)
        st_b.x .= xn_b
        Erebus.adaptive_relax_commit!(st_b)
        # Tiny opposite-sign residuals (1e-200) still trigger sign flip without product underflow.
        st_u = Erebus.AdaptiveRelaxationState(1)
        st_u.beta_init .= 0.5
        Erebus.reset_adaptive_relax!(st_u)
        st_u.has_prev = true
        st_u.f_prev[1] = -1.0e-200
        xn_u = zeros(1)
        @test Erebus.adaptive_relax_step!(xn_u, st_u, [1.0e-200])
        @test isapprox(st_u.beta[1], 0.325; atol=1.0e-15, rtol=0.0)
        Erebus.adaptive_relax_commit!(st_u)

        # Same-sign growth begins on pass 3 (same_count == 2) with exact default 1.25 and non-default 1.4 factors.
        st_g = Erebus.AdaptiveRelaxationState(1)
        st_g.beta_init .= 0.5
        st_g.beta_min .= 1.0e-3
        st_g.beta_max .= 0.8
        st_g.cap .= 1.5
        Erebus.reset_adaptive_relax!(st_g)
        st_g.step_cap[1] = 0.2
        xn_g = zeros(1)
        betas_g = Float64[]
        caps_g = Float64[]
        for _ in 1:8
            @test Erebus.adaptive_relax_step!(xn_g, st_g, [10.0])
            push!(betas_g, st_g.beta[1])
            push!(caps_g, st_g.step_cap[1])
            st_g.x .= xn_g
            Erebus.adaptive_relax_commit!(st_g)
        end
        @test isapprox(betas_g[1], 0.5; atol=1.0e-15, rtol=0.0)
        @test isapprox(betas_g[2], 0.5; atol=1.0e-15, rtol=0.0)
        @test isapprox(betas_g[3], 0.625; atol=1.0e-15, rtol=0.0)
        @test isapprox(caps_g[3], 0.3; atol=1.0e-15, rtol=0.0)
        @test isapprox(st_g.beta[1], 0.8; atol=1.0e-15, rtol=0.0)
        @test isapprox(st_g.step_cap[1], 1.5; atol=1.0e-15, rtol=0.0)
        st_g2 = Erebus.AdaptiveRelaxationState(1; grow=1.4)
        st_g2.beta_init .= 0.5
        st_g2.beta_max .= 1.0
        Erebus.reset_adaptive_relax!(st_g2)
        for _ in 1:3
            @test Erebus.adaptive_relax_step!(xn_g, st_g2, [10.0])
            st_g2.x .= xn_g
            Erebus.adaptive_relax_commit!(st_g2)
        end
        @test isapprox(st_g2.beta[1], 0.7; atol=1.0e-15, rtol=0.0)

        # Stall recorder contracts: invalid npasses, NaN merit, improvement reset, dt-change reset, stop trigger.
        st_s = Erebus.AdaptiveRelaxationState(2)
        Erebus.reset_adaptive_relax!(st_s)
        @test_throws DomainError Erebus.adaptive_relax_stall_record!(st_s, 1.0, 10.0, 0)
        @test !Erebus.adaptive_relax_stall_record!(st_s, NaN, 10.0, 3)
        @test st_s.nstall == 1
        @test !Erebus.adaptive_relax_stall_record!(st_s, 5.0, 10.0, 3)
        @test isapprox(st_s.best, 5.0; atol=1.0e-15, rtol=0.0) && st_s.nstall == 0
        @test !Erebus.adaptive_relax_stall_record!(st_s, 5.0, 10.0, 3)
        @test !Erebus.adaptive_relax_stall_record!(st_s, 5.0, 10.0, 3)
        @test Erebus.adaptive_relax_stall_record!(st_s, 5.0, 10.0, 3)
        # dt change resets stall counter and best merit.
        @test !Erebus.adaptive_relax_stall_record!(st_s, 9.0, 5.0, 3)
        @test st_s.nstall == 0 && isapprox(st_s.best, 9.0; atol=1.0e-15, rtol=0.0)

        # 3-class discrimination on a 5-component steep 12 e-fold tensile-yield cliff:
        # plain Picard, damped AA(5), and fixed-beta relaxation all fail to converge, while adaptive_relax_step! converges < 1e-7.
        cliff_vec!(out, v) = begin
            m = sum(v) / length(v)
            for i in eachindex(v)
                out[i] =
                    -12.0 / (1.0 + exp(-(v[i] + 0.05 * m + 3.0 + 0.02 * (i - 3)) / 1.0e-4))
            end
            out
        end
        # (a) Plain Picard fails.
        xp = zeros(5)
        gp = zeros(5)
        for _ in 1:120
            cliff_vec!(gp, xp)
            xp .= gp
        end
        cliff_vec!(gp, xp)
        @test 1.0 < maximum(abs.(gp .- xp)) < 13.0
        # (b) Damped AA(5) fails.
        ha = Erebus.AndersonHistory(5, 5)
        Erebus.reset_anderson!(ha)
        xa = zeros(5)
        ga = zeros(5)
        xna = zeros(5)
        wa = ones(5)
        for _ in 1:120
            cliff_vec!(ga, xa)
            Erebus.anderson_mix!(xna, xa, ga, ha, wa; beta=0.2, residual_cap=1.5)
            xa .= xna
        end
        cliff_vec!(ga, xa)
        @test 1.0 < maximum(abs.(ga .- xa)) < 13.0
        # (c) Fixed-beta (no bisection) fails.
        xf = zeros(5)
        gf = zeros(5)
        for _ in 1:120
            cliff_vec!(gf, xf)
            @. xf += 0.2 * clamp(gf - xf, -1.5, 1.5)
        end
        cliff_vec!(gf, xf)
        @test 1.0 < maximum(abs.(gf .- xf)) < 13.0
        # (d) Adaptive trust-radius bisection converges cleanly below 1e-7.
        st_c = Erebus.AdaptiveRelaxationState(5; shrink=0.65, grow=1.25, bisect_tol=1.0e-12)
        st_c.beta_init .= 0.5
        st_c.beta_min .= 1.0e-3
        st_c.beta_max .= 1.0
        st_c.cap .= 1.5
        Erebus.reset_adaptive_relax!(st_c)
        st_c.x .= 0.0
        xnc = zeros(5)
        gc = zeros(5)
        c_iters = 0
        for it in 1:120
            cliff_vec!(gc, st_c.x)
            if maximum(abs.(gc .- st_c.x)) < 1.0e-7
                c_iters = it
                break
            end
            Erebus.adaptive_relax_step!(xnc, st_c, gc)
            st_c.x .= xnc
            Erebus.adaptive_relax_commit!(st_c)
        end
        cliff_vec!(gc, st_c.x)
        @test 0 < c_iters <= 120
        @test maximum(abs.(gc .- st_c.x)) < 1.0e-7
    end
end

@testset "Adaptive Relaxation Rescue Mode (Moving-Target Guard and Flip Ceiling)" begin
    # Default rescue settings, domain contracts, and alias guards (including flips and 1-element rescue_sig).
    st_def = Erebus.AdaptiveRelaxationState(3)
    @test st_def.rescue_after == typemax(Int)
    @test isinf(st_def.lambda_max) && st_def.lambda_max > 0.0
    @test !st_def.rescue
    @test all(==(0), st_def.flips)
    @test all(x -> isapprox(x, 1.0; atol=1.0e-15, rtol=0.0), st_def.flip_decay)
    @test all(x -> isapprox(x, 1.0; atol=1.0e-15, rtol=0.0), st_def.decay_floor)
    @test length(st_def.rescue_sig) == 1 && isequal(st_def.rescue_sig[1], 0.0)

    @test_throws DomainError Erebus.AdaptiveRelaxationState(2; rescue_after=0)
    @test_throws DomainError Erebus.AdaptiveRelaxationState(2; rescue_after=-5)
    @test_throws DomainError Erebus.AdaptiveRelaxationState(
        2; rescue_after=big(typemax(Int)) + 1
    )
    @test_throws DomainError Erebus.AdaptiveRelaxationState(
        2; rescue_after=big(typemin(Int)) - 1
    )
    @test_throws DomainError Erebus.AdaptiveRelaxationState(2; lambda_max=0.0)
    @test_throws DomainError Erebus.AdaptiveRelaxationState(2; lambda_max=-1.0)
    @test_throws DomainError Erebus.AdaptiveRelaxationState(2; lambda_max=NaN)
    @test_throws DomainError Erebus.AdaptiveRelaxationState(2; lambda_max=(-Inf))
    @test_throws DomainError Erebus.AdaptiveRelaxationState(2; lambda_max=big"1e309")
    st_inf = Erebus.AdaptiveRelaxationState(2; rescue_after=100, lambda_max=Inf)
    @test st_inf.rescue_after == 100 && isinf(st_inf.lambda_max)

    # Disabled sentinel typemax(Int) never activates even at nstall == typemax(Int) with finite best.
    st_dis = Erebus.AdaptiveRelaxationState(1)
    Erebus.reset_adaptive_relax!(st_dis)
    st_dis.best = 1.0
    st_dis.merit_finite = true
    st_dis.nstall = typemax(Int)
    xn1_dis = zeros(1)
    @test Erebus.adaptive_relax_step!(xn1_dis, st_dis, [-1.0])
    @test !st_dis.rescue && isapprox(st_dis.rescue_sig[1], 0.0; atol=1.0e-15, rtol=0.0)
    Erebus.adaptive_relax_commit!(st_dis)

    st_bad = Erebus.AdaptiveRelaxationState(2; rescue_after=100, lambda_max=1.0e6)
    st_bad.flip_decay[1] = 0.0
    @test_throws DomainError Erebus.reset_adaptive_relax!(st_bad)
    st_bad.flip_decay[1] = 1.1
    @test_throws DomainError Erebus.reset_adaptive_relax!(st_bad)
    st_bad.flip_decay[1] = NaN
    @test_throws DomainError Erebus.reset_adaptive_relax!(st_bad)
    st_bad.flip_decay[1] = 0.8
    st_bad.decay_floor[1] = 0.0
    @test_throws DomainError Erebus.reset_adaptive_relax!(st_bad)
    st_bad.decay_floor[1] = 1.5
    @test_throws DomainError Erebus.reset_adaptive_relax!(st_bad)
    st_bad.decay_floor[1] = Inf
    @test_throws DomainError Erebus.reset_adaptive_relax!(st_bad)
    st_bad.decay_floor[1] = 0.002
    st_bad.rescue_after = 0
    @test_throws DomainError Erebus.reset_adaptive_relax!(st_bad)
    st_bad.rescue_after = 100
    st_bad.lambda_max = 0.0
    @test_throws DomainError Erebus.reset_adaptive_relax!(st_bad)
    st_bad.lambda_max = -1.0
    @test_throws DomainError Erebus.reset_adaptive_relax!(st_bad)
    st_bad.lambda_max = NaN
    @test_throws DomainError Erebus.reset_adaptive_relax!(st_bad)
    st_bad.lambda_max = 1.0e6
    @test Erebus.reset_adaptive_relax!(st_bad) === st_bad

    # Alias guards for xnext and for G against every buffer mutated during step or fallback.
    xn3 = zeros(3)
    @test_throws ArgumentError Erebus.adaptive_relax_step!(
        st_def.flip_decay, st_def, zeros(3)
    )
    @test_throws ArgumentError Erebus.adaptive_relax_step!(
        st_def.decay_floor, st_def, zeros(3)
    )
    @test_throws ArgumentError Erebus.adaptive_relax_step!(
        reinterpret(Float64, st_def.flips), st_def, zeros(3)
    )
    @test_throws ArgumentError Erebus.adaptive_relax_step!(xn3, st_def, st_def.x_prev)
    @test_throws ArgumentError Erebus.adaptive_relax_step!(xn3, st_def, st_def.dx)
    @test_throws ArgumentError Erebus.adaptive_relax_step!(
        xn3, st_def, view(st_def.dx, 3:-1:1)
    )
    @test_throws ArgumentError Erebus.adaptive_relax_step!(xn3, st_def, st_def.beta)
    @test_throws ArgumentError Erebus.adaptive_relax_step!(xn3, st_def, st_def.step_cap)
    @test_throws ArgumentError Erebus.adaptive_relax_step!(
        xn3, st_def, reinterpret(Float64, st_def.same_count)
    )
    @test_throws ArgumentError Erebus.adaptive_relax_step!(
        xn3, st_def, view(reinterpret(Float64, st_def.flips), 3:-1:1)
    )
    st_one = Erebus.AdaptiveRelaxationState(1; rescue_after=25, lambda_max=1.0e6)
    Erebus.reset_adaptive_relax!(st_one)
    @test_throws ArgumentError Erebus.adaptive_relax_step!(
        st_one.rescue_sig, st_one, zeros(1)
    )
    @test_throws ArgumentError Erebus.adaptive_relax_step!(
        zeros(1), st_one, st_one.rescue_sig
    )

    # Moving-target guard under resistance weights: first rescue reversal keeps bracket,
    # second rescue reversal rejects steep moving-target bisection (flips >= 2).
    st_mt = Erebus.AdaptiveRelaxationState(1; rescue_after=1, lambda_max=1.0e6)
    st_mt.beta_init .= 0.3
    st_mt.beta_min .= 1.0e-3
    st_mt.beta_max .= 0.6
    st_mt.cap .= 1.5
    st_mt.flip_decay .= 0.8
    st_mt.decay_floor .= 0.002
    Erebus.reset_adaptive_relax!(st_mt)
    st_mt.x[1] = -1.0e-9
    st_mt.best = 1.0
    st_mt.merit_finite = true
    st_mt.nstall = 1
    xn1 = zeros(1)
    @test Erebus.adaptive_relax_step!(xn1, st_mt, [0.0])
    st_mt.x .= xn1
    Erebus.adaptive_relax_commit!(st_mt)
    @test st_mt.rescue
    # First rescue reversal (flips == 1) preserves bracket bisection even with steep slope.
    st_mt_f1 = deepcopy(st_mt)
    @test Erebus.adaptive_relax_step!(xn1, st_mt_f1, [-4.7])
    st_mt_f1.x .= xn1
    Erebus.adaptive_relax_commit!(st_mt_f1)
    @test st_mt_f1.flips[1] == 1
    @test isapprox(st_mt_f1.step_cap[1], 1.5e-10; rtol=1.0e-12, atol=0.0)
    @test isapprox(st_mt_f1.dx[1], -1.5e-10; rtol=1.0e-12, atol=0.0)
    # Second rescue reversal (flips == 2) triggers slope guard and rejects moving-target bisection.
    st_mt.flips[1] = 1
    @test Erebus.adaptive_relax_step!(xn1, st_mt, [-4.7])
    st_mt.x .= xn1
    Erebus.adaptive_relax_commit!(st_mt)
    @test st_mt.flips[1] == 2
    @test isapprox(st_mt.step_cap[1], 0.75; atol=1.0e-15, rtol=0.0)
    @test isapprox(st_mt.dx[1], -0.2925; atol=1.0e-12, rtol=0.0)
    # Third steep reversal (flips == 3) still enforces the slope guard (rejects f_new != 2 bug).
    st_mt_f3 = deepcopy(st_mt)
    st_mt_f3.x[1] = -1.0e-9
    st_mt_f3.dx[1] = 1.0e-8
    st_mt_f3.f_prev[1] = 1.0e-9
    st_mt_f3.step_cap[1] = 1.5
    st_mt_f3.beta[1] = 0.5
    @test Erebus.adaptive_relax_step!(xn1, st_mt_f3, [-4.7])
    st_mt_f3.x .= xn1
    Erebus.adaptive_relax_commit!(st_mt_f3)
    @test st_mt_f3.flips[1] == 3
    @test isapprox(st_mt_f3.step_cap[1], 0.75; atol=1.0e-15, rtol=0.0)
    @test isapprox(st_mt_f3.dx[1], -0.4875; rtol=1.0e-12, atol=0.0)
    cap_floor_r = 1.5e-4
    min_cap_mt = st_mt.step_cap[1]
    mt_conv_pass = 0
    for p in 2:45
        @test Erebus.adaptive_relax_step!(xn1, st_mt, [-4.7])
        st_mt.x .= xn1
        Erebus.adaptive_relax_commit!(st_mt)
        min_cap_mt = min(min_cap_mt, st_mt.step_cap[1])
        if abs(st_mt.x[1] + 4.7) < 1.0e-6 && mt_conv_pass == 0
            mt_conv_pass = p
        end
    end
    @test min_cap_mt >= cap_floor_r
    @test 0 < mt_conv_pass <= 45
    @test abs(st_mt.x[1] + 4.7) < 1.0e-6

    # Delayed rescue entry at nstall == 100 preserves pre-rescue updates and never inflates sub-floor radii.
    st_del = Erebus.AdaptiveRelaxationState(1; rescue_after=100, lambda_max=1.0e6)
    st_del.beta_init .= 0.3
    st_del.beta_min .= 1.0e-3
    st_del.beta_max .= 0.6
    st_del.cap .= 1.5
    st_del.flip_decay .= 0.8
    st_del.decay_floor .= 0.002
    Erebus.reset_adaptive_relax!(st_del)
    st_del.best = 1.0
    st_del.merit_finite = true
    st_del.x[1] = -1.0e-9
    @test Erebus.adaptive_relax_step!(xn1, st_del, [0.0])
    st_del.x .= xn1
    Erebus.adaptive_relax_commit!(st_del)
    @test !st_del.rescue
    # Pre-rescue flip collapses step_cap to 1.5e-10 and leaves flips == 0 (counted only in rescue).
    @test Erebus.adaptive_relax_step!(xn1, st_del, [-4.7])
    st_del.x .= xn1
    Erebus.adaptive_relax_commit!(st_del)
    @test isapprox(st_del.step_cap[1], 1.5e-10; rtol=1.0e-12, atol=0.0)
    @test !st_del.rescue && st_del.flips[1] == 0
    # Entry through a rejected-bisection flip (flips == 2) keeps inherited 1.5e-10 without jumping to 1.5e-4.
    st_del_flip = deepcopy(st_del)
    st_del_flip.nstall = 100
    st_del_flip.flips[1] = 1
    @test Erebus.adaptive_relax_step!(xn1, st_del_flip, [1.0])
    @test st_del_flip.rescue && st_del_flip.flips[1] == 2
    @test isapprox(st_del_flip.step_cap[1], 1.5e-10; rtol=1.0e-12, atol=0.0)
    @test isapprox(st_del_flip.rescue_sig[1], 1.0; atol=1.0e-15, rtol=0.0)
    st_del_flip.x .= xn1
    Erebus.adaptive_relax_commit!(st_del_flip)
    # Entry through an accepted genuine bisection with midpoint strictly below inherited 1.5e-10 tightens step_cap.
    st_del_bis = deepcopy(st_del)
    st_del_bis.nstall = 100
    st_del_bis.f_prev[1] = -1.0e-5
    st_del_bis.dx[1] = -1.0e-10
    @test Erebus.adaptive_relax_step!(xn1, st_del_bis, [st_del_bis.x[1] + 1.0e-5])
    @test st_del_bis.rescue
    @test isapprox(st_del_bis.step_cap[1], 5.0e-11; rtol=1.0e-12, atol=0.0)
    @test isapprox(xn1[1] - st_del_bis.x[1], 5.0e-11; rtol=1.0e-12, atol=0.0)
    st_del_bis.x .= xn1
    Erebus.adaptive_relax_commit!(st_del_bis)
    @test isapprox(st_del_bis.dx[1], 5.0e-11; rtol=1.0e-12, atol=0.0)
    # Entry through same-sign growth recovers geometrically (1.5^k) and converges within 85 passes.
    st_del.nstall = 99
    @test Erebus.adaptive_relax_step!(xn1, st_del, [-4.7])
    st_del.x .= xn1
    Erebus.adaptive_relax_commit!(st_del)
    @test !st_del.rescue
    @test isapprox(st_del.step_cap[1], 1.5e-10; rtol=1.0e-12, atol=0.0)
    st_del.nstall = 100
    @test Erebus.adaptive_relax_step!(xn1, st_del, [-4.7])
    st_del.x .= xn1
    Erebus.adaptive_relax_commit!(st_del)
    @test st_del.rescue
    @test isapprox(st_del.step_cap[1], 2.25e-10; rtol=1.0e-12, atol=0.0)
    @test isapprox(st_del.rescue_sig[1], 1.0; atol=1.0e-15, rtol=0.0)
    for _ in 1:85
        @test Erebus.adaptive_relax_step!(xn1, st_del, [-4.7])
        st_del.x .= xn1
        Erebus.adaptive_relax_commit!(st_del)
    end
    @test st_del.step_cap[1] >= cap_floor_r
    @test abs(st_del.x[1] + 4.7) < 1.0e-6

    # Genuine overshoot, multi-component sweep, distinct finite thresholds, and overflow-safe slope guard.
    st_ovg = Erebus.AdaptiveRelaxationState(1; rescue_after=1, lambda_max=1.0e6)
    st_ovg.beta_init .= 0.3
    st_ovg.beta_min .= 1.0e-3
    st_ovg.beta_max .= 0.6
    st_ovg.cap .= 1.5
    Erebus.reset_adaptive_relax!(st_ovg)
    st_ovg.best = 1.0
    st_ovg.merit_finite = true
    st_ovg.x[1] = 0.225
    st_ovg.nstall = 1
    @test Erebus.adaptive_relax_step!(xn1, st_ovg, [-499.0 * st_ovg.x[1]])
    st_ovg.x .= xn1
    Erebus.adaptive_relax_commit!(st_ovg)
    @test isapprox(st_ovg.x[1], -0.225; atol=1.0e-14, rtol=0.0)
    @test Erebus.adaptive_relax_step!(xn1, st_ovg, [-499.0 * st_ovg.x[1]])
    st_ovg.x .= xn1
    Erebus.adaptive_relax_commit!(st_ovg)
    @test isapprox(st_ovg.x[1], 0.0; atol=1.0e-14, rtol=0.0)

    # Multi-component sweep (n = 3) at flips >= 2: genuine bracket, moving-target reversal, and sub-floor bracket.
    st_mc = Erebus.AdaptiveRelaxationState(3; rescue_after=1, lambda_max=1.0e6)
    st_mc.beta_init .= 0.3
    st_mc.beta_min .= 1.0e-3
    st_mc.beta_max .= 0.6
    st_mc.cap .= 1.5
    st_mc.flip_decay .= 0.8
    st_mc.decay_floor .= 0.002
    Erebus.reset_adaptive_relax!(st_mc)
    st_mc.best = 1.0
    st_mc.merit_finite = true
    st_mc.has_prev = true
    st_mc.nstall = 1
    st_mc.flips .= 1
    st_mc.x .= (-1.0, -1.0e-9, -2.0)
    st_mc.dx .= (0.2, 3.0e-10, 1.0e-5)
    st_mc.f_prev .= (1.0, 1.0e-9, 1.0e-2)
    st_mc.step_cap .= (1.5, 1.5, 1.0e-5)
    @test Erebus.adaptive_relax_step!(xn3, st_mc, [-1.0 - 1.0, -4.7, -2.0 - 1.0e-2])
    @test isapprox(xn3[1] - (-1.0), -0.1; atol=1.0e-15, rtol=0.0)
    @test isapprox(st_mc.step_cap[1], 0.1; atol=1.0e-15, rtol=0.0)
    @test isapprox(st_mc.step_cap[2], 0.75; atol=1.0e-15, rtol=0.0)
    @test isapprox(xn3[2] - (-1.0e-9), -0.2925; atol=1.0e-12, rtol=0.0)
    @test isapprox(xn3[3] - (-2.0), -5.0e-6; atol=1.0e-15, rtol=0.0)
    @test isapprox(st_mc.step_cap[3], 5.0e-6; atol=1.0e-15, rtol=0.0)
    # Single increment per pass even with activation + 3 simultaneous decaying resistance flips.
    @test isapprox(st_mc.rescue_sig[1], 1.0; atol=1.0e-15, rtol=0.0)
    Erebus.adaptive_relax_commit!(st_mc)

    # Two distinct finite lambda_max thresholds discriminate a slope-1000 bracket on second rescue flip.
    for (lmax, expect_bisect) in ((2000.0, true), (500.0, false))
        st_lm = Erebus.AdaptiveRelaxationState(1; rescue_after=1, lambda_max=lmax)
        st_lm.beta_init .= 0.3
        st_lm.beta_min .= 1.0e-3
        st_lm.beta_max .= 0.6
        st_lm.cap .= 1.5
        Erebus.reset_adaptive_relax!(st_lm)
        st_lm.best = 1.0
        st_lm.merit_finite = true
        st_lm.has_prev = true
        st_lm.nstall = 1
        st_lm.flips[1] = 1
        st_lm.x[1] = -2.0
        st_lm.dx[1] = 1.0e-3
        st_lm.f_prev[1] = 0.5
        @test Erebus.adaptive_relax_step!(xn1, st_lm, [-2.5])
        if expect_bisect
            @test isapprox(xn1[1] - (-2.0), -5.0e-4; atol=1.0e-15, rtol=0.0)
            @test isapprox(st_lm.step_cap[1], 5.0e-4; atol=1.0e-15, rtol=0.0)
        else
            @test isapprox(st_lm.step_cap[1], 0.75; atol=1.0e-15, rtol=0.0)
            @test isapprox(xn1[1] - (-2.0), -0.0975; rtol=1.0e-12, atol=0.0)
        end
        Erebus.adaptive_relax_commit!(st_lm)
    end

    # Overflow-safe slope guard: rejected (> 1.0e6), accepted (<= 1.0e6), and exact equality on overflowing diff.
    st_ovsl = Erebus.AdaptiveRelaxationState(1; rescue_after=1, lambda_max=1.0e6)
    st_ovsl.beta_init .= 0.25
    st_ovsl.beta_min .= 1.0e-3
    st_ovsl.beta_max .= 0.6
    st_ovsl.cap .= 8.0e302
    Erebus.reset_adaptive_relax!(st_ovsl)
    st_ovsl.best = 1.0
    st_ovsl.merit_finite = true
    st_ovsl.x[1] = -2.0e302
    st_ovsl.nstall = 1
    st_ovsl.flips[1] = 1
    @test Erebus.adaptive_relax_step!(xn1, st_ovsl, [1.7e308])
    st_ovsl.x .= xn1
    Erebus.adaptive_relax_commit!(st_ovsl)
    @test isapprox(st_ovsl.dx[1], 2.0e302; rtol=1.0e-12, atol=0.0)
    @test Erebus.adaptive_relax_step!(xn1, st_ovsl, [-1.7e308])
    @test isapprox(xn1[1] - st_ovsl.x[1], -1.3e302; rtol=1.0e-12, atol=0.0)
    @test isapprox(st_ovsl.step_cap[1], 4.0e302; rtol=1.0e-12, atol=0.0)
    Erebus.adaptive_relax_commit!(st_ovsl)
    st_ovok = Erebus.AdaptiveRelaxationState(1; rescue_after=1, lambda_max=1.0e6)
    st_ovok.beta_init .= 0.25
    st_ovok.beta_min .= 1.0e-3
    st_ovok.beta_max .= 0.6
    st_ovok.cap .= 1.6e303
    Erebus.reset_adaptive_relax!(st_ovok)
    st_ovok.best = 1.0
    st_ovok.merit_finite = true
    st_ovok.x[1] = -4.0e302
    st_ovok.nstall = 1
    st_ovok.flips[1] = 1
    @test Erebus.adaptive_relax_step!(xn1, st_ovok, [1.7e308])
    st_ovok.x .= xn1
    Erebus.adaptive_relax_commit!(st_ovok)
    @test isapprox(st_ovok.dx[1], 4.0e302; rtol=1.0e-12, atol=0.0)
    @test Erebus.adaptive_relax_step!(xn1, st_ovok, [-1.7e308])
    @test isapprox(xn1[1] - st_ovok.x[1], -2.0e302; rtol=1.0e-12, atol=0.0)
    @test isapprox(st_ovok.step_cap[1], 2.0e302; rtol=1.0e-12, atol=0.0)
    Erebus.adaptive_relax_commit!(st_ovok)
    # Exact overflowing-difference equality (b = 2^1023, |fk - fp| = 2^1024 -> Inf, slope == 2.0).
    b_ov = 2.0^1023
    for (lmax_ov, expect_bis_ov) in ((2.0, true), (prevfloat(2.0), false))
        st_oveq = Erebus.AdaptiveRelaxationState(1; rescue_after=1, lambda_max=lmax_ov)
        st_oveq.beta_init .= 0.25
        st_oveq.beta_min .= 1.0e-3
        st_oveq.beta_max .= 0.6
        st_oveq.cap .= b_ov
        Erebus.reset_adaptive_relax!(st_oveq)
        st_oveq.best = 1.0
        st_oveq.merit_finite = true
        st_oveq.has_prev = true
        st_oveq.nstall = 1
        st_oveq.flips[1] = 1
        st_oveq.x[1] = 0.0
        st_oveq.dx[1] = b_ov
        st_oveq.f_prev[1] = b_ov
        @test Erebus.adaptive_relax_step!(xn1, st_oveq, [-b_ov])
        if expect_bis_ov
            @test isapprox(xn1[1], -0.5 * b_ov; rtol=1.0e-14, atol=0.0)
            @test isapprox(st_oveq.step_cap[1], 0.5 * b_ov; rtol=1.0e-14, atol=0.0)
        else
            @test isapprox(st_oveq.step_cap[1], 0.5 * b_ov; rtol=1.0e-14, atol=0.0)
            @test isapprox(xn1[1], -0.1625 * b_ov; rtol=1.0e-12, atol=0.0)
        end
        Erebus.adaptive_relax_commit!(st_oveq)
    end

    # Boundary: |f_k - f_prev| / |dx| == 1.0e6 bisects (<=), whereas 1.0e6 * (1 + 1e-6) rejects (>).
    for (slope, expect_bisect) in ((1.0e6, true), (1.0e6 * (1.0 + 1.0e-6), false))
        st_bd = Erebus.AdaptiveRelaxationState(1; rescue_after=1, lambda_max=1.0e6)
        st_bd.beta_init .= 0.3
        st_bd.beta_min .= 1.0e-3
        st_bd.beta_max .= 0.6
        st_bd.cap .= 1.5
        Erebus.reset_adaptive_relax!(st_bd)
        st_bd.best = 1.0
        st_bd.merit_finite = true
        st_bd.has_prev = true
        st_bd.nstall = 1
        st_bd.flips[1] = 1
        st_bd.x[1] = -2.0
        st_bd.dx[1] = 1.0e-6
        st_bd.f_prev[1] = 0.5 * slope * 1.0e-6
        fk_bd = -0.5 * slope * 1.0e-6
        @test Erebus.adaptive_relax_step!(xn1, st_bd, [st_bd.x[1] + fk_bd])
        if expect_bisect
            @test isapprox(xn1[1] - (-2.0), -0.5e-6; atol=1.0e-15, rtol=0.0)
            @test isapprox(st_bd.step_cap[1], 0.5e-6; atol=1.0e-15, rtol=0.0)
        else
            @test isapprox(st_bd.step_cap[1], 0.75; atol=1.0e-15, rtol=0.0)
            @test isapprox(xn1[1] - (-2.0), -0.0975000975; rtol=1.0e-9, atol=0.0)
        end
        Erebus.adaptive_relax_commit!(st_bd)
    end

    # Documented heuristic cutoff from second rescue reversal: slope 2^21 > 1.0e6 bisects at lambda_max=Inf
    # (and on first rescue flip) but is rejected on second rescue flip at lambda_max=1.0e6.
    for (lmax, init_flips, hits_root) in
        ((Inf, 1, true), (1.0e6, 0, true), (1.0e6, 1, false))
        st_cl = Erebus.AdaptiveRelaxationState(1; rescue_after=1, lambda_max=lmax)
        st_cl.beta_init .= 0.3
        st_cl.beta_min .= 1.0e-3
        st_cl.beta_max .= 0.6
        st_cl.cap .= 1.5
        Erebus.reset_adaptive_relax!(st_cl)
        st_cl.best = 1.0
        st_cl.merit_finite = true
        st_cl.has_prev = true
        st_cl.nstall = 1
        st_cl.flips[1] = init_flips
        st_cl.x[1] = -2.0 + 2.0^(-21)
        st_cl.dx[1] = 2.0^(-20)
        st_cl.f_prev[1] = 1.0
        g_cl = clamp(st_cl.x[1] - 2.0^21 * (st_cl.x[1] + 2.0), -5.0, 0.0)
        @test Erebus.adaptive_relax_step!(xn1, st_cl, [g_cl])
        if hits_root
            @test isapprox(xn1[1], -2.0; atol=1.0e-14, rtol=0.0)
        else
            @test isapprox(xn1[1] - st_cl.x[1], -0.195; rtol=1.0e-6, atol=0.0)
        end
        Erebus.adaptive_relax_commit!(st_cl)
    end

    # Mixed viscosity (index 1, flip_decay=1.0) and resistance (index 2, flip_decay=0.8) evolution:
    # verifies independent viscosity flips, unchanged viscosity ceilings, monotonic resistance decay
    # with successive 0.8 ratio, and distinct saturation at flips 26 (damping) and 30 (trust radius).
    st_mix = Erebus.AdaptiveRelaxationState(2; rescue_after=1, lambda_max=1.0e6)
    st_mix.beta_init .= (0.5, 0.3)
    st_mix.beta_min .= 1.0e-3
    st_mix.beta_max .= (1.0, 0.6)
    st_mix.cap .= 1.5
    st_mix.flip_decay .= (1.0, 0.8)
    st_mix.decay_floor .= (1.0e-3, 0.002)
    Erebus.reset_adaptive_relax!(st_mix)
    st_mix.best = 1.0
    st_mix.merit_finite = true
    st_mix.nstall = 1
    xn2_mix = zeros(2)
    r_beta_hist = Dict{Int,Float64}()
    r_cap_hist = Dict{Int,Float64}()
    for blk in 1:31
        tgt = isodd(blk) ? 100.0 : -100.0
        for _ in 1:20
            @test Erebus.adaptive_relax_step!(xn2_mix, st_mix, [tgt, tgt])
            st_mix.x .= xn2_mix
            Erebus.adaptive_relax_commit!(st_mix)
        end
        r_beta_hist[st_mix.flips[2]] = st_mix.beta[2]
        r_cap_hist[st_mix.flips[2]] = st_mix.step_cap[2]
    end
    @test st_mix.flips[1] == 30 && st_mix.flips[2] == 30
    @test isapprox(st_mix.beta[1], 1.0; atol=1.0e-12, rtol=0.0)
    @test isapprox(st_mix.step_cap[1], 1.5; atol=1.0e-12, rtol=0.0)
    # Successive ratio 0.8 and strict monotonicity before saturation (wrong-exponent guard).
    for f in 2:25
        @test r_beta_hist[f] < r_beta_hist[f - 1]
        @test isapprox(r_beta_hist[f] / r_beta_hist[f - 1], 0.8; rtol=1.0e-12, atol=0.0)
    end
    @test 0.002 < r_beta_hist[25] < 0.003
    @test isapprox(r_beta_hist[26], 0.002; atol=1.0e-12, rtol=0.0)
    @test 0.002 < r_cap_hist[29] < 0.003
    @test isapprox(r_cap_hist[30], 0.002; atol=1.0e-12, rtol=0.0)
    @test isapprox(r_cap_hist[29] / r_cap_hist[28], 0.8; rtol=1.0e-12, atol=0.0)

    # Exponent saturation at 45 flips (including generation increment at 44->45 and 0 at 45->46) and cap_floor clamp.
    st_sat = Erebus.AdaptiveRelaxationState(1; rescue_after=1, lambda_max=1.0e6)
    st_sat.beta_init .= 0.3
    st_sat.beta_min .= 1.0e-9
    st_sat.beta_max .= 0.6
    st_sat.cap .= 1.0e-3
    st_sat.flip_decay .= 0.8
    st_sat.decay_floor .= 1.0e-9
    Erebus.reset_adaptive_relax!(st_sat)
    st_sat.best = 1.0
    st_sat.merit_finite = true
    st_sat.nstall = 1
    beta_by_flip = Dict{Int,Float64}()
    cap_by_flip_b = Dict{Int,Float64}()
    sig_by_flip = Dict{Int,Float64}()
    for blk in 1:47
        tgt = isodd(blk) ? 1.0e4 : -1.0e4
        for _ in 1:25
            @test Erebus.adaptive_relax_step!(xn1, st_sat, [tgt])
            st_sat.x .= xn1
            Erebus.adaptive_relax_commit!(st_sat)
        end
        beta_by_flip[st_sat.flips[1]] = st_sat.beta[1]
        cap_by_flip_b[st_sat.flips[1]] = st_sat.step_cap[1]
        sig_by_flip[st_sat.flips[1]] = st_sat.rescue_sig[1]
    end
    @test isapprox(beta_by_flip[45] / beta_by_flip[44], 0.8; rtol=1.0e-12, atol=0.0)
    @test isapprox(beta_by_flip[46] / beta_by_flip[45], 1.0; rtol=1.0e-12, atol=0.0)
    @test beta_by_flip[45] < beta_by_flip[44] &&
        isapprox(beta_by_flip[45], 0.6 * 0.8^45; rtol=1.0e-12, atol=0.0)
    @test isapprox(cap_by_flip_b[45], 1.0e-7; rtol=1.0e-12, atol=0.0)
    @test isapprox(sig_by_flip[45] - sig_by_flip[44], 1.0; atol=1.0e-15, rtol=0.0)
    @test isapprox(sig_by_flip[46] - sig_by_flip[45], 0.0; atol=1.0e-15, rtol=0.0)

    # Separate cap-exponent saturation check (cap = 1.0e-3, cap_floor = 1.0e-7, decay_floor = 1.0e-9).
    st_csat = Erebus.AdaptiveRelaxationState(1; rescue_after=1, lambda_max=1.0e6)
    st_csat.beta_init .= 0.3
    st_csat.beta_min .= 1.0e-9
    st_csat.beta_max .= 0.6
    st_csat.cap .= 1.0e-3
    st_csat.flip_decay .= 0.9
    st_csat.decay_floor .= 1.0e-9
    Erebus.reset_adaptive_relax!(st_csat)
    st_csat.best = 1.0
    st_csat.merit_finite = true
    st_csat.nstall = 1
    cap_by_flip = Dict{Int,Float64}()
    for blk in 1:47
        tgt = isodd(blk) ? 1.0e4 : -1.0e4
        for _ in 1:35
            @test Erebus.adaptive_relax_step!(xn1, st_csat, [tgt])
            st_csat.x .= xn1
            Erebus.adaptive_relax_commit!(st_csat)
        end
        cap_by_flip[st_csat.flips[1]] = st_csat.step_cap[1]
    end
    @test isapprox(cap_by_flip[45] / cap_by_flip[44], 0.9; rtol=1.0e-12, atol=0.0)
    @test isapprox(cap_by_flip[46] / cap_by_flip[45], 1.0; rtol=1.0e-12, atol=0.0)
    @test cap_by_flip[45] < cap_by_flip[44] &&
        isapprox(cap_by_flip[45], 1.0e-3 * 0.9^45; rtol=1.0e-12, atol=0.0)

    # Bound clamping across counterexample parameter combinations under rescue growth.
    for (c_val, bmin_val, bmax_val, dfloor_val, n_blks) in (
        (1.0e-4, 1.0e-3, 0.6, 1.0e-3, 5),
        (1.5, 1.0e-3, 0.6, 1.0, 5),
        (1.5, 0.01, 0.6, 0.002, 26),
    )
        st_bnd = Erebus.AdaptiveRelaxationState(1; rescue_after=1, lambda_max=1.0e6)
        st_bnd.beta_init .= clamp(0.3, bmin_val, bmax_val)
        st_bnd.beta_min .= bmin_val
        st_bnd.beta_max .= bmax_val
        st_bnd.cap .= c_val
        st_bnd.flip_decay .= 0.8
        st_bnd.decay_floor .= dfloor_val
        Erebus.reset_adaptive_relax!(st_bnd)
        st_bnd.best = 1.0
        st_bnd.merit_finite = true
        st_bnd.nstall = 1
        for blk in 1:n_blks
            tgt = isodd(blk) ? 1.0e3 : -1.0e3
            for _ in 1:12
                @test Erebus.adaptive_relax_step!(xn1, st_bnd, [tgt])
                st_bnd.x .= xn1
                Erebus.adaptive_relax_commit!(st_bnd)
                @test bmin_val <= st_bnd.beta[1] <= bmax_val
                @test st_bnd.step_cap[1] <= c_val
            end
        end
    end

    # Pre-rescue trace invariance, 2-component trial-overflow rollback, and active-rescue overflow cleanup.
    t4_targets = [
        [-2.0, -3.0, -0.5],
        [-2.0, 1.0, -0.5],
        [-2.0, 1.0, -0.5],
        [-2.0, 1.0, -0.5],
        [0.5, -2.5, -0.5],
        [0.5, -2.5, 0.0],
        [0.5, -2.5, 0.0],
        [-1.0, 0.0, 0.0],
        [-1.0, 0.0, -1.0],
        [-1.0, 0.0, -1.0],
        [-1.0, 0.0, -1.0],
        [-1.0, 0.0, -1.0],
    ]
    t4_x_exp = [-1.0, -0.039961302908410726, -0.4856807470321655]
    t4_beta_exp = [1.0, 0.2514266967773438, 0.48351287841796875]
    t4_scap_exp = [0.4634857177734375, 0.30849609375000003, 0.040217041969299316]
    t4_same_exp = [0, 4, 3]
    for (ra, lm, fdec) in ((typemax(Int), Inf, 1.0), (25, 1.0e6, 0.8))
        st_eq = Erebus.AdaptiveRelaxationState(
            3; shrink=0.65, grow=1.25, bisect_tol=1.0e-12, rescue_after=ra, lambda_max=lm
        )
        st_eq.beta_init .= (0.5, 0.3, 0.3)
        st_eq.beta_min .= 1.0e-3
        st_eq.beta_max .= (1.0, 0.6, 0.6)
        st_eq.cap .= 1.5
        st_eq.flip_decay .= (1.0, fdec, fdec)
        st_eq.decay_floor .= (1.0e-3, 0.002, 0.002)
        Erebus.reset_adaptive_relax!(st_eq)
        for g in t4_targets
            @test Erebus.adaptive_relax_step!(xn3, st_eq, g)
            st_eq.x .= xn3
            Erebus.adaptive_relax_commit!(st_eq)
        end
        @test !st_eq.rescue && all(==(0), st_eq.flips)
        @test isapprox(st_eq.rescue_sig[1], 0.0; atol=1.0e-15, rtol=0.0)
        @test isapprox(st_eq.x, t4_x_exp; atol=1.0e-15, rtol=0.0)
        @test isapprox(st_eq.beta, t4_beta_exp; atol=1.0e-15, rtol=0.0)
        @test isapprox(st_eq.step_cap, t4_scap_exp; atol=1.0e-15, rtol=0.0)
        @test st_eq.same_count == t4_same_exp
    end

    # 2-component later-component trial overflow restores complete xnext and clears all history including x_prev.
    st_ov2 = Erebus.AdaptiveRelaxationState(2; rescue_after=1, lambda_max=1.0e6)
    st_ov2.beta_init .= 1.0
    st_ov2.beta_max .= 1.0
    st_ov2.cap .= (1.5, floatmax())
    st_ov2.flip_decay .= 0.8
    st_ov2.decay_floor .= 0.002
    Erebus.reset_adaptive_relax!(st_ov2)
    st_ov2.dt = 12.0
    st_ov2.best = 2.0
    st_ov2.merit_finite = true
    st_ov2.nstall = 26
    xn2 = zeros(2)
    @test Erebus.adaptive_relax_step!(xn2, st_ov2, [1.0, 3.0 * 2.0^970])
    st_ov2.x .= xn2
    Erebus.adaptive_relax_commit!(st_ov2)
    @test st_ov2.rescue && isapprox(st_ov2.rescue_sig[1], 1.0; atol=1.0e-15, rtol=0.0)
    x_snap = copy(st_ov2.x)
    @test !Erebus.adaptive_relax_step!(xn2, st_ov2, [-1.0, floatmax()])
    @test isequal(xn2, x_snap)
    @test !st_ov2.pending && !st_ov2.has_prev && !st_ov2.rescue
    @test st_ov2.nstall == 0 &&
        isinf(st_ov2.best) &&
        isapprox(st_ov2.dt, 12.0; atol=1.0e-15, rtol=0.0)
    @test all(==(0), st_ov2.flips) && all(==(0), st_ov2.same_count)
    @test isapprox(st_ov2.rescue_sig[1], 0.0; atol=1.0e-15, rtol=0.0)
    @test all(v -> isapprox(v, 0.0; atol=1.0e-15, rtol=0.0), st_ov2.f_prev) &&
        all(v -> isapprox(v, 0.0; atol=1.0e-15, rtol=0.0), st_ov2.x_prev)
    @test all(v -> isapprox(v, 0.0; atol=1.0e-15, rtol=0.0), st_ov2.dx)
    @test isapprox(st_ov2.beta, st_ov2.beta_init; atol=1.0e-15, rtol=0.0) &&
        isapprox(st_ov2.step_cap, st_ov2.cap; atol=1.0e-15, rtol=0.0)
    # Next valid step does NOT immediately re-arm rescue because nstall was cleared.
    st_ov2.x .= 0.0
    @test Erebus.adaptive_relax_step!(xn2, st_ov2, [-0.5, -0.5])
    @test !st_ov2.rescue && isapprox(st_ov2.rescue_sig[1], 0.0; atol=1.0e-15, rtol=0.0)
    st_ov2.x .= xn2
    Erebus.adaptive_relax_commit!(st_ov2)

    # Residual overflow after entering rescue through committed steps clears all nonzero rescue history.
    st_rov = Erebus.AdaptiveRelaxationState(1; rescue_after=1, lambda_max=1.0e6)
    st_rov.beta_init .= 0.3
    st_rov.beta_max .= 0.6
    st_rov.flip_decay .= 0.8
    st_rov.decay_floor .= 0.002
    Erebus.reset_adaptive_relax!(st_rov)
    st_rov.dt = 7.5
    st_rov.nstall = 2
    st_rov.best = 3.0
    st_rov.merit_finite = true
    @test Erebus.adaptive_relax_step!(xn1, st_rov, [1.0])
    st_rov.x .= xn1
    Erebus.adaptive_relax_commit!(st_rov)
    @test Erebus.adaptive_relax_step!(xn1, st_rov, [-1.0])
    st_rov.x .= xn1
    Erebus.adaptive_relax_commit!(st_rov)
    @test st_rov.rescue &&
        st_rov.flips[1] == 1 &&
        isapprox(st_rov.rescue_sig[1], 2.0; atol=1.0e-15, rtol=0.0)
    st_rov.x[1] = -floatmax()
    @test !Erebus.adaptive_relax_step!(xn1, st_rov, [floatmax()])
    @test isequal(xn1[1], -floatmax()) && isapprox(st_rov.dt, 7.5; atol=1.0e-15, rtol=0.0)
    @test !st_rov.rescue && st_rov.nstall == 0 && isinf(st_rov.best)
    @test st_rov.flips[1] == 0 &&
        isapprox(st_rov.rescue_sig[1], 0.0; atol=1.0e-15, rtol=0.0)
    @test isapprox(st_rov.beta[1], 0.3; atol=1.0e-15, rtol=0.0) &&
        isapprox(st_rov.step_cap[1], 1.5; atol=1.0e-15, rtol=0.0)
    @test isapprox(st_rov.dx[1], 0.0; atol=1.0e-15, rtol=0.0) &&
        isapprox(st_rov.x_prev[1], 0.0; atol=1.0e-15, rtol=0.0)

    # Stall-record contracts: pending guard, initial dt registration preserves committed history,
    # invalid dt/merit/npasses rejection, NaN/Inf merit cannot activate rescue, strict 1e-12 threshold.
    st_sc = Erebus.AdaptiveRelaxationState(1; rescue_after=2, lambda_max=1.0e6)
    Erebus.reset_adaptive_relax!(st_sc)
    @test Erebus.adaptive_relax_step!(xn1, st_sc, [1.0])
    @test_throws ArgumentError Erebus.adaptive_relax_stall_record!(st_sc, 1.0, 10.0, 10)
    @test st_sc.pending && st_sc.has_prev && isnan(st_sc.dt)
    st_sc.x .= xn1
    Erebus.adaptive_relax_commit!(st_sc)
    @test_throws DomainError Erebus.adaptive_relax_stall_record!(st_sc, 1.0, 0.0, 10)
    @test_throws DomainError Erebus.adaptive_relax_stall_record!(st_sc, 1.0, -5.0, 10)
    @test_throws DomainError Erebus.adaptive_relax_stall_record!(st_sc, 1.0, NaN, 10)
    @test_throws DomainError Erebus.adaptive_relax_stall_record!(st_sc, 1.0, Inf, 10)
    @test_throws DomainError Erebus.adaptive_relax_stall_record!(st_sc, 1.0, big"1e309", 10)
    @test_throws DomainError Erebus.adaptive_relax_stall_record!(
        st_sc, 1.0, big"1e-500", 10
    )
    @test_throws DomainError Erebus.adaptive_relax_stall_record!(st_sc, -1.0, 10.0, 10)
    @test_throws DomainError Erebus.adaptive_relax_stall_record!(
        st_sc, big"1e309", 10.0, 10
    )
    @test_throws DomainError Erebus.adaptive_relax_stall_record!(
        st_sc, big"1e-500", 10.0, 10
    )
    @test_throws DomainError Erebus.adaptive_relax_stall_record!(
        st_sc, 1.0, 10.0, big(typemax(Int)) + 1
    )
    # Initial dt registration from NaN preserves committed has_prev and dx bracket history.
    @test !Erebus.adaptive_relax_stall_record!(st_sc, 5.0, 10.0, 10)
    @test st_sc.has_prev && isapprox(st_sc.dx[1], 1.0; atol=1.0e-15, rtol=0.0)
    @test isapprox(st_sc.dt, 10.0; atol=1.0e-15, rtol=0.0)
    # Non-finite merits never activate rescue, preserve prior best for stall counting, and reach npasses.
    for bad_m in (NaN, Inf)
        st_nf = Erebus.AdaptiveRelaxationState(1; rescue_after=1, lambda_max=1.0e6)
        Erebus.reset_adaptive_relax!(st_nf)
        @test !Erebus.adaptive_relax_stall_record!(st_nf, bad_m, 10.0, 10)
        @test st_nf.nstall == 1 && isinf(st_nf.best) && !st_nf.merit_finite
        @test Erebus.adaptive_relax_step!(xn1, st_nf, [-1.0])
        @test !st_nf.rescue && isapprox(st_nf.rescue_sig[1], 0.0; atol=1.0e-15, rtol=0.0)
        st_nf.x .= xn1
        Erebus.adaptive_relax_commit!(st_nf)
        @test !Erebus.adaptive_relax_stall_record!(st_nf, 3.0, 10.0, 10)
        @test st_nf.merit_finite && isapprox(st_nf.best, 3.0; atol=1.0e-15, rtol=0.0)
        @test !Erebus.adaptive_relax_stall_record!(st_nf, bad_m, 10.0, 10)
        @test st_nf.nstall == 1 &&
            isapprox(st_nf.best, 3.0; atol=1.0e-15, rtol=0.0) &&
            !st_nf.merit_finite
        @test Erebus.adaptive_relax_step!(xn1, st_nf, [1.0])
        @test !st_nf.rescue && isapprox(st_nf.rescue_sig[1], 0.0; atol=1.0e-15, rtol=0.0)
        Erebus.adaptive_relax_commit!(st_nf)
    end
    # Consecutive non-finite merits stop at npasses without activating rescue.
    st_nf2 = Erebus.AdaptiveRelaxationState(1; rescue_after=1, lambda_max=1.0e6)
    Erebus.reset_adaptive_relax!(st_nf2)
    @test !Erebus.adaptive_relax_stall_record!(st_nf2, NaN, 10.0, 2)
    @test Erebus.adaptive_relax_stall_record!(st_nf2, Inf, 10.0, 2)
    @test st_nf2.nstall == 2 && !st_nf2.merit_finite
    @test Erebus.adaptive_relax_step!(xn1, st_nf2, [-1.0])
    @test !st_nf2.rescue
    Erebus.adaptive_relax_commit!(st_nf2)
    # Alternating non-finite and worsening merits [1.0, NaN, 2.0, Inf, 3.0] cannot reset best or evade stall.
    st_alt = Erebus.AdaptiveRelaxationState(1; rescue_after=1, lambda_max=1.0e6)
    Erebus.reset_adaptive_relax!(st_alt)
    @test !Erebus.adaptive_relax_stall_record!(st_alt, 1.0, 10.0, 3)
    @test !Erebus.adaptive_relax_stall_record!(st_alt, NaN, 10.0, 3)
    @test st_alt.nstall == 1 && !st_alt.merit_finite
    @test Erebus.adaptive_relax_step!(xn1, st_alt, [-1.0])
    @test !st_alt.rescue
    st_alt.x .= xn1
    Erebus.adaptive_relax_commit!(st_alt)
    @test !Erebus.adaptive_relax_stall_record!(st_alt, 2.0, 10.0, 3)
    @test st_alt.nstall == 2 && isapprox(st_alt.best, 1.0; atol=1.0e-15, rtol=0.0)
    @test Erebus.adaptive_relax_stall_record!(st_alt, Inf, 10.0, 3)
    @test st_alt.nstall == 3 &&
        isapprox(st_alt.best, 1.0; atol=1.0e-15, rtol=0.0) &&
        !st_alt.merit_finite
    @test Erebus.adaptive_relax_stall_record!(st_alt, 3.0, 10.0, 3)
    @test st_alt.nstall == 4 && isapprox(st_alt.best, 1.0; atol=1.0e-15, rtol=0.0)
    # Repeated subthreshold dt drift (6e-13 per pass) updates st.dt per pass without clearing history.
    st_dr = Erebus.AdaptiveRelaxationState(1; rescue_after=2, lambda_max=1.0e6)
    Erebus.reset_adaptive_relax!(st_dr)
    dt_dr = 1.0e12
    @test !Erebus.adaptive_relax_stall_record!(st_dr, 5.0, dt_dr, 10)
    for k in 1:4
        dt_dr *= (1.0 - 6.0e-13)
        @test !Erebus.adaptive_relax_stall_record!(st_dr, 5.0, dt_dr, 10)
        @test st_dr.nstall == k
    end
    # Exact 1e-12 relative merit boundary at exact power-of-ten scale (1e12), ordinary (100.0), and subnormal (4e-312).
    st_th = Erebus.AdaptiveRelaxationState(1; rescue_after=2, lambda_max=1.0e6)
    Erebus.reset_adaptive_relax!(st_th)
    @test !Erebus.adaptive_relax_stall_record!(st_th, 1.0e12, 10.0, 10)
    @test !Erebus.adaptive_relax_stall_record!(st_th, 1.0e12 - 1.0, 10.0, 10)
    @test st_th.nstall == 1 && isapprox(st_th.best, 1.0e12; rtol=1.0e-15, atol=0.0)
    m_imp12 = prevfloat(1.0e12 - 1.0)
    @test !Erebus.adaptive_relax_stall_record!(st_th, m_imp12, 10.0, 10)
    @test st_th.nstall == 0 && isapprox(st_th.best, m_imp12; rtol=1.0e-15, atol=0.0)
    # Representable reduction > 1e-12 on 100.0 and subnormal 4e-312 both count as improvements.
    Erebus.reset_adaptive_relax!(st_th)
    @test !Erebus.adaptive_relax_stall_record!(st_th, 100.0, 10.0, 10)
    @test !Erebus.adaptive_relax_stall_record!(st_th, nextfloat(99.9999999999), 10.0, 10)
    @test st_th.nstall == 1
    @test !Erebus.adaptive_relax_stall_record!(st_th, 99.9999999999, 10.0, 10)
    @test st_th.nstall == 0 && isapprox(st_th.best, 99.9999999999; rtol=1.0e-15, atol=0.0)
    Erebus.reset_adaptive_relax!(st_th)
    @test !Erebus.adaptive_relax_stall_record!(st_th, 4.0e-312, 10.0, 10)
    @test !Erebus.adaptive_relax_stall_record!(st_th, prevfloat(4.0e-312), 10.0, 10)
    @test st_th.nstall == 0
    # High-precision BigFloat merits evaluate the 1e-12 threshold before Float64 storage
    # (discriminating both rounding-up false negatives at 1.0 and rounding-down false positives at 100.0).
    Erebus.reset_adaptive_relax!(st_th)
    @test !Erebus.adaptive_relax_stall_record!(st_th, 1.0, 10.0, 10)
    @test !Erebus.adaptive_relax_stall_record!(st_th, big"0.9999999999990001", 10.0, 10)
    @test st_th.nstall == 1
    @test !Erebus.adaptive_relax_stall_record!(st_th, big"0.99999999999899999", 10.0, 10)
    @test st_th.nstall == 0
    Erebus.reset_adaptive_relax!(st_th)
    @test !Erebus.adaptive_relax_stall_record!(st_th, 100.0, 10.0, 10)
    @test !Erebus.adaptive_relax_stall_record!(st_th, big"99.999999999900003", 10.0, 10)
    @test st_th.nstall == 1
    @test !Erebus.adaptive_relax_stall_record!(st_th, big"99.9999999999", 10.0, 10)
    @test st_th.nstall == 0

    # anderson_dt_changed boundary (below, at, above 1e-12, subnormal, extreme, signed/unsigned ints, BigFloat)
    # and anderson_stall_record! saturation, strict 1e-12 boundary, and npasses upper bound.
    dt_base = 1.0e12
    @test !Erebus.anderson_dt_changed(dt_base, dt_base)
    @test !Erebus.anderson_dt_changed(dt_base * (1.0 - 5.0e-13), dt_base)
    @test !Erebus.anderson_dt_changed(dt_base * (1.0 + 5.0e-13), dt_base)
    @test !Erebus.anderson_dt_changed(dt_base - 1.0, dt_base)
    @test Erebus.anderson_dt_changed(dt_base - 2.0, dt_base)
    @test Erebus.anderson_dt_changed(dt_base + 2.0, dt_base)
    @test Erebus.anderson_dt_changed(prevfloat(4.0e-312), 4.0e-312)
    @test Erebus.anderson_dt_changed(floatmax(), -floatmax())
    @test Erebus.anderson_dt_changed(floatmax(Float32), -floatmax(Float32))
    @test !Erebus.anderson_dt_changed(UInt(10)^13 - UInt(1), UInt(10)^13)
    @test Erebus.anderson_dt_changed(UInt(1), typemax(UInt))
    @test Erebus.anderson_dt_changed(typemin(Int), typemax(Int))
    @test !Erebus.anderson_dt_changed(10^17 - 100_000, 10^17)
    @test Erebus.anderson_dt_changed(10^17 - 100_001, 10^17)
    @test Erebus.anderson_dt_changed(10^17, 10^17 - 100_001)
    @test !Erebus.anderson_dt_changed(UInt64(10)^17 - UInt64(100_000), UInt64(10)^17)
    @test Erebus.anderson_dt_changed(UInt64(10)^17 - UInt64(100_001), UInt64(10)^17)
    @test Erebus.anderson_dt_changed(UInt64(10)^17, UInt64(10)^17 - UInt64(100_001))
    @test Erebus.anderson_dt_changed(big"1e-500", big"2e-500")
    @test !Erebus.anderson_dt_changed(big"1e-500", big"1e-500" * (1 + big"5e-13"))
    h_sat = Erebus.AndersonHistory(2, 2)
    h_sat.dt = 10.0
    h_sat.best = 1.0e12
    @test !Erebus.anderson_stall_record!(h_sat, 1.0e12 - 1.0, 10.0, 10)
    @test h_sat.nstall == 1
    @test !Erebus.anderson_stall_record!(h_sat, prevfloat(1.0e12 - 1.0), 10.0, 10)
    @test h_sat.nstall == 0
    h_sat.best = 1.0
    @test !Erebus.anderson_stall_record!(h_sat, big"0.9999999999990001", 10.0, 10)
    @test h_sat.nstall == 1
    @test !Erebus.anderson_stall_record!(h_sat, big"0.99999999999899999", 10.0, 10)
    @test h_sat.nstall == 0
    h_sat.best = 100.0
    @test !Erebus.anderson_stall_record!(h_sat, big"99.999999999900003", 10.0, 10)
    @test h_sat.nstall == 1
    @test !Erebus.anderson_stall_record!(h_sat, big"99.9999999999", 10.0, 10)
    @test h_sat.nstall == 0
    h_sat.nstall = typemax(Int)
    @test_throws DomainError Erebus.anderson_stall_record!(
        h_sat, 2.0e12, 10.0, big(typemax(Int)) + 1
    )
    @test Erebus.anderson_stall_record!(h_sat, 2.0e12, 10.0, 100)
    @test h_sat.nstall == typemax(Int)

    # reset_plastic_cycle! allocates 0 bytes on reuse and updates metadata on length or partition changes.
    tr_z = Erebus.PlasticCycleTracker()
    f_z1 = zeros(9, 9)
    f_z2 = zeros(1)
    s_z1 = zeros(10, 10)
    Erebus.reset_plastic_cycle!(tr_z, (f_z1, f_z2), (s_z1,), 20)
    tr_z.npass = 5
    tr_z.run[1] = 4
    alloc_cyc = @allocated Erebus.reset_plastic_cycle!(tr_z, (f_z1, f_z2), (s_z1,), 20)
    @test alloc_cyc == 0 && tr_z.npass == 0 && all(==(0), tr_z.run)
    Erebus.reset_plastic_cycle!(tr_z, (zeros(5, 5), f_z2), (s_z1,), 20)
    @test tr_z.lens[1] == 25 && tr_z.nnode == 26
    Erebus.reset_plastic_cycle!(tr_z, (zeros(5, 5), f_z2), (zeros(6, 6),), 20)
    @test tr_z.lens[3] == 36 && tr_z.npass == 0
    # Equal flattened length repartitioning between fields and scaled updates nnode and scale rows.
    Erebus.reset_plastic_cycle!(tr_z, (zeros(2), zeros(2)), (zeros(2),), 5)
    @test tr_z.nnode == 4 && size(tr_z.scale, 1) == 1
    Erebus.reset_plastic_cycle!(tr_z, (zeros(2),), (zeros(2), zeros(2)), 5)
    @test tr_z.nnode == 2 && size(tr_z.scale, 1) == 2
    @test !Erebus.plastic_cycle_record!(
        tr_z, (zeros(2),), (zeros(2), zeros(2)), 1.0, 10.0, 5
    )

    # Activation latching, single-increment rescue_sig, integer saturation, stall dt-reset, and reuse.
    st_lat = Erebus.AdaptiveRelaxationState(1; rescue_after=100, lambda_max=1.0e6)
    st_lat.flip_decay .= 0.8
    st_lat.decay_floor .= 0.002
    Erebus.reset_adaptive_relax!(st_lat)
    st_lat.dt = 10.0
    for _ in 1:100
        Erebus.adaptive_relax_stall_record!(st_lat, 5.0, 10.0, 200)
    end
    @test st_lat.nstall == 99 && !st_lat.rescue
    @test Erebus.adaptive_relax_step!(xn1, st_lat, [-1.0])
    st_lat.x .= xn1
    Erebus.adaptive_relax_commit!(st_lat)
    @test !st_lat.rescue && st_lat.flips[1] == 0
    Erebus.adaptive_relax_stall_record!(st_lat, 5.0, 10.0, 200)
    @test st_lat.nstall == 100
    # Activation pass with simultaneous resistance flip increments rescue_sig once (0 -> 1, not 2).
    @test Erebus.adaptive_relax_step!(xn1, st_lat, [1.0])
    st_lat.x .= xn1
    Erebus.adaptive_relax_commit!(st_lat)
    @test st_lat.rescue && st_lat.flips[1] == 1
    @test isapprox(st_lat.rescue_sig[1], 1.0; atol=1.0e-15, rtol=0.0)
    # Merit improvement resets nstall to 0, but rescue stays latched true.
    @test !Erebus.adaptive_relax_stall_record!(st_lat, 1.0, 10.0, 200)
    @test st_lat.nstall == 0 && st_lat.rescue
    @test Erebus.adaptive_relax_step!(xn1, st_lat, [-1.0])
    st_lat.x .= xn1
    Erebus.adaptive_relax_commit!(st_lat)
    @test st_lat.rescue && st_lat.flips[1] == 2
    @test isapprox(st_lat.rescue_sig[1], 2.0; atol=1.0e-15, rtol=0.0)
    # Standalone adaptive_relax_stall_record! dt change clears rescue, flips, rescue_sig, and history.
    @test !Erebus.adaptive_relax_stall_record!(st_lat, 2.0, 5.0, 200)
    @test !st_lat.rescue &&
        st_lat.flips[1] == 0 &&
        isapprox(st_lat.rescue_sig[1], 0.0; atol=1.0e-15, rtol=0.0)
    @test !st_lat.has_prev && !st_lat.pending && st_lat.nstall == 0

    # Integer saturation prevents wrap-around on flips, same_count, and nstall at typemax(Int).
    st_max = Erebus.AdaptiveRelaxationState(1; rescue_after=1, lambda_max=1.0e6)
    st_max.flip_decay .= 0.8
    st_max.decay_floor .= 0.002
    Erebus.reset_adaptive_relax!(st_max)
    st_max.rescue = true
    st_max.has_prev = true
    st_max.flips[1] = typemax(Int)
    st_max.f_prev[1] = 1.0
    @test Erebus.adaptive_relax_step!(xn1, st_max, [-1.0])
    @test st_max.flips[1] == typemax(Int)
    Erebus.adaptive_relax_commit!(st_max)
    st_max.same_count[1] = typemax(Int)
    @test Erebus.adaptive_relax_step!(xn1, st_max, [-10.0])
    @test st_max.same_count[1] == typemax(Int)
    @test st_max.beta[1] <= 0.002 + 1.0e-15
    Erebus.adaptive_relax_commit!(st_max)
    st_max.dt = 10.0
    st_max.best = 1.0
    st_max.merit_finite = true
    st_max.nstall = typemax(Int)
    @test Erebus.adaptive_relax_stall_record!(st_max, 2.0, 10.0, 100)
    @test st_max.nstall == typemax(Int)

    # Zero-length state handles rescue activation cleanly.
    st_z0 = Erebus.AdaptiveRelaxationState(0; rescue_after=1, lambda_max=1.0e6)
    Erebus.reset_adaptive_relax!(st_z0)
    st_z0.best = 1.0
    st_z0.merit_finite = true
    st_z0.nstall = 1
    @test Erebus.adaptive_relax_step!(Float64[], st_z0, Float64[])
    @test st_z0.rescue && isapprox(st_z0.rescue_sig[1], 1.0; atol=1.0e-15, rtol=0.0)
    Erebus.adaptive_relax_commit!(st_z0)
    @test !st_z0.pending

    # Zero heap allocation in adaptive_relax_step! (both default and rescue modes) at n = 10_000.
    st_alloc = Erebus.AdaptiveRelaxationState(10_000; rescue_after=1, lambda_max=1.0e6)
    st_alloc.beta_init .= 0.3
    st_alloc.beta_max .= 0.6
    st_alloc.flip_decay .= 0.8
    st_alloc.decay_floor .= 0.002
    Erebus.reset_adaptive_relax!(st_alloc)
    st_alloc.g .= -1.0
    Erebus.adaptive_relax_step!(st_alloc.xn, st_alloc, st_alloc.g)
    st_alloc.x .= st_alloc.xn
    Erebus.adaptive_relax_commit!(st_alloc)
    st_alloc.g .= 1.0
    alloc_def = @allocated Erebus.adaptive_relax_step!(st_alloc.xn, st_alloc, st_alloc.g)
    st_alloc.x .= st_alloc.xn
    Erebus.adaptive_relax_commit!(st_alloc)
    st_alloc.best = 1.0
    st_alloc.merit_finite = true
    st_alloc.nstall = 1
    st_alloc.g .= -1.0
    Erebus.adaptive_relax_step!(st_alloc.xn, st_alloc, st_alloc.g)
    st_alloc.x .= st_alloc.xn
    Erebus.adaptive_relax_commit!(st_alloc)
    st_alloc.g .= 1.0
    alloc_res = @allocated Erebus.adaptive_relax_step!(st_alloc.xn, st_alloc, st_alloc.g)
    Erebus.adaptive_relax_commit!(st_alloc)
    @test alloc_def == 0
    @test alloc_res == 0
end
