using Erebus
using Erebus.Numerics
using ExtendableSparse
using LinearAlgebra
using Logging
using Random
using SparseArrays
using Test

@testset "Direct Solver Symbolic Cache, Fixed-Stencil CSC Assembly, and MKL Config" begin
    @testset "Fixed-stencil CSC sparsity invariance across hydrothermal and Dirichlet transitions" begin
        base_cfg = load_config(
            joinpath(pkgdir(Erebus), "configs", "hydrothermal_reaction_on_32.toml")
        )
        for darcy_elim in (false, true)
            mktempdir() do tmpdir
                cfg = override_config(
                    base_cfg,
                    Dict{String,Any}(
                        "time.n_steps" => 8,
                        "output.mode" => "telemetry",
                        "output.save_final" => false,
                        "output.output_dir" => tmpdir,
                        "solver.darcy_elimination" => darcy_elim,
                        "solver.p2m_mode" => "tiled",
                    ),
                )
                state, coords, ws, telemetry_io, _ = init_simulation(
                    cfg; output_path=tmpdir
                )
                telemetry_io !== nothing && close(telemetry_io)

                colptr_ref = Int64[]
                rowval_ref = Int64[]
                pattern_matches = 0
                for step in 1:6
                    state.timestep = step
                    Erebus.prepare_step_ambient!(state, coords, cfg, ws)
                    Erebus.interpolate_markers_to_grid!(
                        state,
                        coords,
                        cfg;
                        p2m_workspace=ws.p2m,
                        thread_buffers=ws.thread_buffers,
                        interp_arrays=ws.interp_arrays,
                    )
                    Erebus.solve_gravity!(
                        state, coords, cfg; F_grav=ws.F_grav, RP=ws.RP, SP=ws.SP
                    )
                    Erebus.update_step_start_pressures!(state)
                    Erebus.snapshot_step_start_inventories!(ws, state, cfg)
                    res = Erebus.solve_thermomechanical_iterations!(
                        state, coords, cfg, ws; dt_step_initial=state.dt
                    )
                    Erebus.diffuse_and_update_markers!(state, coords, cfg, ws)
                    Erebus.advect_markers!(
                        state,
                        coords,
                        cfg;
                        XWSSUM=ws.interp_arrays[32],
                        WTPSUM=ws.interp_arrays[33],
                    )
                    state.timesum += state.dt
                    if res.dt_reduced_by_maxDT
                        state.dt = res.dt_next
                    end

                    csc = ws.hydromech.L.cscmatrix
                    if step == 1
                        colptr_ref = copy(csc.colptr)
                        rowval_ref = copy(csc.rowval)
                    else
                        if csc.colptr == colptr_ref && csc.rowval == rowval_ref
                            pattern_matches += 1
                        end
                    end
                end

                @test pattern_matches == 5
                @test all(isfinite, state.grids.tk1)
                @test 100.0 < minimum(state.grids.tk1) < maximum(state.grids.tk1) < 3000.0
            end
        end

        # Seed ws_t FIRST with fixed_large so outer Dirichlet rows only retain off-diagonals
        # if explicit 0.0 stencil entries are inserted on pass 1.
        coords_t = GridCoordinates(17, 17; xsize=120_000.0, ysize=120_000.0)
        Ny1, Nx1 = coords_t.Ny1, coords_t.Nx1
        ws_t = ThermalLSEWorkspace(coords_t)
        tk1 = fill(250.0, Ny1, Nx1)
        for j in 1:Nx1, i in 1:Ny1
            r = hypot(coords_t.xp[j] - 60_000.0, coords_t.yp[i] - 60_000.0)
            tk1[i, j] = r <= 45_000.0 ? 700.0 : 220.0
        end
        RHOCP = fill(2.5e6, Ny1, Nx1)
        KX = fill(2.5, Ny1, Nx1)
        KY = fill(2.5, Ny1, Nx1)
        HR = fill(1.0e-7, Ny1, Nx1)
        HA = zeros(Ny1, Nx1)
        HS = zeros(Ny1, Nx1)
        DHP = zeros(Ny1, Nx1)
        RT = zeros(Ny1 * Nx1)
        dt_t = 1.0e10

        fixed_large = zeros(Bool, Ny1, Nx1)
        Erebus.compute_fixed_surface_mask!(
            fixed_large, coords_t; xcenter=60_000.0, ycenter=60_000.0, rplanet=48_000.0
        )
        LT0 = assemble_thermal_lse!(
            tk1,
            RHOCP,
            KX,
            KY,
            HR,
            HA,
            HS,
            DHP,
            RT,
            dt_t;
            coords=coords_t,
            workspace=ws_t,
            fixed=fixed_large,
        )
        colptr_t0 = copy(LT0.cscmatrix.colptr)
        rowval_t0 = copy(LT0.cscmatrix.rowval)

        fixed_small = zeros(Bool, Ny1, Nx1)
        Erebus.compute_fixed_surface_mask!(
            fixed_small, coords_t; xcenter=60_000.0, ycenter=60_000.0, rplanet=35_000.0
        )
        LT1 = assemble_thermal_lse!(
            tk1,
            RHOCP,
            KX,
            KY,
            HR,
            HA,
            HS,
            DHP,
            RT,
            dt_t;
            coords=coords_t,
            workspace=ws_t,
            fixed=fixed_small,
        )
        @test LT1.cscmatrix.colptr == colptr_t0
        @test LT1.cscmatrix.rowval == rowval_t0

        ws_t_fresh = ThermalLSEWorkspace(coords_t)
        RT_fresh = zeros(Ny1 * Nx1)
        LT1_fresh = assemble_thermal_lse!(
            tk1,
            RHOCP,
            KX,
            KY,
            HR,
            HA,
            HS,
            DHP,
            RT_fresh,
            dt_t;
            coords=coords_t,
            workspace=ws_t_fresh,
            fixed=fixed_small,
        )
        T_sol1 = reshape(LT1.cscmatrix \ RT, Ny1, Nx1)
        @test isapprox(T_sol1[fixed_small], tk1[fixed_small]; rtol=1.0e-13)
        @test reinterpret(UInt64, LT1.cscmatrix.nzval) ==
            reinterpret(UInt64, LT1_fresh.cscmatrix.nzval)

        LT2 = assemble_thermal_lse!(
            tk1, RHOCP, KX, KY, HR, HA, HS, DHP, RT, dt_t; coords=coords_t, workspace=ws_t
        )
        @test LT2.cscmatrix.colptr == colptr_t0
        @test LT2.cscmatrix.rowval == rowval_t0
    end

    @testset "Within-step UMFPACK reuse, step-start pivot reset, and checkpoint parity" begin
        mktempdir() do tmpdir
            cfg = SimulationConfig(;
                grid=GridConfig(; Nx=17, Ny=17, xsize=120_000.0, ysize=120_000.0),
                geometry=GeometryConfig(;
                    rplanet=45_000.0,
                    rcrust=35_000.0,
                    xcenter=60_000.0,
                    ycenter=60_000.0,
                    spherical_metric=true,
                    spherical_flow=true,
                ),
                time=TimeConfig(; n_steps=4, dt_initial=100.0),
                solver=SolverConfig(;
                    darcy_elimination=true, randomize_composition=false, seed=42
                ),
                output=OutputConfig(; mode=:telemetry, save_final=false, output_dir=tmpdir),
            )
            state, coords, ws, telemetry_io, _ = init_simulation(cfg; output_path=tmpdir)
            telemetry_io !== nothing && close(telemetry_io)

            # Step 1: verify UmfpackLU instance is reused in-place across nonlinear passes within a step
            state.timestep = 1
            Erebus.prepare_step_ambient!(state, coords, cfg, ws)
            Erebus.interpolate_markers_to_grid!(
                state,
                coords,
                cfg;
                p2m_workspace=ws.p2m,
                thread_buffers=ws.thread_buffers,
                interp_arrays=ws.interp_arrays,
            )
            Erebus.solve_gravity!(state, coords, cfg; F_grav=ws.F_grav, RP=ws.RP, SP=ws.SP)
            Erebus.update_step_start_pressures!(state)
            Erebus.snapshot_step_start_inventories!(ws, state, cfg)
            copyto!(state.grids.tk2, state.grids.tk1)

            Erebus.solve_stokes_darcy!(
                state, coords, cfg, ws; titer=1, dt_step_initial=state.dt
            )
            Erebus.solve_thermal_energy!(state, coords, cfg, ws; titer=1)
            hm_iter1 = ws.hydromech_cache
            th_iter1 = ws.thermal_cache
            csc_hm1 = ws.hydromech.L.cscmatrix
            csc_th1 = ws.thermal.LT.cscmatrix

            @test hm_iter1 isa SparseArrays.UMFPACK.UmfpackLU{Float64,Int64}
            @test th_iter1 isa SparseArrays.UMFPACK.UmfpackLU{Float64,Int64}

            # Second nonlinear pass in the same step reuses both UmfpackLU objects via lu!
            Erebus.solve_stokes_darcy!(
                state, coords, cfg, ws; titer=2, dt_step_initial=state.dt
            )
            Erebus.solve_thermal_energy!(state, coords, cfg, ws; titer=2)
            @test ws.hydromech_cache === hm_iter1
            @test ws.thermal_cache === th_iter1

            Erebus.diffuse_and_update_markers!(state, coords, cfg, ws)
            Erebus.advect_markers!(
                state, coords, cfg; XWSSUM=ws.interp_arrays[32], WTPSUM=ws.interp_arrays[33]
            )
            state.timesum += state.dt

            # Step 2: CSC matrix workspaces stay initialized while UMFPACK allocates fresh step-start pivots
            state.timestep = 2
            Erebus.prepare_step_ambient!(state, coords, cfg, ws)
            Erebus.interpolate_markers_to_grid!(
                state,
                coords,
                cfg;
                p2m_workspace=ws.p2m,
                thread_buffers=ws.thread_buffers,
                interp_arrays=ws.interp_arrays,
            )
            Erebus.solve_gravity!(state, coords, cfg; F_grav=ws.F_grav, RP=ws.RP, SP=ws.SP)
            Erebus.update_step_start_pressures!(state)
            Erebus.snapshot_step_start_inventories!(ws, state, cfg)
            Erebus.solve_thermomechanical_iterations!(
                state, coords, cfg, ws; dt_step_initial=state.dt
            )
            @test ws.hydromech.is_initialized
            @test ws.thermal.is_initialized
            @test ws.hydromech.L.cscmatrix === csc_hm1
            @test ws.thermal.LT.cscmatrix === csc_th1
            @test ws.hydromech_cache isa SparseArrays.UMFPACK.UmfpackLU{Float64,Int64}
            @test ws.thermal_cache isa SparseArrays.UMFPACK.UmfpackLU{Float64,Int64}
            @test ws.hydromech_cache !== hm_iter1
            @test ws.thermal_cache !== th_iter1

            @test Erebus._release_direct_solver_cache!("dummy_cache") === nothing
            @test Erebus._release_direct_solver_cache!(nothing) === nothing

            # Non-Umfpack cache passed into :umfpack branch releases cleanly and returns UmfpackLU
            L_id = SparseMatrixCSC{Float64,Int64}(Matrix{Float64}(I, 3, 3))
            S_id = zeros(3)
            c_umf = Erebus._solve_direct_lse!(
                S_id,
                L_id,
                [1.0, 2.0, 3.0],
                "dummy_foreign_cache",
                SolverConfig(; direct_solver=:umfpack),
                :thermal,
            )
            @test c_umf isa SparseArrays.UMFPACK.UmfpackLU{Float64,Int64}
            @test isapprox(S_id, [1.0, 2.0, 3.0]; rtol=1.0e-14)

            # Straight 4-step run vs step-2 checkpoint restart 0-ULP bitwise parity on reactive hydrothermal setup
            ht_base = load_config(
                joinpath(pkgdir(Erebus), "configs", "hydrothermal_reaction_on_32.toml")
            )
            dir_straight = joinpath(tmpdir, "straight")
            dir_ckpt = joinpath(tmpdir, "ckpt")
            dir_resume = joinpath(tmpdir, "resume")
            cfg_straight = override_config(
                ht_base,
                Dict{String,Any}(
                    "time.n_steps" => 4,
                    "output.mode" => "snapshots",
                    "output.savematstep" => 2,
                    "output.output_dir" => dir_straight,
                ),
            )
            st_straight = simulation_loop(cfg_straight; output_path=dir_straight)

            cfg_part1 = override_config(
                cfg_straight,
                Dict{String,Any}("time.n_steps" => 2, "output.output_dir" => dir_ckpt),
            )
            simulation_loop(cfg_part1; output_path=dir_ckpt)
            ckpt_file = joinpath(dir_ckpt, "output_00002.jld2")

            cfg_part2 = override_config(
                cfg_straight,
                Dict{String,Any}(
                    "time.n_steps" => 4,
                    "output.output_dir" => dir_resume,
                    "output.restart_from" => ckpt_file,
                ),
            )
            st_resume = simulation_loop(cfg_part2; output_path=dir_resume)

            @test reinterpret(UInt64, vec(st_resume.grids.tk1)) ==
                reinterpret(UInt64, vec(st_straight.grids.tk1))
            @test reinterpret(UInt64, vec(st_resume.grids.pf)) ==
                reinterpret(UInt64, vec(st_straight.grids.pf))
        end
    end

    @testset "Row-parallel SparseMatrixCSC sink assembly bitwise identity" begin
        coords = GridCoordinates(15, 13; xsize=130_000.0, ysize=120_000.0)
        Ny1, Nx1 = coords.Ny1, coords.Nx1
        rng = MersenneTwister(20261210)

        ETA = 1.0e19 .* (1.0 .+ rand(rng, Ny1, Nx1))
        ETAP = 1.0e19 .* (1.0 .+ rand(rng, Ny1, Nx1))
        GGG = 1.0e10 .* (1.0 .+ 0.2 .* rand(rng, Ny1, Nx1))
        GGGP = 1.0e10 .* (1.0 .+ 0.2 .* rand(rng, Ny1, Nx1))
        SXY0 = 1.0e5 .* randn(rng, Ny1, Nx1)
        SXX0 = 1.0e5 .* randn(rng, Ny1, Nx1)
        S330 = 1.0e5 .* randn(rng, Ny1, Nx1)
        RHOX = 2800.0 .+ 400.0 .* rand(rng, Ny1, Nx1)
        RHOY = 2800.0 .+ 400.0 .* rand(rng, Ny1, Nx1)
        RHOFX = 950.0 .+ 100.0 .* rand(rng, Ny1, Nx1)
        RHOFY = 950.0 .+ 100.0 .* rand(rng, Ny1, Nx1)
        RX = 1.0e9 .* (1.0 .+ rand(rng, Ny1, Nx1))
        RY = 1.0e9 .* (1.0 .+ rand(rng, Ny1, Nx1))
        ETAPHI = 1.0e20 .* (1.0 .+ rand(rng, Ny1, Nx1))
        BETAPHI = 1.0e-10 .* rand(rng, Ny1, Nx1)
        PHI = 0.05 .+ 0.15 .* rand(rng, Ny1, Nx1)
        PHIX = 0.05 .+ 0.15 .* rand(rng, Ny1, Nx1)
        PHIY = 0.05 .+ 0.15 .* rand(rng, Ny1, Nx1)
        gx = 0.05 .* randn(rng, Ny1, Nx1)
        gy = -0.15 .+ 0.02 .* randn(rng, Ny1, Nx1)
        pr0 = 5.0e6 .* rand(rng, Ny1, Nx1)
        pf0 = 4.0e6 .* rand(rng, Ny1, Nx1)
        pr = 5.0e6 .* rand(rng, Ny1, Nx1)
        pf = 18.0e6 .* ones(Ny1, Nx1)
        TEN = 5.0e6 .* ones(Ny1, Nx1)
        tk = 320.0 .+ 80.0 .* rand(rng, Ny1, Nx1)
        DMP = 1.0e-13 .* randn(rng, Ny1, Nx1)
        DQPF = 1.0e-13 .* randn(rng, Ny1, Nx1)
        dt = 2.0e9

        dry_partial = Matrix{Bool}(undef, Ny1, Nx1)
        for j in 1:Nx1, i in 1:Ny1
            dry_partial[i, j] = (i + j) % 3 == 0
        end

        # The surface has vents of each state
        vents = Erebus.SurfaceVents(Ny1, Nx1)
        fill!(vents.pores, 0.05)
        vents.body .= hypot.(coords.xp' .- 65_000.0, coords.yp .- 60_000.0) .<= 40_000.0
        vents.rock .= vents.body
        compute_vent_conductance!(
            vents, tk, coords, 65_000.0, 60_000.0, 10.0; spherical_flow=true
        )
        surface = findall(!isnan, vents.pressure)
        vents.state[surface] .= Int8.(mod.(eachindex(surface), 3))

        for (dof, assembler) in
            ((6, assemble_hydromechanical_lse!), (4, assemble_hydromechanical_4var_lse!))
            ws_hm = HydromechanicalLSEWorkspace(coords; dof_per_node=dof)
            R_ws = zeros(Ny1 * Nx1 * dof)

            # Pass 1 seeds ExtendableSparseMatrix
            assembler(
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
                R_ws;
                coords=coords,
                workspace=ws_hm,
                spherical_flow=true,
                xcenter=65_000.0,
                ycenter=60_000.0,
                S330=S330,
                hydrofracture=true,
                pr=pr,
                pf=pf,
                TEN=TEN,
                PHIX=PHIX,
                PHIY=PHIY,
                kphim0=[1.0e-13, 1.0e-13],
                phim0_val=0.1,
                vents=vents,
                DQPF=DQPF,
            )

            # Mutate coefficients and run Pass 2 (SparseMatrixCSC direct-slot path) vs fresh workspace
            ETA .*= 1.37
            ETAP .*= 0.83
            RX .*= 1.19
            L_pass2 = assembler(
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
                R_ws;
                coords=coords,
                workspace=ws_hm,
                spherical_flow=true,
                xcenter=65_000.0,
                ycenter=60_000.0,
                S330=S330,
                hydrofracture=true,
                pr=pr,
                pf=pf,
                TEN=TEN,
                PHIX=PHIX,
                PHIY=PHIY,
                kphim0=[1.0e-13, 1.0e-13],
                phim0_val=0.1,
                vents=vents,
                DQPF=DQPF,
            )

            ws_hm_fresh = HydromechanicalLSEWorkspace(coords; dof_per_node=dof)
            R_fresh = zeros(Ny1 * Nx1 * dof)
            L_fresh = assembler(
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
                R_fresh;
                coords=coords,
                workspace=ws_hm_fresh,
                spherical_flow=true,
                xcenter=65_000.0,
                ycenter=60_000.0,
                S330=S330,
                hydrofracture=true,
                pr=pr,
                pf=pf,
                TEN=TEN,
                PHIX=PHIX,
                PHIY=PHIY,
                kphim0=[1.0e-13, 1.0e-13],
                phim0_val=0.1,
                vents=vents,
                DQPF=DQPF,
            )

            @test L_pass2.colptr == L_fresh.colptr
            @test L_pass2.rowval == L_fresh.rowval
            @test reinterpret(UInt64, L_pass2.nzval) == reinterpret(UInt64, L_fresh.nzval)
            @test reinterpret(UInt64, R_ws) == reinterpret(UInt64, R_fresh)

            # Switching dry_nodes (partial -> all -> nothing -> partial) on the same workspace
            for dm in (dry_partial, trues(Ny1, Nx1), nothing, dry_partial)
                ws_dm_fresh = HydromechanicalLSEWorkspace(coords; dof_per_node=dof)
                R_dm_ws = zeros(Ny1 * Nx1 * dof)
                R_dm_fresh = zeros(Ny1 * Nx1 * dof)
                L_dm_ws = assembler(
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
                    R_dm_ws;
                    coords=coords,
                    workspace=ws_hm,
                    dry_nodes=dm,
                )
                L_dm_fresh = assembler(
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
                    R_dm_fresh;
                    coords=coords,
                    workspace=ws_dm_fresh,
                    dry_nodes=dm,
                )
                @test L_dm_ws.colptr == L_dm_fresh.colptr
                @test L_dm_ws.rowval == L_dm_fresh.rowval
                @test reinterpret(UInt64, L_dm_ws.nzval) ==
                    reinterpret(UInt64, L_dm_fresh.nzval)
                @test reinterpret(UInt64, R_dm_ws) == reinterpret(UInt64, R_dm_fresh)
            end
        end

        # Passing a 4-DOF workspace into 6-DOF assembly ignores the mismatched workspace safely
        ws_wrong_dof = HydromechanicalLSEWorkspace(coords; dof_per_node=4)
        R6_tmp = zeros(Ny1 * Nx1 * 6)
        L6_tmp = assemble_hydromechanical_lse!(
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
            R6_tmp;
            coords=coords,
            workspace=ws_wrong_dof,
        )
        @test size(L6_tmp) == (Ny1 * Nx1 * 6, Ny1 * Nx1 * 6)
        @test !ws_wrong_dof.is_initialized

        # Concurrent Threads.@spawn assembly on independent workspaces matches serial bits
        ws_ref4 = HydromechanicalLSEWorkspace(coords; dof_per_node=4)
        R_ref4 = zeros(Ny1 * Nx1 * 4)
        L_ref4 = assemble_hydromechanical_4var_lse!(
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
            R_ref4;
            coords=coords,
            workspace=ws_ref4,
            spherical_flow=true,
            xcenter=65_000.0,
            ycenter=60_000.0,
            S330=S330,
        )
        Zb_ref = zeros(Ny1, Nx1)
        Kb_ref = fill(2.5, Ny1, Nx1)
        Cb_ref = fill(2.5e6, Ny1, Nx1)
        ws_reft = ThermalLSEWorkspace(coords)
        R_reft = zeros(Ny1 * Nx1)
        LT_reft = assemble_thermal_lse!(
            tk,
            Cb_ref,
            Kb_ref,
            Kb_ref,
            Zb_ref,
            Zb_ref,
            Zb_ref,
            Zb_ref,
            R_reft,
            dt;
            coords=coords,
            workspace=ws_reft,
        )

        t_a = Threads.@spawn begin
            ws_a = HydromechanicalLSEWorkspace(coords; dof_per_node=4)
            Ra = zeros(Ny1 * Nx1 * 4)
            assemble_hydromechanical_4var_lse!(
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
                Ra;
                coords=coords,
                workspace=ws_a,
                spherical_flow=true,
                xcenter=65_000.0,
                ycenter=60_000.0,
                S330=S330,
            )
            La = assemble_hydromechanical_4var_lse!(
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
                Ra;
                coords=coords,
                workspace=ws_a,
                spherical_flow=true,
                xcenter=65_000.0,
                ycenter=60_000.0,
                S330=S330,
            )
            (copy(La.nzval), copy(Ra))
        end
        t_b = Threads.@spawn begin
            ws_b = ThermalLSEWorkspace(coords)
            Rb = zeros(Ny1 * Nx1)
            assemble_thermal_lse!(
                tk,
                Cb_ref,
                Kb_ref,
                Kb_ref,
                Zb_ref,
                Zb_ref,
                Zb_ref,
                Zb_ref,
                Rb,
                dt;
                coords=coords,
                workspace=ws_b,
            )
            LTb = assemble_thermal_lse!(
                tk,
                Cb_ref,
                Kb_ref,
                Kb_ref,
                Zb_ref,
                Zb_ref,
                Zb_ref,
                Zb_ref,
                Rb,
                dt;
                coords=coords,
                workspace=ws_b,
            )
            (copy(LTb.cscmatrix.nzval), copy(Rb))
        end
        nz_a, r_a = fetch(t_a)
        nz_b, r_b = fetch(t_b)
        @test reinterpret(UInt64, nz_a) == reinterpret(UInt64, L_ref4.nzval)
        @test reinterpret(UInt64, r_a) == reinterpret(UInt64, R_ref4)
        @test reinterpret(UInt64, nz_b) == reinterpret(UInt64, LT_reft.cscmatrix.nzval)
        @test reinterpret(UInt64, r_b) == reinterpret(UInt64, R_reft)

        # Error contract on missing SparseMatrixCSC slot in _add_lse!
        L_diag_only = sparse([1, 2], [1, 2], [1.0, 2.0], 2, 2)
        @test_throws ArgumentError Erebus._add_lse!(L_diag_only, 3.0, 1, 2)

        # Multi-thread (-t 4) vs single-thread (-t 1) bitwise determinism subprocess check across L6, L4, LT
        worker_code = """
        using Erebus, Erebus.Numerics, Random
        coords = GridCoordinates(13, 11; xsize=120_000.0, ysize=110_000.0)
        Ny1, Nx1 = coords.Ny1, coords.Nx1
        rng = MersenneTwister(99)
        ETA = 1.0e19 .* (1.0 .+ rand(rng, Ny1, Nx1))
        ETAP = 1.0e19 .* (1.0 .+ rand(rng, Ny1, Nx1))
        GGG = fill(1.0e10, Ny1, Nx1)
        GGGP = fill(1.0e10, Ny1, Nx1)
        SXY0 = 1.0e4 .* randn(rng, Ny1, Nx1)
        SXX0 = 1.0e4 .* randn(rng, Ny1, Nx1)
        S330 = 1.0e4 .* randn(rng, Ny1, Nx1)
        RHOX = fill(3000.0, Ny1, Nx1)
        RHOY = fill(3000.0, Ny1, Nx1)
        RHOFX = fill(1000.0, Ny1, Nx1)
        RHOFY = fill(1000.0, Ny1, Nx1)
        RX = fill(1.0e9, Ny1, Nx1)
        RY = fill(1.0e9, Ny1, Nx1)
        ETAPHI = fill(1.0e20, Ny1, Nx1)
        BETAPHI = fill(1.0e-10, Ny1, Nx1)
        PHI = fill(0.1, Ny1, Nx1)
        gx = fill(0.02, Ny1, Nx1)
        gy = fill(-0.1, Ny1, Nx1)
        pr0 = fill(1.0e6, Ny1, Nx1)
        pf0 = fill(1.0e6, Ny1, Nx1)
        pr = fill(2.0e6, Ny1, Nx1)
        pf = fill(9.0e6, Ny1, Nx1)
        TEN = fill(3.0e6, Ny1, Nx1)
        tk = fill(350.0, Ny1, Nx1)
        DMP = zeros(Ny1, Nx1)
        dt = 1.0e9
        ws6 = HydromechanicalLSEWorkspace(coords; dof_per_node=6)
        ws4 = HydromechanicalLSEWorkspace(coords; dof_per_node=4)
        wst = ThermalLSEWorkspace(coords)
        vents = Erebus.SurfaceVents(Ny1, Nx1)
        fill!(vents.pores, 0.05)
        vents.body .= hypot.(coords.xp' .- 60_000.0, coords.yp .- 55_000.0) .<= 40_000.0
        vents.rock .= vents.body
        Erebus.compute_vent_conductance!(
            vents, tk, coords, 60_000.0, 55_000.0, 10.0; spherical_flow=true,
        )
        vents.state .= ifelse.(isnan.(vents.pressure), Erebus.VENT_CLOSED, Erebus.VENT_LIMITED)
        R6 = zeros(Ny1 * Nx1 * 6)
        R4 = zeros(Ny1 * Nx1 * 4)
        RT = zeros(Ny1 * Nx1)
        fixed = zeros(Bool, Ny1, Nx1)
        Erebus.compute_fixed_surface_mask!(fixed, coords; xcenter=60_000.0, ycenter=55_000.0, rplanet=40_000.0)
        for pass in 1:2
            ETA .*= (pass == 2 ? 1.25 : 1.0)
            L6 = assemble_hydromechanical_lse!(
                ETA, ETAP, GGG, GGGP, SXY0, SXX0, RHOX, RHOY, RHOFX, RHOFY,
                RX, RY, ETAPHI, BETAPHI, PHI, gx, gy, pr0, pf0, DMP, dt, R6;
                coords=coords, workspace=ws6, spherical_flow=true,
                xcenter=60_000.0, ycenter=55_000.0, S330=S330,
                hydrofracture=true, pr=pr, pf=pf, TEN=TEN,
                vents=vents,
            )
            L4 = assemble_hydromechanical_4var_lse!(
                ETA, ETAP, GGG, GGGP, SXY0, SXX0, RHOX, RHOY, RHOFX, RHOFY,
                RX, RY, ETAPHI, BETAPHI, PHI, gx, gy, pr0, pf0, DMP, dt, R4;
                coords=coords, workspace=ws4, spherical_flow=true,
                xcenter=60_000.0, ycenter=55_000.0, S330=S330,
                hydrofracture=true, pr=pr, pf=pf, TEN=TEN,
                vents=vents,
            )
            LT = assemble_thermal_lse!(
                tk, fill(2.5e6, Ny1, Nx1), fill(2.5, Ny1, Nx1), fill(2.5, Ny1, Nx1),
                DMP, DMP, DMP, DMP, RT, dt; coords=coords, workspace=wst, fixed=fixed,
            )
            if pass == 2
                println(
                    hash(reinterpret(UInt64, L6.nzval)), ",",
                    hash(reinterpret(UInt64, R6)), ",",
                    hash(reinterpret(UInt64, L4.nzval)), ",",
                    hash(reinterpret(UInt64, R4)), ",",
                    hash(reinterpret(UInt64, LT.cscmatrix.nzval)), ",",
                    hash(reinterpret(UInt64, RT)),
                )
            end
        end
        """
        proj = dirname(
            something(Base.active_project(), joinpath(pkgdir(Erebus), "Project.toml"))
        )
        out_t1 = strip(
            read(`$(Base.julia_cmd()) --project=$proj -t 1 -e $worker_code`, String)
        )
        out_t4 = strip(
            read(`$(Base.julia_cmd()) --project=$proj -t 4 -e $worker_code`, String)
        )
        @test !isempty(out_t1)
        @test out_t1 == out_t4
    end

    @testset "Row-scaled backward LSE residual and 3-class discrimination guards" begin
        # Closed-form 3x3 tridiagonal system: L * S_exact = R
        L_tri = sparse(
            [1, 2, 1, 2, 3, 2, 3],
            [1, 1, 2, 2, 2, 3, 3],
            [4.0, -1.0, -1.0, 4.0, -1.0, -1.0, 4.0],
            3,
            3,
        )
        S_exact = [1.0, 2.0, 3.0]
        R_tri = [2.0, 4.0, 10.0]

        res_exact = Erebus._relative_lse_residual(L_tri, S_exact, R_tri)
        @test isapprox(res_exact, 0.0; atol=1.0e-15)

        # Perturb S[2] by +0.1: r = [-0.1, +0.4, -0.1], ||S_pert||_inf = 3.0.
        # Row 2 scale = (1 + 4 + 1) * 3.0 + 4.0 = 22.0 -> 0.4 / 22.0 = 1/55.
        S_pert = [1.0, 2.1, 3.0]
        work_buf = zeros(3)
        scale_buf = zeros(3)
        res_pert = Erebus._relative_lse_residual(
            L_tri, S_pert, R_tri; work=work_buf, scale_work=scale_buf
        )
        @test isapprox(res_pert, 1.0 / 55.0; rtol=1.0e-14)
        # 1. Norm-definition / prefactor guard (unscaled ||r||_inf / ||R||_inf = 0.04 != 1/55)
        @test 0.02 < abs(res_pert - 0.04) < 0.03
        # 2. Sign guard
        @test !signbit(res_pert)
        # 3. Scale guard
        @test 0.01 < res_pert < 0.03

        # Mixed-scale 2-DOF system (momentum 1e6 vs continuity 1e-10): catches 10% continuity error
        L_mix = sparse([1, 2], [1, 2], [1.0e6, 1.0e-10], 2, 2)
        R_mix = [1.0e6, 1.0e-10]
        res_mix = Erebus._relative_lse_residual(L_mix, [1.0, 1.1], R_mix; dof_stride=2)
        @test isapprox(res_mix, 1.0 / 21.0; rtol=1.0e-14)

        # Non-finite (NaN / Inf) guard returns Inf rather than 0.0
        @test isinf(Erebus._relative_lse_residual(L_tri, [NaN, 2.0, 3.0], R_tri))
        @test isinf(Erebus._relative_lse_residual(L_tri, S_exact, [NaN, 4.0, 10.0]))
        L_tri_nan = sparse([1, 2, 3], [1, 2, 3], [1.0, NaN, 1.0], 3, 3)
        @test isinf(Erebus._relative_lse_residual(L_tri_nan, S_exact, R_tri))

        # Degenerate zero-RHS limit (R = 0): zero solution yields 0.0; S = [1e-16, 0, 0] yields |4|/(|4|+|-1|) = 4/5
        R_zero = zeros(3)
        @test iszero(Erebus._relative_lse_residual(L_tri, zeros(3), R_zero))
        res_homog = Erebus._relative_lse_residual(L_tri, [1.0e-16, 0.0, 0.0], R_zero)
        @test isapprox(res_homog, 0.8; rtol=1.0e-14)

        # Error contract on mismatched vector lengths and invalid dof_stride
        @test_throws DimensionMismatch Erebus._relative_lse_residual(L_tri, zeros(2), R_tri)
        @test_throws DimensionMismatch Erebus._relative_lse_residual(
            L_tri, S_exact, zeros(4)
        )
        @test_throws ArgumentError Erebus._relative_lse_residual(
            L_tri, S_exact, R_tri; dof_stride=0
        )
    end

    @testset "SolverConfig direct_solver validation, TOML roundtrip, and restart allowlist" begin
        sv_def = SolverConfig()
        @test sv_def.direct_solver === :umfpack
        @test sv_def.pardiso_nthreads == 0
        @test sv_def.pardiso_max_refine == 20

        @test_throws ArgumentError validate_config(
            SimulationConfig(solver=SolverConfig(use_pardiso=true))
        )
        @test_throws ArgumentError validate_config(
            SimulationConfig(solver=SolverConfig(direct_solver=:superlu))
        )
        @test_throws DomainError validate_config(
            SimulationConfig(solver=SolverConfig(pardiso_nthreads=-1))
        )
        @test_throws DomainError validate_config(
            SimulationConfig(solver=SolverConfig(pardiso_max_refine=-1))
        )
        @test validate_config(
            SimulationConfig(solver=SolverConfig(pardiso_max_refine=30))
        ) === nothing
        @test_throws DomainError validate_config(
            SimulationConfig(solver=SolverConfig(pardiso_max_refine=31))
        )

        # TOML save/load roundtrip and override_config string-to-Symbol coercion
        mktempdir() do tmpdir
            cfg_custom = override_config(
                default_config(),
                Dict{String,Any}(
                    "solver.direct_solver" => "auto",
                    "solver.pardiso_nthreads" => 16,
                    "solver.pardiso_max_refine" => 1,
                ),
            )
            @test cfg_custom.solver.direct_solver === :auto
            @test cfg_custom.solver.pardiso_nthreads == 16
            @test cfg_custom.solver.pardiso_max_refine == 1

            toml_path = joinpath(tmpdir, "direct_solver_roundtrip.toml")
            save_config(toml_path, cfg_custom)
            cfg_loaded = load_config(toml_path)
            @test cfg_loaded.solver.direct_solver === :auto
            @test cfg_loaded.solver.pardiso_nthreads == 16
            @test cfg_loaded.solver.pardiso_max_refine == 1

            # Restart compatibility allowlist permits switching direct solver and thread counts
            diffs = Erebus.compare_restart_configs(default_config(), cfg_loaded)
            @test isempty(diffs)

            # Negative control: changing a physics-altering solver field is still flagged
            cfg_bad_restart = override_config(
                cfg_loaded, Dict{String,Any}("solver.darcy_elimination" => true)
            )
            diffs_bad = Erebus.compare_restart_configs(default_config(), cfg_bad_restart)
            @test any(d -> occursin("darcy_elimination", d), diffs_bad)

            # `:auto` logs the resolved solver during init_simulation
            cfg_auto_init = override_config(
                cfg_loaded,
                Dict{String,Any}(
                    "output.mode" => "telemetry",
                    "output.save_final" => false,
                    "output.output_dir" => tmpdir,
                ),
            )
            @test_logs (:info, r"direct_solver = :auto resolved to") match_mode = :any begin
                _, _, _, tio, _ = init_simulation(cfg_auto_init; output_path=tmpdir)
                tio !== nothing && close(tio)
            end
        end
    end

    @testset "Conditional MKL_jll 64-bit PARDISO extension verification" begin
        @test Erebus._mkl_pardiso_is_functional(Val(:fallback)) == false
        @test Erebus._mkl_pardiso_solve!(Val(:fallback)) === nothing
        ext_src = read(
            normpath(joinpath(@__DIR__, "..", "ext", "ErebusMKLJllExt.jl")), String
        )
        @test occursin(r"(?m)^\s*iparm\[2\]\s*=\s*2\b", ext_src)
        @test !occursin(r"(?m)^\s*iparm\[2\]\s*=\s*3\b", ext_src)
        if Erebus._mkl_pardiso_available()
            @test Erebus._resolve_direct_solver(SolverConfig(direct_solver=:auto)) ===
                :mkl_pardiso
            coords_m = GridCoordinates(11, 11; xsize=100_000.0, ysize=100_000.0)
            Ny1, Nx1 = coords_m.Ny1, coords_m.Nx1
            rng_m = MersenneTwister(2026)
            # Heterogeneous 100x viscosity contrast + spherical_flow so velocities and pressures are nontrivial
            ETA = [
                if hypot(
                    coords_m.xvx[min(j, Nx1)] - 50_000.0,
                    coords_m.yvy[min(i, Ny1)] - 50_000.0,
                ) <= 35_000.0
                    1.0e20
                else
                    1.0e18
                end for i in 1:Ny1, j in 1:Nx1
            ]
            ETAP = copy(ETA)
            GGG = fill(1.0e10, Ny1, Nx1)
            GGGP = fill(1.0e10, Ny1, Nx1)
            Z = zeros(Ny1, Nx1)
            RHO = 2800.0 .+ 300.0 .* rand(rng_m, Ny1, Nx1)
            RHOF = fill(1000.0, Ny1, Nx1)
            RX = 1.0e9 .* (1.0 .+ 0.5 .* rand(rng_m, Ny1, Nx1))
            ETAPHI = 2.0 .* ETAP
            PHI = fill(0.1, Ny1, Nx1)
            gx = [0.04 * (50_000.0 - coords_m.xp[j]) / 50_000.0 for i in 1:Ny1, j in 1:Nx1]
            gy = [0.04 * (50_000.0 - coords_m.yp[i]) / 50_000.0 for i in 1:Ny1, j in 1:Nx1]
            R4 = zeros(Ny1 * Nx1 * 4)
            ws_hm = HydromechanicalLSEWorkspace(coords_m; dof_per_node=4)
            L4 = assemble_hydromechanical_4var_lse!(
                ETA,
                ETAP,
                GGG,
                GGGP,
                Z,
                Z,
                RHO,
                RHO,
                RHOF,
                RHOF,
                RX,
                RX,
                ETAPHI,
                Z,
                PHI,
                gx,
                gy,
                Z,
                Z,
                Z,
                1.0e9,
                R4;
                coords=coords_m,
                workspace=ws_hm,
                spherical_flow=true,
                xcenter=50_000.0,
                ycenter=50_000.0,
            )
            S_umf = zeros(length(R4))
            Erebus._solve_direct_umfpack!(S_umf, L4, R4, nothing)

            sv_mkl4 = SolverConfig(;
                direct_solver=:mkl_pardiso, darcy_elimination=true, pardiso_nthreads=2
            )
            S_mkl = zeros(length(R4))
            cache1 = Erebus._solve_direct_lse!(S_mkl, L4, R4, nothing, sv_mkl4, :hydromech)
            @test Erebus._relative_lse_residual(L4, S_mkl, R4; dof_stride=4) < 1.0e-11
            # Compare every physical field component (vx, vy, Pt, Pf) separately
            for c in 1:4
                @test isapprox(S_mkl[c:4:end], S_umf[c:4:end]; rtol=1.0e-7, atol=1.0e-18)
            end

            # Reuse symbolic cache across mutated numeric entries
            ETA .*= 1.5
            L4_b = assemble_hydromechanical_4var_lse!(
                ETA,
                ETAP,
                GGG,
                GGGP,
                Z,
                Z,
                RHO,
                RHO,
                RHOF,
                RHOF,
                RX,
                RX,
                ETAPHI,
                Z,
                PHI,
                gx,
                gy,
                Z,
                Z,
                Z,
                1.0e9,
                R4;
                coords=coords_m,
                workspace=ws_hm,
                spherical_flow=true,
                xcenter=50_000.0,
                ycenter=50_000.0,
            )
            cache2 = Erebus._solve_direct_lse!(S_mkl, L4_b, R4, cache1, sv_mkl4, :hydromech)
            @test cache2 === cache1
            @test Erebus._relative_lse_residual(L4_b, S_mkl, R4; dof_stride=4) < 1.0e-11

            ext_mkl = Base.get_extension(Erebus, :ErebusMKLJllExt)
            @test ext_mkl._get_pardiso_threads() == 2
            @test cache1.iparm[2] == 2
            @test cache1.iparm[10] == 13
            @test cache1.iparm[12] == 2
            @test cache1.iparm[8] == 2

            # Force live symbolic re-analysis via reanalysis_tol = 0.0 without corrupting pt
            cache3 = @test_logs (
                :info, r"Refreshing MKL PARDISO symbolic analysis after numeric drift"
            ) match_mode = :any begin
                Erebus._mkl_pardiso_solve!(
                    Val(:mkl),
                    S_mkl,
                    L4_b,
                    R4,
                    cache2,
                    2,
                    20,
                    0;
                    reanalysis_tol=0.0,
                    dof_stride=4,
                )
            end
            @test cache3 === cache2
            @test cache3.iparm[2] == 2
            @test cache3.iparm[8] == 20
            @test !cache3.released
            @test !all(iszero, cache3.pt)
            @test Erebus._relative_lse_residual(L4_b, S_mkl, R4; dof_stride=4) < 1.0e-11

            # Post-release solve allocates a fresh cache instead of reusing zeroed pt
            Erebus._release_direct_solver_cache!(cache3)
            @test cache3.released == true
            Erebus._release_direct_solver_cache!(cache3)
            @test cache3.released == true
            cache4 = Erebus._solve_direct_lse!(S_mkl, L4_b, R4, cache3, sv_mkl4, :hydromech)
            @test cache4 !== cache3
            @test !cache4.released
            @test Erebus._relative_lse_residual(L4_b, S_mkl, R4; dof_stride=4) < 1.0e-11

            # Exercise heterogeneous 6-field Stokes-Darcy solve vs UMFPACK per field + cache4 mismatch release
            sv_mkl6 = SolverConfig(;
                direct_solver=:mkl_pardiso, darcy_elimination=false, pardiso_nthreads=2
            )
            ws_hm6 = HydromechanicalLSEWorkspace(coords_m; dof_per_node=6)
            R6 = zeros(Ny1 * Nx1 * 6)
            L6 = assemble_hydromechanical_lse!(
                ETA,
                ETAP,
                GGG,
                GGGP,
                Z,
                Z,
                RHO,
                RHO,
                RHOF,
                RHOF,
                RX,
                RX,
                ETAPHI,
                Z,
                PHI,
                gx,
                gy,
                Z,
                Z,
                Z,
                1.0e9,
                R6;
                coords=coords_m,
                workspace=ws_hm6,
                spherical_flow=true,
                xcenter=50_000.0,
                ycenter=50_000.0,
            )
            S6_umf = zeros(length(R6))
            Erebus._solve_direct_umfpack!(S6_umf, L6, R6, nothing)
            S6_mkl = zeros(length(R6))
            cache6 = Erebus._solve_direct_lse!(S6_mkl, L6, R6, cache4, sv_mkl6, :hydromech)
            @test cache4.released == true
            @test cache6 !== cache4
            @test Erebus._relative_lse_residual(L6, S6_mkl, R6; dof_stride=6) < 1.0e-11
            for c in 1:6
                @test isapprox(S6_mkl[c:6:end], S6_umf[c:6:end]; rtol=1.0e-6, atol=1.0e-18)
            end
            Erebus._release_direct_solver_cache!(cache6)

            # 1-field two-level thermal MKL solve compared against UMFPACK
            ws_th = ThermalLSEWorkspace(coords_m)
            tk1_m = 300.0 .+ 400.0 .* rand(rng_m, Ny1, Nx1)
            RHOCP_m = fill(2.5e6, Ny1, Nx1)
            K_m = 1.5 .+ 2.0 .* rand(rng_m, Ny1, Nx1)
            HR_m = fill(1.0e-7, Ny1, Nx1)
            RT_m = zeros(Ny1 * Nx1)
            LT_m = assemble_thermal_lse!(
                tk1_m,
                RHOCP_m,
                K_m,
                K_m,
                HR_m,
                Z,
                Z,
                Z,
                RT_m,
                1.0e9;
                coords=coords_m,
                workspace=ws_th,
            )
            ST_umf = zeros(length(RT_m))
            Erebus._solve_direct_umfpack!(ST_umf, LT_m.cscmatrix, RT_m, nothing)
            ST_mkl = zeros(length(RT_m))
            cache_t = Erebus._solve_direct_lse!(
                ST_mkl, LT_m.cscmatrix, RT_m, nothing, sv_mkl4, :thermal
            )
            @test Erebus._relative_lse_residual(LT_m.cscmatrix, ST_mkl, RT_m) < 1.0e-11
            @test isapprox(ST_mkl, ST_umf; rtol=1.0e-11)
            Erebus._release_direct_solver_cache!(cache_t)

            # :auto init logging and UmfpackLU <-> MKLPardiso64Cache cache handoff
            @test (@test_logs (:info, r"resolved to :mkl_pardiso") Erebus._check_init_direct_solver(
                SimulationConfig(;
                    solver=SolverConfig(; direct_solver=:auto, pardiso_nthreads=0)
                ),
            )) === nothing
            @test (@test_logs (:info, r"resolved to :mkl_pardiso \(threads = 2\)") Erebus._check_init_direct_solver(
                SimulationConfig(;
                    solver=SolverConfig(; direct_solver=:auto, pardiso_nthreads=2)
                ),
            )) === nothing
            ST_u1 = zeros(length(RT_m))
            cache_umf_t = Erebus._solve_direct_lse!(
                ST_u1,
                LT_m.cscmatrix,
                RT_m,
                nothing,
                SolverConfig(; direct_solver=:umfpack),
                :thermal,
            )
            @test cache_umf_t isa SparseArrays.UMFPACK.UmfpackLU{Float64,Int64}
            ST_auto = zeros(length(RT_m))
            cache_auto_t = Erebus._solve_direct_lse!(
                ST_auto,
                LT_m.cscmatrix,
                RT_m,
                cache_umf_t,
                SolverConfig(; direct_solver=:auto, pardiso_nthreads=0),
                :thermal,
            )
            @test !(cache_auto_t isa SparseArrays.UMFPACK.UmfpackLU)
            @test isapprox(ST_auto, ST_umf; rtol=1.0e-11)
            ST_u2 = zeros(length(RT_m))
            cache_umf_t2 = Erebus._solve_direct_lse!(
                ST_u2,
                LT_m.cscmatrix,
                RT_m,
                cache_auto_t,
                SolverConfig(; direct_solver=:umfpack),
                :thermal,
            )
            @test cache_auto_t.released == true
            @test cache_umf_t2 isa SparseArrays.UMFPACK.UmfpackLU{Float64,Int64}
            @test isapprox(ST_u2, ST_umf; rtol=1.0e-12)

            # Multi-step cross-step MKLPardiso64Cache persistence in solve_thermomechanical_iterations!
            mktempdir() do tmpdir
                cfg_mkl_sim = SimulationConfig(;
                    grid=GridConfig(; Nx=13, Ny=13, xsize=120_000.0, ysize=120_000.0),
                    geometry=GeometryConfig(;
                        rplanet=45_000.0,
                        rcrust=35_000.0,
                        xcenter=60_000.0,
                        ycenter=60_000.0,
                    ),
                    time=TimeConfig(; n_steps=3, dt_initial=100.0),
                    solver=SolverConfig(;
                        direct_solver=:mkl_pardiso,
                        pardiso_nthreads=2,
                        darcy_elimination=true,
                        randomize_composition=false,
                        seed=42,
                    ),
                    output=OutputConfig(;
                        mode=:telemetry, save_final=false, output_dir=tmpdir
                    ),
                )
                st_m, crd_m, ws_m, tio_m, _ = init_simulation(
                    cfg_mkl_sim; output_path=tmpdir
                )
                tio_m !== nothing && close(tio_m)
                hm_step_caches = Any[]
                th_step_caches = Any[]
                for step in 1:3
                    st_m.timestep = step
                    Erebus.prepare_step_ambient!(st_m, crd_m, cfg_mkl_sim, ws_m)
                    Erebus.interpolate_markers_to_grid!(
                        st_m,
                        crd_m,
                        cfg_mkl_sim;
                        p2m_workspace=ws_m.p2m,
                        thread_buffers=ws_m.thread_buffers,
                        interp_arrays=ws_m.interp_arrays,
                    )
                    Erebus.solve_gravity!(
                        st_m, crd_m, cfg_mkl_sim; F_grav=ws_m.F_grav, RP=ws_m.RP, SP=ws_m.SP
                    )
                    Erebus.update_step_start_pressures!(st_m)
                    Erebus.snapshot_step_start_inventories!(ws_m, st_m, cfg_mkl_sim)
                    Erebus.solve_thermomechanical_iterations!(
                        st_m, crd_m, cfg_mkl_sim, ws_m; dt_step_initial=st_m.dt
                    )
                    push!(hm_step_caches, ws_m.hydromech_cache)
                    push!(th_step_caches, ws_m.thermal_cache)
                    Erebus.diffuse_and_update_markers!(st_m, crd_m, cfg_mkl_sim, ws_m)
                    Erebus.advect_markers!(
                        st_m,
                        crd_m,
                        cfg_mkl_sim;
                        XWSSUM=ws_m.interp_arrays[32],
                        WTPSUM=ws_m.interp_arrays[33],
                    )
                    st_m.timesum += st_m.dt
                end
                @test all(c -> c === hm_step_caches[1], hm_step_caches)
                @test all(c -> c === th_step_caches[1], th_step_caches)
                Erebus._finalize_simulation_loop!(ws_m, nothing)
                @test ws_m.hydromech_cache === nothing
                @test ws_m.thermal_cache === nothing
                @test hm_step_caches[1].released == true
                @test th_step_caches[1].released == true

                # Monolithic hydrofracture Newton under MKL PARDISO preserves ws.hydromech_cache
                # and leaves no unreleased temporary cache handle.
                cfg_mkl_hf = override_config(
                    load_config(
                        joinpath(@__DIR__, "..", "configs", "hydrothermal_benchmark.toml")
                    ),
                    Dict{String,Any}(
                        "grid.Nx" => 9,
                        "grid.Ny" => 9,
                        "solver.direct_solver" => "mkl_pardiso",
                        "solver.darcy_elimination" => true,
                        "solver.anderson_depth" => 5,
                        "poroelasticity.hydrofracture" => true,
                        "poroelasticity.theta_frac" => 1.0,
                        "output.output_dir" => tmpdir,
                    ),
                )
                st_h, cd_h, ws_h, _, _ = init_simulation(cfg_mkl_hf; output_path=tmpdir)
                Erebus.prepare_step_ambient!(st_h, cd_h, cfg_mkl_hf, ws_h)
                for m in 1:length(st_h.markers)
                    st_h.markers.core.tm[m] != 3 && (st_h.markers.core.tkm[m] = 350.0)
                end
                Erebus.radiogenic_heating!(st_h, cd_h, cfg_mkl_hf)
                Erebus.snapshot_radiogenic_step_start!(ws_h, st_h, cfg_mkl_hf)
                Erebus.interpolate_markers_to_grid!(
                    st_h,
                    cd_h,
                    cfg_mkl_hf;
                    p2m_workspace=ws_h.p2m,
                    thread_buffers=ws_h.thread_buffers,
                    interp_arrays=ws_h.interp_arrays,
                )
                Erebus.solve_gravity!(
                    st_h, cd_h, cfg_mkl_hf; F_grav=ws_h.F_grav, RP=ws_h.RP, SP=ws_h.SP
                )
                Erebus.apply_surface_radiation!(st_h, cd_h, cfg_mkl_hf)
                Erebus.snapshot_step_start_inventories!(ws_h, st_h, cfg_mkl_hf)
                Erebus.solve_stokes_darcy!(
                    st_h, cd_h, cfg_mkl_hf, ws_h; titer=1, dt_step_initial=st_h.dt
                )
                Erebus.update_step_start_pressures!(st_h)
                st_h.timestep = 2
                st_h.dt = 8.0e4
                fill!(st_h.grids.TEN, 5.0e4)
                fill!(st_h.grids.COH, 2.0e5)
                for i in 4:6, j in 4:6
                    st_h.grids.pf0[i, j] = st_h.grids.pr0[i, j] + 5.0e4 + 4.0e5
                end
                st_h.grids.pf .= st_h.grids.pf0
                st_h.grids.pr .= st_h.grids.pr0
                copyto!(ws_h.hydromech.rx_eff, st_h.grids.RX)
                copyto!(ws_h.hydromech.ry_eff, st_h.grids.RY)
                Erebus.assemble_and_solve_hydromechanical!(
                    st_h,
                    cd_h,
                    cfg_mkl_hf,
                    ws_h;
                    titer=1,
                    iplast=1,
                    cur_betasolid=cfg_mkl_hf.poroelasticity.betasolid,
                    cur_betafluid=cfg_mkl_hf.poroelasticity.betafluid,
                    use_precomputed_r_eff=true,
                )
                Erebus._unpack_hydromechanical_solution!(st_h, cd_h, cfg_mkl_hf, ws_h)
                Erebus._evaluate_raw_hf_resistances!(ws_h, st_h.grids, cfg_mkl_hf)
                hm_c0 = ws_h.hydromech_cache
                snap_mkl = Erebus._snapshot_hf_newton(st_h, ws_h)
                temp_mkl = Any[]
                ok_mkl, stg_mkl = Erebus._solve_monolithic_hf_newton!(
                    st_h,
                    cd_h,
                    cfg_mkl_hf,
                    ws_h,
                    cfg_mkl_hf.poroelasticity.betasolid,
                    cfg_mkl_hf.poroelasticity.betafluid;
                    hf_tol=0.05,
                    allow_heavy=true,
                    temp_caches=temp_mkl,
                )
                @test ok_mkl && stg_mkl in (:s1, :s2, :s3)
                @test length(unique(temp_mkl)) >= 2
                @test all(c -> c.released == true, unique(temp_mkl))
                @test ws_h.hydromech_cache === hm_c0
                @test hm_c0.released == false
                # Restore unconverged state so forced failure allocates both Jacobian and verification caches.
                Erebus._restore_hf_newton!(st_h, ws_h, snap_mkl)
                temp_mkl_fail = Any[]
                ok_mkl_f, stg_mkl_f = Erebus._solve_monolithic_hf_newton!(
                    st_h,
                    cd_h,
                    cfg_mkl_hf,
                    ws_h,
                    cfg_mkl_hf.poroelasticity.betasolid,
                    cfg_mkl_hf.poroelasticity.betafluid;
                    hf_tol=0.0,
                    allow_heavy=false,
                    max_direct_iters=2,
                    temp_caches=temp_mkl_fail,
                )
                @test !ok_mkl_f && stg_mkl_f === :fail
                @test length(unique(temp_mkl_fail)) >= 2
                @test all(c -> c.released == true, unique(temp_mkl_fail))
                @test ws_h.hydromech_cache === hm_c0
                @test hm_c0.released == false
                Erebus._finalize_simulation_loop!(ws_h, nothing)
                @test ws_h.hydromech_cache === nothing
                @test hm_c0.released == true
            end

            # Domain and error contracts on _mkl_pardiso_solve!
            L_rect = sparse([1, 2], [1, 2], [1.0, 1.0], 2, 3)
            @test_throws DimensionMismatch Erebus._mkl_pardiso_solve!(
                Val(:mkl), zeros(3), L_rect, ones(2), nothing, 1, 1, 0
            )
            L_sq2 = sparse([1, 2], [1, 2], [1.0, 2.0], 2, 2)
            @test_throws DimensionMismatch Erebus._mkl_pardiso_solve!(
                Val(:mkl), zeros(3), L_sq2, ones(2), nothing, 1, 1, 0
            )
            @test_throws ErrorException Erebus._mkl_pardiso_solve!(
                Val(:mkl), zeros(2), L_sq2, [NaN, 1.0], nothing, 1, 1, 0
            )
            L_nan = sparse([1, 2], [1, 2], [NaN, 1.0], 2, 2)
            @test_throws ErrorException Erebus._mkl_pardiso_solve!(
                Val(:mkl), zeros(2), L_nan, [1.0, 1.0], nothing, 1, 1, 0
            )
            L_sing = sparse([1, 2], [1, 2], [1.0, 0.0], 2, 2)
            @test_throws ErrorException Erebus._mkl_pardiso_solve!(
                Val(:mkl), zeros(2), L_sing, [1.0, 1.0], nothing, 1, 1, 0
            )
        else
            @test Erebus._resolve_direct_solver(SolverConfig(direct_solver=:auto)) ===
                :umfpack
            mktempdir() do tmpdir
                cfg_mkl_unavail = SimulationConfig(;
                    solver=SolverConfig(; direct_solver=:mkl_pardiso),
                    output=OutputConfig(;
                        mode=:telemetry, save_final=false, output_dir=tmpdir
                    ),
                )
                @test_throws ArgumentError init_simulation(
                    cfg_mkl_unavail; output_path=tmpdir
                )
            end
            L_id = SparseMatrixCSC{Float64,Int64}(Matrix{Float64}(I, 3, 3))
            @test_throws ArgumentError Erebus._solve_direct_lse!(
                zeros(3),
                L_id,
                ones(3),
                nothing,
                SolverConfig(; direct_solver=:mkl_pardiso),
                :thermal,
            )
        end
    end
end
