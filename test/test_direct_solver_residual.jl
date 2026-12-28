using Erebus
using LinearAlgebra
using SparseArrays
using Test

"""
Factorize a dimensionless test matrix with a drop tolerance.

# Arguments
- `L`: sparse matrix with a weak off-diagonal entry.
- `drop`: dimensionless threshold for small entries in the factors.

# Returns
- A UMFPACK factor that retains the threshold on reuse.

# Throws
- `SingularException` if the factorization fails on a singular matrix.
"""
function lossy_umfpack_factor(L::SparseMatrixCSC{Float64,Int64}, drop::Float64)
    control = SparseArrays.UMFPACK.get_umfpack_control(Float64, Int64)
    control[SparseArrays.UMFPACK.JL_UMFPACK_DROPTOL] = drop
    return lu(dropzeros!(copy(L)); control=control)
end

"""
Couple 2 unknowns of the same field for 1, 4 and 6 fields per node.

# Arguments
- `coupling`: dimensionless coefficient in row 1 and column 13.

# Returns
- A sparse identity matrix of order 24 with the specified coupling.

# Throws
- No input errors for a finite coefficient.
"""
function weakly_coupled_identity(coupling::Float64)
    L = sparse(1.0 * I, 24, 24)
    L[1, 13] = coupling
    return SparseMatrixCSC{Float64,Int64}(L)
end

"""
Capture a solver error for comparison with the residual.

# Arguments
- `f`: solver call with no arguments.

# Returns
- The message of an `ErrorException`, or an empty string on success.

# Throws
- Propagates all other exceptions from `f`.
"""
function error_message(f)
    try
        f()
    catch err
        err isa ErrorException && return err.msg
        rethrow()
    end
    return ""
end

@testset "Residual limit of the direct solvers" begin
    solve_with(S, L, R, cache, tag; elim=false) = Erebus._solve_direct_lse!(
        S,
        L,
        R,
        cache,
        SolverConfig(; direct_solver=:umfpack, darcy_elimination=elim),
        tag,
    )
    systems = ((:thermal, false, 1), (:hydromech, true, 4), (:hydromech, false, 6))

    @testset "One wrong entry stops the solve: $tag, $stride fields per node" for (
            tag, elim, stride
        ) in systems
        # Unknown 1 couples to unknown 13, which is the same field for 1, 4 and 6 fields per
        # node. The large entry shares field 1 only if the solver swaps strides 4 and 6
        # or treats the flow as a single field.
        L = weakly_coupled_identity(2.0e-4)
        R = ones(24)
        stride > 1 && (R[stride == 4 ? 7 : 5] = 1.0e6)

        # Exact solution: x[1] = 1 - 2e-4, every other unknown equals its right-hand side.
        S = zeros(24)
        good = solve_with(S, L, R, nothing, tag; elim=elim)
        @test good isa SparseArrays.UMFPACK.UmfpackLU{Float64,Int64}
        @test isapprox(S[1], 1.0 - 2.0e-4; rtol=1.0e-14)
        @test Erebus._relative_lse_residual(L, S, R; dof_stride=stride) < 1.0e-14

        # The lossy factor loses the coupling: x[1] = 1 is the only wrong entry, and its row
        # has the residual 2e-4 / (1 + 2e-4 + 1).
        S_bad = zeros(24)
        ldiv!(S_bad, lossy_umfpack_factor(L, 1.0e-3), R)
        changed = findall(.!isapprox.(S_bad, S; rtol=1.0e-12))
        @test changed == [1]
        @test isapprox(
            Erebus._relative_lse_residual(L, S_bad, R; dof_stride=stride),
            2.0e-4 / 2.0002;
            rtol=1.0e-9,
        )

        msg = error_message() do
            solve_with(zeros(24), L, R, lossy_umfpack_factor(L, 1.0e-3), tag; elim=elim)
        end
        @test startswith(msg, "Direct UMFPACK solver failed (")
        @test occursin("rel_res=", msg)
        # The next fracture stage can start after this error.
        @test Erebus._is_recoverable_hf_newton_error(ErrorException(msg))
    end

    @testset "Heat has a single field" begin
        L = weakly_coupled_identity(2.0e-4)
        R = ones(24)
        R[2] = 1.0e6
        S = zeros(24)
        factor = lossy_umfpack_factor(L, 1.0e-3)
        @test solve_with(S, L, R, factor, :thermal) === factor
        @test isapprox(S[1], 1.0; atol=1.0e-14)
        @test isapprox(Erebus._relative_lse_residual(L, S, R), 2.0e-10; rtol=3.0e-4)
    end

    @testset "Relative limit for $tag with $stride fields per node" for (
            tag, elim, stride
        ) in systems
        # The missing coupling c gives the residual c / (2 + c) at each scale.
        for scale in (1.0e-12, 1.0, 1.0e12), (c, stops) in ((1.9e-8, false), (2.1e-8, true))
            L = scale .* weakly_coupled_identity(c)
            R = fill(scale, 24)
            S = zeros(24)
            factor = lossy_umfpack_factor(L, 1.0e-3)
            msg = error_message() do
                solve_with(S, L, R, factor, tag; elim=elim)
            end
            @test isapprox(
                Erebus._relative_lse_residual(L, S, R; dof_stride=stride),
                c / (2 + c);
                rtol=1.0e-7,
            )
            if stops
                @test startswith(msg, "Direct UMFPACK solver failed (")
                @test occursin("rel_res=", msg)
            else
                @test isempty(msg)
            end
        end
    end

    @testset "Both solves of a time step stop on an inaccurate factor" begin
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
                time=TimeConfig(; n_steps=1, dt_initial=100.0),
                solver=SolverConfig(;
                    direct_solver=:umfpack,
                    darcy_elimination=true,
                    randomize_composition=false,
                    seed=42,
                ),
                output=OutputConfig(; mode=:telemetry, save_final=false, output_dir=tmpdir),
            )
            state, coords, ws, telemetry_io, _ = init_simulation(cfg; output_path=tmpdir)
            telemetry_io !== nothing && close(telemetry_io)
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
            flow!(titer) = Erebus.solve_stokes_darcy!(
                state, coords, cfg, ws; titer=titer, dt_step_initial=state.dt
            )
            heat!(titer) = Erebus.solve_thermal_energy!(state, coords, cfg, ws; titer=titer)
            residual(L, S, R, stride) =
                Erebus._relative_lse_residual(L.cscmatrix, S, R; dof_stride=stride)

            # The first pass is accurate and leaves 1 factor per system for the second pass.
            flow!(1)
            @test residual(ws.hydromech.L, ws.S, ws.R, 4) < 1.0e-11
            heat!(1)
            @test residual(ws.thermal.LT, ws.ST, ws.RT, 1) < 1.0e-11

            drop = SparseArrays.UMFPACK.JL_UMFPACK_DROPTOL
            ws.thermal_cache.control[drop] = 1.0e-2
            @test startswith(
                error_message(() -> heat!(2)), "Direct UMFPACK solver failed ("
            )
            @test issuccess(ws.thermal_cache)
            @test 1.0e-8 < residual(ws.thermal.LT, ws.ST, ws.RT, 1) <= 1.0
            ws.hydromech_cache.control[drop] = 1.0e-2
            @test startswith(
                error_message(() -> flow!(2)), "Direct UMFPACK solver failed ("
            )
            @test issuccess(ws.hydromech_cache)
            @test 1.0e-8 < residual(ws.hydromech.L, ws.S, ws.R, 4) <= 1.0
        end
    end
end
