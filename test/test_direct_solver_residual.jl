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

"""
Solve `L * S = R` with UMFPACK through the direct solver of the time step.

# Arguments
- `S`: solution vector, overwritten.
- `L`: sparse matrix.
- `R`: right side.
- `cache`: UMFPACK factor to reuse, or `nothing`.
- `tag`: `:thermal` for heat or `:hydromech` for flow.
- `elim`: `true` for flow with 4 fields per node, `false` for 6.

# Returns
- The UMFPACK factor of `L`.

# Throws
- `ErrorException` if the solution or its residual fails the check of the solver.
"""
function solve_with!(S, L, R, cache, tag; elim=false)
    solver = SolverConfig(; direct_solver=:umfpack, darcy_elimination=elim)
    return Erebus._solve_direct_lse!(S, L, R, cache, solver, tag)
end

@testset "Residual limit of the direct solvers" begin
    systems = ((:thermal, false, 1), (:hydromech, true, 4), (:hydromech, false, 6))

    @testset "Invalid UMFPACK inputs leave the factors intact" for (stride, shared) in (
        (0, false), (4, false), (1, true)
    )
        L = spdiagm(0 => [2.0, 3.0])
        R = [4.0, 9.0]
        S = fill(-1.0, 2)
        work = Float64[]
        stats = Erebus.UmfpackWorkspace(; work, scale=shared ? work : Float64[])
        factor = lu(spdiagm(0 => copy(R)))
        @test_throws ArgumentError Erebus._solve_direct_umfpack!(
            S, L, R, factor; dof_stride=stride, stats
        )
        @test isequal(S, fill(-1.0, 2))
        @test isapprox(factor \ R, ones(2); rtol=1.0e-14)
        @test iszero(stats.solves) && isempty(stats.work) && isempty(stats.scale)
        @test (@inferred Erebus._solve_direct_umfpack!(S, L, R, nothing)) isa
            SparseArrays.UMFPACK.UmfpackLU
        @test isapprox(S, [2.0, 3.0]; rtol=1.0e-14)
    end

    @testset "UMFPACK scratch vectors must leave the solution and right side intact" begin
        L = spdiagm(0 => [2.0, 3.0])
        for buffer in (:work, :scale), target in (:solution, :rhs)
            S = fill(-1.0, 2)
            R = [4.0, 9.0]
            stats = Erebus.UmfpackWorkspace()
            setfield!(stats, buffer, target === :solution ? S : R)
            factor = lu(spdiagm(0 => copy(R)))
            @test_throws ArgumentError Erebus._solve_direct_umfpack!(S, L, R, factor; stats)
            @test isequal(S, fill(-1.0, 2)) && isequal(R, [4.0, 9.0])
            @test iszero(stats.solves)
            @test isapprox(factor \ [4.0, 9.0], ones(2); rtol=1.0e-14)
        end
    end

    @testset "The run retains both residual maxima across solves" begin
        stats = Erebus.UmfpackWorkspace()
        R = ones(24)
        S = zeros(24)
        # One correction leaves the product of the two weak links in the residual.
        for c in (1.0e-4, 1.0e-5)
            L = spdiagm(0 => ones(24))
            L[1, 2] = L[2, 3] = c
            factor = lossy_umfpack_factor(L, 0.1)
            Erebus._solve_direct_umfpack!(S, L, R, factor; stats)
            @test isapprox(S[1], 1 - c; atol=1.0e-14)
            @test isapprox(stats.max_before, 1.0e-4 / 2.0001; rtol=1.0e-10)
            @test isapprox(stats.max_after, 1.0e-8 / 2.0001; rtol=1.0e-7)
        end
        @test stats.solves == stats.corrected == 2
        @test iszero(stats.refused)

        R[1] = NaN
        L = spdiagm(0 => ones(24))
        for _ in 1:2
            @test_throws "Direct UMFPACK solver produced non-finite solution" Erebus._solve_direct_umfpack!(
                S, L, R, nothing; stats
            )
        end
        @test stats.solves == 4 && stats.corrected == stats.refused == 2
        @test isinf(stats.max_before) && isinf(stats.max_after)
    end

    @testset "Heat has a single field" begin
        L = spdiagm(0 => ones(24))
        L[1, 13] = 2.0e-4
        R = ones(24)
        R[2] = 1.0e6
        S = zeros(24)
        factor = lossy_umfpack_factor(L, 1.0e-3)
        @test solve_with!(S, L, R, factor, :thermal) === factor
        @test isapprox(S[1], 1.0; atol=1.0e-14)
        @test isapprox(Erebus._relative_lse_residual(L, S, R), 2.0e-10; rtol=3.0e-4)
    end

    @testset "The residual limit includes equality for $tag with $stride fields" for (
            tag, elim, stride
        ) in systems

        limit = 1.0e-8
        for scale in (2.0^-30, 1.0, 2.0^30),
            c in (prevfloat(limit), limit, nextfloat(limit))
            # The first row has zero right side. At x[1] = 0 its residual is exactly
            # c because the 2 coefficients add to the field scale.
            L = spdiagm(0 => fill(scale, 24))
            L[1, 1] = scale * (1.0 - c)
            L[1, 1 + stride] = scale * c
            R = fill(scale, 24)
            R[1] = 0.0
            stride > 1 && (R[stride == 4 ? 7 : 5] = scale * 1.0e6)
            factor = lossy_umfpack_factor(L, 0.1)
            raw = factor \ R
            e = Erebus._relative_lse_residual(L, raw, R; dof_stride=stride)
            @test reinterpret(UInt64, e) == reinterpret(UInt64, c)
            S = zeros(24)
            @test solve_with!(S, L, R, factor, tag; elim=elim) === factor
            if c <= limit
                @test reinterpret(UInt64, S) == reinterpret(UInt64, raw)
            else
                @test isapprox(S[1], -c / (1.0 - c); rtol=2.0e-14)
            end
            @test Erebus._relative_lse_residual(L, S, R; dof_stride=stride) <= limit
        end
    end

    @testset "$edges weak links of strength $c in $stride fields" for (tag, elim, stride) in
                                                                      systems,
        (edges, c) in ((1, 2.0e-4), (2, 2.0e-4), (3, 0.02), (3, 3.2e-3))
        # The factor drops all links. Each correction transmits the missing
        # contribution through one more link of the triangular system.
        L = spdiagm(0 => ones(24))
        for k in 1:edges
            L[1 + stride * (k - 1), 1 + stride * k] = c
        end
        # Keep a stored zero to test the copy that omits zero entries.
        L[24, 1] = 1.0
        L[24, 1] = 0.0
        @test nnz(L) == 25 + edges
        R = ones(24)
        stride > 1 && (R[stride == 4 ? 7 : 5] = 1.0e6)
        saved = deepcopy(L)
        rhs = copy(R)
        S = zeros(24)
        reference = Matrix(L) \ R
        direct = solve_with!(S, L, R, nothing, tag; elim=elim)
        @test issuccess(direct)
        @test all(isapprox.(S, reference; rtol=1.0e-14))
        factor = lossy_umfpack_factor(L, 0.1)
        raw = factor \ R
        @test isapprox(raw[1], 1.0; atol=1.0e-14)
        @test 1.0e-8 < Erebus._relative_lse_residual(L, raw, R; dof_stride=stride) < c
        fill!(S, 0.0)
        if edges < 3
            @test solve_with!(S, L, R, factor, tag; elim=elim) === factor
            @test all(isapprox.(S, reference; rtol=1.0e-14))
            @test Erebus._relative_lse_residual(L, S, R; dof_stride=stride) <= 1.0e-8
        else
            msg = error_message() do
                solve_with!(S, L, R, factor, tag; elim=elim)
            end
            @test startswith(msg, "Direct UMFPACK solver failed (")
            @test occursin("rel_res=", msg)
            @test Erebus._is_recoverable_hf_newton_error(ErrorException(msg))
            final = Erebus._relative_lse_residual(L, S, R; dof_stride=stride)
            # 2 corrections leave c^3 / (2 + c). c = 3.2e-3 puts this just above 1.0e-8.
            @test 1.0e-8 < final < (c < 0.01 ? 1.0e-6 : c)
            @test isapprox(S[1], 1.0 - c + c^2; atol=1.0e-14)
        end
        @test issuccess(factor)
        @test L.colptr == saved.colptr && L.rowval == saved.rowval
        @test reinterpret(UInt64, L.nzval) == reinterpret(UInt64, saved.nzval)
        @test reinterpret(UInt64, R) == reinterpret(UInt64, rhs)
    end

    @testset "The first acceptable correction stops refinement" begin
        # The large peak in field 3 reduces the scaled residual of row 2.
        # A second correction moves the error to row 1, which has no field 3 term.
        L = spdiagm(0 => ones(24))
        for i in 1:3
            L[i, i + 1] = 0.02
        end
        R = ones(24)
        R[3] = 0.0
        R[7] = 1.0e8
        factor = lossy_umfpack_factor(L, 0.1)
        raw = factor \ R
        once = raw + factor \ (R - L * raw)
        twice = once + factor \ (R - L * once)
        residual(x) = Erebus._relative_lse_residual(L, x, R; dof_stride=4)
        @test 1.0e-8 < residual(raw) < 0.02
        @test residual(once) <= 1.0e-8
        @test 1.0e-8 < residual(twice) < residual(raw)
        @test isapprox(twice[2] - once[2], 0.0004; atol=1.0e-15)
        S = zeros(24)
        @test solve_with!(S, L, R, factor, :hydromech; elim=true) === factor
        @test all(isapprox.(S, once; rtol=1.0e-14, atol=1.0e-15))
        @test !isapprox(S[2], twice[2]; rtol=1.0e-7)
    end

    @testset "A finite heat solution can overflow the residual scale" begin
        L = spdiagm(0 => [1.0e200, 1.0])
        R = [1.0e200, 1.0e200]
        S = zeros(2)
        raw = L \ R
        @test all(isfinite, raw)
        @test isinf(Erebus._relative_lse_residual(L, raw, R))
        msg = error_message(() -> solve_with!(S, L, R, nothing, :thermal))
        @test startswith(msg, "Direct UMFPACK solver failed (")
        @test !Erebus._is_recoverable_hf_newton_error(ErrorException("other error"))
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
            @test_logs (:info, r"UMFPACK.*corrected=0.*refused=2.*max_before=.*max_after=") Erebus._finalize_simulation_loop!(
                ws, nothing
            )

            fresh = Erebus.setup_simulation_workspaces(cfg, coords, length(state.markers))
            @test iszero(fresh.umfpack.solves)
            @test iszero(fresh.umfpack.refused)
            @test iszero(fresh.umfpack.corrected)
            @test iszero(fresh.umfpack.max_before) && iszero(fresh.umfpack.max_after)

            # The first field needs 2 corrections. A single solve contributes
            # only once to the count, independent of the number of corrections.
            matrix = spdiagm(0 => ones(24))
            matrix[1, 2] = matrix[2, 3] = 2.0e-4
            rhs = ones(24)
            factor = lossy_umfpack_factor(matrix, 0.1)
            raw = factor \ rhs
            before = Erebus._relative_lse_residual(matrix, raw, rhs)
            solution = zeros(24)
            @test Erebus._solve_direct_lse!(
                solution, matrix, rhs, factor, cfg.solver, :thermal, fresh.umfpack
            ) === factor
            after = Erebus._relative_lse_residual(matrix, solution, rhs)
            @test after <= 1.0e-8 < before
            @test isapprox(fresh.umfpack.max_before, before; rtol=1.0e-14)
            @test isapprox(fresh.umfpack.max_after, after; rtol=1.0e-14)
            @test fresh.umfpack.solves == fresh.umfpack.corrected == 1
            @test iszero(fresh.umfpack.refused)
            summary = "UMFPACK solves=1 corrected=1 refused=0 max_before=$before max_after=$after"
            @test_logs (:info, summary) Erebus._finalize_simulation_loop!(fresh, nothing)
        end
    end
end
