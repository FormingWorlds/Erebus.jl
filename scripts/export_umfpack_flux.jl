# Export the assembled systems and flux solutions for the 33-node momentum cases.
using Erebus, LinearAlgebra, SparseArrays
include(joinpath(@__DIR__, "..", "benchmarks", "validation_spherical_momentum.jl"))
const SMV = SphericalMomentumValidation
length(ARGS) == 1 ||
    error("Usage: julia --project=. scripts/export_umfpack_flux.jl <directory>")
outdir = only(ARGS)
isdir(outdir) && isempty(readdir(outdir)) || error("Choose an empty output directory")
BLAS.set_num_threads(1)
for case in (:A, :B)
    cfg = SMV.make_config(33; spherical_flow=true, darcy_elimination=false, case)
    mktempdir() do out
        state, coords, ws, io, _ = SMV._init_case(cfg, out, case)
        isnothing(io) || close(io)
        Erebus.solve_stokes_darcy!(
            state, coords, cfg, ws; titer=1, dt_step_initial=state.dt
        )
        @assert ws.umfpack.solves == 1 && iszero(ws.umfpack.refused)
        L = dropzeros!(copy(ws.hydromech.L.cscmatrix))
        # The counter records corrected solves. Replay the first update with the
        # same factors to check that it gives the solution in the figure.
        raw = ws.hydromech_cache \ ws.R
        residual = similar(raw)
        before = Erebus._relative_lse_residual(L, raw, ws.R; work=residual, dof_stride=6)
        @assert ws.umfpack.corrected == 1 && before > 1.0e-8
        @assert isequal(before, ws.umfpack.max_before)
        @assert isequal(raw + (ws.hydromech_cache \ residual), ws.S)
        @assert length(raw) == 6 * 34^2
        println(case, " before=", ws.umfpack.max_before, " after=", ws.umfpack.max_after)
        open(joinpath(outdir, "$case.txt"), "w") do stream
            for v in (L.colptr, L.rowval, L.nzval, ws.R, raw, ws.S)
                println(stream, join(v, ' '))
            end
        end
    end
end
