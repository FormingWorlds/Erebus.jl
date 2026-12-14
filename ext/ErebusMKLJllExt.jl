module ErebusMKLJllExt

using Erebus
using Logging
using MKL_jll
using SparseArrays

const _MKL_DOMAIN_PARDISO = Int32(4)
const _INITIAL_REFINE_CAP = 2
const _REANALYSIS_RESIDUAL_TOL = 1.0e-10
const _MAX_ACCEPTABLE_RESIDUAL = 1.0e-8

"""
Persistent 64-bit Intel oneMKL PARDISO factorization state (`:pardiso_64`).

Holds the 64-entry C handle table `pt`, 64-bit control array `iparm`, cached 1-based CSC
sparsity pattern `(colptr_ref, rowval_ref)`, residual scratch buffers `(res_buf, scale_buf)`,
and an idempotent `released` flag so deterministic cleanup and GC finalization never
double-free native MKL workspace memory.
"""
mutable struct MKLPardiso64Cache
    pt::Vector{Int64}
    iparm::Vector{Int64}
    mtype::Int64
    n::Int64
    colptr_ref::Vector{Int64}
    rowval_ref::Vector{Int64}
    perm_dummy::Vector{Int64}
    res_buf::Vector{Float64}
    scale_buf::Vector{Float64}
    nthreads::Int
    max_refine::Int
    two_level_fact::Int
    released::Bool
end

Erebus._mkl_pardiso_is_functional(::Val{:mkl})::Bool = MKL_jll.is_available()

"""
Configure 64-bit `iparm` for real unsymmetric (`mtype = 11`) 1-based CSC direct solves.

# Arguments
- `iparm`: 64-element 64-bit integer PARDISO parameter vector modified in place.
- `max_refine`: Maximum iterative refinement steps (`iparm[8]`, dimensionless).
- `two_level_fact`: Two-level parallel factorization flag (`iparm[24]`, `0` or `1`).

# Returns
- `Nothing`: Populates `iparm` in place.
"""
function _configure_iparm64!(
    iparm::Vector{Int64}, max_refine::Int, two_level_fact::Int
)::Nothing
    fill!(iparm, Int64(0))
    iparm[1] = 1
    iparm[2] = 2
    iparm[8] = Int64(max_refine)
    iparm[10] = 13
    iparm[11] = 1
    iparm[12] = 2
    iparm[13] = 1
    iparm[18] = -1
    iparm[21] = 1
    iparm[24] = Int64(two_level_fact)
    iparm[35] = 0
    return nothing
end

"""
Set the OpenMP thread count for the MKL PARDISO execution domain (`MKL_DOMAIN_PARDISO = 4`).

# Arguments
- `nt`: Requested OpenMP thread count (clamped to `>= 1`).

# Returns
- `Nothing`
"""
function _set_pardiso_threads!(nt::Int)::Nothing
    nt_c = Ref{Int32}(Int32(max(nt, 1)))
    dom_c = Ref{Int32}(_MKL_DOMAIN_PARDISO)
    ccall(
        (:mkl_domain_set_num_threads, MKL_jll.libmkl_rt),
        Cvoid,
        (Ptr{Int32}, Ptr{Int32}),
        nt_c,
        dom_c,
    )
    return nothing
end

"""
Query the active OpenMP thread cap for the MKL PARDISO execution domain (`MKL_DOMAIN_PARDISO = 4`).

# Returns
- `Int`: Maximum thread count configured for the PARDISO domain.
"""
function _get_pardiso_threads()::Int
    dom_c = Ref{Int32}(_MKL_DOMAIN_PARDISO)
    return Int(
        ccall((:mkl_domain_get_max_threads, MKL_jll.libmkl_rt), Int32, (Ptr{Int32},), dom_c)
    )
end

"""
Single 16-argument C binding wrapper around `:pardiso_64` in `MKL_jll.libmkl_rt`.

# Arguments
- `c`: Active `MKLPardiso64Cache` holding `pt` and `iparm`.
- `phase`: PARDISO execution phase (`11`, `22`, `33`, or `-1`).
- `a`: Non-zero matrix entries vector (`Float64`).
- `ia`: 1-based CSC column pointers (`Int64`).
- `ja`: 1-based CSC row indices (`Int64`).
- `b`: Right-hand-side vector (`Float64`).
- `x`: Solution vector (`Float64`).

# Returns
- `Int64`: PARDISO error status code (`0` on success).
"""
function _raw_pardiso_64!(
    c::MKLPardiso64Cache,
    phase::Int64,
    a::Vector{Float64},
    ia::Vector{Int64},
    ja::Vector{Int64},
    b::Vector{Float64},
    x::Vector{Float64},
)::Int64
    maxfct = Ref{Int64}(1)
    mnum = Ref{Int64}(1)
    mtype_ref = Ref{Int64}(c.mtype)
    phase_ref = Ref{Int64}(phase)
    n_ref = Ref{Int64}(c.n)
    nrhs = Ref{Int64}(1)
    msglvl = Ref{Int64}(0)
    err = Ref{Int64}(0)
    ccall(
        (:pardiso_64, MKL_jll.libmkl_rt),
        Cvoid,
        (
            Ptr{Int64},
            Ptr{Int64},
            Ptr{Int64},
            Ptr{Int64},
            Ptr{Int64},
            Ptr{Int64},
            Ptr{Float64},
            Ptr{Int64},
            Ptr{Int64},
            Ptr{Int64},
            Ptr{Int64},
            Ptr{Int64},
            Ptr{Int64},
            Ptr{Float64},
            Ptr{Float64},
            Ptr{Int64},
        ),
        c.pt,
        maxfct,
        mnum,
        mtype_ref,
        phase_ref,
        n_ref,
        a,
        ia,
        ja,
        c.perm_dummy,
        nrhs,
        c.iparm,
        msglvl,
        b,
        x,
        err,
    )
    return err[]
end

"""
Invoke 64-bit `:pardiso_64` on 1-based `SparseMatrixCSC{Float64,Int64}` arrays.

# Arguments
- `c`: Active `MKLPardiso64Cache` holding `pt` and `iparm`.
- `phase`: PARDISO execution phase (`11`, `22`, or `33`).
- `L`: Square 1-based sparse coefficient matrix.
- `R`: Right-hand-side vector of length `c.n`.
- `S`: Solution vector of length `c.n` modified in place during `phase = 33`.

# Returns
- `Int64`: PARDISO error status code (`0` on success).
"""
function _call_pardiso_64!(
    c::MKLPardiso64Cache,
    phase::Int64,
    L::SparseMatrixCSC{Float64,Int64},
    R::Vector{Float64},
    S::Vector{Float64},
)::Int64
    return _raw_pardiso_64!(c, phase, L.nzval, L.colptr, L.rowval, R, S)
end

"""
Release native MKL PARDISO internal buffers (`phase = -1`) idempotently.

# Arguments
- `c`: `MKLPardiso64Cache` whose C-heap memory should be released.

# Returns
- `Nothing`: Zeros `c.pt` and sets `c.released = true`.
"""
function Erebus._release_direct_solver_cache!(c::MKLPardiso64Cache)::Nothing
    if c.released || all(iszero, c.pt)
        c.released = true
        return nothing
    end
    _raw_pardiso_64!(
        c, Int64(-1), c.res_buf, c.colptr_ref, c.rowval_ref, c.res_buf, c.res_buf
    )
    fill!(c.pt, Int64(0))
    c.released = true
    return nothing
end

"""
Check whether `c` holds a live handle matching the 1-based CSC sparsity pattern of `L`.

# Arguments
- `c`: Candidate `MKLPardiso64Cache`.
- `L`: Current sparse coefficient matrix.

# Returns
- `Bool`: `true` when `c` is unreleased, has non-null `pt`, and matches `(colptr, rowval)`.
"""
function _same_pardiso_pattern(
    c::MKLPardiso64Cache, L::SparseMatrixCSC{Float64,Int64}
)::Bool
    (!c.released && !all(iszero, c.pt)) || return false
    (c.n == size(L, 1) && c.n == size(L, 2)) || return false
    return c.colptr_ref == L.colptr && c.rowval_ref == L.rowval
end

"""
Allocate a fresh `MKLPardiso64Cache` for `L` and register its GC finalizer.

# Arguments
- `L`: Square 1-based sparse coefficient matrix.
- `nthreads`: OpenMP thread count for the PARDISO domain.
- `max_refine`: Maximum iterative refinement steps (`iparm[8]`).
- `two_level_fact`: Two-level parallel factorization flag (`iparm[24]`, `0` or `1`).

# Returns
- `MKLPardiso64Cache`: Unfactored cache with GC finalizer attached.
"""
function _allocate_pardiso64_cache(
    L::SparseMatrixCSC{Float64,Int64}, nthreads::Int, max_refine::Int, two_level_fact::Int
)::MKLPardiso64Cache
    n = Int64(size(L, 1))
    iparm = zeros(Int64, 64)
    _configure_iparm64!(iparm, max_refine, two_level_fact)
    c = MKLPardiso64Cache(
        zeros(Int64, 64),
        iparm,
        Int64(11),
        n,
        copy(L.colptr),
        copy(L.rowval),
        Int64[0],
        Vector{Float64}(undef, Int(n)),
        Vector{Float64}(undef, Int(n)),
        nthreads,
        max_refine,
        two_level_fact,
        false,
    )
    finalizer(Erebus._release_direct_solver_cache!, c)
    return c
end

"""
Run PARDISO back-substitution (`phase = 33`) with `refine_steps` iterative refinement passes
and return `(err33, finite_sol, rel_res)`.

# Arguments
- `c`: Live `MKLPardiso64Cache` holding numeric LU factors from `phase = 22`.
- `L`: Square 1-based sparse coefficient matrix.
- `R`: Right-hand-side vector.
- `S`: Solution vector modified in place.
- `dof_stride`: Interleaved degrees of freedom per grid node (`1`, `4`, or `6`).
- `refine_steps`: Iterative refinement cap written to `c.iparm[8]`.

# Returns
- `Tuple{Int64,Bool,Float64}`: `(err33, finite_sol, rel_res)`.
"""
function _solve_phase33_and_residual!(
    c::MKLPardiso64Cache,
    L::SparseMatrixCSC{Float64,Int64},
    R::Vector{Float64},
    S::Vector{Float64},
    dof_stride::Int,
    refine_steps::Int,
)::Tuple{Int64,Bool,Float64}
    c.iparm[8] = Int64(refine_steps)
    err33 = _call_pardiso_64!(c, Int64(33), L, R, S)
    finite_sol = err33 == 0 && all(isfinite, S)
    rel_res = if finite_sol
        Erebus._relative_lse_residual(
            L, S, R; work=c.res_buf, scale_work=c.scale_buf, dof_stride=dof_stride
        )
    else
        Inf
    end
    return err33, finite_sol, rel_res
end

"""
Solve `L * S = R` via 64-bit Intel oneMKL `:pardiso_64`, reusing symbolic analysis (`phase = 11`)
when the CSC sparsity pattern matches and refreshing symbolic scaling/matching automatically if
the row-scaled backward residual exceeds `reanalysis_tol`.

# Arguments
- `::Val{:mkl}`: Extension dispatch tag.
- `S`: Preallocated solution vector modified in place.
- `L`: Square 1-based sparse coefficient matrix.
- `R`: Right-hand-side vector.
- `cache`: Existing `MKLPardiso64Cache` or `nothing`.
- `nthreads`: OpenMP thread count for the PARDISO domain.
- `max_refine`: Maximum iterative refinement steps (`iparm[8]`).
- `two_level_fact`: Two-level parallel factorization flag (`0` or `1`).
- `reanalysis_tol`: Row-scaled backward residual threshold triggering symbolic re-analysis.
- `dof_stride`: Interleaved degrees of freedom per grid node (`1`, `4`, or `6`).

# Returns
- `MKLPardiso64Cache`: Live symbolic factorization cache for subsequent solves.

# Throws
- `DimensionMismatch`: If `L` is not square or `S`/`R` lengths do not match `size(L)`.
- `ErrorException`: If `L` or `R` contains non-finite entries or `:pardiso_64` fails.
"""
function Erebus._mkl_pardiso_solve!(
    ::Val{:mkl},
    S::Vector{Float64},
    L::SparseMatrixCSC{Float64,Int64},
    R::Vector{Float64},
    @nospecialize(cache),
    nthreads::Int,
    max_refine::Int,
    two_level_fact::Int;
    reanalysis_tol::Float64=_REANALYSIS_RESIDUAL_TOL,
    dof_stride::Int=1,
)::MKLPardiso64Cache
    size(L, 1) == size(L, 2) ||
        throw(DimensionMismatch("Matrix L must be square, got $(size(L))"))
    (length(R) == size(L, 1) && length(S) == size(L, 2)) || throw(
        DimensionMismatch(
            "Vector lengths (length(S)=$(length(S)), length(R)=$(length(R))) must match L of size $(size(L))",
        ),
    )
    all(isfinite, R) || error("Direct MKL PARDISO solver received non-finite RHS")
    all(isfinite, L.nzval) ||
        error("Direct MKL PARDISO solver received non-finite matrix entries")

    _set_pardiso_threads!(nthreads)

    reuse =
        cache isa MKLPardiso64Cache &&
        _same_pardiso_pattern(cache, L) &&
        cache.two_level_fact == two_level_fact
    if !reuse && cache isa MKLPardiso64Cache
        Erebus._release_direct_solver_cache!(cache)
    end

    init_refine = min(max_refine, _INITIAL_REFINE_CAP)
    c = if reuse
        c_existing = cache::MKLPardiso64Cache
        c_existing.nthreads = nthreads
        c_existing.max_refine = max_refine
        c_existing.iparm[8] = Int64(init_refine)
        c_existing
    else
        c_fresh = _allocate_pardiso64_cache(L, nthreads, max_refine, two_level_fact)
        err11 = _call_pardiso_64!(c_fresh, Int64(11), L, R, S)
        if err11 != 0
            Erebus._release_direct_solver_cache!(c_fresh)
            error(
                "MKL pardiso_64 symbolic factorization (phase 11) failed with error $err11",
            )
        end
        c_fresh
    end

    err22 = _call_pardiso_64!(c, Int64(22), L, R, S)
    err33, finite_sol, rel_res = if err22 == 0
        _solve_phase33_and_residual!(c, L, R, S, dof_stride, init_refine)
    else
        (err22, false, Inf)
    end

    # Escalate iterative refinement on the existing LU factors before any symbolic refresh.
    if err22 == 0 &&
        err33 == 0 &&
        max_refine > init_refine &&
        (!finite_sol || rel_res > reanalysis_tol)
        err33, finite_sol, rel_res = _solve_phase33_and_residual!(
            c, L, R, S, dof_stride, max_refine
        )
    end

    if reuse && (err22 != 0 || err33 != 0 || !finite_sol || rel_res > reanalysis_tol)
        @info "Refreshing MKL PARDISO symbolic analysis after numeric drift" err22 err33 rel_res
        Erebus._release_direct_solver_cache!(c)
        fill!(c.pt, Int64(0))
        _configure_iparm64!(c.iparm, max_refine, two_level_fact)
        c.released = false
        err11 = _call_pardiso_64!(c, Int64(11), L, R, S)
        if err11 != 0
            Erebus._release_direct_solver_cache!(c)
            error("MKL pardiso_64 symbolic re-analysis (phase 11) failed with error $err11")
        end
        err22 = _call_pardiso_64!(c, Int64(22), L, R, S)
        err33, finite_sol, rel_res = if err22 == 0
            _solve_phase33_and_residual!(c, L, R, S, dof_stride, max_refine)
        else
            (err22, false, Inf)
        end
    end

    if err22 != 0 || err33 != 0 || !finite_sol || rel_res > _MAX_ACCEPTABLE_RESIDUAL
        Erebus._release_direct_solver_cache!(c)
        error(
            "Direct MKL PARDISO solver failed (phase22=$err22, phase33=$err33, finite=$finite_sol, rel_res=$rel_res)",
        )
    end
    return c
end

end # module ErebusMKLJllExt
