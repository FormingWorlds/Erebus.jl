# Pre-allocated memory workspaces for segregation drift-flux solvers

"""
Reusable pre-allocated memory buffers for metal segregation calculations.

$(FIELDS)
"""
mutable struct MetalSegregationWorkspace
    Ny::Int
    Nx::Int
    M_fe_cell::Matrix{Float64}
    M_rock_markers::Matrix{Int}
    W_cell::Matrix{Float64}
    v_seg_cell::Matrix{Float64}
    phi_m_cell::Matrix{Float64}
    F_m_cell::Matrix{Float64}
    v_perc_cell::Matrix{Float64}
    g_acc_cell::Matrix{Float64}
    cap_cell::Matrix{Float64}
    phi_trap_cell::Matrix{Float64}
    T_cell::Matrix{Float64}
    drho_cell::Matrix{Float64}
    M_fe_H_cell::Matrix{Float64}
    M_fe_C_cell::Matrix{Float64}
    M_fe_N_cell::Matrix{Float64}
    M_fe_S_cell::Matrix{Float64}
    m_fe::Matrix{Float64}
    m_fe_H::Matrix{Float64}
    m_fe_C::Matrix{Float64}
    m_fe_N::Matrix{Float64}
    m_fe_S::Matrix{Float64}
    flux_H_x::Matrix{Float64}
    flux_H_y::Matrix{Float64}
    flux_C_x::Matrix{Float64}
    flux_C_y::Matrix{Float64}
    flux_N_x::Matrix{Float64}
    flux_N_y::Matrix{Float64}
    flux_S_x::Matrix{Float64}
    flux_S_y::Matrix{Float64}
    M_sil_H2O_cell::Matrix{Float64}
    M_sil_C_cell::Matrix{Float64}
    M_sil_N_cell::Matrix{Float64}
    M_sil_S_cell::Matrix{Float64}
    M_sil_gr_cell::Matrix{Float64}
    M_sil_nCgr_cell::Matrix{Float64}
    m_sil_H2O::Matrix{Float64}
    m_sil_C::Matrix{Float64}
    m_sil_N::Matrix{Float64}
    m_sil_S::Matrix{Float64}
    m_sil_gr::Matrix{Float64}
    m_sil_nCgr::Matrix{Float64}
    flux_sil_x::Matrix{Float64}
    flux_sil_y::Matrix{Float64}
    req_flux_x::Matrix{Float64}
    req_flux_y::Matrix{Float64}
    flux_x::Matrix{Float64}
    flux_y::Matrix{Float64}
    outflow_tot::Matrix{Float64}
    inflow_tot::Matrix{Float64}
    alpha_out::Matrix{Float64}
    alpha_in::Matrix{Float64}
    m_solid_cell::Matrix{Float64}
    v_stokes0_cell::Matrix{Float64}
    v_char_cell::Matrix{Float64}
    T_star_cell::Matrix{Float64}
    W_geo_cell::Matrix{Float64}
    W_full_cell::Matrix{Float64}
    M_sil_XW_cell::Matrix{Float64}
    m_sil_XW::Matrix{Float64}

    function MetalSegregationWorkspace(Ny::Integer, Nx::Integer; track_volatiles::Bool=true)
        Ny_val, Nx_val = Int(Ny), Int(Nx)
        zc() = zeros(Float64, Ny_val, Nx_val)
        zx() = zeros(Float64, Ny_val, Nx_val - 1)
        zy() = zeros(Float64, Ny_val - 1, Nx_val)
        zv() = track_volatiles ? zc() : zeros(Float64, 0, 0)
        zvx() = track_volatiles ? zx() : zeros(Float64, 0, 0)
        zvy() = track_volatiles ? zy() : zeros(Float64, 0, 0)
        return new(
            Ny_val,
            Nx_val,
            zc(),
            zeros(Int, Ny_val, Nx_val),
            zc(),
            zc(),
            zc(),
            zc(),
            zc(),
            zc(),
            zc(),
            zc(),
            zc(),
            zc(),
            zv(),
            zv(),
            zv(),
            zv(),
            zc(),
            zv(),
            zv(),
            zv(),
            zv(),
            zvx(),
            zvy(),
            zvx(),
            zvy(),
            zvx(),
            zvy(),
            zvx(),
            zvy(),
            zv(),
            zv(),
            zv(),
            zv(),
            zv(),
            zv(),
            zv(),
            zv(),
            zv(),
            zv(),
            zv(),
            zv(),
            zx(),
            zy(),
            zx(),
            zy(),
            zx(),
            zy(),
            zc(),
            zc(),
            ones(Float64, Ny_val, Nx_val),
            ones(Float64, Ny_val, Nx_val),
            zc(),
            zc(),
            zc(),
            zc(),
            zc(),
            zc(),
            zc(),
            zc(),
        )
    end
end

"""
Reusable pre-allocated memory buffers for silicate melt segregation calculations.

$(FIELDS)
"""
mutable struct MagmaSegregationWorkspace
    Ny::Int
    Nx::Int
    M_melt_cell::Matrix{Float64}
    M_rock_markers::Matrix{Int}
    W_cell::Matrix{Float64}
    v_seg_cell::Matrix{Float64}
    Fm_cell::Matrix{Float64}
    T_cell::Matrix{Float64}
    g_acc_cell::Matrix{Float64}
    cap_cell::Matrix{Float64}
    drho_cell::Matrix{Float64}
    m_melt::Matrix{Float64}
    req_flux_x::Matrix{Float64}
    req_flux_y::Matrix{Float64}
    flux_x::Matrix{Float64}
    flux_y::Matrix{Float64}
    outflow_tot::Matrix{Float64}
    inflow_tot::Matrix{Float64}
    alpha_out::Matrix{Float64}
    alpha_in::Matrix{Float64}
    P_comp::Matrix{Float64}
    div_v::Matrix{Float64}
    H_flux_x::Matrix{Float64}
    H_flux_y::Matrix{Float64}

    function MagmaSegregationWorkspace(Ny::Integer, Nx::Integer)
        Ny_val = Int(Ny)
        Nx_val = Int(Nx)
        return new(
            Ny_val,
            Nx_val,
            zeros(Float64, Ny_val, Nx_val),
            zeros(Int, Ny_val, Nx_val),
            zeros(Float64, Ny_val, Nx_val),
            zeros(Float64, Ny_val, Nx_val),
            zeros(Float64, Ny_val, Nx_val),
            zeros(Float64, Ny_val, Nx_val),
            zeros(Float64, Ny_val, Nx_val),
            zeros(Float64, Ny_val, Nx_val),
            zeros(Float64, Ny_val, Nx_val),
            zeros(Float64, Ny_val, Nx_val),
            zeros(Float64, Ny_val, Nx_val - 1),
            zeros(Float64, Ny_val - 1, Nx_val),
            zeros(Float64, Ny_val, Nx_val - 1),
            zeros(Float64, Ny_val - 1, Nx_val),
            zeros(Float64, Ny_val, Nx_val),
            zeros(Float64, Ny_val, Nx_val),
            ones(Float64, Ny_val, Nx_val),
            ones(Float64, Ny_val, Nx_val),
            zeros(Float64, Ny_val, Nx_val),
            zeros(Float64, Ny_val, Nx_val),
            zeros(Float64, Ny_val, Nx_val - 1),
            zeros(Float64, Ny_val - 1, Nx_val),
        )
    end
end

"""
Reusable pre-allocated memory workspace for hydromechanical linear system assembly and solution.

$(FIELDS)
"""
mutable struct HydromechanicalLSEWorkspace
    Ny1::Int
    Nx1::Int
    L::ExtendableSparseMatrix{Float64,Int64}
    is_initialized::Bool
    pattern_sig::UInt64
    dof_per_node::Int
    pr_presolve::Matrix{Float64}
    pf_presolve::Matrix{Float64}
    vents::SurfaceVents
    "Melted fraction of the pore water of each marker at the start of the step [-]"
    liquid_m::Vector{Float64}
    "Trial steam loss per current bulk volume [1/s] at P nodes, or `nothing` for no trial."
    steam_loss::Union{Nothing,Matrix{Float64}}
    rx_eff::Matrix{Float64}
    ry_eff::Matrix{Float64}
    rx_eff_prev::Matrix{Float64}
    ry_eff_prev::Matrix{Float64}
    rx_raw::Matrix{Float64}
    ry_raw::Matrix{Float64}
    pf_prev_iter::Matrix{Float64}
    dry_nodes::Matrix{Bool}
    hf_warm_ready::Bool
    hf_warm_timestep::Int

    function HydromechanicalLSEWorkspace(
        Ny1::Integer, Nx1::Integer; dof_per_node::Integer=6
    )
        Ny1_val = Int(Ny1)
        Nx1_val = Int(Nx1)
        dof_val = Int(dof_per_node)
        dim = Ny1_val * Nx1_val * dof_val
        L = ExtendableSparseMatrix(dim, dim)
        return new(
            Ny1_val,
            Nx1_val,
            L,
            false,
            UInt64(0),
            dof_val,
            zeros(Float64, Ny1_val, Nx1_val),
            zeros(Float64, Ny1_val, Nx1_val),
            SurfaceVents(Ny1_val, Nx1_val),
            Float64[],
            nothing,
            zeros(Float64, Ny1_val, Nx1_val),
            zeros(Float64, Ny1_val, Nx1_val),
            zeros(Float64, Ny1_val, Nx1_val),
            zeros(Float64, Ny1_val, Nx1_val),
            zeros(Float64, Ny1_val, Nx1_val),
            zeros(Float64, Ny1_val, Nx1_val),
            zeros(Float64, Ny1_val, Nx1_val),
            zeros(Bool, Ny1_val, Nx1_val),
            false,
            -1,
        )
    end
end
function HydromechanicalLSEWorkspace(coords::GridCoordinates; dof_per_node::Integer=6)
    return HydromechanicalLSEWorkspace(coords.Ny1, coords.Nx1; dof_per_node=dof_per_node)
end

"""
Reusable pre-allocated memory workspace for thermal linear system assembly and solution.

$(FIELDS)
"""
mutable struct ThermalLSEWorkspace
    Ny1::Int
    Nx1::Int
    LT::ExtendableSparseMatrix{Float64,Int64}
    is_initialized::Bool
    C_rxn::Matrix{Float64}
    C_rxn_sum::Matrix{Float64}
    C_ice::Matrix{Float64}
    Q_ice::Matrix{Float64}
    C_extra::Matrix{Float64}
    tk2_prev_iter::Matrix{Float64}
    phi_rock_p::Matrix{Float64}
    w_rock_sum::Matrix{Float64}
    ice_regime::Matrix{Int8}
    dt_prev_cut::Float64
    maxDT_prev_cut::Float64

    function ThermalLSEWorkspace(Ny1::Integer, Nx1::Integer)
        Ny1_val = Int(Ny1)
        Nx1_val = Int(Nx1)
        dim = Ny1_val * Nx1_val
        LT = ExtendableSparseMatrix(dim, dim)
        return new(
            Ny1_val,
            Nx1_val,
            LT,
            false,
            zeros(Float64, Ny1_val, Nx1_val),
            zeros(Float64, Ny1_val, Nx1_val),
            zeros(Float64, Ny1_val, Nx1_val),
            zeros(Float64, Ny1_val, Nx1_val),
            zeros(Float64, Ny1_val, Nx1_val),
            zeros(Float64, Ny1_val, Nx1_val),
            zeros(Float64, Ny1_val, Nx1_val),
            zeros(Float64, Ny1_val, Nx1_val),
            zeros(Int8, Ny1_val, Nx1_val),
            NaN,
            NaN,
        )
    end
end
ThermalLSEWorkspace(coords::GridCoordinates) = ThermalLSEWorkspace(coords.Ny1, coords.Nx1)

"""
Reference state and counters for quiescent subsolidus Stokes-Darcy solve skipping.

$(FIELDS)
"""
mutable struct StokesSkipWorkspace
    has_ref::Bool
    ref_timestep::Int
    blocked_timestep::Int
    consecutive_skips::Int
    cooldown_steps::Int
    had_plastic_or_fracture::Bool
    thermal_nonlinear_prev::Bool
    rplanet_ref::Float64
    P_amb_ref::Float64
    cum_disp_cells::Float64
    tk_ref::Matrix{Float64}
    phi_ref::Matrix{Float64}
    eta_ref::Matrix{Float64}
    etaphi_ref::Matrix{Float64}
    vx_ref::Matrix{Float64}
    vy_ref::Matrix{Float64}
end

"""
    StokesSkipWorkspace(Ny1, Nx1)

Allocate a clean `StokesSkipWorkspace` for staggered grid dimensions `(Ny1, Nx1)`.

# Arguments
- `Ny1`, `Nx1`: Staggered pressure-node grid counts (`Integer`).

# Returns
- `StokesSkipWorkspace`: Zero-initialized reference workspace (`eta_ref` sized `(Ny1 - 1, Nx1 - 1)`).
"""
function StokesSkipWorkspace(Ny1::Integer, Nx1::Integer)
    ny = Int(Ny1)
    nx = Int(Nx1)
    ny_b = max(ny - 1, 1)
    nx_b = max(nx - 1, 1)
    return StokesSkipWorkspace(
        false,
        0,
        0,
        0,
        0,
        false,
        false,
        0.0,
        0.0,
        0.0,
        zeros(Float64, ny, nx),
        zeros(Float64, ny, nx),
        zeros(Float64, ny_b, nx_b),
        zeros(Float64, ny, nx),
        zeros(Float64, ny, nx),
        zeros(Float64, ny, nx),
    )
end
StokesSkipWorkspace(coords::GridCoordinates) = StokesSkipWorkspace(coords.Ny1, coords.Nx1)

"""
Outcome of 1 joint solve of flow, yield viscosity and fracture resistance.

$(FIELDS)
"""
Base.@kwdef struct JointSolveRecord
    "time step index"
    timestep::Int
    "outer thermochemical iteration"
    titer::Int
    "time step of the solve [s]"
    dt::Float64
    "ordinary passes before the solve"
    passes::Int
    "`:accepted`, `:smaller_dt` or `:failed`"
    status::Symbol
    "stored pass that the Newton started from: `:best`, `:last`, `:oldest` or, for pass
    number n of the history, `:spread_n`"
    start::Symbol = :none
    "whether the Newton took full steps"
    full_steps::Bool = false
    "number of tries of the Newton"
    starts::Int
    "Newton iterations of all tries"
    iterations::Int
    "yield residual of the confirming pass [Pa]"
    yield_residual::Float64 = NaN
    "largest change of a log resistance in the confirming pass"
    dlnR::Float64 = NaN
    "largest change of a log viscosity in the confirming pass"
    dlnETA::Float64 = NaN
    "largest real part of the pass eigenvalues, above 1 for an unstable solution"
    growth::Float64 = NaN
    "sign of `det(I - J)` of the pass"
    index::Int = 0
    "yielding nodes"
    n_yield::Int = 0
    "open faces"
    n_open::Int = 0
    "open faces with an overpressure at most 1 % above their strength"
    n_partly_open::Int = 0
    "open faces with an own feedback above 1"
    n_tipping::Int = 0
    "wall time [s]"
    wall::Float64
end

"""
Passes of the coupled loop, which are the starts of the joint solve, and the records of the
joint solves since the last telemetry row.

$(FIELDS)
"""
mutable struct JointSolveWorkspace
    "log states of the last passes, reused in turn"
    passes::Vector{Vector{Float64}}
    "number of passes stored since the last reset"
    count::Int
    "log state of the pass with the smallest residual"
    best::Vector{Float64}
    "residual of `best` relative to the convergence limits"
    best_merit::Float64
    "numbers and log states of passes spread evenly over all passes since the last reset"
    spread::Vector{Pair{Int,Vector{Float64}}}
    "distance between the numbers of the passes in `spread`"
    spread_stride::Int
    "time step of the stored passes [s]"
    dt::Float64
    "joint solves since the last telemetry row"
    records::Vector{JointSolveRecord}
end
function JointSolveWorkspace()
    return JointSolveWorkspace(
        Vector{Float64}[],
        0,
        Float64[],
        Inf,
        Pair{Int,Vector{Float64}}[],
        1,
        NaN,
        JointSolveRecord[],
    )
end

"""
Rock of the markers before metal and silicate trade places, for the next outer iteration.

$(FIELDS)
"""
mutable struct RockBeforeExchange
    "amount of silicate [mol] or [mol/m]"
    n_rock_m::Vector{Float64}
    "volume of the metal [m^3] or [m^2]"
    v_metal_m::Vector{Float64}
    "hydrated fraction of the silicate after the reaction [-]"
    XWsolidm::Vector{Float64}
    "hydrated fraction of the silicate at the start of the step [-]"
    XWsolidm0::Vector{Float64}
    "porosity at the start of the step [-]"
    phim::Vector{Float64}
    "water sums of the rock ([`zero_water_budget`](@ref))"
    water_budget::NamedTuple
    "whether the arrays belong to the present step"
    taken::Bool
end

RockBeforeExchange() = RockBeforeExchange((Float64[] for _ in 1:5)..., (;), false)

"""
Scratch vectors and residual statistics for direct heat and flow solves.

# Arguments
- `work`: residual vector in the units of each equation.
- `scale`: row scales in equation units, then the correction in solution units.
- `solves`, `corrected` and `refused`: counts of checked, corrected and refused solves.
- `max_before` and `max_after`: largest dimensionless initial and final residuals.

# Returns
- A workspace for one simulation. Each solve can reuse both vectors.

# Throws
- No errors with the default arguments.
"""
Base.@kwdef mutable struct UmfpackWorkspace
    work::Vector{Float64} = Float64[]
    scale::Vector{Float64} = Float64[]
    solves::Int = 0
    corrected::Int = 0
    refused::Int = 0
    max_before::Float64 = 0.0
    max_after::Float64 = 0.0
end

"""
Unified container for pre-allocated simulation linear system and marker workspaces.

$(FIELDS)
"""
mutable struct SimulationWorkspaces
    hydromech::HydromechanicalLSEWorkspace
    thermal::ThermalLSEWorkspace
    metal_segregation::Union{Nothing,MetalSegregationWorkspace}
    magma_segregation::Union{Nothing,MagmaSegregationWorkspace}
    p2m::Union{Nothing,P2MTiledWorkspace}
    thread_buffers::Union{Nothing,Vector{ThreadInterpolationBuffers}}
    interp_arrays::NTuple{34,Matrix{Float64}}
    hydromech_cache::Any
    thermal_cache::Any
    umfpack::UmfpackWorkspace
    R::Vector{Float64}
    S::Vector{Float64}
    RT::Vector{Float64}
    ST::Vector{Float64}
    RP::Vector{Float64}
    SP::Vector{Float64}
    F_grav::Union{Nothing,SparseArrays.UMFPACK.UmfpackLU{Float64,Int64}}
    mdis::Matrix{Float64}
    mnum::Matrix{Int}
    YERRNOD::Vector{Float64}
    fractured_cells::Matrix{Bool}
    fractured_cells_prev::Matrix{Bool}
    Xfe_bulk_step_start::Union{Nothing,Vector{Float64}}
    Xfem_step_start::Union{Nothing,Vector{Float64}}
    Fm_step_start::Union{Nothing,Vector{Float64}}
    F_extract_m_step_start::Union{Nothing,Vector{Float64}}
    Xfe_H_m_step_start::Union{Nothing,Vector{Float64}}
    Xfe_C_m_step_start::Union{Nothing,Vector{Float64}}
    Xfe_N_m_step_start::Union{Nothing,Vector{Float64}}
    Xfe_S_m_step_start::Union{Nothing,Vector{Float64}}
    XH2Om_step_start::Union{Nothing,Vector{Float64}}
    XCm_step_start::Union{Nothing,Vector{Float64}}
    XNm_step_start::Union{Nothing,Vector{Float64}}
    XSm_step_start::Union{Nothing,Vector{Float64}}
    X_graphite_m_step_start::Union{Nothing,Vector{Float64}}
    nC_graphite_m_step_start::Union{Nothing,Vector{Float64}}
    phim_step_start::Union{Nothing,Vector{Float64}}
    nFe0_m_step_start::Union{Nothing,Vector{Float64}}
    nFe2_m_step_start::Union{Nothing,Vector{Float64}}
    nFe3_m_step_start::Union{Nothing,Vector{Float64}}
    deltaIW_m_step_start::Union{Nothing,Vector{Float64}}
    phim_hr_step_start::Union{Nothing,Vector{Float64}}
    Xfe_bulk_hr_step_start::Union{Nothing,Vector{Float64}}
    XWsolidm0_hr_step_start::Union{Nothing,Vector{Float64}}
    hr_step_start_timestep::Int
    plastic_cycle::PlasticCycleTracker
    "Anderson history for the non-hydrofracture plastic loop"
    anderson::AndersonHistory
    "Per-component adaptive log-relaxation state for the coupled hydrofracture-plasticity loop"
    hf_relax::AdaptiveRelaxationState
    "rock-marker sums of the fixed-surface pass (`allocate_rock_thermal_sums`), or `nothing`"
    rock_sums::Union{Nothing,NamedTuple}
    rock_p_raw::Matrix{Bool}
    rock_halo_p::Matrix{Bool}
    stokes_skip::StokesSkipWorkspace
    "Stored passes and records of the joint solve of the coupled loop"
    joint::JointSolveWorkspace
    "rock of the markers before the metal moves"
    rock_before::RockBeforeExchange
end

"""
Fallback dispatch stub extended by `ErebusMKLJllExt` on `Val(:mkl)`:
`_mkl_pardiso_solve!(::Val{:mkl}, S, L, R, cache, nthreads, max_refine, two_level_fact; reanalysis_tol, dof_stride)`.
"""
_mkl_pardiso_solve!(::Val{:fallback}) = nothing

"""
Fallback dispatch stub extended by `ErebusMKLJllExt` on `Val(:mkl)` to query `MKL_jll.is_available()`.
"""
_mkl_pardiso_is_functional(::Val{:fallback}) = false

"""
Return whether the `ErebusMKLJllExt` weak-dependency extension is loaded and functional.

$(SIGNATURES)

# Returns
- `Bool`: `true` when `MKL_jll` is loaded in the active session and `MKL_jll.is_available()`.
"""
function _mkl_pardiso_available()::Bool
    ext = Base.get_extension(@__MODULE__, :ErebusMKLJllExt)
    return ext !== nothing &&
           hasmethod(_mkl_pardiso_is_functional, Tuple{Val{:mkl}}) &&
           (_mkl_pardiso_is_functional(Val(:mkl))::Bool)
end

"""
Resolve `cfg.direct_solver` (`:umfpack`, `:mkl_pardiso`, or `:auto`) to a concrete solver symbol.

$(SIGNATURES)

# Arguments
- `cfg`: Solver configuration (`SolverConfig`).

# Returns
- `Symbol`: `:mkl_pardiso` or `:umfpack`.
"""
function _resolve_direct_solver(cfg::SolverConfig)::Symbol
    if cfg.direct_solver === :auto
        return _mkl_pardiso_available() ? :mkl_pardiso : :umfpack
    end
    return cfg.direct_solver
end

"""
Release external native memory held by a direct sparse solver cache, if any.

$(SIGNATURES)

# Arguments
- `cache`: Cached factorization object or `nothing`.

# Returns
- `nothing`
"""
_release_direct_solver_cache!(@nospecialize(cache)) = nothing

"""
Reset workspace arrays and solver caches when grid coordinates change.

$(SIGNATURES)
"""
function reset_workspaces_for_grid!(
    ws::SimulationWorkspaces, coords::GridCoordinates, cfg::SimulationConfig, marknum::Int
)
    darcy_elim_val = cfg.solver.darcy_elimination
    dof_per_node_val = darcy_elim_val ? 4 : 6
    ws.R, ws.S = setup_hydromechanical_lse(coords; dof_per_node=dof_per_node_val)
    ws.hydromech = HydromechanicalLSEWorkspace(coords; dof_per_node=dof_per_node_val)
    _release_direct_solver_cache!(ws.hydromech_cache)
    ws.hydromech_cache = nothing

    ws.RT, ws.ST = setup_thermal_lse(coords)
    ws.thermal = ThermalLSEWorkspace(coords)
    _release_direct_solver_cache!(ws.thermal_cache)
    ws.thermal_cache = nothing

    ws.RP, ws.SP = setup_gravitational_lse(coords)
    if cfg.geometry.gravity_mode === :poisson2d
        LP = assemble_gravitational_lse!(
            zeros(coords.Ny1, coords.Nx1), ws.RP; coords=coords
        )
        ws.F_grav = lu(LP.cscmatrix)
    else
        ws.F_grav = nothing
    end

    if ws.metal_segregation !== nothing
        ws.metal_segregation = MetalSegregationWorkspace(
            coords.Ny,
            coords.Nx;
            track_volatiles=cfg.metal_partition.active ||
                            _sil_volatiles_tracked(cfg) ||
                            cfg.redox.active,
        )
    end
    if ws.magma_segregation !== nothing
        ws.magma_segregation = MagmaSegregationWorkspace(coords.Ny, coords.Nx)
    end

    if cfg.solver.p2m_mode == :tiled
        ws.p2m = P2MTiledWorkspace(coords, marknum, cfg.solver.tile_size)
    elseif Threads.nthreads() > 1
        ws.thread_buffers = allocate_thread_interpolation_buffers(16, coords)
    end

    ws.mdis, ws.mnum = setup_marker_geometry_helpers(coords)
    ws.interp_arrays = setup_interpolated_properties(coords)
    ws.fractured_cells = zeros(Bool, coords.Ny, coords.Nx)
    ws.fractured_cells_prev = zeros(Bool, coords.Ny, coords.Nx)
    ws.hr_step_start_timestep = -1
    ws.rock_sums === nothing || (ws.rock_sums = allocate_rock_thermal_sums(coords))
    ws.rock_p_raw = zeros(Bool, coords.Ny1, coords.Nx1)
    ws.rock_halo_p = zeros(Bool, coords.Ny1, coords.Nx1)
    ws.stokes_skip = StokesSkipWorkspace(coords)
    ws.hf_relax = AdaptiveRelaxationState(0)
    # The stored passes belong to the old grid, the records wait for the next telemetry row
    joint_records = ws.joint.records
    ws.joint = JointSolveWorkspace()
    append!(ws.joint.records, joint_records)

    return ws
end
