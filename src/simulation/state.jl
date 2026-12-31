# Concrete state and grid containers for Erebus planetesimal simulations.

"""
Exception thrown when checkpoint validation, serialization, or restoration fails.
"""
struct CheckpointError <: Exception
    msg::String
end

Base.showerror(io::IO, e::CheckpointError) = print(io, "CheckpointError: ", e.msg)

"""
Unified container for all 85 staggered Eulerian mesh arrays.

`fixed_tk` marks the P nodes with a fixed temperature under
`thermodynamics.surface_temperature = :fixed` and is `nothing` otherwise.
"""
struct GridArrays
    ETA::Matrix{Float64}
    ETA0::Matrix{Float64}
    GGG::Matrix{Float64}
    EXY::Matrix{Float64}
    SXY::Matrix{Float64}
    SXY0::Matrix{Float64}
    wyx::Matrix{Float64}
    COH::Matrix{Float64}
    TEN::Matrix{Float64}
    FRI::Matrix{Float64}
    YNY::Union{Matrix{Bool},Matrix{Float64}}
    RHOX::Matrix{Float64}
    RHOFX::Matrix{Float64}
    KX::Matrix{Float64}
    PHIX::Matrix{Float64}
    vx::Matrix{Float64}
    vxf::Matrix{Float64}
    RX::Matrix{Float64}
    qxD::Matrix{Float64}
    gx::Matrix{Float64}
    RHOY::Matrix{Float64}
    RHOFY::Matrix{Float64}
    KY::Matrix{Float64}
    PHIY::Matrix{Float64}
    vy::Matrix{Float64}
    vyf::Matrix{Float64}
    RY::Matrix{Float64}
    qyD::Matrix{Float64}
    gy::Matrix{Float64}
    RHO::Matrix{Float64}
    RHOCP::Matrix{Float64}
    ALPHA::Matrix{Float64}
    ALPHAF::Matrix{Float64}
    HR::Matrix{Float64}
    HA::Matrix{Float64}
    HS::Matrix{Float64}
    ETAP::Matrix{Float64}
    GGGP::Matrix{Float64}
    EXX::Matrix{Float64}
    SXX::Matrix{Float64}
    SXX0::Matrix{Float64}
    tk1::Matrix{Float64}
    tk2::Matrix{Float64}
    DT::Matrix{Float64}
    DT0::Matrix{Float64}
    vxp::Matrix{Float64}
    vyp::Matrix{Float64}
    vxpf::Matrix{Float64}
    vypf::Matrix{Float64}
    pr::Matrix{Float64}
    pf::Matrix{Float64}
    ps::Matrix{Float64}
    pr0::Matrix{Float64}
    pf0::Matrix{Float64}
    ps0::Matrix{Float64}
    ETAPHI::Matrix{Float64}
    BETAPHI::Matrix{Float64}
    PHI::Matrix{Float64}
    APHI::Matrix{Float64}
    FI::Matrix{Float64}
    DMP::Matrix{Float64}
    DHP::Matrix{Float64}
    XWS::Matrix{Float64}
    ETA5::Matrix{Float64}
    ETA00::Matrix{Float64}
    YNY5::Union{Matrix{Bool},Matrix{Float64}}
    YNY00::Union{Matrix{Bool},Matrix{Float64}}
    YNY_inv_ETA::Matrix{Float64}
    DSXY::Matrix{Float64}
    DSY::Matrix{Float64}
    EII::Matrix{Float64}
    SII::Matrix{Float64}
    DSXX::Matrix{Float64}
    S33::Matrix{Float64}
    S330::Matrix{Float64}
    DS33::Matrix{Float64}
    tk0::Matrix{Float64}
    DQPF::Matrix{Float64}
    DQPFSUM::Matrix{Float64}
    S_vent_grid::Matrix{Float64}
    Q_lat_grid::Matrix{Float64}
    Q_seg_grid::Matrix{Float64}
    Q_fluid_grid::Matrix{Float64}
    Q_metric::Union{Nothing,Matrix{Float64}}
    fixed_tk::Union{Nothing,Matrix{Bool}}
end

Base.keys(::GridArrays) = fieldnames(GridArrays)
Base.pairs(g::GridArrays) = (fn => getfield(g, fn) for fn in fieldnames(GridArrays))
Base.haskey(::GridArrays, s::Symbol) = hasfield(GridArrays, s)
Base.haskey(::GridArrays, s::AbstractString) = hasfield(GridArrays, Symbol(s))
Base.getindex(g::GridArrays, s::Symbol) = getfield(g, s)
Base.getindex(g::GridArrays, s::AbstractString) = getfield(g, Symbol(s))
Base.propertynames(::GridArrays) = fieldnames(GridArrays)

function Base.copy(g::GridArrays)
    vals = Any[]
    for fn in fieldnames(GridArrays)
        v = getfield(g, fn)
        push!(vals, v === nothing ? nothing : copy(v))
    end
    return GridArrays(vals...)
end

"""
Copy all grid arrays in-place from source to destination.

$(SIGNATURES)
"""
@generated function copy_grid_arrays!(dst::GridArrays, src::GridArrays)
    exprs = Expr[]
    for fn in fieldnames(GridArrays)
        push!(
            exprs,
            quote
                let v_src = getfield(src, $(QuoteNode(fn))),
                    v_dst = getfield(dst, $(QuoteNode(fn)))

                    if v_src !== nothing && v_dst !== nothing
                        copyto!(v_dst, v_src)
                    end
                end
            end,
        )
    end
    return Expr(:block, exprs..., :(return dst))
end

"""
Diagnostic and physical mass accumulators across global simulation evolution.

`fixed_surface_counts` holds the counts of the last fixed-surface pass
(`thermodynamics.surface_temperature = :fixed`, see `apply_fixed_surface_temperature!`):
`n_fixed` fixed P nodes, `n_norock` free nodes without rock made fixed, `n_rock_out` rock
markers outside `rplanet`, and `n_norock_steps` passes with `n_norock > 0`.
A checkpoint stores the counts with the accumulators, so they cover the steps since the
start of the run, across restarts. `load_simulation_state` sets them to 0 when the
`accumulators` entry of the checkpoint is missing or does not load as
`SimulationAccumulators`; they then cover the steps since that restart.

`water_budget` holds the water sums of the rock ([`zero_water_budget`](@ref)); they cover the
same steps as `fixed_surface_counts`.
"""
mutable struct SimulationAccumulators
    M_vent_total::Float64
    M_vent_H2O_total::Float64
    M_vent_C_total::Float64
    M_vent_N_total::Float64
    M_vent_S_total::Float64
    M_atm_total::Float64
    M_escaped_total::Float64
    P_amb::Float64
    rplanet::Float64
    rcore::Float64
    telescope_level::Int
    M_accreted_total::Float64
    M_planet_val::Float64
    xcenter::Float64
    ycenter::Float64
    max_v_seg_prev::Float64
    M_atm_species::Union{Nothing,Dict{Symbol,Float64}}
    M_escaped_species::Union{Nothing,Dict{Symbol,Float64}}
    core_budgets::Any
    regional_mineral_modes::Any
    fixed_surface_counts::@NamedTuple{
        n_fixed::Int, n_norock::Int, n_rock_out::Int, n_norock_steps::Int
    }
    stokes_skips_total::Int
    water_budget::@NamedTuple{
        start::Float64,
        now::Float64,
        supplied::Float64,
        vented::Float64,
        to_air::Float64,
        cutoff::Float64,
        new::Float64,
        melt_gas::Float64,
    }
end

"""
Return the water sums of a run before its first step.

$(SIGNATURES)

# Returns
- `NamedTuple` of masses [kg], or [kg/m] with planar flow: bound and pore water of the rock at
  the `start` and `now` (`NaN` before the first step), and since the start the water `supplied`
  by accreted rock and by gas from melt or organics, `vented` from the pores, passed `to_air`
  (net flow from grid nodes with pore water to nodes without), and added by the porosity
  limits (`cutoff`). `new` is the supply of the present step before the reaction and `melt_gas`
  that of the melt segregation after it, both before they are counted
"""
function zero_water_budget()
    return (;
        start=NaN,
        now=NaN,
        supplied=0.0,
        vented=0.0,
        to_air=0.0,
        cutoff=0.0,
        new=0.0,
        melt_gas=0.0,
    )
end

"""
Return the counts of the fixed-surface pass before its first call.

$(SIGNATURES)

# Returns
- `NamedTuple`: `n_fixed`, `n_norock`, `n_rock_out` and `n_norock_steps`, all 0
"""
function zero_fixed_surface_counts()
    return (; n_fixed=0, n_norock=0, n_rock_out=0, n_norock_steps=0)
end

function Base.copy(a::SimulationAccumulators)
    return SimulationAccumulators(
        a.M_vent_total,
        a.M_vent_H2O_total,
        a.M_vent_C_total,
        a.M_vent_N_total,
        a.M_vent_S_total,
        a.M_atm_total,
        a.M_escaped_total,
        a.P_amb,
        a.rplanet,
        a.rcore,
        a.telescope_level,
        a.M_accreted_total,
        a.M_planet_val,
        a.xcenter,
        a.ycenter,
        a.max_v_seg_prev,
        a.M_atm_species === nothing ? nothing : copy(a.M_atm_species),
        a.M_escaped_species === nothing ? nothing : copy(a.M_escaped_species),
        a.core_budgets === nothing ? nothing : deepcopy(a.core_budgets),
        a.regional_mineral_modes === nothing ? nothing : deepcopy(a.regional_mineral_modes),
        a.fixed_surface_counts,
        a.stokes_skips_total,
        a.water_budget,
    )
end

"""
Complete physical, numerical, and diagnostic simulation state.
"""
mutable struct SimulationState{G<:NamedTuple,R<:Random.AbstractRNG,T<:AbstractVector}
    grids::GridArrays
    markers::MarkerArrays{G}
    accumulators::SimulationAccumulators
    transfers::T
    atm::Union{Nothing,AtmosphereState}
    rng::R
    timer::TimerOutput
    timestep::Int
    dt::Float64
    timesum::Float64
end

function Base.propertynames(::SimulationState)
    return (
        fieldnames(SimulationState)...,
        fieldnames(SimulationAccumulators)...,
        fieldnames(GridArrays)...,
    )
end

function Base.getproperty(s::SimulationState, sym::Symbol)
    if sym in fieldnames(SimulationState)
        return getfield(s, sym)
    elseif hasfield(SimulationAccumulators, sym)
        return getfield(getfield(s, :accumulators), sym)
    elseif hasfield(GridArrays, sym)
        return getfield(getfield(s, :grids), sym)
    else
        error("type SimulationState has no field or delegated property '$sym'")
    end
end

function Base.copy(s::SimulationState)
    return SimulationState(
        copy(s.grids),
        copy(s.markers),
        copy(s.accumulators),
        copy(s.transfers),
        s.atm === nothing ? nothing : copy(s.atm),
        copy(s.rng),
        copy(s.timer),
        s.timestep,
        s.dt,
        s.timesum,
    )
end

function Base.keys(::SimulationState)
    return (
        fieldnames(SimulationState)...,
        fieldnames(SimulationAccumulators)...,
        fieldnames(GridArrays)...,
        :transfer_log,
        :S_vent,
    )
end

function Base.haskey(s::SimulationState, sym::Symbol)
    return (
        hasfield(SimulationState, sym) ||
        hasfield(SimulationAccumulators, sym) ||
        hasfield(GridArrays, sym) ||
        sym === :transfer_log ||
        sym === :S_vent
    )
end
Base.haskey(s::SimulationState, str::AbstractString) = haskey(s, Symbol(str))

function Base.getindex(s::SimulationState, sym::Symbol)
    if sym === :transfer_log
        return getfield(s, :transfers)
    elseif sym === :S_vent
        return getfield(getfield(s, :grids), :S_vent_grid)
    elseif hasfield(SimulationState, sym)
        return getfield(s, sym)
    elseif hasfield(SimulationAccumulators, sym)
        return getfield(getfield(s, :accumulators), sym)
    elseif hasfield(GridArrays, sym)
        return getfield(getfield(s, :grids), sym)
    else
        throw(KeyError(sym))
    end
end
Base.getindex(s::SimulationState, str::AbstractString) = s[Symbol(str)]

Base.pairs(s::SimulationState) = (k => s[k] for k in keys(s))

function Base.NamedTuple(s::SimulationState)
    return (;
        markers=s.markers,
        grids=s.grids,
        atm=s.atm,
        transfers=s.transfers,
        timesum=s.timesum,
        dt=s.dt,
        timestep=s.timestep,
    )
end

function Base.setproperty!(s::SimulationState, sym::Symbol, val)
    if sym in fieldnames(SimulationState)
        return setfield!(s, sym, val)
    elseif hasfield(SimulationAccumulators, sym)
        return setfield!(getfield(s, :accumulators), sym, val)
    else
        error("type SimulationState has no field or delegated mutable property '$sym'")
    end
end

"""
Snapshot of simulation state at timestep start for plastic retry rollback.

$(FIELDS)
"""
mutable struct StepSnapshot{G<:NamedTuple}
    grids::GridArrays
    markers::MarkerArrays{G}
    scalars::@NamedTuple{
        marknum::Int,
        M_planet_val::Float64,
        M_accreted_total::Float64,
        telescope_level::Int,
        rplanet_val::Float64,
        xcenter_val::Float64,
        ycenter_val::Float64,
        max_v_seg_prev::Float64,
        stokes_skips_total::Int,
        water_budget::fieldtype(SimulationAccumulators, :water_budget),
    }
    YERRNOD::Vector{Float64}
    coords::GridCoordinates
end

"""
Capture simulation state snapshot at timestep start.

$(SIGNATURES)
"""
function snapshot_step_state(
    state::SimulationState, coords::GridCoordinates, ws::SimulationWorkspaces
)
    return StepSnapshot(
        copy(state.grids),
        copy(state.markers),
        (;
            marknum=length(state.markers),
            M_planet_val=state.accumulators.M_planet_val,
            M_accreted_total=state.accumulators.M_accreted_total,
            telescope_level=state.accumulators.telescope_level,
            rplanet_val=state.accumulators.rplanet,
            xcenter_val=state.accumulators.xcenter,
            ycenter_val=state.accumulators.ycenter,
            max_v_seg_prev=state.accumulators.max_v_seg_prev,
            stokes_skips_total=state.accumulators.stokes_skips_total,
            water_budget=state.accumulators.water_budget,
        ),
        copy(ws.YERRNOD),
        coords,
    )
end

"""
Update preallocated `StepSnapshot` in-place from current simulation state, coordinates, and workspaces.

$(SIGNATURES)

# Parameters
- `snap`: preallocated `StepSnapshot` target
- `state`: current `SimulationState`
- `coords`: current `GridCoordinates`
- `ws`: current `SimulationWorkspaces`

# Returns
- `StepSnapshot`: updated snapshot `snap`
"""
function snapshot_step_state!(
    snap::StepSnapshot{G},
    state::SimulationState{G},
    coords::GridCoordinates,
    ws::SimulationWorkspaces,
) where {G}
    if size(snap.grids.pr) != size(state.grids.pr) ||
        (snap.grids.Q_metric === nothing) != (state.grids.Q_metric === nothing) ||
        (snap.grids.fixed_tk === nothing) != (state.grids.fixed_tk === nothing)
        snap.grids = copy(state.grids)
    else
        copy_grid_arrays!(snap.grids, state.grids)
    end
    restore_marker_arrays!(snap.markers, state.markers)
    acc = state.accumulators
    snap.scalars = (;
        marknum=length(state.markers),
        M_planet_val=acc.M_planet_val,
        M_accreted_total=acc.M_accreted_total,
        telescope_level=acc.telescope_level,
        rplanet_val=acc.rplanet,
        xcenter_val=acc.xcenter,
        ycenter_val=acc.ycenter,
        max_v_seg_prev=acc.max_v_seg_prev,
        stokes_skips_total=acc.stokes_skips_total,
        water_budget=acc.water_budget,
    )
    if length(snap.YERRNOD) != length(ws.YERRNOD)
        resize!(snap.YERRNOD, length(ws.YERRNOD))
    end
    copyto!(snap.YERRNOD, ws.YERRNOD)
    snap.coords = coords
    return snap
end

"""
Snapshot step state generic fallback for NamedTuple or dict state representations.

$(SIGNATURES)
"""
function snapshot_step_state(state)
    if hasproperty(state, :markers) && state.markers isa MarkerArrays
        return (;
            markers=copy(state.markers),
            arrays=if hasproperty(state, :arrays)
                deepcopy(state.arrays)
            else
                (hasproperty(state, :grids) ? deepcopy(state.grids) : (;))
            end,
            scalars=deepcopy(state.scalars),
        )
    else
        return deepcopy(state)
    end
end

"""
Restore simulation state in-place from a step-start snapshot.

$(SIGNATURES)
"""
function restore_step_state!(
    state::SimulationState,
    coords_ref::Ref{GridCoordinates},
    ws::SimulationWorkspaces,
    snapshot::StepSnapshot,
)
    copy_grid_arrays!(state.grids, snapshot.grids)
    restore_marker_arrays!(state.markers, snapshot.markers)
    acc = state.accumulators
    acc.M_planet_val = snapshot.scalars.M_planet_val
    acc.M_accreted_total = snapshot.scalars.M_accreted_total
    acc.telescope_level = snapshot.scalars.telescope_level
    acc.rplanet = snapshot.scalars.rplanet_val
    acc.xcenter = snapshot.scalars.xcenter_val
    acc.ycenter = snapshot.scalars.ycenter_val
    acc.water_budget = (; snapshot.scalars.water_budget..., new=0.0, melt_gas=0.0)
    if hasproperty(snapshot.scalars, :max_v_seg_prev)
        acc.max_v_seg_prev = snapshot.scalars.max_v_seg_prev
    end
    if hasproperty(snapshot.scalars, :stokes_skips_total)
        acc.stokes_skips_total = snapshot.scalars.stokes_skips_total
    end
    ws.hydromech.steam_loss = nothing
    ws.stokes_skip.blocked_timestep = state.timestep
    if ws.stokes_skip.ref_timestep >= state.timestep
        ws.stokes_skip.has_ref = false
    end
    copyto!(ws.YERRNOD, snapshot.YERRNOD)
    coords_ref[] = snapshot.coords
    return state
end

"""
Restore simulation state generic fallback for NamedTuple representations.

$(SIGNATURES)
"""
function restore_step_state!(target, source)
    for (k, v) in pairs(source)
        if v isa AbstractArray && haskey(target, k)
            tgt = target[k]
            if tgt isa AbstractArray
                if tgt isa Vector && length(tgt) != length(v)
                    resize!(tgt, length(v))
                end
                copyto!(tgt, v)
            end
        end
    end
    return target
end
