# src/simulation/transfers.jl
# TransferRecord struct and bounded logging helpers for marker-to-reservoir transfers.

"""
    TransferRecord

Record of mass transfer between markers and planetary reservoirs.

In `:summary` logging mode, each record aggregates one `(step, channel, element)`
bucket across markers with `m = 0`, `x = 0.0`, and `y = 0.0`.

# Fields
- `step::Int`: Simulation step index.
- `channel::Symbol`: Transfer channel (e.g. `:degassing`, `:venting`, `:pore_venting`).
- `element::Symbol`: Elemental species (e.g. `:H`, `:C`, `:N`, `:S`).
- `m::Int`: Marker index (`0` for step-aggregated summary records).
- `x::Float64`: Marker horizontal coordinate [m] (`0.0` for summary records).
- `y::Float64`: Marker vertical coordinate [m] (`0.0` for summary records).
- `dM2::Float64`: 2D planar mass transfer increment [kg/m].
- `dM3::Float64`: 3D spherical mass transfer increment [kg].
"""
struct TransferRecord
    step::Int
    channel::Symbol
    element::Symbol
    m::Int
    x::Float64
    y::Float64
    dM2::Float64
    dM3::Float64
end

function TransferRecord(
    step::Integer,
    channel::Symbol,
    element::Symbol,
    m::Integer,
    x::Real,
    y::Real,
    dM2::Real,
    dM3::Real,
)
    return TransferRecord(
        Int(step),
        channel,
        element,
        Int(m),
        Float64(x),
        Float64(y),
        Float64(dM2),
        Float64(dM3),
    )
end

"""
    _validate_transfer_log_mode(mode::Symbol)

Verify that `mode` is one of `:summary`, `:full`, or `:none`.

# Arguments
- `mode::Symbol`: Transfer logging mode.

# Throws
- `ArgumentError`: If `mode` is not supported.
"""
function _validate_transfer_log_mode(mode::Symbol)::Nothing
    mode in (:summary, :full, :none) || throw(
        ArgumentError(
            "transfer_log_mode must be one of :summary, :full, :none, got :$mode"
        ),
    )
    return nothing
end

"""
    _record_marker_transfer!(th_records, tid, timestep, channel, element, m, x, y, dM2, dM3)

Append a per-marker `TransferRecord` to thread bucket `tid` when `th_records` is a
vector of per-thread vectors, or perform a zero-allocation no-op when `th_records === nothing`.

# Arguments
- `th_records`: Per-thread `Vector{Vector{TransferRecord}}` (`:full` mode) or `nothing`.
- `tid::Int`: Thread index.
- `timestep::Integer`: Simulation step index.
- `channel::Symbol`: Transfer channel.
- `element::Symbol`: Elemental species.
- `m::Integer`: Marker index.
- `x::Real`, `y::Real`: Marker coordinates [m].
- `dM2::Real`, `dM3::Real`: 2-D [kg/m] and 3-D [kg] transfer masses.

# Returns
- `Nothing`.
"""
@inline function _record_marker_transfer!(
    ::Nothing,
    tid::Int,
    timestep::Integer,
    channel::Symbol,
    element::Symbol,
    m::Integer,
    x::Real,
    y::Real,
    dM2::Real,
    dM3::Real,
)::Nothing
    return nothing
end

@inline function _record_marker_transfer!(
    th_records::Vector{Vector{TransferRecord}},
    tid::Int,
    timestep::Integer,
    channel::Symbol,
    element::Symbol,
    m::Integer,
    x::Real,
    y::Real,
    dM2::Real,
    dM3::Real,
)::Nothing
    push!(th_records[tid], TransferRecord(timestep, channel, element, m, x, y, dM2, dM3))
    return nothing
end

"""
    _push_nonzero_summary!(dst, timestep, channel, element, dM2, dM3)

Append a step-aggregated `TransferRecord` (`m = 0`, `x = 0.0`, `y = 0.0`) to `dst`
when either `dM2` or `dM3` is non-zero.

# Arguments
- `dst::AbstractVector`: Destination transfer log vector, mutated in place.
- `timestep::Integer`: Simulation step index.
- `channel::Symbol`: Transfer channel.
- `element::Symbol`: Elemental species.
- `dM2::Float64`: Aggregated 2-D mass transfer [kg/m].
- `dM3::Float64`: Aggregated 3-D mass transfer [kg].

# Returns
- `Nothing`.
"""
@inline function _push_nonzero_summary!(
    dst::AbstractVector,
    timestep::Integer,
    channel::Symbol,
    element::Symbol,
    dM2::Float64,
    dM3::Float64,
)::Nothing
    if !iszero(dM2) || !iszero(dM3)
        push!(dst, TransferRecord(Int(timestep), channel, element, 0, 0.0, 0.0, dM2, dM3))
    end
    return nothing
end

"""
    _build_venting_summary_records(timestep, delta_m_vent_2d, delta_m_vent_3d, h_conv, vented_vols) -> Vector{TransferRecord}

Build up to five step-aggregated venting `TransferRecord` entries directly from
reduced 2-D and 3-D venting mass totals.

# Arguments
- `timestep::Integer`: Simulation step index.
- `delta_m_vent_2d::Float64`: Total 2-D vented pore water mass [kg/m].
- `delta_m_vent_3d::Float64`: Total 3-D vented pore water mass [kg].
- `h_conv::Float64`: Hydrogen mass fraction of H2O (`2 * M_H / M_H2O`) [-].
- `vented_vols`: Optional vented-volatile NamedTuple or `nothing`.

# Returns
- `Vector{TransferRecord}`: Non-zero summary records with `m = 0`, `x = 0.0`, `y = 0.0`.
"""
function _build_venting_summary_records(
    timestep::Integer,
    delta_m_vent_2d::Float64,
    delta_m_vent_3d::Float64,
    h_conv::Float64,
    vented_vols,
)::Vector{TransferRecord}
    recs = TransferRecord[]
    _push_nonzero_summary!(
        recs,
        timestep,
        :pore_venting,
        :H,
        delta_m_vent_2d * h_conv,
        delta_m_vent_3d * h_conv,
    )
    if vented_vols !== nothing
        _push_nonzero_summary!(
            recs,
            timestep,
            :venting,
            :H,
            vented_vols.M_vent_H2O_2d * h_conv,
            vented_vols.M_vent_H2O_3d * h_conv,
        )
        _push_nonzero_summary!(
            recs, timestep, :venting, :C, vented_vols.M_vent_C_2d, vented_vols.M_vent_C_3d
        )
        _push_nonzero_summary!(
            recs, timestep, :venting, :N, vented_vols.M_vent_N_2d, vented_vols.M_vent_N_3d
        )
        _push_nonzero_summary!(
            recs, timestep, :venting, :S, vented_vols.M_vent_S_2d, vented_vols.M_vent_S_3d
        )
    end
    return recs
end

"""
    _reduce_vented_volatiles(drain_volatiles, th_H2O_2d, th_H2O_3d, th_C_2d, th_C_3d, th_N_2d, th_N_3d, th_S_2d, th_S_3d)

Reduce per-thread volatile venting accumulators into the `vented_vols` NamedTuple,
or return `nothing` when volatile drainage is inactive.

# Arguments
- `drain_volatiles::Bool`: Whether volatile drainage is active.
- `th_H2O_2d`, `th_H2O_3d`: Per-thread 2-D [kg/m] and 3-D [kg] vented water accumulators.
- `th_C_2d`, `th_C_3d`: Per-thread 2-D [kg/m] and 3-D [kg] vented carbon accumulators.
- `th_N_2d`, `th_N_3d`: Per-thread 2-D [kg/m] and 3-D [kg] vented nitrogen accumulators.
- `th_S_2d`, `th_S_3d`: Per-thread 2-D [kg/m] and 3-D [kg] vented sulfur accumulators.

# Returns
- `NamedTuple` or `nothing`: Reduced 2-D and 3-D vented volatile totals.
"""
function _reduce_vented_volatiles(
    drain_volatiles::Bool,
    th_H2O_2d::Vector{Float64},
    th_H2O_3d::Vector{Float64},
    th_C_2d::Vector{Float64},
    th_C_3d::Vector{Float64},
    th_N_2d::Vector{Float64},
    th_N_3d::Vector{Float64},
    th_S_2d::Vector{Float64},
    th_S_3d::Vector{Float64},
)
    drain_volatiles || return nothing
    m_H2O_2d, m_H2O_3d = sum(th_H2O_2d), sum(th_H2O_3d)
    m_C_2d, m_C_3d = sum(th_C_2d), sum(th_C_3d)
    m_N_2d, m_N_3d = sum(th_N_2d), sum(th_N_3d)
    m_S_2d, m_S_3d = sum(th_S_2d), sum(th_S_3d)
    m_tot_2d = m_H2O_2d + m_C_2d + m_N_2d + m_S_2d
    m_tot_3d = m_H2O_3d + m_C_3d + m_N_3d + m_S_3d
    return (
        M_vent_H2O=m_H2O_2d,
        M_vent_H2O_2d=m_H2O_2d,
        M_vent_H2O_3d=m_H2O_3d,
        M_vent_C=m_C_2d,
        M_vent_C_2d=m_C_2d,
        M_vent_C_3d=m_C_3d,
        M_vent_N=m_N_2d,
        M_vent_N_2d=m_N_2d,
        M_vent_N_3d=m_N_3d,
        M_vent_S=m_S_2d,
        M_vent_S_2d=m_S_2d,
        M_vent_S_3d=m_S_3d,
        M_vent_volatiles_total=m_tot_2d,
        M_vent_volatiles_total_2d=m_tot_2d,
        M_vent_volatiles_total_3d=m_tot_3d,
    )
end

"""
    _finalize_venting_records(transfer_log_mode, th_records, timestep, delta_m_vent_2d, delta_m_vent_3d, h_conv, vented_vols) -> Vector{TransferRecord}

Finalize step venting transfer records according to `transfer_log_mode`.

# Arguments
- `transfer_log_mode::Symbol`: Logging mode (`:summary`, `:full`, or `:none`).
- `th_records`: Per-thread `TransferRecord` buckets (`:full`) or `nothing`.
- `timestep::Integer`: Simulation step index.
- `delta_m_vent_2d::Float64`: Total 2-D vented pore water mass [kg/m].
- `delta_m_vent_3d::Float64`: Total 3-D vented pore water mass [kg].
- `h_conv::Float64`: Hydrogen mass fraction of H2O [-].
- `vented_vols`: Reduced vented-volatile NamedTuple or `nothing`.

# Returns
- `Vector{TransferRecord}`: Finalized step venting transfer records.
"""
function _finalize_venting_records(
    transfer_log_mode::Symbol,
    th_records,
    timestep::Integer,
    delta_m_vent_2d::Float64,
    delta_m_vent_3d::Float64,
    h_conv::Float64,
    vented_vols,
)::Vector{TransferRecord}
    if transfer_log_mode === :full
        return reduce(vcat, th_records)
    elseif transfer_log_mode === :summary
        return _build_venting_summary_records(
            timestep, delta_m_vent_2d, delta_m_vent_3d, h_conv, vented_vols
        )
    end
    return TransferRecord[]
end

"""
    _append_transfer_records!(dst::AbstractVector, src::AbstractVector, mode::Symbol)

Append `src` transfer records into `dst` according to `mode` (`:summary`, `:full`, `:none`).

In `:summary` mode, records are aggregated in deterministic first-seen order by
`(step, channel, element)` into summary records with `m = 0`, `x = 0.0`, `y = 0.0`,
omitting buckets whose summed `dM2` and `dM3` are both zero.

# Arguments
- `dst::AbstractVector`: Destination transfer log vector, mutated in place.
- `src::AbstractVector`: Source `TransferRecord` entries from one step or checkpoint.
- `mode::Symbol`: Logging mode (`:summary`, `:full`, or `:none`).

# Returns
- `dst`: Updated destination vector.

# Throws
- `ArgumentError`: If `mode` is not one of `:summary`, `:full`, `:none`.
"""
function _append_transfer_records!(dst::AbstractVector, src::AbstractVector, mode::Symbol)
    _validate_transfer_log_mode(mode)
    if mode === :none || isempty(src)
        return dst
    elseif mode === :full
        append!(dst, src)
        return dst
    end

    # Deterministic first-seen ordering by (step, channel, element)
    order = Tuple{Int,Symbol,Symbol}[]
    idx_map = Dict{Tuple{Int,Symbol,Symbol},Int}()
    dm2_sums = Float64[]
    dm3_sums = Float64[]
    for r in src
        key = (r.step, r.channel, r.element)
        pos = get(idx_map, key, 0)
        if pos == 0
            push!(order, key)
            push!(dm2_sums, r.dM2)
            push!(dm3_sums, r.dM3)
            idx_map[key] = length(order)
        else
            dm2_sums[pos] += r.dM2
            dm3_sums[pos] += r.dM3
        end
    end
    for i in eachindex(order)
        step_i, ch, el = order[i]
        _push_nonzero_summary!(dst, step_i, ch, el, dm2_sums[i], dm3_sums[i])
    end
    return dst
end
