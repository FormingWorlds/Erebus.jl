# Concrete marker groups and unified MarkerArrays container.

"""
Foundational marker arrays present in all planetesimal simulations.

`n_rock_m` is the amount of rock that a marker stands for: moles of silicate, or moles per
metre of depth without `geometry.spherical_flow`; air has 0 ([`fill_rock_amounts!`](@ref)).
`v_metal_m` is the volume of its metal at the reference density [m^3], or per metre of depth
[m^2]. Both change only where [`replenish_markers!`](@ref) gives half of them to a new marker, and
where metal and silicate trade places ([`apply_metal_segregation!`](@ref)) or metal forms.
"""
struct CoreGroup
    xm::Vector{Float64}
    ym::Vector{Float64}
    w3d_m::Vector{Float64}
    tm::Vector{Int}
    tkm::Vector{Float64}
    phim::Vector{Float64}
    phinewm::Vector{Float64}
    pfm0::Vector{Float64}
    XWsolidm::Vector{Float64}
    XWsolidm0::Vector{Float64}
    Fm::Vector{Float64}
    etavpm::Vector{Float64}
    sxxm::Vector{Float64}
    sxym::Vector{Float64}
    s33m::Vector{Float64}
    inv_gggtotalm::Vector{Float64}
    fricttotalm::Vector{Float64}
    cohestotalm::Vector{Float64}
    tenstotalm::Vector{Float64}
    rhototalm::Vector{Float64}
    rhocptotalm::Vector{Float64}
    etatotalm::Vector{Float64}
    hrtotalm::Vector{Float64}
    ktotalm::Vector{Float64}
    tkm_rhocptotalm::Vector{Float64}
    etafluidcur_inv_kphim::Vector{Float64}
    rhofluidcur::Vector{Float64}
    alphasolidcur::Vector{Float64}
    alphafluidcur::Vector{Float64}
    n_rock_m::Vector{Float64}
    v_metal_m::Vector{Float64}
end

"""
Marker arrays for core segregation and metal-silicate partitioning.
"""
struct MetalGroup
    Xfem::Vector{Float64}
    Xfem0::Vector{Float64}
    Xfe_bulk::Vector{Float64}
    Xfe_H_m::Vector{Float64}
    Xfe_C_m::Vector{Float64}
    Xfe_N_m::Vector{Float64}
    Xfe_S_m::Vector{Float64}
    # Initial kg of Fe per kg of dry silicate for markers without a redox inventory.
    w_Fe_silicate0_m::Vector{Float64}
end

"""
Marker arrays for volatile speciation, transport, and magma degassing.
"""
struct VolatilesGroup
    XH2Om::Vector{Float64}
    XCm::Vector{Float64}
    XNm::Vector{Float64}
    XSm::Vector{Float64}
    X_graphite_m::Vector{Float64}
    F_extract_m::Vector{Float64}
end

"""
Marker arrays for oxygen fugacity buffering and Evans (2012) electron accounting.
"""
struct RedoxGroup
    nFe0_m::Vector{Float64}
    nFe2_m::Vector{Float64}
    nFe3_m::Vector{Float64}
    deltaIW_m::Vector{Float64}
    nC_graphite_m::Vector{Float64}
    nCO_m::Vector{Float64}
    nCO2_m::Vector{Float64}
    nCH4_m::Vector{Float64}
end

"""
Marker arrays for multi-species ices and refractory phases.
"""
struct HcnspoGroup
    X_ice_H2O_m::Vector{Float64}
    X_ice_NH3_m::Vector{Float64}
    X_ice_CO2_m::Vector{Float64}
    X_ice_CO_m::Vector{Float64}
    X_ice_CH4_m::Vector{Float64}
    X_ice_N2_m::Vector{Float64}
    X_ice_H2S_m::Vector{Float64}
    X_ice_PH3_m::Vector{Float64}
    X_refr_C_m::Vector{Float64}
    X_refr_S_m::Vector{Float64}
    X_refr_N_m::Vector{Float64}
    X_refr_P_m::Vector{Float64}
    X_refr_H_m::Vector{Float64}
end

"""
Marker arrays for sub-eutectic accessory mineral exsolution modes.
"""
struct PhaseGroup
    Xmin_troilite_m::Vector{Float64}
    Xmin_schreibersite_m::Vector{Float64}
    Xmin_cohenite_m::Vector{Float64}
    Xmin_graphite_m::Vector{Float64}
    Xmin_nitride_m::Vector{Float64}
    Xmin_metal_matrix_m::Vector{Float64}
end

"""
Marker arrays for pebble accretion timing.
"""
struct AccretionGroup
    t_accreted::Vector{Float64}
end

"""
Marker arrays for the dry rock porosity of the Henke et al. (2012) laws: porosity
`phi_d` [-], porosity before sintering `phi0` [-] at the highest pressure the marker has
felt before it sintered (fixed after that), maximum temperature `tkm_max` [K], and the
cumulative porosity decrease by hot sintering `dphi_sinter` [-] (cold pressing does not
count). A marker counts as sintered once `dphi_sinter` exceeds `DPHI_SINTERED` (1e-12).
Once a marker that started to sinter at `phi_d == phi0` has sintered, `dphi_sinter`
equals `phi0 - phi_d` to within `DPHI_SINTERED`; for a marker below its `phi0` at the onset
of sintering (for example from `push_marker!`), `phi0 - phi_d` exceeds `dphi_sinter` by
the gap `phi0 - phi_d` at the onset of sintering, after any cold pressing.
"""
struct PorosityGroup
    phi_d::Vector{Float64}
    phi0::Vector{Float64}
    tkm_max::Vector{Float64}
    dphi_sinter::Vector{Float64}
end

"""
Marker array storing the dimensionless previous-pass hydrothermal conductivity enhancement
ratio `k_hydro_m = k_eff / k_cond` [-] (`0.0` before the first active convecting pass or
outside the convecting liquid-rock regime).
"""
struct HydrothermalGroup
    k_hydro_m::Vector{Float64}
end

"""
Marker array storing cumulative fluid-to-solid mass-flux length `WR_flux_m` [m],
defined as the time integral of `rho_f * |q_D| / ((1 - phi) * rho_s)` over liquid
porous rock states (`0.0` outside active liquid pore flow). Dividing by a reaction-zone
path length `L` [m] yields a dimensionless mass water-to-rock ratio.
"""
struct WaterRockGroup
    WR_flux_m::Vector{Float64}
end

"""
Marker arrays for the temperature history of the rock: highest temperature `T_peak_m` [K],
hydrated fraction `X_formed_m` [-] formed since the start (dehydration does not lower it),
its sum weighted with the temperature `XT_formed_m` [K], and the part `X_formed_cold_m` [-]
that formed below 323.15 K. `XT_formed_m / X_formed_m` is the mean temperature at which the
bound water of the marker formed.
"""
struct HydrationHistoryGroup
    T_peak_m::Vector{Float64}
    X_formed_m::Vector{Float64}
    XT_formed_m::Vector{Float64}
    X_formed_cold_m::Vector{Float64}
end

"""
Start a marker's temperature history before the first change in temperature.

# Arguments
- `history`: hydration history to update
- `core`: marker types and temperatures [K]
- `m`: marker index

# Returns
- `nothing`. Air has no temperature history.

# Throws
- `BoundsError` for an invalid index.
"""
function _start_hydration_history!(history::HydrationHistoryGroup, core::CoreGroup, m::Int)
    history.T_peak_m[m] = core.tm[m] < 3 ? core.tkm[m] : 0.0
    history.X_formed_m[m] = 0.0
    history.XT_formed_m[m] = 0.0
    history.X_formed_cold_m[m] = 0.0
    return nothing
end

const _MarkerGroup = Union{
    CoreGroup,
    MetalGroup,
    VolatilesGroup,
    RedoxGroup,
    HcnspoGroup,
    PhaseGroup,
    AccretionGroup,
    PorosityGroup,
    HydrothermalGroup,
    WaterRockGroup,
    HydrationHistoryGroup,
}

function Base.NamedTuple(g::T) where {T<:_MarkerGroup}
    return NamedTuple{fieldnames(T)}(Tuple(getfield(g, name) for name in fieldnames(T)))
end

function Base.merge(a::NamedTuple, g::_MarkerGroup)
    return merge(a, NamedTuple(g))
end

function Base.keys(g::_MarkerGroup)
    return fieldnames(typeof(g))
end

function Base.values(g::_MarkerGroup)
    return Tuple(getfield(g, fn) for fn in fieldnames(typeof(g)))
end

function Base.iterate(g::_MarkerGroup, state...)
    return iterate(values(g), state...)
end

"""
    Base.length(g) -> Int

Return the number of vector fields stored in marker group struct `g`.

# Arguments
- `g`: Marker property group struct.

# Returns
- `Int`: Number of fields in `g`.
"""
function Base.length(g::_MarkerGroup)
    return fieldcount(typeof(g))
end

"""
Unified parametric marker container holding core and active optional groups.
"""
struct MarkerArrays{G<:NamedTuple}
    core::CoreGroup
    groups::G
end

Base.length(m::MarkerArrays) = length(m.core.xm)

"""
    dry_porosity(m::MarkerArrays)

Return the dry porosity array `phi_d` of the porosity group, or `nothing` when the
group is absent (`porosity.model = :none`).
"""
function dry_porosity(m::MarkerArrays)
    return haskey(m.groups, :porosity) ? m.groups.porosity.phi_d : nothing
end

"""
Whether the rock of a run holds metal as a part of its own, with the share `Xfe_bulk`.

$(SIGNATURES)

# Arguments
- `cfg`: simulation configuration

# Returns
- `Bool`: `true` with 60Fe heating, metal flow or metal partitioning
"""
function has_metal(cfg::SimulationConfig)::Bool
    return cfg.coreformation.percolation_active ||
           cfg.coreformation.settling_active ||
           cfg.metal_partition.active ||
           cfg.thermodynamics.hr_fe
end

"""
Sulfur of the metal of each marker when the rock is a mix of iron, FeS and silicate.

$(SIGNATURES)

# Arguments
- `m`: marker arrays
- `cfg`: simulation configuration

# Returns
- `Vector{Float64}` [ppm of the metal mass], or `nothing` when the metal of the rock is a share
  by volume, whose melting and density do not depend on its sulfur
"""
function mix_sulfur(m::MarkerArrays, cfg::SimulationConfig)
    return has_rock_mix(cfg) && haskey(m.groups, :metal) ? m.groups.metal.Xfe_S_m : nothing
end

"""
Metal arrays of the markers when the rock is a mix of iron, FeS and silicate, else `nothing`.

$(SIGNATURES)

# Arguments
- `m`: marker arrays
- `cfg`: simulation configuration

# Returns
- `MetalGroup`, or `nothing` as in [`mix_sulfur`](@ref)
"""
function mix_metal(m::MarkerArrays, cfg::SimulationConfig)
    return has_rock_mix(cfg) ? get(m.groups, :metal, nothing) : nothing
end

"""
Arrays of the markers that count an amount per mass of silicate.

$(SIGNATURES)

# Arguments
- `m`: marker arrays

# Returns
- `NamedTuple`: water `XH2Om` [wt%], `XCm`, `XNm`, `XSm` [ppm], graphite `X_graphite_m` [-], the
  organic matter `X_refr_C_m`, `X_refr_N_m`, `X_refr_H_m`, `X_refr_S_m`, `X_refr_P_m` [-], and the
  carbon species of the redox state `nC_graphite_m`, `nCO_m`, `nCO2_m`, `nCH4_m` [mol/kg];
  `nothing` for a group not in use
"""
function silicate_amounts(m::MarkerArrays)
    volatiles, organic = get.(Ref(m.groups), (:volatiles, :hcnspo), nothing)
    of(group, name) = group === nothing ? nothing : getfield(group, name)
    return (;
        XH2Om=of(volatiles, :XH2Om),
        XCm=of(volatiles, :XCm),
        XNm=of(volatiles, :XNm),
        XSm=of(volatiles, :XSm),
        X_graphite_m=of(volatiles, :X_graphite_m),
        X_refr_C_m=of(organic, :X_refr_C_m),
        X_refr_N_m=of(organic, :X_refr_N_m),
        X_refr_H_m=of(organic, :X_refr_H_m),
        X_refr_S_m=of(organic, :X_refr_S_m),
        X_refr_P_m=of(organic, :X_refr_P_m),
        _carbon_species(get(m.groups, :redox, nothing))...,
    )
end

"""
Carbon species of the redox state of the markers [mol/kg], `nothing` for those not in use.
"""
function _carbon_species(redox)
    names = (:nC_graphite_m, :nCO_m, :nCO2_m, :nCH4_m)
    arrays = map(names) do name
        return hasproperty(redox, name) ? getproperty(redox, name) : nothing
    end
    return NamedTuple{names}(arrays)
end

"""
Keep the mass of the `amounts` per mass of silicate of marker `m` when metal takes the place of
silicate, or gives it back: the metal share by volume goes from `share` to `share_new`.
"""
@inline function _rescale_silicate_amounts!(
    amounts::Tuple, m::Integer, share::Float64, share_new::Float64
)::Nothing
    (share_new == share || 1.0 - share_new <= 1.0e-12) && return nothing
    scale = (1.0 - share) / (1.0 - share_new)
    map(x -> x === nothing || (x[m] *= scale), amounts)
    return nothing
end

"""
Volume of metal over the volume of metal and dry silicate of each marker.

$(SIGNATURES)

# Arguments
- `m`: marker arrays

# Returns
- `Vector{Float64}` [-], or `nothing` for rock without metal
"""
function marker_metal_share(m::MarkerArrays)
    return haskey(m.groups, :metal) ? m.groups.metal.Xfe_bulk : nothing
end

"""
    hydrothermal_memory(m::MarkerArrays, active::Bool=false)

Return the hydrothermal enhancement ratio vector `k_hydro_m` of `m`, or `nothing` when the
group is absent and `active == false`.

# Arguments
- `m`: Marker container (`MarkerArrays`).
- `active`: Whether `cfg.hydrothermal.active` is enabled (`Bool`).

# Returns
- `Union{Vector{Float64},Nothing}`: Per-marker enhancement ratio vector or `nothing`.

# Throws
- `ArgumentError`: If `active == true` and `:hydrothermal` is absent from `m.groups`.
"""
function hydrothermal_memory(m::MarkerArrays, active::Bool=false)
    haskey(m.groups, :hydrothermal) && return m.groups.hydrothermal.k_hydro_m
    active && throw(
        ArgumentError("cfg.hydrothermal.active = true requires :hydrothermal marker group"),
    )
    return nothing
end

"""
    water_rock_flux_length(m::MarkerArrays, active::Bool=false)

Return the per-marker cumulative fluid-to-solid mass-flux length vector `WR_flux_m` [m],
or `nothing` when the `:water_rock` group is absent and `active == false`.

# Arguments
- `m`: Marker container (`MarkerArrays`).
- `active`: Whether `cfg.output.track_water_rock_ratio` is enabled (`Bool`).

# Returns
- `Union{Vector{Float64},Nothing}`: Per-marker flux-length vector [m] or `nothing`.

# Throws
- `ArgumentError`: If `active == true` and `:water_rock` is absent from `m.groups`.
"""
function water_rock_flux_length(m::MarkerArrays, active::Bool=false)
    haskey(m.groups, :water_rock) && return m.groups.water_rock.WR_flux_m
    active && throw(
        ArgumentError(
            "cfg.output.track_water_rock_ratio = true requires :water_rock marker group"
        ),
    )
    return nothing
end

"""
    has_pore_water(m::MarkerArrays) -> Bool

Return `false` when the dry porosity group exists (`porosity.model = :henke2012`), else
`true`. With the group the pores hold no fluid: the water porosity of rock stays at
`poroelasticity.phimin`, so the loss rate `APHI`, its time step limit and the heat
that pore water carries act on nothing.

# Arguments
- `m`: marker arrays.

# Returns
- `Bool`: `true` if the water porosity of rock evolves (model `:none`).
"""
has_pore_water(m::MarkerArrays) = !haskey(m.groups, :porosity)

@inline function Base.getproperty(m::MarkerArrays, sym::Symbol)
    if sym === :core
        return getfield(m, :core)
    elseif sym === :groups
        return getfield(m, :groups)
    elseif hasfield(CoreGroup, sym)
        return getfield(getfield(m, :core), sym)
    end
    grps = getfield(m, :groups)
    for grp in values(grps)
        if hasfield(typeof(grp), sym)
            return getfield(grp, sym)
        end
    end
    error("type MarkerArrays has no field $(sym)")
end

function Base.propertynames(m::MarkerArrays, private::Bool=false)
    prop_list = Symbol[:core, :groups]
    append!(prop_list, fieldnames(CoreGroup))
    for grp in values(m.groups)
        append!(prop_list, fieldnames(typeof(grp)))
    end
    return tuple(prop_list...)
end

function Base.haskey(m::MarkerArrays, sym::Symbol)
    sym === :core && return true
    sym === :groups && return true
    hasfield(CoreGroup, sym) && return true
    for grp in values(m.groups)
        hasfield(typeof(grp), sym) && return true
    end
    return false
end

Base.haskey(m::MarkerArrays, key::AbstractString) = haskey(m, Symbol(key))
Base.getindex(m::MarkerArrays, sym::Symbol) = getproperty(m, sym)
Base.getindex(m::MarkerArrays, key::AbstractString) = getproperty(m, Symbol(key))

"""
    all_marker_array_names(m::MarkerArrays)

Return a vector of all array symbols present in `m.core` and active groups.
"""
function all_marker_array_names(m::MarkerArrays)
    names = Symbol[]
    for fn in fieldnames(CoreGroup)
        push!(names, fn)
    end
    for grp in values(m.groups)
        for fn in fieldnames(typeof(grp))
            push!(names, fn)
        end
    end
    return names
end

function Base.keys(m::MarkerArrays)
    return tuple(all_marker_array_names(m)...)
end

function Base.pairs(m::MarkerArrays)
    return (fn => getproperty(m, fn) for fn in all_marker_array_names(m))
end

function Base.iterate(m::MarkerArrays, state...)
    return iterate(pairs(m), state...)
end

function _resize_zero_init!(v::AbstractVector{T}, new_len::Integer) where {T}
    old_len = length(v)
    resize!(v, new_len)
    new_len > old_len && fill!(view(v, (old_len + 1):new_len), zero(T))
    return v
end

"""
    Base.resize!(m::MarkerArrays, new_len::Integer)

Resize all vectors in core and active groups to `new_len`, zero-initializing grown elements.
Grown `phi0` entries of the dry porosity group are 1 (no pressure history).
"""
function Base.resize!(m::MarkerArrays, new_len::Integer)
    for fn in fieldnames(CoreGroup)
        _resize_zero_init!(getfield(m.core, fn), new_len)
    end
    for grp in values(m.groups)
        for fn in fieldnames(typeof(grp))
            v = getfield(grp, fn)
            old_len = length(v)
            _resize_zero_init!(v, new_len)
            if grp isa PorosityGroup && fn === :phi0 && new_len > old_len
                fill!(view(v, (old_len + 1):new_len), 1.0)
            end
        end
    end
    return m
end

"""
    Base.copy(m::MarkerArrays)

Return a deep copy of `MarkerArrays` with independent vector allocations.
"""
function Base.copy(m::MarkerArrays)
    core_copied = CoreGroup([copy(getfield(m.core, fn)) for fn in fieldnames(CoreGroup)]...)
    group_pairs = Pair{Symbol,Any}[]
    for (k, grp) in pairs(m.groups)
        T = typeof(grp)
        grp_copied = T([copy(getfield(grp, fn)) for fn in fieldnames(T)]...)
        push!(group_pairs, k => grp_copied)
    end
    groups_copied = NamedTuple(group_pairs)
    return MarkerArrays(core_copied, groups_copied)
end

"""
    _append_restore_target_only_groups!(exprs, G1, src_gnames)

Append generated code expressions that resize optional marker groups present on target `G1`
but absent from `src_gnames` and initialize them to `0.0` (or `1.0` for `PorosityGroup.phi0`).
Generated expressions reference caller variables `target` and `source` in `restore_marker_arrays!`.

# Arguments
- `exprs::Vector{Expr}`: Target expression buffer modified in place.
- `G1::Type`: Target `NamedTuple` type for `target.groups`.
- `src_gnames`: Tuple of optional group names present on the source container.

# Returns
- `nothing`
"""
function _append_restore_target_only_groups!(exprs::Vector{Expr}, G1::Type, src_gnames)
    for (k, T_tgt) in zip(fieldnames(G1), fieldtypes(G1))
        k in src_gnames && continue
        qk = QuoteNode(k)
        for fn in fieldnames(T_tgt)
            qfn = QuoteNode(fn)
            fill_val = (T_tgt === PorosityGroup && fn === :phi0) ? 1.0 : 0.0
            push!(
                exprs,
                quote
                    let tgt_vec = getfield(getfield(target.groups, $qk), $qfn),
                        n_src = length(source.core.xm)

                        resize!(tgt_vec, n_src)
                        fill!(tgt_vec, $fill_val)
                    end
                end,
            )
        end
    end
    return nothing
end

"""
    restore_marker_arrays!(target::MarkerArrays, source::MarkerArrays)

Copy all vector contents from `source` to `target` in-place, resizing target arrays if needed.
Target-only groups absent from `source` are resized to `length(source)` and zeroed (`phi0` set to `1.0`).
"""
@generated function restore_marker_arrays!(
    target::MarkerArrays{G1}, source::MarkerArrays{G2}
) where {G1,G2}
    exprs = Expr[]
    for fn in fieldnames(CoreGroup)
        qfn = QuoteNode(fn)
        push!(
            exprs,
            quote
                let tgt_vec = getfield(target.core, $qfn),
                    src_vec = getfield(source.core, $qfn)

                    length(tgt_vec) != length(src_vec) && resize!(tgt_vec, length(src_vec))
                    copyto!(tgt_vec, src_vec)
                end
            end,
        )
    end
    tgt_gnames = fieldnames(G1)
    src_gnames = fieldnames(G2)
    for (k, T_src) in zip(src_gnames, fieldtypes(G2))
        if k in tgt_gnames
            qk = QuoteNode(k)
            for fn in fieldnames(T_src)
                qfn = QuoteNode(fn)
                push!(
                    exprs,
                    quote
                        let tgt_grp = getfield(target.groups, $qk),
                            src_grp = getfield(source.groups, $qk),
                            tgt_vec = getfield(tgt_grp, $qfn),
                            src_vec = getfield(src_grp, $qfn)

                            length(tgt_vec) != length(src_vec) &&
                                resize!(tgt_vec, length(src_vec))
                            copyto!(tgt_vec, src_vec)
                        end
                    end,
                )
            end
        end
    end
    _append_restore_target_only_groups!(exprs, G1, src_gnames)
    return Expr(:block, exprs..., :(return target))
end

"""
    push_marker!(m::MarkerArrays; kwargs...)

Append a single marker entry to core and present groups. A field without a keyword gets
0 (`tm` gets 1, `phi0` of the dry porosity group 1, no pressure history).
"""
function push_marker!(m::MarkerArrays; kwargs...)
    kw_dict = Dict{Symbol,Any}(kwargs)
    for fn in fieldnames(CoreGroup)
        vec = getfield(m.core, fn)
        val = get(kw_dict, fn, fn === :tm ? 1 : 0.0)
        push!(vec, val)
    end
    for grp in values(m.groups)
        for fn in fieldnames(typeof(grp))
            vec = getfield(grp, fn)
            val = get(kw_dict, fn, grp isa PorosityGroup && fn === :phi0 ? 1.0 : 0.0)
            push!(vec, val)
        end
    end
    return m
end

"""
    serialize_marker_arrays(m::MarkerArrays)

Export marker arrays to a dictionary with string keys for checkpointing.
"""
function serialize_marker_arrays(m::MarkerArrays)
    dict = Dict{String,Any}()
    for fn in fieldnames(CoreGroup)
        dict[string(fn)] = copy(getfield(m.core, fn))
    end
    for grp in values(m.groups)
        for fn in fieldnames(typeof(grp))
            dict[string(fn)] = copy(getfield(grp, fn))
        end
    end
    return dict
end

"""
Return whether silicate-hosted volatile marker arrays (`:volatiles` group) are active for `cfg`.

$(SIGNATURES)

# Arguments
- `cfg`: Simulation configuration.

# Returns
- `Bool`: `true` when `volatiles.active`, `magma_degassing.active`, or `magma_transport.active` is set.
"""
@inline function _sil_volatiles_tracked(cfg::SimulationConfig)::Bool
    return cfg.volatiles.active || cfg.magma_degassing.active || cfg.magma_transport.active
end

"""
    init_marker_arrays(marknum::Integer, cfg::SimulationConfig, coords::GridCoordinates; initial_time::Real=0.0, rng::AbstractRNG=Random.default_rng())

Construct a `MarkerArrays` container sizing core and configured active groups to `marknum`.
"""
function init_marker_arrays(
    marknum::Integer,
    cfg::SimulationConfig,
    coords::GridCoordinates;
    initial_time::Real=0.0,
    rng::AbstractRNG=Random.default_rng(),
)
    (xm, ym, tm, tkm, sxxm, sxym, etavpm, phim, phinewm, pfm0, XWsolidm, XWsolidm0, Fm) = setup_marker_properties(
        marknum, coords; rng=rng
    )
    (rhototalm, rhocptotalm, etatotalm, hrtotalm, ktotalm, tkm_rhocptotalm, etafluidcur_inv_kphim, inv_gggtotalm, fricttotalm, cohestotalm, tenstotalm, rhofluidcur, alphasolidcur, alphafluidcur) = setup_marker_properties_helpers(
        marknum; rng=rng
    )

    w3d_m = Vector{Float64}(undef, marknum)
    for m in 1:marknum
        w3d_m[m] = marker_out_of_plane_length(xm[m], ym[m], coords.xcenter, coords.ycenter)
    end

    core = CoreGroup(
        xm,
        ym,
        w3d_m,
        tm,
        tkm,
        phim,
        phinewm,
        pfm0,
        XWsolidm,
        XWsolidm0,
        Fm,
        etavpm,
        sxxm,
        sxym,
        zeros(marknum),
        inv_gggtotalm,
        fricttotalm,
        cohestotalm,
        tenstotalm,
        rhototalm,
        rhocptotalm,
        etatotalm,
        hrtotalm,
        ktotalm,
        tkm_rhocptotalm,
        etafluidcur_inv_kphim,
        rhofluidcur,
        alphasolidcur,
        alphafluidcur,
        zeros(marknum),
        zeros(marknum),
    )

    group_pairs = Pair{Symbol,Any}[]

    # Metal group
    if has_metal(cfg)
        Xfem, Xfem0, Xfe_bulk = setup_marker_metal_properties(marknum)
        Xfe_H_m, Xfe_C_m, Xfe_N_m, Xfe_S_m = if cfg.metal_partition.active
            setup_marker_metal_volatile_properties(
                marknum;
                initial_h_ppm=cfg.metal_partition.initial_metal_h_ppm,
                initial_c_ppm=cfg.metal_partition.initial_metal_c_ppm,
                initial_n_ppm=cfg.metal_partition.initial_metal_n_ppm,
                initial_s_ppm=cfg.metal_partition.initial_metal_s_ppm,
            )
        else
            (
                zeros(Float64, marknum),
                zeros(Float64, marknum),
                zeros(Float64, marknum),
                zeros(Float64, marknum),
            )
        end
        push!(
            group_pairs,
            :metal => MetalGroup(
                Xfem,
                Xfem0,
                Xfe_bulk,
                Xfe_H_m,
                Xfe_C_m,
                Xfe_N_m,
                Xfe_S_m,
                zeros(marknum),
            ),
        )
    end

    # Volatiles group
    if _sil_volatiles_tracked(cfg)
        XH2Om, XCm, XNm, XSm = if cfg.volatiles.active || cfg.magma_degassing.active
            setup_marker_volatile_properties(
                marknum;
                initial_water_wtpct=cfg.volatiles.initial_water_wtpct,
                initial_carbon_ppm=cfg.volatiles.initial_carbon_ppm,
                initial_nitrogen_ppm=cfg.volatiles.initial_nitrogen_ppm,
                initial_sulfur_ppm=cfg.volatiles.initial_sulfur_ppm,
            )
        else
            (
                zeros(Float64, marknum),
                zeros(Float64, marknum),
                zeros(Float64, marknum),
                zeros(Float64, marknum),
            )
        end
        X_graphite_m = zeros(Float64, marknum)
        F_extract_m = setup_marker_magma_properties(marknum)[1]
        push!(
            group_pairs,
            :volatiles => VolatilesGroup(XH2Om, XCm, XNm, XSm, X_graphite_m, F_extract_m),
        )
    end

    # Redox group
    if cfg.redox.active
        initial_xfe =
            haskey(Dict(group_pairs), :metal) ? Dict(group_pairs)[:metal].Xfe_bulk : nothing
        rp = setup_marker_redox_properties(
            marknum,
            cfg.redox;
            initial_xfe_bulk=initial_xfe,
            tkm=tkm,
            pfm=pfm0,
            tm=tm,
            rhosolidm=cfg.materials.rhosolidm,
            rhosolid=cfg.materials.rhosolidm[1],
            rho_metal=cfg.coreformation.rho_metal,
            w_FeO_silicate=start_rock(cfg).w_FeO_silicate,
        )
        push!(
            group_pairs,
            :redox => RedoxGroup(
                rp.nFe0_m,
                rp.nFe2_m,
                rp.nFe3_m,
                rp.deltaIW_m,
                rp.nC_graphite_m,
                rp.nCO_m,
                rp.nCO2_m,
                rp.nCH4_m,
            ),
        )
    end

    # HCN-S-P-O group
    if cfg.volatile_mixture.active || cfg.refractory.active
        hp = setup_marker_hcnspo_properties(marknum, cfg.volatile_mixture, cfg.refractory)
        push!(
            group_pairs,
            :hcnspo => HcnspoGroup(
                hp.X_ice_H2O_m,
                hp.X_ice_NH3_m,
                hp.X_ice_CO2_m,
                hp.X_ice_CO_m,
                hp.X_ice_CH4_m,
                hp.X_ice_N2_m,
                hp.X_ice_H2S_m,
                hp.X_ice_PH3_m,
                hp.X_refr_C_m,
                hp.X_refr_S_m,
                hp.X_refr_N_m,
                hp.X_refr_P_m,
                hp.X_refr_H_m,
            ),
        )
    end

    # Phase tracking group
    if cfg.phase_tracking.active
        phases = setup_marker_phase_tracking_properties(marknum, cfg.phase_tracking)
        push!(
            group_pairs,
            :phase => PhaseGroup(
                phases.Xmin_troilite_m,
                phases.Xmin_schreibersite_m,
                phases.Xmin_cohenite_m,
                phases.Xmin_graphite_m,
                phases.Xmin_nitride_m,
                phases.Xmin_metal_matrix_m,
            ),
        )
    end

    # Accretion group
    if cfg.accretion.active
        t_acc = setup_marker_accretion_properties(
            marknum, cfg.accretion; initial_time=initial_time
        )
        if t_acc !== nothing
            push!(group_pairs, :accretion => AccretionGroup(t_acc))
        end
    end

    # Dry porosity group (values are set in the simulation setup); phi0 = 1 means no
    # pressure history, as in push_marker! and resize!
    if cfg.porosity.model === :henke2012
        push!(
            group_pairs,
            :porosity => PorosityGroup(
                zeros(marknum), ones(marknum), zeros(marknum), zeros(marknum)
            ),
        )
    end

    if cfg.hydrothermal.active
        push!(group_pairs, :hydrothermal => HydrothermalGroup(zeros(Float64, marknum)))
    end
    if cfg.output.track_water_rock_ratio
        push!(group_pairs, :water_rock => WaterRockGroup(zeros(Float64, marknum)))
    end
    if cfg.output.track_hydration_temperature
        history = HydrationHistoryGroup(ntuple(_ -> zeros(Float64, marknum), 4)...)
        push!(group_pairs, :hydration_history => history)
    end

    groups = NamedTuple(group_pairs)
    return MarkerArrays(core, groups)
end

"""
Give the rock markers the metal, the sulfur and the melt of the start mix.

$(SIGNATURES)

# Arguments
- `markers`: marker arrays with type and temperature of each marker
- `cfg`: simulation configuration; without a mix ([`has_rock_mix`](@ref)) nothing changes

# Mutates
- `Xfe_bulk`, `Xfe_S_m`, `w_Fe_silicate0_m`, `Xfem` and `Xfem0` of the metal group

# Returns
- `nothing`
"""
function _fill_rock_mix!(markers::MarkerArrays, cfg::SimulationConfig)::Nothing
    has_rock_mix(cfg) || return nothing
    core, metal = markers.core, markers.groups.metal
    for material in 1:2
        rock = start_rock(cfg, material)
        melt = iron_sulfide_melt(
            cfg.materials.tkm0[material], rock.w_S; dT_metal=cfg.coreformation.dT_metal
        )
        for m in eachindex(core.tm)
            core.tm[m] == material || continue
            metal.Xfe_bulk[m] = rock.share
            metal.Xfe_S_m[m] = 1.0e6 * rock.w_S
            metal.w_Fe_silicate0_m[m] = rock.w_FeO_silicate * M_Fe / M_FeO
            metal.Xfem[m] = rock.share * molten_metal_share(rock.w_S, melt)
            metal.Xfem0[m] = metal.Xfem[m]
        end
    end
    return nothing
end

"""
Set the iron and oxygen offset when a rock first acquires metal or a redox state.

$(SIGNATURES)

[`init_marker_arrays`](@ref) fills the redox arrays before the markers have a type or metal.

# Arguments

    - `markers`: marker arrays that hold the start state
    - `cfg`: simulation configuration
    - `w_Fe_silicate_m`: optional iron mass per mass of dry silicate on each marker [-]

# Returns

    - nothing
"""
function _init_fresh_redox_markers!(
    markers::MarkerArrays, cfg::SimulationConfig; w_Fe_silicate_m=nothing
)::Nothing
    cfg.redox.active || return nothing
    core = markers.core
    metal = haskey(markers.groups, :metal) ? markers.groups.metal.Xfe_bulk : nothing
    start = setup_marker_redox_properties(
        length(core.tm),
        cfg.redox;
        initial_xfe_bulk=metal,
        tkm=core.tkm,
        pfm=core.pfm0,
        tm=core.tm,
        rhosolidm=cfg.materials.rhosolidm,
        rhosolid=cfg.materials.rhosolidm[1],
        rho_metal=cfg.coreformation.rho_metal,
        w_FeO_silicate=start_rock(cfg).w_FeO_silicate,
        Xfe_S_m=mix_sulfur(markers, cfg),
        w_Fe_silicate_m,
    )
    redox = markers.groups.redox
    for m in eachindex(core.tm)
        core.tm[m] < 3 || continue
        for name in (:nFe0_m, :nFe2_m, :nFe3_m, :deltaIW_m)
            getfield(redox, name)[m] = getfield(start, name)[m]
        end
    end
    return nothing
end
