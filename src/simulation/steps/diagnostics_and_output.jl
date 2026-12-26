# Diagnostics, streaming telemetry, checkpoint serialization, and progress reporting

"""
    telemetry_porosity(markers::MarkerArrays, PHI::AbstractMatrix) -> (phi_max, phi_mean)

Porosity of the `phi_max` and `phi_mean` columns of `telemetry.csv`. With pore water
(`porosity.model = :none`) these are the maximum and the node mean of the water porosity
`PHI` at the P nodes. Without it (`:henke2012`) they are the maximum and the marker mean
of the dry porosity `phi_d` over the rock markers (`tm < 3`), since `PHI` stays at
`poroelasticity.phimin` there.

# Arguments
- `markers`: marker arrays.
- `PHI`: water porosity at the P nodes [-].

# Returns
- `(phi_max, phi_mean)` [-]; `(0.0, 0.0)` for `:henke2012` without rock markers.
"""
function telemetry_porosity(markers::MarkerArrays, PHI::AbstractMatrix)
    has_pore_water(markers) && return (maximum(PHI), sum(PHI) / length(PHI))
    phi_d = markers.groups.porosity.phi_d
    tm = markers.core.tm
    phi_max = 0.0
    phi_sum = 0.0
    n_rock = 0
    @inbounds for m in eachindex(tm)
        tm[m] < 3 || continue
        phi_max = max(phi_max, phi_d[m])
        phi_sum += phi_d[m]
        n_rock += 1
    end
    return n_rock == 0 ? (0.0, 0.0) : (phi_max, phi_sum / n_rock)
end

# Type-7 quantile (linear between order statistics) of a sorted, non-empty vector.
function _sorted_quantile(v::AbstractVector{Float64}, p::Float64)
    h = 1.0 + p * (length(v) - 1)
    lo = floor(Int, h)
    hi = min(lo + 1, length(v))
    return v[lo] + (h - lo) * (v[hi] - v[lo])
end

"""
    porous_shell_depth(xm, ym, tm, pg; xcenter, ycenter, rplanet, dr, nsector=16,
                       measure=:unsintered) -> (; median, q25, q75, nsector_used)

Depth [m] of the outer porous shell of a planetesimal, measured on the rock markers (`tm`
1 or 2) of the dry porosity group `pg` of `porosity.model = :henke2012`.

The slice is split into `nsector` equal angular sectors about `(xcenter, ycenter)`, and
each sector into radial bins of width `dr`, `(rplanet - k dr, rplanet - (k - 1) dr]`; rock
markers above `rplanet` are not counted (the pressure there is 0, so they never sinter).
From the surface inward, the first non-empty bin
whose median marker is sintered ends the shell, and the depth of the sector is the outer
edge of that bin, `(k - 1) dr`. A sector without a sintered bin has the depth `rplanet`.
A sector with few markers per bin skips empty outer bins and can give a deeper shell, so
keep `nsector` well below the number of rock markers per ring of width `dr`.

A marker is sintered for `measure = :unsintered` when `dphi_sinter >= 1e-3`, the porosity
decrease by hot sintering (cold pressing does not count). For `measure = :phi_gt_04` it is
sintered when `phi_d <= 0.4`, so that the depth is that of the region with `phi_d > 0.4`;
this measure is meaningful only when the cold-pressed porosity at the surface exceeds 0.4.

# Arguments
- `xm`, `ym`: marker coordinates [m].
- `tm`: marker material (1 mantle, 2 crust, 3 air).
- `pg`: dry porosity group (`phi_d`, `dphi_sinter` are read), or `nothing`.
- `xcenter`, `ycenter`: centre of the planetesimal [m].
- `rplanet`: planetesimal radius [m].
- `dr`: width of the radial bins [m].
- `nsector`: number of angular sectors.
- `measure`: `:unsintered` or `:phi_gt_04`.

# Returns
- `(; median, q25, q75, nsector_used)`: median and type-7 quartiles of the sector depths
  [m] over the `nsector_used` sectors that hold rock markers; NaN depths and 0 sectors
  without rock markers.

# Throws
- `ArgumentError`: `pg` is `nothing` (`porosity.model = :none`), `nsector < 1`, an unknown
  `measure`, or marker arrays of different lengths.
- `DomainError`: `rplanet` or `dr` not positive and finite, also after the conversion to
  `Float64`; a centre not finite; or, for a rock marker, a non-finite `xm` or `ym` or a
  non-finite value of the measure in use (`dphi_sinter` or `phi_d`).
"""
function porous_shell_depth(
    xm::AbstractVector{<:Real},
    ym::AbstractVector{<:Real},
    tm::AbstractVector{<:Integer},
    pg::Union{PorosityGroup,Nothing};
    xcenter::Real,
    ycenter::Real,
    rplanet::Real,
    dr::Real,
    nsector::Integer=16,
    measure::Symbol=:unsintered,
)
    pg === nothing &&
        throw(ArgumentError("porous_shell_depth needs the dry porosity group of henke2012"))
    nsector >= 1 || throw(ArgumentError("nsector must be >= 1, got $nsector"))
    measure in (:unsintered, :phi_gt_04) ||
        throw(ArgumentError("measure must be :unsintered or :phi_gt_04, got $measure"))
    n = length(xm)
    lengths = (length(ym), length(tm), length(pg.phi_d), length(pg.dphi_sinter))
    all(==(n), lengths) || throw(ArgumentError("marker arrays differ in length"))
    R = Float64(require_positive_finite(rplanet, "rplanet"))
    h = Float64(require_positive_finite(dr, "dr"))
    # A value beyond the Float64 range is Inf or 0 after the conversion
    require_positive_finite(R, "rplanet as a Float64")
    require_positive_finite(h, "dr as a Float64")
    isfinite(xcenter) || throw(DomainError(xcenter, "xcenter must be finite"))
    isfinite(ycenter) || throw(DomainError(ycenter, "ycenter must be finite"))
    nbin = max(1, ceil(Int, R / h))
    vals = [Float64[] for _ in 1:nbin, _ in 1:nsector]
    for m in 1:n
        (tm[m] == 1 || tm[m] == 2) || continue
        isfinite(xm[m]) || throw(DomainError(xm[m], "xm of rock marker $m must be finite"))
        isfinite(ym[m]) || throw(DomainError(ym[m], "ym of rock marker $m must be finite"))
        v = measure === :unsintered ? pg.dphi_sinter[m] : pg.phi_d[m]
        isfinite(v) || throw(
            DomainError(
                v,
                string(
                    measure === :unsintered ? "dphi_sinter" : "phi_d",
                    " of rock marker $m must be finite",
                ),
            ),
        )
        dx = xm[m] - xcenter
        dy = ym[m] - ycenter
        r = hypot(dx, dy)
        # Above the surface P = 0, so a rock marker there never sinters: not counted
        r > R && continue
        s = min(floor(Int, (atan(dy, dx) + pi) / (2pi) * nsector) + 1, nsector)
        k = min(floor(Int, (R - r) / h) + 1, nbin)
        push!(vals[k, s], v)
    end
    depths = Float64[]
    for s in 1:nsector
        all(isempty, view(vals, :, s)) && continue
        d = R
        for k in 1:nbin
            v = vals[k, s]
            isempty(v) && continue
            med = _sorted_quantile(sort!(v), 0.5)
            if (measure === :unsintered ? med >= 1.0e-3 : med <= 0.4)
                d = (k - 1) * h
                break
            end
        end
        push!(depths, d)
    end
    isempty(depths) && return (; median=NaN, q25=NaN, q75=NaN, nsector_used=0)
    sort!(depths)
    return (;
        median=_sorted_quantile(depths, 0.5),
        q25=_sorted_quantile(depths, 0.25),
        q75=_sorted_quantile(depths, 0.75),
        nsector_used=length(depths),
    )
end

"""
    porous_shell_depth(st::SimulationState, coords::GridCoordinates, geometry::GeometryConfig;
                       nsector=16, measure=:unsintered) -> (; median, q25, q75, nsector_used)

Porous shell depth of a simulation state: the marker method with the planet centre and
radius of `geometry` and radial bins of half the smaller grid spacing.

# Throws
- `ArgumentError`: the state has no dry porosity group (`porosity.model = :none`).
- `DomainError`: from the marker method, for example a rock marker with a non-finite
  position or value of the measure.
"""
function porous_shell_depth(
    st::SimulationState,
    coords::GridCoordinates,
    geometry::GeometryConfig;
    nsector::Integer=16,
    measure::Symbol=:unsintered,
)
    groups = st.markers.groups
    pg = haskey(groups, :porosity) ? groups.porosity : nothing
    core = st.markers.core
    return porous_shell_depth(
        core.xm,
        core.ym,
        core.tm,
        pg;
        xcenter=geometry.xcenter,
        ycenter=geometry.ycenter,
        rplanet=geometry.rplanet,
        dr=0.5 * min(coords.dx, coords.dy),
        nsector=nsector,
        measure=measure,
    )
end

"""
Return whether `advance_step_diagnostics!` will serialize a JLD2 snapshot at `timestep`.

$(SIGNATURES)

# Arguments
- `timestep`: Simulation step counter (`Int`).
- `cfg`: Simulation configuration (`SimulationConfig`).

# Returns
- `Bool`: `true` when a JLD2 snapshot is scheduled for `timestep`.
"""
function _will_save_snapshot_this_step(timestep::Int, cfg::SimulationConfig)::Bool
    if cfg.output.mode in (:snapshots, :both)
        return cfg.output.savematstep > 0 && (timestep % cfg.output.savematstep == 0)
    end
    return cfg.output.mode == :telemetry &&
           cfg.output.save_final &&
           (timestep == cfg.time.n_steps)
end

"""
Evaluate diagnostics, write telemetry rows, and serialize simulation checkpoints.

$(SIGNATURES)
"""
function advance_step_diagnostics!(
    state::SimulationState,
    coords::GridCoordinates,
    cfg::SimulationConfig,
    ws::SimulationWorkspaces;
    output_path::String,
    telemetry_io=nothing,
    dt_aphimax_step_max::Float64=0.0,
    n_flips_last::Int=0,
    n_flips_step_total::Int=0,
    dt_reduced_by_maxDT::Bool=false,
    dt_next::Float64=state.dt,
    timestep_begin=nothing,
    progress_bar=nothing,
)
    timestep = state.timestep
    n_steps_val = cfg.time.n_steps
    should_save_snapshot = _will_save_snapshot_this_step(timestep, cfg)

    need_telemetry = (
        telemetry_io !== nothing && (
            (cfg.output.telemetrystep > 0 && timestep % cfg.output.telemetrystep == 0) ||
            timestep == n_steps_val
        )
    )

    core_diag_active =
        cfg.coreformation.percolation_active ||
        cfg.coreformation.settling_active ||
        cfg.metal_partition.active
    if (core_diag_active && state.markers.Xfe_bulk !== nothing) &&
        (need_telemetry || should_save_snapshot || cfg.hydrothermal.active)
        solid_share_m = dry_solid_shares(state.markers, coords; cfg.geometry.spherical_flow)
        rock_share_m = if solid_share_m === nothing
            nothing
        else
            (; spherical_metric, spherical_flow) = cfg.geometry
            rock_shares(state.markers.core, coords; spherical_metric, spherical_flow)
        end
        core_budgets = compute_core_volatile_budgets(
            state.markers.xm,
            state.markers.ym,
            state.markers.tm,
            state.markers.Xfe_bulk,
            state.markers.Xfe_H_m,
            state.markers.Xfe_C_m,
            state.markers.Xfe_N_m,
            state.markers.Xfe_S_m,
            length(state.markers);
            coords=coords,
            solid_share_m=solid_share_m,
            rock_share_m=rock_share_m,
            w3d_m=state.markers.w3d_m,
            xcenter=state.accumulators.xcenter,
            ycenter=state.accumulators.ycenter,
            rplanet=state.accumulators.rplanet,
            rho_metal=cfg.coreformation.rho_metal,
            core_radius_fraction=cfg.metal_partition.core_radius_fraction,
            phi_core_threshold=cfg.metal_partition.phi_core_threshold,
        )
        if cfg.metal_partition.active
            state.accumulators.core_budgets = core_budgets
        end
        state.accumulators.rcore =
            if core_budgets !== nothing && core_budgets.V_core_total > 0.0
                cbrt(3.0 * core_budgets.V_core_total / (4.0 * π))
            else
                0.0
            end
    end

    if need_telemetry
        core_radius_current = state.accumulators.rcore
        tk2 = state.grids.tk2
        phi_max, phi_mean = telemetry_porosity(state.markers, state.grids.PHI)
        Fm = state.markers.Fm
        M_vent_all = (
            state.accumulators.M_vent_H2O_total +
            state.accumulators.M_vent_C_total +
            state.accumulators.M_vent_N_total +
            state.accumulators.M_vent_S_total
        )
        stream_telemetry_row!(
            telemetry_io,
            timestep,
            s_to_Ma(state.timesum; yearlength=cfg.time.yearlength),
            state.dt / cfg.time.yearlength,
            state.accumulators.rplanet,
            core_radius_current,
            maximum(tk2),
            sum(tk2) / length(tk2),
            phi_max,
            phi_mean,
            M_vent_all,
            state.accumulators.M_vent_H2O_total,
            state.accumulators.M_atm_total,
            state.accumulators.M_escaped_total,
            Fm !== nothing ? maximum(Fm) : 0.0,
            Fm !== nothing ? (sum(Fm) / length(Fm)) : 0.0,
            dt_aphimax_step_max,
            n_flips_last,
            n_flips_step_total;
            M_vent_pore=state.accumulators.M_vent_total,
            water_budget=state.accumulators.water_budget,
        )
    end

    if should_save_snapshot
        if cfg.phase_tracking.active &&
            cfg.phase_tracking.track_regional_modes &&
            state.markers.Xfe_bulk !== nothing
            state.accumulators.regional_mineral_modes = compute_regional_mineral_modes(
                state.markers.xm,
                state.markers.ym,
                state.markers.tm,
                state.markers.tkm,
                state.markers.Xfe_bulk,
                state.markers.Xfe_S_m,
                state.markers.Xfe_C_m,
                state.markers.Xfe_N_m,
                length(state.markers);
                coords=coords,
                solid_share_m=dry_solid_shares(
                    state.markers, coords; cfg.geometry.spherical_flow
                ),
                w3d_m=state.markers.w3d_m,
                cfg=cfg.phase_tracking,
                xcenter=state.accumulators.xcenter,
                ycenter=state.accumulators.ycenter,
                rplanet=state.accumulators.rplanet,
                rho_metal=cfg.coreformation.rho_metal,
            )
        end
        save_state(
            output_path,
            state,
            coords,
            cfg;
            dt_reduced_by_maxDT=dt_reduced_by_maxDT,
            dt_post_step=(dt_reduced_by_maxDT ? dt_next : state.dt),
        )
    end

    maxT = maximum(state.grids.tk2)
    marknum = length(state.markers)
    if timestep_begin !== nothing
        duration_str = Dates.canonicalize(
            Dates.CompoundPeriod(Dates.now() - timestep_begin)
        )
        @info "timestep $timestep computed in $duration_str"
    else
        @info "timestep $timestep computed"
    end
    @info "total time = $(s_to_Ma(state.timesum; yearlength=cfg.time.yearlength)) Ma"
    @info "markers in use = $marknum"
    @info "max T = $maxT K"

    if progress_bar !== nothing
        endtime_val = cfg.time.endtime * cfg.time.yearlength
        showvals =
            () -> [
                (:timestep, timestep),
                (:markers, marknum),
                (:maxT_K, maxT),
                (:dt_s, state.dt),
                (:timesum_Ma, s_to_Ma(state.timesum; yearlength=cfg.time.yearlength)),
                (
                    :to_go_Ma,
                    s_to_Ma(endtime_val - state.timesum; yearlength=cfg.time.yearlength),
                ),
            ]
        next!(progress_bar; showvalues=showvals)
    end

    return nothing
end

"""
    _aggregate_aqueous_markers(markers, idxs, path_length_m, T_melt_K) -> NamedTuple

Compute 3-D volume-weighted aqueous geochemical summaries over the selected rock marker
indices `idxs`.

# Arguments
- `markers::MarkerArrays`: Marker container.
- `idxs::AbstractVector{Int}`: Rock marker indices included in the aggregate.
- `path_length_m::Float64`: Reaction-zone path length [m] (`> 0`).
- `T_melt_K::Float64`: Effective liquidus temperature [K] (`> 0`).

# Returns
- `NamedTuple`: `(; n_rock_markers, T_mean_K, phi_mean, liquid_fraction, XW_mean, WR_flux_mean_m, WR_mass_mean, f_ox, V_Fe_nS)`.
"""
function _aggregate_aqueous_markers(
    markers::MarkerArrays,
    idxs::AbstractVector{Int},
    path_length_m::Float64,
    T_melt_K::Float64,
)
    n_sel = length(idxs)
    if n_sel == 0
        return (;
            n_rock_markers=0,
            T_mean_K=NaN,
            phi_mean=NaN,
            liquid_fraction=NaN,
            XW_mean=NaN,
            WR_flux_mean_m=NaN,
            WR_mass_mean=NaN,
            f_ox=NaN,
            V_Fe_nS=NaN,
        )
    end

    w3d = markers.core.w3d_m
    tkm = markers.core.tkm
    phim = markers.core.phim
    xw = markers.core.XWsolidm
    wr_vec = water_rock_flux_length(markers, false)
    has_redox = haskey(markers.groups, :redox)
    redox = has_redox ? markers.groups.redox : nothing

    w_all = 0.0
    w_liq = 0.0
    w_t = 0.0
    w_phi = 0.0
    w_xw = 0.0
    w_wr = 0.0
    t_sum = 0.0
    phi_sum = 0.0
    xw_sum = 0.0
    wr_sum = 0.0
    co2_sum = 0.0
    cgas_sum = 0.0
    fe0_sum = 0.0
    fe2_sum = 0.0
    fe3_sum = 0.0

    @inbounds for m in idxs
        wm_raw = w3d[m]
        wm = (isfinite(wm_raw) && wm_raw > 0.0) ? wm_raw : 1.0
        w_all += wm
        Tm = tkm[m]
        pm = phim[m]
        xm_w = xw[m]
        if isfinite(Tm)
            w_t += wm
            t_sum += wm * Tm
        end
        if isfinite(pm)
            w_phi += wm
            phi_sum += wm * pm
        end
        if isfinite(xm_w)
            w_xw += wm
            xw_sum += wm * xm_w
        end
        if wr_vec !== nothing
            wrm = wr_vec[m]
            if isfinite(wrm)
                w_wr += wm
                wr_sum += wm * wrm
            end
        end
        if isfinite(pm) && 0.0 < pm < 1.0 && isfinite(Tm) && Tm > T_melt_K
            w_liq += wm
        end
        if redox !== nothing
            c_co2 = redox.nCO2_m[m]
            c_co = redox.nCO_m[m]
            c_ch4 = redox.nCH4_m[m]
            if isfinite(c_co2) && isfinite(c_co) && isfinite(c_ch4)
                c_tot = max(0.0, c_co2) + max(0.0, c_co) + max(0.0, c_ch4)
                co2_sum += wm * max(0.0, c_co2)
                cgas_sum += wm * c_tot
            end
            f0 = redox.nFe0_m[m]
            f2 = redox.nFe2_m[m]
            f3 = redox.nFe3_m[m]
            if isfinite(f0) && isfinite(f2) && isfinite(f3)
                fe0_sum += wm * max(0.0, f0)
                fe2_sum += wm * max(0.0, f2)
                fe3_sum += wm * max(0.0, f3)
            end
        end
    end

    T_mean_K = w_t > 0.0 ? (t_sum / w_t) : NaN
    phi_mean = w_phi > 0.0 ? (phi_sum / w_phi) : NaN
    XW_mean = w_xw > 0.0 ? (xw_sum / w_xw) : NaN
    WR_flux_mean_m = (wr_vec !== nothing && w_wr > 0.0) ? (wr_sum / w_wr) : NaN
    WR_mass_mean = isfinite(WR_flux_mean_m) ? (WR_flux_mean_m / path_length_m) : NaN
    liquid_fraction = w_liq / w_all
    f_ox = cgas_sum > 0.0 ? (co2_sum / cgas_sum) : NaN
    V_Fe_nS = if (fe0_sum + fe2_sum + fe3_sum) > 0.0
        # V_Fe_nS depends only on non-sulfide Fe pools (nFe_sulfide = 0.0)
        compute_marker_nonsulfide_iron_redox(fe0_sum, fe2_sum, fe3_sum, 0.0).V_Fe_nS
    else
        NaN
    end

    return (;
        n_rock_markers=n_sel,
        T_mean_K,
        phi_mean,
        liquid_fraction,
        XW_mean,
        WR_flux_mean_m,
        WR_mass_mean,
        f_ox,
        V_Fe_nS,
    )
end

"""
    summarize_marker_aqueous_state(markers, coords; r_planet_m, r_bin_frac=(0.0, 1.0), path_length_m=1.0e3, T_melt_K=273.0, xcenter=coords.xcenter, ycenter=coords.ycenter) -> NamedTuple

Summarize 3-D volume-weighted aqueous, thermal, hydration, water-rock flux, and redox
diagnostics over rock markers (`1 <= tm <= 2`) inside concentric radial shell `r_bin_frac`.

Shell boundaries use `[r_lo * r_planet_m, r_hi * r_planet_m)` when `r_hi < 1.0` and include
`r_planet_m` when `r_hi == 1.0` so adjacent shells partition `[0, r_planet_m]` without overlap.
All shell averages and `liquid_fraction` weight markers by `markers.core.w3d_m` (falling back
to `1.0` if a marker carries a non-positive or non-finite weight). Returns `n_rock_markers = 0`
with `NaN` numeric summaries when the shell contains no rock markers.

# Arguments
- `markers::MarkerArrays`: Marker arrays from an Erebus snapshot or state.
- `coords::GridCoordinates`: Grid coordinate descriptors.

# Keyword Arguments
- `r_planet_m::Real`: Active planetesimal radius [m] (`> 0`).
- `r_bin_frac::Tuple{Real,Real}`: Normalized radial shell bounds `(r_lo, r_hi)` with `0 <= r_lo < r_hi <= 1` (default: `(0.0, 1.0)`).
- `path_length_m::Real`: Reaction-zone path length [m] (`> 0`, default: `1.0e3`) dividing `WR_flux_m` into mass water-to-rock ratio.
- `T_melt_K::Real`: Effective pore-fluid melting temperature [K] (`> 0`, default: `273.0`).
- `xcenter::Real`, `ycenter::Real`: Planet centre coordinates [m] (defaults: `coords.xcenter`, `coords.ycenter`).

# Returns
- `NamedTuple`: `(; n_rock_markers, T_mean_K, phi_mean, liquid_fraction, XW_mean, WR_flux_mean_m, WR_mass_mean, f_ox, V_Fe_nS)`.

# Throws
- `DomainError`: If `r_planet_m <= 0`, `r_bin_frac` violates `0 <= r_lo < r_hi <= 1`, `path_length_m <= 0`, `T_melt_K <= 0`, or centre coordinates are non-finite.
"""
function summarize_marker_aqueous_state(
    markers::MarkerArrays,
    coords::GridCoordinates;
    r_planet_m::Real,
    r_bin_frac::Tuple{Real,Real}=(0.0, 1.0),
    path_length_m::Real=1.0e3,
    T_melt_K::Real=273.0,
    xcenter::Real=coords.xcenter,
    ycenter::Real=coords.ycenter,
)
    rp = Float64(r_planet_m)
    r_lo = Float64(r_bin_frac[1])
    r_hi = Float64(r_bin_frac[2])
    path_L = Float64(path_length_m)
    Tmelt = Float64(T_melt_K)
    xc = Float64(xcenter)
    yc = Float64(ycenter)

    (isfinite(rp) && rp > 0.0) ||
        throw(DomainError(rp, "r_planet_m must be finite and > 0"))
    (isfinite(r_lo) && isfinite(r_hi) && 0.0 <= r_lo < r_hi <= 1.0) ||
        throw(DomainError(r_bin_frac, "r_bin_frac must satisfy 0 <= r_lo < r_hi <= 1"))
    (isfinite(path_L) && path_L > 0.0) ||
        throw(DomainError(path_L, "path_length_m must be finite and > 0"))
    (isfinite(Tmelt) && Tmelt > 0.0) ||
        throw(DomainError(Tmelt, "T_melt_K must be finite and > 0"))
    (isfinite(xc) && isfinite(yc)) ||
        throw(DomainError((xc, yc), "xcenter and ycenter must be finite"))

    idxs = _select_shell_rock_indices(markers, rp, r_lo, r_hi, xc, yc)
    return _aggregate_aqueous_markers(markers, idxs, path_L, Tmelt)
end

"""
    _select_shell_rock_indices(markers, rp, r_lo, r_hi, xc, yc) -> Vector{Int}

Return indices of rock markers (`1 <= tm <= 2`) inside radial shell `[r_lo * rp, r_hi * rp)`
(inclusive at `r_hi == 1.0`).

# Arguments
- `markers::MarkerArrays`: Marker container.
- `rp::Float64`: Planet radius [m].
- `r_lo::Float64`, `r_hi::Float64`: Normalized shell bounds in `[0, 1]`.
- `xc::Float64`, `yc::Float64`: Planet centre coordinates [m].

# Returns
- `Vector{Int}`: Matching rock marker indices.
"""
function _select_shell_rock_indices(
    markers::MarkerArrays,
    rp::Float64,
    r_lo::Float64,
    r_hi::Float64,
    xc::Float64,
    yc::Float64,
)::Vector{Int}
    r_min = r_lo * rp
    r_max = r_hi * rp
    inclusive_outer = r_hi >= 1.0
    xm = markers.core.xm
    ym = markers.core.ym
    tm = markers.core.tm
    idxs = Int[]
    @inbounds for m in eachindex(xm)
        (1 <= tm[m] <= 2) || continue
        x_m = xm[m]
        y_m = ym[m]
        (isfinite(x_m) && isfinite(y_m)) || continue
        r_m = hypot(x_m - xc, y_m - yc)
        in_shell = inclusive_outer ? (r_min <= r_m <= r_max) : (r_min <= r_m < r_max)
        in_shell && push!(idxs, m)
    end
    return idxs
end

"""
    analyze_snapshot_isotopes(states, coords, cfg; kwargs...) -> NamedTuple
    analyze_snapshot_isotopes(snapshot_paths; cfg=nothing, force_restart_config=false, kwargs...) -> NamedTuple

Extract a radial-shell or Lagrangian marker aqueous history across a sequence of 2-D
`Erebus.jl` snapshots (`SimulationState` objects or JLD2 checkpoint file paths) and evaluate
coupled oxygen, carbon, magnesium, and cation carbonate trajectories via
`run_aqueous_isotope_trajectory`.

When `tracking_mode = :lagrangian` (default), rock markers inside `r_bin_frac` at the first
snapshot are tracked by index across subsequent snapshots (preserving monotone `WR_flux_m`
for fixed parcels); when `tracking_mode = :shell`, markers are re-selected in `r_bin_frac`
at each snapshot and any `WR_cum` decrease exceeding `wr_drop_tol` throws `DomainError`.
Live planet radius and centre come from `state.accumulators` when positive/finite, falling
back to `cfg.geometry.rplanet` and `coords.{xcenter,ycenter}`.

# Arguments
- `states::AbstractVector{<:SimulationState}`: Ordered sequence of simulation states (length `>= 1`).
- `coords::GridCoordinates`: Grid coordinate descriptors.
- `cfg::SimulationConfig`: Active simulation configuration.
- `snapshot_paths::AbstractVector{<:AbstractString}`: Paths to JLD2 checkpoint files (auto-sorted by `(state.timestep, state.timesum)`).

# Keyword Arguments
- `r_bin_frac::Tuple{Real,Real}`: Normalized radial shell `(r_lo, r_hi)` in `[0, 1]` (default: `(0.0, 0.5)`).
- `path_length_m::Real`: Reaction-zone path length [m] (`> 0`, default: `1.0e3`).
- `tracking_mode::Symbol`: `:lagrangian` (default) or `:shell`.
- `wr_drop_tol::Real`: Allowed non-negative `WR_cum` drop tolerance before throwing `DomainError` (default: `1.0e-12`).
- `p_hyd_per_XW::Real`: Dimensionless stoichiometric ratio `n_O,silicate_tot / n_O,water_init` mapping `XW_mean - XW_ref` to closed-box reacted rock/water oxygen ratio `p_hyd` (`>= 0`, default: `1.0`).
- `XW_ref::Union{Nothing,Real}`: Reference initial `XWsolidm` (`nothing` uses snapshot 1 `XW_mean`).
- `oxygen_mode`, `carbon_mode`, `carbon_pair`, `gas_model`, `carbonate_mineral`,
  `carbonate_18O_model`, `mg_model`, `d18O_w0`, `d17O_w0`, `d18O_r0`, `d17O_r0`,
  `d13C_bulk`, `R_O_cell`, `k_ex`, `Mn_Fe_fluid0`, `Mg_Fe_fluid0`, `allow_extrapolation`:
  Forwarded directly to `run_aqueous_isotope_trajectory`.

# Returns
- `NamedTuple`: `(; shell, trajectory)` where `shell` holds `(; times_s, T_K, phi_mean, liquid_fraction, XW_mean, p_hyd, WR_flux_m, WR_cum, f_ox, V_Fe_nS, n_rock_markers)` and `trajectory` is the `NamedTuple` returned by `run_aqueous_isotope_trajectory`.

# Throws
- `ArgumentError`: If `states`/`snapshot_paths` is empty, `tracking_mode` is invalid, `oxygen_mode = :advective` lacks `:water_rock` tracking, or CI carbon modes lack `:redox` gas pools.
- `DomainError`: If timestamps are non-monotonic, a shell has `0` rock markers, `WR_cum` drops beyond `wr_drop_tol`, or parameters violate physical bounds.
"""
function analyze_snapshot_isotopes(
    states::AbstractVector{<:SimulationState},
    coords::GridCoordinates,
    cfg::SimulationConfig;
    r_bin_frac::Tuple{Real,Real}=(0.0, 0.5),
    path_length_m::Real=1.0e3,
    tracking_mode::Symbol=:lagrangian,
    wr_drop_tol::Real=1.0e-12,
    p_hyd_per_XW::Real=1.0,
    XW_ref::Union{Nothing,Real}=nothing,
    oxygen_mode::Symbol=:advective,
    carbon_mode::Symbol=:none,
    carbon_pair::Symbol=:co2_co,
    gas_model::Symbol=:bhattacharjee2026,
    carbonate_mineral::Symbol=:dolomite,
    carbonate_18O_model::Union{Nothing,Symbol}=nothing,
    mg_model::Union{Nothing,Symbol}=nothing,
    d18O_w0::Real=28.1,
    d17O_w0::Real=17.7,
    d18O_r0::Real=-4.2,
    d17O_r0::Real=-7.4,
    d13C_bulk::Union{Nothing,Real}=nothing,
    R_O_cell::Real=1.0,
    k_ex::Real=1.0e-12,
    Mn_Fe_fluid0::Real=1.0,
    Mg_Fe_fluid0::Real=1.0,
    allow_extrapolation::Bool=true,
)
    n = length(states)
    n >= 1 || throw(ArgumentError("states must contain at least 1 snapshot"))
    tracking_mode in (:lagrangian, :shell) || throw(
        ArgumentError(
            "Unknown tracking_mode :$tracking_mode; expected :lagrangian or :shell"
        ),
    )
    r_lo = Float64(r_bin_frac[1])
    r_hi = Float64(r_bin_frac[2])
    path_L = Float64(path_length_m)
    drop_tol = Float64(wr_drop_tol)
    p_scale = Float64(p_hyd_per_XW)
    (isfinite(r_lo) && isfinite(r_hi) && 0.0 <= r_lo < r_hi <= 1.0) ||
        throw(DomainError(r_bin_frac, "r_bin_frac must satisfy 0 <= r_lo < r_hi <= 1"))
    (isfinite(path_L) && path_L > 0.0) ||
        throw(DomainError(path_L, "path_length_m must be finite and > 0"))
    (isfinite(drop_tol) && drop_tol >= 0.0) ||
        throw(DomainError(drop_tol, "wr_drop_tol must be finite and >= 0"))
    (isfinite(p_scale) && p_scale >= 0.0) ||
        throw(DomainError(p_scale, "p_hyd_per_XW must be finite and >= 0"))

    T_melt_K = effective_fluid_melting_temperature(cfg.thermodynamics)
    times_s = Vector{Float64}(undef, n)
    T_K = Vector{Float64}(undef, n)
    phi_mean = Vector{Float64}(undef, n)
    liquid_fraction = Vector{Float64}(undef, n)
    XW_mean = Vector{Float64}(undef, n)
    WR_flux_m = Vector{Float64}(undef, n)
    WR_cum = Vector{Float64}(undef, n)
    f_ox = Vector{Float64}(undef, n)
    V_Fe_nS = Vector{Float64}(undef, n)
    n_rock_markers = Vector{Int}(undef, n)

    lag_idxs = Int[]
    for i in 1:n
        st = states[i]
        times_s[i] = Float64(st.timesum)
        isfinite(times_s[i]) ||
            throw(DomainError(times_s[i], "Snapshot timesum must be finite"))
        if i > 1 && times_s[i] < times_s[i - 1]
            throw(
                DomainError(
                    times_s[i], "Snapshot timesum must be monotonically non-decreasing"
                ),
            )
        end
        rp = if (isfinite(st.accumulators.rplanet) && st.accumulators.rplanet > 0.0)
            st.accumulators.rplanet
        else
            cfg.geometry.rplanet
        end
        xc = isfinite(st.accumulators.xcenter) ? st.accumulators.xcenter : coords.xcenter
        yc = isfinite(st.accumulators.ycenter) ? st.accumulators.ycenter : coords.ycenter

        if tracking_mode === :lagrangian
            if i == 1
                lag_idxs = _select_shell_rock_indices(st.markers, rp, r_lo, r_hi, xc, yc)
            end
            n_m = length(st.markers.core.xm)
            active_idxs = [
                m for m in lag_idxs if m <= n_m && (1 <= st.markers.core.tm[m] <= 2)
            ]
            s = _aggregate_aqueous_markers(st.markers, active_idxs, path_L, T_melt_K)
        else
            s = summarize_marker_aqueous_state(
                st.markers,
                coords;
                r_planet_m=rp,
                r_bin_frac=r_bin_frac,
                path_length_m=path_L,
                T_melt_K=T_melt_K,
                xcenter=xc,
                ycenter=yc,
            )
        end

        s.n_rock_markers > 0 || throw(
            DomainError(
                r_bin_frac,
                "Snapshot $i contains 0 rock markers in radial shell $r_bin_frac",
            ),
        )
        isfinite(s.T_mean_K) || throw(
            DomainError(
                s.T_mean_K,
                "Snapshot $i has non-finite shell-mean temperature in radial shell $r_bin_frac",
            ),
        )
        if (oxygen_mode === :closed_box || carbon_mode === :cm_methanogenesis) &&
            !isfinite(s.XW_mean)
            throw(
                DomainError(
                    s.XW_mean,
                    "Snapshot $i has non-finite shell-mean XWsolidm in radial shell $r_bin_frac",
                ),
            )
        end
        if oxygen_mode === :advective && !isfinite(s.WR_mass_mean)
            throw(
                ArgumentError(
                    "Snapshot $i lacks :water_rock tracking required for oxygen_mode=:advective (enable output.track_water_rock_ratio = true)",
                ),
            )
        end
        T_K[i] = s.T_mean_K
        phi_mean[i] = s.phi_mean
        liquid_fraction[i] = s.liquid_fraction
        XW_mean[i] = s.XW_mean
        WR_flux_m[i] = s.WR_flux_mean_m
        WR_cum[i] = s.WR_mass_mean
        f_ox[i] = s.f_ox
        V_Fe_nS[i] = s.V_Fe_nS
        n_rock_markers[i] = s.n_rock_markers

        if i > 1 &&
            isfinite(WR_cum[i]) &&
            isfinite(WR_cum[i - 1]) &&
            WR_cum[i] < WR_cum[i - 1]
            if (WR_cum[i - 1] - WR_cum[i]) <= drop_tol
                WR_cum[i] = WR_cum[i - 1]
                WR_flux_m[i] = WR_flux_m[i - 1]
            else
                throw(
                    DomainError(
                        WR_cum[i],
                        "WR_cum decreased from $(WR_cum[i - 1]) to $(WR_cum[i]) at snapshot $i (exceeds wr_drop_tol=$drop_tol)",
                    ),
                )
            end
        end
    end

    xw0 = XW_ref === nothing ? XW_mean[1] : Float64(XW_ref)
    isfinite(xw0) || throw(DomainError(xw0, "XW_ref must be finite"))
    p_hyd = [p_scale * max(0.0, XW_mean[i] - xw0) for i in 1:n]
    wr_arg = all(isfinite, WR_cum) ? WR_cum : nothing
    fox_arg = if carbon_mode in (:ci_rayleigh, :ci_reversible)
        all(isfinite, f_ox) || throw(
            ArgumentError(
                "carbon_mode=:$carbon_mode requires finite redox gas carbon pools (:redox group) on all snapshots",
            ),
        )
        f_ox
    else
        all(isfinite, f_ox) ? f_ox : nothing
    end

    trajectory = run_aqueous_isotope_trajectory(
        times_s,
        T_K;
        p_hyd=p_hyd,
        f_ox=fox_arg,
        WR_cum=wr_arg,
        oxygen_mode=oxygen_mode,
        carbon_mode=carbon_mode,
        carbon_pair=carbon_pair,
        gas_model=gas_model,
        carbonate_mineral=carbonate_mineral,
        carbonate_18O_model=carbonate_18O_model,
        mg_model=mg_model,
        d18O_w0=d18O_w0,
        d17O_w0=d17O_w0,
        d18O_r0=d18O_r0,
        d17O_r0=d17O_r0,
        d13C_bulk=d13C_bulk,
        R_O_cell=R_O_cell,
        k_ex=k_ex,
        Mn_Fe_fluid0=Mn_Fe_fluid0,
        Mg_Fe_fluid0=Mg_Fe_fluid0,
        allow_extrapolation=allow_extrapolation,
    )

    shell = (;
        times_s,
        T_K,
        phi_mean,
        liquid_fraction,
        XW_mean,
        p_hyd,
        WR_flux_m,
        WR_cum,
        f_ox,
        V_Fe_nS,
        n_rock_markers,
    )
    return (; shell, trajectory)
end

function analyze_snapshot_isotopes(
    snapshot_paths::AbstractVector{<:AbstractString};
    cfg::Union{Nothing,SimulationConfig}=nothing,
    force_restart_config::Bool=false,
    kwargs...,
)
    isempty(snapshot_paths) &&
        throw(ArgumentError("snapshot_paths must contain at least 1 checkpoint path"))
    loaded = [
        load_simulation_state(p; cfg=cfg, force_restart_config=force_restart_config) for
        p in snapshot_paths
    ]
    sort!(loaded; by=entry -> (entry[1].timestep, entry[1].timesum))
    states = [entry[1] for entry in loaded]
    coords_ref = loaded[1][2]
    cfg_ref = loaded[1][3]
    return analyze_snapshot_isotopes(states, coords_ref, cfg_ref; kwargs...)
end
