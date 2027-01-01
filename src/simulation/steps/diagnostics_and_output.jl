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

`output.snapshot_times` adds snapshots to the periodic ones: the first state at or after each
time, and the last state of the run. Times up to `time.start_time` add none.

# Arguments
- `timestep`: Simulation step counter (`Int`).
- `cfg`: Simulation configuration (`SimulationConfig`).

# Keyword Arguments
- `t_start`, `t_end`: time at the start and at the end of the step [s]. Without them
  `output.snapshot_times` adds nothing.

# Returns
- `Bool`: `true` when a JLD2 snapshot is scheduled for `timestep`.
"""
function _will_save_snapshot_this_step(
    timestep::Int, cfg::SimulationConfig; t_start::Float64=NaN, t_end::Float64=NaN
)::Bool
    out = cfg.output
    if out.mode in (:snapshots, :both)
        out.savematstep > 0 && timestep % out.savematstep == 0 && return true
        any(>(cfg.time.start_time), out.snapshot_times) || return false
        year = cfg.time.yearlength
        # The tolerance absorbs the rounding of a sum of many steps
        passed(t) = t_start < t * year * (1.0 - 1.0e-12) <= t_end
        return any(passed, out.snapshot_times) || _is_last_step(timestep, t_end, cfg)
    end
    return out.mode == :telemetry && out.save_final && (timestep == cfg.time.n_steps)
end

"""
Return whether the run ends after `timestep`, by `time.n_steps` or by `time.endtime`.

$(SIGNATURES)

# Arguments
- `timestep`: Simulation step counter (`Int`).
- `t_end`: time at the end of the step [s]; `NaN` leaves out the limit of time
- `cfg`: Simulation configuration (`SimulationConfig`).

# Returns
- `Bool`
"""
function _is_last_step(timestep::Int, t_end::Float64, cfg::SimulationConfig)::Bool
    return timestep == cfg.time.n_steps || t_end > cfg.time.endtime * cfg.time.yearlength
end

"""
Boiling temperature of pure water at the pressure `P`.

$(SIGNATURES)

Saturation-temperature equation of region 4 of IAPWS-IF97, valid from 611.213 Pa to the
critical pressure of 22.064 MPa. Outside this range the value at the nearer end is returned,
so 647.096 K separates liquid from fluid above the critical pressure.

# Arguments
- `P`: pressure [Pa]

# Returns
- `Float64`: boiling temperature [K]

# Throws
- `DomainError`: if `P` is not finite
"""
function water_boiling_temperature(P::Real)::Float64
    isfinite(P) || throw(DomainError(P, "The pressure must be finite"))
    beta = (clamp(Float64(P), 611.213, 22.064e6) * 1.0e-6)^0.25
    E = beta^2 - 17.073846940092 * beta + 14.915108613530
    F = 1167.0521452767 * beta^2 + 12020.824702470 * beta - 4823.2657361591
    G = -724213.16703206 * beta^2 - 3232555.0322333 * beta + 405113.40542057
    D = 2.0 * G / (-F - sqrt(F^2 - 4.0 * E * G))
    s = 650.17534844798 + D
    return 0.5 * (s - sqrt(s^2 - 4.0 * (-0.23855557567849 + 650.17534844798 * D)))
end

"""
Heat and pore water that flow outward through the sphere of radius `r` around the centre.

$(SIGNATURES)

The sums run over the grid faces between a P node inside `r` and one outside. With
`geometry.spherical_metric` a face stands for a ring of length `2r`, so the heat is that of
the sphere; without it the heat is per metre of depth. `geometry.spherical_flow` sets the same
for the water, as it does for the water of the markers. The flowing water carries
`rhocp_f(T) (T - T_mean)`, with the mean temperature of the sphere as reference, so a net flow
of water at 1 temperature carries no heat. With `thermodynamics.pore_properties = :temperature`
the integral of the heat capacity from `T_mean` to `T` replaces this product. The mass of the water has the density of the pore
water of the markers.

# Arguments
- `g`: grid arrays with the temperature `tk2`, the conductivities `KX`, `KY` and the Darcy
  fluxes `qxD`, `qyD`
- `coords`: grid coordinates
- `cfg`: simulation configuration
- `r`: radius of the sphere [m]
- `xcenter`, `ycenter`: centre of the body [m]

# Returns
- `NamedTuple`: conducted heat `cond` [W], heat `flow` carried by the pore water [W] and pore
  water `water` [kg/s], positive outward

# Throws
- `DomainError`: if `r` is not finite and positive
"""
function sphere_heat_flow(
    g, coords::GridCoordinates, cfg::SimulationConfig, r::Real, xcenter::Real, ycenter::Real
)
    (isfinite(r) && r > 0.0) || throw(DomainError(r, "The radius must be positive"))
    @unpack_coords coords xp yp dx dy
    rhocp_f = fluid_heat_capacity(cfg)
    spherical = cfg.geometry.spherical_metric
    cond = volume = area = area_T = carried = carried_T = 0.0
    dist(i, j) = hypot(xp_val[j] - xcenter, yp_val[i] - ycenter)
    @inbounds for j in 1:(coords.Nx1 - 1), i in 1:(coords.Ny1 - 1)
        inside = dist(i, j) <= r
        for (di, dj, K, q, h, len) in (
            (0, 1, g.KX[i, j], g.qxD[i, j], dx_val, dy_val),
            (1, 0, g.KY[i, j], g.qyD[i, j], dy_val, dx_val),
        )
            i2, j2 = i + di, j + dj
            # Faces between 2 ghost nodes are outside the box
            (di == 0 ? i : j) == 1 && continue
            inside == (dist(i2, j2) <= r) && continue
            x = 0.5 * (xp_val[j] + xp_val[j2]) - xcenter
            y = 0.5 * (yp_val[i] + yp_val[i2]) - ycenter
            ring = 2.0 * hypot(x, y) * len
            A = spherical ? ring : len
            out = inside ? A : -A
            T1, T2 = g.tk2[i, j], g.tk2[i2, j2]
            T = 0.5 * (T1 + T2)
            cond -= out * K * (T2 - T1) / h
            volume += sign(out) * q * (cfg.geometry.spherical_flow ? ring : len)
            area += A
            area_T += A * T
            if rhocp_f isa PoreFilling
                carried += out * q
                carried_T += out * q * pore_heat(rhocp_f, rhocp_f.T_melt, T)
            else
                c = out * q * rhocp_f(T)
                carried += c
                carried_T += c * T
            end
        end
    end
    flow = if area <= 0.0
        0.0
    elseif rhocp_f isa PoreFilling
        carried_T - carried * pore_heat(rhocp_f, rhocp_f.T_melt, area_T / area)
    else
        carried_T - carried * area_T / area
    end
    return (; cond, flow, water=volume * MH₂O / VH₂Oᶠ)
end

"""
Record the highest temperature of the rock markers and the bound water that formed in a step.

$(SIGNATURES)

It reads the change of the hydrated fraction since the start of the step, so it is called once
per accepted step, after the markers have their new temperature and before the start value is
renewed. In a step that moved metal the rock before this move holds the change of the reaction.
It does nothing without `output.track_hydration_temperature`.

# Arguments
- `markers`: marker arrays; the `:hydration_history` group is updated in place
- `rock_before`: rock of the markers before the metal moved, or `nothing`

# Keyword Arguments
- `T_cold`: temperature below which bound water counts as formed cold [K]

# Returns
- `nothing`
"""
function record_hydration_history!(
    markers::MarkerArrays,
    rock_before::Union{Nothing,RockBeforeExchange}=nothing;
    T_cold::Float64=323.15,
)
    haskey(markers.groups, :hydration_history) || return nothing
    core = markers.core
    reacted = rock_before !== nothing && rock_before.taken ? rock_before : core
    history = markers.groups.hydration_history
    @inbounds for m in eachindex(core.tm)
        core.tm[m] < 3 || continue
        T = core.tkm[m]
        history.T_peak_m[m] = max(history.T_peak_m[m], T)
        formed = reacted.XWsolidm[m] - reacted.XWsolidm0[m]
        formed > 0.0 || continue
        history.X_formed_m[m] += formed
        history.XT_formed_m[m] += formed * T
        T < T_cold && (history.X_formed_cold_m[m] += formed)
    end
    return nothing
end

# Silicate [mol] and volume of metal [m^3] of a marker, both per metre of depth with planar flow.
# With a dry porosity the marker keeps its volume, and `phim` set the amounts at the start.
@inline function _solid_amounts(core, phi_d, m::Int)
    share = phi_d === nothing ? 1.0 : (1.0 - phi_d[m]) / (1.0 - core.phim[m])
    return share * core.n_rock_m[m], share * core.v_metal_m[m]
end

# Silicate and metal of a marker [mol of dry silicate of the same volume].
@inline function _solid_amount(core, phi_d, m::Int)
    silicate, v_metal = _solid_amounts(core, phi_d, m)
    return silicate + v_metal / VDˢ
end

"""
Water, volume and temperature of the rock markers, summed in `n` shells of equal width.

$(SIGNATURES)

The melt belongs to the marker temperatures of `state`. The array `Fm` of the markers does not
follow the change of the temperature in the step.

# Arguments
- `state`: simulation state
- `coords`: grid coordinates
- `cfg`: simulation configuration
- `n`: number of shells between the centre and the planet radius; a marker outside the radius
  counts in the last shell

# Returns
- `NamedTuple` of vectors of length `n`: solids `rock`, silicate and metal as moles of dry
  silicate of the same volume, the silicate `silicate` in them and the melt `melt` of this
  silicate (`NaN` without `melting.active`), bound water `bound`, pore water
  `pore`, `liquid` pore water and pore water above its boiling temperature `boiling` [mol], the
  sum `rock_T` [mol K], solid volume `solid` and total volume `total` [m^3], the volume `metal`
  [m^3] (`NaN` without the metal group), and the highest temperature `T_max` [K] (`-Inf` in an
  empty shell); per metre of depth with planar flow. Without pore water `total` includes the
  empty pores of the dry porosity
"""
function _rock_shell_sums(
    state::SimulationState, coords::GridCoordinates, cfg::SimulationConfig, n::Int
)
    core, acc = state.markers.core, state.accumulators
    @unpack_coords coords xp yp dx dy jmin_p jmax_p imin_p imax_p
    has_metal_arrays = haskey(state.markers.groups, :metal)
    extracted = if haskey(state.markers.groups, :volatiles)
        state.markers.groups.volatiles.F_extract_m
    else
        nothing
    end
    wet = has_pore_water(state.markers)
    phi_d = dry_porosity(state.markers)
    T_ice = effective_fluid_melting_temperature(cfg.thermodynamics)
    shell() = zeros(Float64, n)
    s = (;
        rock=shell(),
        silicate=shell(),
        melt=fill(cfg.melting.active ? 0.0 : NaN, n),
        rock_T=shell(),
        bound=shell(),
        pore=shell(),
        liquid=shell(),
        boiling=shell(),
        solid=shell(),
        total=shell(),
        metal=fill(has_metal_arrays ? 0.0 : NaN, n),
        T_max=fill(-Inf, n),
    )
    @inbounds for m in eachindex(core.tm)
        core.tm[m] < 3 || continue
        x, y, T = core.xm[m], core.ym[m], core.tkm[m]
        r = hypot(x - acc.xcenter, y - acc.ycenter)
        k = clamp(floor(Int, n * r / acc.rplanet) + 1, 1, n)
        silicate, v_metal = _solid_amounts(core, phi_d, m)
        rock, X = silicate + v_metal / VDˢ, core.XWsolidm[m]
        V_solid = solid_rock_volume(silicate, X, v_metal)
        V_pore = wet ? marker_pore_volume(silicate, X, core.phim[m], v_metal) : 0.0
        V_total = phi_d === nothing ? V_solid + V_pore : V_solid / (1.0 - phi_d[m])
        s.rock[k] += rock
        s.silicate[k] += silicate
        if cfg.melting.active
            s.melt[k] += silicate * _marker_melt_fraction(core, extracted, cfg, m)
        end
        s.rock_T[k] += rock * T
        s.bound[k] += silicate * X
        s.solid[k] += V_solid
        s.total[k] += V_total
        s.metal[k] += v_metal
        s.T_max[k] = max(s.T_max[k], T)
        water = V_pore / VH₂Oᶠ
        s.pore[k] += water
        T > T_ice || continue
        # Without the latent heat of ice the pores hold liquid from T_ice on
        cfg.thermodynamics.ice_latent_heat && (
            water *= compute_ice_liquid_fraction(
                T; tmfluidphase=T_ice, dT_ice=cfg.thermodynamics.dT_ice
            )
        )
        s.liquid[k] += water
        i, j, w = fix_weights(
            x,
            y,
            xp_val,
            yp_val,
            dx_val,
            dy_val,
            jmin_p_val,
            jmax_p_val,
            imin_p_val,
            imax_p_val,
        )
        P = dot4(grid_vector(i, j, state.grids.pf), w)
        T > water_boiling_temperature(P) && (s.boiling[k] += water)
    end
    return s
end

# Ratio of 2 sums, NaN when there is nothing to divide by.
_share(a::Real, b::Real) = b > 0.0 ? a / b : NaN

"""
Radial profile of the rock in shells of equal width.

$(SIGNATURES)

# Arguments
- `state`: simulation state
- `coords`: grid coordinates
- `cfg`: simulation configuration

# Keyword Arguments
- `n`: number of shells (default `output.profile_shells`)

# Returns
- `Vector` of `n` `NamedTuple`s from the centre outward: `step`, `time_yr`, outer radius `r_m`
  [m], mean and highest temperature of the solids `T_mean_K`, `T_max_K`, porosity `phi`, hydrated fraction
  `X_bound`, and the shares of the pore water that is liquid (`liquid`) and above its boiling
  temperature (`boiling`), the volume fraction of metal `metal` and the melt fraction of the
  silicate `melt`; `NaN` in an empty shell and where the run has no such quantity

# Throws
- `ArgumentError`: if `n < 1`
"""
function radial_profile(
    state::SimulationState,
    coords::GridCoordinates,
    cfg::SimulationConfig;
    n::Int=cfg.output.profile_shells,
)
    n >= 1 || throw(ArgumentError("The number of shells must be >= 1, got $n"))
    s = _rock_shell_sums(state, coords, cfg, n)
    return map(1:n) do k
        return (;
            step=state.timestep,
            time_yr=state.timesum / cfg.time.yearlength,
            r_m=k * state.accumulators.rplanet / n,
            T_mean_K=_share(s.rock_T[k], s.rock[k]),
            T_max_K=isfinite(s.T_max[k]) ? s.T_max[k] : NaN,
            phi=_share(s.total[k] - s.solid[k], s.total[k]),
            X_bound=_share(s.bound[k], s.silicate[k]),
            liquid=_share(s.liquid[k], s.pore[k]),
            boiling=_share(s.boiling[k], s.pore[k]),
            metal=_share(s.metal[k], s.total[k]),
            melt=_share(s.melt[k], s.silicate[k]),
        )
    end
end

"""
Mass of H, C, N and S in the silicate rock, from the volatile and redox groups of the markers.

$(SIGNATURES)

It counts the same mass of silicate per marker as the degassing of the melt. Carbon includes
the graphite of both groups, and with the redox module CO, CO2 and CH4; H includes the H of
CH4. With `redox.pyrolysis_redox = false` the graphite that organic matter leaves stands in
the volatile group and in no other array. Bound water and
pore water are not part of H; `body.csv` has columns for them.

# Arguments
- `markers`: marker arrays
- `coords`: grid coordinates
- `cfg`: simulation configuration

# Returns
- `NamedTuple` `(; H, C, N, S)` [kg]; `NaN` for what no group follows: all 4 without both
  groups, N and S without the volatile group
"""
function _rock_volatile_masses(
    markers::MarkerArrays, coords::GridCoordinates, cfg::SimulationConfig
)
    core = markers.core
    vols = get(markers.groups, :volatiles, nothing)
    redox = cfg.redox.active ? get(markers.groups, :redox, nothing) : nothing
    metal = haskey(markers.groups, :metal) ? markers.groups.metal.Xfe_bulk : nothing
    H = C = vols === nothing && redox === nothing ? NaN : 0.0
    N = S = vols === nothing ? NaN : 0.0
    area = cfg.materials.rhosolidm[1] * marker_area(coords)
    share = dry_solid_shares(markers, coords; cfg.geometry.spherical_flow)
    @inbounds for m in eachindex(core.tm)
        core.tm[m] < 3 || continue
        mass = area * core.w3d_m[m] * _marker_silicate_fraction(metal, m) * share[m]
        if vols !== nothing
            H += mass * vols.XH2Om[m] * 0.01 * W_H_H2O
            C += mass * vols.XCm[m] * 1.0e-6
            N += mass * vols.XNm[m] * 1.0e-6
            S += mass * vols.XSm[m] * 1.0e-6
            C += mass * vols.X_graphite_m[m]
        end
        if redox !== nothing
            n_CH4 = redox.nCH4_m[m]
            n_C = redox.nC_graphite_m[m] + redox.nCO_m[m] + redox.nCO2_m[m] + n_CH4
            H += mass * 4.0 * n_CH4 * M_H
            C += mass * n_C * M_C
        end
    end
    return (; H, C, N, S)
end

"""
Mass of H, C, N and S in the rock, the metal, the core, the gas and in space.

$(SIGNATURES)

The metal is the whole metal of the body, and the core is its part in markers with at least
`metal_partition.phi_core_threshold` metal, so the core is not added to the metal. The carbon
of the gas includes the graphite that the gas left on the surface.

# Arguments
- `state`: simulation state
- `coords`: grid coordinates
- `cfg`: simulation configuration

# Returns
- `NamedTuple` with the fields `H_rock_kg`, `C_rock_kg`, and so on for `rock`, `metal`, `core`,
  `gas`, `space` and `vented`; `NaN` where the run has no such reservoir
"""
function _element_reservoirs(
    state::SimulationState, coords::GridCoordinates, cfg::SimulationConfig
)
    acc = state.accumulators
    elements = (:H, :C, :N, :S)
    none = (; H=NaN, C=NaN, N=NaN, S=NaN)
    cb = cfg.metal_partition.active ? acc.core_budgets : nothing
    budget(before, after) =
        if cb === nothing
            none
        else
            NamedTuple{elements}(
                map(e -> getproperty(cb, Symbol(before, e, after)), elements)
            )
        end
    ret = cfg.retention
    vents =
        cfg.venting.active &&
        ret.active &&
        ret.venting_drainage_active &&
        any(name -> haskey(state.markers.groups, name), (:volatiles, :redox))
    atm = state.atm
    # An atmosphere keeps its own gas and graphite; without one the escape model has both
    in_gas, in_space, graphite = if atm === nothing
        d = acc.M_atm_species
        d, acc.M_escaped_species, d === nothing ? 0.0 : get(d, :C_graphite, 0.0)
    else
        atm.M_atm, atm.M_escaped, atm.m_graphite
    end
    function species(d, C_solid=0.0)
        d === nothing && return none
        gas = to_element_inventory(SpeciesInventory(d))
        return (; H=gas.H, C=gas.C + C_solid, N=gas.N, S=gas.S)
    end
    reservoirs = (;
        rock=_rock_volatile_masses(state.markers, coords, cfg),
        metal=budget(:M_total_, :_met),
        core=budget(:M_core_, ""),
        gas=species(in_gas, graphite),
        space=species(in_space),
        vented=if vents
            (;
                H=acc.M_vent_H2O_total * W_H_H2O,
                C=acc.M_vent_C_total,
                N=acc.M_vent_N_total,
                S=acc.M_vent_S_total,
            )
        else
            none
        end,
    )
    names = Tuple(Symbol(e, "_", r, "_kg") for r in keys(reservoirs) for e in elements)
    return NamedTuple{names}(
        Tuple(Float64(getproperty(v, e)) for v in values(reservoirs) for e in elements)
    )
end

# Means over the solids of the water to rock length and of the highest temperature, with the
# weight of `T_mean_rock_K`, and over the silicate for the water that formed in it; NaN for what
# the run does not record.
function _marker_means(markers::MarkerArrays)
    core, phi_d = markers.core, dry_porosity(markers)
    rock = findall(<(3), core.tm)
    n = [_solid_amount(core, phi_d, m) for m in rock]
    silicate = [_solid_amounts(core, phi_d, m)[1] for m in rock]
    total(v, weight=n) = v === nothing ? NaN : dot(weight, view(v, rock))
    history(name) =
        if haskey(markers.groups, :hydration_history)
            getproperty(markers.groups.hydration_history, name)
        else
            nothing
        end
    formed = total(history(:X_formed_m), silicate)
    return (;
        water_rock_length_m=_share(total(water_rock_flux_length(markers)), sum(n)),
        T_peak_mean_K=_share(total(history(:T_peak_m)), sum(n)),
        T_formed_mean_K=_share(total(history(:XT_formed_m), silicate), formed),
        formed_cold=_share(total(history(:X_formed_cold_m), silicate), formed),
    )
end

"""
Sums over the whole body for 1 row of `body.csv`.

$(SIGNATURES)

# Arguments
- `state`: simulation state after an accepted step
- `coords`: grid coordinates
- `cfg`: simulation configuration

# Returns
- `NamedTuple`: step and time, temperature, porosity and melt of the rock, bound, pore, liquid and
  vented water with the error of the water budget, decay and reaction heat, heat and water flow
  through the spheres at the radius and at half the radius ([`sphere_heat_flow`](@ref)), the
  hydration history, and H, C, N and S per reservoir. The names carry the units. With planar
  flow the masses of rock and water and the water flows are per metre of depth; with a planar
  heat equation the heats are. `NaN` marks what the run does not follow
"""
function body_diagnostics(
    state::SimulationState, coords::GridCoordinates, cfg::SimulationConfig
)
    acc, g, year = state.accumulators, state.grids, cfg.time.yearlength
    s = map(first, _rock_shell_sums(state, coords, cfg, 1))
    centre = (acc.xcenter, acc.ycenter)
    surface = sphere_heat_flow(g, coords, cfg, acc.rplanet, centre...)
    half = sphere_heat_flow(g, coords, cfg, 0.5 * acc.rplanet, centre...)
    # The heat equation does not use the sources of the nodes at a fixed temperature
    heat(A) = _grid_volume_sum(A, coords, cfg, centre...; fixed=g.fixed_tk)
    return (;
        step=state.timestep,
        time_yr=state.timesum / year,
        dt_yr=state.dt / year,
        rplanet_m=acc.rplanet,
        T_mean_rock_K=_share(s.rock_T, s.rock),
        T_max_rock_K=isfinite(s.T_max) ? s.T_max : NaN,
        phi=_share(s.total - s.solid, s.total),
        melt=_share(s.melt, s.silicate),
        M_rock_kg=s.silicate * MD,
        M_bound_water_kg=s.bound * MH₂O,
        M_pore_water_kg=s.pore * MH₂O,
        M_liquid_water_kg=s.liquid * MH₂O,
        M_boiling_water_kg=s.boiling * MH₂O,
        M_vented_water_kg=acc.water_budget.vented,
        water_budget_error=water_budget_error(acc.water_budget),
        decay_heat_W=heat(g.HR),
        reaction_heat_W=heat(g.DHP),
        conduction_surface_W=surface.cond,
        flow_heat_surface_W=surface.flow,
        water_flow_surface_kg_s=surface.water,
        conduction_half_radius_W=half.cond,
        flow_heat_half_radius_W=half.flow,
        water_flow_half_radius_kg_s=half.water,
        _marker_means(state.markers)...,
        _element_reservoirs(state, coords, cfg)...,
    )
end

# Integral of a P node rate [W/m^3] over the box [W], or per metre of depth in a planar run.
# The nodes of the mask `fixed` do not count.
function _grid_volume_sum(
    A,
    coords::GridCoordinates,
    cfg::SimulationConfig,
    xcenter::Real,
    ycenter::Real;
    fixed=nothing,
)
    @unpack_coords coords xp yp dx dy
    depth(i, j) =
        if cfg.geometry.spherical_metric
            2.0 * hypot(xp_val[j] - xcenter, yp_val[i] - ycenter)
        else
            1.0
        end
    inner = CartesianIndices((2:(coords.Ny1 - 1), 2:(coords.Nx1 - 1)))
    term(I) = fixed !== nothing && fixed[I] ? 0.0 : A[I] * depth(I[1], I[2])
    return dx_val * dy_val * sum(term, inner)
end

# Append rows of equal keys to a CSV file; a new file gets the keys as its header. 12 digits
# keep steps of 1e-5 yr apart at 1 Myr.
function _append_csv_rows(path::AbstractString, rows)
    new = !isfile(path) || filesize(path) == 0
    open(path, "a") do io
        new && println(io, join(keys(first(rows)), ","))
        for row in rows
            println(
                io,
                join(
                    (v isa Integer ? v : round(v; sigdigits=12) for v in values(row)), ","
                ),
            )
        end
    end
    return nothing
end

# Remove the tables of an earlier run in the same folder; a restart keeps and extends them.
function _remove_body_diagnostics(output_path::AbstractString, cfg::SimulationConfig)
    cfg.output.body_diagnostics || return nothing
    for name in ("body.csv", "profile.csv")
        rm(joinpath(output_path, name); force=true)
    end
    return nothing
end

"""
Append the rows of the present step to `body.csv` and `profile.csv`.

$(SIGNATURES)

It does nothing without `output.body_diagnostics`.

# Arguments
- `state`: simulation state after an accepted step
- `coords`: grid coordinates
- `cfg`: simulation configuration
- `output_path`: output folder of the run

# Returns
- `nothing`
"""
function write_body_diagnostics(
    state::SimulationState,
    coords::GridCoordinates,
    cfg::SimulationConfig,
    output_path::AbstractString,
)
    cfg.output.body_diagnostics || return nothing
    body = body_diagnostics(state, coords, cfg)
    _append_csv_rows(joinpath(output_path, "body.csv"), (body,))
    profile = radial_profile(state, coords, cfg)
    _append_csv_rows(joinpath(output_path, "profile.csv"), profile)
    return nothing
end

"""
Evaluate diagnostics, write telemetry rows, and serialize simulation checkpoints.

$(SIGNATURES)

`t_start` is the time at the start of the step [s]. It is the time at the end of the step
before, without a rounding error, so no snapshot time is missed or taken twice.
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
    t_start::Float64=state.timesum - state.dt,
)
    timestep = state.timestep
    n_steps_val = cfg.time.n_steps
    should_save_snapshot = _will_save_snapshot_this_step(
        timestep, cfg; t_start=t_start, t_end=state.timesum
    )

    on_schedule =
        (cfg.output.telemetrystep > 0 && timestep % cfg.output.telemetrystep == 0) ||
        timestep == n_steps_val
    need_telemetry = telemetry_io !== nothing && on_schedule
    need_body =
        cfg.output.body_diagnostics &&
        (on_schedule || _is_last_step(timestep, state.timesum, cfg))

    core_diag_active =
        cfg.coreformation.percolation_active ||
        cfg.coreformation.settling_active ||
        cfg.metal_partition.active
    if (core_diag_active && state.markers.Xfe_bulk !== nothing) &&
        (need_telemetry || need_body || should_save_snapshot || cfg.hydrothermal.active)
        solid_share_m = dry_solid_shares(state.markers, coords; cfg.geometry.spherical_flow)
        (; spherical_metric, spherical_flow) = cfg.geometry
        rock_share_m = rock_shares(
            state.markers.core, coords; spherical_metric, spherical_flow
        )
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
            joint=_joint_solve_summary(ws.joint.records),
        )
    end
    (need_telemetry || telemetry_io === nothing) && empty!(ws.joint.records)

    need_body && write_body_diagnostics(state, coords, cfg, output_path)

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
