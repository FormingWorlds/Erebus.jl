"""
Evaluate the out-of-plane volume weight for marker segregation transport.

$(SIGNATURES)

Parameters
----------
m : Integer
    Marker index.
rmark : Float64
    Radial distance of marker from planet center [m].
dr_min : Float64
    Minimum grid spacing `min(dx, dy)` [m].
spherical_metric : Bool
    Whether 3D spherical shell volume weighting `2 * r` is active.
w3d_m : Union{Nothing,AbstractVector{<:Real}}
    Optional precomputed marker out-of-plane weights [m].

Returns
-------
Float64
    Marker volume weight [m] (or 1.0 when `spherical_metric == false`).
"""
@inline function _marker_segregation_weight(
    m::Integer,
    rmark::Float64,
    dr_min::Float64,
    spherical_metric::Bool,
    w3d_m::Union{Nothing,AbstractVector{<:Real}},
)
    if !spherical_metric
        return 1.0
    elseif w3d_m !== nothing
        return max(Float64(w3d_m[m]), 1.0e-12 * dr_min)
    else
        return 2.0 * max(rmark, 0.5e-12 * dr_min)
    end
end

"""
Compute the volumetric heat released by the flux that a segregation substep moved through a cell.

$(SIGNATURES)

Parameters
----------
drho : Float64
    Density contrast between the sinking phase and the matrix [kg/m^3].
g_acc : Float64
    Gravity magnitude [m/s^2].
flux_w, flux_e, flux_n, flux_s : Float64
    Realised face fluxes of one substep, in the same weighted units as `w_cell`.
dx, dy : Float64
    Cell sizes [m].
w_cell : Float64
    Sum of the marker weights of a full cell. Must be positive.
dt_sub : Float64
    Substep length [s]. Must be positive.

Returns
-------
Float64
    Heat release rate [W/m^3]: the density contrast times gravity times the volume flux density.
"""
@inline function _realised_flux_heating(
    drho::Float64,
    g_acc::Float64,
    flux_w::Float64,
    flux_e::Float64,
    flux_n::Float64,
    flux_s::Float64,
    dx::Float64,
    dy::Float64,
    w_cell::Float64,
    dt_sub::Float64,
)
    volume_flux_x = 0.5 * (abs(flux_w) + abs(flux_e)) * dx / (w_cell * dt_sub)
    volume_flux_y = 0.5 * (abs(flux_n) + abs(flux_s)) * dy / (w_cell * dt_sub)
    return drho * g_acc * hypot(volume_flux_x, volume_flux_y)
end

"""
Evaluate the gravitational acceleration magnitude at cell center `(i, j)`.

$(SIGNATURES)

Parameters
----------
gx : AbstractMatrix{Float64}
    Horizontal gravitational acceleration grid [m/s^2].
gy : AbstractMatrix{Float64}
    Vertical gravitational acceleration grid [m/s^2].
i : Int
    Row index of the physical cell (`1 <= i <= Ny_val`).
j : Int
    Column index of the physical cell (`1 <= j <= Nx_val`).
Ny_val : Int
    Number of physical cells in the vertical direction.
Nx_val : Int
    Number of physical cells in the horizontal direction.

Returns
-------
Float64
    Gravitational acceleration magnitude at cell center [m/s^2].
"""
@inline function _cell_gravity_magnitude(
    gx::AbstractMatrix{Float64},
    gy::AbstractMatrix{Float64},
    i::Int,
    j::Int,
    Ny_val::Int,
    Nx_val::Int,
)
    if size(gx, 1) >= Ny_val + 1 &&
        size(gx, 2) >= Nx_val + 1 &&
        size(gy, 1) >= Ny_val + 1 &&
        size(gy, 2) >= Nx_val + 1
        @inbounds gx_c = 0.5 * (gx[i + 1, j] + gx[i + 1, j + 1])
        @inbounds gy_c = 0.5 * (gy[i, j + 1] + gy[i + 1, j + 1])
        return hypot(gx_c, gy_c)
    else
        @inbounds return hypot(gx[i, j], gy[i, j])
    end
end

"""
Evaluate the gravitational acceleration components at East-West cell face `(i, j)`.

$(SIGNATURES)

Parameters
----------
gx : AbstractMatrix{Float64}
    Horizontal gravitational acceleration grid [m/s^2].
gy : AbstractMatrix{Float64}
    Vertical gravitational acceleration grid [m/s^2].
i : Int
    Row index of the physical cell (`1 <= i <= Ny_val`).
j : Int
    Column index of the physical cell (`1 <= j <= Nx_val - 1`).
Ny_val : Int
    Number of physical cells in the vertical direction.
Nx_val : Int
    Number of physical cells in the horizontal direction.

Returns
-------
Tuple{Float64,Float64}
    Tuple `(gx_f, gy_f)` of gravitational acceleration components at the East-West face [m/s^2].
"""
@inline function _face_gravity_ew(
    gx::AbstractMatrix{Float64},
    gy::AbstractMatrix{Float64},
    i::Int,
    j::Int,
    Ny_val::Int,
    Nx_val::Int,
)
    if size(gx, 1) >= Ny_val + 1 &&
        size(gx, 2) >= Nx_val + 1 &&
        size(gy, 1) >= Ny_val + 1 &&
        size(gy, 2) >= Nx_val + 1
        @inbounds gx_f = gx[i + 1, j + 1]
        j_p2 = min(size(gy, 2), j + 2)
        @inbounds gy_f =
            0.25 * (gy[i, j + 1] + gy[i, j_p2] + gy[i + 1, j + 1] + gy[i + 1, j_p2])
        return (gx_f, gy_f)
    else
        @inbounds gx_f = gx[i, j]
        j_next = min(size(gy, 2), j + 1)
        i_next = min(size(gy, 1), i + 1)
        @inbounds gy_f =
            0.25 * (gy[i, j] + gy[i, j_next] + gy[i_next, j] + gy[i_next, j_next])
        return (gx_f, gy_f)
    end
end

"""
Evaluate the gravitational acceleration components at North-South cell face `(i, j)`.

$(SIGNATURES)

Parameters
----------
gx : AbstractMatrix{Float64}
    Horizontal gravitational acceleration grid [m/s^2].
gy : AbstractMatrix{Float64}
    Vertical gravitational acceleration grid [m/s^2].
i : Int
    Row index of the physical cell (`1 <= i <= Ny_val - 1`).
j : Int
    Column index of the physical cell (`1 <= j <= Nx_val`).
Ny_val : Int
    Number of physical cells in the vertical direction.
Nx_val : Int
    Number of physical cells in the horizontal direction.

Returns
-------
Tuple{Float64,Float64}
    Tuple `(gx_f, gy_f)` of gravitational acceleration components at the North-South face [m/s^2].
"""
@inline function _face_gravity_ns(
    gx::AbstractMatrix{Float64},
    gy::AbstractMatrix{Float64},
    i::Int,
    j::Int,
    Ny_val::Int,
    Nx_val::Int,
)
    if size(gx, 1) >= Ny_val + 1 &&
        size(gx, 2) >= Nx_val + 1 &&
        size(gy, 1) >= Ny_val + 1 &&
        size(gy, 2) >= Nx_val + 1
        @inbounds gy_f = gy[i + 1, j + 1]
        i_p2 = min(size(gx, 1), i + 2)
        @inbounds gx_f =
            0.25 * (gx[i + 1, j] + gx[i + 1, j + 1] + gx[i_p2, j] + gx[i_p2, j + 1])
        return (gx_f, gy_f)
    else
        @inbounds gy_f = gy[i, j]
        i_next = min(size(gx, 1), i + 1)
        j_next = min(size(gx, 2), j + 1)
        @inbounds gx_f =
            0.25 * (gx[i, j] + gx[i, j_next] + gx[i_next, j] + gx[i_next, j_next])
        return (gx_f, gy_f)
    end
end

"""
Accumulate a cell volumetric heat source contribution onto the P-node thermal grid.

$(SIGNATURES)

Parameters
----------
Q_grid : AbstractMatrix{Float64}
    Target volumetric heat source grid [W/m^3].
i : Int
    Row index of the physical cell (`1 <= i <= Ny_val`).
j : Int
    Column index of the physical cell (`1 <= j <= Nx_val`).
Ny_val : Int
    Number of physical cells in the vertical direction.
Nx_val : Int
    Number of physical cells in the horizontal direction.
val : Float64
    Volumetric heat source increment [W/m^3].

Returns
-------
Nothing
    Mutates `Q_grid` in place.
"""
@inline function _add_cell_source_to_p_grid!(
    Q_grid::AbstractMatrix{Float64}, i::Int, j::Int, Ny_val::Int, Nx_val::Int, val::Float64
)
    nr, nc = size(Q_grid)
    if nr >= Ny_val + 1 && nc >= Nx_val + 1
        if 1 <= i < Ny_val && 1 <= j < Nx_val
            @inbounds Q_grid[i + 1, j + 1] += val
        end
    elseif i <= nr && j <= nc
        @inbounds Q_grid[i, j] += val
    end
    return nothing
end

@inline function _empty_metal_segregation_result()
    return (;
        max_v_seg=0.0,
        max_v_char=0.0,
        n_subcycles=0,
        dt_sub=0.0,
        total_dissipation_energy=0.0,
        total_sensible_energy=0.0,
        raw_conservation_rel_error=0.0,
    )
end

"""
Evaluate absolute characteristic derivative |dq/dphi| of hindered Stokes settling flux.

$(SIGNATURES)
"""
@inline function _settling_flux_derivative_abs(
    phi::Float64, v0_f::Float64, hindered_exponent::Float64, phi_pack::Float64
)::Float64
    if v0_f <= 0.0 || phi_pack <= 0.0 || phi < 0.0 || phi > phi_pack
        return 0.0
    end
    if iszero(hindered_exponent)
        return phi < phi_pack ? v0_f : 0.0
    end
    u = phi / phi_pack
    if 0.0 < hindered_exponent < 1.0
        u = min(u, 1.0 - 1.0e-7)
    elseif phi >= phi_pack
        return isapprox(hindered_exponent, 1.0; atol=1.0e-12) ? v0_f : 0.0
    end
    one_minus = max(1.0 - u, 0.0)
    return v0_f *
           (one_minus^(hindered_exponent - 1.0)) *
           abs(1.0 - (hindered_exponent + 1.0) * u)
end

"""
Compute maximum characteristic wave speed of the hindered-settling Riemann fan on [phi_D, phi_R].

$(SIGNATURES)
"""
@inline function _godunov_settling_wave_speed(
    phi_D::Float64,
    phi_R::Float64,
    v0_f::Float64,
    hindered_exponent::Float64,
    phi_pack::Float64,
)::Float64
    if v0_f <= 0.0 || phi_pack <= 0.0
        return 0.0
    end
    pa = clamp(min(phi_D, phi_R), 0.0, phi_pack)
    pb = clamp(max(phi_D, phi_R), 0.0, phi_pack)
    # Clamping near phi_pack avoids singular (1 - u)^(m - 1) if 0 < m < 1
    if 0.0 < hindered_exponent < 1.0
        cap = phi_pack * (1.0 - 1.0e-7)
        pa = min(pa, cap)
        pb = min(pb, cap)
    end
    wmax = max(
        _settling_flux_derivative_abs(pa, v0_f, hindered_exponent, phi_pack),
        _settling_flux_derivative_abs(pb, v0_f, hindered_exponent, phi_pack),
    )
    if hindered_exponent > 1.0
        phi_inflect = 2.0 * phi_pack / (hindered_exponent + 1.0)
        if pa < phi_inflect < pb
            wmax = max(
                wmax,
                _settling_flux_derivative_abs(
                    phi_inflect, v0_f, hindered_exponent, phi_pack
                ),
            )
        end
    end
    return wmax
end

"""
Return characteristic percolation wave speed |dq_perc/dphi_m| for mobile metal [m/s].

$(SIGNATURES)
"""
@inline function _percolation_wave_speed(
    phi_m::Float64, v_perc::Float64, cfg_core::CoreFormationConfig
)::Float64
    v_perc <= 0.0 && return 0.0
    phi_perm = min(clamp(phi_m, 0.0, 1.0), 1.0 - 1.0e-7)
    phi_mob_p = phi_perm - cfg_core.phi_crit_perc
    phi_mob_p <= 0.0 && return 0.0
    phi_mob_eff = 0.0 < cfg_core.perm_exponent < 1.0 ? max(phi_mob_p, 1.0e-7) : phi_mob_p
    return v_perc *
           phi_perm *
           (cfg_core.perm_exponent / phi_mob_eff + 2.0 / (1.0 - phi_mob_p))
end

"""
Compute exact 1-D Godunov flux for hindered Stokes settling q(phi) = v0 * phi * (1 - phi / phi_pack)^m.

$(SIGNATURES)
"""
@inline function _godunov_settling_flux(
    phi_D::Float64,
    phi_R::Float64,
    v0_f::Float64,
    hindered_exponent::Float64,
    phi_pack::Float64,
)::Float64
    if v0_f <= 0.0 || phi_pack <= 0.0
        return 0.0
    end
    pd = clamp(phi_D, 0.0, phi_pack)
    pr = clamp(phi_R, 0.0, phi_pack)
    q_d = if (pd <= 0.0 || pd >= phi_pack)
        0.0
    else
        v0_f * pd * (1.0 - pd / phi_pack)^hindered_exponent
    end
    q_r = if (pr <= 0.0 || pr >= phi_pack)
        0.0
    else
        v0_f * pr * (1.0 - pr / phi_pack)^hindered_exponent
    end
    if pd <= pr
        return min(q_d, q_r)
    end
    q_max = max(q_d, q_r)
    phi_star = phi_pack / (hindered_exponent + 1.0)
    if pr < phi_star < pd && 0.0 < phi_star < phi_pack
        q_star = v0_f * phi_star * (1.0 - phi_star / phi_pack)^hindered_exponent
        q_max = max(q_max, q_star)
    end
    return q_max
end

"""
Return settling regime blend weight (0 in percolation, 1 in magma settling).

$(SIGNATURES)
"""
@inline function _metal_settling_blend_weight(
    F_m::Float64, cfg_core::CoreFormationConfig
)::Float64
    if cfg_core.percolation_active && !cfg_core.settling_active
        return 0.0
    elseif !cfg_core.percolation_active && cfg_core.settling_active
        return 1.0
    else
        return _cubic_hermite_weight(F_m, cfg_core.F_settle_start, cfg_core.F_perc_end)
    end
end

"""
Compute cell segregation velocity, wave speed, and percolation speed with zero allocations.

$(SIGNATURES)
"""
@inline function _metal_cell_regime_speeds(
    phi_m::Float64,
    F_m::Float64,
    drho::Float64,
    g_acc::Float64,
    v0::Float64,
    phi_trap::Float64,
    cfg_core::CoreFormationConfig,
)
    phi_c = clamp(phi_m, 0.0, 1.0)
    v_perc = _percolation_interstitial_velocity(
        phi_c,
        F_m,
        drho,
        g_acc,
        phi_trap;
        percolation_active=cfg_core.percolation_active,
        F_perc_end=cfg_core.F_perc_end,
        phi_crit_perc=cfg_core.phi_crit_perc,
        k_metal_ref=cfg_core.k_metal_ref,
        eta_metal=cfg_core.eta_metal,
        perm_exponent=cfg_core.perm_exponent,
        phi0=cfg_core.phi0,
    )
    v_char_perc = _percolation_wave_speed(phi_c, v_perc, cfg_core)

    v_settle = 0.0
    v_char_settle = 0.0
    if cfg_core.settling_active && F_m >= cfg_core.F_settle_start && phi_c > 0.0 && v0 > 0.0
        m_exp = cfg_core.hindered_exponent
        h = richardson_zaki_hindrance(
            phi_c; hindered_exponent=m_exp, phi_pack=cfg_core.phi_pack
        )
        v_settle = v0 * h
        v_char_settle = _settling_flux_derivative_abs(phi_c, v0, m_exp, cfg_core.phi_pack)
    end

    w_settle = _metal_settling_blend_weight(F_m, cfg_core)
    w_perc = 1.0 - w_settle
    v_seg = w_perc * v_perc + w_settle * v_settle
    v_char = max(v_seg, w_perc * v_char_perc + w_settle * v_char_settle)
    return (; v_seg, v_char, v_perc)
end

"""
Precompute invariant cell fields, trap thresholds, suspension viscosities, and unhindered Stokes speeds.

$(SIGNATURES)
"""
function _precompute_metal_cell_coefficients!(
    phi_trap_cell::Matrix{Float64},
    phi_m_cell::Matrix{Float64},
    F_m_cell::Matrix{Float64},
    T_cell::Matrix{Float64},
    T_star_cell::Matrix{Float64},
    W_cell::Matrix{Float64},
    g_acc_cell::Matrix{Float64},
    drho_cell::Matrix{Float64},
    v_stokes0_cell::Matrix{Float64},
    m_solid_cell::Matrix{Float64},
    M_fe_cell::Matrix{Float64},
    M_fe_S_cell::Matrix{Float64};
    xcenter::Float64,
    ycenter::Float64,
    rplanet::Float64,
    dx_val::Float64,
    dy_val::Float64,
    Nx_val::Int,
    Ny_val::Int,
    g_surf::Float64,
    gx::Union{Nothing,AbstractMatrix{Float64}},
    gy::Union{Nothing,AbstractMatrix{Float64}},
    rho_sil_solid::Float64,
    rho_sil_melt::Float64,
    eta_sil_cold::Float64,
    eta_sil_hot::Float64,
    tmsolidphase::Float64,
    alpha_eta::Float64,
    phi_crit_silicate::Float64,
    eta_melt_silicate::Float64,
    etamax::Float64,
    ETA::Union{Nothing,AbstractMatrix{Float64}},
    track_volatiles::Bool,
    cfg_partition::Union{Nothing,MetalPartitionConfig},
    cfg_core::CoreFormationConfig,
    rock_mix_active::Bool=false,
)
    eta_min_susp = min(0.01, eta_melt_silicate)
    @inbounds for j in 1:Nx_val, i in 1:Ny_val
        w_c = W_cell[i, j]
        if w_c <= 0.0
            continue
        end
        molten_w = phi_m_cell[i, j]
        m_solid_cell[i, j] = max(M_fe_cell[i, j] - molten_w, 0.0)
        phi_m_cell[i, j] = clamp(molten_w / w_c, 0.0, 1.0)
        F_m = clamp(F_m_cell[i, j] / w_c, 0.0, 1.0)
        F_m_cell[i, j] = F_m
        T_c = T_cell[i, j] / w_c
        T_cell[i, j] = T_c
        T_star_cell[i, j] = T_c

        phi_trap_cell[i, j] = effective_metal_trap_fraction(
            F_m,
            cfg_core.phi_residual;
            percolation_active=cfg_core.percolation_active,
            settling_active=cfg_core.settling_active,
            F_settle_start=cfg_core.F_settle_start,
            F_perc_end=cfg_core.F_perc_end,
        )

        xc = (j - 0.5) * dx_val
        yc = (i - 0.5) * dy_val
        rc = distance(xc, yc, xcenter, ycenter)

        g_acc = if gx !== nothing && gy !== nothing
            g_mag = _cell_gravity_magnitude(gx, gy, i, j, Ny_val, Nx_val)
            g_mag > 0.0 ? g_mag : g_surf * min(rc / rplanet, 1.0)
        else
            g_surf * min(rc / rplanet, 1.0)
        end
        g_acc_cell[i, j] = g_acc

        rho_metal_eff = if cfg_core.metal_density_mode !== :constant
            w_S_val = if rock_mix_active
                # The melt that moves has its own sulfur share, not that of all metal
                if molten_w > 0.0
                    sulfur_of_sulfide_volume(M_fe_S_cell[i, j] / molten_w)
                else
                    W_S_EUTECTIC
                end
            elseif track_volatiles &&
                cfg_partition.dynamic_sulfur_density &&
                M_fe_cell[i, j] > 0.0
                clamp((M_fe_S_cell[i, j] / M_fe_cell[i, j]) * 1.0e-6, 0.0, 0.40)
            else
                cfg_core.sulfur_fraction
            end
            compute_liquid_metal_density(
                w_S_val; T=max(T_c, 100.0), law=cfg_core.metal_density_mode
            )
        else
            cfg_core.rho_metal
        end
        rho_sil_eff = (1.0 - F_m) * rho_sil_solid + F_m * rho_sil_melt
        drho = max(rho_metal_eff - rho_sil_eff, 1.0)
        drho_cell[i, j] = drho

        if g_acc > 0.0 &&
            drho > 0.0 &&
            cfg_core.settling_active &&
            F_m >= cfg_core.F_settle_start
            eta_base = if ETA !== nothing && i <= size(ETA, 1) && j <= size(ETA, 2)
                max(ETA[i, j], 1.0e-12)
            else
                max(T_c > tmsolidphase ? eta_sil_hot : eta_sil_cold, 1.0e-12)
            end
            eta_susp = compute_silicate_suspension_viscosity(
                eta_base,
                F_m;
                alpha_eta=alpha_eta,
                phi_crit=phi_crit_silicate,
                eta_melt=eta_melt_silicate,
                etamin=eta_min_susp,
                etamax=etamax,
            )
            r_drop = if cfg_core.droplet_size_mode === :fixed
                cfg_core.droplet_diameter_fixed / 2.0
            elseif cfg_core.droplet_size_mode === :capillary_mean ||
                cfg_core.droplet_size_mode === :bond_mean ||
                cfg_core.droplet_size_mode === :weber_mean
                d_cap = sqrt(
                    cfg_core.We_crit * cfg_core.sigma_metal_silicate /
                    max(drho * g_acc, cfg_core.settling_drhog_floor),
                )
                clamp(d_cap / 2.0, cfg_core.droplet_radius_min, cfg_core.droplet_radius_max)
            else
                v_est = stokes_settling_velocity(
                    cfg_core.droplet_diameter_fixed / 2.0,
                    drho,
                    max(g_acc, cfg_core.g_acc_floor_settling),
                    eta_susp;
                    hadamard_rybczynski=cfg_core.hadamard_rybczynski,
                    eta_metal=cfg_core.eta_metal,
                )
                v_rel = max(v_est, cfg_core.v_rel_floor)
                d_weber = weber_equilibrium_diameter(
                    rho_sil_eff,
                    v_rel,
                    cfg_core.sigma_metal_silicate;
                    We_crit=cfg_core.We_crit,
                )
                clamp(
                    d_weber / 2.0,
                    cfg_core.droplet_radius_min,
                    cfg_core.droplet_radius_max,
                )
            end
            v_stokes0_cell[i, j] = stokes_settling_velocity(
                r_drop,
                drho,
                g_acc,
                eta_susp;
                hadamard_rybczynski=cfg_core.hadamard_rybczynski,
                eta_metal=cfg_core.eta_metal,
            )
        end
    end
    return nothing
end

@inline function _evaluate_metal_face_rate(
    phi_m_D::Float64,
    phi_tot_R::Float64,
    phi_trap_D::Float64,
    F_m_D::Float64,
    v_perc_D::Float64,
    v_seg_D::Float64,
    v_char_D::Float64,
    v0_D::Float64,
    cfg_core::CoreFormationConfig,
)
    phi_mob_D = max(phi_m_D - phi_trap_D, 0.0)
    phi_pack = cfg_core.phi_pack
    if phi_mob_D <= 1.0e-15 || (phi_pack - phi_tot_R) <= 1.0e-12
        return (0.0, 0.0, 0.0)
    end
    w_s_D = _metal_settling_blend_weight(F_m_D, cfg_core)
    q_perc = (1.0 - w_s_D) * v_perc_D * phi_m_D
    m_exp = cfg_core.hindered_exponent
    # Donor unhindered mobility prevents low-viscosity empty receivers from over-draining mush
    q_settle = w_s_D * _godunov_settling_flux(phi_m_D, phi_tot_R, v0_D, m_exp, phi_pack)
    q_tot = q_perc + q_settle
    if q_tot <= 0.0
        return (0.0, 0.0, 0.0)
    end
    v_char_perc_f = (1.0 - w_s_D) * _percolation_wave_speed(phi_m_D, v_perc_D, cfg_core)
    v_char_settle_f =
        w_s_D * _godunov_settling_wave_speed(phi_m_D, phi_tot_R, v0_D, m_exp, phi_pack)
    v_char_f = max(v_seg_D, v_char_D, v_char_perc_f + v_char_settle_f)
    return (q_tot, v_seg_D, v_char_f)
end

"""
Refresh subcycle cell segregation speeds and compute unscaled active-face flux rates.

$(SIGNATURES)
"""
function _compute_metal_subcycle_rates!(
    req_flux_x::Matrix{Float64},
    req_flux_y::Matrix{Float64},
    outflow_tot::Matrix{Float64},
    inflow_tot::Matrix{Float64},
    v_seg_cell::Matrix{Float64},
    v_char_cell::Matrix{Float64},
    v_perc_cell::Matrix{Float64},
    m_fe::Matrix{Float64},
    m_solid_cell::Matrix{Float64},
    W_cell::Matrix{Float64},
    F_m_cell::Matrix{Float64},
    phi_trap_cell::Matrix{Float64};
    v_stokes0_cell::Matrix{Float64},
    drho_cell::Matrix{Float64},
    g_acc_cell::Matrix{Float64},
    cfg_core::CoreFormationConfig,
    gx::Union{Nothing,AbstractMatrix{Float64}},
    gy::Union{Nothing,AbstractMatrix{Float64}},
    xcenter::Float64,
    ycenter::Float64,
    dx_val::Float64,
    dy_val::Float64,
    Nx_val::Int,
    Ny_val::Int,
)
    fill!(outflow_tot, 0.0)
    fill!(inflow_tot, 0.0)
    fill!(req_flux_x, 0.0)
    fill!(req_flux_y, 0.0)

    @inbounds for j in 1:Nx_val, i in 1:Ny_val
        w_c = W_cell[i, j]
        if w_c <= 0.0
            v_seg_cell[i, j] = 0.0
            v_char_cell[i, j] = 0.0
            v_perc_cell[i, j] = 0.0
            continue
        end
        phi_m = clamp((m_fe[i, j] - m_solid_cell[i, j]) / w_c, 0.0, 1.0)
        sp = _metal_cell_regime_speeds(
            phi_m,
            F_m_cell[i, j],
            drho_cell[i, j],
            g_acc_cell[i, j],
            v_stokes0_cell[i, j],
            phi_trap_cell[i, j],
            cfg_core,
        )
        v_seg_cell[i, j] = sp.v_seg
        v_char_cell[i, j] = sp.v_char
        v_perc_cell[i, j] = sp.v_perc
    end

    max_v_active = 0.0
    max_char_active = 0.0

    # East-West active faces
    @inbounds for j in 1:(Nx_val - 1)
        xf = j * dx_val
        for i in 1:Ny_val
            yf = (i - 0.5) * dy_val
            dxf = xf - xcenter
            dyf = yf - ycenter
            rf = sqrt(dxf^2 + dyf^2)
            if rf < 1.0e-3
                continue
            end
            nx = if gx !== nothing && gy !== nothing
                gx_f, gy_f = _face_gravity_ew(gx, gy, i, j, Ny_val, Nx_val)
                g_f = hypot(gx_f, gy_f)
                g_f > 1.0e-10 ? gx_f / g_f : -dxf / rf
            else
                -dxf / rf
            end
            if abs(nx) <= 0.0
                continue
            end
            donor_j = nx > 0.0 ? j : j + 1
            rec_j = nx > 0.0 ? j + 1 : j
            w_donor = W_cell[i, donor_j]
            w_rec = W_cell[i, rec_j]
            if w_donor <= 0.0 || w_rec <= 0.0
                continue
            end
            phi_m_D = clamp(
                (m_fe[i, donor_j] - m_solid_cell[i, donor_j]) / w_donor, 0.0, 1.0
            )
            phi_tot_R = m_fe[i, rec_j] / w_rec
            q_tot, v_f, c_f = _evaluate_metal_face_rate(
                phi_m_D,
                phi_tot_R,
                phi_trap_cell[i, donor_j],
                F_m_cell[i, donor_j],
                v_perc_cell[i, donor_j],
                v_seg_cell[i, donor_j],
                v_char_cell[i, donor_j],
                v_stokes0_cell[i, donor_j],
                cfg_core,
            )
            if q_tot <= 0.0
                continue
            end

            max_v_active = max(max_v_active, v_f)
            max_char_active = max(max_char_active, c_f)
            rate = q_tot * abs(nx) * (w_donor / dx_val)
            r_req = nx > 0.0 ? rate : -rate
            req_flux_x[i, j] = r_req
            if r_req > 0.0
                outflow_tot[i, j] += r_req
                inflow_tot[i, j + 1] += r_req
            else
                outflow_tot[i, j + 1] += -r_req
                inflow_tot[i, j] += -r_req
            end
        end
    end

    # North-South active faces
    @inbounds for i in 1:(Ny_val - 1)
        yf = i * dy_val
        for j in 1:Nx_val
            xf = (j - 0.5) * dx_val
            dxf = xf - xcenter
            dyf = yf - ycenter
            rf = sqrt(dxf^2 + dyf^2)
            if rf < 1.0e-3
                continue
            end
            ny = if gx !== nothing && gy !== nothing
                gx_f, gy_f = _face_gravity_ns(gx, gy, i, j, Ny_val, Nx_val)
                g_f = hypot(gx_f, gy_f)
                g_f > 1.0e-10 ? gy_f / g_f : -dyf / rf
            else
                -dyf / rf
            end
            if abs(ny) <= 0.0
                continue
            end
            donor_i = ny > 0.0 ? i : i + 1
            rec_i = ny > 0.0 ? i + 1 : i
            w_donor = W_cell[donor_i, j]
            w_rec = W_cell[rec_i, j]
            if w_donor <= 0.0 || w_rec <= 0.0
                continue
            end
            phi_m_D = clamp(
                (m_fe[donor_i, j] - m_solid_cell[donor_i, j]) / w_donor, 0.0, 1.0
            )
            phi_tot_R = m_fe[rec_i, j] / w_rec
            q_tot, v_f, c_f = _evaluate_metal_face_rate(
                phi_m_D,
                phi_tot_R,
                phi_trap_cell[donor_i, j],
                F_m_cell[donor_i, j],
                v_perc_cell[donor_i, j],
                v_seg_cell[donor_i, j],
                v_char_cell[donor_i, j],
                v_stokes0_cell[donor_i, j],
                cfg_core,
            )
            if q_tot <= 0.0
                continue
            end

            max_v_active = max(max_v_active, v_f)
            max_char_active = max(max_char_active, c_f)
            rate = q_tot * abs(ny) * (w_donor / dy_val)
            r_req = ny > 0.0 ? rate : -rate
            req_flux_y[i, j] = r_req
            if r_req > 0.0
                outflow_tot[i, j] += r_req
                inflow_tot[i + 1, j] += r_req
            else
                outflow_tot[i + 1, j] += -r_req
                inflow_tot[i, j] += -r_req
            end
        end
    end

    return (; max_v_active, max_char_active)
end

"""
Advect one metal-hosted volatile species using realized metal fluxes and pre-update donor inventories.

$(SIGNATURES)
"""
function _advect_metal_volatile_species!(
    m_fe_sp::Matrix{Float64},
    flux_sp_x::Matrix{Float64},
    flux_sp_y::Matrix{Float64},
    m_fe::Matrix{Float64},
    flux_x::Matrix{Float64},
    flux_y::Matrix{Float64},
    Nx_val::Int,
    Ny_val::Int,
)::Nothing
    @inbounds for j in 1:(Nx_val - 1), i in 1:Ny_val
        fx = flux_x[i, j]
        if iszero(fx)
            flux_sp_x[i, j] = 0.0
        else
            donor_j = fx > 0.0 ? j : j + 1
            m_d = m_fe[i, donor_j]
            flux_sp_x[i, j] = m_d > 0.0 ? fx * (m_fe_sp[i, donor_j] / m_d) : 0.0
        end
    end
    @inbounds for j in 1:Nx_val, i in 1:(Ny_val - 1)
        fy = flux_y[i, j]
        if iszero(fy)
            flux_sp_y[i, j] = 0.0
        else
            donor_i = fy > 0.0 ? i : i + 1
            m_d = m_fe[donor_i, j]
            flux_sp_y[i, j] = m_d > 0.0 ? fy * (m_fe_sp[donor_i, j] / m_d) : 0.0
        end
    end
    @inbounds for j in 1:Nx_val, i in 1:Ny_val
        F_w = (j > 1) ? flux_sp_x[i, j - 1] : 0.0
        F_e = (j < Nx_val) ? flux_sp_x[i, j] : 0.0
        F_n = (i > 1) ? flux_sp_y[i - 1, j] : 0.0
        F_s = (i < Ny_val) ? flux_sp_y[i, j] : 0.0
        m_fe_sp[i, j] += (F_w - F_e + F_n - F_s)
    end
    return nothing
end

"""
Advect one silicate-hosted volatile species via equal-volume counterflow opposite to realized metal fluxes.

$(SIGNATURES)

# Arguments
- `m_sil_sp`: Cell silicate volatile weighted inventory (`Ny_val x Nx_val`), updated in place.
- `flux_sil_x`: Horizontal face silicate volatile flux buffer (`Ny_val x (Nx_val - 1)`).
- `flux_sil_y`: Vertical face silicate volatile flux buffer (`(Ny_val - 1) x Nx_val`).
- `W_cell`: Total cell marker volume weight (`Ny_val x Nx_val`).
- `m_fe`: Pre-substep cell metal volume weight (`Ny_val x Nx_val`).
- `flux_x`: Realized horizontal metal face flux (`Ny_val x (Nx_val - 1)`).
- `flux_y`: Realized vertical metal face flux (`(Ny_val - 1) x Nx_val`).
- `Nx_val`: Number of horizontal cells.
- `Ny_val`: Number of vertical cells.

# Returns
- `Nothing`: Updates `m_sil_sp` in place.
"""
function _advect_silicate_volatile_species!(
    m_sil_sp::Matrix{Float64},
    flux_sil_x::Matrix{Float64},
    flux_sil_y::Matrix{Float64},
    W_cell::Matrix{Float64},
    m_fe::Matrix{Float64},
    flux_x::Matrix{Float64},
    flux_y::Matrix{Float64},
    Nx_val::Int,
    Ny_val::Int,
)::Nothing
    @inbounds for j in 1:(Nx_val - 1), i in 1:Ny_val
        fx = flux_x[i, j]
        if iszero(fx)
            flux_sil_x[i, j] = 0.0
        else
            donor_j = fx > 0.0 ? j + 1 : j
            m_sil_d = W_cell[i, donor_j] - m_fe[i, donor_j]
            flux_sil_x[i, j] =
                m_sil_d > 1.0e-30 ? (-fx) * (m_sil_sp[i, donor_j] / m_sil_d) : 0.0
        end
    end
    @inbounds for j in 1:Nx_val, i in 1:(Ny_val - 1)
        fy = flux_y[i, j]
        if iszero(fy)
            flux_sil_y[i, j] = 0.0
        else
            donor_i = fy > 0.0 ? i + 1 : i
            m_sil_d = W_cell[donor_i, j] - m_fe[donor_i, j]
            flux_sil_y[i, j] =
                m_sil_d > 1.0e-30 ? (-fy) * (m_sil_sp[donor_i, j] / m_sil_d) : 0.0
        end
    end
    @inbounds for j in 1:Nx_val, i in 1:Ny_val
        F_w = (j > 1) ? flux_sil_x[i, j - 1] : 0.0
        F_e = (j < Nx_val) ? flux_sil_x[i, j] : 0.0
        F_n = (i > 1) ? flux_sil_y[i - 1, j] : 0.0
        F_s = (i < Ny_val) ? flux_sil_y[i, j] : 0.0
        m_sil_sp[i, j] = max(0.0, m_sil_sp[i, j] + (F_w - F_e + F_n - F_s))
    end
    return nothing
end

"""
Execute one CFL-bounded subcycle step: limit fluxes, advect metal/volatiles, update counterflow enthalpy, and accumulate dissipation.

$(SIGNATURES)

`W_cell` is the sum of the marker weights of the metal transport and `W_full_cell` the volume of
the rock with its pores in a full cell; the heat per volume of the body uses `W_full_cell`.
"""
function _step_metal_fluxes_and_enthalpy!(
    m_fe::Matrix{Float64},
    m_solid_cell::Matrix{Float64},
    W_cell::Matrix{Float64},
    T_star_cell::Matrix{Float64},
    phi_trap_cell::Matrix{Float64},
    flux_x::Matrix{Float64},
    flux_y::Matrix{Float64},
    outflow_tot::Matrix{Float64},
    inflow_tot::Matrix{Float64},
    alpha_out::Matrix{Float64},
    alpha_in::Matrix{Float64},
    req_flux_x::Matrix{Float64};
    W_full_cell::Matrix{Float64},
    req_flux_y::Matrix{Float64},
    drho_cell::Matrix{Float64},
    g_acc_cell::Matrix{Float64},
    Q_seg_grid::Union{Nothing,AbstractMatrix{Float64}},
    m_fe_H::Matrix{Float64},
    m_fe_C::Matrix{Float64},
    m_fe_N::Matrix{Float64},
    m_fe_S::Matrix{Float64},
    flux_H_x::Matrix{Float64},
    flux_H_y::Matrix{Float64},
    flux_C_x::Matrix{Float64},
    flux_C_y::Matrix{Float64},
    flux_N_x::Matrix{Float64},
    flux_N_y::Matrix{Float64},
    flux_S_x::Matrix{Float64},
    flux_S_y::Matrix{Float64},
    m_sil_H2O::Matrix{Float64},
    m_sil_C::Matrix{Float64},
    m_sil_N::Matrix{Float64},
    m_sil_S::Matrix{Float64},
    m_sil_gr::Matrix{Float64},
    m_sil_nCgr::Matrix{Float64},
    m_sil_XW::Matrix{Float64},
    flux_sil_x::Matrix{Float64},
    flux_sil_y::Matrix{Float64},
    dt_sub_cur::Float64,
    dt::Float64,
    dx_val::Float64,
    dy_val::Float64,
    Nx_val::Int,
    Ny_val::Int,
    phi_pack::Float64,
    rhocp_m::Float64,
    rhocp_s::Float64,
    dissipation_heating::Bool,
    sensible_heat_exchange::Bool,
    track_volatiles::Bool,
    track_sil_volatiles::Bool=false,
    m_melt::Union{Nothing,Matrix{Float64}}=nothing,
)::Float64
    @inbounds for j in 1:Nx_val, i in 1:Ny_val
        outflow_tot[i, j] *= dt_sub_cur
        inflow_tot[i, j] *= dt_sub_cur
        w_c = W_cell[i, j]
        if w_c > 0.0
            phi_m_c = clamp((m_fe[i, j] - m_solid_cell[i, j]) / w_c, 0.0, 1.0)
            m_avail = max(phi_m_c - phi_trap_cell[i, j], 0.0) * w_c
            m_cap = max(phi_pack - m_fe[i, j] / w_c, 0.0) * w_c
            alpha_out[i, j] = if outflow_tot[i, j] > m_avail && m_avail > 0.0
                m_avail / outflow_tot[i, j]
            else
                (outflow_tot[i, j] > m_avail ? 0.0 : 1.0)
            end
            alpha_in[i, j] = if inflow_tot[i, j] > m_cap && m_cap > 0.0
                m_cap / inflow_tot[i, j]
            else
                (inflow_tot[i, j] > m_cap ? 0.0 : 1.0)
            end
        else
            alpha_out[i, j] = 0.0
            alpha_in[i, j] = 0.0
        end
    end

    @inbounds for j in 1:(Nx_val - 1), i in 1:Ny_val
        r_req = req_flux_x[i, j] * dt_sub_cur
        if iszero(r_req)
            flux_x[i, j] = 0.0
        else
            donor_j = r_req > 0.0 ? j : j + 1
            rec_j = r_req > 0.0 ? j + 1 : j
            flux_x[i, j] = r_req * min(alpha_out[i, donor_j], alpha_in[i, rec_j])
        end
    end

    @inbounds for j in 1:Nx_val, i in 1:(Ny_val - 1)
        r_req = req_flux_y[i, j] * dt_sub_cur
        if iszero(r_req)
            flux_y[i, j] = 0.0
        else
            donor_i = r_req > 0.0 ? i : i + 1
            rec_i = r_req > 0.0 ? i + 1 : i
            flux_y[i, j] = r_req * min(alpha_out[donor_i, j], alpha_in[rec_i, j])
        end
    end

    if track_volatiles
        _advect_metal_volatile_species!(
            m_fe_H, flux_H_x, flux_H_y, m_fe, flux_x, flux_y, Nx_val, Ny_val
        )
        _advect_metal_volatile_species!(
            m_fe_C, flux_C_x, flux_C_y, m_fe, flux_x, flux_y, Nx_val, Ny_val
        )
        _advect_metal_volatile_species!(
            m_fe_N, flux_N_x, flux_N_y, m_fe, flux_x, flux_y, Nx_val, Ny_val
        )
        m_melt === nothing || (@. m_melt = m_fe - m_solid_cell)
        _advect_metal_volatile_species!(
            m_fe_S,
            flux_S_x,
            flux_S_y,
            m_melt === nothing ? m_fe : m_melt,
            flux_x,
            flux_y,
            Nx_val,
            Ny_val,
        )
    end

    if track_sil_volatiles
        for m_sil_sp in
            (m_sil_H2O, m_sil_C, m_sil_N, m_sil_S, m_sil_gr, m_sil_nCgr, m_sil_XW)
            isempty(m_sil_sp) && continue
            _advect_silicate_volatile_species!(
                m_sil_sp,
                flux_sil_x,
                flux_sil_y,
                W_cell,
                m_fe,
                flux_x,
                flux_y,
                Nx_val,
                Ny_val,
            )
        end
    end

    # Reuse outflow_tot as per-cell enthalpy delta dE_cell [K*J/m^3 * weight] during exchange
    if sensible_heat_exchange
        fill!(outflow_tot, 0.0)
        @inbounds for j in 1:(Nx_val - 1), i in 1:Ny_val
            fx = flux_x[i, j]
            if !iszero(fx)
                dj = fx > 0.0 ? j : j + 1
                rj = fx > 0.0 ? j + 1 : j
                dV = abs(fx)
                dE = (rhocp_m * T_star_cell[i, dj] - rhocp_s * T_star_cell[i, rj]) * dV
                outflow_tot[i, dj] -= dE
                outflow_tot[i, rj] += dE
            end
        end
        @inbounds for j in 1:Nx_val, i in 1:(Ny_val - 1)
            fy = flux_y[i, j]
            if !iszero(fy)
                di = fy > 0.0 ? i : i + 1
                ri = fy > 0.0 ? i + 1 : i
                dV = abs(fy)
                dE = (rhocp_m * T_star_cell[di, j] - rhocp_s * T_star_cell[ri, j]) * dV
                outflow_tot[di, j] -= dE
                outflow_tot[ri, j] += dE
            end
        end
    end

    sub_diss_energy = 0.0
    @inbounds for j in 1:Nx_val, i in 1:Ny_val
        w_c = W_cell[i, j]
        F_w = (j > 1) ? flux_x[i, j - 1] : 0.0
        F_e = (j < Nx_val) ? flux_x[i, j] : 0.0
        F_n = (i > 1) ? flux_y[i - 1, j] : 0.0
        F_s = (i < Ny_val) ? flux_y[i, j] : 0.0

        if sensible_heat_exchange && w_c > 0.0
            phi_old = clamp(m_fe[i, j] / w_c, 0.0, 1.0)
            C_old = (1.0 - phi_old) * rhocp_s + phi_old * rhocp_m
            E_old = C_old * T_star_cell[i, j]
            m_new = m_fe[i, j] + (F_w - F_e + F_n - F_s)
            phi_new = clamp(m_new / w_c, 0.0, 1.0)
            C_new = (1.0 - phi_new) * rhocp_s + phi_new * rhocp_m
            if C_new > 0.0
                T_star_cell[i, j] = (E_old + outflow_tot[i, j] / w_c) / C_new
            end
            m_fe[i, j] = m_new
        else
            m_fe[i, j] += (F_w - F_e + F_n - F_s)
        end

        if w_c > 0.0 && W_full_cell[i, j] > 0.0 && dissipation_heating
            Q_diss = _realised_flux_heating(
                drho_cell[i, j],
                g_acc_cell[i, j],
                F_w,
                F_e,
                F_n,
                F_s,
                dx_val,
                dy_val,
                W_full_cell[i, j],
                dt_sub_cur,
            )
            sub_diss_energy += Q_diss * (dx_val * dy_val) * dt_sub_cur
            if Q_seg_grid !== nothing
                dQ = Q_diss * (dt_sub_cur / dt)
                _add_cell_source_to_p_grid!(Q_seg_grid, i, j, Ny_val, Nx_val, dQ)
            end
        end
    end

    return sub_diss_energy
end

"""
Fill `W_full_cell` with the volume of rock in each cell, for the heat per volume of the body.

$(SIGNATURES)

A cell with few markers counts as a full cell with the mean ring of its markers. Where markers
share their rock, or crowd in a cell, the volume of the rock itself counts, so that a marker
split in two leaves the volume as it is.

# Arguments
- `W_full_cell`: volume per cell and marker area [m], changed in place; with `counted` it holds
  the sum of the rock volumes of the markers
- `W_geo_cell`: sum of the ring lengths of the markers [m]; with `counted` the number of whole
  markers that the rock fills, the sum of its volumes over the ring lengths [-]
- `M_rock_markers`: number of rock markers of each cell
- `markers_full_cell`: number of markers of a full cell
- `counted`: whether `W_full_cell` holds the rock volumes of the markers

# Returns
- `nothing`
"""
function _fill_cell_volumes!(
    W_full_cell::Matrix{Float64},
    W_geo_cell::Matrix{Float64},
    M_rock_markers::Matrix{Int},
    markers_full_cell::Float64;
    counted::Bool,
)::Nothing
    @inbounds for k in eachindex(W_full_cell)
        W_full_cell[k] = if counted
            whole = W_geo_cell[k]
            whole > 0.0 ? W_full_cell[k] * max(1.0, markers_full_cell / whole) : 0.0
        else
            W_geo_cell[k] * max(1.0, markers_full_cell / max(M_rock_markers[k], 1))
        end
    end
    return nothing
end

"""
Deposit conservative sensible-heat source from converged subcycle T_star_cell onto Q_seg_grid.

$(SIGNATURES)

`W_cell` weights the solid that holds the heat and `W_full_cell` the rock with pores of a full cell.
A cell without rock gets no heat.
"""
function _deposit_metal_sensible_heat!(
    Q_seg_grid::Union{Nothing,AbstractMatrix{Float64}},
    T_star_cell::Matrix{Float64},
    T_cell::Matrix{Float64},
    W_cell::Matrix{Float64},
    M_fe_cell::Matrix{Float64},
    Nx_val::Int,
    Ny_val::Int,
    dx_val::Float64,
    dy_val::Float64,
    dt::Float64;
    W_full_cell::Matrix{Float64},
    rhocp_s::Float64,
    rhocp_m::Float64,
)::Float64
    total_sens = 0.0
    @inbounds for j in 1:Nx_val, i in 1:Ny_val
        w_c = W_cell[i, j]
        if w_c <= 0.0 || W_full_cell[i, j] <= 0.0
            continue
        end
        phi_0 = clamp(M_fe_cell[i, j] / w_c, 0.0, 1.0)
        C_init = (1.0 - phi_0) * rhocp_s + phi_0 * rhocp_m
        Q_sens =
            (w_c / W_full_cell[i, j]) * C_init * (T_star_cell[i, j] - T_cell[i, j]) / dt
        total_sens += Q_sens * (dx_val * dy_val) * dt
        if Q_seg_grid !== nothing && !iszero(Q_sens)
            _add_cell_source_to_p_grid!(Q_seg_grid, i, j, Ny_val, Nx_val, Q_sens)
        end
    end
    return total_sens
end

"""
Sulfur that counts per volume of metal, and the metal density that weights its H, C and N.

$(SIGNATURES)

# Arguments
- `S_ppm`: sulfur of the metal [ppm of its mass]
- `rock_mix_active`: whether the metal is a mix of iron and FeS, whose volumes the flow keeps

# Returns
- `Tuple{Float64,Float64}`: volume of FeS over the volume of the metal [-] and its density
  [kg/m^3]; without a mix `S_ppm` and 1, for metal of 1 density
"""
@inline function _sulfur_and_density(S_ppm::Float64, rock_mix_active::Bool)
    rock_mix_active || return S_ppm, 1.0
    w_S = S_ppm * 1.0e-6
    return sulfide_volume_share(w_S), metal_phase_density(w_S)
end

"""
Sulfur of metal [ppm] from what [`_sulfur_and_density`](@ref) counts per volume of metal.
"""
@inline function _sulfur_ppm(sulfur::Float64, rock_mix_active::Bool)::Float64
    return rock_mix_active ? 1.0e6 * sulfur_of_sulfide_volume(sulfur) : max(0.0, sulfur)
end

"""
Add the FeS of a marker to its cell, that of the melt apart from that of the solid metal.

$(SIGNATURES)

The flow moves the melt with the sulfur that the melt holds, and the solid metal stays.

# Arguments
- `S_melt_cell`, `S_solid_cell`: volume of FeS in the melt and in the solid metal of each cell
- `i`, `j`: cell of the marker
- `sulfide`: volume of FeS in the marker
- `molten_metal`: volume of the molten iron and FeS in the marker
- `T`: temperature [K]
- `w_S`: sulfur over the mass of the metal [-]

# Mutates
- `S_melt_cell[i, j]`, `S_solid_cell[i, j]`

# Returns
- `nothing`
"""
@inline function _add_marker_sulfide!(
    S_melt_cell::Matrix{Float64},
    S_solid_cell::Matrix{Float64},
    i::Int,
    j::Int,
    sulfide::Float64,
    molten_metal::Float64,
    T::Float64,
    w_S::Float64,
)::Nothing
    in_melt = molten_metal * sulfide_volume_share(iron_sulfide_melt(T, w_S).w_S)
    molten = min(in_melt, sulfide)
    S_melt_cell[i, j] += molten
    S_solid_cell[i, j] += sulfide - molten
    return nothing
end

"""
Set the molten volume of the metal of each marker from its temperature and its sulfur.

$(SIGNATURES)

# Arguments
- `Xfem`: molten metal over the volume of metal and dry silicate [-]
- `Xfe_bulk`: metal over the volume of metal and dry silicate [-]
- `Xfe_S_m`: sulfur of the metal [ppm of its mass]
- `tkm`: marker temperatures [K]
- `tm`: marker material types
- `phi_dry`: porosity of the dry rock, or `nothing`; metal in loose rock does not flow
- `dT_metal`: interval in which 1 melting reaction takes place [K]
- `marknum`: number of markers in use

# Mutates
- `Xfem`, 0 where the metal cannot flow

# Returns
- `nothing`
"""
function _melt_metal_mix!(
    Xfem::AbstractVector{Float64},
    Xfe_bulk::AbstractVector{Float64},
    Xfe_S_m::AbstractVector{Float64},
    tkm::AbstractVector{Float64},
    tm::AbstractVector{<:Integer},
    phi_dry::Union{Nothing,AbstractVector{<:Real}},
    dT_metal::Float64,
    marknum::Int,
)::Nothing
    Threads.@threads for m in 1:marknum
        Xfem[m] = if _metal_mobile_marker(tm[m], phi_dry, m)
            w_S = Xfe_S_m[m] * 1.0e-6
            Xfe_bulk[m] * molten_metal_share(w_S, iron_sulfide_melt(tkm[m], w_S; dT_metal))
        else
            0.0
        end
    end
    return nothing
end

"""
Cells whose metal and its H, C, N and S are the same before and after the flow.
"""
function _still_metal_cells(before::Tuple, after::Tuple)::BitMatrix
    return mapreduce((a, b) -> a .== b, (x, y) -> x .& y, before, after)
end

"""
Give the metal of the body back the volume of FeS that it had before the flow.

$(SIGNATURES)

The cells keep the FeS to round-off. A larger difference is a fault of the transport.

# Arguments
- `Xfe_S_m`: sulfur of the metal of each marker [ppm of its mass]
- `Xfe_bulk`: metal over the volume of metal and dry silicate after the flow [-]
- `xm`, `ym`: marker positions [m]
- `tm`: marker material types
- `marknum`: number of markers
- `sulfide`: volume of FeS before the flow, summed with the weights of the markers

# Mutates
- `Xfe_S_m`

# Returns
- `nothing`

# Throws
- `ErrorException`: if the FeS of the body differs by more than 1e-10 of its amount
"""
function _conserve_sulfide!(
    Xfe_S_m::AbstractVector{Float64},
    Xfe_bulk::AbstractVector{Float64},
    xm::AbstractVector{Float64},
    ym::AbstractVector{Float64},
    tm::AbstractVector{<:Integer},
    marknum::Int,
    sulfide::Float64;
    xcenter::Float64,
    ycenter::Float64,
    rplanet::Float64,
    dr_min::Float64,
    spherical_metric::Bool,
    w3d_m::Union{Nothing,AbstractVector{<:Real}},
    phi_dry::Union{Nothing,AbstractVector{<:Real}},
)::Nothing
    function volume_of_sulfide()
        total = 0.0
        @inbounds for m in 1:marknum
            _metal_mobile_marker(tm[m], phi_dry, m) || continue
            r = distance(xm[m], ym[m], xcenter, ycenter)
            r <= rplanet || continue
            w_m = _marker_segregation_weight(m, r, dr_min, spherical_metric, w3d_m)
            total += Xfe_bulk[m] * w_m * sulfide_volume_share(Xfe_S_m[m] * 1.0e-6)
        end
        return total
    end
    moved = volume_of_sulfide()
    abs(moved - sulfide) <= 1.0e-10 * sulfide || error(
        "The metal flow changed the FeS of the body by $(moved / sulfide - 1.0) of its volume",
    )
    (iszero(sulfide) || moved == sulfide) && return nothing
    @inbounds for m in 1:marknum
        _metal_mobile_marker(tm[m], phi_dry, m) || continue
        distance(xm[m], ym[m], xcenter, ycenter) <= rplanet || continue
        share = sulfide_volume_share(Xfe_S_m[m] * 1.0e-6)
        Xfe_S_m[m] = _sulfur_ppm(share * (sulfide / moved), true)
    end
    return nothing
end

"""
Redistribute updated cell metal and volatile inventories back to markers while preserving solid metal.

$(SIGNATURES)

With `rock_mix_active` the metal is iron with FeS, and the sulfur arrays of the cells hold volumes
of FeS. `still_cells` marks the cells without flow, whose markers keep their H, C, N and S.
"""
function _redistribute_metal_markers!(
    Xfe_bulk::AbstractVector{Float64},
    Xfem::AbstractVector{Float64},
    xm::AbstractVector{Float64},
    ym::AbstractVector{Float64},
    tm::AbstractVector{<:Integer},
    marknum::Int,
    m_fe::Matrix{Float64},
    M_fe_cell::Matrix{Float64},
    m_solid_cell::Matrix{Float64},
    cap_cell::Matrix{Float64},
    W_cell::Matrix{Float64},
    cfg_core::CoreFormationConfig;
    Xfe_H_m::Union{Nothing,AbstractVector{Float64}},
    Xfe_C_m::Union{Nothing,AbstractVector{Float64}},
    Xfe_N_m::Union{Nothing,AbstractVector{Float64}},
    Xfe_S_m::Union{Nothing,AbstractVector{Float64}},
    m_fe_H::Matrix{Float64},
    m_fe_C::Matrix{Float64},
    m_fe_N::Matrix{Float64},
    m_fe_S::Matrix{Float64},
    track_volatiles::Bool,
    xcenter::Float64,
    ycenter::Float64,
    rplanet::Float64,
    dx_val::Float64,
    dy_val::Float64,
    Nx_val::Int,
    Ny_val::Int,
    dr_min::Float64,
    spherical_metric::Bool,
    w3d_m::Union{Nothing,AbstractVector{<:Real}},
    phi_dry::Union{Nothing,AbstractVector{<:Real}}=nothing,
    rock_mix_active::Bool=false,
    still_cells::Union{Nothing,AbstractMatrix{Bool}}=nothing,
)::Float64
    phi_dry === nothing ||
        length(phi_dry) >= marknum ||
        throw(DimensionMismatch("length(phi_dry) must be >= marknum ($marknum)"))
    # Iron that formed in the rock can lift a mix above the packing limit, and stays there
    most(X) = rock_mix_active ? max(X, cfg_core.phi_pack) : cfg_core.phi_pack
    initial_sum = 0.0
    initial_sum_H = 0.0
    initial_sum_C = 0.0
    initial_sum_N = 0.0
    initial_sum_S = 0.0
    @inbounds for m in 1:marknum
        if _metal_mobile_marker(tm[m], phi_dry, m)
            rmark = distance(xm[m], ym[m], xcenter, ycenter)
            if rmark <= rplanet
                w_m = _marker_segregation_weight(m, rmark, dr_min, spherical_metric, w3d_m)
                fe_b = Xfe_bulk[m] * w_m
                initial_sum += fe_b
                if track_volatiles
                    sulfur, rho = _sulfur_and_density(Xfe_S_m[m], rock_mix_active)
                    initial_sum_H += fe_b * rho * Xfe_H_m[m]
                    initial_sum_C += fe_b * rho * Xfe_C_m[m]
                    initial_sum_N += fe_b * rho * Xfe_N_m[m]
                    initial_sum_S += fe_b * sulfur
                end
            end
        end
    end

    Threads.@threads for m in 1:marknum
        @inbounds if _metal_mobile_marker(tm[m], phi_dry, m)
            rmark = distance(xm[m], ym[m], xcenter, ycenter)
            if rmark <= rplanet
                j_c = clamp(Int(floor(xm[m] / dx_val)) + 1, 1, Nx_val)
                i_c = clamp(Int(floor(ym[m] / dy_val)) + 1, 1, Ny_val)
                if W_cell[i_c, j_c] > 0.0
                    m_target = m_fe[i_c, j_c]
                    m_init = M_fe_cell[i_c, j_c]
                    dm_cell = m_target - m_init
                    if dm_cell > 0.0
                        c_tot = cap_cell[i_c, j_c]
                        if c_tot > 0.0
                            frac_gain = min(dm_cell / c_tot, 1.0)
                            dX = frac_gain * max(cfg_core.phi_pack - Xfe_bulk[m], 0.0)
                            Xfe_bulk[m] = clamp(Xfe_bulk[m] + dX, 0.0, most(Xfe_bulk[m]))
                        else
                            Xfe_bulk[m] = clamp(Xfe_bulk[m], 0.0, most(Xfe_bulk[m]))
                        end
                    elseif dm_cell < 0.0
                        m_molten_init = max(m_init - m_solid_cell[i_c, j_c], 0.0)
                        if m_molten_init > 0.0
                            frac_loss = clamp(-dm_cell / m_molten_init, 0.0, 1.0)
                            xfem_eff = min(max(Xfem[m], 0.0), Xfe_bulk[m])
                            Xfe_bulk[m] = clamp(
                                Xfe_bulk[m] - frac_loss * xfem_eff, 0.0, most(Xfe_bulk[m])
                            )
                        else
                            Xfe_bulk[m] = clamp(Xfe_bulk[m], 0.0, most(Xfe_bulk[m]))
                        end
                    else
                        Xfe_bulk[m] = clamp(Xfe_bulk[m], 0.0, most(Xfe_bulk[m]))
                    end

                    still = still_cells !== nothing && still_cells[i_c, j_c]
                    if track_volatiles && !still
                        X_new = Xfe_bulk[m]
                        if X_new > 0.0 && m_target > 0.0
                            Xfe_S_m[m] = _sulfur_ppm(
                                m_fe_S[i_c, j_c] / m_target, rock_mix_active
                            )
                            _, rho = _sulfur_and_density(Xfe_S_m[m], rock_mix_active)
                            Xfe_H_m[m] = max(0.0, m_fe_H[i_c, j_c] / m_target) / rho
                            Xfe_C_m[m] = max(0.0, m_fe_C[i_c, j_c] / m_target) / rho
                            Xfe_N_m[m] = max(0.0, m_fe_N[i_c, j_c] / m_target) / rho
                        else
                            Xfe_H_m[m] = 0.0
                            Xfe_C_m[m] = 0.0
                            Xfe_N_m[m] = 0.0
                            Xfe_S_m[m] = 0.0
                        end
                    end
                end
            end
        end
    end

    raw_sum = 0.0
    @inbounds for m in 1:marknum
        if _metal_mobile_marker(tm[m], phi_dry, m)
            rmark = distance(xm[m], ym[m], xcenter, ycenter)
            if rmark <= rplanet
                w_m = _marker_segregation_weight(m, rmark, dr_min, spherical_metric, w3d_m)
                raw_sum += Xfe_bulk[m] * w_m
            end
        end
    end
    raw_conservation_rel_error =
        initial_sum > 0.0 ? abs(raw_sum - initial_sum) / initial_sum : 0.0

    _conserve_weighted_marker_fraction!(
        Xfe_bulk,
        nothing,
        xm,
        ym,
        tm,
        marknum,
        initial_sum,
        initial_sum,
        cfg_core.phi_pack;
        xcenter=xcenter,
        ycenter=ycenter,
        rplanet=rplanet,
        dr_min=dr_min,
        spherical_metric=spherical_metric,
        w3d_m=w3d_m,
        phi_dry=phi_dry,
        above_packing=rock_mix_active,
    )

    rock_mix_active && _conserve_sulfide!(
        Xfe_S_m,
        Xfe_bulk,
        xm,
        ym,
        tm,
        marknum,
        initial_sum_S;
        xcenter=xcenter,
        ycenter=ycenter,
        rplanet=rplanet,
        dr_min=dr_min,
        spherical_metric=spherical_metric,
        w3d_m=w3d_m,
        phi_dry=phi_dry,
    )

    if track_volatiles
        cur_sum_H = 0.0
        cur_sum_C = 0.0
        cur_sum_N = 0.0
        cur_sum_S = 0.0
        @inbounds for m in 1:marknum
            if _metal_mobile_marker(tm[m], phi_dry, m)
                rmark = distance(xm[m], ym[m], xcenter, ycenter)
                if rmark <= rplanet
                    w_m = _marker_segregation_weight(
                        m, rmark, dr_min, spherical_metric, w3d_m
                    )
                    fe_b = Xfe_bulk[m] * w_m
                    sulfur, rho = _sulfur_and_density(Xfe_S_m[m], rock_mix_active)
                    cur_sum_H += fe_b * rho * Xfe_H_m[m]
                    cur_sum_C += fe_b * rho * Xfe_C_m[m]
                    cur_sum_N += fe_b * rho * Xfe_N_m[m]
                    cur_sum_S += fe_b * sulfur
                end
            end
        end
        scale_H =
            (initial_sum_H > 0.0 && cur_sum_H > 0.0) ? (initial_sum_H / cur_sum_H) : 1.0
        scale_C =
            (initial_sum_C > 0.0 && cur_sum_C > 0.0) ? (initial_sum_C / cur_sum_C) : 1.0
        scale_N =
            (initial_sum_N > 0.0 && cur_sum_N > 0.0) ? (initial_sum_N / cur_sum_N) : 1.0
        scale_S = if !rock_mix_active && initial_sum_S > 0.0 && cur_sum_S > 0.0
            initial_sum_S / cur_sum_S
        else
            1.0
        end

        if scale_H != 1.0 || scale_C != 1.0 || scale_N != 1.0 || scale_S != 1.0
            Threads.@threads for m in 1:marknum
                @inbounds if _metal_mobile_marker(tm[m], phi_dry, m)
                    rmark = distance(xm[m], ym[m], xcenter, ycenter)
                    if rmark <= rplanet
                        if scale_H != 1.0
                            Xfe_H_m[m] = clamp(Xfe_H_m[m] * scale_H, 0.0, 1.0e6)
                        end
                        if scale_C != 1.0
                            Xfe_C_m[m] = clamp(Xfe_C_m[m] * scale_C, 0.0, 1.0e6)
                        end
                        if scale_N != 1.0
                            Xfe_N_m[m] = clamp(Xfe_N_m[m] * scale_N, 0.0, 1.0e6)
                        end
                        if scale_S != 1.0
                            Xfe_S_m[m] = clamp(Xfe_S_m[m] * scale_S, 0.0, 1.0e6)
                        end
                    end
                end
            end
        end
    end

    return raw_conservation_rel_error
end

"""
Redistribute one counterflow-advected silicate volatile array onto markers via convex DMP interpolation.

$(SIGNATURES)

# Arguments
- `C_sp`: Marker silicate volatile concentration vector, updated in place.
- `M_init_cell`: Pre-segregation cell silicate volatile weighted sum (`Ny_val x Nx_val`).
- `M_target_cell`: Post-advection cell silicate volatile weighted sum (`Ny_val x Nx_val`).
- `W_cell`: Total cell marker volume weight (`Ny_val x Nx_val`).
- `m_fe`: Post-advection cell metal volume weight (`Ny_val x Nx_val`).
- `Xfe_new`: Post-segregation marker bulk metal fraction vector.
- `xm`: Marker x coordinates [m].
- `ym`: Marker y coordinates [m].
- `tm`: Marker material type indices.
- `marknum`: Number of active markers.

# Keyword Arguments
- `cell_cur`: Scratch cell sum buffer (`Ny_val x Nx_val`).
- `cell_min`: Scratch cell minimum buffer (`Ny_val x Nx_val`).
- `cell_max`: Scratch cell maximum buffer (`Ny_val x Nx_val`).
- `W_sil_new`: Post-segregation cell silicate weight (`Ny_val x Nx_val`).
- `xcenter`, `ycenter`, `rplanet`: Body center coordinates and radius [m].
- `dx_val`, `dy_val`, `dr_min`: Grid cell spacings [m].
- `Nx_val`, `Ny_val`: Physical cell counts.
- `spherical_metric`: Whether 3-D shell weights apply.
- `w3d_m`: Optional marker out-of-plane weights [m].
- `phi_dry`: Optional dry porosity vector [-].

# Returns
- `Nothing`: Updates `C_sp` in place while conserving mass and global extrema.
"""
function _redistribute_silicate_sp_markers!(
    C_sp::AbstractVector{Float64},
    M_init_cell::Matrix{Float64},
    M_target_cell::Matrix{Float64},
    W_cell::Matrix{Float64},
    m_fe::Matrix{Float64},
    Xfe_new::AbstractVector{Float64},
    xm::AbstractVector{Float64},
    ym::AbstractVector{Float64},
    tm::AbstractVector{<:Integer},
    marknum::Int;
    cell_cur::Matrix{Float64},
    cell_min::Matrix{Float64},
    cell_max::Matrix{Float64},
    W_sil_new::Matrix{Float64},
    xcenter::Float64,
    ycenter::Float64,
    rplanet::Float64,
    dx_val::Float64,
    dy_val::Float64,
    Nx_val::Int,
    Ny_val::Int,
    dr_min::Float64,
    spherical_metric::Bool,
    w3d_m::Union{Nothing,AbstractVector{<:Real}},
    phi_dry::Union{Nothing,AbstractVector{<:Real}}=nothing,
)::Nothing
    init_total = sum(M_init_cell)
    init_total <= 0.0 && return nothing
    fill!(cell_cur, 0.0)
    fill!(cell_min, Inf)
    fill!(cell_max, -Inf)
    g_min = Inf
    g_max = -Inf
    W_sil_tot = 0.0

    @inbounds for m in 1:marknum
        _metal_mobile_marker(tm[m], phi_dry, m) || continue
        rmark = distance(xm[m], ym[m], xcenter, ycenter)
        rmark <= rplanet || continue
        j_c = clamp(Int(floor(xm[m] / dx_val)) + 1, 1, Nx_val)
        i_c = clamp(Int(floor(ym[m] / dy_val)) + 1, 1, Ny_val)
        W_cell[i_c, j_c] > 0.0 || continue
        w_m = _marker_segregation_weight(m, rmark, dr_min, spherical_metric, w3d_m)
        w_sil_new = max(0.0, 1.0 - Xfe_new[m]) * w_m
        if w_sil_new <= 1.0e-30
            C_sp[m] = 0.0
            continue
        end
        c_m = max(0.0, C_sp[m])
        C_sp[m] = c_m
        cell_cur[i_c, j_c] += c_m * w_sil_new
        W_sil_tot += w_sil_new
        c_m < cell_min[i_c, j_c] && (cell_min[i_c, j_c] = c_m)
        c_m > cell_max[i_c, j_c] && (cell_max[i_c, j_c] = c_m)
        c_m < g_min && (g_min = c_m)
        c_m > g_max && (g_max = c_m)
    end
    W_sil_tot <= 1.0e-30 && return nothing

    Threads.@threads for m in 1:marknum
        @inbounds begin
            if _metal_mobile_marker(tm[m], phi_dry, m)
                rmark = distance(xm[m], ym[m], xcenter, ycenter)
                if rmark <= rplanet
                    j_c = clamp(Int(floor(xm[m] / dx_val)) + 1, 1, Nx_val)
                    i_c = clamp(Int(floor(ym[m] / dy_val)) + 1, 1, Ny_val)
                    w_m = _marker_segregation_weight(
                        m, rmark, dr_min, spherical_metric, w3d_m
                    )
                    w_sil_new = max(0.0, 1.0 - Xfe_new[m]) * w_m
                    w_sil_c = W_sil_new[i_c, j_c]
                    if W_cell[i_c, j_c] > 0.0 && w_sil_new > 1.0e-30 && w_sil_c > 1.0e-30
                        W_sil_pde = max(0.0, W_cell[i_c, j_c] - m_fe[i_c, j_c])
                        C_new_c = if W_sil_pde > 1.0e-30
                            clamp(M_target_cell[i_c, j_c] / W_sil_pde, g_min, g_max)
                        else
                            0.0
                        end
                        C_cur_c = cell_cur[i_c, j_c] / w_sil_c
                        if C_new_c > C_cur_c
                            c_hi = max(cell_max[i_c, j_c], C_new_c)
                            theta = if c_hi > C_cur_c + 1.0e-30
                                clamp((C_new_c - C_cur_c) / (c_hi - C_cur_c), 0.0, 1.0)
                            else
                                0.0
                            end
                            C_sp[m] += theta * (c_hi - C_sp[m])
                        elseif C_new_c < C_cur_c
                            c_lo = min(cell_min[i_c, j_c], C_new_c)
                            theta = if C_cur_c > c_lo + 1.0e-30
                                clamp((C_cur_c - C_new_c) / (C_cur_c - c_lo), 0.0, 1.0)
                            else
                                0.0
                            end
                            C_sp[m] -= theta * (C_sp[m] - c_lo)
                        end
                    end
                end
            end
        end
    end
    cur_total = 0.0
    @inbounds for m in 1:marknum
        _metal_mobile_marker(tm[m], phi_dry, m) || continue
        rmark = distance(xm[m], ym[m], xcenter, ycenter)
        rmark <= rplanet || continue
        w_m = _marker_segregation_weight(m, rmark, dr_min, spherical_metric, w3d_m)
        w_sil_new = max(0.0, 1.0 - Xfe_new[m]) * w_m
        cur_total += C_sp[m] * w_sil_new
    end

    if cur_total > 0.0 && !isapprox(cur_total, init_total; rtol=1.0e-15, atol=0.0)
        dm = init_total - cur_total
        if dm > 0.0
            ceil_g = max(g_max, init_total / W_sil_tot)
            headroom = ceil_g * W_sil_tot - cur_total
            theta_g = headroom > 1.0e-30 ? clamp(dm / headroom, 0.0, 1.0) : 0.0
            Threads.@threads for m in 1:marknum
                @inbounds if _metal_mobile_marker(tm[m], phi_dry, m)
                    rmark = distance(xm[m], ym[m], xcenter, ycenter)
                    if rmark <= rplanet
                        w_m = _marker_segregation_weight(
                            m, rmark, dr_min, spherical_metric, w3d_m
                        )
                        if max(0.0, 1.0 - Xfe_new[m]) * w_m > 1.0e-30
                            C_sp[m] += theta_g * (ceil_g - C_sp[m])
                        end
                    end
                end
            end
        else
            floor_g = max(0.0, min(g_min, init_total / W_sil_tot))
            room = cur_total - floor_g * W_sil_tot
            theta_g = room > 1.0e-30 ? clamp(-dm / room, 0.0, 1.0) : 0.0
            Threads.@threads for m in 1:marknum
                @inbounds if _metal_mobile_marker(tm[m], phi_dry, m)
                    rmark = distance(xm[m], ym[m], xcenter, ycenter)
                    if rmark <= rplanet
                        w_m = _marker_segregation_weight(
                            m, rmark, dr_min, spherical_metric, w3d_m
                        )
                        if max(0.0, 1.0 - Xfe_new[m]) * w_m > 1.0e-30
                            C_sp[m] -= theta_g * (C_sp[m] - floor_g)
                        end
                    end
                end
            end
        end
    end
    return nothing
end

"""
Redistribute all counterflow-advected silicate volatile and graphite arrays back to markers.

$(SIGNATURES)

# Arguments
- `W_cell`: Total cell marker volume weight (`Ny_val x Nx_val`).
- `m_fe`: Post-advection cell metal volume weight (`Ny_val x Nx_val`).
- `Xfe_new`: Post-segregation marker bulk metal fraction vector.
- `xm`, `ym`: Marker coordinates [m].
- `tm`: Marker material type indices.
- `marknum`: Number of active markers.

# Keyword Arguments
- `cell_cur`, `cell_min`, `cell_max`, `W_sil_new`: Scratch cell buffers (`Ny_val x Nx_val`).
- `XH2Om`, `XCm`, `XNm`, `XSm`, `X_graphite_m`, `nC_graphite_m`, `XWsolidm`: Optional silicate volatile marker arrays.
- `M_sil_*_cell`, `m_sil_*`: Pre- and post-segregation cell silicate volatile weighted sums.
- `xcenter`, `ycenter`, `rplanet`: Body geometry [m].
- `dx_val`, `dy_val`, `dr_min`, `Nx_val`, `Ny_val`, `spherical_metric`, `w3d_m`, `phi_dry`: Grid and metric settings.

# Returns
- `Nothing`: Updates active silicate volatile marker arrays in place.
"""
function _redistribute_silicate_volatile_markers!(
    W_cell::Matrix{Float64},
    m_fe::Matrix{Float64},
    Xfe_new::AbstractVector{Float64},
    xm::AbstractVector{Float64},
    ym::AbstractVector{Float64},
    tm::AbstractVector{<:Integer},
    marknum::Int;
    cell_cur::Matrix{Float64},
    cell_min::Matrix{Float64},
    cell_max::Matrix{Float64},
    W_sil_new::Matrix{Float64},
    XH2Om::Union{Nothing,AbstractVector{Float64}},
    XCm::Union{Nothing,AbstractVector{Float64}},
    XNm::Union{Nothing,AbstractVector{Float64}},
    XSm::Union{Nothing,AbstractVector{Float64}},
    X_graphite_m::Union{Nothing,AbstractVector{Float64}},
    nC_graphite_m::Union{Nothing,AbstractVector{Float64}},
    XWsolidm::Union{Nothing,AbstractVector{Float64}},
    M_sil_XW_cell::Matrix{Float64},
    m_sil_XW::Matrix{Float64},
    M_sil_H2O_cell::Matrix{Float64},
    M_sil_C_cell::Matrix{Float64},
    M_sil_N_cell::Matrix{Float64},
    M_sil_S_cell::Matrix{Float64},
    M_sil_gr_cell::Matrix{Float64},
    M_sil_nCgr_cell::Matrix{Float64},
    m_sil_H2O::Matrix{Float64},
    m_sil_C::Matrix{Float64},
    m_sil_N::Matrix{Float64},
    m_sil_S::Matrix{Float64},
    m_sil_gr::Matrix{Float64},
    m_sil_nCgr::Matrix{Float64},
    xcenter::Float64,
    ycenter::Float64,
    rplanet::Float64,
    dx_val::Float64,
    dy_val::Float64,
    Nx_val::Int,
    Ny_val::Int,
    dr_min::Float64,
    spherical_metric::Bool,
    w3d_m::Union{Nothing,AbstractVector{<:Real}},
    phi_dry::Union{Nothing,AbstractVector{<:Real}}=nothing,
)::Nothing
    fill!(W_sil_new, 0.0)
    @inbounds for m in 1:marknum
        _metal_mobile_marker(tm[m], phi_dry, m) || continue
        rmark = distance(xm[m], ym[m], xcenter, ycenter)
        rmark <= rplanet || continue
        j_c = clamp(Int(floor(xm[m] / dx_val)) + 1, 1, Nx_val)
        i_c = clamp(Int(floor(ym[m] / dy_val)) + 1, 1, Ny_val)
        w_m = _marker_segregation_weight(m, rmark, dr_min, spherical_metric, w3d_m)
        W_sil_new[i_c, j_c] += max(0.0, 1.0 - Xfe_new[m]) * w_m
    end

    for (vec, m_init, m_tgt) in (
        (XH2Om, M_sil_H2O_cell, m_sil_H2O),
        (XCm, M_sil_C_cell, m_sil_C),
        (XNm, M_sil_N_cell, m_sil_N),
        (XSm, M_sil_S_cell, m_sil_S),
        (X_graphite_m, M_sil_gr_cell, m_sil_gr),
        (nC_graphite_m, M_sil_nCgr_cell, m_sil_nCgr),
        (XWsolidm, M_sil_XW_cell, m_sil_XW),
    )
        vec === nothing && continue
        _redistribute_silicate_sp_markers!(
            vec,
            m_init,
            m_tgt,
            W_cell,
            m_fe,
            Xfe_new,
            xm,
            ym,
            tm,
            marknum;
            cell_cur=cell_cur,
            cell_min=cell_min,
            cell_max=cell_max,
            W_sil_new=W_sil_new,
            xcenter=xcenter,
            ycenter=ycenter,
            rplanet=rplanet,
            dx_val=dx_val,
            dy_val=dy_val,
            Nx_val=Nx_val,
            Ny_val=Ny_val,
            dr_min=dr_min,
            spherical_metric=spherical_metric,
            w3d_m=w3d_m,
            phi_dry=phi_dry,
        )
    end
    return nothing
end

"""
Apply iron metal segregation via sub-cycled conservative drift-flux transport.

$(SIGNATURES)

Solves the conservative drift-flux transport equation for molten iron metal
percolation through a solid silicate matrix and Stokes settling through a magma ocean.
Subcycles the explicit finite-volume transport step using active-face characteristic wave
speeds, preserves solid metal fractions under partial melting, and accumulates both
gravitational dissipation and two-phase counterflow sensible-heat exchange on `Q_seg_grid`.

References:
- Stevenson (1990), Fluid dynamics of core formation.
- Roscoe (1952), Br. J. Appl. Phys., 3(8), 267-269.
- Deguen et al. (2014), Earth Planet. Sci. Lett., 391, 274-287.
- Lichtenberg et al. (2019, 2021), Science / JGR Planets.

# Arguments
- `xm::AbstractVector{Float64}`: Marker x-coordinates [m]
- `ym::AbstractVector{Float64}`: Marker y-coordinates [m]
- `tm::AbstractVector{<:Integer}`: Marker material phase type
- `tkm::AbstractVector{Float64}`: Marker temperature [K]
- `phim::AbstractVector{Float64}`: Marker silicate melt fraction / porosity [-]
- `Xfe_bulk::AbstractVector{Float64}`: Marker bulk metal volume fraction [-]
- `Xfem::AbstractVector{Float64}`: Marker molten metal fraction [-]
- `marknum::Integer`: Number of markers
- `dt::Real`: Timestep duration [s]
- `cfg_core::CoreFormationConfig`: Core formation configuration parameters

# Keyword Arguments
- `coords::GridCoordinates=default_grid_coordinates()`: `GridCoordinates` domain geometry struct
- `xcenter::Real=coords.xcenter`: Planet center x [m]
- `ycenter::Real=coords.ycenter`: Planet center y [m]
- `rplanet::Real=50000.0`: Planet radius [m]
- `g_surf::Real=0.1`: Reference surface gravity magnitude [m/s^2]
- `gx::Union{Nothing,AbstractMatrix{Float64}}=nothing`: Optional x-gravity on grid [m/s^2]
- `gy::Union{Nothing,AbstractMatrix{Float64}}=nothing`: Optional y-gravity on grid [m/s^2]
- `Q_seg_grid::Union{Nothing,AbstractMatrix{Float64}}=nothing`: Optional grid to accumulate dissipation and sensible heating [W/m^3]
- `rho_silicate::Real=3000.0`: Reference solid silicate density [kg/m^3]
- `rho_silicate_melt::Union{Nothing,Real}=nothing`: Silicate melt density [kg/m^3] (defaults to `rho_silicate`)
- `rhocp_silicate::Real=3.3e6`: Silicate volumetric heat capacity [J/(m^3 K)]
- `eta_silicate::Real=1.0e18`: Reference solid silicate viscosity [Pa s]
- `eta_silicate_hot::Union{Nothing,Real}=nothing`: Hot silicate viscosity above `tmsolidphase` [Pa s] (defaults to `eta_silicate`)
- `tmsolidphase::Real=1400.0`: Temperature threshold separating cold and hot silicate viscosity [K]
- `alpha_eta::Real=28.0`: Melt-weakening exponent below `phi_crit_silicate` [-]
- `phi_crit_silicate::Real=0.4`: Critical silicate melt fraction [-]
- `eta_melt_silicate::Real=10.0`: Pure silicate melt viscosity [Pa s]
- `etamax::Real=1.0e23`: Upper silicate suspension viscosity ceiling [Pa s]
- `ETA::Union{Nothing,AbstractMatrix{Float64}}=nothing`: Optional matrix viscosity on grid [Pa s]
- `Fm::Union{Nothing,AbstractVector{Float64}}=nothing`: Marker silicate melt fraction [-]
- `T_solidus_silicate::Real=1400.0`: Reference silicate solidus temperature [K]
- `T_liquidus_silicate::Real=1800.0`: Reference silicate liquidus temperature [K]
- `sensible_heat_exchange::Bool=true`: Include two-phase counterflow sensible-heat exchange on `Q_seg_grid`
- `dissipation_heating::Bool=cfg_core.segregation_heating`: Include gravitational dissipation heating on `Q_seg_grid`
- `spherical_metric::Bool=true`: Weight marker and cell inventories by 3D spherical shell weight
- `w3d_m::Union{Nothing,AbstractVector{<:Real}}=nothing`: Optional precomputed marker out-of-plane weights [m]
- `phi_dry::Union{Nothing,AbstractVector{<:Real}}=nothing`: Optional dry porosity vector [-] for `porosity.model = :henke2012`; markers with `phi_dry[m] >= PHI_DRY_METAL_MOBILE` hold `Xfe_bulk` fixed and `Xfem = 0` (Neumann et al. 2012, Sect. 2.2)
- `solid_depth_m::Union{Nothing,AbstractVector{Float64}}=nothing`: Volume of the dry solid of each marker over the marker area [m] ([`dry_solid_depths`](@ref)); the metal then moves with this weight, so the sums of the metal and silicate volumes keep their value. Without it the marker volumes with pores are the weights
- `rock_depth_m::Union{Nothing,AbstractVector{Float64}}=nothing`: Volume of the rock of each marker with its pores over the marker area [m] ([`rock_depths`](@ref)), in which the heat of the metal stays. Without it each marker counts with the full volume of its place
- `XWsolidm::Union{Nothing,AbstractVector{Float64}}=nothing`: Hydrated fraction of the silicate [-], which moves with the silicate

# Returns
- NamedTuple `(; max_v_seg, max_v_char, n_subcycles, dt_sub, total_dissipation_energy, total_sensible_energy, raw_conservation_rel_error)`.
"""
function apply_metal_segregation!(
    xm::AbstractVector{Float64},
    ym::AbstractVector{Float64},
    tm::AbstractVector{<:Integer},
    tkm::AbstractVector{Float64},
    phim::AbstractVector{Float64},
    Xfe_bulk::AbstractVector{Float64},
    Xfem::AbstractVector{Float64},
    marknum::Integer,
    dt::Real,
    cfg_core::CoreFormationConfig;
    coords::GridCoordinates=default_grid_coordinates(),
    xcenter::Real=coords.xcenter,
    ycenter::Real=coords.ycenter,
    rplanet::Real=50000.0,
    g_surf::Real=0.1,
    gx::Union{Nothing,AbstractMatrix{Float64}}=nothing,
    gy::Union{Nothing,AbstractMatrix{Float64}}=nothing,
    Q_seg_grid::Union{Nothing,AbstractMatrix{Float64}}=nothing,
    rho_silicate::Real=3000.0,
    rho_silicate_melt::Union{Nothing,Real}=nothing,
    rhocp_silicate::Real=3.3e6,
    eta_silicate::Real=1.0e18,
    eta_silicate_hot::Union{Nothing,Real}=nothing,
    tmsolidphase::Real=1400.0,
    alpha_eta::Real=28.0,
    phi_crit_silicate::Real=0.4,
    eta_melt_silicate::Real=10.0,
    etamax::Real=1.0e23,
    ETA::Union{Nothing,AbstractMatrix{Float64}}=nothing,
    Fm::Union{Nothing,AbstractVector{Float64}}=nothing,
    T_solidus_silicate::Real=1400.0,
    T_liquidus_silicate::Real=1800.0,
    Xfe_H_m::Union{Nothing,AbstractVector{Float64}}=nothing,
    Xfe_C_m::Union{Nothing,AbstractVector{Float64}}=nothing,
    Xfe_N_m::Union{Nothing,AbstractVector{Float64}}=nothing,
    Xfe_S_m::Union{Nothing,AbstractVector{Float64}}=nothing,
    XH2Om::Union{Nothing,AbstractVector{Float64}}=nothing,
    XCm::Union{Nothing,AbstractVector{Float64}}=nothing,
    XNm::Union{Nothing,AbstractVector{Float64}}=nothing,
    XSm::Union{Nothing,AbstractVector{Float64}}=nothing,
    X_graphite_m::Union{Nothing,AbstractVector{Float64}}=nothing,
    nC_graphite_m::Union{Nothing,AbstractVector{Float64}}=nothing,
    cfg_partition::Union{Nothing,MetalPartitionConfig}=nothing,
    rock_mix_active::Bool=false,
    sensible_heat_exchange::Bool=true,
    dissipation_heating::Bool=cfg_core.segregation_heating,
    spherical_metric::Bool=true,
    w3d_m::Union{Nothing,AbstractVector{<:Real}}=nothing,
    phi_dry::Union{Nothing,AbstractVector{<:Real}}=nothing,
    solid_depth_m::Union{Nothing,AbstractVector{Float64}}=nothing,
    rock_depth_m::Union{Nothing,AbstractVector{Float64}}=nothing,
    XWsolidm::Union{Nothing,AbstractVector{Float64}}=nothing,
    workspace=nothing,
)
    if (!cfg_core.percolation_active && !cfg_core.settling_active) ||
        dt <= 0.0 ||
        marknum <= 0
        return _empty_metal_segregation_result()
    end

    track_volatiles = (
        (rock_mix_active || (cfg_partition !== nothing && cfg_partition.active)) &&
        Xfe_H_m !== nothing &&
        Xfe_C_m !== nothing &&
        Xfe_N_m !== nothing &&
        Xfe_S_m !== nothing
    )
    rock_mix_active &&
        !track_volatiles &&
        throw(ArgumentError("A mix of iron and FeS needs H, C, N and S of the metal"))
    track_sil_volatiles = (
        XH2Om !== nothing ||
        XCm !== nothing ||
        XNm !== nothing ||
        XSm !== nothing ||
        X_graphite_m !== nothing ||
        nC_graphite_m !== nothing
    )
    track_silicate = track_sil_volatiles || XWsolidm !== nothing
    # The metal moves in the solid, so the solid of the markers weights the transport
    solid_weights = solid_depth_m !== nothing
    metal_metric = spherical_metric || solid_weights
    metal_w3d = solid_weights ? solid_depth_m : w3d_m
    # Iron that formed in the rock can lift the metal of a mix above the packing limit
    most_metal = rock_mix_active ? 1.0 : cfg_core.phi_pack + 1.0e-7

    @inbounds for m in 1:marknum
        if tm[m] < 3
            rmark = distance(xm[m], ym[m], xcenter, ycenter)
            if rmark <= rplanet
                xfe = Xfe_bulk[m]
                if !isfinite(xfe) || xfe < 0.0 || xfe > most_metal
                    throw(
                        DomainError(
                            xfe,
                            "Marker bulk metal fraction must be finite, non-negative, and <= phi_pack (1 for iron with FeS)",
                        ),
                    )
                end
            end
        end
    end

    Nx_val = coords.Nx
    Ny_val = coords.Ny
    dx_val = coords.dx
    dy_val = coords.dy
    dr_min = min(dx_val, dy_val)

    has_ws = (
        workspace !== nothing &&
        size(workspace.M_fe_cell) == (Ny_val, Nx_val) &&
        size(workspace.T_star_cell) == (Ny_val, Nx_val) &&
        (!track_volatiles || size(workspace.M_fe_H_cell) == (Ny_val, Nx_val)) &&
        (!track_sil_volatiles || size(workspace.M_sil_H2O_cell) == (Ny_val, Nx_val))
    )

    M_fe_cell = has_ws ? fill!(workspace.M_fe_cell, 0.0) : zeros(Float64, Ny_val, Nx_val)
    M_rock_markers =
        has_ws ? fill!(workspace.M_rock_markers, 0) : zeros(Int, Ny_val, Nx_val)
    W_cell = has_ws ? fill!(workspace.W_cell, 0.0) : zeros(Float64, Ny_val, Nx_val)
    counts_rock = rock_depth_m !== nothing
    W_geo_cell = if !solid_weights && !counts_rock
        W_cell
    elseif has_ws
        fill!(workspace.W_geo_cell, 0.0)
    else
        zeros(Float64, Ny_val, Nx_val)
    end
    W_full_cell =
        has_ws ? fill!(workspace.W_full_cell, 0.0) : zeros(Float64, Ny_val, Nx_val)
    v_seg_cell = has_ws ? fill!(workspace.v_seg_cell, 0.0) : zeros(Float64, Ny_val, Nx_val)
    phi_m_cell = has_ws ? fill!(workspace.phi_m_cell, 0.0) : zeros(Float64, Ny_val, Nx_val)
    F_m_cell = has_ws ? fill!(workspace.F_m_cell, 0.0) : zeros(Float64, Ny_val, Nx_val)
    v_perc_cell =
        has_ws ? fill!(workspace.v_perc_cell, 0.0) : zeros(Float64, Ny_val, Nx_val)
    g_acc_cell = has_ws ? fill!(workspace.g_acc_cell, 0.0) : zeros(Float64, Ny_val, Nx_val)
    cap_cell = has_ws ? fill!(workspace.cap_cell, 0.0) : zeros(Float64, Ny_val, Nx_val)
    phi_trap_cell =
        has_ws ? fill!(workspace.phi_trap_cell, 0.0) : zeros(Float64, Ny_val, Nx_val)
    T_cell = has_ws ? fill!(workspace.T_cell, 0.0) : zeros(Float64, Ny_val, Nx_val)
    drho_cell = has_ws ? fill!(workspace.drho_cell, 0.0) : zeros(Float64, Ny_val, Nx_val)
    m_solid_cell =
        has_ws ? fill!(workspace.m_solid_cell, 0.0) : zeros(Float64, Ny_val, Nx_val)
    v_stokes0_cell =
        has_ws ? fill!(workspace.v_stokes0_cell, 0.0) : zeros(Float64, Ny_val, Nx_val)
    v_char_cell =
        has_ws ? fill!(workspace.v_char_cell, 0.0) : zeros(Float64, Ny_val, Nx_val)
    T_star_cell =
        has_ws ? fill!(workspace.T_star_cell, 0.0) : zeros(Float64, Ny_val, Nx_val)

    M_fe_H_cell = if track_volatiles
        has_ws ? fill!(workspace.M_fe_H_cell, 0.0) : zeros(Float64, Ny_val, Nx_val)
    else
        zeros(Float64, 0, 0)
    end
    M_fe_C_cell = if track_volatiles
        has_ws ? fill!(workspace.M_fe_C_cell, 0.0) : zeros(Float64, Ny_val, Nx_val)
    else
        zeros(Float64, 0, 0)
    end
    M_fe_N_cell = if track_volatiles
        has_ws ? fill!(workspace.M_fe_N_cell, 0.0) : zeros(Float64, Ny_val, Nx_val)
    else
        zeros(Float64, 0, 0)
    end
    M_fe_S_cell = if track_volatiles
        has_ws ? fill!(workspace.M_fe_S_cell, 0.0) : zeros(Float64, Ny_val, Nx_val)
    else
        zeros(Float64, 0, 0)
    end

    S_solid_cell = if rock_mix_active
        has_ws ? fill!(workspace.S_solid_cell, 0.0) : zeros(Float64, Ny_val, Nx_val)
    else
        nothing
    end

    alloc_sil_cell(ws_mat, active::Bool) =
        if active
            (has_ws ? fill!(ws_mat, 0.0) : zeros(Float64, Ny_val, Nx_val))
        else
            zeros(Float64, 0, 0)
        end
    M_sil_H2O_cell = alloc_sil_cell(
        has_ws ? workspace.M_sil_H2O_cell : zeros(Float64, 0, 0), XH2Om !== nothing
    )
    M_sil_C_cell = alloc_sil_cell(
        has_ws ? workspace.M_sil_C_cell : zeros(Float64, 0, 0), XCm !== nothing
    )
    M_sil_N_cell = alloc_sil_cell(
        has_ws ? workspace.M_sil_N_cell : zeros(Float64, 0, 0), XNm !== nothing
    )
    M_sil_S_cell = alloc_sil_cell(
        has_ws ? workspace.M_sil_S_cell : zeros(Float64, 0, 0), XSm !== nothing
    )
    M_sil_gr_cell = alloc_sil_cell(
        has_ws ? workspace.M_sil_gr_cell : zeros(Float64, 0, 0), X_graphite_m !== nothing
    )
    M_sil_nCgr_cell = alloc_sil_cell(
        has_ws ? workspace.M_sil_nCgr_cell : zeros(Float64, 0, 0), nC_graphite_m !== nothing
    )
    M_sil_XW_cell = alloc_sil_cell(
        has_ws ? workspace.M_sil_XW_cell : zeros(Float64, 0, 0), XWsolidm !== nothing
    )

    if phi_dry !== nothing
        length(phi_dry) >= marknum ||
            throw(DimensionMismatch("length(phi_dry) must be >= marknum ($marknum)"))
        @inbounds for m in 1:marknum
            if tm[m] < 3
                pd = phi_dry[m]
                (0.0 <= pd <= 1.0) || throw(
                    DomainError(
                        pd, "Dry porosity phi_dry must be finite and in [0, 1], got $pd"
                    ),
                )
            end
        end
        @inbounds for m in 1:marknum
            if tm[m] < 3 && phi_dry[m] >= PHI_DRY_METAL_MOBILE
                Xfem[m] = 0.0
            end
        end
    end

    rock_mix_active && _melt_metal_mix!(
        Xfem, Xfe_bulk, Xfe_S_m, tkm, tm, phi_dry, cfg_core.dT_metal, Int(marknum)
    )
    @inbounds for m in 1:marknum
        if _metal_mobile_marker(tm[m], phi_dry, m)
            rmark = distance(xm[m], ym[m], xcenter, ycenter)
            if rmark <= rplanet
                j_c = clamp(Int(floor(xm[m] / dx_val)) + 1, 1, Nx_val)
                i_c = clamp(Int(floor(ym[m] / dy_val)) + 1, 1, Ny_val)
                w_m = _marker_segregation_weight(m, rmark, dr_min, metal_metric, metal_w3d)
                if solid_weights || counts_rock
                    ring = _marker_segregation_weight(
                        m, rmark, dr_min, spherical_metric, w3d_m
                    )
                    depth = counts_rock ? rock_depth_m[m] : 0.0
                    W_geo_cell[i_c, j_c] += counts_rock ? depth / ring : ring
                    W_full_cell[i_c, j_c] += depth
                end
                fe_m = Xfe_bulk[m]
                xfem_eff = min(max(Xfem[m], 0.0), fe_m)
                M_fe_cell[i_c, j_c] += fe_m * w_m
                M_rock_markers[i_c, j_c] += 1
                W_cell[i_c, j_c] += w_m
                phi_m_cell[i_c, j_c] += xfem_eff * w_m
                T_cell[i_c, j_c] += tkm[m] * w_m
                F_m_val = if Fm !== nothing
                    Fm[m]
                elseif tkm[m] >= T_solidus_silicate &&
                    T_liquidus_silicate > T_solidus_silicate
                    clamp(
                        (tkm[m] - T_solidus_silicate) /
                        (T_liquidus_silicate - T_solidus_silicate),
                        0.0,
                        1.0,
                    )
                else
                    0.0
                end
                F_m_cell[i_c, j_c] += F_m_val * w_m
                cap_cell[i_c, j_c] += max(cfg_core.phi_pack - fe_m, 0.0) * w_m

                if track_volatiles
                    sulfur, rho = _sulfur_and_density(Xfe_S_m[m], rock_mix_active)
                    M_fe_H_cell[i_c, j_c] += fe_m * w_m * rho * Xfe_H_m[m]
                    M_fe_C_cell[i_c, j_c] += fe_m * w_m * rho * Xfe_C_m[m]
                    M_fe_N_cell[i_c, j_c] += fe_m * w_m * rho * Xfe_N_m[m]
                    if rock_mix_active
                        _add_marker_sulfide!(
                            M_fe_S_cell,
                            S_solid_cell,
                            i_c,
                            j_c,
                            fe_m * w_m * sulfur,
                            xfem_eff * w_m,
                            tkm[m],
                            Xfe_S_m[m] * 1.0e-6,
                        )
                    else
                        M_fe_S_cell[i_c, j_c] += fe_m * w_m * sulfur
                    end
                end
                if track_silicate
                    w_sil = max(0.0, 1.0 - fe_m) * w_m
                    XH2Om !== nothing && (M_sil_H2O_cell[i_c, j_c] += w_sil * XH2Om[m])
                    XCm !== nothing && (M_sil_C_cell[i_c, j_c] += w_sil * XCm[m])
                    XNm !== nothing && (M_sil_N_cell[i_c, j_c] += w_sil * XNm[m])
                    XSm !== nothing && (M_sil_S_cell[i_c, j_c] += w_sil * XSm[m])
                    X_graphite_m !== nothing &&
                        (M_sil_gr_cell[i_c, j_c] += w_sil * X_graphite_m[m])
                    nC_graphite_m !== nothing &&
                        (M_sil_nCgr_cell[i_c, j_c] += w_sil * nC_graphite_m[m])
                    XWsolidm !== nothing && (M_sil_XW_cell[i_c, j_c] += w_sil * XWsolidm[m])
                end
            end
        end
    end

    _fill_cell_volumes!(
        W_full_cell,
        W_geo_cell,
        M_rock_markers,
        (dx_val * dy_val) / (coords.dxm * coords.dym);
        counted=counts_rock,
    )
    rho_sil_solid_val = Float64(rho_silicate)
    rho_sil_melt_val =
        rho_silicate_melt === nothing ? rho_sil_solid_val : Float64(rho_silicate_melt)
    eta_sil_cold_val = Float64(eta_silicate)
    eta_sil_hot_val =
        eta_silicate_hot === nothing ? eta_sil_cold_val : Float64(eta_silicate_hot)
    rhocp_s = Float64(rhocp_silicate)
    rhocp_m = Float64(cfg_core.rhocp_metal)

    _precompute_metal_cell_coefficients!(
        phi_trap_cell,
        phi_m_cell,
        F_m_cell,
        T_cell,
        T_star_cell,
        W_cell,
        g_acc_cell,
        drho_cell,
        v_stokes0_cell,
        m_solid_cell,
        M_fe_cell,
        M_fe_S_cell;
        xcenter=Float64(xcenter),
        ycenter=Float64(ycenter),
        rplanet=Float64(rplanet),
        dx_val=dx_val,
        dy_val=dy_val,
        Nx_val=Nx_val,
        Ny_val=Ny_val,
        g_surf=Float64(g_surf),
        gx=gx,
        gy=gy,
        rho_sil_solid=rho_sil_solid_val,
        rho_sil_melt=rho_sil_melt_val,
        eta_sil_cold=eta_sil_cold_val,
        eta_sil_hot=eta_sil_hot_val,
        tmsolidphase=Float64(tmsolidphase),
        alpha_eta=Float64(alpha_eta),
        phi_crit_silicate=Float64(phi_crit_silicate),
        eta_melt_silicate=Float64(eta_melt_silicate),
        etamax=Float64(etamax),
        ETA=ETA,
        track_volatiles=track_volatiles,
        cfg_partition=cfg_partition,
        cfg_core=cfg_core,
        rock_mix_active=rock_mix_active,
    )

    m_fe = has_ws ? copyto!(workspace.m_fe, M_fe_cell) : copy(M_fe_cell)
    m_fe_H = if track_volatiles
        (has_ws ? copyto!(workspace.m_fe_H, M_fe_H_cell) : copy(M_fe_H_cell))
    else
        zeros(Float64, 0, 0)
    end
    m_fe_C = if track_volatiles
        (has_ws ? copyto!(workspace.m_fe_C, M_fe_C_cell) : copy(M_fe_C_cell))
    else
        zeros(Float64, 0, 0)
    end
    m_fe_N = if track_volatiles
        (has_ws ? copyto!(workspace.m_fe_N, M_fe_N_cell) : copy(M_fe_N_cell))
    else
        zeros(Float64, 0, 0)
    end
    m_fe_S = if track_volatiles
        (has_ws ? copyto!(workspace.m_fe_S, M_fe_S_cell) : copy(M_fe_S_cell))
    else
        zeros(Float64, 0, 0)
    end

    m_melt = if rock_mix_active
        has_ws ? workspace.m_melt : zeros(Float64, Ny_val, Nx_val)
    else
        nothing
    end

    copy_sil_cell(ws_mat, src_mat) =
        if isempty(src_mat)
            zeros(Float64, 0, 0)
        else
            (has_ws ? copyto!(ws_mat, src_mat) : copy(src_mat))
        end
    m_sil_H2O = copy_sil_cell(
        has_ws ? workspace.m_sil_H2O : zeros(Float64, 0, 0), M_sil_H2O_cell
    )
    m_sil_C = copy_sil_cell(has_ws ? workspace.m_sil_C : zeros(Float64, 0, 0), M_sil_C_cell)
    m_sil_N = copy_sil_cell(has_ws ? workspace.m_sil_N : zeros(Float64, 0, 0), M_sil_N_cell)
    m_sil_S = copy_sil_cell(has_ws ? workspace.m_sil_S : zeros(Float64, 0, 0), M_sil_S_cell)
    m_sil_gr = copy_sil_cell(
        has_ws ? workspace.m_sil_gr : zeros(Float64, 0, 0), M_sil_gr_cell
    )
    m_sil_nCgr = copy_sil_cell(
        has_ws ? workspace.m_sil_nCgr : zeros(Float64, 0, 0), M_sil_nCgr_cell
    )
    m_sil_XW = copy_sil_cell(
        has_ws ? workspace.m_sil_XW : zeros(Float64, 0, 0), M_sil_XW_cell
    )
    flux_sil_x = if track_silicate
        has_ws ? fill!(workspace.flux_sil_x, 0.0) : zeros(Float64, Ny_val, Nx_val - 1)
    else
        zeros(Float64, 0, 0)
    end
    flux_sil_y = if track_silicate
        has_ws ? fill!(workspace.flux_sil_y, 0.0) : zeros(Float64, Ny_val - 1, Nx_val)
    else
        zeros(Float64, 0, 0)
    end

    flux_H_x = if track_volatiles
        (has_ws ? fill!(workspace.flux_H_x, 0.0) : zeros(Float64, Ny_val, Nx_val - 1))
    else
        zeros(Float64, 0, 0)
    end
    flux_H_y = if track_volatiles
        (has_ws ? fill!(workspace.flux_H_y, 0.0) : zeros(Float64, Ny_val - 1, Nx_val))
    else
        zeros(Float64, 0, 0)
    end
    flux_C_x = if track_volatiles
        (has_ws ? fill!(workspace.flux_C_x, 0.0) : zeros(Float64, Ny_val, Nx_val - 1))
    else
        zeros(Float64, 0, 0)
    end
    flux_C_y = if track_volatiles
        (has_ws ? fill!(workspace.flux_C_y, 0.0) : zeros(Float64, Ny_val - 1, Nx_val))
    else
        zeros(Float64, 0, 0)
    end
    flux_N_x = if track_volatiles
        (has_ws ? fill!(workspace.flux_N_x, 0.0) : zeros(Float64, Ny_val, Nx_val - 1))
    else
        zeros(Float64, 0, 0)
    end
    flux_N_y = if track_volatiles
        (has_ws ? fill!(workspace.flux_N_y, 0.0) : zeros(Float64, Ny_val - 1, Nx_val))
    else
        zeros(Float64, 0, 0)
    end
    flux_S_x = if track_volatiles
        (has_ws ? fill!(workspace.flux_S_x, 0.0) : zeros(Float64, Ny_val, Nx_val - 1))
    else
        zeros(Float64, 0, 0)
    end
    flux_S_y = if track_volatiles
        (has_ws ? fill!(workspace.flux_S_y, 0.0) : zeros(Float64, Ny_val - 1, Nx_val))
    else
        zeros(Float64, 0, 0)
    end

    req_flux_x =
        has_ws ? fill!(workspace.req_flux_x, 0.0) : zeros(Float64, Ny_val, Nx_val - 1)
    req_flux_y =
        has_ws ? fill!(workspace.req_flux_y, 0.0) : zeros(Float64, Ny_val - 1, Nx_val)
    flux_x = has_ws ? fill!(workspace.flux_x, 0.0) : zeros(Float64, Ny_val, Nx_val - 1)
    flux_y = has_ws ? fill!(workspace.flux_y, 0.0) : zeros(Float64, Ny_val - 1, Nx_val)
    outflow_tot =
        has_ws ? fill!(workspace.outflow_tot, 0.0) : zeros(Float64, Ny_val, Nx_val)
    inflow_tot = has_ws ? fill!(workspace.inflow_tot, 0.0) : zeros(Float64, Ny_val, Nx_val)
    alpha_out = has_ws ? fill!(workspace.alpha_out, 1.0) : ones(Float64, Ny_val, Nx_val)
    alpha_in = has_ws ? fill!(workspace.alpha_in, 1.0) : ones(Float64, Ny_val, Nx_val)

    dt_val = Float64(dt)
    t_rem = dt_val
    total_t_stepped = 0.0
    n_sub = 0
    max_v_seen = 0.0
    max_char_seen = 0.0
    total_diss_energy = 0.0

    while t_rem > 1.0e-12 * dt_val && n_sub < cfg_core.max_subcycles
        rates = _compute_metal_subcycle_rates!(
            req_flux_x,
            req_flux_y,
            outflow_tot,
            inflow_tot,
            v_seg_cell,
            v_char_cell,
            v_perc_cell,
            m_fe,
            m_solid_cell,
            W_cell,
            F_m_cell,
            phi_trap_cell;
            v_stokes0_cell=v_stokes0_cell,
            drho_cell=drho_cell,
            g_acc_cell=g_acc_cell,
            cfg_core=cfg_core,
            gx=gx,
            gy=gy,
            xcenter=Float64(xcenter),
            ycenter=Float64(ycenter),
            dx_val=dx_val,
            dy_val=dy_val,
            Nx_val=Nx_val,
            Ny_val=Ny_val,
        )
        if rates.max_char_active <= 0.0
            break
        end
        max_v_seen = max(max_v_seen, rates.max_v_active)
        max_char_seen = max(max_char_seen, rates.max_char_active)
        dt_cfl_sub = cfg_core.cfl_settling * dr_min / rates.max_char_active
        dt_sub_cur = min(t_rem, dt_cfl_sub)

        total_diss_energy += _step_metal_fluxes_and_enthalpy!(
            m_fe,
            m_solid_cell,
            W_cell,
            T_star_cell,
            phi_trap_cell,
            flux_x,
            flux_y,
            outflow_tot,
            inflow_tot,
            alpha_out,
            alpha_in,
            req_flux_x;
            W_full_cell=W_full_cell,
            req_flux_y=req_flux_y,
            drho_cell=drho_cell,
            g_acc_cell=g_acc_cell,
            Q_seg_grid=Q_seg_grid,
            m_fe_H=m_fe_H,
            m_fe_C=m_fe_C,
            m_fe_N=m_fe_N,
            m_fe_S=m_fe_S,
            flux_H_x=flux_H_x,
            flux_H_y=flux_H_y,
            flux_C_x=flux_C_x,
            flux_C_y=flux_C_y,
            flux_N_x=flux_N_x,
            flux_N_y=flux_N_y,
            flux_S_x=flux_S_x,
            flux_S_y=flux_S_y,
            m_sil_H2O=m_sil_H2O,
            m_sil_C=m_sil_C,
            m_sil_N=m_sil_N,
            m_sil_S=m_sil_S,
            m_sil_gr=m_sil_gr,
            m_sil_nCgr=m_sil_nCgr,
            m_sil_XW=m_sil_XW,
            flux_sil_x=flux_sil_x,
            flux_sil_y=flux_sil_y,
            dt_sub_cur=dt_sub_cur,
            dt=dt_val,
            dx_val=dx_val,
            dy_val=dy_val,
            Nx_val=Nx_val,
            Ny_val=Ny_val,
            phi_pack=cfg_core.phi_pack,
            rhocp_m=rhocp_m,
            rhocp_s=rhocp_s,
            dissipation_heating=dissipation_heating,
            sensible_heat_exchange=sensible_heat_exchange,
            track_volatiles=track_volatiles,
            track_sil_volatiles=track_silicate,
            m_melt=m_melt,
        )
        total_t_stepped += dt_sub_cur
        t_rem -= dt_sub_cur
        n_sub += 1
    end

    if n_sub == 0
        return _empty_metal_segregation_result()
    end

    if t_rem > 1.0e-12 * dt_val && n_sub >= cfg_core.max_subcycles
        @warn "CFL subcycling reached max_subcycles $(cfg_core.max_subcycles) with $(t_rem) s remaining; segregation transport throttled" maxlog=10
    end

    total_sens_energy = if sensible_heat_exchange
        _deposit_metal_sensible_heat!(
            Q_seg_grid,
            T_star_cell,
            T_cell,
            W_cell,
            M_fe_cell,
            Nx_val,
            Ny_val,
            dx_val,
            dy_val,
            dt_val;
            W_full_cell=W_full_cell,
            rhocp_s=rhocp_s,
            rhocp_m=rhocp_m,
        )
    else
        0.0
    end

    still_cells = if rock_mix_active
        M_fe_S_cell .+= S_solid_cell
        m_fe_S .+= S_solid_cell
        _still_metal_cells(
            (M_fe_cell, M_fe_H_cell, M_fe_C_cell, M_fe_N_cell, M_fe_S_cell),
            (m_fe, m_fe_H, m_fe_C, m_fe_N, m_fe_S),
        )
    else
        nothing
    end

    raw_conservation_rel_error = _redistribute_metal_markers!(
        Xfe_bulk,
        Xfem,
        xm,
        ym,
        tm,
        Int(marknum),
        m_fe,
        M_fe_cell,
        m_solid_cell,
        cap_cell,
        W_cell,
        cfg_core;
        Xfe_H_m=Xfe_H_m,
        Xfe_C_m=Xfe_C_m,
        Xfe_N_m=Xfe_N_m,
        Xfe_S_m=Xfe_S_m,
        m_fe_H=m_fe_H,
        m_fe_C=m_fe_C,
        m_fe_N=m_fe_N,
        m_fe_S=m_fe_S,
        track_volatiles=track_volatiles,
        xcenter=Float64(xcenter),
        ycenter=Float64(ycenter),
        rplanet=Float64(rplanet),
        dx_val=dx_val,
        dy_val=dy_val,
        Nx_val=Nx_val,
        Ny_val=Ny_val,
        dr_min=dr_min,
        spherical_metric=metal_metric,
        w3d_m=metal_w3d,
        phi_dry=phi_dry,
        rock_mix_active=rock_mix_active,
        still_cells=still_cells,
    )

    if track_silicate
        _redistribute_silicate_volatile_markers!(
            W_cell,
            m_fe,
            Xfe_bulk,
            xm,
            ym,
            tm,
            Int(marknum);
            cell_cur=outflow_tot,
            cell_min=alpha_out,
            cell_max=alpha_in,
            W_sil_new=inflow_tot,
            XH2Om=XH2Om,
            XCm=XCm,
            XNm=XNm,
            XSm=XSm,
            X_graphite_m=X_graphite_m,
            nC_graphite_m=nC_graphite_m,
            XWsolidm=XWsolidm,
            M_sil_XW_cell=M_sil_XW_cell,
            m_sil_XW=m_sil_XW,
            M_sil_H2O_cell=M_sil_H2O_cell,
            M_sil_C_cell=M_sil_C_cell,
            M_sil_N_cell=M_sil_N_cell,
            M_sil_S_cell=M_sil_S_cell,
            M_sil_gr_cell=M_sil_gr_cell,
            M_sil_nCgr_cell=M_sil_nCgr_cell,
            m_sil_H2O=m_sil_H2O,
            m_sil_C=m_sil_C,
            m_sil_N=m_sil_N,
            m_sil_S=m_sil_S,
            m_sil_gr=m_sil_gr,
            m_sil_nCgr=m_sil_nCgr,
            xcenter=Float64(xcenter),
            ycenter=Float64(ycenter),
            rplanet=Float64(rplanet),
            dx_val=dx_val,
            dy_val=dy_val,
            Nx_val=Nx_val,
            Ny_val=Ny_val,
            dr_min=dr_min,
            spherical_metric=metal_metric,
            w3d_m=metal_w3d,
            phi_dry=phi_dry,
        )
    end

    if rock_mix_active
        _melt_metal_mix!(
            Xfem, Xfe_bulk, Xfe_S_m, tkm, tm, phi_dry, cfg_core.dT_metal, Int(marknum)
        )
    else
        @inbounds for m in 1:marknum
            if _metal_mobile_marker(tm[m], phi_dry, m)
                F_fe = compute_metal_melt_fraction(
                    tkm[m]; T_eutectic=cfg_core.T_eutectic, dT_metal=cfg_core.dT_metal
                )
                Xfem[m] = Xfe_bulk[m] * F_fe
            else
                Xfem[m] = 0.0
            end
        end
    end

    return (;
        max_v_seg=max_v_seen,
        max_v_char=max_char_seen,
        n_subcycles=n_sub,
        dt_sub=total_t_stepped / n_sub,
        total_dissipation_energy=total_diss_energy,
        total_sensible_energy=total_sens_energy,
        raw_conservation_rel_error=raw_conservation_rel_error,
    )
end

"""
Exsolve dissolved magma volatiles into marker pore fluid during silicate melt segregation.

$(SIGNATURES)

Parameters
----------
xm : AbstractVector{Float64}
    Marker horizontal coordinates [m].
ym : AbstractVector{Float64}
    Marker vertical coordinates [m].
tm : AbstractVector{<:Integer}
    Marker material phase identifiers.
tkm : AbstractVector{Float64}
    Marker temperatures [K].
Fm : AbstractVector{Float64}
    Marker silicate melt fractions.
marknum : Integer
    Number of active markers.
XH2Om : AbstractVector{Float64}
    Marker dissolved water mass fractions [wt%].
XCm : Union{Nothing,AbstractVector{Float64}}
    Optional marker dissolved carbon concentrations [ppmw].
XNm : Union{Nothing,AbstractVector{Float64}}
    Optional marker dissolved nitrogen concentrations [ppmw].
XSm : Union{Nothing,AbstractVector{Float64}}
    Optional marker dissolved sulfur concentrations [ppmw].
phim : AbstractVector{Float64}
    Marker pore fluid volume fractions.
cfg_volatiles : VolatilesConfig
    Volatile solubility configuration.
gas_m : Union{Nothing,AbstractVector{Float64}}
    Output: gas volume per volume of the solid of each marker [-].

Returns
-------
Float64
    Total mass fraction of volatiles exsolved across all markers.
"""
function exsolve_magma_volatiles!(
    xm::AbstractVector{Float64},
    ym::AbstractVector{Float64},
    tm::AbstractVector{<:Integer},
    tkm::AbstractVector{Float64},
    Fm::AbstractVector{Float64},
    marknum::Integer,
    XH2Om::AbstractVector{Float64},
    XCm::Union{Nothing,AbstractVector{Float64}},
    XNm::Union{Nothing,AbstractVector{Float64}},
    XSm::Union{Nothing,AbstractVector{Float64}},
    phim::AbstractVector{Float64},
    cfg_volatiles::VolatilesConfig;
    pr::Union{Nothing,AbstractMatrix{Float64}}=nothing,
    xcenter::Real=0.0,
    ycenter::Real=0.0,
    rplanet::Real=1.0e6,
    dx_val::Real=1000.0,
    dy_val::Real=1000.0,
    Nx_val::Integer=32,
    Ny_val::Integer=32,
    rho_silicate::Real=3000.0,
    rho_fluid::Real=1000.0,
    phimax::Real=0.9999,
    g_surf::Real=1.0,
    Xfe_bulk::Union{Nothing,AbstractVector{Float64}}=nothing,
    gas_m::Union{Nothing,AbstractVector{Float64}}=nothing,
)
    total_exsolved_vol = 0.0
    @inbounds for m in 1:marknum
        if tm[m] < 3 && distance(xm[m], ym[m], xcenter, ycenter) <= rplanet && Fm[m] > 0.0
            j_c = clamp(Int(floor(xm[m] / dx_val)) + 1, 1, Nx_val)
            i_c = clamp(Int(floor(ym[m] / dy_val)) + 1, 1, Ny_val)
            P_marker = if pr !== nothing
                i_pr = size(pr, 1) >= Ny_val + 1 ? i_c + 1 : min(i_c, size(pr, 1))
                j_pr = size(pr, 2) >= Nx_val + 1 ? j_c + 1 : min(j_c, size(pr, 2))
                max(pr[i_pr, j_pr], 0.0)
            else
                rmark = distance(xm[m], ym[m], xcenter, ycenter)
                rho_silicate * g_surf * max(rplanet - rmark, 0.0)
            end
            T_marker = tkm[m]
            rho_sil_ex = Float64(rho_silicate) * _marker_silicate_fraction(Xfe_bulk, m)
            dw = update_single_marker_volatile_exsolution!(
                m,
                Fm[m],
                P_marker,
                T_marker,
                XH2Om,
                XCm,
                XNm,
                XSm,
                phim,
                cfg_volatiles;
                rhosolid=rho_sil_ex,
                rhofluid=Float64(rho_fluid),
                phimax=Float64(phimax),
            )
            gas_m === nothing ||
                (gas_m[m] = dw * rho_sil_ex / max(Float64(rho_fluid), 100.0))
            total_exsolved_vol += dw
        end
    end
    return total_exsolved_vol
end

"""
    _solid_divergence_cell!(div_v_cell, vx, vy, coords, spherical_flow, xcenter, ycenter)

Divergence of the solid velocity at the cells of the segregation grid; cell `(i, j)` is
P node `(i + 1, j + 1)`. With `spherical_flow = true` the 4 face terms are multiplied by the
face multipliers of `flow_metric_face_weights`, the divergence of the continuity rows.

# Arguments
- `div_v_cell`: output divergence at the `(Ny, Nx)` cells [1/s]
- `vx`, `vy`: solid velocity at the Vx and Vy nodes [m/s]
- `coords`: grid coordinates
- `spherical_flow`: whether to use the face multipliers
- `xcenter`, `ycenter`: planet centre [m]

# Returns
- `nothing`

# Raises
- `ArgumentError` if `spherical_flow = true` and `vx` or `vy` does not have the P grid size.
- `DomainError` from `flow_metric_face_weights` for a non-finite centre.
"""
function _solid_divergence_cell!(
    div_v_cell, vx, vy, coords, spherical_flow::Bool, xcenter, ycenter
)
    Ny_val, Nx_val = coords.Ny, coords.Nx
    dx_val, dy_val = coords.dx, coords.dy
    if spherical_flow
        grid = (coords.Ny1, coords.Nx1)
        (size(vx) == grid && size(vy) == grid) ||
            throw(ArgumentError("spherical_flow = true needs vx and vy of size $grid"))
        @inbounds for j in 1:Nx_val, i in 1:Ny_val
            mW, mE, mN, mS, _ = flow_metric_face_weights(
                i + 1, j + 1, coords; xcenter=xcenter, ycenter=ycenter
            )
            div_v_cell[i, j] =
                (mE * vx[i + 1, j + 1] - mW * vx[i + 1, j]) / dx_val +
                (mS * vy[i + 1, j + 1] - mN * vy[i, j + 1]) / dy_val
        end
        return nothing
    end
    @inbounds for j in 1:Nx_val, i in 1:Ny_val
        # Cell (i, j) center is at P-node (i+1, j+1); Vx faces at j and j+1, Vy faces at i and i+1.
        dvx = if size(vx, 2) >= Nx_val + 1 && size(vx, 1) >= Ny_val + 1
            (vx[i + 1, j + 1] - vx[i + 1, j]) / dx_val
        elseif size(vx, 2) >= Nx_val + 1
            (vx[min(i, size(vx, 1)), j + 1] - vx[min(i, size(vx, 1)), j]) / dx_val
        else
            j_l = max(j - 1, 1)
            j_r = min(j + 1, size(vx, 2))
            (vx[min(i, size(vx, 1)), j_r] - vx[min(i, size(vx, 1)), j_l]) /
            (max(j_r - j_l, 1) * dx_val)
        end
        dvy = if size(vy, 1) >= Ny_val + 1 && size(vy, 2) >= Nx_val + 1
            (vy[i + 1, j + 1] - vy[i, j + 1]) / dy_val
        elseif size(vy, 1) >= Ny_val + 1
            (vy[i + 1, min(j, size(vy, 2))] - vy[i, min(j, size(vy, 2))]) / dy_val
        else
            i_b = max(i - 1, 1)
            i_t = min(i + 1, size(vy, 1))
            (vy[i_t, min(j, size(vy, 2))] - vy[i_b, min(j, size(vy, 2))]) /
            (max(i_t - i_b, 1) * dy_val)
        end
        div_v_cell[i, j] = dvx + dvy
    end
    return nothing
end

"""
Apply silicate melt segregation via sub-cycled conservative drift-flux transport.

$(SIGNATURES)

Solves the conservative drift-flux transport equation for buoyant silicate melt
percolation through a solid silicate mantle matrix and Stokes crystal settling through
magma mush and suspension regimes. Subcycles explicit finite-volume transport using
a local CFL criterion and applies multi-dimensional donor-receiver flux limiters.
Guarantees mass conservation of total silicate melt to machine precision when input
marker melt fractions satisfy 0 <= Fm <= phi_pack.

References:
- McKenzie (1984), J. Petrol., 25(3), 713-765.
- Bercovici & Ricard (2003), J. Geophys. Res., 108(B5), 2258.
- Katz (2008), J. Petrol., 49(12), 2099-2121.

# Arguments
- `xm::AbstractVector{Float64}`: Marker x-coordinates [m]
- `ym::AbstractVector{Float64}`: Marker y-coordinates [m]
- `tm::AbstractVector{<:Integer}`: Marker material phase type
- `tkm::AbstractVector{Float64}`: Marker temperature [K]
- `Fm::AbstractVector{Float64}`: Marker silicate melt volume fraction [-]
- `marknum::Integer`: Number of markers
- `dt::Real`: Timestep duration [s]
- `cfg_magma::MagmaTransportConfig`: Magma transport configuration parameters

# Keyword Arguments
- `coords::GridCoordinates=default_grid_coordinates()`: `GridCoordinates` domain geometry struct
- `xcenter::Real=coords.xcenter`: Planet center x [m]
- `ycenter::Real=coords.ycenter`: Planet center y [m]
- `rplanet::Real=50000.0`: Planet radius [m]
- `g_surf::Real=0.1`: Reference surface gravity magnitude [m/s^2]
- `gx::Union{Nothing,AbstractMatrix{Float64}}=nothing`: Optional x-gravity on grid [m/s^2]
- `gy::Union{Nothing,AbstractMatrix{Float64}}=nothing`: Optional y-gravity on grid [m/s^2]
- `Q_seg_grid::Union{Nothing,AbstractMatrix{Float64}}=nothing`: Grid for dissipation heating [W/m^3]
- `Q_lat_grid::Union{Nothing,AbstractMatrix{Float64}}=nothing`: Grid for crystallization latent heat [W/m^3]
- `rho_silicate::Real=3000.0`: Reference solid rock density [kg/m^3]
- `rho_melt::Real=2800.0`: Reference silicate melt density [kg/m^3]
- `eta_silicate::Real=1.0e18`: Reference solid rock dynamic viscosity [Pa s]
- `ETA::Union{Nothing,AbstractMatrix{Float64}}=nothing`: Matrix viscosity on grid [Pa s]
- `T_solidus_silicate::Real=1400.0`: Reference silicate solidus temperature [K]
- `T_liquidus_silicate::Real=1800.0`: Reference silicate liquidus temperature [K]
- `L_melt::Real=4.0e5`: Latent heat of silicate melting [J/kg]
- `F_extract_m::Union{Nothing,AbstractVector{Float64}}=nothing`: Extracted melt fraction array
- `spherical_metric::Bool=true`: Weight marker and cell inventories by 3D spherical shell weight
- `w3d_m::Union{Nothing,AbstractVector{<:Real}}=nothing`: Optional precomputed marker out-of-plane weights [m]

# Returns
- NamedTuple `(; max_v_seg, n_subcycles, dt_sub, total_dissipation_energy, total_crystallized_mass, total_sensible_energy, max_compaction_pressure, mean_compaction_length, total_exsolved_volatiles)`
"""
function apply_silicate_melt_segregation!(
    xm::AbstractVector{Float64},
    ym::AbstractVector{Float64},
    tm::AbstractVector{<:Integer},
    tkm::AbstractVector{Float64},
    Fm::AbstractVector{Float64},
    marknum::Integer,
    dt::Real,
    cfg_magma::MagmaTransportConfig;
    coords::GridCoordinates=default_grid_coordinates(),
    xcenter::Real=coords.xcenter,
    ycenter::Real=coords.ycenter,
    rplanet::Real=50000.0,
    g_surf::Real=0.1,
    gx::Union{Nothing,AbstractMatrix{Float64}}=nothing,
    gy::Union{Nothing,AbstractMatrix{Float64}}=nothing,
    Q_seg_grid::Union{Nothing,AbstractMatrix{Float64}}=nothing,
    Q_lat_grid::Union{Nothing,AbstractMatrix{Float64}}=nothing,
    rho_silicate::Real=3000.0,
    rho_melt::Real=2800.0,
    rho_fluid::Real=1000.0,
    phimax::Real=0.9999,
    eta_silicate::Real=1.0e18,
    ETA::Union{Nothing,AbstractMatrix{Float64}}=nothing,
    T_solidus_silicate::Real=1400.0,
    T_liquidus_silicate::Real=1800.0,
    L_melt::Real=4.0e5,
    F_extract_m::Union{Nothing,AbstractVector{Float64}}=nothing,
    vx::Union{Nothing,AbstractMatrix{Float64}}=nothing,
    vy::Union{Nothing,AbstractMatrix{Float64}}=nothing,
    pr::Union{Nothing,AbstractMatrix{Float64}}=nothing,
    div_v::Union{Nothing,AbstractMatrix{Float64}}=nothing,
    XH2Om::Union{Nothing,AbstractVector{Float64}}=nothing,
    XCm::Union{Nothing,AbstractVector{Float64}}=nothing,
    XNm::Union{Nothing,AbstractVector{Float64}}=nothing,
    XSm::Union{Nothing,AbstractVector{Float64}}=nothing,
    phim::Union{Nothing,AbstractVector{Float64}}=nothing,
    Xfe_bulk::Union{Nothing,AbstractVector{Float64}}=nothing,
    cfg_volatiles::Union{Nothing,VolatilesConfig}=nothing,
    spherical_metric::Bool=true,
    w3d_m::Union{Nothing,AbstractVector{<:Real}}=nothing,
    workspace=nothing,
    spherical_flow::Bool=false,
    gas_m::Union{Nothing,AbstractVector{Float64}}=nothing,
)
    spherical_flow &&
        div_v !== nothing &&
        throw(ArgumentError("spherical_flow = true does not take a div_v field"))
    if !cfg_magma.active || dt <= 0.0 || marknum <= 0
        return (;
            max_v_seg=0.0,
            n_subcycles=0,
            dt_sub=0.0,
            total_dissipation_energy=0.0,
            total_crystallized_mass=0.0,
            total_sensible_energy=0.0,
            max_compaction_pressure=0.0,
            mean_compaction_length=0.0,
            total_exsolved_volatiles=0.0,
        )
    end

    # Validate input marker bounds
    @inbounds for m in 1:marknum
        if tm[m] < 3
            rmark = distance(xm[m], ym[m], xcenter, ycenter)
            if rmark <= rplanet
                fm = Fm[m]
                if !isfinite(fm) || fm < 0.0 || fm > 1.0 + 1.0e-7
                    throw(
                        DomainError(
                            fm, "Marker melt fraction must be finite and within [0, 1]"
                        ),
                    )
                end
            end
        end
    end

    Nx_val = coords.Nx
    Ny_val = coords.Ny
    dx_val = coords.dx
    dy_val = coords.dy
    dr_min = min(dx_val, dy_val)

    has_ws = (workspace !== nothing && size(workspace.M_melt_cell) == (Ny_val, Nx_val))

    # Allocate or reset cell accumulations
    M_melt_cell =
        has_ws ? fill!(workspace.M_melt_cell, 0.0) : zeros(Float64, Ny_val, Nx_val)
    M_rock_markers =
        has_ws ? fill!(workspace.M_rock_markers, 0) : zeros(Int, Ny_val, Nx_val)
    W_cell = has_ws ? fill!(workspace.W_cell, 0.0) : zeros(Float64, Ny_val, Nx_val)
    v_seg_cell = has_ws ? fill!(workspace.v_seg_cell, 0.0) : zeros(Float64, Ny_val, Nx_val)
    F_m_cell = has_ws ? fill!(workspace.Fm_cell, 0.0) : zeros(Float64, Ny_val, Nx_val)
    g_acc_cell = has_ws ? fill!(workspace.g_acc_cell, 0.0) : zeros(Float64, Ny_val, Nx_val)
    cap_cell = has_ws ? fill!(workspace.cap_cell, 0.0) : zeros(Float64, Ny_val, Nx_val)
    T_cell = has_ws ? fill!(workspace.T_cell, 0.0) : zeros(Float64, Ny_val, Nx_val)
    drho_cell = has_ws ? fill!(workspace.drho_cell, 0.0) : zeros(Float64, Ny_val, Nx_val)
    P_comp_cell = has_ws ? fill!(workspace.P_comp, 0.0) : zeros(Float64, Ny_val, Nx_val)
    div_v_cell = has_ws ? fill!(workspace.div_v, 0.0) : zeros(Float64, Ny_val, Nx_val)

    # Bin markers into grid cells
    @inbounds for m in 1:marknum
        if tm[m] < 3
            rmark = distance(xm[m], ym[m], xcenter, ycenter)
            if rmark <= rplanet
                j_c = clamp(Int(floor(xm[m] / dx_val)) + 1, 1, Nx_val)
                i_c = clamp(Int(floor(ym[m] / dy_val)) + 1, 1, Ny_val)
                w_m = _marker_segregation_weight(m, rmark, dr_min, spherical_metric, w3d_m)
                fm_val = Fm[m]
                M_melt_cell[i_c, j_c] += fm_val * w_m
                M_rock_markers[i_c, j_c] += 1
                W_cell[i_c, j_c] += w_m
                T_cell[i_c, j_c] += tkm[m] * w_m
                cap_cell[i_c, j_c] += max(cfg_magma.phi_pack - fm_val, 0.0) * w_m
            end
        end
    end

    # The grid node takes the heat over the whole cell, also where a rim cell is part air.
    markers_full_cell = (dx_val * dy_val) / (coords.dxm * coords.dym)
    # Normalize cell averages
    @inbounds for j in 1:Nx_val, i in 1:Ny_val
        w_c = W_cell[i, j]
        if w_c > 0.0
            F_m_cell[i, j] = M_melt_cell[i, j] / w_c
            T_cell[i, j] /= w_c
        end
    end

    # Compute cell segregation velocities
    @inbounds for j in 1:Nx_val, i in 1:Ny_val
        xc = (j - 0.5) * dx_val
        yc = (i - 0.5) * dy_val
        r_c = distance(xc, yc, xcenter, ycenter)
        g_acc = if gx !== nothing && gy !== nothing
            _cell_gravity_magnitude(gx, gy, i, j, Ny_val, Nx_val)
        else
            g_surf * (r_c / rplanet)
        end
        g_acc_cell[i, j] = g_acc

        F_m = F_m_cell[i, j]
        drho = rho_silicate - rho_melt
        drho_cell[i, j] = max(drho, 0.0)

        if F_m > cfg_magma.phi_residual && g_acc > 0.0 && drho > 0.0
            v_seg_cell[i, j] = silicate_melt_segregation_velocity(
                F_m,
                drho,
                g_acc,
                cfg_magma.eta_melt;
                k_melt_ref=cfg_magma.k_melt_ref,
                phi0=cfg_magma.phi0,
                perm_exponent=cfg_magma.perm_exponent,
                phi_residual=cfg_magma.phi_residual,
                phi_crit=cfg_magma.phi_crit,
                r_grain=cfg_magma.r_grain,
                hindered_exponent=cfg_magma.hindered_exponent,
                F_perc_end=cfg_magma.F_perc_end,
                F_settle_start=cfg_magma.F_settle_start,
            )
        end
    end

    # Evaluate solid matrix divergence and dynamic compaction pressure
    if cfg_magma.compaction_active
        if div_v !== nothing
            @inbounds for j in 1:Nx_val, i in 1:Ny_val
                div_v_cell[i, j] = div_v[min(i, size(div_v, 1)), min(j, size(div_v, 2))]
            end
        elseif vx !== nothing && vy !== nothing
            _solid_divergence_cell!(
                div_v_cell, vx, vy, coords, spherical_flow, xcenter, ycenter
            )
        end

        @inbounds for j in 1:Nx_val, i in 1:Ny_val
            F_m = F_m_cell[i, j]
            if F_m > cfg_magma.phi_residual
                eta_s = if ETA !== nothing
                    i_eta = size(ETA, 1) >= Ny_val + 1 ? i + 1 : min(i, size(ETA, 1))
                    j_eta = size(ETA, 2) >= Nx_val + 1 ? j + 1 : min(j, size(ETA, 2))
                    ETA[i_eta, j_eta]
                else
                    eta_silicate
                end
                P_comp_cell[i, j] = compaction_pressure(
                    div_v_cell[i, j],
                    max(eta_s, cfg_magma.eta_solid_floor),
                    F_m;
                    bulk_ratio=cfg_magma.bulk_viscosity_ratio,
                    phi_min=cfg_magma.min_bulk_porosity,
                )
            else
                P_comp_cell[i, j] = 0.0
            end
        end
    end

    max_P_comp = cfg_magma.compaction_active ? maximum(P_comp_cell) : 0.0
    sum_delta_c = 0.0
    count_delta_c = 0
    if cfg_magma.compaction_active
        @inbounds for j in 1:Nx_val, i in 1:Ny_val
            F_m = F_m_cell[i, j]
            if F_m > cfg_magma.phi_residual
                km = silicate_melt_permeability(
                    F_m;
                    k0=cfg_magma.k_melt_ref,
                    phi0=cfg_magma.phi0,
                    n=cfg_magma.perm_exponent,
                    phi_residual=cfg_magma.phi_residual,
                    phi_crit=cfg_magma.phi_crit,
                )
                eta_s = if ETA !== nothing
                    ETA[min(i, size(ETA, 1)), min(j, size(ETA, 2))]
                else
                    eta_silicate
                end
                delta_c = compaction_length(
                    max(eta_s, cfg_magma.eta_solid_floor),
                    cfg_magma.eta_melt,
                    km,
                    F_m;
                    bulk_ratio=cfg_magma.bulk_viscosity_ratio,
                    phi_min=cfg_magma.min_bulk_porosity,
                    delta_min=cfg_magma.compaction_length_min,
                    delta_max=cfg_magma.compaction_length_max,
                )
                sum_delta_c += delta_c
                count_delta_c += 1
            end
        end
    end

    max_v = maximum(v_seg_cell)
    if cfg_magma.compaction_active
        max_v_comp = 0.0
        @inbounds for j in 1:Nx_val, i in 1:Ny_val
            F_m = F_m_cell[i, j]
            if F_m > cfg_magma.phi_residual
                km = silicate_melt_permeability(
                    F_m;
                    k0=cfg_magma.k_melt_ref,
                    phi0=cfg_magma.phi0,
                    n=cfg_magma.perm_exponent,
                    phi_residual=cfg_magma.phi_residual,
                    phi_crit=cfg_magma.phi_crit,
                )
                dPx = 0.0
                if j < Nx_val
                    dPx = max(dPx, abs(P_comp_cell[i, j] - P_comp_cell[i, j + 1]) / dx_val)
                end
                if j > 1
                    dPx = max(dPx, abs(P_comp_cell[i, j] - P_comp_cell[i, j - 1]) / dx_val)
                end
                dPy = 0.0
                if i < Ny_val
                    dPy = max(dPy, abs(P_comp_cell[i, j] - P_comp_cell[i + 1, j]) / dy_val)
                end
                if i > 1
                    dPy = max(dPy, abs(P_comp_cell[i, j] - P_comp_cell[i - 1, j]) / dy_val)
                end
                v_c = (km / (cfg_magma.eta_melt * F_m)) * hypot(dPx, dPy)
                if v_c > max_v_comp
                    max_v_comp = v_c
                end
            end
        end
        max_v = max(max_v, max_v_comp)
    end

    total_exsolved_vol = 0.0
    if cfg_magma.exsolution_active &&
        cfg_volatiles !== nothing &&
        cfg_volatiles.active &&
        XH2Om !== nothing &&
        phim !== nothing
        total_exsolved_vol = exsolve_magma_volatiles!(
            xm,
            ym,
            tm,
            tkm,
            Fm,
            marknum,
            XH2Om,
            XCm,
            XNm,
            XSm,
            phim,
            cfg_volatiles;
            pr=pr,
            xcenter=xcenter,
            ycenter=ycenter,
            rplanet=rplanet,
            dx_val=dx_val,
            dy_val=dy_val,
            Nx_val=Nx_val,
            Ny_val=Ny_val,
            rho_silicate=rho_silicate,
            rho_fluid=rho_fluid,
            phimax=phimax,
            g_surf=g_surf,
            Xfe_bulk=Xfe_bulk,
            gas_m=gas_m,
        )
    end

    if max_v <= 0.0
        return (;
            max_v_seg=0.0,
            n_subcycles=0,
            dt_sub=0.0,
            total_dissipation_energy=0.0,
            total_crystallized_mass=0.0,
            total_sensible_energy=0.0,
            max_compaction_pressure=max_P_comp,
            mean_compaction_length=count_delta_c > 0 ? sum_delta_c / count_delta_c : 0.0,
            total_exsolved_volatiles=total_exsolved_vol,
        )
    end

    # CFL calculation and subcycling
    dt_cfl = cfg_magma.cfl_melt * min(dx_val, dy_val) / max_v
    n_sub_raw = Int(ceil(dt / dt_cfl))
    if n_sub_raw > cfg_magma.max_subcycles
        @warn "CFL subcycling requires $n_sub_raw steps, capped at max_subcycles $(cfg_magma.max_subcycles); magma segregation throttled" maxlog=10
    end
    n_sub = clamp(n_sub_raw, 1, cfg_magma.max_subcycles)
    dt_sub = dt / n_sub

    # Working copy of cell melt mass for subcycling
    m_melt = has_ws ? copyto!(workspace.m_melt, M_melt_cell) : copy(M_melt_cell)
    total_diss_energy = 0.0
    total_cryst_mass = 0.0
    total_sens_energy = 0.0

    req_flux_x =
        has_ws ? fill!(workspace.req_flux_x, 0.0) : zeros(Float64, Ny_val, Nx_val - 1)
    req_flux_y =
        has_ws ? fill!(workspace.req_flux_y, 0.0) : zeros(Float64, Ny_val - 1, Nx_val)
    flux_x = has_ws ? fill!(workspace.flux_x, 0.0) : zeros(Float64, Ny_val, Nx_val - 1)
    flux_y = has_ws ? fill!(workspace.flux_y, 0.0) : zeros(Float64, Ny_val - 1, Nx_val)
    H_flux_x = has_ws ? fill!(workspace.H_flux_x, 0.0) : zeros(Float64, Ny_val, Nx_val - 1)
    H_flux_y = has_ws ? fill!(workspace.H_flux_y, 0.0) : zeros(Float64, Ny_val - 1, Nx_val)
    outflow_tot =
        has_ws ? fill!(workspace.outflow_tot, 0.0) : zeros(Float64, Ny_val, Nx_val)
    inflow_tot = has_ws ? fill!(workspace.inflow_tot, 0.0) : zeros(Float64, Ny_val, Nx_val)
    alpha_out = has_ws ? fill!(workspace.alpha_out, 1.0) : ones(Float64, Ny_val, Nx_val)
    alpha_in = has_ws ? fill!(workspace.alpha_in, 1.0) : ones(Float64, Ny_val, Nx_val)

    # Subcycling loop
    for _ in 1:n_sub
        fill!(outflow_tot, 0.0)
        fill!(inflow_tot, 0.0)
        fill!(req_flux_x, 0.0)
        fill!(req_flux_y, 0.0)

        # 1. Compute unscaled requested fluxes across East-West faces
        @inbounds for j in 1:(Nx_val - 1)
            xf = j * dx_val
            for i in 1:Ny_val
                yf = (i - 0.5) * dy_val
                dxf = xf - xcenter
                dyf = yf - ycenter
                rf = sqrt(dxf^2 + dyf^2)
                if rf > rplanet || rf < 1.0e-3
                    continue
                end

                # Outward buoyancy unit normal: opposite to gravity
                nx = if gx !== nothing && gy !== nothing
                    gx_f, gy_f = _face_gravity_ew(gx, gy, i, j, Ny_val, Nx_val)
                    g_f = hypot(gx_f, gy_f)
                    g_f > 1.0e-10 ? -gx_f / g_f : dxf / rf
                else
                    dxf / rf
                end

                vf = 0.5 * (v_seg_cell[i, j] + v_seg_cell[i, j + 1])
                uf = vf * nx
                if cfg_magma.compaction_active
                    dP_x = (P_comp_cell[i, j] - P_comp_cell[i, j + 1]) / dx_val
                    F_face_x = 0.5 * (F_m_cell[i, j] + F_m_cell[i, j + 1])
                    if F_face_x > cfg_magma.phi_residual
                        km_face_x = silicate_melt_permeability(
                            F_face_x;
                            k0=cfg_magma.k_melt_ref,
                            phi0=cfg_magma.phi0,
                            n=cfg_magma.perm_exponent,
                            phi_residual=cfg_magma.phi_residual,
                            phi_crit=cfg_magma.phi_crit,
                        )
                        uf += (km_face_x / (cfg_magma.eta_melt * F_face_x)) * dP_x
                    end
                end
                if cfg_magma.ponding_active
                    if (uf > 0.0 && T_cell[i, j + 1] < T_solidus_silicate) ||
                        (uf < 0.0 && T_cell[i, j] < T_solidus_silicate)
                        P_donor = uf > 0.0 ? P_comp_cell[i, j] : P_comp_cell[i, j + 1]
                        if !cfg_magma.eruption_active ||
                            P_donor <= cfg_magma.tensile_strength
                            uf = 0.0
                        end
                    end
                end

                donor_j = uf > 0.0 ? j : j + 1
                rec_j = uf > 0.0 ? j + 1 : j

                w_donor = W_cell[i, donor_j]
                w_rec = W_cell[i, rec_j]
                if w_donor <= 0.0 || w_rec <= 0.0
                    continue
                end

                F_donor = m_melt[i, donor_j] / w_donor
                F_mob = max(F_donor - cfg_magma.phi_residual, 0.0)
                m_avail = F_mob * w_donor

                fx = abs(uf) * (dt_sub / dx_val) * m_avail
                fx_req = uf > 0.0 ? fx : -fx
                req_flux_x[i, j] = fx_req

                if fx_req > 0.0
                    outflow_tot[i, j] += fx_req
                    inflow_tot[i, j + 1] += fx_req
                else
                    outflow_tot[i, j + 1] += -fx_req
                    inflow_tot[i, j] += -fx_req
                end
            end
        end

        # 2. Compute unscaled requested fluxes across North-South faces
        @inbounds for i in 1:(Ny_val - 1)
            yf = i * dy_val
            for j in 1:Nx_val
                xf = (j - 0.5) * dx_val
                dxf = xf - xcenter
                dyf = yf - ycenter
                rf = sqrt(dxf^2 + dyf^2)
                if rf > rplanet || rf < 1.0e-3
                    continue
                end

                ny = if gx !== nothing && gy !== nothing
                    gx_f, gy_f = _face_gravity_ns(gx, gy, i, j, Ny_val, Nx_val)
                    g_f = hypot(gx_f, gy_f)
                    g_f > 1.0e-10 ? -gy_f / g_f : dyf / rf
                else
                    dyf / rf
                end

                vf = 0.5 * (v_seg_cell[i, j] + v_seg_cell[i + 1, j])
                wf = vf * ny
                if cfg_magma.compaction_active
                    dP_y = (P_comp_cell[i, j] - P_comp_cell[i + 1, j]) / dy_val
                    F_face_y = 0.5 * (F_m_cell[i, j] + F_m_cell[i + 1, j])
                    if F_face_y > cfg_magma.phi_residual
                        km_face_y = silicate_melt_permeability(
                            F_face_y;
                            k0=cfg_magma.k_melt_ref,
                            phi0=cfg_magma.phi0,
                            n=cfg_magma.perm_exponent,
                            phi_residual=cfg_magma.phi_residual,
                            phi_crit=cfg_magma.phi_crit,
                        )
                        wf += (km_face_y / (cfg_magma.eta_melt * F_face_y)) * dP_y
                    end
                end
                if cfg_magma.ponding_active
                    if (wf > 0.0 && T_cell[i + 1, j] < T_solidus_silicate) ||
                        (wf < 0.0 && T_cell[i, j] < T_solidus_silicate)
                        P_donor = wf > 0.0 ? P_comp_cell[i, j] : P_comp_cell[i + 1, j]
                        if !cfg_magma.eruption_active ||
                            P_donor <= cfg_magma.tensile_strength
                            wf = 0.0
                        end
                    end
                end

                donor_i = wf > 0.0 ? i : i + 1
                rec_i = wf > 0.0 ? i + 1 : i

                w_donor = W_cell[donor_i, j]
                w_rec = W_cell[rec_i, j]
                if w_donor <= 0.0 || w_rec <= 0.0
                    continue
                end

                F_donor = m_melt[donor_i, j] / w_donor
                F_mob = max(F_donor - cfg_magma.phi_residual, 0.0)
                m_avail = F_mob * w_donor

                fy = abs(wf) * (dt_sub / dy_val) * m_avail
                fy_req = wf > 0.0 ? fy : -fy
                req_flux_y[i, j] = fy_req

                if fy_req > 0.0
                    outflow_tot[i, j] += fy_req
                    inflow_tot[i + 1, j] += fy_req
                else
                    outflow_tot[i + 1, j] += -fy_req
                    inflow_tot[i, j] += -fy_req
                end
            end
        end

        # 3. Multi-dimensional flux limiters per cell
        @inbounds for j in 1:Nx_val, i in 1:Ny_val
            w_c = W_cell[i, j]
            if w_c > 0.0
                F_c = m_melt[i, j] / w_c
                m_avail = max(F_c - cfg_magma.phi_residual, 0.0) * w_c
                m_cap = max(cfg_magma.phi_pack - F_c, 0.0) * w_c
                alpha_out[i, j] = if outflow_tot[i, j] > m_avail && m_avail > 0.0
                    m_avail / outflow_tot[i, j]
                else
                    (outflow_tot[i, j] > m_avail ? 0.0 : 1.0)
                end
                alpha_in[i, j] = if inflow_tot[i, j] > m_cap && m_cap > 0.0
                    m_cap / inflow_tot[i, j]
                else
                    (inflow_tot[i, j] > m_cap ? 0.0 : 1.0)
                end
            else
                alpha_out[i, j] = 0.0
                alpha_in[i, j] = 0.0
            end
        end

        # 4. Scale fluxes by joint donor-receiver limiters
        @inbounds for j in 1:(Nx_val - 1), i in 1:Ny_val
            fx_req = req_flux_x[i, j]
            if iszero(fx_req)
                flux_x[i, j] = 0.0
            else
                donor_j = fx_req > 0.0 ? j : j + 1
                rec_j = fx_req > 0.0 ? j + 1 : j
                lim = min(alpha_out[i, donor_j], alpha_in[i, rec_j])
                flux_x[i, j] = fx_req * lim
            end
        end

        @inbounds for j in 1:Nx_val, i in 1:(Ny_val - 1)
            fy_req = req_flux_y[i, j]
            if iszero(fy_req)
                flux_y[i, j] = 0.0
            else
                donor_i = fy_req > 0.0 ? i : i + 1
                rec_i = fy_req > 0.0 ? i + 1 : i
                lim = min(alpha_out[donor_i, j], alpha_in[rec_i, j])
                flux_y[i, j] = fy_req * lim
            end
        end

        # 5. Conservative update of cell melt masses
        @inbounds for j in 1:Nx_val, i in 1:Ny_val
            F_w = (j > 1) ? flux_x[i, j - 1] : 0.0
            F_e = (j < Nx_val) ? flux_x[i, j] : 0.0
            F_n = (i > 1) ? flux_y[i - 1, j] : 0.0
            F_s = (i < Ny_val) ? flux_y[i, j] : 0.0
            m_melt[i, j] += (F_w - F_e + F_n - F_s)
        end

        # 5b. Advective sensible heat enthalpy transport
        if cfg_magma.sensible_heat_transport && Q_seg_grid !== nothing
            total_sens_energy += _update_magma_sensible_heat!(
                Q_seg_grid,
                H_flux_x,
                H_flux_y,
                flux_x,
                flux_y,
                W_cell,
                T_cell,
                cfg_magma.cp_melt,
                rho_melt,
                dx_val,
                dy_val,
                dt_sub;
                dt=dt,
                Ny_val=Ny_val,
                Nx_val=Nx_val,
            )
        end

        # 6. Gravitational potential energy dissipation heating
        @inbounds for j in 1:Nx_val, i in 1:Ny_val
            w_c = W_cell[i, j]
            F_w = (j > 1) ? flux_x[i, j - 1] : 0.0
            F_e = (j < Nx_val) ? flux_x[i, j] : 0.0
            F_n = (i > 1) ? flux_y[i - 1, j] : 0.0
            F_s = (i < Ny_val) ? flux_y[i, j] : 0.0
            if w_c > 0.0
                Q_diss = _realised_flux_heating(
                    drho_cell[i, j],
                    g_acc_cell[i, j],
                    F_w,
                    F_e,
                    F_n,
                    F_s,
                    dx_val,
                    dy_val,
                    w_c * max(1.0, markers_full_cell / max(M_rock_markers[i, j], 1)),
                    dt_sub,
                )
                total_diss_energy += Q_diss * (dx_val * dy_val) * dt_sub
                if Q_seg_grid !== nothing && cfg_magma.segregation_heating
                    dQ = Q_diss * (dt_sub / dt)
                    _add_cell_source_to_p_grid!(Q_seg_grid, i, j, Ny_val, Nx_val, dQ)
                end
            end
        end

        # 7. Subsolidus/subliquidus crystallization and latent heat release
        if cfg_magma.latent_crystallization
            @inbounds for j in 1:Nx_val, i in 1:Ny_val
                w_c = W_cell[i, j]
                if w_c > 0.0
                    t_cell_val = T_cell[i, j]
                    if t_cell_val < T_liquidus_silicate
                        F_eq_cell = if t_cell_val <= T_solidus_silicate
                            0.0
                        else
                            (t_cell_val - T_solidus_silicate) /
                            max(T_liquidus_silicate - T_solidus_silicate, 1.0)
                        end
                        m_eq = w_c * F_eq_cell
                        m_excess = max(0.0, m_melt[i, j] - m_eq)
                        dm_net = m_melt[i, j] - M_melt_cell[i, j]

                        m_freeze = if cfg_magma.sill_cooling_active
                            if cfg_magma.crystallization_timescale > 0.0
                                min(
                                    m_excess,
                                    m_excess *
                                    (dt_sub / cfg_magma.crystallization_timescale),
                                )
                            else
                                m_excess
                            end
                        else
                            if (dm_net > 0.0 && m_melt[i, j] > m_eq)
                                min(dm_net, m_excess)
                            else
                                0.0
                            end
                        end

                        dT_to_liq = max(0.0, T_liquidus_silicate - t_cell_val)
                        cp_sil = 1000.0
                        m_freeze_max =
                            (rho_silicate * cp_sil * dT_to_liq * w_c) / (rho_melt * L_melt)
                        m_freeze = min(m_freeze, m_freeze_max)

                        if m_freeze > 0.0
                            m_melt[i, j] -= m_freeze
                            total_cryst_mass += m_freeze
                            F_freeze = m_freeze / w_c
                            dT_lat =
                                (rho_melt * F_freeze * L_melt) / (rho_silicate * cp_sil)
                            T_cell[i, j] = min(T_liquidus_silicate, t_cell_val + dT_lat)
                            if Q_lat_grid !== nothing
                                Q_cryst = (rho_melt * F_freeze * L_melt) / dt_sub
                                dQ_lat = Q_cryst * (dt_sub / dt)
                                _add_cell_source_to_p_grid!(
                                    Q_lat_grid, i, j, Ny_val, Nx_val, dQ_lat
                                )
                            end
                        end
                    end
                end
            end
        end
    end

    _redistribute_and_conserve_magma_markers!(
        Fm,
        F_extract_m,
        xm,
        ym,
        tm,
        marknum,
        W_cell,
        m_melt,
        M_melt_cell,
        cap_cell,
        total_cryst_mass,
        cfg_magma.phi_pack;
        xcenter=xcenter,
        ycenter=ycenter,
        rplanet=rplanet,
        dx_val=dx_val,
        dy_val=dy_val,
        Nx_val=Nx_val,
        Ny_val=Ny_val,
        dr_min=dr_min,
        spherical_metric=spherical_metric,
        w3d_m=w3d_m,
    )

    mean_delta_c = count_delta_c > 0 ? sum_delta_c / count_delta_c : 0.0
    return (;
        max_v_seg=max_v,
        n_subcycles=n_sub,
        dt_sub=dt_sub,
        total_dissipation_energy=total_diss_energy,
        total_crystallized_mass=total_cryst_mass,
        total_sensible_energy=total_sens_energy,
        max_compaction_pressure=max_P_comp,
        mean_compaction_length=mean_delta_c,
        total_exsolved_volatiles=total_exsolved_vol,
    )
end

"""
Update advective sensible heat enthalpy transport across staggered cell faces for one subcycle.

$(SIGNATURES)

Parameters
----------
Q_seg_grid : AbstractMatrix{Float64}
    Target volumetric heat source grid [W/m^3].
H_flux_x : AbstractMatrix{Float64}
    Horizontal enthalpy flux workspace [J/m].
H_flux_y : AbstractMatrix{Float64}
    Vertical enthalpy flux workspace [J/m].
flux_x : AbstractMatrix{Float64}
    Horizontal volume-weighted melt flux workspace [m].
flux_y : AbstractMatrix{Float64}
    Vertical volume-weighted melt flux workspace [m].
W_cell : AbstractMatrix{Float64}
    Cell total marker volume weights [m].
T_cell : AbstractMatrix{Float64}
    Cell mean temperatures [K].
cp_melt_val : Float64
    Specific heat capacity of silicate melt [J/(kg*K)].
rho_melt : Float64
    Density of silicate melt [kg/m^3].
dx_val : Float64
    Horizontal cell spacing [m].
dy_val : Float64
    Vertical cell spacing [m].
dt_sub : Float64
    Subcycle timestep [s].

Returns
-------
Float64
    Total absolute sensible enthalpy transferred during the subcycle [J/m].
"""
function _update_magma_sensible_heat!(
    Q_seg_grid::AbstractMatrix{Float64},
    H_flux_x::AbstractMatrix{Float64},
    H_flux_y::AbstractMatrix{Float64},
    flux_x::AbstractMatrix{Float64},
    flux_y::AbstractMatrix{Float64},
    W_cell::AbstractMatrix{Float64},
    T_cell::AbstractMatrix{Float64},
    cp_melt_val::Float64,
    rho_melt::Float64,
    dx_val::Float64,
    dy_val::Float64,
    dt_sub::Float64;
    dt::Float64,
    Ny_val::Int,
    Nx_val::Int,
)::Float64
    sub_sens_energy = 0.0
    @inbounds for j in 1:(Nx_val - 1), i in 1:Ny_val
        fx = flux_x[i, j]
        if !iszero(fx)
            donor_j = fx > 0.0 ? j : j + 1
            rec_j = fx > 0.0 ? j + 1 : j
            w_donor = W_cell[i, donor_j]
            if w_donor > 0.0
                T_donor = T_cell[i, donor_j]
                T_rec = T_cell[i, rec_j]
                delta_m = (abs(fx) / w_donor) * (dx_val * dy_val) * rho_melt
                delta_H = delta_m * cp_melt_val * (T_donor - T_rec)
                H_flux_x[i, j] = delta_H
                sub_sens_energy += abs(delta_H)
                if !iszero(delta_H)
                    Q_sens = delta_H / ((dx_val * dy_val) * dt_sub)
                    dQ_sens = Q_sens * (dt_sub / dt)
                    _add_cell_source_to_p_grid!(
                        Q_seg_grid, i, rec_j, Ny_val, Nx_val, dQ_sens
                    )
                    _add_cell_source_to_p_grid!(
                        Q_seg_grid, i, donor_j, Ny_val, Nx_val, -dQ_sens
                    )
                end
            end
        else
            H_flux_x[i, j] = 0.0
        end
    end

    @inbounds for j in 1:Nx_val, i in 1:(Ny_val - 1)
        fy = flux_y[i, j]
        if !iszero(fy)
            donor_i = fy > 0.0 ? i : i + 1
            rec_i = fy > 0.0 ? i + 1 : i
            w_donor = W_cell[donor_i, j]
            if w_donor > 0.0
                T_donor = T_cell[donor_i, j]
                T_rec = T_cell[rec_i, j]
                delta_m = (abs(fy) / w_donor) * (dx_val * dy_val) * rho_melt
                delta_H = delta_m * cp_melt_val * (T_donor - T_rec)
                H_flux_y[i, j] = delta_H
                sub_sens_energy += abs(delta_H)
                if !iszero(delta_H)
                    Q_sens = delta_H / ((dx_val * dy_val) * dt_sub)
                    dQ_sens = Q_sens * (dt_sub / dt)
                    _add_cell_source_to_p_grid!(
                        Q_seg_grid, rec_i, j, Ny_val, Nx_val, dQ_sens
                    )
                    _add_cell_source_to_p_grid!(
                        Q_seg_grid, donor_i, j, Ny_val, Nx_val, -dQ_sens
                    )
                end
            end
        else
            H_flux_y[i, j] = 0.0
        end
    end
    return sub_sens_energy
end

"""
Redistribute net cell melt changes to Lagrangian markers and enforce machine-precision conservation.

$(SIGNATURES)

Parameters
----------
Fm : AbstractVector{Float64}
    Marker silicate melt fractions.
F_extract_m : Union{AbstractVector{Float64},Nothing}
    Optional marker cumulative melt extraction fractions.
xm : AbstractVector{Float64}
    Marker horizontal coordinates [m].
ym : AbstractVector{Float64}
    Marker vertical coordinates [m].
tm : AbstractVector{<:Integer}
    Marker material phase identifiers.
marknum : Int
    Number of active markers.
W_cell : AbstractMatrix{Float64}
    Cell total marker volume weights [m].
m_melt : AbstractMatrix{Float64}
    Updated cell volume-weighted melt inventories [m].
M_melt_cell : AbstractMatrix{Float64}
    Initial cell volume-weighted melt inventories [m].
cap_cell : AbstractMatrix{Float64}
    Cell remaining volume-weighted melt capacities [m].
total_cryst_mass : Float64
    Total volume-weighted melt crystallized during subcycling [m].
phi_pack : Float64
    Maximum melt packing fraction ceiling.

Returns
-------
Nothing
    Mutates `Fm` and `F_extract_m` in place.
"""
function _redistribute_and_conserve_magma_markers!(
    Fm::AbstractVector{Float64},
    F_extract_m::Union{AbstractVector{Float64},Nothing},
    xm::AbstractVector{Float64},
    ym::AbstractVector{Float64},
    tm::AbstractVector{<:Integer},
    marknum::Int,
    W_cell::AbstractMatrix{Float64},
    m_melt::AbstractMatrix{Float64},
    M_melt_cell::AbstractMatrix{Float64},
    cap_cell::AbstractMatrix{Float64},
    total_cryst_mass::Float64,
    phi_pack::Float64;
    xcenter::Float64,
    ycenter::Float64,
    rplanet::Float64,
    dx_val::Float64,
    dy_val::Float64,
    Nx_val::Int,
    Ny_val::Int,
    dr_min::Float64,
    spherical_metric::Bool,
    w3d_m::Union{AbstractVector{Float64},Nothing},
)
    initial_sum = 0.0
    @inbounds for m in 1:marknum
        if tm[m] < 3
            rmark = distance(xm[m], ym[m], xcenter, ycenter)
            if rmark <= rplanet
                w_m = _marker_segregation_weight(m, rmark, dr_min, spherical_metric, w3d_m)
                initial_sum += Fm[m] * w_m
            end
        end
    end

    @inbounds for m in 1:marknum
        if tm[m] < 3
            rmark = distance(xm[m], ym[m], xcenter, ycenter)
            if rmark <= rplanet
                j_c = clamp(Int(floor(xm[m] / dx_val)) + 1, 1, Nx_val)
                i_c = clamp(Int(floor(ym[m] / dy_val)) + 1, 1, Ny_val)
                if W_cell[i_c, j_c] > 0.0
                    m_target = m_melt[i_c, j_c]
                    m_init = M_melt_cell[i_c, j_c]
                    dm_cell = m_target - m_init
                    fm_prev = Fm[m]
                    if dm_cell > 0.0
                        c_tot = cap_cell[i_c, j_c]
                        frac_gain = c_tot > 0.0 ? min(dm_cell / c_tot, 1.0) : 0.0
                        dX = frac_gain * max(phi_pack - fm_prev, 0.0)
                        Fm[m] = clamp(fm_prev + dX, 0.0, 1.0)
                    elseif dm_cell < 0.0
                        scale_loss = m_init > 0.0 ? max(m_target / m_init, 0.0) : 0.0
                        Fm[m] = clamp(fm_prev * scale_loss, 0.0, 1.0)
                    else
                        Fm[m] = clamp(fm_prev, 0.0, 1.0)
                    end
                    if F_extract_m !== nothing
                        F_extract_m[m] = clamp(
                            F_extract_m[m] - (Fm[m] - fm_prev), -1.0, 1.0
                        )
                    end
                end
            end
        end
    end

    target_sum = max(0.0, initial_sum - total_cryst_mass)
    _conserve_weighted_marker_fraction!(
        Fm,
        F_extract_m,
        xm,
        ym,
        tm,
        marknum,
        target_sum,
        initial_sum,
        phi_pack;
        xcenter=xcenter,
        ycenter=ycenter,
        rplanet=rplanet,
        dr_min=dr_min,
        spherical_metric=spherical_metric,
        w3d_m=w3d_m,
    )
    return nothing
end

"""
Enforce volume-weighted marker fraction conservation across eligible interior markers.

$(SIGNATURES)

Parameters
----------
X_m : AbstractVector{Float64}
    Marker volume fraction array (`Xfe_bulk` or `Fm`).
F_extract_m : Union{AbstractVector{Float64},Nothing}
    Optional marker cumulative melt extraction fractions.
xm : AbstractVector{Float64}
    Marker horizontal coordinates [m].
ym : AbstractVector{Float64}
    Marker vertical coordinates [m].
tm : AbstractVector{<:Integer}
    Marker material phase identifiers.
marknum : Int
    Number of active markers.
target_sum : Float64
    Target volume-weighted marker fraction sum [m].
initial_sum : Float64
    Initial volume-weighted marker fraction sum [m].
phi_pack : Float64
    Maximum packing fraction ceiling.
above_packing : Bool
    Whether a marker above the ceiling stays there, as for iron that formed in the rock.

Returns
-------
Nothing
    Mutates `X_m` and `F_extract_m` in place.
"""
function _conserve_weighted_marker_fraction!(
    X_m::AbstractVector{Float64},
    F_extract_m::Union{AbstractVector{Float64},Nothing},
    xm::AbstractVector{Float64},
    ym::AbstractVector{Float64},
    tm::AbstractVector{<:Integer},
    marknum::Int,
    target_sum::Float64,
    initial_sum::Float64,
    phi_pack::Float64;
    xcenter::Float64,
    ycenter::Float64,
    rplanet::Float64,
    dr_min::Float64,
    spherical_metric::Bool,
    w3d_m::Union{AbstractVector{Float64},Nothing},
    phi_dry::Union{Nothing,AbstractVector{<:Real}}=nothing,
    above_packing::Bool=false,
)
    phi_dry === nothing ||
        length(phi_dry) >= marknum ||
        throw(DimensionMismatch("length(phi_dry) must be >= marknum ($marknum)"))
    final_sum = 0.0
    @inbounds for m in 1:marknum
        if _metal_mobile_marker(tm[m], phi_dry, m)
            rmark = distance(xm[m], ym[m], xcenter, ycenter)
            if rmark <= rplanet
                w_m = _marker_segregation_weight(m, rmark, dr_min, spherical_metric, w3d_m)
                final_sum += X_m[m] * w_m
            end
        end
    end

    diff_sum = target_sum - final_sum
    if abs(diff_sum) > 1.0e-12 * max(initial_sum, 1.0e-30) && initial_sum > 0.0
        eligible_weight = 0.0
        @inbounds for m in 1:marknum
            if _metal_mobile_marker(tm[m], phi_dry, m)
                rmark = distance(xm[m], ym[m], xcenter, ycenter)
                if rmark <= rplanet
                    if (diff_sum > 0.0 && X_m[m] < phi_pack) ||
                        (diff_sum < 0.0 && X_m[m] > 0.0)
                        eligible_weight += _marker_segregation_weight(
                            m, rmark, dr_min, spherical_metric, w3d_m
                        )
                    end
                end
            end
        end
        if eligible_weight > 0.0
            rem_diff = diff_sum
            rem_weight = eligible_weight
            @inbounds for m in 1:marknum
                if _metal_mobile_marker(tm[m], phi_dry, m)
                    rmark = distance(xm[m], ym[m], xcenter, ycenter)
                    if rmark <= rplanet
                        if (diff_sum > 0.0 && X_m[m] < phi_pack) ||
                            (diff_sum < 0.0 && X_m[m] > 0.0)
                            w_m = _marker_segregation_weight(
                                m, rmark, dr_min, spherical_metric, w3d_m
                            )
                            corr = rem_diff / rem_weight
                            old_val = X_m[m]
                            most = above_packing ? max(old_val, phi_pack) : phi_pack
                            new_val = clamp(old_val + corr, 0.0, most)
                            X_m[m] = new_val
                            if F_extract_m !== nothing
                                F_extract_m[m] = clamp(
                                    F_extract_m[m] - (new_val - old_val), -1.0, 1.0
                                )
                            end
                            rem_diff -= (new_val - old_val) * w_m
                            rem_weight = max(0.0, rem_weight - w_m)
                            if abs(rem_diff) <= 1.0e-15 * initial_sum || rem_weight <= 0.0
                                break
                            end
                        end
                    end
                end
            end
        end
    end
    return nothing
end
