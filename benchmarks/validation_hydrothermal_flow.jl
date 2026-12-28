"""
    HydrothermalFlowValidation

Standalone linear-stability, 2-D polar `(r, theta)` Boussinesq-Darcy, and 1-D spherical
parameterized-Nusselt validation solvers and 2-D `Erebus.jl` benchmark harness for
buoyancy-driven hydrothermal circulation, chondritic permeability sweeps across `1e-13 m^2`,
and 3-arm spherical cell-flow geometry comparisons (Horton & Rogers 1945; Lapwood 1948;
Young et al. 1999, 2003; Travis & Schubert 2005; Zhang et al. 2005; Hernlund & Tackley 2008).
"""
module HydrothermalFlowValidation

using Erebus
using LinearAlgebra
using Logging
using Printf
using Random
using SHA
using SparseArrays
using StaticArrays
using TOML

"""
    _mean(x) -> Float64

Arithmetic mean of a non-empty real collection without requiring `Statistics`.

# Parameters
- `x`: Non-empty iterable of real numbers [arbitrary units].

# Returns
- `Float64`: Arithmetic mean in the same units as `x`.

# Raises
- `DomainError`: If `x` is empty.
"""
function _mean(x)::Float64
    isempty(x) && throw(DomainError(length(x), "Collection x must be non-empty"))
    return Float64(sum(x)) / length(x)
end

if isdefined(parentmodule(@__MODULE__), :MeltingShellValidation)
    const MSV = getfield(parentmodule(@__MODULE__), :MeltingShellValidation)
else
    include(joinpath(@__DIR__, "validation_melting_shell.jl"))
    const MSV = MeltingShellValidation
end
const PSV = MSV.PSV
const validate_record_dict = PSV.validate_record_dict

const RECORD_ID = "hydrothermal_flow"
const SUITE_RECORD_ID = "hydrothermal_flow_suite"
const DISK_THERMAL_MIN_K = 15.0
const THERMAL_SLICE_MIN_K = 4.0
const FROZEN_LID_RANGE_M = (800.0, 10_000.0)
const CORE_COOLING_MIN_K = 75.0
const ADV_RESIDUAL_MIN = 1.0e-2
const CASE_ID = "rayleigh_darcy_r40_phi0.25"
const SWEEP_CASE_ID = "chondritic_al26_r40_phi0.25"
const GEOM_CASE_ID = "spherical_cell_flow_ra300"

const YEARLENGTH_S = 31_557_600.0
const T_HALF_AL_S = 717_000.0 * 31_540_000.0
const TAU_AL_S = T_HALF_AL_S / log(2.0)
const T_HALF_CONST_S = 2.0e11 * YEARLENGTH_S
const F_AL_REF = 1.9e23
const E_AL_REF = 5.0470e-13
const RATIO_AL_CHOND = 5.0e-5
const X_FE_CI_REF = 0.182
const RHO_METAL_REF = 5450.0
const G_GRAV_REF = 6.67430e-11
const R_GAS_REF = 8.31446261815324

const R_PLANET_CASE = 40_000.0
const L_BOX_CASE = 96_000.0
const PHI_INIT_CASE = 0.25
const RHO_ROCK_CASE = 3300.0
const RHO_FLUID_CASE = 1000.0
const RHO_BULK_CASE = (1.0 - PHI_INIT_CASE) * RHO_ROCK_CASE + PHI_INIT_CASE * RHO_FLUID_CASE
const G_SURF_CASE = (4.0 * pi / 3.0) * G_GRAV_REF * RHO_BULK_CASE * R_PLANET_CASE
const RHOCP_ROCK_CASE = 3.3e6
const RHOCP_FLUID_CASE = 4.184e6
const RHOCP_BULK_CASE =
    (1.0 - PHI_INIT_CASE) * RHOCP_ROCK_CASE + PHI_INIT_CASE * RHOCP_FLUID_CASE
const K_ROCK_CASE = 3.0
const K_FLUID_CASE = 0.6
const ALPHA_FLUID_CASE = 2.0e-4
const MU_FLUID_CASE = 1.0e-3
const ETA_SOLID_CASE = 1.0e25
const ETA_ICE_CASE = 1.0e12
const K_AIR_SEALED = 1.0e-28
const T_SURF_CASE = 280.0
const DT_COND_CASE = 220.0
const RA_SUB_CASE = 45.0
const RA_SUP_CASE = 250.0
const DT_YR_CASE = 40_000.0
const N_STEPS_CASE = 150
const N_STEPS_BOUSS_CAP = 1200
const T_END_YR_CASE = DT_YR_CASE * N_STEPS_CASE
const EPS_PERT_CASE = 0.03
const DEFAULT_PHASES = (0.2, 0.7, 1.3, 2.1)
const SEED_CASE = 42
const NX_REFERENCE = 65
const NX_SUITE = 129
const NR_POLAR_REF = 72
const NTHETA_POLAR_REF = 144
const NR_CHOND_POLAR = 48
const NTHETA_CHOND_POLAR = 96
const CORE_FRAC = 0.15

const T_SURF_CHOND = 170.0
const T_MELT_ICE_CHOND = 273.0
const DT_ICE_CHOND = 4.0
const L_ICE_CHOND = 3.3355e5
const EA_WATER_CHOND = 15.0e3
const T0_WATER_CHOND = 293.15
const T_FORM_MYR_CHOND = 1.55
const T_END_MYR_CHOND = 2.95
const DT_YR_CHOND = 10_000.0
const N_STEPS_CHOND_CAP = 1600
const SWEEP_PERMS = (1.0e-15, 1.0e-14, 1.0e-13, 3.0e-13, 1.0e-12)
const GEOM_RA_SPH = 300.0
const GEOM_SEEDS = (42, 43, 44)
const GEOM_ARMS = (:disk_2d, :thermal_only, :spherical_slice)

"""
    ktotal_bruggeman(ks, kf, phi) -> Float64

Two-phase isotropic Bruggeman thermal conductivity matching `Erebus.ktotal`.

# Parameters
- `ks::Real`: Solid phase conductivity [W/(m K)].
- `kf::Real`: Fluid phase conductivity [W/(m K)].
- `phi::Real`: Pore volume fraction [-].

# Returns
- `Float64`: Effective bulk thermal conductivity [W/(m K)].

# Raises
- `DomainError`: If conductivities are non-positive or `phi` lies outside `[0, 1]`.
"""
function ktotal_bruggeman(ks::Real, kf::Real, phi::Real)::Float64
    s, f, p = Float64(ks), Float64(kf), Float64(phi)
    (isfinite(s) && s > 0.0 && isfinite(f) && f > 0.0) ||
        throw(DomainError((ks, kf), "Conductivities must be positive and finite"))
    (isfinite(p) && 0.0 <= p <= 1.0) ||
        throw(DomainError(phi, "Porosity phi must be finite and in [0, 1]"))
    b = s * (3.0 * p - 2.0) + f * (1.0 - 3.0 * p)
    return sqrt(0.5 * s * f + (b * b) / 16.0) - 0.25 * b
end

const K_BULK_CASE = ktotal_bruggeman(K_ROCK_CASE, K_FLUID_CASE, PHI_INIT_CASE)
const H_VOL_CASE = 6.0 * K_BULK_CASE * DT_COND_CASE / (R_PLANET_CASE^2)

"""
    permeability_for_rayleigh(Ra_sph; k_m=K_BULK_CASE, dT_c=DT_COND_CASE) -> Float64

Return isotropic permeability `K` [m^2] yielding spherical internal-heating Rayleigh-Darcy `Ra_sph`.

# Parameters
- `Ra_sph::Real`: Spherical internal-heating Rayleigh-Darcy number [-].
- `k_m::Float64`: Bulk conductive thermal conductivity [W/(m K)].
- `dT_c::Float64`: Conductive spherical central temperature rise `H R_p^2 / (6 k_m)` [K].

# Returns
- `Float64`: Permeability `K` [m^2].

# Raises
- `DomainError`: If `Ra_sph <= 0` or non-finite.
"""
function permeability_for_rayleigh(
    Ra_sph::Real; k_m::Float64=K_BULK_CASE, dT_c::Float64=DT_COND_CASE
)::Float64
    ra = Float64(Ra_sph)
    (isfinite(ra) && ra > 0.0) ||
        throw(DomainError(Ra_sph, "Ra_sph must be positive and finite"))
    return ra * MU_FLUID_CASE * k_m / (
        RHO_FLUID_CASE *
        G_SURF_CASE *
        ALPHA_FLUID_CASE *
        dT_c *
        R_PLANET_CASE *
        RHOCP_FLUID_CASE
    )
end

"""
    ratio_al_for_heating(H_vol; phi=PHI_INIT_CASE, t_half_s=T_HALF_CONST_S) -> Float64

Return `26Al/27Al` ratio producing volumetric heating `H_vol` [W/m^3] at `t = 0`.

# Parameters
- `H_vol::Real`: Target volumetric heat production [W/m^3].
- `phi::Float64`: Pore volume fraction in `[0, 1)` [-].
- `t_half_s::Float64`: Radionuclide half-life [s].

# Returns
- `Float64`: Initial `26Al/27Al` isotopic ratio [-].

# Raises
- `DomainError`: If `H_vol < 0`, `phi` lies outside `[0, 1)`, or `t_half_s <= 0`.
"""
function ratio_al_for_heating(
    H_vol::Real; phi::Float64=PHI_INIT_CASE, t_half_s::Float64=T_HALF_CONST_S
)::Float64
    hv = Float64(H_vol)
    (isfinite(hv) && hv >= 0.0) ||
        throw(DomainError(H_vol, "H_vol must be finite and non-negative"))
    (isfinite(phi) && 0.0 <= phi < 1.0) ||
        throw(DomainError(phi, "phi must be finite and in [0, 1)"))
    (isfinite(t_half_s) && t_half_s > 0.0) ||
        throw(DomainError(t_half_s, "t_half_s must be positive and finite"))
    tau_s = t_half_s / log(2.0)
    phi_fe =
        (X_FE_CI_REF / RHO_METAL_REF) /
        (X_FE_CI_REF / RHO_METAL_REF + (1.0 - X_FE_CI_REF) / RHO_ROCK_CASE)
    return hv * tau_s * (1.0 - X_FE_CI_REF) /
           ((1.0 - phi) * (1.0 - phi_fe) * RHO_ROCK_CASE * F_AL_REF * E_AL_REF)
end

# -----------------------------------------------------------------------------
# Exact Bessel Zeros and Four-Formulation Radial Sturm-Liouville Stability
# -----------------------------------------------------------------------------

function _bessel_j_scaled(nu::Float64, x::Float64)::Float64
    s = 1.0
    t = 1.0
    x2_4 = 0.25 * x * x
    for k in 1:120
        t *= -x2_4 / (k * (nu + k))
        s += t
        abs(t) <= eps(Float64) * abs(s) && break
    end
    return s
end

function _first_zero_bessel_j(nu::Float64)::Float64
    x_prev = max(nu, 2.0)
    f_prev = _bessel_j_scaled(nu, x_prev)
    for x in (x_prev + 0.05):0.05:(nu + 12.0)
        fx = _bessel_j_scaled(nu, x)
        if f_prev * fx <= 0.0
            lo, hi = x - 0.05, x
            flo = f_prev
            for _ in 1:80
                mid = 0.5 * (lo + hi)
                fm = _bessel_j_scaled(nu, mid)
                if flo * fm <= 0.0
                    hi = mid
                else
                    lo = mid
                    flo = fm
                end
            end
            return 0.5 * (lo + hi)
        end
        x_prev = x
        f_prev = fx
    end
    return error("Failed to bracket first Bessel zero for order nu = $nu")
end

"""
    bessel_rayleigh_darcy_exact(arm; mode=2) -> Float64

Closed-form critical Rayleigh-Darcy number on the spherical conductive rise `dT_c = H R_p^2 / (6 k_m)`
for `:sphere_3d` (`j_{l,1}^4 / [2 l (l + 1)]`), `:spherical_slice` (`z_{sqrt(m^2+1/4),1}^4 / (2 m^2)`),
and `:disk_2d` (`J_{m,1}^4 / (3 m^2)`).

# Parameters
- `arm::Symbol`: Geometry formulation (`:sphere_3d`, `:spherical_slice`, or `:disk_2d`).
- `mode::Int`: Spherical harmonic degree `l` or azimuthal wavenumber `m` in `1..6` [-].

# Returns
- `Float64`: Exact critical Rayleigh-Darcy number [-].

# Raises
- `DomainError`: If `mode` lies outside `1..6`.
- `ArgumentError`: If `arm` has no single-Bessel closed form (e.g. `:thermal_only`).
"""
function bessel_rayleigh_darcy_exact(arm::Symbol; mode::Int=2)::Float64
    1 <= mode <= 6 || throw(DomainError(mode, "Harmonic mode must lie in 1..6"))
    if arm === :sphere_3d
        z = _first_zero_bessel_j(mode + 0.5)
        return z^4 / (2.0 * mode * (mode + 1))
    elseif arm === :spherical_slice
        z = _first_zero_bessel_j(sqrt(mode^2 + 0.25))
        return z^4 / (2.0 * mode^2)
    elseif arm === :disk_2d
        z = _first_zero_bessel_j(Float64(mode))
        return z^4 / (3.0 * mode^2)
    end
    return throw(ArgumentError("Closed-form Bessel formula is not available for arm :$arm"))
end

function _sl_rayleigh_darcy_nr(arm::Symbol, m::Int, Nr::Int)::Float64
    dr = 1.0 / Nr
    r = [(i - 0.5) * dr for i in 1:Nr]
    rf = [(i - 1) * dr for i in 1:(Nr + 1)]
    L_ang = arm === :sphere_3d ? Float64(m * (m + 1)) : Float64(m^2)
    Ap = zeros(Float64, Nr, Nr)
    AT = zeros(Float64, Nr, Nr)
    for i in 1:Nr
        ri = r[i]
        rlo = rf[i]
        rhi = rf[i + 1]
        if arm in (:sphere_3d, :spherical_slice)
            wlo = i == 1 ? 0.0 : (rlo^2) / dr
            whi = i == Nr ? 2.0 * (rhi^2) / dr : (rhi^2) / dr
            Ap[i, i] = (wlo + whi) / ((ri^2) * dr) + L_ang / (ri^2)
            i > 1 && (Ap[i, i - 1] = -wlo / ((ri^2) * dr))
            i < Nr && (Ap[i, i + 1] = -whi / ((ri^2) * dr))
        else
            wlo = i == 1 ? 0.0 : rlo / dr
            whi = i == Nr ? 2.0 * rhi / dr : rhi / dr
            Ap[i, i] = (wlo + whi) / (ri * dr) + L_ang / (ri^2)
            i > 1 && (Ap[i, i - 1] = -wlo / (ri * dr))
            i < Nr && (Ap[i, i + 1] = -whi / (ri * dr))
        end
        if arm === :disk_2d
            tlo = i == 1 ? 0.0 : rlo / dr
            thi = i == Nr ? 2.0 * rhi / dr : rhi / dr
            AT[i, i] = (tlo + thi) / (ri * dr) + L_ang / (ri^2)
            i > 1 && (AT[i, i - 1] = -tlo / (ri * dr))
            i < Nr && (AT[i, i + 1] = -thi / (ri * dr))
        else
            tlo = i == 1 ? 0.0 : (rlo^2) / dr
            thi = i == Nr ? 2.0 * (rhi^2) / dr : (rhi^2) / dr
            AT[i, i] = (tlo + thi) / ((ri^2) * dr) + L_ang / (ri^2)
            i > 1 && (AT[i, i - 1] = -tlo / ((ri^2) * dr))
            i < Nr && (AT[i, i + 1] = -thi / ((ri^2) * dr))
        end
    end
    c_prod = if arm === :sphere_3d
        2.0 * m * (m + 1)
    elseif arm === :disk_2d
        3.0 * m^2
    else
        2.0 * m^2
    end
    M = c_prod .* (AT \ (Ap \ Matrix{Float64}(I, Nr, Nr)))
    return 1.0 / maximum(real.(eigvals(M)))
end

"""
    critical_rayleigh_darcy_eigenvalue(arm; mode=2, Nr_pair=(150, 300)) -> Float64

Richardson-extrapolated radial Sturm-Liouville critical Rayleigh-Darcy eigenvalue on `dT_c`.

# Parameters
- `arm::Symbol`: Geometry arm (`:sphere_3d`, `:spherical_slice`, `:thermal_only`, or `:disk_2d`).
- `mode::Int`: Azimuthal or spherical harmonic mode `1..6` [-].
- `Nr_pair::Tuple{Int,Int}`: Coarse and fine radial shell counts for `O(dr^2)` extrapolation.

# Returns
- `Float64`: Extrapolated critical Rayleigh-Darcy number [-].

# Raises
- `DomainError`: If `mode` lies outside `1..6` or `Nr_pair` fails `16 <= n1 < n2`.
- `ArgumentError`: If `arm` is unknown.
"""
function critical_rayleigh_darcy_eigenvalue(
    arm::Symbol; mode::Int=2, Nr_pair::Tuple{Int,Int}=(150, 300)
)::Float64
    1 <= mode <= 6 || throw(DomainError(mode, "Harmonic mode must lie in 1..6"))
    n1, n2 = Nr_pair
    (n1 >= 16 && n2 > n1) ||
        throw(DomainError(Nr_pair, "Nr_pair must satisfy 16 <= Nr_pair[1] < Nr_pair[2]"))
    arm in (:sphere_3d, :spherical_slice, :thermal_only, :disk_2d) ||
        throw(ArgumentError("Unsupported geometry arm :$arm"))
    v1 = _sl_rayleigh_darcy_nr(arm, mode, n1)
    v2 = _sl_rayleigh_darcy_nr(arm, mode, n2)
    rat2 = (Float64(n2) / Float64(n1))^2
    return (rat2 * v2 - v1) / (rat2 - 1.0)
end

# -----------------------------------------------------------------------------
# Standalone 2-D Polar (r, theta) Boussinesq and Chondritic Solvers
# -----------------------------------------------------------------------------

function _polar_mode_amplitudes(
    T::Matrix{Float64}, r::Vector{Float64}, th::Vector{Float64}, R_p::Float64
)::Vector{Float64}
    Nr, Ntheta = size(T)
    dth = 2.0 * pi / Ntheta
    amps = zeros(Float64, 4)
    for m in 1:4
        ac = as = w_sum = 0.0
        for i in 1:Nr
            (0.2 * R_p <= r[i] <= 0.8 * R_p) || continue
            w_sum += 1.0
            for j in 1:Ntheta
                ac += T[i, j] * cos(m * th[j]) * (dth / pi)
                as += T[i, j] * sin(m * th[j]) * (dth / pi)
            end
        end
        amps[m] = w_sum > 0.0 ? hypot(ac, as) / w_sum : 0.0
    end
    return amps
end

"""
    solve_polar_rayleigh_darcy(; Ra_sph, arm=:spherical_slice, Nr=NR_POLAR_REF, Ntheta=NTHETA_POLAR_REF, dt_yr=DT_YR_CASE, n_steps=N_STEPS_CASE, eps_pert=EPS_PERT_CASE, phases=DEFAULT_PHASES) -> NamedTuple

Standalone 2-D cell-centred staggered polar `(r, theta)` Boussinesq-Darcy streamfunction-energy solver.

# Parameters
- `Ra_sph::Real`: Spherical internal-heating Rayleigh-Darcy number [-].
- `arm::Symbol`: Geometry formulation (`:spherical_slice`, `:thermal_only`, or `:disk_2d`).
- `Nr::Int`: Radial cell count (`>= 8`) [-].
- `Ntheta::Int`: Azimuthal cell count (`>= 8`, even) [-].
- `dt_yr::Real`: Time step [yr].
- `n_steps::Int`: Number of time steps [-].
- `eps_pert::Real`: Initial dimensionless modal perturbation amplitude [-].
- `phases::NTuple{4,Float64}`: Initial phase offsets for modes `m = 1..4` [rad].

# Returns
- `NamedTuple`: Polar fields and global diagnostics (`T_core`, `T_mean_3d`, `T_mean_2d`,
  `Nu_core`, `q_rms`, `adv_power_residual`, `adv_power_residual_3d`, `div_residual`, `dom_m`,
  `mode_amp`, `init_mode_amp`, `tc_hist`, `t_hist_myr`).

# Raises
- `DomainError`: If `Ra_sph <= 0`, `Nr < 8`, `Ntheta < 8` or odd, `dt_yr <= 0`, or `n_steps < 1`.
- `ArgumentError`: If `arm` is unsupported.
"""
function solve_polar_rayleigh_darcy(;
    Ra_sph::Real,
    arm::Symbol=:spherical_slice,
    Nr::Int=NR_POLAR_REF,
    Ntheta::Int=NTHETA_POLAR_REF,
    dt_yr::Real=DT_YR_CASE,
    n_steps::Int=N_STEPS_CASE,
    eps_pert::Real=EPS_PERT_CASE,
    phases::NTuple{4,Float64}=DEFAULT_PHASES,
)
    arm in (:spherical_slice, :thermal_only, :disk_2d) ||
        throw(ArgumentError("Unsupported polar solver arm :$arm"))
    Nr >= 8 || throw(DomainError(Nr, "Nr must be at least 8"))
    (Ntheta >= 8 && iseven(Ntheta)) ||
        throw(DomainError(Ntheta, "Ntheta must be even and at least 8"))
    (isfinite(dt_yr) && dt_yr > 0.0 && n_steps >= 1) ||
        throw(DomainError((dt_yr, n_steps), "dt_yr > 0 and n_steps >= 1 required"))

    K_perm = permeability_for_rayleigh(Ra_sph)
    dr = R_PLANET_CASE / Nr
    dth = 2.0 * pi / Ntheta
    r = [(i - 0.5) * dr for i in 1:Nr]
    rf = [(i - 1) * dr for i in 1:(Nr + 1)]
    th = [(j - 0.5) * dth for j in 1:Ntheta]

    dT_base = arm === :disk_2d ? 1.5 * DT_COND_CASE : DT_COND_CASE
    ep = Float64(eps_pert)
    T = zeros(Float64, Nr, Ntheta)
    for j in 1:Ntheta, i in 1:Nr
        s = r[i] / R_PLANET_CASE
        pert =
            16.0 *
            ep *
            DT_COND_CASE *
            (s^2) *
            (1.0 - s)^2 *
            sum(cos(m * th[j] + phases[m]) for m in 1:4)
        T[i, j] = T_SURF_CASE + dT_base * (1.0 - s^2) + pert
    end
    init_amps = _polar_mode_amplitudes(T, r, th, R_PLANET_CASE)

    Npsi_r = Nr - 1
    Npsi = Npsi_r * Ntheta
    idx_psi(i, j) = (mod1(j, Ntheta) - 1) * Npsi_r + i
    eta_tilde = MU_FLUID_CASE / K_perm
    I_p = Int[]
    J_p = Int[]
    V_p = Float64[]
    for j in 1:Ntheta, i in 1:Npsi_r
        row = idx_psi(i, j)
        ri_f = rf[i + 1]
        if arm === :spherical_slice
            c_lo = eta_tilde / (dr^2)
            c_hi = eta_tilde / (dr^2)
            c_th = eta_tilde / ((ri_f^2) * (dth^2))
        else
            c_lo = r[i] * eta_tilde / (dr^2)
            c_hi = r[i + 1] * eta_tilde / (dr^2)
            c_th = eta_tilde / (ri_f * (dth^2))
        end
        push!(I_p, row)
        push!(J_p, row)
        push!(V_p, c_lo + c_hi + 2.0 * c_th)
        if i > 1
            push!(I_p, row)
            push!(J_p, idx_psi(i - 1, j))
            push!(V_p, -c_lo)
        end
        if i < Npsi_r
            push!(I_p, row)
            push!(J_p, idx_psi(i + 1, j))
            push!(V_p, -c_hi)
        end
        push!(I_p, row)
        push!(J_p, idx_psi(i, j - 1))
        push!(V_p, -c_th)
        push!(I_p, row)
        push!(J_p, idx_psi(i, j + 1))
        push!(V_p, -c_th)
    end
    F_psi = lu(sparse(I_p, J_p, V_p, Npsi, Npsi))

    dt_s = Float64(dt_yr) * YEARLENGTH_S
    Ncell = Nr * Ntheta
    idx_T(i, j) = (mod1(j, Ntheta) - 1) * Nr + i
    I_t = Int[]
    J_t = Int[]
    V_t = Float64[]
    for j in 1:Ntheta, i in 1:Nr
        row = idx_T(i, j)
        ri = r[i]
        rlo = rf[i]
        rhi = rf[i + 1]
        if arm === :disk_2d
            vol = ri * dr
            k_lo = i == 1 ? 0.0 : K_BULK_CASE * rlo / dr
            k_hi = i == Nr ? K_BULK_CASE * rhi / (0.5 * dr) : K_BULK_CASE * rhi / dr
            k_th = K_BULK_CASE * dr / (ri * (dth^2))
        else
            vol = (rhi^3 - rlo^3) / 3.0
            k_lo = i == 1 ? 0.0 : K_BULK_CASE * (rlo^2) / dr
            k_hi = i == Nr ? K_BULK_CASE * (rhi^2) / (0.5 * dr) : K_BULK_CASE * (rhi^2) / dr
            k_th = K_BULK_CASE * (rhi - rlo) / (dth^2)
        end
        diag = RHOCP_BULK_CASE / dt_s + (k_lo + k_hi + 2.0 * k_th) / vol
        push!(I_t, row)
        push!(J_t, row)
        push!(V_t, diag)
        if i > 1
            push!(I_t, row)
            push!(J_t, idx_T(i - 1, j))
            push!(V_t, -k_lo / vol)
        end
        if i < Nr
            push!(I_t, row)
            push!(J_t, idx_T(i + 1, j))
            push!(V_t, -k_hi / vol)
        end
        push!(I_t, row)
        push!(J_t, idx_T(i, j - 1))
        push!(V_t, -k_th / vol)
        push!(I_t, row)
        push!(J_t, idx_T(i, j + 1))
        push!(V_t, -k_th / vol)
    end
    F_T = lu(sparse(I_t, J_t, V_t, Ncell, Ncell))

    rhs_psi = zeros(Float64, Npsi)
    psi_grid = zeros(Float64, Nr + 1, Ntheta)
    qr = zeros(Float64, Nr + 1, Ntheta)
    qth = zeros(Float64, Nr, Ntheta)
    Q_adv = zeros(Float64, Nr, Ntheta)
    rhs_T = zeros(Float64, Ncell)
    tc_hist = zeros(Float64, n_steps)
    t_hist_myr = [(s * Float64(dt_yr)) * 1.0e-6 for s in 1:n_steps]

    for step in 1:n_steps
        for j in 1:Ntheta, i in 1:Npsi_r
            ri_f = rf[i + 1]
            g_f = G_SURF_CASE * (ri_f / R_PLANET_CASE)
            jp = mod1(j + 1, Ntheta)
            T_jp = 0.5 * (T[i, jp] + T[i + 1, jp])
            T_jm = 0.5 * (T[i, j] + T[i + 1, j])
            rhs_psi[idx_psi(i, j)] =
                -g_f * RHO_FLUID_CASE * ALPHA_FLUID_CASE * (T_jp - T_jm) / dth
        end
        sol_psi = F_psi \ rhs_psi
        fill!(psi_grid, 0.0)
        for j in 1:Ntheta, i in 1:Npsi_r
            psi_grid[i + 1, j] = sol_psi[idx_psi(i, j)]
        end

        fill!(qr, 0.0)
        for j in 1:Ntheta, i in 2:Nr
            ri_f = rf[i]
            dpsi_dth = (psi_grid[i, j] - psi_grid[i, mod1(j - 1, Ntheta)]) / dth
            qr[i, j] = arm === :spherical_slice ? dpsi_dth / (ri_f^2) : dpsi_dth / ri_f
        end
        for j in 1:Ntheta, i in 1:Nr
            dpsi_dr = (psi_grid[i + 1, j] - psi_grid[i, j]) / dr
            qth[i, j] = arm === :spherical_slice ? -dpsi_dr / r[i] : -dpsi_dr
        end

        for j in 1:Ntheta, i in 1:Nr
            ri = r[i]
            rlo = rf[i]
            rhi = rf[i + 1]
            jm = mod1(j - 1, Ntheta)
            jp = mod1(j + 1, Ntheta)
            Tp = T[i, j]
            acc = 0.0
            if arm === :spherical_slice
                vol = (rhi^3 - rlo^3) / 3.0
                i > 1 &&
                    qr[i, j] > 0.0 &&
                    (acc += (rlo^2) * qr[i, j] * (T[i - 1, j] - Tp) / vol)
                i < Nr &&
                    qr[i + 1, j] < 0.0 &&
                    (acc += (rhi^2) * (-qr[i + 1, j]) * (T[i + 1, j] - Tp) / vol)
                a_th = 0.5 * (rhi^2 - rlo^2) / (vol * dth)
                qth[i, jm] > 0.0 && (acc += a_th * qth[i, jm] * (T[i, jm] - Tp))
                qth[i, j] < 0.0 && (acc += a_th * (-qth[i, j]) * (T[i, jp] - Tp))
            else
                vol = ri * dr
                i > 1 &&
                    qr[i, j] > 0.0 &&
                    (acc += rlo * qr[i, j] * (T[i - 1, j] - Tp) / vol)
                i < Nr &&
                    qr[i + 1, j] < 0.0 &&
                    (acc += rhi * (-qr[i + 1, j]) * (T[i + 1, j] - Tp) / vol)
                a_th = dr / (vol * dth)
                qth[i, jm] > 0.0 && (acc += a_th * qth[i, jm] * (T[i, jm] - Tp))
                qth[i, j] < 0.0 && (acc += a_th * (-qth[i, j]) * (T[i, jp] - Tp))
            end
            Q_adv[i, j] = RHOCP_FLUID_CASE * acc
        end

        for j in 1:Ntheta, i in 1:Nr
            ri = r[i]
            rlo = rf[i]
            rhi = rf[i + 1]
            bc = if i == Nr
                if arm === :disk_2d
                    (K_BULK_CASE * rhi / (0.5 * dr)) * T_SURF_CASE / (ri * dr)
                else
                    (K_BULK_CASE * (rhi^2) / (0.5 * dr)) * T_SURF_CASE / ((rhi^3 - rlo^3) / 3.0)
                end
            else
                0.0
            end
            rhs_T[idx_T(i, j)] =
                RHOCP_BULK_CASE * T[i, j] / dt_s + H_VOL_CASE + Q_adv[i, j] + bc
        end
        sol_T = F_T \ rhs_T
        num_c_step = den_c_step = 0.0
        for j in 1:Ntheta, i in 1:Nr
            T[i, j] = sol_T[idx_T(i, j)]
            if r[i] <= CORE_FRAC * R_PLANET_CASE
                w = ((rf[i + 1]^3 - rf[i]^3) / 3.0) * dth
                num_c_step += w * T[i, j]
                den_c_step += w
            end
        end
        tc_hist[step] = num_c_step / den_c_step
    end

    num_c = den_c = num_3d = den_3d = num_2d = den_2d = num_q2 = 0.0
    adv_net_nat = adv_abs_nat = adv_net_3d = adv_abs_3d = div_err = div_scale = 0.0
    for j in 1:Ntheta, i in 1:Nr
        ri = r[i]
        rlo = rf[i]
        rhi = rf[i + 1]
        jm = mod1(j - 1, Ntheta)
        w3d = ((rhi^3 - rlo^3) / 3.0) * dth
        w2d = ri * dr * dth
        num_3d += w3d * T[i, j]
        den_3d += w3d
        num_2d += w2d * T[i, j]
        den_2d += w2d
        if ri <= CORE_FRAC * R_PLANET_CASE
            num_c += w3d * T[i, j]
            den_c += w3d
        end
        qri = 0.5 * (qr[i, j] + qr[i + 1, j])
        qthi = 0.5 * (qth[i, jm] + qth[i, j])
        num_q2 += w3d * (qri^2 + qthi^2)
        w_nat = arm === :spherical_slice ? w3d : w2d
        adv_net_nat += w_nat * Q_adv[i, j]
        adv_abs_nat += w_nat * abs(Q_adv[i, j])
        adv_net_3d += w3d * Q_adv[i, j]
        adv_abs_3d += w3d * abs(Q_adv[i, j])
        if arm === :spherical_slice
            f_out =
                (rhi^2) * qr[i + 1, j] * dth - (rlo^2) * qr[i, j] * dth +
                0.5 * (rhi^2 - rlo^2) * (qth[i, j] - qth[i, jm])
            f_sc =
                (rhi^2) * abs(qr[i + 1, j]) * dth +
                (rlo^2) * abs(qr[i, j]) * dth +
                0.5 * (rhi^2 - rlo^2) * (abs(qth[i, j]) + abs(qth[i, jm]))
        else
            f_out =
                rhi * qr[i + 1, j] * dth - rlo * qr[i, j] * dth +
                dr * (qth[i, j] - qth[i, jm])
            f_sc =
                rhi * abs(qr[i + 1, j]) * dth +
                rlo * abs(qr[i, j]) * dth +
                dr * (abs(qth[i, j]) + abs(qth[i, jm]))
        end
        div_err += abs(f_out)
        div_scale += f_sc
    end

    mode_amp = _polar_mode_amplitudes(T, r, th, R_PLANET_CASE)
    T_core = num_c / den_c
    T_mean_3d = num_3d / den_3d
    T_mean_2d = num_2d / den_2d
    dT_core_cond = dT_base * (1.0 - 0.6 * (CORE_FRAC^2))
    Nu_core = dT_core_cond / (T_core - T_SURF_CASE)
    q_rms = sqrt(num_q2 / den_3d)
    adv_power_residual = adv_abs_nat > 0.0 ? abs(adv_net_nat) / adv_abs_nat : 0.0
    adv_power_residual_3d = adv_abs_3d > 0.0 ? abs(adv_net_3d) / adv_abs_3d : 0.0
    div_residual = div_scale > 0.0 ? div_err / div_scale : 0.0
    return (;
        r,
        th,
        T,
        qr,
        qth,
        T_core,
        T_mean_3d,
        T_mean_2d,
        Nu_core,
        q_rms,
        adv_power_residual,
        adv_power_residual_3d,
        div_residual,
        dom_m=argmax(mode_amp),
        mode_amp,
        init_mode_amp=init_amps[2],
        tc_hist,
        t_hist_myr,
    )
end

function _water_visc_arrhenius(T::Float64)::Float64
    T <= T_MELT_ICE_CHOND && return ETA_ICE_CASE
    v = MU_FLUID_CASE * exp((EA_WATER_CHOND / R_GAS_REF) * (inv(T) - inv(T0_WATER_CHOND)))
    return clamp(v, 1.0e-5, ETA_ICE_CASE)
end

"""
    solve_polar_chondritic_planetesimal(; k0, Nr=56, Ntheta=112, t_form_myr=T_FORM_MYR_CHOND, t_end_myr=T_END_MYR_CHOND, dt_max_yr=DT_YR_CHOND) -> NamedTuple

Standalone 2-D polar `(r, theta)` spherical-slice solver for a `26Al`-heated chondritic
planetesimal starting frozen at `170 K` with `273 K` pore-ice fusion enthalpy, Arrhenius
water viscosity, and a frozen outer ice lid.

# Parameters
- `k0::Real`: Reference porous permeability [m^2].
- `Nr::Int`: Radial shell count (`>= 8`) [-].
- `Ntheta::Int`: Azimuthal cell count (`>= 8`, even) [-].
- `t_form_myr::Float64`: Formation time after CAIs [Myr].
- `t_end_myr::Float64`: End integration time after CAIs [Myr].
- `dt_max_yr::Float64`: Maximum time step [yr].

# Returns
- `NamedTuple`: Final `T_core`, `T_mean_3d`, `T_max`, `q_rms`, and `lid_thickness_m`.

# Raises
- `DomainError`: If `k0 <= 0`, `Nr < 8`, `Ntheta < 8` or odd, or `t_end_myr <= t_form_myr`.
"""
function solve_polar_chondritic_planetesimal(;
    k0::Real,
    Nr::Int=56,
    Ntheta::Int=112,
    t_form_myr::Float64=T_FORM_MYR_CHOND,
    t_end_myr::Float64=T_END_MYR_CHOND,
    dt_max_yr::Float64=DT_YR_CHOND,
)
    kv = Float64(k0)
    (isfinite(kv) && kv > 0.0) ||
        throw(DomainError(k0, "Permeability k0 must be positive and finite"))
    (Nr >= 8 && Ntheta >= 8 && iseven(Ntheta) && t_end_myr > t_form_myr) ||
        throw(DomainError((Nr, Ntheta, t_end_myr), "Invalid polar grid or time span"))

    dr = R_PLANET_CASE / Nr
    dth = 2.0 * pi / Ntheta
    r = [(i - 0.5) * dr for i in 1:Nr]
    rf = [(i - 1) * dr for i in 1:(Nr + 1)]
    th = [(j - 0.5) * dth for j in 1:Ntheta]

    T = zeros(Float64, Nr, Ntheta)
    for j in 1:Ntheta, i in 1:Nr
        s = r[i] / R_PLANET_CASE
        T[i, j] =
            T_SURF_CHOND +
            16.0 *
            1.5 *
            (s^2) *
            (1.0 - s)^2 *
            sum(cos(m * th[j] + DEFAULT_PHASES[m]) for m in 1:4)
    end

    Npsi_r = Nr - 1
    Npsi = Npsi_r * Ntheta
    idx_psi(i, j) = (mod1(j, Ntheta) - 1) * Npsi_r + i
    Ncell = Nr * Ntheta
    idx_T(i, j) = (mod1(j, Ntheta) - 1) * Nr + i

    # Precompute static spatial conduction entries (without 1/dt diagonal)
    I_k = Int[]
    J_k = Int[]
    V_k = Float64[]
    for j in 1:Ntheta, i in 1:Nr
        row = idx_T(i, j)
        rlo = rf[i]
        rhi = rf[i + 1]
        vol = (rhi^3 - rlo^3) / 3.0
        k_lo = i == 1 ? 0.0 : K_BULK_CASE * (rlo^2) / dr
        k_hi = i == Nr ? K_BULK_CASE * (rhi^2) / (0.5 * dr) : K_BULK_CASE * (rhi^2) / dr
        k_th = K_BULK_CASE * (rhi - rlo) / (dth^2)
        push!(I_k, row)
        push!(J_k, row)
        push!(V_k, (k_lo + k_hi + 2.0 * k_th) / vol)
        if i > 1
            push!(I_k, row)
            push!(J_k, idx_T(i - 1, j))
            push!(V_k, -k_lo / vol)
        end
        if i < Nr
            push!(I_k, row)
            push!(J_k, idx_T(i + 1, j))
            push!(V_k, -k_hi / vol)
        end
        push!(I_k, row)
        push!(J_k, idx_T(i, j - 1))
        push!(V_k, -k_th / vol)
        push!(I_k, row)
        push!(J_k, idx_T(i, j + 1))
        push!(V_k, -k_th / vol)
    end
    K_mat = sparse(I_k, J_k, V_k, Ncell, Ncell)

    phi_fe =
        (X_FE_CI_REF / RHO_METAL_REF) /
        (X_FE_CI_REF / RHO_METAL_REF + (1.0 - X_FE_CI_REF) / RHO_ROCK_CASE)
    q0_al = F_AL_REF * RATIO_AL_CHOND * E_AL_REF / TAU_AL_S
    L_vol = PHI_INIT_CASE * RHO_FLUID_CASE * L_ICE_CHOND

    psi_grid = zeros(Float64, Nr + 1, Ntheta)
    qr = zeros(Float64, Nr + 1, Ntheta)
    qth = zeros(Float64, Nr, Ntheta)
    rhs_psi = zeros(Float64, Npsi)
    rhs_T = zeros(Float64, Ncell)
    diag_T = zeros(Float64, Ncell)

    t_s = t_form_myr * 1.0e6 * YEARLENGTH_S
    t_end_s = t_end_myr * 1.0e6 * YEARLENGTH_S
    dt_max_s = dt_max_yr * YEARLENGTH_S
    n_step = 0

    while t_s < t_end_s - 1.0
        n_step += 1
        n_step <= 2000 || error("solve_polar_chondritic_planetesimal exceeded 2000 steps")

        # Variable-viscosity streamfunction solve with diagonal row equilibration
        I_p = Int[]
        J_p = Int[]
        V_p = Float64[]
        for j in 1:Ntheta, i in 1:Npsi_r
            row = idx_psi(i, j)
            ri_f = rf[i + 1]
            jp = mod1(j + 1, Ntheta)
            T_lo = 0.5 * (T[i, j] + T[i, jp])
            T_hi = 0.5 * (T[i + 1, j] + T[i + 1, jp])
            T_jm = 0.5 * (T[i, j] + T[i + 1, j])
            T_jp = 0.5 * (T[i, jp] + T[i + 1, jp])
            c_lo = (_water_visc_arrhenius(T_lo) / kv) / (dr^2)
            c_hi = (_water_visc_arrhenius(T_hi) / kv) / (dr^2)
            c_th_m = (_water_visc_arrhenius(T_jm) / kv) / ((ri_f^2) * (dth^2))
            c_th_p = (_water_visc_arrhenius(T_jp) / kv) / ((ri_f^2) * (dth^2))
            diag_p = c_lo + c_hi + c_th_m + c_th_p
            inv_d = inv(diag_p)
            push!(I_p, row)
            push!(J_p, row)
            push!(V_p, 1.0)
            if i > 1
                push!(I_p, row)
                push!(J_p, idx_psi(i - 1, j))
                push!(V_p, -c_lo * inv_d)
            end
            if i < Npsi_r
                push!(I_p, row)
                push!(J_p, idx_psi(i + 1, j))
                push!(V_p, -c_hi * inv_d)
            end
            push!(I_p, row)
            push!(J_p, idx_psi(i, j - 1))
            push!(V_p, -c_th_m * inv_d)
            push!(I_p, row)
            push!(J_p, idx_psi(i, j + 1))
            push!(V_p, -c_th_p * inv_d)

            g_f = G_SURF_CASE * (ri_f / R_PLANET_CASE)
            # Buoyancy active only where pore water is thawed (T > 273 K)
            T_c = 0.5 * (T_jm + T_jp)
            drho = if T_c > T_MELT_ICE_CHOND
                (-RHO_FLUID_CASE * ALPHA_FLUID_CASE * (T_jp - T_jm) / dth)
            else
                0.0
            end
            rhs_psi[row] = (g_f * drho) * inv_d
        end
        sol_psi = sparse(I_p, J_p, V_p, Npsi, Npsi) \ rhs_psi
        fill!(psi_grid, 0.0)
        for j in 1:Ntheta, i in 1:Npsi_r
            psi_grid[i + 1, j] = sol_psi[idx_psi(i, j)]
        end

        fill!(qr, 0.0)
        for j in 1:Ntheta, i in 2:Nr
            ri_f = rf[i]
            qr[i, j] =
                (psi_grid[i, j] - psi_grid[i, mod1(j - 1, Ntheta)]) / ((ri_f^2) * dth)
        end
        for j in 1:Ntheta, i in 1:Nr
            qth[i, j] = -(psi_grid[i + 1, j] - psi_grid[i, j]) / (r[i] * dr)
        end

        # Implicit conservative spherical upwind advection matrix A_adv (M-matrix)
        I_a = Int[]
        J_a = Int[]
        V_a = Float64[]
        for j in 1:Ntheta, i in 1:Nr
            row = idx_T(i, j)
            rlo = rf[i]
            rhi = rf[i + 1]
            jm = mod1(j - 1, Ntheta)
            jp = mod1(j + 1, Ntheta)
            vol = (rhi^3 - rlo^3) / 3.0
            a_th = 0.5 * (rhi^2 - rlo^2) / (vol * dth)
            diag_a = 0.0
            if i > 1 && qr[i, j] > 0.0
                w_in = RHOCP_FLUID_CASE * (rlo^2) * qr[i, j] / vol
                diag_a += w_in
                push!(I_a, row)
                push!(J_a, idx_T(i - 1, j))
                push!(V_a, -w_in)
            end
            if i < Nr && qr[i + 1, j] < 0.0
                w_in = RHOCP_FLUID_CASE * (rhi^2) * (-qr[i + 1, j]) / vol
                diag_a += w_in
                push!(I_a, row)
                push!(J_a, idx_T(i + 1, j))
                push!(V_a, -w_in)
            end
            if qth[i, jm] > 0.0
                w_in = RHOCP_FLUID_CASE * a_th * qth[i, jm]
                diag_a += w_in
                push!(I_a, row)
                push!(J_a, idx_T(i, jm))
                push!(V_a, -w_in)
            end
            if qth[i, j] < 0.0
                w_in = RHOCP_FLUID_CASE * a_th * (-qth[i, j])
                diag_a += w_in
                push!(I_a, row)
                push!(J_a, idx_T(i, jp))
                push!(V_a, -w_in)
            end
            if diag_a > 0.0
                push!(I_a, row)
                push!(J_a, row)
                push!(V_a, diag_a)
            end
        end
        KA_mat = K_mat + sparse(I_a, J_a, V_a, Ncell, Ncell)

        dt_s = min(dt_max_s, t_end_s - t_s)
        u = dt_s / TAU_AL_S
        favg = u < 1.0e-8 ? (1.0 - 0.5 * u + u^2 / 6.0) : (-expm1(-u) / u)
        q_rad =
            (1.0 - PHI_INIT_CASE) *
            (1.0 - phi_fe) *
            RHO_ROCK_CASE *
            (q0_al * exp(-t_s / TAU_AL_S) * favg) / (1.0 - X_FE_CI_REF)

        # Active-set semismooth Newton update across [273, 277] K ice fusion band
        T_it = copy(T)
        ice_reg = zeros(Int8, Nr, Ntheta)
        T_hi_ice = T_MELT_ICE_CHOND + DT_ICE_CHOND
        converged = false
        for pass in 1:40
            for j in 1:Ntheta, i in 1:Nr
                row = idx_T(i, j)
                f_n = clamp((T[i, j] - T_MELT_ICE_CHOND) / DT_ICE_CHOND, 0.0, 1.0)
                tk = T_it[i, j]
                r_now =
                    tk <= T_MELT_ICE_CHOND ? Int8(-1) : (tk >= T_hi_ice ? Int8(1) : Int8(0))
                reg = if pass == 1
                    r_now
                else
                    rp_i = ice_reg[i, j]
                    if (
                        (rp_i == Int8(-1) && r_now == Int8(1)) ||
                        (rp_i == Int8(1) && r_now == Int8(-1))
                    )
                        Int8(0)
                    else
                        r_now
                    end
                end
                ice_reg[i, j] = reg
                c_ice, q_ice = if reg == Int8(-1)
                    (0.0, -L_vol * (0.0 - f_n) / dt_s)
                elseif reg == Int8(1)
                    (0.0, -L_vol * (1.0 - f_n) / dt_s)
                else
                    f_lin = (tk - T_MELT_ICE_CHOND) / DT_ICE_CHOND
                    (L_vol / DT_ICE_CHOND, -L_vol * (f_lin - f_n) / dt_s)
                end
                bc = if i == Nr
                    (K_BULK_CASE * (rf[Nr + 1]^2) / (0.5 * dr)) * T_SURF_CHOND /
                    ((rf[Nr + 1]^3 - rf[Nr]^3) / 3.0)
                else
                    0.0
                end
                diag_T[row] = (RHOCP_BULK_CASE + c_ice) / dt_s
                rhs_T[row] =
                    RHOCP_BULK_CASE * T[i, j] / dt_s +
                    c_ice * tk / dt_s +
                    q_rad +
                    q_ice +
                    bc
            end
            sol_T = (KA_mat + spdiagm(0 => diag_T)) \ rhs_T
            max_err = 0.0
            w_damp = pass <= 10 ? 1.0 : 0.5
            for j in 1:Ntheta, i in 1:Nr
                tn = sol_T[idx_T(i, j)]
                max_err = max(max_err, abs(tn - T_it[i, j]))
                T_it[i, j] = (1.0 - w_damp) * T_it[i, j] + w_damp * tn
            end
            if max_err < 1.0e-6
                converged = true
                break
            end
        end
        converged || error(
            "solve_polar_chondritic_planetesimal enthalpy Newton loop did not converge in 40 passes",
        )
        copyto!(T, T_it)
        t_s += dt_s
    end

    num_c = den_c = num_3d = den_3d = num_q2 = r_thaw_max = 0.0
    n_thawed = 0
    for i in 1:Nr
        if sum(@view T[i, :]) / Ntheta > T_MELT_ICE_CHOND
            n_thawed += 1
            r_thaw_max = max(r_thaw_max, i == Nr ? R_PLANET_CASE : r[i])
        end
    end
    lid_m = n_thawed == 0 ? R_PLANET_CASE : max(0.0, R_PLANET_CASE - r_thaw_max)
    for j in 1:Ntheta, i in 1:Nr
        ri = r[i]
        w3d = ((rf[i + 1]^3 - rf[i]^3) / 3.0) * dth
        num_3d += w3d * T[i, j]
        den_3d += w3d
        if ri <= CORE_FRAC * R_PLANET_CASE
            num_c += w3d * T[i, j]
            den_c += w3d
        end
        qri = 0.5 * (qr[i, j] + qr[i + 1, j])
        qthi = 0.5 * (qth[i, mod1(j - 1, Ntheta)] + qth[i, j])
        num_q2 += w3d * (qri^2 + qthi^2)
    end
    return (;
        T_core=num_c / den_c,
        T_mean_3d=num_3d / den_3d,
        T_max=maximum(T),
        q_rms=sqrt(num_q2 / den_3d),
        lid_thickness_m=lid_m,
    )
end

# -----------------------------------------------------------------------------
# Standalone 1-D Spherical Parameterized-Nusselt Solver
# -----------------------------------------------------------------------------

"""
    solve_hydrothermal_sphere_1d(; R_p=R_PLANET_CASE, Nr=400, phi=PHI_INIT_CASE, k0=5.0e-13, t_form_yr=1.55e6, dt_yr=10_000.0, n_steps=120, T_init=280.0, T_surf=280.0, picard_damping=0.5, active=true, clobber_memory=false) -> NamedTuple

Standalone 1-D spherical shell finite-volume solver for parameterized `HydrothermalConfig`
effective conductivity enhancement and per-step dimensionless `k_hydro_m` relaxation.

# Parameters
- `R_p::Real`: Planetesimal radius [m].
- `Nr::Int`: Number of 1-D spherical shells (`>= 4`) [-].
- `phi::Float64`: Pore volume fraction [-].
- `k0::Float64`: Reference porous permeability [m^2].
- `t_form_yr::Float64`: Formation time after CAIs [yr].
- `dt_yr::Float64`: Time step [yr].
- `n_steps::Int`: Number of steps [-].
- `T_init::Float64`: Initial temperature [K].
- `T_surf::Float64`: Fixed outer boundary temperature [K].
- `picard_damping::Float64`: Relaxation weight in `(0, 1]` [-].
- `active::Bool`: Whether convective Nusselt enhancement is active.
- `clobber_memory::Bool`: Control flag resetting `k_prev = nothing` every step.

# Returns
- `NamedTuple`: Radial grid `r`, final `T`, `k_cell`, `T_core`, and `T_c_hist`.

# Raises
- `DomainError`: If `R_p <= 0`, `Nr < 4`, or `picard_damping` lies outside `(0, 1]`.
"""
function solve_hydrothermal_sphere_1d(;
    R_p::Real=R_PLANET_CASE,
    Nr::Int=400,
    phi::Float64=PHI_INIT_CASE,
    k0::Float64=5.0e-13,
    t_form_yr::Float64=1.55e6,
    dt_yr::Float64=10_000.0,
    n_steps::Int=120,
    T_init::Float64=280.0,
    T_surf::Float64=280.0,
    picard_damping::Real=0.5,
    active::Bool=true,
    clobber_memory::Bool=false,
)
    rp = Float64(R_p)
    damp = Float64(picard_damping)
    (isfinite(rp) && rp > 0.0) || throw(DomainError(R_p, "R_p must be positive and finite"))
    Nr >= 4 || throw(DomainError(Nr, "Nr must be at least 4"))
    (isfinite(damp) && 0.0 < damp <= 1.0) ||
        throw(DomainError(picard_damping, "picard_damping must lie in (0, 1]"))

    dr = rp / Nr
    rf = [(i - 1) * dr for i in 1:(Nr + 1)]
    r = [0.5 * (rf[i] + rf[i + 1]) for i in 1:Nr]
    V = [(4.0 * pi / 3.0) * (rf[i + 1]^3 - rf[i]^3) for i in 1:Nr]
    Af = [4.0 * pi * rf[i]^2 for i in 1:(Nr + 1)]

    rho_bulk = (1.0 - phi) * RHO_ROCK_CASE + phi * RHO_FLUID_CASE
    g_surf = (4.0 * pi / 3.0) * G_GRAV_REF * rho_bulk * rp
    rhocp_m = (1.0 - phi) * RHOCP_ROCK_CASE + phi * RHOCP_FLUID_CASE
    k_cond = ktotal_bruggeman(K_ROCK_CASE, K_FLUID_CASE, phi)

    hcfg = HydrothermalConfig(;
        active=active,
        dynamic_gravity=true,
        dynamic_layer_depth=true,
        dynamic_peclet=false,
        resolution_weighting=false,
        H_layer=rp,
        H_layer_min=100.0,
        T_surface_ref=T_surf,
        picard_damping=damp,
        cp_fluid=4184.0,
        alpha_fluid=ALPHA_FLUID_CASE,
        k_fluid_ref=K_FLUID_CASE,
        rho_fluid_ref=RHO_FLUID_CASE,
        mu_fluid_ref=MU_FLUID_CASE,
        kphi_ref=k0,
    )

    T = fill(T_init, Nr)
    k_ratio = zeros(Float64, Nr)
    k_cell = fill(k_cond, Nr)
    dt_s = dt_yr * YEARLENGTH_S
    t_s = t_form_yr * YEARLENGTH_S
    phi_fe =
        (X_FE_CI_REF / RHO_METAL_REF) /
        (X_FE_CI_REF / RHO_METAL_REF + (1.0 - X_FE_CI_REF) / RHO_ROCK_CASE)
    q0_al = F_AL_REF * RATIO_AL_CHOND * E_AL_REF / TAU_AL_S

    dl = zeros(Float64, Nr - 1)
    dd = zeros(Float64, Nr)
    du = zeros(Float64, Nr - 1)
    rhs = zeros(Float64, Nr)
    T_c_hist = zeros(Float64, n_steps)

    for step in 1:n_steps
        u = dt_s / TAU_AL_S
        favg = u < 1.0e-8 ? (1.0 - 0.5 * u + u^2 / 6.0) : (-expm1(-u) / u)
        q_rad =
            (1.0 - phi) *
            (1.0 - phi_fe) *
            RHO_ROCK_CASE *
            (q0_al * exp(-t_s / TAU_AL_S) * favg) / (1.0 - X_FE_CI_REF)

        for i in 1:Nr
            g_loc = g_surf * (r[i] / rp)
            if active && T[i] > 273.0 && T[i] > T_surf && phi > 0.0 && g_loc > 0.0
                k_prev_arg =
                    (!clobber_memory && k_ratio[i] > 0.0) ? (k_ratio[i] * k_cond) : nothing
                k_eff = apply_hydrothermal_convection_closure(
                    k_cond,
                    T[i],
                    phi,
                    1;
                    cfg=hcfg,
                    K=k0,
                    Pe_cell=0.0,
                    k_prev=k_prev_arg,
                    tmfluidphase_val=273.0,
                    H_eff=max(rp, 100.0),
                    gravity=g_loc,
                    active=true,
                    phim0=phi,
                )
                k_ratio[i] = k_eff / k_cond
                k_cell[i] = k_eff
            else
                k_ratio[i] = 0.0
                k_cell[i] = k_cond
            end
        end

        fill!(dl, 0.0)
        fill!(du, 0.0)
        for i in 1:Nr
            dd[i] = V[i] * rhocp_m / dt_s
            rhs[i] = V[i] * (rhocp_m * T[i] / dt_s + q_rad)
        end
        for i in 1:(Nr - 1)
            d1 = rf[i + 1] - r[i]
            d2 = r[i + 1] - rf[i + 1]
            kf = (d1 + d2) / (d1 / k_cell[i] + d2 / k_cell[i + 1])
            cond = Af[i + 1] * kf / (d1 + d2)
            dd[i] += cond
            dd[i + 1] += cond
            du[i] -= cond
            dl[i] -= cond
        end
        cond_surf = Af[Nr + 1] * k_cell[Nr] / (rp - r[Nr])
        dd[Nr] += cond_surf
        rhs[Nr] += cond_surf * T_surf

        for i in 2:Nr
            w = dl[i - 1] / dd[i - 1]
            dd[i] -= w * du[i - 1]
            rhs[i] -= w * rhs[i - 1]
        end
        T[Nr] = rhs[Nr] / dd[Nr]
        for i in (Nr - 1):-1:1
            T[i] = (rhs[i] - du[i] * T[i + 1]) / dd[i]
        end
        t_s += dt_s
        T_c_hist[step] = T[1]
    end

    num_c = den_c = 0.0
    for i in 1:Nr
        r[i] <= CORE_FRAC * rp || continue
        num_c += V[i] * T[i]
        den_c += V[i]
    end
    return (; r, T, k_cell, T_core=num_c / den_c, T_c_hist)
end

# -----------------------------------------------------------------------------
# 2-D Erebus Configuration Builders, Literal Guards, and Runners
# -----------------------------------------------------------------------------

"""
    make_boussinesq_case_config(; kwargs...) -> SimulationConfig

Build `SimulationConfig` for the quasi-steady Boussinesq Rayleigh-Darcy planetesimal benchmark.

# Returns
- `SimulationConfig`: Configured 2-D planetesimal simulation object.
"""
function make_boussinesq_case_config(;
    Nx::Int=NX_REFERENCE,
    Ra_sph::Float64=RA_SUP_CASE,
    arm::Symbol=:spherical_slice,
    phi_init::Float64=PHI_INIT_CASE,
    T_surf::Float64=T_SURF_CASE,
    alpha_f::Float64=ALPHA_FLUID_CASE,
    dt_yr::Float64=DT_YR_CASE,
    n_steps::Int=N_STEPS_BOUSS_CAP,
    t_end_yr::Float64=T_END_YR_CASE,
    seed::Int=SEED_CASE,
    thermal_buoyancy::Bool=true,
    k_air_perm::Float64=K_AIR_SEALED,
)::SimulationConfig
    arm in (:spherical_slice, :thermal_only, :disk_2d) ||
        throw(ArgumentError("Unsupported arm :$arm"))
    K_perm = permeability_for_rayleigh(Ra_sph)
    sph_metric = arm !== :disk_2d
    sph_flow = arm === :spherical_slice
    rat_al = ratio_al_for_heating(H_VOL_CASE; phi=phi_init)
    k_air = ktotal_bruggeman(K_ROCK_CASE, K_FLUID_CASE, phi_init)
    rho_bulk = (1.0 - phi_init) * RHO_ROCK_CASE + phi_init * RHO_FLUID_CASE

    return SimulationConfig(;
        grid=GridConfig(; xsize=L_BOX_CASE, ysize=L_BOX_CASE, Nx=Nx, Ny=Nx),
        geometry=GeometryConfig(;
            rplanet=R_PLANET_CASE,
            rcrust=R_PLANET_CASE,
            xcenter=L_BOX_CASE / 2.0,
            ycenter=L_BOX_CASE / 2.0,
            spherical_metric=sph_metric,
            spherical_flow=sph_flow,
            metric_regularization_cells=0.5,
            gravity_mode=:enclosed_mass,
        ),
        time=TimeConfig(;
            start_time=0.0,
            endtime=t_end_yr - 1.0,
            dt_initial=dt_yr,
            dt_longest=dt_yr,
            dxymax=0.5,
            dxymax_fluid=1.0,
            DTmax=500.0,
            n_steps=n_steps,
        ),
        solver=SolverConfig(;
            seed=seed,
            randomize_composition=false,
            dphimax=1.0,
            hydromech_solver=:direct,
            darcy_elimination=true,
        ),
        thermodynamics=ThermalConfig(;
            hr_al=true,
            hr_fe=false,
            t_half_al=T_HALF_CONST_S,
            ratio_al=rat_al,
            phim0=phi_init,
            tmfluidphase=200.0,
            ice_latent_heat=false,
            fluid_viscosity_mode=:constant,
            fluid_viscosity_eta0=MU_FLUID_CASE,
            thermal_buoyancy=thermal_buoyancy,
            surface_radiation=false,
            surface_temperature=:fixed,
        ),
        materials=MaterialConfig(;
            rhosolidm=SVector(RHO_ROCK_CASE, RHO_ROCK_CASE, 1.0),
            rhofluidm=SVector(RHO_FLUID_CASE, RHO_FLUID_CASE, 1.0),
            etasolidm=SVector(ETA_SOLID_CASE, ETA_SOLID_CASE, 1.0e18),
            etasolidmm=SVector(ETA_SOLID_CASE, ETA_SOLID_CASE, 1.0e18),
            etafluidm=SVector(MU_FLUID_CASE, MU_FLUID_CASE, MU_FLUID_CASE),
            etafluidmm=SVector(MU_FLUID_CASE, MU_FLUID_CASE, MU_FLUID_CASE),
            cohessolidm=SVector(1.0e15, 1.0e15, 1.0e15),
            tenssolidm=SVector(1.0e15, 1.0e15, 1.0e15),
            ksolidm=SVector(K_ROCK_CASE, K_ROCK_CASE, k_air),
            kfluidm=SVector(K_FLUID_CASE, K_FLUID_CASE, k_air),
            rhocpsolidm=SVector(RHOCP_ROCK_CASE, RHOCP_ROCK_CASE, 3.0e6),
            rhocpfluidm=SVector(RHOCP_FLUID_CASE, RHOCP_FLUID_CASE, 3.0e6),
            alphasolidm=SVector(0.0, 0.0, 0.0),
            alphafluidm=SVector(alpha_f, alpha_f, 0.0),
            kphim0=SVector(K_perm, K_perm, k_air_perm),
            tkm0=SVector(T_surf, T_surf, T_surf),
            XWsolidm_init=SVector(0.0, 0.0, NaN),
        ),
        poroelasticity=PoroelasticConfig(;
            betasolid=1.0e-16, betafluid=1.0e-16, phimin=1.0e-4, hydrofracture=false
        ),
        porosity=PorosityConfig(; model=:none),
        reaction=ReactionConfig(;
            active=false,
            hydration_active=false,
            dehydration_active=false,
            fluid_overpressure_coupling=false,
        ),
        hydrothermal=HydrothermalConfig(; active=false),
        accretion=AccretionConfig(; active=false, rho_bulk=rho_bulk),
        venting=VentingConfig(; active=false, ice_sealing=false),
        melting=MeltingConfig(; active=false),
        coreformation=CoreFormationConfig(;
            percolation_active=false, settling_active=false
        ),
        disk=DiskConfig(;
            enabled=true, model=:fixed, t_ambient=T_surf, dispersal_active=false
        ),
        output=OutputConfig(;
            mode=:telemetry,
            telemetrystep=1,
            savematstep=n_steps + 100,
            visstep=n_steps + 100,
            save_final=false,
        ),
    )
end

"""
    make_chondritic_sweep_config(; Nx=NX_REFERENCE, k0=1.0e-13, seed=SEED_CASE) -> SimulationConfig

Build `SimulationConfig` for the transient `26Al` chondritic permeability sweep case.

# Returns
- `SimulationConfig`: Configured 2-D chondritic planetesimal simulation object.
"""
function make_chondritic_sweep_config(;
    Nx::Int=NX_REFERENCE,
    k0::Float64=1.0e-13,
    seed::Int=SEED_CASE,
    n_steps::Int=N_STEPS_CHOND_CAP,
)::SimulationConfig
    return SimulationConfig(;
        grid=GridConfig(; xsize=L_BOX_CASE, ysize=L_BOX_CASE, Nx=Nx, Ny=Nx),
        geometry=GeometryConfig(;
            rplanet=R_PLANET_CASE,
            rcrust=R_PLANET_CASE,
            xcenter=L_BOX_CASE / 2.0,
            ycenter=L_BOX_CASE / 2.0,
            spherical_metric=true,
            spherical_flow=true,
            metric_regularization_cells=0.5,
            gravity_mode=:enclosed_mass,
        ),
        time=TimeConfig(;
            start_time=T_FORM_MYR_CHOND * 1.0e6,
            endtime=T_END_MYR_CHOND * 1.0e6 - 1.0,
            dt_initial=DT_YR_CHOND,
            dt_longest=DT_YR_CHOND,
            dxymax=0.5,
            dxymax_fluid=1.0,
            DTmax=500.0,
            n_steps=n_steps,
        ),
        solver=SolverConfig(;
            seed=seed,
            randomize_composition=false,
            dphimax=1.0,
            hydromech_solver=:direct,
            darcy_elimination=true,
        ),
        thermodynamics=ThermalConfig(;
            hr_al=true,
            hr_fe=false,
            ratio_al=RATIO_AL_CHOND,
            phim0=PHI_INIT_CASE,
            tmfluidphase=T_MELT_ICE_CHOND,
            dT_ice=DT_ICE_CHOND,
            Lᶠ=L_ICE_CHOND,
            rho_ice=RHO_FLUID_CASE,
            ice_latent_heat=true,
            fluid_viscosity_mode=:arrhenius,
            fluid_viscosity_eta0=MU_FLUID_CASE,
            fluid_viscosity_Ea=EA_WATER_CHOND,
            fluid_viscosity_T0=T0_WATER_CHOND,
            thermal_buoyancy=true,
            surface_radiation=false,
            surface_temperature=:fixed,
        ),
        materials=MaterialConfig(;
            rhosolidm=SVector(RHO_ROCK_CASE, RHO_ROCK_CASE, 1.0),
            rhofluidm=SVector(RHO_FLUID_CASE, RHO_FLUID_CASE, 1.0),
            etasolidm=SVector(ETA_SOLID_CASE, ETA_SOLID_CASE, 1.0e18),
            etasolidmm=SVector(ETA_SOLID_CASE, ETA_SOLID_CASE, 1.0e18),
            etafluidm=SVector(ETA_ICE_CASE, ETA_ICE_CASE, MU_FLUID_CASE),
            etafluidmm=SVector(MU_FLUID_CASE, MU_FLUID_CASE, MU_FLUID_CASE),
            cohessolidm=SVector(1.0e15, 1.0e15, 1.0e15),
            tenssolidm=SVector(1.0e15, 1.0e15, 1.0e15),
            ksolidm=SVector(K_ROCK_CASE, K_ROCK_CASE, K_BULK_CASE),
            kfluidm=SVector(K_FLUID_CASE, K_FLUID_CASE, K_BULK_CASE),
            rhocpsolidm=SVector(RHOCP_ROCK_CASE, RHOCP_ROCK_CASE, 3.0e6),
            rhocpfluidm=SVector(RHOCP_FLUID_CASE, RHOCP_FLUID_CASE, 3.0e6),
            alphasolidm=SVector(0.0, 0.0, 0.0),
            alphafluidm=SVector(ALPHA_FLUID_CASE, ALPHA_FLUID_CASE, 0.0),
            kphim0=SVector(k0, k0, K_AIR_SEALED),
            tkm0=SVector(T_SURF_CHOND, T_SURF_CHOND, T_SURF_CHOND),
            XWsolidm_init=SVector(0.0, 0.0, NaN),
        ),
        poroelasticity=PoroelasticConfig(;
            betasolid=1.0e-15, betafluid=1.0e-15, phimin=1.0e-4, hydrofracture=false
        ),
        porosity=PorosityConfig(; model=:none),
        reaction=ReactionConfig(;
            active=false,
            hydration_active=false,
            dehydration_active=false,
            fluid_overpressure_coupling=false,
        ),
        hydrothermal=HydrothermalConfig(; active=false),
        accretion=AccretionConfig(; active=false, rho_bulk=RHO_BULK_CASE),
        venting=VentingConfig(; active=false, ice_sealing=false),
        melting=MeltingConfig(; active=false),
        coreformation=CoreFormationConfig(;
            percolation_active=false, settling_active=false
        ),
        disk=DiskConfig(;
            enabled=true, model=:fixed, t_ambient=T_SURF_CHOND, dispersal_active=false
        ),
        output=OutputConfig(;
            mode=:telemetry,
            telemetrystep=1,
            savematstep=N_STEPS_CHOND_CAP + 100,
            visstep=N_STEPS_CHOND_CAP + 100,
            save_final=false,
        ),
    )
end

"""
    check_reference_literals_match_config(cfg) -> Tuple{Bool,Vector{String}}

Verify that constitutive literals of `solve_polar_rayleigh_darcy` match `cfg`.

# Returns
- `Tuple{Bool,Vector{String}}`: Pass flag and vector of mismatch descriptions.
"""
function check_reference_literals_match_config(cfg::SimulationConfig)
    errs = String[]
    isapprox(cfg.thermodynamics.phim0, PHI_INIT_CASE; rtol=1.0e-12) ||
        push!(errs, "phim0 ($(cfg.thermodynamics.phim0)) != $PHI_INIT_CASE")
    isapprox(cfg.disk.t_ambient, T_SURF_CASE; rtol=1.0e-12) ||
        push!(errs, "t_ambient ($(cfg.disk.t_ambient)) != $T_SURF_CASE")
    isapprox(cfg.materials.alphafluidm[1], ALPHA_FLUID_CASE; rtol=1.0e-12) ||
        push!(errs, "alphafluidm[1] ($(cfg.materials.alphafluidm[1])) != $ALPHA_FLUID_CASE")
    cfg.thermodynamics.thermal_buoyancy || push!(errs, "thermal_buoyancy must be true")
    isapprox(cfg.materials.rhocpfluidm[1], RHOCP_FLUID_CASE; rtol=1.0e-12) ||
        push!(errs, "rhocpfluidm[1] != $RHOCP_FLUID_CASE")
    isapprox(cfg.materials.ksolidm[1], K_ROCK_CASE; rtol=1.0e-12) ||
        push!(errs, "ksolidm[1] != $K_ROCK_CASE")
    isapprox(cfg.materials.kfluidm[1], K_FLUID_CASE; rtol=1.0e-12) ||
        push!(errs, "kfluidm[1] != $K_FLUID_CASE")
    return (isempty(errs), errs)
end

function _thermal_step_energy_residual(
    st::SimulationState, coords::GridCoordinates, cfg::SimulationConfig
)::Float64
    cfg.thermodynamics.ice_latent_heat && return 0.0
    g = st.grids
    fixed = cfg.thermodynamics.surface_temperature === :fixed ? g.fixed_tk : nothing
    Ny1, Nx1 = size(g.tk1)
    RT = zeros(Float64, Ny1 * Nx1)
    LT = Erebus.assemble_thermal_lse!(
        g.tk1,
        g.RHOCP,
        g.KX,
        g.KY,
        g.HR,
        g.HA,
        g.HS,
        g.DHP,
        RT,
        st.dt;
        coords=coords,
        Q_metric=g.Q_metric,
        Q_lat=g.Q_lat_grid,
        Q_seg=g.Q_seg_grid,
        Q_fluid=g.Q_fluid_grid,
        fixed=fixed,
    )
    t_solve = g.tk1 .+ g.DT0
    t_solve[:, 1] .= @view t_solve[:, 2]
    t_solve[:, Nx1] .= @view t_solve[:, Nx1 - 1]
    t_solve[1, 2:(Nx1 - 1)] .= @view t_solve[2, 2:(Nx1 - 1)]
    t_solve[Ny1, 2:(Nx1 - 1)] .= @view t_solve[Ny1 - 1, 2:(Nx1 - 1)]
    res = LT * vec(t_solve) .- RT
    return norm(res) / max(norm(RT), 1.0e-60)
end

"""
    surface_leak(rock, qx, qy) -> Float64

Mean Darcy speed through the faces between a cell of rock and a cell of air.

The markers move after the solve that gives the flow. So a cell counts only if its share of rock is
more than 0.1 away from one half: with 16 markers per cell, 1 marker that moves does not turn such a
cell from rock into air. The flow through the other faces of the surface stays unseen.

# Arguments
- `rock`: share of rock in the cells of the P nodes [-]
- `qx`, `qy`: Darcy flux through the right and the lower face of each cell [m/s]

# Returns
- `Float64`: mean of the absolute flux [m/s]; `NaN` without a surface, or if less than half of its
  faces count
"""
function surface_leak(rock::Matrix{Float64}, qx::Matrix{Float64}, qy::Matrix{Float64})
    total, faces, surface = 0.0, 0, 0
    for k in CartesianIndices(rock), (q, step) in ((qx, (0, 1)), (qy, (1, 0)))
        there = k + CartesianIndex(step)
        checkbounds(Bool, rock, there) || continue
        low, high = minmax(rock[k], rock[there])
        surface += low < 0.5 <= high
        if low < 0.4 && high > 0.6
            total += abs(q[k])
            faces += 1
        end
    end
    return 2 * faces < surface ? NaN : total / faces
end

function _extract_2d_hydrothermal_diagnostics(
    st::SimulationState,
    coords::GridCoordinates,
    cfg::SimulationConfig,
    m_w0::Float64,
    out_dir::String,
)
    xc = cfg.geometry.xcenter
    yc = cfg.geometry.ycenter
    rp = cfg.geometry.rplanet
    mk = st.markers.core
    num_c = den_c = num_3d = den_3d = num_2d = den_2d = m_w1 = T_max_m = r_thaw_max = 0.0
    n_lid = 48
    dr_lid = rp / n_lid
    lid_num = zeros(Float64, n_lid)
    lid_den = zeros(Float64, n_lid)
    for m in 1:length(st.markers)
        mk.tm[m] < 3 || continue
        rm = hypot(mk.xm[m] - xc, mk.ym[m] - yc)
        w3d = 2.0 * rm
        Tm = mk.tkm[m]
        T_max_m = max(T_max_m, Tm)
        if rm < rp
            b_lid = clamp(Int(floor(rm / dr_lid)) + 1, 1, n_lid)
            lid_num[b_lid] += w3d * Tm
            lid_den[b_lid] += w3d
        end
        num_3d += w3d * Tm
        den_3d += w3d
        num_2d += Tm
        den_2d += 1.0
        if rm <= CORE_FRAC * rp
            num_c += w3d * Tm
            den_c += w3d
        end
        m_w1 += mk.phim[m] * RHO_FLUID_CASE * w3d
    end
    n_thawed_lid = 0
    for b_lid in 1:n_lid
        if lid_den[b_lid] > 0.0 && (lid_num[b_lid] / lid_den[b_lid] > T_MELT_ICE_CHOND)
            n_thawed_lid += 1
            r_thaw_max = max(r_thaw_max, b_lid == n_lid ? rp : (b_lid - 0.5) * dr_lid)
        end
    end
    lid_m = n_thawed_lid == 0 ? rp : max(0.0, rp - r_thaw_max)

    g = st.grids
    num_q2 = den_q = adv_net_3d = adv_abs_3d = 0.0
    for j in 2:(coords.Nx1 - 1), i in 2:(coords.Ny1 - 1)
        r_node = hypot(coords.xp[j] - xc, coords.yp[i] - yc)
        _, _, _, _, wP = Erebus.flow_metric_face_weights(
            i, j, coords; xcenter=xc, ycenter=yc
        )
        qfl = g.Q_fluid_grid === nothing ? 0.0 : g.Q_fluid_grid[i, j]
        adv_net_3d += wP * qfl * coords.dx * coords.dy
        adv_abs_3d += wP * abs(qfl) * coords.dx * coords.dy
        qxc = 0.5 * (g.qxD[i, j - 1] + g.qxD[i, j])
        qyc = 0.5 * (g.qyD[i - 1, j] + g.qyD[i, j])
        if r_node <= rp - coords.dx
            num_q2 += wP * (qxc^2 + qyc^2)
            den_q += wP
        end
    end

    # Parse telemetry peak temperature trajectory if present
    tel_path = joinpath(out_dir, "telemetry.csv")
    t_myr_hist = Float64[]
    tpeak_hist = Float64[]
    if isfile(tel_path)
        lines = readlines(tel_path)
        if length(lines) >= 2
            hdr = split(lines[1], ',')
            it = findfirst(==("time_Ma"), hdr)
            imax = findfirst(==("T_peak"), hdr)
            (it !== nothing && imax !== nothing) ||
                error("telemetry.csv missing required columns time_Ma and T_peak: $hdr")
            for ln in @view lines[2:end]
                isempty(strip(ln)) && continue
                cols = split(ln, ',')
                push!(t_myr_hist, parse(Float64, cols[it]))
                push!(tpeak_hist, parse(Float64, cols[imax]))
            end
        end
    end

    T_core = num_c / den_c
    T_mean_3d = num_3d / den_3d
    T_mean_2d = num_2d / den_2d
    dT_base = cfg.geometry.spherical_metric ? DT_COND_CASE : 1.5 * DT_COND_CASE
    dT_core_cond = dT_base * (1.0 - 0.6 * (CORE_FRAC^2))
    Nu_core = if isfinite(T_core) && T_core > cfg.disk.t_ambient
        dT_core_cond / (T_core - cfg.disk.t_ambient)
    else
        NaN
    end
    q_rms = sqrt(num_q2 / den_q)
    adv_power_residual = adv_abs_3d > 0.0 ? abs(adv_net_3d) / adv_abs_3d : 0.0
    water_mass_drift = abs(m_w1 - m_w0) / m_w0
    thermal_lse_residual = _thermal_step_energy_residual(st, coords, cfg)
    surface_q_leak = surface_leak(first(Erebus.rock_cells(mk, coords)), g.qxD, g.qyD)

    return (;
        state=st,
        coords,
        dx=coords.dx,
        t_final_yr=st.timesum / YEARLENGTH_S,
        n_steps_taken=st.timestep,
        T_core,
        T_mean_3d,
        T_mean_2d,
        T_max=T_max_m,
        Nu_core,
        q_rms,
        adv_power_residual,
        water_mass_drift,
        thermal_lse_residual,
        surface_q_leak,
        lid_thickness_m=lid_m,
        t_myr_hist,
        tpeak_hist,
    )
end

"""
    seed_phases(seed) -> NTuple{4,Float64}

Return modal phase offsets for `seed` (`DEFAULT_PHASES` for `SEED_CASE`, RNG-derived otherwise).

# Returns
- `NTuple{4,Float64}`: Phase angles in `[0, 2 pi)` [rad].
"""
function seed_phases(seed::Int)::NTuple{4,Float64}
    seed == SEED_CASE && return DEFAULT_PHASES
    rng = MersenneTwister(seed + 1000)
    return ntuple(_ -> 2.0 * pi * rand(rng), 4)
end

"""
    run_boussinesq_case(; Nx=NX_REFERENCE, Ra_sph=RA_SUP_CASE, arm=:spherical_slice, dt_yr=DT_YR_CASE, n_steps=N_STEPS_BOUSS_CAP, t_end_yr=T_END_YR_CASE, eps_pert=EPS_PERT_CASE, seed=SEED_CASE, thermal_buoyancy=true, k_air_perm=K_AIR_SEALED) -> NamedTuple

Run 2-D `Erebus.jl` on the quasi-steady Boussinesq Rayleigh-Darcy planetesimal case.

# Returns
- `NamedTuple`: Final state, coordinates, and 3-D hydrothermal diagnostics.
"""
function run_boussinesq_case(;
    Nx::Int=NX_REFERENCE,
    Ra_sph::Float64=RA_SUP_CASE,
    arm::Symbol=:spherical_slice,
    dt_yr::Float64=DT_YR_CASE,
    n_steps::Int=N_STEPS_BOUSS_CAP,
    t_end_yr::Float64=T_END_YR_CASE,
    eps_pert::Float64=EPS_PERT_CASE,
    seed::Int=SEED_CASE,
    thermal_buoyancy::Bool=true,
    k_air_perm::Float64=K_AIR_SEALED,
)
    cfg = make_boussinesq_case_config(;
        Nx=Nx,
        Ra_sph=Ra_sph,
        arm=arm,
        dt_yr=dt_yr,
        n_steps=n_steps,
        t_end_yr=t_end_yr,
        seed=seed,
        thermal_buoyancy=thermal_buoyancy,
        k_air_perm=k_air_perm,
    )
    return mktempdir() do out
        st0, coords, _, tel, _ = init_simulation(cfg; output_path=out)
        tel !== nothing && close(tel)
        xc = cfg.geometry.xcenter
        yc = cfg.geometry.ycenter
        rp = cfg.geometry.rplanet
        dT_base = arm === :disk_2d ? 1.5 * DT_COND_CASE : DT_COND_CASE
        phases = seed_phases(seed)

        m_w0 = 0.0
        for m in 1:length(st0.markers)
            st0.markers.core.tm[m] < 3 || continue
            dxm = st0.markers.core.xm[m] - xc
            dym = st0.markers.core.ym[m] - yc
            rm = hypot(dxm, dym)
            s = min(rm / rp, 1.0)
            thm = atan(dym, dxm)
            pert =
                16.0 *
                eps_pert *
                DT_COND_CASE *
                (s^2) *
                (1.0 - s)^2 *
                sum(cos(k * thm + phases[k]) for k in 1:4)
            st0.markers.core.tkm[m] = T_SURF_CASE + dT_base * (1.0 - s^2) + pert
            m_w0 += st0.markers.core.phim[m] * RHO_FLUID_CASE * (2.0 * rm)
        end
        for j in 1:coords.Nx1, i in 1:coords.Ny1
            dxp = coords.xp[j] - xc
            dyp = coords.yp[i] - yc
            r_node = hypot(dxp, dyp)
            if r_node < rp
                s = r_node / rp
                thp = atan(dyp, dxp)
                pert =
                    16.0 *
                    eps_pert *
                    DT_COND_CASE *
                    (s^2) *
                    (1.0 - s)^2 *
                    sum(cos(k * thp + phases[k]) for k in 1:4)
                st0.grids.tk1[i, j] = T_SURF_CASE + dT_base * (1.0 - s^2) + pert
            else
                st0.grids.tk1[i, j] = T_SURF_CASE
            end
        end
        st0.grids.tk2 .= st0.grids.tk1
        st0.timestep = 0
        st0.timesum = 0.0
        ckpt = joinpath(out, "init_state.jld2")
        Erebus.save_state(ckpt, st0, coords, cfg)
        rm(joinpath(out, "telemetry.csv"); force=true)
        st = Logging.with_logger(Logging.NullLogger()) do
            return simulation_loop(cfg; output_path=out, restart_from=ckpt)
        end
        if n_steps == N_STEPS_BOUSS_CAP &&
            st.timesum < (cfg.time.endtime * YEARLENGTH_S * (1.0 - 1.0e-6))
            error(
                "run_boussinesq_case stopped at $(st.timesum / YEARLENGTH_S) yr before endtime $(cfg.time.endtime) yr (step $(st.timestep)/$n_steps)",
            )
        end
        return _extract_2d_hydrothermal_diagnostics(st, coords, cfg, m_w0, out)
    end
end

"""
    run_chondritic_sweep_case(; Nx=NX_REFERENCE, k0=1.0e-13, seed=SEED_CASE, n_steps=N_STEPS_CHOND_CAP) -> NamedTuple

Run 2-D `Erebus.jl` on the transient `26Al` chondritic permeability sweep case to `t_end = 2.95 Myr`.

# Returns
- `NamedTuple`: Final state, coordinates, and 3-D hydrothermal diagnostics.
"""
function run_chondritic_sweep_case(;
    Nx::Int=NX_REFERENCE,
    k0::Float64=1.0e-13,
    seed::Int=SEED_CASE,
    n_steps::Int=N_STEPS_CHOND_CAP,
)
    cfg = make_chondritic_sweep_config(; Nx=Nx, k0=k0, seed=seed, n_steps=n_steps)
    return mktempdir() do out
        st0, coords, _, tel, _ = init_simulation(cfg; output_path=out)
        tel !== nothing && close(tel)
        xc = cfg.geometry.xcenter
        yc = cfg.geometry.ycenter
        rp = cfg.geometry.rplanet
        phases = seed_phases(seed)

        m_w0 = 0.0
        for m in 1:length(st0.markers)
            st0.markers.core.tm[m] < 3 || continue
            dxm = st0.markers.core.xm[m] - xc
            dym = st0.markers.core.ym[m] - yc
            rm = hypot(dxm, dym)
            s = min(rm / rp, 1.0)
            thm = atan(dym, dxm)
            st0.markers.core.tkm[m] =
                T_SURF_CHOND +
                16.0 *
                1.5 *
                (s^2) *
                (1.0 - s)^2 *
                sum(cos(k * thm + phases[k]) for k in 1:4)
            m_w0 += st0.markers.core.phim[m] * RHO_FLUID_CASE * (2.0 * rm)
        end
        for j in 1:coords.Nx1, i in 1:coords.Ny1
            dxp = coords.xp[j] - xc
            dyp = coords.yp[i] - yc
            r_node = hypot(dxp, dyp)
            if r_node < rp
                s = r_node / rp
                thp = atan(dyp, dxp)
                st0.grids.tk1[i, j] =
                    T_SURF_CHOND +
                    16.0 *
                    1.5 *
                    (s^2) *
                    (1.0 - s)^2 *
                    sum(cos(k * thp + phases[k]) for k in 1:4)
            else
                st0.grids.tk1[i, j] = T_SURF_CHOND
            end
        end
        st0.grids.tk2 .= st0.grids.tk1
        st0.timestep = 0
        st0.timesum = cfg.time.start_time * YEARLENGTH_S
        ckpt = joinpath(out, "init_state.jld2")
        Erebus.save_state(ckpt, st0, coords, cfg)
        rm(joinpath(out, "telemetry.csv"); force=true)
        st = Logging.with_logger(Logging.NullLogger()) do
            return simulation_loop(cfg; output_path=out, restart_from=ckpt)
        end
        if n_steps == N_STEPS_CHOND_CAP &&
            st.timesum < (cfg.time.endtime * YEARLENGTH_S * (1.0 - 1.0e-6))
            error(
                "run_chondritic_sweep_case stopped at $(st.timesum / YEARLENGTH_S) yr before endtime $(cfg.time.endtime) yr (step $(st.timestep)/$n_steps)",
            )
        end
        return _extract_2d_hydrothermal_diagnostics(st, coords, cfg, m_w0, out)
    end
end

# -----------------------------------------------------------------------------
# Subgrid Closure Check and Defective-Operator Discrimination Controls
# -----------------------------------------------------------------------------

"""
    evaluate_subgrid_parity_and_peclet_check(; Nx=37) -> NamedTuple

Compare 2-D `Erebus.jl` (`HydrothermalConfig(active = true)`) against `solve_hydrothermal_sphere_1d`
at `picard_damping = 1.0` and `0.5`, check clobbered `k_prev` sensitivity, and verify dynamic
cell-Peclet damping.

# Returns
- `NamedTuple`: 1-D vs 2-D core temperatures, clobbered vs converged `k_eff`, and Peclet damping means.
"""
function evaluate_subgrid_parity_and_peclet_check(; Nx::Int=37)
    ref_d1 = solve_hydrothermal_sphere_1d(; picard_damping=1.0, k0=5.0e-13, n_steps=90)
    ref_d05 = solve_hydrothermal_sphere_1d(; picard_damping=0.5, k0=5.0e-13, n_steps=90)
    ref_clob = solve_hydrothermal_sphere_1d(;
        picard_damping=0.5, k0=5.0e-13, n_steps=90, clobber_memory=true
    )
    ref_cond = solve_hydrothermal_sphere_1d(; active=false, k0=5.0e-13, n_steps=90)

    function _run_2d_subgrid(damp::Float64; dyn_peclet::Bool=false, q_bg::Float64=0.0)
        cfg = SimulationConfig(;
            grid=GridConfig(; xsize=L_BOX_CASE, ysize=L_BOX_CASE, Nx=Nx, Ny=Nx),
            geometry=GeometryConfig(;
                rplanet=R_PLANET_CASE,
                rcrust=R_PLANET_CASE,
                xcenter=L_BOX_CASE / 2.0,
                ycenter=L_BOX_CASE / 2.0,
                spherical_metric=true,
                spherical_flow=true,
                metric_regularization_cells=0.5,
                gravity_mode=:enclosed_mass,
            ),
            time=TimeConfig(;
                start_time=1.55e6,
                endtime=5.0e7,
                dt_initial=10_000.0,
                dt_longest=10_000.0,
                dxymax=0.5,
                dxymax_fluid=1.0,
                DTmax=500.0,
                n_steps=90,
            ),
            solver=SolverConfig(;
                seed=SEED_CASE,
                randomize_composition=false,
                hydromech_solver=:direct,
                darcy_elimination=true,
            ),
            thermodynamics=ThermalConfig(;
                hr_al=true,
                hr_fe=false,
                ratio_al=RATIO_AL_CHOND,
                phim0=PHI_INIT_CASE,
                tmfluidphase=273.0,
                ice_latent_heat=false,
                fluid_viscosity_mode=:constant,
                fluid_viscosity_eta0=MU_FLUID_CASE,
                thermal_buoyancy=false,
                surface_radiation=false,
                surface_temperature=:fixed,
            ),
            materials=MaterialConfig(;
                rhosolidm=SVector(RHO_ROCK_CASE, RHO_ROCK_CASE, 1.0),
                rhofluidm=SVector(RHO_FLUID_CASE, RHO_FLUID_CASE, 1.0),
                etasolidm=SVector(ETA_SOLID_CASE, ETA_SOLID_CASE, 1.0e18),
                etasolidmm=SVector(ETA_SOLID_CASE, ETA_SOLID_CASE, 1.0e18),
                etafluidm=SVector(MU_FLUID_CASE, MU_FLUID_CASE, MU_FLUID_CASE),
                etafluidmm=SVector(MU_FLUID_CASE, MU_FLUID_CASE, MU_FLUID_CASE),
                cohessolidm=SVector(1.0e15, 1.0e15, 1.0e15),
                tenssolidm=SVector(1.0e15, 1.0e15, 1.0e15),
                ksolidm=SVector(K_ROCK_CASE, K_ROCK_CASE, K_BULK_CASE),
                kfluidm=SVector(K_FLUID_CASE, K_FLUID_CASE, K_BULK_CASE),
                rhocpsolidm=SVector(RHOCP_ROCK_CASE, RHOCP_ROCK_CASE, 3.0e6),
                rhocpfluidm=SVector(RHOCP_FLUID_CASE, RHOCP_FLUID_CASE, 3.0e6),
                alphasolidm=SVector(0.0, 0.0, 0.0),
                alphafluidm=SVector(ALPHA_FLUID_CASE, ALPHA_FLUID_CASE, 0.0),
                kphim0=SVector(5.0e-13, 5.0e-13, K_AIR_SEALED),
                tkm0=SVector(280.0, 280.0, 280.0),
                XWsolidm_init=SVector(0.0, 0.0, NaN),
            ),
            poroelasticity=PoroelasticConfig(;
                betasolid=1.0e-15, betafluid=1.0e-15, phimin=1.0e-4, hydrofracture=false
            ),
            porosity=PorosityConfig(; model=:none),
            reaction=ReactionConfig(;
                active=false,
                hydration_active=false,
                dehydration_active=false,
                fluid_overpressure_coupling=false,
            ),
            hydrothermal=HydrothermalConfig(;
                active=true,
                dynamic_gravity=true,
                dynamic_layer_depth=true,
                dynamic_peclet=dyn_peclet,
                resolution_weighting=dyn_peclet,
                H_layer=R_PLANET_CASE,
                H_layer_min=100.0,
                T_surface_ref=280.0,
                picard_damping=damp,
                cp_fluid=4184.0,
                alpha_fluid=ALPHA_FLUID_CASE,
                k_fluid_ref=K_FLUID_CASE,
                rho_fluid_ref=RHO_FLUID_CASE,
                mu_fluid_ref=MU_FLUID_CASE,
                kphi_ref=5.0e-13,
            ),
            accretion=AccretionConfig(; active=false, rho_bulk=RHO_BULK_CASE),
            venting=VentingConfig(; active=false, ice_sealing=false),
            melting=MeltingConfig(; active=false),
            coreformation=CoreFormationConfig(;
                percolation_active=false, settling_active=false
            ),
            disk=DiskConfig(;
                enabled=true, model=:fixed, t_ambient=280.0, dispersal_active=false
            ),
            output=OutputConfig(;
                mode=:none, savematstep=1000, visstep=1000, save_final=false
            ),
        )
        return mktempdir() do out
            if q_bg > 0.0
                st_p, c_p, ws_p, tel_p, _ = init_simulation(cfg; output_path=out)
                tel_p !== nothing && close(tel_p)
                st_p.markers.core.tkm .= 420.0
                st_p.grids.qxD .= q_bg
                Erebus.interpolate_markers_to_grid!(
                    st_p,
                    c_p,
                    cfg;
                    p2m_workspace=ws_p.p2m,
                    thread_buffers=ws_p.thread_buffers,
                    interp_arrays=ws_p.interp_arrays,
                )
                rock = findall(<(3), st_p.markers.core.tm)
                return (; T_core=420.0, k_mean=_mean(st_p.markers.core.ktotalm[rock]))
            end
            st = Logging.with_logger(Logging.NullLogger()) do
                return simulation_loop(cfg; output_path=out)
            end
            num_c = den_c = 0.0
            rock = Int[]
            for m in 1:length(st.markers)
                st.markers.core.tm[m] < 3 || continue
                push!(rock, m)
                rm = hypot(
                    st.markers.core.xm[m] - L_BOX_CASE / 2.0,
                    st.markers.core.ym[m] - L_BOX_CASE / 2.0,
                )
                if rm <= CORE_FRAC * R_PLANET_CASE
                    w = 2.0 * rm
                    num_c += w * st.markers.core.tkm[m]
                    den_c += w
                end
            end
            return (; T_core=num_c / den_c, k_mean=_mean(st.markers.core.ktotalm[rock]))
        end
    end

    r2d_d1 = _run_2d_subgrid(1.0)
    r2d_d05 = _run_2d_subgrid(0.5)
    r_undamped = _run_2d_subgrid(1.0; dyn_peclet=false, q_bg=2.0e-5)
    r_mid = _run_2d_subgrid(1.0; dyn_peclet=true, q_bg=2.0e-10)
    r_damped = _run_2d_subgrid(1.0; dyn_peclet=true, q_bg=2.0e-5)

    return (;
        T_core_1d_damp1=ref_d1.T_core,
        T_core_1d_damp05=ref_d05.T_core,
        T_core_1d_clobbered=ref_clob.T_core,
        T_core_cond_1d=ref_cond.T_core,
        T_core_2d_damp1=r2d_d1.T_core,
        T_core_2d_damp05=r2d_d05.T_core,
        k_eff_converged=maximum(ref_d05.k_cell),
        k_eff_clobbered=maximum(ref_clob.k_cell),
        k_mean_peclet_undamped=r_undamped.k_mean,
        k_mean_peclet_mid=r_mid.k_mean,
        k_mean_peclet_damped=r_damped.k_mean,
    )
end

"""
    evaluate_operator_controls(; Nx=33) -> NamedTuple

Run 5 defective-config and operator controls without modifying `src/`.

# Returns
- `NamedTuple`: Diagnostic comparison bundle across nominal and defective-operator controls.
"""
function evaluate_operator_controls(; Nx::Int=33)
    nom = run_boussinesq_case(; Nx=Nx, Ra_sph=RA_SUP_CASE)
    ctrl_no_buoyancy = run_boussinesq_case(;
        Nx=Nx, Ra_sph=RA_SUP_CASE, thermal_buoyancy=false
    )

    # Evaluate unweighted planar fluid heat advection on nominal supercritical final state
    g = nom.state.grids
    c = nom.coords
    xc = yc = L_BOX_CASE / 2.0
    Q_unw = zeros(Float64, c.Ny1, c.Nx1)
    compute_fluid_advection_heat!(
        Q_unw, g.tk1, g.qxD, g.qyD, _ -> RHOCP_FLUID_CASE; coords=c, spherical_flow=false
    )
    net_unw = abs_unw = 0.0
    for j in 2:(c.Nx1 - 1), i in 2:(c.Ny1 - 1)
        _, _, _, _, wP = Erebus.flow_metric_face_weights(i, j, c; xcenter=xc, ycenter=yc)
        net_unw += wP * Q_unw[i, j] * c.dx * c.dy
        abs_unw += wP * abs(Q_unw[i, j]) * c.dx * c.dy
    end
    unweighted_adv_res = abs(net_unw) / abs_unw

    # Unsealed outer sticky-air effective permeability k_air(phimin) = K_perm leaks Darcy flux across r = R_p
    K_sup = permeability_for_rayleigh(RA_SUP_CASE)
    K_unsealed_eff =
        K_sup * (PHI_INIT_CASE / 1.0e-4)^3 * ((1.0 - 1.0e-4) / (1.0 - PHI_INIT_CASE))^2
    ctrl_unsealed = run_boussinesq_case(;
        Nx=Nx, Ra_sph=RA_SUP_CASE, n_steps=10, k_air_perm=K_unsealed_eff
    )
    nom_short = run_boussinesq_case(;
        Nx=Nx, Ra_sph=RA_SUP_CASE, n_steps=10, k_air_perm=K_AIR_SEALED
    )

    # Single-pass Picard k_prev = k_lattice vs converged k_target at gamma = 0.5
    hcfg_conv = HydrothermalConfig(;
        active=true,
        dynamic_gravity=false,
        dynamic_layer_depth=false,
        dynamic_peclet=false,
        gravity=0.03,
        H_layer=40_000.0,
        picard_damping=1.0,
    )
    hcfg_half = HydrothermalConfig(;
        active=true,
        dynamic_gravity=false,
        dynamic_layer_depth=false,
        dynamic_peclet=false,
        gravity=0.03,
        H_layer=40_000.0,
        picard_damping=0.5,
    )
    k_conv = apply_hydrothermal_convection_closure(
        K_BULK_CASE, 420.0, PHI_INIT_CASE, 1; cfg=hcfg_conv, phim0=PHI_INIT_CASE
    )
    k_clob = apply_hydrothermal_convection_closure(
        K_BULK_CASE,
        420.0,
        PHI_INIT_CASE,
        1;
        cfg=hcfg_half,
        k_prev=K_BULK_CASE,
        phim0=PHI_INIT_CASE,
    )

    # 2-D disk vs spherical slice in the onset window Ra_sph = 72 in (57.97, 92.36)
    slice_72 = run_boussinesq_case(; Nx=Nx, Ra_sph=72.0, arm=:spherical_slice)
    disk_72 = run_boussinesq_case(; Nx=Nx, Ra_sph=72.0, arm=:disk_2d)

    return (;
        nominal=nom,
        ctrl_no_buoyancy,
        ctrl_unweighted_adv_power_residual=unweighted_adv_res,
        nominal_surface_q_leak=nom_short.surface_q_leak,
        ctrl_unsealed_surface_q_leak=ctrl_unsealed.surface_q_leak,
        k_lattice=K_BULK_CASE,
        ctrl_converged_keff=k_conv,
        ctrl_clobbered_keff=k_clob,
        slice_ra72=slice_72,
        ctrl_disk_ra72=disk_72,
    )
end

# -----------------------------------------------------------------------------
# CI Record Schema, Tolerances, Reproducibility, and Static Suite Verification
# -----------------------------------------------------------------------------

const EXPECTED_METRIC_IDS = (
    "rac_slice_m2_sturm_liouville",
    "sub_core_tfinal_nx65",
    "sub_nusselt_core_nx65",
    "sub_qrms_3d_nx65",
    "sup_core_tfinal_nx65",
    "sup_tmean3d_nx65",
    "sup_nusselt_core_nx65",
    "sup_qrms_3d_nx65",
    "sup_adv_power_residual_nx65",
    "sup_surface_q_leak_nx65",
    "sup_water_mass_drift_nx65",
    "sup_thermal_lse_residual_nx65",
)

const REPLAY_RTOL = 1.0e-4
const REPLAY_ATOL_BOUNDS = (;
    rac_slice_m2_sturm_liouville=1.0e-8,
    sub_core_tfinal_nx65=5.0e-2,
    sub_nusselt_core_nx65=1.0e-3,
    sub_qrms_3d_nx65=1.0e-13,
    sup_core_tfinal_nx65=0.25,
    sup_tmean3d_nx65=0.15,
    sup_nusselt_core_nx65=5.0e-3,
    sup_qrms_3d_nx65=5.0e-12,
    sup_adv_power_residual_nx65=2.0e-6,
    sup_surface_q_leak_nx65=1.0e-16,
    sup_water_mass_drift_nx65=1.0e-7,
    sup_thermal_lse_residual_nx65=1.0e-11,
)

const PHYSICS_REGRESSION_BANDS = (;
    rac_slice_m2_sturm_liouville=(; atol=1.0e-3, rtol=0.0),
    sub_core_tfinal_nx65=(; atol=2.0, rtol=0.0),
    sub_nusselt_core_nx65=(; atol=1.5e-2, rtol=0.0),
    sub_qrms_3d_nx65=(; atol=1.0e-12, rtol=0.0),
    sup_core_tfinal_nx65=(; atol=4.0, rtol=0.0),
    sup_tmean3d_nx65=(; atol=2.5, rtol=0.0),
    sup_nusselt_core_nx65=(; atol=5.0e-2, rtol=0.0),
    sup_qrms_3d_nx65=(; atol=0.0, rtol=5.0e-2),
    sup_adv_power_residual_nx65=(; atol=5.0e-6, rtol=0.0),
    sup_surface_q_leak_nx65=(; atol=5.0e-15, rtol=0.0),
    sup_water_mass_drift_nx65=(; atol=5.0e-6, rtol=0.0),
    sup_thermal_lse_residual_nx65=(; atol=1.0e-9, rtol=0.0),
)

const HASHED_CASE_CONSTANTS = (
    :R_PLANET_CASE,
    :L_BOX_CASE,
    :PHI_INIT_CASE,
    :T_SURF_CASE,
    :DT_COND_CASE,
    :RA_SUB_CASE,
    :RA_SUP_CASE,
    :DT_YR_CASE,
    :N_STEPS_CASE,
    :EPS_PERT_CASE,
    :DEFAULT_PHASES,
    :NR_POLAR_REF,
    :NTHETA_POLAR_REF,
    :CORE_FRAC,
)

"""
    metric_nx(id) -> Int

Return grid node count `Nx` (`0` for 1-D Sturm-Liouville) encoded in metric `id`.
"""
function metric_nx(id::AbstractString)::Int
    id == "rac_slice_m2_sturm_liouville" && return 0
    endswith(id, "_nx65") && return 65
    endswith(id, "_nx129") && return 129
    return throw(ArgumentError("Cannot parse Nx from metric id '$id'"))
end

"""
    metric_units(id) -> String

Return physical units string of metric `id`.
"""
function metric_units(id::AbstractString)::String
    (
        occursin("tfinal", id) ||
        occursin("tmean", id) ||
        occursin("tcore", id) ||
        occursin("spread_tcore", id)
    ) && return "K"
    (occursin("qrms", id) || occursin("q_leak", id)) && return "m/s"
    occursin("_lid_m_", id) && return "m"
    return "dimensionless"
end

"""
    metric_limit(id) -> NamedTuple

Return `(; atol, rtol, comparison)` specification of metric `id`.
"""
function metric_limit(id::AbstractString)
    id == "rac_slice_m2_sturm_liouville" &&
        return (; atol=5.0e-4, rtol=0.0, comparison="isapprox")
    id == "sub_core_tfinal_nx65" && return (; atol=6.5, rtol=0.0, comparison="isapprox")
    id == "sub_core_tfinal_nx129" && return (; atol=4.0, rtol=0.0, comparison="isapprox")
    id == "sub_nusselt_core_nx65" && return (; atol=0.035, rtol=0.0, comparison="isapprox")
    id == "sub_qrms_3d_nx65" && return (; atol=2.5e-12, rtol=0.0, comparison="le_atol")
    id == "sup_core_tfinal_nx65" && return (; atol=20.0, rtol=0.0, comparison="isapprox")
    id == "sup_core_tfinal_nx129" && return (; atol=8.0, rtol=0.0, comparison="isapprox")
    id == "sup_tmean3d_nx65" && return (; atol=9.5, rtol=0.0, comparison="isapprox")
    id == "sup_tmean3d_nx129" && return (; atol=4.0, rtol=0.0, comparison="isapprox")
    id == "sup_nusselt_core_nx65" && return (; atol=0.24, rtol=0.0, comparison="isapprox")
    id == "sup_nusselt_core_nx129" && return (; atol=0.11, rtol=0.0, comparison="isapprox")
    (id == "sup_qrms_3d_nx65" || id == "sup_qrms_3d_nx129") &&
        return (; atol=0.0, rtol=0.12, comparison="isapprox")
    (id == "sup_adv_power_residual_nx65" || id == "sup_adv_power_residual_nx129") &&
        return (; atol=1.0e-5, rtol=0.0, comparison="le_atol")
    id == "sup_surface_q_leak_nx65" &&
        return (; atol=1.0e-14, rtol=0.0, comparison="le_atol")
    id == "sup_water_mass_drift_nx65" &&
        return (; atol=1.0e-5, rtol=0.0, comparison="le_atol")
    id == "sup_thermal_lse_residual_nx65" &&
        return (; atol=1.0e-9, rtol=0.0, comparison="le_atol")
    startswith(id, "sweep_lid_m_") && return (; atol=900.0, rtol=0.0, comparison="isapprox")
    startswith(id, "sweep_tcore_k1e12_") &&
        return (; atol=25.0, rtol=0.0, comparison="isapprox")
    startswith(id, "sweep_tcore_") && return (; atol=3.0, rtol=0.0, comparison="isapprox")
    startswith(id, "sweep_qrms_k1e15_") &&
        return (; atol=2.0e-12, rtol=0.0, comparison="le_atol")
    startswith(id, "sweep_qrms_k1e14_") &&
        return (; atol=2.0e-11, rtol=0.0, comparison="le_atol")
    startswith(id, "sweep_qrms_k1e13_") &&
        return (; atol=5.0e-11, rtol=0.0, comparison="le_atol")
    startswith(id, "sweep_qrms_k3e13_") &&
        return (; atol=2.0e-9, rtol=0.0, comparison="le_atol")
    startswith(id, "sweep_qrms_") && return (; atol=0.0, rtol=0.20, comparison="isapprox")
    (startswith(id, "geom_") && occursin("_tcore_mean_", id)) && return (;
        atol=endswith(id, "_nx129") ? 15.0 : 25.0, rtol=0.0, comparison="isapprox"
    )
    (startswith(id, "geom_") && occursin("_tmean3d_mean_", id)) &&
        return (; atol=8.0, rtol=0.0, comparison="isapprox")
    (startswith(id, "geom_") && occursin("_tmean2d_mean_", id)) &&
        return (; atol=10.0, rtol=0.0, comparison="isapprox")
    (startswith(id, "geom_") && occursin("_qrms_mean_", id)) &&
        return (; atol=0.0, rtol=0.20, comparison="isapprox")
    (startswith(id, "geom_") && occursin("_seed_spread_tcore_", id)) &&
        return (; atol=8.0, rtol=0.0, comparison="le_atol")
    startswith(id, "geom_slice_adv_res_mean_") &&
        return (; atol=1.0e-5, rtol=0.0, comparison="le_atol")
    (
        startswith(id, "geom_thermal_adv_res_mean_") ||
        startswith(id, "geom_disk_adv_res_mean_")
    ) && return (; atol=0.50, rtol=0.0, comparison="le_atol")
    return throw(ArgumentError("No limit registered for metric '$id'"))
end

function metric_passes(id::AbstractString, value::Float64, reference::Float64)::Bool
    lim = metric_limit(id)
    lim.comparison == "le_atol" && return (iszero(reference) && 0.0 <= value <= lim.atol)
    return isapprox(value, reference; atol=lim.atol, rtol=lim.rtol)
end

function _check_recorded_limit!(errors::Vector{String}, id::String, m::AbstractDict)
    lim = metric_limit(id)
    if !isapprox(Float64(m["atol"]), lim.atol; rtol=1.0e-12, atol=1.0e-30) ||
        !isapprox(Float64(m["rtol"]), lim.rtol; rtol=1.0e-12, atol=1.0e-30) ||
        String(m["comparison"]) != lim.comparison
        push!(errors, "Recorded tolerance on '$id' does not match expected $(lim)")
    end
    return nothing
end

function _print_all_config_sections(io::IO, cfg::SimulationConfig, prefix::String)
    for sec in fieldnames(SimulationConfig)
        sub = getfield(cfg, sec)
        for fn in fieldnames(typeof(sub))
            println(
                io, prefix, sec, ".", fn, "=", PSV._canonical_field_repr(getfield(sub, fn))
            )
        end
    end
    return nothing
end

"""
    canonical_config_sha256(cfg=make_boussinesq_case_config()) -> String

Return 64-character lowercase SHA-256 digest of `cfg` and `HASHED_CASE_CONSTANTS`.
"""
function canonical_config_sha256(
    cfg::SimulationConfig=make_boussinesq_case_config()
)::String
    io = IOBuffer()
    _print_all_config_sections(io, cfg, "")
    for name in HASHED_CASE_CONSTANTS
        println(
            io, "case.", name, "=", PSV._canonical_field_repr(getfield(@__MODULE__, name))
        )
    end
    return bytes2hex(sha256(String(take!(io))))
end

"""
    expected_config_summary(cfg=make_boussinesq_case_config()) -> Dict{String,Any}

Build `[config]` summary dictionary matching `HYDROTHERMAL_FLOW_CONFIG_KEYS`.
"""
function expected_config_summary(
    cfg::SimulationConfig=make_boussinesq_case_config()
)::Dict{String,Any}
    return Dict{String,Any}(
        "Nx" => cfg.grid.Nx,
        "Nr_polar" => NR_POLAR_REF,
        "Ntheta_polar" => NTHETA_POLAR_REF,
        "n_steps" => cfg.time.n_steps,
        "dt_yr" => cfg.time.dt_initial,
        "Ra_subcritical" => RA_SUB_CASE,
        "Ra_supercritical" => RA_SUP_CASE,
        "R_planet_m" => cfg.geometry.rplanet,
        "L_box_m" => cfg.grid.xsize,
        "phi_init" => cfg.thermodynamics.phim0,
        "porosity_model" => string(cfg.porosity.model),
        "T_surface_K" => cfg.disk.t_ambient,
        "dT_conductive_K" => DT_COND_CASE,
        "k_rock_W_mK" => cfg.materials.ksolidm[1],
        "k_fluid_W_mK" => cfg.materials.kfluidm[1],
        "rhocp_rock_J_m3K" => cfg.materials.rhocpsolidm[1],
        "rhocp_fluid_J_m3K" => cfg.materials.rhocpfluidm[1],
        "alpha_fluid_1_K" => cfg.materials.alphafluidm[1],
        "mu_fluid_Pa_s" => cfg.thermodynamics.fluid_viscosity_eta0,
        "eta_solid_Pa_s" => cfg.materials.etasolidm[1],
        "k_air_m2" => cfg.materials.kphim0[3],
        "surface_temperature" => string(cfg.thermodynamics.surface_temperature),
        "seed" => cfg.solver.seed,
        "spherical_metric" => cfg.geometry.spherical_metric,
        "spherical_flow" => cfg.geometry.spherical_flow,
    )
end

"""
    expected_metric_references(; polar_sub=nothing, polar_sup=nothing) -> Dict{String,Float64}

Compute reference values for all `EXPECTED_METRIC_IDS`.
"""
function expected_metric_references(; polar_sub=nothing, polar_sup=nothing)
    psub =
        polar_sub === nothing ? solve_polar_rayleigh_darcy(; Ra_sph=RA_SUB_CASE) : polar_sub
    psup =
        polar_sup === nothing ? solve_polar_rayleigh_darcy(; Ra_sph=RA_SUP_CASE) : polar_sup
    return Dict{String,Float64}(
        "rac_slice_m2_sturm_liouville" =>
            bessel_rayleigh_darcy_exact(:spherical_slice; mode=2),
        "sub_core_tfinal_nx65" => psub.T_core,
        "sub_nusselt_core_nx65" => 1.0,
        "sub_qrms_3d_nx65" => 0.0,
        "sup_core_tfinal_nx65" => psup.T_core,
        "sup_tmean3d_nx65" => psup.T_mean_3d,
        "sup_nusselt_core_nx65" => psup.Nu_core,
        "sup_qrms_3d_nx65" => psup.q_rms,
        "sup_adv_power_residual_nx65" => 0.0,
        "sup_surface_q_leak_nx65" => 0.0,
        "sup_water_mass_drift_nx65" => 0.0,
        "sup_thermal_lse_residual_nx65" => 0.0,
    )
end

"""
    evaluate_hydrothermal_flow_benchmark() -> NamedTuple

Run the live `Nx = 65` subcritical (`Ra = 45`) and supercritical (`Ra = 250`) CI benchmark.

# Returns
- `NamedTuple`: `(; runs, metrics, references)`.
"""
function evaluate_hydrothermal_flow_benchmark()
    psub = solve_polar_rayleigh_darcy(; Ra_sph=RA_SUB_CASE)
    psup = solve_polar_rayleigh_darcy(; Ra_sph=RA_SUP_CASE)
    run_sub = run_boussinesq_case(; Nx=NX_REFERENCE, Ra_sph=RA_SUB_CASE)
    run_sup = run_boussinesq_case(; Nx=NX_REFERENCE, Ra_sph=RA_SUP_CASE)
    rac_sl = critical_rayleigh_darcy_eigenvalue(:spherical_slice; mode=2)

    metrics = Dict{String,Float64}(
        "rac_slice_m2_sturm_liouville" => rac_sl,
        "sub_core_tfinal_nx65" => run_sub.T_core,
        "sub_nusselt_core_nx65" => run_sub.Nu_core,
        "sub_qrms_3d_nx65" => run_sub.q_rms,
        "sup_core_tfinal_nx65" => run_sup.T_core,
        "sup_tmean3d_nx65" => run_sup.T_mean_3d,
        "sup_nusselt_core_nx65" => run_sup.Nu_core,
        "sup_qrms_3d_nx65" => run_sup.q_rms,
        "sup_adv_power_residual_nx65" => run_sup.adv_power_residual,
        "sup_surface_q_leak_nx65" => run_sup.surface_q_leak,
        "sup_water_mass_drift_nx65" => run_sup.water_mass_drift,
        "sup_thermal_lse_residual_nx65" => run_sup.thermal_lse_residual,
    )
    references = expected_metric_references(; polar_sub=psub, polar_sup=psup)
    runs = Dict{Symbol,Any}(
        :sub_nx65 => run_sub, :sup_nx65 => run_sup, :polar_sub => psub, :polar_sup => psup
    )
    return (; runs, metrics, references)
end

"""
    check_physics_regression_bands(metrics, record_path) -> Tuple{Bool,Vector{String}}

Check measured `metrics` against `PHYSICS_REGRESSION_BANDS` around `record_path`.
"""
function check_physics_regression_bands(metrics::Dict{String,Float64}, record_path::String)
    isempty(record_path) && throw(DomainError(record_path, "Record path must be non-empty"))
    isfile(record_path) || return (false, ["Validation record not found: $record_path"])
    raw = PSV._parse_record(record_path)
    raw isa String && return (false, [raw])
    recorded = Dict{String,Float64}()
    for m in get(raw, "metrics", Any[])
        if m isa AbstractDict &&
            get(m, "id", nothing) isa AbstractString &&
            get(m, "value", nothing) isa Real
            recorded[String(m["id"])] = Float64(m["value"])
        end
    end
    errors = String[]
    for sym in sort!(collect(keys(PHYSICS_REGRESSION_BANDS)); by=String)
        mid = String(sym)
        band = getfield(PHYSICS_REGRESSION_BANDS, sym)
        if !haskey(recorded, mid)
            push!(errors, "Validation record missing metric '$mid' for regression band")
        elseif !haskey(metrics, mid)
            push!(errors, "Measured metrics missing '$mid' for regression band")
        elseif !isapprox(metrics[mid], recorded[mid]; atol=band.atol, rtol=band.rtol)
            push!(
                errors,
                "Metric '$mid' = $(metrics[mid]) outside physics regression band around recorded $(recorded[mid]) (atol=$(band.atol), rtol=$(band.rtol))",
            )
        end
    end
    return (isempty(errors), errors)
end

"""
    check_validation_reproducibility(bench, record_path; check_recorded_values=true) -> Tuple{Bool,Vector{String}}

Compare a fresh `evaluate_hydrothermal_flow_benchmark` result `bench` against `record_path`.
"""
function check_validation_reproducibility(
    bench, record_path::String; check_recorded_values::Bool=true
)
    isempty(record_path) && throw(DomainError(record_path, "Record path must be non-empty"))
    isfile(record_path) || return (false, ["Validation record not found: $record_path"])
    raw = PSV._parse_record(record_path)
    raw isa String && return (false, [raw])
    ok_schema, errs = PSV.validate_record_dict(
        raw; require_doc_pages=false, check_doc_sync=false
    )
    ok_schema || return (false, errs)
    errors = String[]
    cfg = make_boussinesq_case_config()
    _, lit_errs = check_reference_literals_match_config(cfg)
    append!(errors, lit_errs)
    meta = raw["metadata"]
    String(meta["id"]) == RECORD_ID ||
        push!(errors, "Record id '$(meta["id"])' is not '$RECORD_ID'")
    sha = canonical_config_sha256(cfg)
    String(meta["config_sha256"]) == sha || push!(
        errors,
        "Recorded config_sha256 ($(meta["config_sha256"])) does not match canonical SHA-256 ($sha)",
    )
    replay =
        check_recorded_values &&
        PSV._same_julia_major_minor(string(get(meta, "julia_version", "")))
    MSV._check_config_summary!(errors, raw["config"], expected_config_summary(cfg))
    ids = [String(m["id"]) for m in raw["metrics"]]
    ids == collect(EXPECTED_METRIC_IDS) || push!(
        errors,
        "Recorded metric IDs $ids do not match expected $(collect(EXPECTED_METRIC_IDS))",
    )
    refs = hasproperty(bench, :references) ? bench.references : expected_metric_references()
    for m in raw["metrics"]
        mid = String(m["id"])
        mid in EXPECTED_METRIC_IDS || continue
        Int(m["nx"]) == metric_nx(mid) ||
            push!(errors, "Metric '$mid' has nx $(m["nx"]), not $(metric_nx(mid))")
        String(m["case"]) == CASE_ID ||
            push!(errors, "Metric '$mid' has case '$(m["case"])', not '$CASE_ID'")
        String(m["units"]) == metric_units(mid) || push!(
            errors,
            "Metric '$mid' has units '$(m["units"])', not '$(metric_units(mid))'",
        )
        _check_recorded_limit!(errors, mid, m)
        ref_v = Float64(m["reference"])
        isapprox(ref_v, refs[mid]; rtol=1.0e-10, atol=1.0e-12) || push!(
            errors,
            "Recorded reference for '$mid' ($ref_v) differs from recomputed ($(refs[mid]))",
        )
        if !haskey(bench.metrics, mid)
            push!(errors, "Benchmark output missing metric '$mid'")
            continue
        end
        measured = bench.metrics[mid]
        metric_passes(mid, measured, refs[mid]) || push!(
            errors,
            "Measured metric '$mid' = $measured fails its limit around $(refs[mid])",
        )
        if replay
            recorded = Float64(m["value"])
            atol = get(REPLAY_ATOL_BOUNDS, Symbol(mid), 1.0e-12)
            isapprox(measured, recorded; rtol=REPLAY_RTOL, atol) || push!(
                errors,
                "Measured metric '$mid' = $measured differs from recorded $recorded (rtol=$REPLAY_RTOL, atol=$atol)",
            )
        end
    end
    append!(errors, last(check_physics_regression_bands(bench.metrics, record_path)))
    return (isempty(errors), errors)
end

# -----------------------------------------------------------------------------
# Static Suite Record (Nx = 129, Chondritic Sweep, and Three-Arm Geometry)
# -----------------------------------------------------------------------------

# (tag, kind, case_id, Nx, Ra_or_k0, arm, seed)
const SUITE_RUN_SPECS = (
    # Grid convergence at Nx = 129 on Boussinesq subcritical and supercritical cases
    ("sub_nx129", :boussinesq, CASE_ID, 129, RA_SUB_CASE, :spherical_slice, 42),
    ("sup_nx129", :boussinesq, CASE_ID, 129, RA_SUP_CASE, :spherical_slice, 42),
    # Chondritic 26Al permeability sweep across 1e-13 m^2
    ("sweep_k1e15_nx65", :chondritic, SWEEP_CASE_ID, 65, 1.0e-15, :spherical_slice, 42),
    ("sweep_k1e14_nx65", :chondritic, SWEEP_CASE_ID, 65, 1.0e-14, :spherical_slice, 42),
    ("sweep_k1e13_nx65", :chondritic, SWEEP_CASE_ID, 65, 1.0e-13, :spherical_slice, 42),
    ("sweep_k3e13_nx65", :chondritic, SWEEP_CASE_ID, 65, 3.0e-13, :spherical_slice, 42),
    ("sweep_k1e12_nx65", :chondritic, SWEEP_CASE_ID, 65, 1.0e-12, :spherical_slice, 42),
    ("sweep_k1e14_nx129", :chondritic, SWEEP_CASE_ID, 129, 1.0e-14, :spherical_slice, 42),
    ("sweep_k1e13_nx129", :chondritic, SWEEP_CASE_ID, 129, 1.0e-13, :spherical_slice, 42),
    ("sweep_k1e12_nx129", :chondritic, SWEEP_CASE_ID, 129, 1.0e-12, :spherical_slice, 42),
    # 3-arm x 3-seed {42, 43, 44} spherical cell-flow benchmark at Nx = 65 and 129
    ("geom_disk_s42_nx65", :boussinesq, GEOM_CASE_ID, 65, GEOM_RA_SPH, :disk_2d, 42),
    ("geom_disk_s43_nx65", :boussinesq, GEOM_CASE_ID, 65, GEOM_RA_SPH, :disk_2d, 43),
    ("geom_disk_s44_nx65", :boussinesq, GEOM_CASE_ID, 65, GEOM_RA_SPH, :disk_2d, 44),
    (
        "geom_thermal_s42_nx65",
        :boussinesq,
        GEOM_CASE_ID,
        65,
        GEOM_RA_SPH,
        :thermal_only,
        42,
    ),
    (
        "geom_thermal_s43_nx65",
        :boussinesq,
        GEOM_CASE_ID,
        65,
        GEOM_RA_SPH,
        :thermal_only,
        43,
    ),
    (
        "geom_thermal_s44_nx65",
        :boussinesq,
        GEOM_CASE_ID,
        65,
        GEOM_RA_SPH,
        :thermal_only,
        44,
    ),
    (
        "geom_slice_s42_nx65",
        :boussinesq,
        GEOM_CASE_ID,
        65,
        GEOM_RA_SPH,
        :spherical_slice,
        42,
    ),
    (
        "geom_slice_s43_nx65",
        :boussinesq,
        GEOM_CASE_ID,
        65,
        GEOM_RA_SPH,
        :spherical_slice,
        43,
    ),
    (
        "geom_slice_s44_nx65",
        :boussinesq,
        GEOM_CASE_ID,
        65,
        GEOM_RA_SPH,
        :spherical_slice,
        44,
    ),
    ("geom_disk_s42_nx129", :boussinesq, GEOM_CASE_ID, 129, GEOM_RA_SPH, :disk_2d, 42),
    ("geom_disk_s43_nx129", :boussinesq, GEOM_CASE_ID, 129, GEOM_RA_SPH, :disk_2d, 43),
    ("geom_disk_s44_nx129", :boussinesq, GEOM_CASE_ID, 129, GEOM_RA_SPH, :disk_2d, 44),
    (
        "geom_thermal_s42_nx129",
        :boussinesq,
        GEOM_CASE_ID,
        129,
        GEOM_RA_SPH,
        :thermal_only,
        42,
    ),
    (
        "geom_thermal_s43_nx129",
        :boussinesq,
        GEOM_CASE_ID,
        129,
        GEOM_RA_SPH,
        :thermal_only,
        43,
    ),
    (
        "geom_thermal_s44_nx129",
        :boussinesq,
        GEOM_CASE_ID,
        129,
        GEOM_RA_SPH,
        :thermal_only,
        44,
    ),
    (
        "geom_slice_s42_nx129",
        :boussinesq,
        GEOM_CASE_ID,
        129,
        GEOM_RA_SPH,
        :spherical_slice,
        42,
    ),
    (
        "geom_slice_s43_nx129",
        :boussinesq,
        GEOM_CASE_ID,
        129,
        GEOM_RA_SPH,
        :spherical_slice,
        43,
    ),
    (
        "geom_slice_s44_nx129",
        :boussinesq,
        GEOM_CASE_ID,
        129,
        GEOM_RA_SPH,
        :spherical_slice,
        44,
    ),
)

const SUITE_RESULT_HEADER = (
    "tag",
    "kind",
    "case_id",
    "Nx",
    "param",
    "arm",
    "seed",
    "dx",
    "T_core",
    "T_mean_3d",
    "T_mean_2d",
    "Nu_core",
    "q_rms",
    "adv_power_residual",
    "water_mass_drift",
    "lid_thickness_m",
    "wall_s",
)

const SUITE_METRIC_SPECS = (
    ("sub_core_tfinal_nx129", CASE_ID, 129),
    ("sup_core_tfinal_nx129", CASE_ID, 129),
    ("sup_tmean3d_nx129", CASE_ID, 129),
    ("sup_nusselt_core_nx129", CASE_ID, 129),
    ("sup_qrms_3d_nx129", CASE_ID, 129),
    ("sup_adv_power_residual_nx129", CASE_ID, 129),
    ("sweep_tcore_k1e15_nx65", SWEEP_CASE_ID, 65),
    ("sweep_qrms_k1e15_nx65", SWEEP_CASE_ID, 65),
    ("sweep_tcore_k1e14_nx65", SWEEP_CASE_ID, 65),
    ("sweep_qrms_k1e14_nx65", SWEEP_CASE_ID, 65),
    ("sweep_tcore_k1e13_nx65", SWEEP_CASE_ID, 65),
    ("sweep_qrms_k1e13_nx65", SWEEP_CASE_ID, 65),
    ("sweep_tcore_k3e13_nx65", SWEEP_CASE_ID, 65),
    ("sweep_qrms_k3e13_nx65", SWEEP_CASE_ID, 65),
    ("sweep_tcore_k1e12_nx65", SWEEP_CASE_ID, 65),
    ("sweep_qrms_k1e12_nx65", SWEEP_CASE_ID, 65),
    ("sweep_lid_m_k1e12_nx65", SWEEP_CASE_ID, 65),
    ("sweep_tcore_k1e14_nx129", SWEEP_CASE_ID, 129),
    ("sweep_tcore_k1e13_nx129", SWEEP_CASE_ID, 129),
    ("sweep_tcore_k1e12_nx129", SWEEP_CASE_ID, 129),
    ("sweep_lid_m_k1e12_nx129", SWEEP_CASE_ID, 129),
    ("geom_disk_tcore_mean_nx65", GEOM_CASE_ID, 65),
    ("geom_thermal_tcore_mean_nx65", GEOM_CASE_ID, 65),
    ("geom_slice_tcore_mean_nx65", GEOM_CASE_ID, 65),
    ("geom_slice_tmean3d_mean_nx65", GEOM_CASE_ID, 65),
    ("geom_slice_tmean2d_mean_nx65", GEOM_CASE_ID, 65),
    ("geom_slice_qrms_mean_nx65", GEOM_CASE_ID, 65),
    ("geom_slice_seed_spread_tcore_nx65", GEOM_CASE_ID, 65),
    ("geom_disk_tcore_mean_nx129", GEOM_CASE_ID, 129),
    ("geom_thermal_tcore_mean_nx129", GEOM_CASE_ID, 129),
    ("geom_slice_tcore_mean_nx129", GEOM_CASE_ID, 129),
    ("geom_slice_tmean3d_mean_nx129", GEOM_CASE_ID, 129),
    ("geom_slice_tmean2d_mean_nx129", GEOM_CASE_ID, 129),
    ("geom_slice_qrms_mean_nx129", GEOM_CASE_ID, 129),
    ("geom_slice_seed_spread_tcore_nx129", GEOM_CASE_ID, 129),
    ("geom_slice_adv_res_mean_nx129", GEOM_CASE_ID, 129),
    ("geom_thermal_adv_res_mean_nx129", GEOM_CASE_ID, 129),
)

suite_metric_ids()::Vector{String} = [s[1] for s in SUITE_METRIC_SPECS]

# Pinned 2-D polar reference values verified against expected_suite_references()
const SUITE_REFERENCE_VALUES = (
    ("sub_core_tfinal_nx129", 496.51006239366285),
    ("sup_core_tfinal_nx129", 408.97787600676321),
    ("sup_tmean3d_nx129", 345.18203211072381),
    ("sup_nusselt_core_nx129", 1.6826916888336694),
    ("sup_qrms_3d_nx129", 1.5999491216309386e-10),
    ("sweep_tcore_k1e15_nx65", 747.778069013069),
    ("sweep_tcore_k1e14_nx65", 747.7743461117401),
    ("sweep_tcore_k1e13_nx65", 747.7377064232601),
    ("sweep_tcore_k3e13_nx65", 747.6597776564382),
    ("sweep_tcore_k1e12_nx65", 647.7184473475726),
    ("sweep_qrms_k1e12_nx65", 1.922539488782354e-9),
    ("sweep_lid_m_k1e12_nx65", 1250.0),
    ("sweep_tcore_k1e14_nx129", 747.7743461117401),
    ("sweep_tcore_k1e13_nx129", 747.7377064232601),
    ("sweep_tcore_k1e12_nx129", 647.7184473475726),
    ("sweep_lid_m_k1e12_nx129", 1250.0),
    ("geom_disk_tcore_mean_nx65", 445.17486098156297),
    ("geom_thermal_tcore_mean_nx65", 409.47649768466408),
    ("geom_slice_tcore_mean_nx65", 392.46866253205582),
    ("geom_slice_tmean3d_mean_nx65", 338.38772271499448),
    ("geom_slice_tmean2d_mean_nx65", 346.86679867533257),
    ("geom_slice_qrms_mean_nx65", 1.5226510737021288e-10),
    ("geom_disk_tcore_mean_nx129", 445.17486098156297),
    ("geom_thermal_tcore_mean_nx129", 409.47649768466408),
    ("geom_slice_tcore_mean_nx129", 392.46866253205582),
    ("geom_slice_tmean3d_mean_nx129", 338.38772271499448),
    ("geom_slice_tmean2d_mean_nx129", 346.86679867533257),
    ("geom_slice_qrms_mean_nx129", 1.5226510737021288e-10),
)

function suite_run_config(spec::Tuple)::SimulationConfig
    _, kind, _, nx, param, arm, seed = spec
    if kind === :boussinesq
        return make_boussinesq_case_config(; Nx=nx, Ra_sph=param, arm=arm, seed=seed)
    end
    return make_chondritic_sweep_config(; Nx=nx, k0=param, seed=seed)
end

const SUITE_HASHED_CONSTANTS = (
    :NX_SUITE,
    :SWEEP_CASE_ID,
    :GEOM_CASE_ID,
    :T_SURF_CHOND,
    :T_MELT_ICE_CHOND,
    :DT_ICE_CHOND,
    :L_ICE_CHOND,
    :T_FORM_MYR_CHOND,
    :T_END_MYR_CHOND,
    :NR_CHOND_POLAR,
    :NTHETA_CHOND_POLAR,
    :SWEEP_PERMS,
    :GEOM_RA_SPH,
    :GEOM_SEEDS,
    :GEOM_ARMS,
    :SUITE_REFERENCE_VALUES,
    HASHED_CASE_CONSTANTS...,
)

# Limit and pinned reference of a metric of the suite record, for `suite_digest_text`
suite_limit(id::AbstractString) = metric_limit(id)
suite_reference(id::AbstractString) = suite_reference_value(id)
# Modules whose physical constants the 1-D reference uses
const DIGEST_SOURCES = ()

"""
    suite_config_sha256(; rules...) -> String

Return 64-character lowercase SHA-256 digest of all `SUITE_RUN_SPECS` configs and constants and
of the rules of the suite (`suite_digest_text`, which takes the keywords).
"""
function suite_config_sha256(; rules...)::String
    io = IOBuffer()
    for spec in SUITE_RUN_SPECS
        tag = spec[1]
        cfg = suite_run_config(spec)
        println(io, "suite.", tag, "=", PSV._canonical_field_repr(collect(Any, spec)))
        _print_all_config_sections(io, cfg, "suite.$(tag).")
    end
    for name in SUITE_HASHED_CONSTANTS
        println(
            io, "case.", name, "=", PSV._canonical_field_repr(getfield(@__MODULE__, name))
        )
    end
    print(io, PSV.suite_digest_text(@__MODULE__; rules...))
    return bytes2hex(sha256(String(take!(io))))
end

"""
    expected_suite_config_summary() -> Dict{String,Any}

Build `[config]` summary dictionary matching `HYDROTHERMAL_FLOW_SUITE_CONFIG_KEYS`.
"""
function expected_suite_config_summary()::Dict{String,Any}
    return Dict{String,Any}(
        "tags" => [String(s[1]) for s in SUITE_RUN_SPECS],
        "Nx_grid_pair" => [NX_REFERENCE, NX_SUITE],
        "R_planet_m" => R_PLANET_CASE,
        "L_box_m" => L_BOX_CASE,
        "phi_init" => PHI_INIT_CASE,
        "sweep_permeabilities_m2" => collect(Float64, SWEEP_PERMS),
        "sweep_t_form_myr" => T_FORM_MYR_CHOND,
        "sweep_t_end_myr" => T_END_MYR_CHOND,
        "geom_Ra_sph" => GEOM_RA_SPH,
        "geom_seeds" => collect(Int, GEOM_SEEDS),
        "geom_arms" => [String(a) for a in GEOM_ARMS],
        "Nr_polar" => NR_POLAR_REF,
        "Ntheta_polar" => NTHETA_POLAR_REF,
        "Nr_chond_polar" => NR_CHOND_POLAR,
        "Ntheta_chond_polar" => NTHETA_CHOND_POLAR,
        "porosity_model" => "none",
        "hydrothermal_subgrid_active" => false,
    )
end

"""
    expected_suite_references() -> Dict{String,Float64}

Compute standalone polar reference values for every metric in `SUITE_METRIC_SPECS`.
"""
function expected_suite_references()::Dict{String,Float64}
    psub = solve_polar_rayleigh_darcy(; Ra_sph=RA_SUB_CASE)
    psup = solve_polar_rayleigh_darcy(; Ra_sph=RA_SUP_CASE)

    ch_refs = Dict(
        k0 => solve_polar_chondritic_planetesimal(;
            k0=k0, Nr=NR_CHOND_POLAR, Ntheta=NTHETA_CHOND_POLAR
        ) for k0 in SWEEP_PERMS
    )

    # 3-seed polar references for the 3 geometry arms at Ra = 300
    geom_polar = Dict{Symbol,NamedTuple}()
    for arm in GEOM_ARMS
        sols = [
            solve_polar_rayleigh_darcy(;
                Ra_sph=GEOM_RA_SPH, arm=arm, phases=seed_phases(sd)
            ) for sd in GEOM_SEEDS
        ]
        geom_polar[arm] = (;
            T_core=_mean([s.T_core for s in sols]),
            T_mean_3d=_mean([s.T_mean_3d for s in sols]),
            T_mean_2d=_mean([s.T_mean_2d for s in sols]),
            q_rms=_mean([s.q_rms for s in sols]),
        )
    end

    refs = Dict{String,Float64}(id => 0.0 for id in suite_metric_ids())
    refs["sub_core_tfinal_nx129"] = psub.T_core
    refs["sup_core_tfinal_nx129"] = psup.T_core
    refs["sup_tmean3d_nx129"] = psup.T_mean_3d
    refs["sup_nusselt_core_nx129"] = psup.Nu_core
    refs["sup_qrms_3d_nx129"] = psup.q_rms

    for (lbl, kv) in (
        ("k1e15", 1.0e-15),
        ("k1e14", 1.0e-14),
        ("k1e13", 1.0e-13),
        ("k3e13", 3.0e-13),
        ("k1e12", 1.0e-12),
    )
        refs["sweep_tcore_$(lbl)_nx65"] = ch_refs[kv].T_core
        if kv >= 1.0e-12
            refs["sweep_qrms_$(lbl)_nx65"] = ch_refs[kv].q_rms
        end
    end
    refs["sweep_lid_m_k1e12_nx65"] = ch_refs[1.0e-12].lid_thickness_m
    refs["sweep_tcore_k1e14_nx129"] = ch_refs[1.0e-14].T_core
    refs["sweep_tcore_k1e13_nx129"] = ch_refs[1.0e-13].T_core
    refs["sweep_tcore_k1e12_nx129"] = ch_refs[1.0e-12].T_core
    refs["sweep_lid_m_k1e12_nx129"] = ch_refs[1.0e-12].lid_thickness_m

    for sfx in ("nx65", "nx129")
        refs["geom_disk_tcore_mean_$(sfx)"] = geom_polar[:disk_2d].T_core
        refs["geom_thermal_tcore_mean_$(sfx)"] = geom_polar[:thermal_only].T_core
        refs["geom_slice_tcore_mean_$(sfx)"] = geom_polar[:spherical_slice].T_core
        refs["geom_slice_tmean3d_mean_$(sfx)"] = geom_polar[:spherical_slice].T_mean_3d
        refs["geom_slice_tmean2d_mean_$(sfx)"] = geom_polar[:spherical_slice].T_mean_2d
        refs["geom_slice_qrms_mean_$(sfx)"] = geom_polar[:spherical_slice].q_rms
    end

    return refs
end

"""
    suite_reference_value(id; refs=nothing) -> Float64

Return pinned polar reference value (or `0.0` for `le_atol` metrics) of suite metric `id`.
"""
function suite_reference_value(id::AbstractString; refs=nothing)::Float64
    if refs !== nothing
        haskey(refs, id) || throw(ArgumentError("'$id' is not a suite metric"))
        return refs[id]
    end
    id in suite_metric_ids() || throw(ArgumentError("'$id' is not a suite metric"))
    for (k, v) in SUITE_REFERENCE_VALUES
        k == id && return v
    end
    metric_limit(id).comparison == "le_atol" && return 0.0
    return throw(ArgumentError("No pinned reference registered for suite metric '$id'"))
end

"""
    check_suite_record_static(path; check_doc_sync=true, refs=nothing) -> Tuple{Bool,Vector{String}}

Statically verify `hydrothermal_flow_suite.toml` against `suite_config_sha256`,
pinned polar references, tolerances, and cross-metric discrimination invariants.
"""
function check_suite_record_static(
    path::String=normpath(joinpath(@__DIR__, "records", "hydrothermal_flow_suite.toml"));
    check_doc_sync::Bool=true,
    refs=nothing,
)::Tuple{Bool,Vector{String}}
    isempty(path) && throw(DomainError(path, "Record path must be non-empty"))
    isfile(path) || return (false, ["Suite record not found: $path"])
    raw = PSV._parse_record(path)
    raw isa String && return (false, [raw])
    ok_schema, errs = PSV.validate_record_dict(raw; require_doc_pages=true, check_doc_sync)
    ok_schema || return (false, errs)
    errors = String[]
    meta = raw["metadata"]
    String(meta["id"]) == SUITE_RECORD_ID ||
        push!(errors, "Record id '$(meta["id"])' is not '$SUITE_RECORD_ID'")
    sha = suite_config_sha256()
    String(meta["config_sha256"]) == sha || push!(
        errors,
        "Recorded config_sha256 ($(meta["config_sha256"])) does not match suite SHA-256 ($sha)",
    )
    MSV._check_config_summary!(errors, raw["config"], expected_suite_config_summary())
    ids = [String(m["id"]) for m in raw["metrics"]]
    ids == suite_metric_ids() ||
        push!(errors, "Recorded metric ids $ids do not match $(suite_metric_ids())")
    spec_by_id = Dict(s[1] => s for s in SUITE_METRIC_SPECS)
    val_by_id = Dict{String,Float64}()
    for m in raw["metrics"]
        mid = String(m["id"])
        haskey(spec_by_id, mid) || continue
        _, exp_case, exp_nx = spec_by_id[mid]
        String(m["case"]) == exp_case ||
            push!(errors, "Metric '$mid' has case '$(m["case"])', not '$exp_case'")
        Int(m["nx"]) == exp_nx ||
            push!(errors, "Metric '$mid' has nx $(m["nx"]), not $exp_nx")
        String(m["units"]) == metric_units(mid) || push!(
            errors,
            "Metric '$mid' has units '$(m["units"])', not '$(metric_units(mid))'",
        )
        _check_recorded_limit!(errors, mid, m)
        value = Float64(m["value"])
        val_by_id[mid] = value
        ref_v = Float64(m["reference"])
        pinned = suite_reference_value(mid; refs)
        isapprox(ref_v, pinned; rtol=1.0e-10, atol=1.0e-12) || push!(
            errors,
            "Recorded reference of '$mid' ($ref_v) differs from polar reference ($pinned)",
        )
        metric_passes(mid, value, pinned) ||
            push!(errors, "Metric '$mid' = $value fails its limit around $pinned")
    end
    # Cross-metric physical discrimination checks on the recorded suite
    if isempty(errors)
        for sfx in ("nx65", "nx129")
            d_tc = val_by_id["geom_disk_tcore_mean_$(sfx)"]
            t_tc = val_by_id["geom_thermal_tcore_mean_$(sfx)"]
            s_tc = val_by_id["geom_slice_tcore_mean_$(sfx)"]
            (d_tc - t_tc > DISK_THERMAL_MIN_K && t_tc - s_tc > THERMAL_SLICE_MIN_K) ||
                push!(
                    errors,
                    "Geometry arms at $sfx fail ordering disk ($d_tc) > thermal ($t_tc) > slice ($s_tc)",
                )
            lid_v = val_by_id["sweep_lid_m_k1e12_$(sfx)"]
            (first(FROZEN_LID_RANGE_M) <= lid_v <= last(FROZEN_LID_RANGE_M)) || push!(
                errors,
                "Recorded frozen lid at $sfx ($lid_v m) lies outside [800, 10000] m",
            )
        end
        (
            val_by_id["sweep_tcore_k1e13_nx65"] - val_by_id["sweep_tcore_k1e12_nx65"] >
            CORE_COOLING_MIN_K
        ) || push!(
            errors,
            "Nx=65 sweep fails >75 K convective core cooling across 1e-13..1e-12 m^2",
        )
        (
            val_by_id["sweep_tcore_k1e14_nx129"] - val_by_id["sweep_tcore_k1e12_nx129"] >
            CORE_COOLING_MIN_K
        ) || push!(
            errors,
            "Nx=129 sweep fails >75 K convective core cooling across 1e-14..1e-12 m^2",
        )
        (val_by_id["geom_thermal_adv_res_mean_nx129"] >= ADV_RESIDUAL_MIN) || push!(
            errors,
            "geom_thermal_adv_res_mean_nx129 ($(val_by_id["geom_thermal_adv_res_mean_nx129"])) fails >= 1e-2 non-conservation floor",
        )
    end
    return (isempty(errors), errors)
end

"""
    write_synthetic_suite_dir_from_record!(sdir, suite_record_path) -> Nothing

Populate `sdir` with synthetic `result_<tag>.csv` files reconstructed from `suite_record_path`
for fast exporter CLI round-trip unit testing.
"""
function write_synthetic_suite_dir_from_record!(
    sdir::String, suite_record_path::String
)::Nothing
    raw = TOML.parsefile(suite_record_path)
    smap = Dict(String(m["id"]) => Float64(m["value"]) for m in raw["metrics"])
    write(joinpath(sdir, "header.csv"), join(SUITE_RESULT_HEADER, ",") * "\n")
    for (tag, kind, cid, nx, param, arm, seed) in SUITE_RUN_SPECS
        dx = L_BOX_CASE / (nx - 1)
        lid_val = 1250.0
        tc, t3d, t2d, nu, qr_v, adv_r = if tag == "sub_nx129"
            (smap["sub_core_tfinal_nx129"], 367.0, 385.0, 1.0, 8.0e-13, 1.0e-6)
        elseif tag == "sup_nx129"
            (
                smap["sup_core_tfinal_nx129"],
                smap["sup_tmean3d_nx129"],
                355.0,
                smap["sup_nusselt_core_nx129"],
                smap["sup_qrms_3d_nx129"],
                smap["sup_adv_power_residual_nx129"],
            )
        elseif startswith(tag, "sweep_")
            parts = split(tag, '_')
            lbl = parts[2]
            sfx = parts[3]
            tc_v = smap["sweep_tcore_$(lbl)_$(sfx)"]
            q_v = get(smap, "sweep_qrms_$(lbl)_$(sfx)", 1.0e-12)
            lid_val = get(smap, "sweep_lid_m_$(lbl)_$(sfx)", 2083.3333333333285)
            (tc_v, 550.0, 560.0, 1.1, q_v, 5.0e-6)
        else
            parts = split(tag, '_')
            arm_lbl = parts[2]
            sfx = parts[4]
            base_tc = smap["geom_$(arm_lbl)_tcore_mean_$(sfx)"]
            sp = arm_lbl == "slice" ? smap["geom_slice_seed_spread_tcore_$(sfx)"] : 1.0
            off = seed == 42 ? -0.5 * sp : (seed == 44 ? 0.5 * sp : 0.0)
            t3 = arm_lbl == "slice" ? smap["geom_slice_tmean3d_mean_$(sfx)"] : 350.0
            t2 = arm_lbl == "slice" ? smap["geom_slice_tmean2d_mean_$(sfx)"] : 365.0
            qv = arm_lbl == "slice" ? smap["geom_slice_qrms_mean_$(sfx)"] : 1.5e-10
            ar = if sfx == "nx129" && arm_lbl in ("slice", "thermal")
                smap["geom_$(arm_lbl)_adv_res_mean_nx129"]
            else
                (arm_lbl == "slice" ? 5.0e-7 : 3.0e-2)
            end
            (base_tc + off, t3, t2, 1.7, qv, ar)
        end
        row = join(
            (
                tag,
                kind,
                cid,
                nx,
                param,
                arm,
                seed,
                dx,
                tc,
                t3d,
                t2d,
                nu,
                qr_v,
                adv_r,
                1.0e-7,
                lid_val,
                20.0,
            ),
            ",",
        )
        write(joinpath(sdir, "result_$(tag).csv"), row * "\n")
    end
    return nothing
end

end # module HydrothermalFlowValidation
