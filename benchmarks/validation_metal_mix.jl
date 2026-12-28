"""
Spherical finite volumes for dry Fe, FeS and silicate.
The independent variables are the volumes of Fe and FeS at their solid densities.
Only the liquid contributes to segregation.
"""
module MetalMixValidation

if isdefined(parentmodule(@__MODULE__), :CoreFormationValidation)
    const CF = getfield(parentmodule(@__MODULE__), :CoreFormationValidation)
else
    include(joinpath(@__DIR__, "validation_core_formation.jl"))
    const CF = CoreFormationValidation
end
const PSV = CF.PSV

export metal_state, solve_metal_mix_sphere, solve_metal_mix_isothermal

# Dry reference densities [kg/m^3] and molar masses [kg/mol] of Fe and S.
const RHO_FE = 7874.0
const RHO_FES = 4830.0
const M_Fe = 0.055845
const M_S = 0.03206
const S_FES = M_S / (M_Fe + M_S)
const T_EUT = 1263.0
const T_FES = 1463.0
const T_FE = 1808.9

"""Fe liquidus [K] at mole fraction x of FeS, Buono and Walker (2011), Eq. 1."""
_liquidus(x) = evalpoly(x, (T_FE, -1412.0, 4610.8, -6349.1, 2370.4))

"""Derivative [K] of the 1 bar liquidus with respect to the FeS mole fraction x."""
_slope(x) = evalpoly(x, (-1412.0, 9221.6, -19047.3, 9481.6))

"""Bisect a sign change of f in the mole fraction interval [lo, hi]."""
function _root(f, lo, hi)
    left = signbit(f(lo))
    for _ in 1:55
        mid = (lo + hi) / 2
        if signbit(f(mid)) == left
            lo = mid
        else
            hi = mid
        end
    end
    return (lo + hi) / 2
end

const X_EUT = _root(x -> _liquidus(x) - T_EUT, 0.0, 1.0)
const S_EUT = X_EUT * M_S / (M_Fe + X_EUT * M_S)

# The extrema of -x^2 T'(x) satisfy 2 T'(x) + x T''(x) = 0.
"""Return 2 T' + x T'' [K] from the polynomial for the iron liquidus."""
_turn(x) = evalpoly(x, (-2824.0, 27664.8, -76189.2, 47408.0))
const X_LOW = _root(_turn, 0.0, 0.2)
const X_HIGH = _root(_turn, 0.2, X_EUT)

"""
Return melt mass fraction and slope [1/K] at T [K] on the Fe side.

For sulfur mass fraction w, the lever rule gives F = w + a/x and
dF/dT = -a/(x^2 T'). Where the slope first exceeds 1/dT [1/K], continue
along the tangent until it meets the equilibrium curve or F reaches unity.
The sigmoidal liquidus permits two disjoint intervals of rapid melting.
"""
function _iron_melt(T, w, dT)
    iszero(w) &&
        return (clamp((T - T_FE) / dT, 0.0, 1.0), T_FE <= T < T_FE + dT ? 1 / dT : 0.0)
    a = w * M_Fe / M_S
    x_bulk = a / (1 - w)
    F, slope = 1.0, 0.0
    if T < _liquidus(x_bulk)
        x = _root(y -> _liquidus(y) - T, x_bulk, X_EUT)
        F, slope = w + a / x, -a / (x^2 * _slope(x))
    end
    for (lo, hi) in ((X_HIGH, X_EUT), (0.0, X_LOW))
        left = max(lo, x_bulk)
        left < hi && T > _liquidus(hi) || continue
        target = a * dT
        if -left^2 * _slope(left) < target <= -hi^2 * _slope(hi)
            xt = _root(y -> -y^2 * _slope(y) - target, left, hi)
            start = _liquidus(xt)
            tangent = w + a / xt + (T - start) / dT
            if T >= start && tangent < F
                F, slope = tangent, 1 / dT
            end
        end
    end
    return F, slope
end

"""
Return melt mass fraction and slope [1/K] for the straight FeS liquidus.

For T [K] and bulk sulfur mass fraction w the lever rule gives F = b/(T_FES - T).
The tangent with slope 1/dT starts sqrt(b dT) [K] below the FeS end member.
"""
function _sulfide_melt(T, w, dT)
    b = (S_FES - w) * (T_FES - T_EUT) / (S_FES - S_EUT)
    span = sqrt(b * dT)
    if b < dT && T >= T_FES - span
        F = (T - T_FES + 2 * span) / dT
        return F >= 1 ? (1.0, 0.0) : (F, 1 / dT)
    elseif T >= T_FES - b
        return 1.0, 0.0
    end
    return b / (T_FES - T), b / (T_FES - T)^2
end

"""
    metal_state(T, w_S; dT=50.0)

# Arguments
Temperature T [K], sulfur mass fraction w_S in the metal and reaction width dT [K].
The Fe branch uses Buono and Walker (2011), Eq. 1, doi:10.1016/j.gca.2011.01.030.
The FeS branch joins the 1263 K eutectic to pure FeS at 1463 K in mass fraction.

# Returns
Metal melt mass fraction F, its right derivative dF_dT [1/K] and sulfur mass
fraction w_S_melt in that liquid. The lever rule uses the solid in excess also
on a tangent. The eutectic ramp scales the amount of this liquid at fixed
composition. With no liquid, w_S_melt denotes the bulk composition.

# Throws
DomainError for nonphysical temperature, composition or reaction width.
"""
function metal_state(T, w_S; dT=50.0)
    isfinite(T) && T > 0 || throw(DomainError(T, "Require finite T > 0 K"))
    0 <= w_S <= S_FES || throw(DomainError(w_S, "Require 0 <= w_S <= S_FES"))
    isfinite(dT) && dT > 0 || throw(DomainError(dT, "Require finite dT > 0 K"))
    t, w, width = Float64(T), Float64(w_S), Float64(dT)
    if t < T_EUT || t >= T_FE + width
        return (; F=t < T_EUT ? 0.0 : 1.0, dF_dT=0.0, w_S_melt=w)
    end
    if w <= S_EUT
        f, df = _iron_melt(t, w, width)
        liquid = iszero(f) ? w : w / f
    else
        f, df = _sulfide_melt(t, w, width)
        liquid = iszero(f) ? w : S_FES - (S_FES - w) / f
    end
    ramp = min((t - T_EUT) / width, 1.0)
    F = ramp * f
    dF_dT = ramp * df + (ramp < 1 ? f / width : 0.0)
    return (; F, dF_dT, w_S_melt=iszero(F) || F >= 1 ? w : liquid)
end

"""
Return Fe and FeS volume fractions of the dry rock from their wt% iron and sulfide.
The three component masses divided by solid densities give additive volumes [m^3].
Throw DomainError if a mass is negative or the metal exceeds the packing limit.
"""
function _initial(iron, sulfide)
    0 <= iron && 0 <= sulfide && iron + sulfide < 100 ||
        throw(DomainError((iron, sulfide), "Invalid dry composition in wt%"))
    fe, fes = iron / RHO_FE, sulfide / RHO_FES
    total = fe + fes + (100 - iron - sulfide) / PSV.RHO_SOL
    fe + fes <= CF.PHI_PACK_REF * total ||
        throw(DomainError((iron, sulfide), "Metal exceeds packing limit"))
    return fe / total, fes / total
end

"""
Return mass [kg/m^3 of dry rock], melt volume fractions, dF/dT [1/K] and
buoyancy contrast [kg/m^3] for T [K] and dry volume fractions fe and fes.
FeS contains all sulfur. The linear density law for liquid at 1500 K and the
thermal expansion factor enter only the force on the melt and its dissipation.
"""
function _phase(T, fe, fes)
    mass = fe * RHO_FE + fes * RHO_FES
    w = iszero(mass) ? 0.0 : S_FES * (fes * RHO_FES / mass)
    state = metal_state(T, w)
    z = state.w_S_melt / S_FES
    m = mass * state.F
    liq_fe = min(fe, m * (1 - z) / RHO_FE)
    liq_fes = min(fes, m * z / RHO_FES)
    density = (7020 - 5050 * state.w_S_melt) * max(0.5, 1 - 1.0e-4 * (T - 1500))
    return (; mass, state.F, state.dF_dT, liq_fe, liq_fes, drho=density - PSV.RHO_SOL)
end

"""Silicate melt fraction for T [K] on the linear solidus to liquidus interval."""
_sil(T) = CF._ramp(T, CF.T_SOL_SIL, CF.T_LIQ_SIL - CF.T_SOL_SIL)

"""Sensible heat capacity [J/(m^3 K)] for metal volume fraction x in dry rock."""
_capacity(x) = (1 - x) * PSV.RHOCP_SOL + x * CF.RHOCP_METAL_REF

"""
Spherical geometry and input checks shared by both finite volume solvers.
R_p [m], Nr shells, permeability k [m^2], percolation threshold crit and
duration [yr] give radii [m], face areas [m^2] and volumes [m^3].
Throw DomainError outside the physical domain.
"""
function _grid(R_p, Nr, k, crit, duration)
    isfinite(R_p) && R_p > 0 || throw(DomainError(R_p))
    Nr isa Integer && Nr >= 4 || throw(DomainError(Nr))
    isfinite(k) && k >= 0 || throw(DomainError(k))
    0 <= crit < 1 || throw(DomainError(crit))
    isfinite(duration) && duration > 0 || throw(DomainError(duration))
    R = Float64(R_p)
    dr = R / Nr
    r = [(i - 0.5) * dr for i in 1:Nr]
    area = [4pi * (i * dr)^2 for i in 1:Nr]
    V = [(4pi / 3) * ((i * dr)^3 - ((i - 1) * dr)^3) for i in 1:Nr]
    return (; R, dr, r, area, V, k=Float64(k), crit=Float64(crit))
end

"""
Inward metal flux and maximum wave speed [m/s] across one face.
Donor melt fraction p, receiver total metal fraction r, trapped volume fraction
trap and silicate melt fraction fs enter the Darcy and Godunov laws in
CoreFormationValidation. force is density contrast times gravity [Pa/m],
v0 is Stokes speed [m/s], k is permeability [m^2] and crit a volume fraction.
"""
@inline function _face_rate_1d(p, r, trap, fs, force, v0, k, crit)
    (p - trap <= 1.0e-15 || CF.PHI_PACK_REF - r <= 1.0e-12) && return 0.0, 0.0
    weight = CF._hermite01(fs, CF.F_SETTLE_START_REF, CF.F_PERC_END_REF)
    q, speed = 0.0, 0.0
    if p > crit && weight < 1 && force > 0
        perm = CF.metal_permeability_1d(p; k_metal_ref=k, phi_crit_perc=crit)
        q = (1 - weight) * perm * force / CF.ETA_METAL_LIQ
        speed = q * (CF.PERM_EXP_REF / (p - crit) + 2 / (1 - (p - crit)))
    end
    drift = q / p
    if weight > 0 && v0 > 0
        pack, exponent = CF.PHI_PACK_REF, CF.HINDERED_EXP_REF
        q += weight * CF.godunov_settling_flux_1d(p, r, v0)
        speed += weight * CF._godunov_wave_speed_1d(p, r, v0, exponent, pack)
        drift += weight * v0 * max(0.0, 1 - p / pack)^exponent
    end
    return q > 0 ? (q, max(speed, drift)) : (0.0, 0.0)
end

"""
Prepare subcycles at T [K] with porosity phi and dry Fe and FeS volume fractions.
Use hydrostatic gravity [m/s^2] from the solid reference volumes. Freeze the solid
metal [m^3], local buoyancy [Pa/m] and silicate state during this step. The Stokes
speed [m/s] uses the droplet diameter [m] of the corresponding reference case.
"""
function _transport(grid, fe, fes, phase, T, phi, diameter)
    V = grid.V
    rho = @. (1 - phi) * ((1 - fe - fes) * PSV.RHO_SOL + fe * RHO_FE + fes * RHO_FES)
    pressure, g = CF._hydrostatic_pressure_and_gravity(rho, grid.R)
    sil = _sil.(T)
    trap = CF.trap_fraction_1d.(sil)
    mobile = phi .< CF.PHI_DRY_METAL_MOBILE_REF
    force = [p.drho * gravity for (p, gravity) in zip(phase, g)]
    v0 = [
        if f >= CF.F_SETTLE_START_REF
            max(b, 0.0) * diameter^2 / (18 * CF.roscoe_viscosity_1d(f))
        else
            0.0
        end for (b, f) in zip(force, sil)
    ]
    liquid_fe = [p.liq_fe * v for (p, v) in zip(phase, V)]
    liquid_fes = [p.liq_fes * v for (p, v) in zip(phase, V)]
    fixed_fe = [max(0.0, x * v - l) for (x, v, l) in zip(fe, V, liquid_fe)]
    fixed_fes = [max(0.0, x * v - l) for (x, v, l) in zip(fes, V, liquid_fes)]
    solid = fixed_fe .+ fixed_fes
    total = solid .+ liquid_fe .+ liquid_fes
    return (;
        pressure,
        mobile,
        sil,
        trap,
        force,
        v0,
        liquid_fe,
        liquid_fes,
        fixed_fe,
        fixed_fes,
        solid,
        total,
        star=copy(T),
        heat=zeros(length(T)),
    )
end

"""
Set requested volume rates [m^3/s] from dry, adjacent shells and return the
largest characteristic speed [m/s] for the Courant step on grid.
"""
function _requests!(rates, a, grid)
    speed = 0.0
    @inbounds for j in eachindex(rates)
        i = j + 1
        if a.mobile[i] && a.mobile[j]
            p = (a.liquid_fe[i] + a.liquid_fes[i]) / grid.V[i]
            q, c = _face_rate_1d(
                p,
                a.total[j] / grid.V[j],
                a.trap[i],
                a.sil[i],
                a.force[i],
                a.v0[i],
                grid.k,
                grid.crit,
            )
            rates[j] = grid.area[j] * q
            speed = max(speed, c)
        else
            rates[j] = 0.0
        end
    end
    return speed
end

"""
Move melt [m^3] one face inward and the same volume of silicate outward.
Sweep from the centre so every donor still has its initial liquid composition.
The sensible heat transfer [J] uses donor temperatures [K] for both streams.
Each shell dissipates the work [J] of its local buoyancy over half a shell width.
Return the lowest liquid component volume fraction in this subcycle.
"""
function _exchange!(a, grid, flux, thermal)
    out_fe = out_fes = out_heat = 0.0
    minimum_share = Inf
    n = length(grid.V)
    @inbounds for i in 1:n
        in_fe = in_fes = in_heat = 0.0
        if i < n && flux[i] > 0
            j = i + 1
            available = a.liquid_fe[j] + a.liquid_fes[j]
            fraction = min(flux[i] / available, 1.0)
            in_fe = fraction * a.liquid_fe[j]
            in_fes = fraction * a.liquid_fes[j]
            if thermal
                in_heat =
                    (in_fe + in_fes) *
                    (CF.RHOCP_METAL_REF * a.star[j] - PSV.RHOCP_SOL * a.star[i])
                half_path = 0.5 * (in_fe + in_fes) * grid.dr
                a.heat[i] += half_path * a.force[i]
                a.heat[j] += half_path * a.force[j]
            end
        end
        v = grid.V[i]
        old = a.total[i]
        a.liquid_fe[i] += in_fe - out_fe
        a.liquid_fes[i] += in_fes - out_fes
        a.total[i] = a.solid[i] + a.liquid_fe[i] + a.liquid_fes[i]
        minimum_share = min(minimum_share, min(a.liquid_fe[i], a.liquid_fes[i]) / v)
        if thermal && (in_heat != 0 || out_heat != 0)
            a.star[i] =
                (_capacity(old / v) * a.star[i] + (in_heat - out_heat) / v) /
                _capacity(a.total[i] / v)
        end
        out_fe, out_fes, out_heat = in_fe, in_fes, in_heat
    end
    return minimum_share
end

"""
Integrate the inward rates for dt [s] under the reference CFL and packing limits.
Update dry component volume fractions fe, fes and return subcycle count and
minimum mobile fraction. A stalled Courant step raises an error.
"""
function _segregate!(fe, fes, a, grid, dt, thermal)
    rates = zeros(length(fe) - 1)
    flux = similar(rates)
    remaining = dt
    nsub = 0
    minimum_share = min(minimum(fe), minimum(fes))
    while remaining > 1.0e-12 * dt
        speed = _requests!(rates, a, grid)
        iszero(speed) && break
        sub = min(remaining, CF.CFL_SETTLING_REF * grid.dr / speed)
        remaining - sub < remaining || error("Courant step too small")
        CF._limit_inward_flux_1d!(flux, rates, a.total, a.solid, grid.V, a.trap, sub)
        minimum_share = min(minimum_share, _exchange!(a, grid, flux, thermal))
        remaining -= sub
        nsub += 1
    end
    if nsub > 0
        @. fe = (a.fixed_fe + a.liquid_fe) / grid.V
        @. fes = (a.fixed_fes + a.liquid_fes) / grid.V
    end
    return nsub, minimum_share
end

"""
Calculate equivalent core radius [m], metal mass [kg] and sulfur mass fraction.
Use all shells with dry metal volume fraction at least 0.40, shell volume V [m^3]
and solid component densities. The sulfur fraction is zero for an absent core.
"""
function _core(fe, fes, V)
    volume = iron_mass = sulfide_mass = 0.0
    for i in eachindex(V)
        fe[i] + fes[i] >= CF.PHI_CORE_THRESHOLD_REF || continue
        volume += V[i]
        iron_mass += RHO_FE * fe[i] * V[i]
        sulfide_mass += RHO_FES * fes[i] * V[i]
    end
    mass = iron_mass + sulfide_mass
    return cbrt(3 * volume / (4pi)), mass, iszero(mass) ? 0.0 : S_FES * sulfide_mass / mass
end

"""Return relative drift in dry component volume [m^3] against initial fraction x0."""
function _drift(x, x0, V)
    current = sum(x .* V)
    initial = x0 * sum(V)
    return iszero(initial) ? current / sum(V) : abs(current - initial) / initial
end

"""
    solve_metal_mix_isothermal(; iron, sulfide, T_iso, R_p, Nr, k_metal_ref, t_yr,
                                phi_crit_perc=0.05)

# Arguments
Fe and FeS [wt% dry rock], temperature [K], radius [m], shell count,
permeability [m^2], duration [yr] and percolation threshold by volume.
Use 40 steps and the 0.04 m drop diameter of solve_isothermal_segregation_1d.

# Returns
Shell radii and equivalent core radius [m], dry volume fractions, core metal
mass [kg], sulfur mass fraction, maximum relative volume errors and subcycles.

# Throws
DomainError for invalid composition, geometry, time, permeability or temperature.
"""
function solve_metal_mix_isothermal(;
    iron, sulfide, T_iso, R_p, Nr, k_metal_ref, t_yr, phi_crit_perc=0.05
)
    grid = _grid(R_p, Nr, k_metal_ref, phi_crit_perc, t_yr)
    fe0, fes0 = _initial(iron, sulfide)
    fe, fes = fill(fe0, Nr), fill(fes0, Nr)
    T, phi = fill(Float64(T_iso), Nr), zeros(Nr)
    dt = t_yr * PSV.YEARLENGTH_S / 40
    fe_error = fes_error = 0.0
    minimum_share = min(fe0, fes0)
    max_subcycles = 0
    for _ in 1:40
        phase = _phase.(T, fe, fes)
        a = _transport(grid, fe, fes, phase, T, phi, 0.04)
        nsub, low = _segregate!(fe, fes, a, grid, dt, false)
        minimum_share = min(minimum_share, low)
        max_subcycles = max(max_subcycles, nsub)
        fe_error = max(fe_error, _drift(fe, fe0, grid.V))
        fes_error = max(fes_error, _drift(fes, fes0, grid.V))
    end
    rcore, core_mass, core_sulfur = _core(fe, fes, grid.V)
    return (;
        r=grid.r,
        iron=fe,
        sulfide=fes,
        share=fe .+ fes,
        rcore,
        core_mass,
        core_sulfur,
        iron_rel_error=fe_error,
        sulfide_rel_error=fes_error,
        minimum_share,
        max_subcycles,
    )
end

"""
Compute cold porosity by the hydrostatic iteration of solve_core_formation_sphere.
Use initial dry volume fractions x and y, initial pore fraction phi_init,
grid radii [m] and pressure [Pa] converted to bar for the compaction law.
"""
function _porosity(grid, x, y, phi_init)
    0 <= phi_init <= 1 || throw(DomainError(phi_init))
    rho = RHO_FE * x + RHO_FES * y + PSV.RHO_SOL * (1 - x - y)
    phi = fill(min(Float64(phi_init), PSV.PHI_CAP), length(grid.V))
    for _ in 1:100
        P, _ = CF._hydrostatic_pressure_and_gravity(rho .* (1 .- phi), grid.R)
        new = [min(phi_init, PSV.phi_cold(p * 1.0e-5), PSV.PHI_CAP) for p in P]
        maximum(abs.(new .- phi)) < 1.0e-14 && return new
        phi = new
    end
    return error("Cold porosity did not converge")
end

"""
Apply cold compaction and hot sintering from PorousShellValidation.
Update pore fraction phi, cold limit cold and cumulative sintered fraction loss
at pressure P [Pa], final T [K] and duration dt [s].
"""
function _sinter!(phi, cold, loss, P, T, dt)
    for i in eachindex(phi)
        bar = 1.0e-5 * P[i]
        if loss[i] <= PSV.DPHI_SINTERED
            cold[i] = min(cold[i], PSV.phi_cold(bar), PSV.PHI_CAP)
            phi[i] = min(phi[i], cold[i])
        end
        new = PSV.sinter_step_ref(phi[i], cold[i], bar, T[i], dt)
        loss[i] += phi[i] - new
        phi[i] = new
    end
    return nothing
end

"""
Return face conductances [W/K] for shell conductivity k [W/(m K)] on grid.
Use the selected face mean, zero central flux and half a cell at the surface.
"""
function _conductance(grid, k, face_mode)
    cond = zeros(length(k) + 1)
    for i in 2:length(k)
        left, right = k[i - 1], k[i]
        mean_k = face_mode === :harmonic ? 2 / (1 / left + 1 / right) : (left + right) / 2
        cond[i] = grid.area[i - 1] * mean_k / grid.dr
    end
    cond[end] = grid.area[end] * k[end] / (0.5 * grid.dr)
    return cond
end

"""
Solve the implicit heat equation for shell temperatures [K] over dt [s].
T gives the initial temperatures [K], capacity the shell heat capacities [J/K],
power the sources [W] and cond the face conductances [W/K].

One step of iterative refinement uses the net power at each shell. Temperature
differences across faces keep the residual accurate when conduction dominates
heat storage. The central flux is zero and the surface is at PSV.T_SPACE.
"""
function _solve_heat(T, capacity, power, cond, dt)
    diag = [capacity[i] / dt + cond[i] + cond[i + 1] for i in eachindex(T)]
    off = -cond[2:(end - 1)]
    rhs = capacity ./ dt .* T .+ power
    rhs[end] += cond[end] * PSV.T_SPACE
    next = PSV._thomas(off, diag, off, rhs)

    # Each outward flux leaves one shell and enters its neighbour.
    inward = 0.0
    for i in eachindex(T)
        outer = i < length(T) ? next[i + 1] : PSV.T_SPACE
        outward = cond[i + 1] * (next[i] - outer)
        rhs[i] = power[i] + (inward - outward) - capacity[i] * (next[i] - T[i]) / dt
        inward = outward
    end
    return next .+ PSV._thomas(off, diag, off, rhs)
end

"""
Advance T [K] over dt [s] by implicit conduction with coefficients at step start.
The thermal state contains porosity, dry component fractions and melt properties.
The transport state supplies exchange temperatures [K] and dissipation [J].
q_sil [W/kg silicate] is the step mean from 26Al. Each latent term is mass per
bulk volume times latent heat times the derivative of the melt mass fraction.

Return temperatures [K], net heat [J], integrated enthalpy change [J] and
the relative linear heat balance residual. As in solve_core_formation_sphere,
the enthalpy diagnostic uses fixed composition and porosity within a heat step.
"""
function _thermal_step(grid, state, a, dt, q_sil, soft, face_mode)
    (; T, phi, fe, fes, phase) = state
    V = grid.V
    k, capacity, power = similar(T), similar(T), similar(T)
    for i in eachindex(T)
        x = fe[i] + fes[i]
        solid = 1 - phi[i]
        grain = PSV.k_mixture_ref(PSV.K_SOL, CF.K_METAL_COND, x)
        k[i] = PSV.k_soft_turb_ref(PSV.k_porous_ref(grain, phi[i]), T[i]; soft_turb=soft)
        c = _capacity(x) + phase[i].mass * CF.L_METAL_REF * phase[i].dF_dT
        if CF.T_SOL_SIL < T[i] < CF.T_LIQ_SIL
            c += (1 - x) * PSV.RHO_SOL * CF.L_MELT_SIL / (CF.T_LIQ_SIL - CF.T_SOL_SIL)
        end
        capacity[i] = solid * c * V[i]
        al = (1 - x) * PSV.RHO_SOL * q_sil
        exchange = _capacity(x) * (a.star[i] - T[i]) / dt
        power[i] = solid * (al + exchange) * V[i] + a.heat[i] / dt
    end
    cond = _conductance(grid, k, face_mode)
    next = _solve_heat(T, capacity, power, cond, dt)
    source = dt * (sum(power) - cond[end] * (next[end] - PSV.T_SPACE))
    stored, enthalpy = 0.0, 0.0
    for i in eachindex(T)
        change = next[i] - T[i]
        stored += capacity[i] * change
        x = fe[i] + fes[i]
        d_sil = _sil(next[i]) - a.sil[i]
        d_met = _phase(next[i], fe[i], fes[i]).F - phase[i].F
        latent =
            (1 - x) * PSV.RHO_SOL * CF.L_MELT_SIL * d_sil +
            phase[i].mass * CF.L_METAL_REF * d_met
        enthalpy += V[i] * (1 - phi[i]) * (_capacity(x) * change + latent)
    end
    residual = abs(stored - source) / max(abs(stored), abs(source), eps())
    return next, source, enthalpy, residual
end

"""
    solve_metal_mix_sphere(; iron, sulfide, R_p, phi_init, t_form_yr, t_end_yr,
                            dt_yr, Nr, k_metal_ref, phi_crit_perc=0.05,
                            face_mode=:harmonic)

# Arguments
Initial free Fe and FeS [wt% dry rock], radius [m], pore fraction, formation age
[yr], duration after formation [yr], time step [yr], shell count, permeability
[m^2], percolation threshold by volume and face conductivity mean.
The heat source follows radiogenic_heating_1d with the initial metal mass
fraction capped at the CI iron abundance. Only silicate contains 26Al.
There is no 60Fe source.

# Returns
Shell radii [m], final and maximum T [K], dry volume fractions, porosity,
time series of core radius [m], metal mass [kg], sulfur mass fraction and
centre temperature [K]. Volume errors are maxima over steps. The enthalpy
residual compares cumulative fixed-composition enthalpy change with net heat.
Core mass uses the same shell volumes as the component conservation laws.

# Throws
DomainError for invalid physical inputs or a nonintegral step count.
ArgumentError for an unknown face mean.
"""
function solve_metal_mix_sphere(;
    iron,
    sulfide,
    R_p,
    phi_init,
    t_form_yr,
    t_end_yr,
    dt_yr,
    Nr,
    k_metal_ref,
    phi_crit_perc=0.05,
    face_mode=:harmonic,
)
    grid = _grid(R_p, Nr, k_metal_ref, phi_crit_perc, t_end_yr)
    isfinite(t_form_yr) && t_form_yr >= 0 || throw(DomainError(t_form_yr))
    isfinite(dt_yr) && dt_yr > 0 || throw(DomainError(dt_yr))
    n = round(Int, t_end_yr / dt_yr)
    n >= 1 && isapprox(n * dt_yr, t_end_yr; rtol=1.0e-12) ||
        throw(DomainError(dt_yr, "Require a whole number of steps"))
    face_mode in (:harmonic, :arithmetic) || throw(ArgumentError("Invalid face mean"))
    soft = CF.reference_soft_turb_cf(; face_mode)
    fe0, fes0 = _initial(iron, sulfide)
    fe, fes = fill(fe0, Nr), fill(fes0, Nr)
    phi = _porosity(grid, fe0, fes0, phi_init)
    cold, loss = copy(phi), zeros(Nr)
    T = fill(PSV.T_SPACE, Nr)
    T_max = copy(T)
    dt = dt_yr * PSV.YEARLENGTH_S
    w_metal = (iron + sulfide) / 100
    silicate_factor = 1 / (1 - min(w_metal, PSV.X_FE))
    rcore_hist, core_mass_hist, core_sulfur, tc_hist = ntuple(_ -> zeros(n), 4)
    fe_error = fes_error = energy_residual = heat = enthalpy = 0.0
    minimum_share, max_subcycles = min(fe0, fes0), 0
    for step in 1:n
        phase = _phase.(T, fe, fes)
        state = (; T, phi, fe=copy(fe), fes=copy(fes), phase)
        a = _transport(grid, fe, fes, phase, T, phi, CF.D_DROP_FIXED_REF)
        nsub, low = _segregate!(fe, fes, a, grid, dt, true)
        max_subcycles = max(max_subcycles, nsub)
        minimum_share = min(minimum_share, low)
        age = t_form_yr * PSV.YEARLENGTH_S + (step - 1) * dt
        q_sil = silicate_factor * PSV.q_al_step(age, dt, PSV.RATIO_AL_L16)
        T, source, delta, residual = _thermal_step(
            grid, state, a, dt, q_sil, soft, face_mode
        )
        heat += source
        enthalpy += delta
        energy_residual = max(energy_residual, residual)
        _sinter!(phi, cold, loss, a.pressure, T, dt)
        T_max .= max.(T_max, T)
        rcore_hist[step], core_mass_hist[step], core_sulfur[step] = _core(fe, fes, grid.V)
        tc_hist[step] = T[1]
        fe_error = max(fe_error, _drift(fe, fe0, grid.V))
        fes_error = max(fes_error, _drift(fes, fes0, grid.V))
    end
    return (;
        r=grid.r,
        T,
        T_max,
        share=fe .+ fes,
        iron=fe,
        sulfide=fes,
        phi_d=phi,
        rcore=rcore_hist[end],
        rcore_hist,
        core_mass_hist,
        core_sulfur,
        tc_hist,
        iron_rel_error=fe_error,
        sulfide_rel_error=fes_error,
        energy_residual,
        enthalpy_residual=abs(enthalpy - heat) / max(abs(heat), eps()),
        minimum_share,
        max_subcycles,
        dt_yr,
        silicate_factor,
    )
end

end
