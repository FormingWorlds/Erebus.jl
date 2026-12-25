# Boiling point and heat of boiling of pore water, from the equations for saturated water of
# IAPWS SR1-86(1992): Wagner and Pruss (1993), https://doi.org/10.1063/1.555926

"""
Reduced distance `1 - T / T_c` from the critical temperature [-], for a temperature `T` [K] at
which liquid water and vapour can be in equilibrium (SR1-86, Eq. 10).

$(SIGNATURES)

# Arguments
- `T`: temperature [K].

# Returns
- `τ`: reduced distance [-], from 0.578 at the triple point to 0 at the critical point.

# Throws
- `DomainError`: `T` outside `[T_TRIPLE_WATER, T_CRITICAL_WATER]`, or not finite.
"""
@inline function _saturated_water_tau(T::Real)::Float64
    T_TRIPLE_WATER <= T <= T_CRITICAL_WATER || throw(
        DomainError(
            T,
            "liquid water and vapour are in equilibrium only from $T_TRIPLE_WATER to $T_CRITICAL_WATER K",
        ),
    )
    return (T_CRITICAL_WATER - T) / T_CRITICAL_WATER  # exact difference near T_c
end

"""
Vapour pressure of water [Pa] (SR1-86, Eq. 1).

$(SIGNATURES)

[`compute_water_vapor_pressure`](@ref) is the law for ice and water at the surface: it also covers
ice, but above 273.16 K it falls below this one (by 5 % at 478 K and 31 % at 647 K).

# Arguments
- `T`: temperature [K], from the triple point (273.16 K) to the critical point (647.096 K).

# Returns
- `p`: pressure at which water of temperature `T` boils [Pa].

# Throws
- `DomainError`: `T` outside this range, or not finite.
"""
function water_vapour_pressure(T::Real)::Float64
    τ = _saturated_water_tau(T)
    ln_p =
        T_CRITICAL_WATER / T * (
            -7.85951783τ + 1.84408259τ^1.5 - 11.7866497τ^3 + 22.6807411τ^3.5 -
            15.9618719τ^4 + 1.80122502τ^7.5
        )
    return P_CRITICAL_WATER * exp(ln_p)
end

"""
Slope `dp/dT` of the vapour pressure of water [Pa/K], the derivative of SR1-86, Eq. 1.

$(SIGNATURES)

# Arguments
- `T`: temperature [K], from 273.16 to 647.096 K.

# Returns
- `dp_dT`: slope of the vapour pressure curve [Pa/K].

# Throws
- `DomainError`: `T` outside this range, or not finite.
"""
function water_vapour_pressure_slope(T::Real)::Float64
    τ = _saturated_water_tau(T)
    p = water_vapour_pressure(T)
    d_sum =
        -7.85951783 + 1.5 * 1.84408259τ^0.5 - 3 * 11.7866497τ^2 + 3.5 * 22.6807411τ^2.5 -
        4 * 15.9618719τ^3 + 7.5 * 1.80122502τ^6.5
    return -p / T * (log(p / P_CRITICAL_WATER) + d_sum)
end

"""
Density of liquid water at its boiling point [kg/m³] (SR1-86, Eq. 2).

$(SIGNATURES)

# Arguments
- `T`: boiling temperature [K], from 273.16 to 647.096 K.

# Returns
- `ρ`: density of the liquid [kg/m³].

# Throws
- `DomainError`: `T` outside this range, or not finite.
"""
function saturated_liquid_density(T::Real)::Float64
    c = cbrt(_saturated_water_tau(T))
    return RHO_CRITICAL_WATER * (
        1.0 + 1.99274064c + 1.09965342c^2 - 0.510839303c^5 - 1.75493479c^16 -
        45.5170352c^43 - 6.74694450e5 * c^110
    )
end

"""
Density of steam at the boiling point of water [kg/m³] (SR1-86, Eq. 3).

$(SIGNATURES)

# Arguments
- `T`: boiling temperature [K], from 273.16 to 647.096 K.

# Returns
- `ρ`: density of the steam [kg/m³].

# Throws
- `DomainError`: `T` outside this range, or not finite.
"""
function saturated_vapour_density(T::Real)::Float64
    s = _saturated_water_tau(T)^(1 / 6)
    return RHO_CRITICAL_WATER * exp(
        -2.03150240s^2 - 2.68302940s^4 - 5.38626492s^8 - 17.2991605s^18 - 44.7586581s^37 -
        63.9201063s^71,
    )
end

"""
Heat that boils 1 kg of water at the temperature `T` [J/kg], by Clausius-Clapeyron.

$(SIGNATURES)

It is the difference of the enthalpy of steam and liquid, SR1-86, Eq. 7 minus Eq. 6:
`L = T (dp/dT) (1/ρ_vapour - 1/ρ_liquid)`. It falls from 2.50 MJ/kg at the triple point to 0 at the
critical point.

# Arguments
- `T`: boiling temperature [K], from 273.16 to 647.096 K.

# Returns
- `L`: heat of boiling [J/kg].

# Throws
- `DomainError`: `T` outside this range, or not finite.
"""
function heat_of_boiling(T::Real)::Float64
    volume_gain = 1.0 / saturated_vapour_density(T) - 1.0 / saturated_liquid_density(T)
    return T * water_vapour_pressure_slope(T) * volume_gain
end

"""
Temperature at which water boils under the pressure `p` [K]; `Inf` at or above the critical
pressure (22.064 MPa), where liquid and steam are the same fluid and nothing boils.

$(SIGNATURES)

4 Newton steps in `ln p` invert [`water_vapour_pressure`](@ref) to a relative error in `p` below 1e-13.
That law gives 611.65707 Pa at 273.16 K, so a pressure between `P_TRIPLE_WATER` and this value gives 273.16 K.

# Arguments
- `p`: pressure of the steam [Pa], finite and at least the triple point pressure (611.657 Pa).

# Returns
- `T_b`: boiling temperature [K], between 273.16 and 647.096 K, or `Inf`.

# Throws
- `DomainError`: `p` below the triple point pressure, where ice turns to vapour without a liquid,
  or not finite.
"""
function boiling_temperature(p::Real)::Float64
    (isfinite(p) && p >= P_TRIPLE_WATER) || throw(
        DomainError(
            p, "water boils only at a finite pressure of at least $P_TRIPLE_WATER Pa"
        ),
    )
    p >= P_CRITICAL_WATER && return Inf
    # Start from Eq. 1 with its first term only
    T = T_CRITICAL_WATER / (1.0 - log(p / P_CRITICAL_WATER) / 7.85951783)
    for _ in 1:4
        p_T = water_vapour_pressure(T)
        T += p_T * log(p / p_T) / water_vapour_pressure_slope(T)
        T = clamp(T, T_TRIPLE_WATER, T_CRITICAL_WATER)
    end
    return T
end
