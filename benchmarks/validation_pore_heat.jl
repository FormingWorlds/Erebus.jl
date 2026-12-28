"""
    PoreHeatValidation

Cases for ice and water in the pores whose conductivity and heat capacity depend on temperature.
The reference values of this file come from the IAPWS releases and not from `Erebus`.
"""
module PoreHeatValidation

using Erebus
using ..IceMeltingValidation:
    IceMeltingValidation, BOX_POROSITY, ICE_HEAT, YEAR_S, box_config, start_box, take_step!

const ROCK_HEAT_CAPACITY = 3.3e6  # J/(m^3 K), solid rock of the boxes

"""
Isobaric heat capacity of ice at 0.1 MPa [K => J/(kg K)], IAPWS R10-06(2009).
"""
const ICE_CP = (
    130.0 => 1090.80, 170.0 => 1361.21, 200.0 => 1568.35, 250.0 => 1926.83, 273.0 => 2095.59
)

"""
Saturated liquid water: temperature [K], conductivity [W/(m K)] of IAPWS R15-11, isobaric heat
capacity [J/(kg K)] and density [kg/m^3] of IAPWS-95, computed with CoolProp 8.1.0.
"""
const WATER = (
    (T=280.0, k=0.57191, cp=4201.35, rho=999.86),
    (T=300.0, k=0.60944, cp=4180.91, rho=996.51),
    (T=315.0, k=0.63082, cp=4179.85, rho=991.46),
    (T=400.0, k=0.68285, cp=4255.51, rho=937.49),
    (T=430.0, k=0.67938, cp=4326.02, rho=910.51),
    (T=500.0, k=0.63944, cp=4663.46, rho=831.31),
    (T=525.0, k=0.61489, cp=4890.08, rho=796.13),
    (T=550.0, k=0.58516, cp=5233.08, rho=755.81),
)

"""
    ice_conductivity_fits(T) -> NTuple{2,Float64}

Conductivity of ice [W/(m K)] at `T` [K] from 2 older fits, of Hobbs (1974) and Rabin (2000), as
given by Carnahan et al. (2021, supplement, Eqs. 1b and 1c). They bracket the measured values.
"""
ice_conductivity_fits(T) = (0.4685 + 488.12 / T, 2135.0 / T^1.235)

"""
    heat_by_quadrature(cp, T1, T2; width=0.04) -> Float64

Integral of `cp` from `T1` to `T2` with 3 Gauss points in each interval of `width` [K].

The limits of all polynomial pieces must be multiples of `width`.
"""
function heat_by_quadrature(cp, T1::Real, T2::Real; width::Real=0.04)
    n = round(Int, (T2 - T1) / width)
    isapprox(n * width, T2 - T1; atol=1.0e-9) ||
        throw(ArgumentError("the range must be a whole number of intervals"))
    x = sqrt(0.6)
    return sum(1:n) do i
        middle = T1 + (i - 0.5) * width
        half = width / 2
        five = cp(middle - half * x) + cp(middle + half * x)
        return half * (5.0 * five + 8.0 * cp(middle)) / 9.0
    end
end

"""
    rock_heat(filling, phi, T1, T2; ice_heat=ICE_HEAT) -> Float64

Heat per volume [J/m^3] that rock with porosity `phi` takes up from `T1` to `T2` [K]: solid, ice or
water, and the heat of fusion.
"""
function rock_heat(filling, phi, T1, T2; ice_heat=ICE_HEAT)
    melted(T) = clamp((T - filling.T_melt) / filling.dT_ice, 0.0, 1.0)
    return (1.0 - phi) * ROCK_HEAT_CAPACITY * (T2 - T1) +
           phi * (Erebus.pore_heat(filling, T1, T2) + ice_heat * (melted(T2) - melted(T1)))
end

"""
    heating_cycle(; T_step, salt=0.0, Nx=5) -> NamedTuple

Heat a closed box of rock from 170 to 300 K and cool it back with the same heat.

# Arguments
- `T_step`: Largest rise of the temperature in 1 step [K]; it sets the number of equal steps.
- `salt`: Mass fraction of salt in the pore water [-].
- `Nx`: Number of basic nodes per side.

# Returns
- `T`: Temperature [K] of the box after each step, the mean of the markers.
- `spread`: Largest difference [K] between 2 markers in the run.
- `T_exact`: Temperature [K] after each step from the supplied heat alone.
- `supplied`: Heat of the first half of the run [J/m^3].
- `energy_error`: Largest difference between the heat in the rock and the supplied heat [J/m^3].
- `passes`: Passes of the thermal iteration in the run.
"""
function heating_cycle(; T_step::Real, salt::Real=0.0, Nx::Integer=5)
    dt_yr = 1.0e3
    cfg = box_config(; side=8.0e3, Nx, dt_yr, heating=false, pore_properties=:temperature)
    cfg = Erebus.override_config(
        cfg,
        Dict{String,Any}(
            "thermodynamics.brine_freezing_active" => salt > 0.0,
            "thermodynamics.w_salt_brine" => Float64(salt),
            "reaction.tkerrmax" => 1.0e-6,
        ),
    )
    filling = Erebus.pore_filling(cfg)
    T0, T_hot = 170.0, 300.0
    heat(T) = rock_heat(filling, BOX_POROSITY, T0, T)
    supplied = heat(T_hot)
    per_step = T_step * ((1.0 - BOX_POROSITY) * ROCK_HEAT_CAPACITY + BOX_POROSITY * 1.5e6)
    n = ceil(Int, supplied / per_step)
    box = start_box(cfg; temperature=(x, y) -> T0)
    core = box.state.markers.core
    rock = findall(<(3), core.tm)
    T, T_exact = Float64[], Float64[]
    spread = energy_error = given = 0.0
    for direction in (1.0, -1.0), _ in 1:n
        take_step!(box; source=direction * supplied / n / (dt_yr * YEAR_S))
        given += direction * supplied / n
        push!(T, sum(core.tkm[rock]) / length(rock))
        push!(T_exact, IceMeltingValidation._bisect(x -> heat(x) - given, T0 - 1.0, 310.0))
        spread = max(spread, maximum(core.tkm[rock]) - minimum(core.tkm[rock]))
        energy_error = max(energy_error, abs(heat(last(T)) - given))
    end
    return (; T, T_exact, spread, supplied, energy_error, steps=n)
end

end # module
