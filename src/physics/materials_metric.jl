
"""
Calculate Euclidean distance between two point coordinates.

$(SIGNATURES)

# Details

    - x1: x-coordinate of point 1 [m]
    - y1: y-coordinate of point 1 [m]
    - x2: x-coordinate of point 2 [m]
    - y2: y-coordinate of point 2 [m]

# Returns

    - Euclidean distance between point 1 and point 2 [m]
"""
function distance(x1, y1, x2, y2)
    return sqrt(abs2(x1-x2) + abs2(y1-y2))
end

"""
Compute convex combination of fluid and solid properties to get total property.

$(SIGNATURES)

# Details

    - fluid: fluid properties
    - solid: solid properties
    - ϕ: porosity (fraction of fluid)

# Returns

    - total: computed total property
"""
function total(solid, fluid, ϕ)
    if !(0.0 <= ϕ <= 1.0)
        throw(DomainError(ϕ, "Porosity must be in [0, 1]"))
    end
    return solid * (1.0 - ϕ) + fluid * ϕ
end

"""
Compute total thermal conductivity of two-phase material.

$(SIGNATURES)

# Details

    - ksolid: solid thermal conductivity [W/m/K]
    - kfluid: fluid thermal conductivity [W/m/K]
    - phi: porosity (fraction of fluid)

# Returns

    - ktotal: total thermal conductivity of mixed phase [W/m/K]
"""
function ktotal(ksolid, kfluid, phi)
    if !(0.0 <= phi <= 1.0)
        throw(DomainError(phi, "Porosity must be in [0, 1]"))
    end
    if ksolid < 0.0 || kfluid < 0.0
        throw(DomainError((ksolid, kfluid), "Thermal conductivities must be non-negative"))
    end
    return (
        sqrt(
            ksolid * kfluid / 2 +
            ((ksolid * (3.0 * phi - 2.0) + kfluid * (1.0 - 3.0 * phi))^2) * inv(16.0),
        ) - 0.25 * (ksolid * (3.0 * phi - 2.0) + kfluid * (1.0 - 3.0 * phi))
    )
end

"""
Compute porosity-dependent permeability (eqn 16.64 in Gerya (2019)).

$(SIGNATURES)

# Details

    - kphim0m: standard (reference) permeability (of marker type) [m^2]
    - phimm: actual (marker) porosity
    - phim0: reference porosity for Kozeny-Carman relation (default: phim0 constant)

# Returns

    - kphim: empirical porosity-dependent permeability [m^2]
"""
function kphi(kphim0m, phimm; phim0::Real=phim0)
    if !(0.0 <= phimm < 1.0)
        throw(DomainError(phimm, "Porosity must be in [0, 1)"))
    end
    if !(0.0 < phim0 < 1.0)
        throw(DomainError(phim0, "Reference porosity must be strictly between 0 and 1"))
    end
    if kphim0m < 0.0
        throw(DomainError(kphim0m, "Reference permeability must be non-negative"))
    end
    return kphim0m * (phimm * inv(phim0))^3.0 * ((1.0 - phimm) * inv(1.0 - phim0))^-2.0
end

"""
Compute inverse of porosity-dependent permeability (eqn 16.64 in Gerya (2019)) 
times current fluid viscosity.

$(SIGNATURES)

# Details

    - kϕᵣ: reference permeability [m^2]
    - ϕ: current porosity
    - ηᶠcur: current fluid viscosity [Pa s]
    - phim0: reference porosity for Kozeny-Carman relation (default: phim0 constant)

# Returns

    - etafluidcur_inv_kphi: inverse empirical porosity-dependent permeability 
                            times current fluid viscosity
"""
function ηᶠcur_inv_kᵠ(kϕᵣ, ϕ, ηᶠcur; phim0::Real=phim0)
    if !(0.0 < ϕ < 1.0)
        throw(DomainError(ϕ, "Porosity must be strictly between 0 and 1"))
    end
    if !(0.0 < phim0 < 1.0)
        throw(DomainError(phim0, "Reference porosity must be strictly between 0 and 1"))
    end
    if kϕᵣ <= 0.0 || ηᶠcur < 0.0
        throw(
            DomainError(
                (kϕᵣ, ηᶠcur), "Permeability must be positive and viscosity non-negative"
            ),
        )
    end
    return ηᶠcur * inv(kϕᵣ) * (phim0 * inv(ϕ))^3.0 * ((1.0 - ϕ) * inv(1.0 - phim0))^2.0
end

"""
Compute total rocky marker viscosity based on temperature and material type.

$(SIGNATURES)

# Details

    - tkmm: marker temperature [K]
    - tmm: marker type [1, 2]
    - etamin: viscosity floor [Pa s]
    - tmsolidphase: solid phase transition temperature [K]
    - tmfluidphase: fluid phase transition temperature [K]
    - etasolidm: subsolidus solid rock viscosities [Pa s]
    - etasolidmm: supersolidus solid rock viscosities [Pa s]
    - etafluidm: subsolidus fluid viscosities [Pa s]
    - etafluidmm: supersolidus fluid viscosities [Pa s]

# Returns
    
    - etatotal: rocky marker temperature-dependent total viscosity 
"""
function etatotal_rocks(
    tkmm,
    tmm;
    etamin::Real=1.0e12,
    tmsolidphase::Real=1400.0,
    tmfluidphase::Real=273.0,
    etasolidm=etasolidm,
    etasolidmm=etasolidmm,
    etafluidm=etafluidm,
    etafluidmm=etafluidmm,
    alpha_eta::Real=28.0,
    T_liquidus::Real=1800.0,
    melting_active::Bool=false,
)
    if tkmm <= 0.0
        throw(DomainError(tkmm, "Absolute temperature must be positive"))
    end
    @inbounds etasolidcur = if tkmm > tmsolidphase
        if etasolidmm[tmm] < etasolidm[tmm]
            etasolidmm[tmm]
        elseif melting_active
            etasolidm[tmm]
        else
            Fm_approx = clamp(
                (tkmm - tmsolidphase) / max(1.0, T_liquidus - tmsolidphase), 0.0, 1.0
            )
            max(Float64(etamin), etasolidm[tmm] * exp(-alpha_eta * Fm_approx))
        end
    else
        etasolidm[tmm]
    end
    @inbounds etafluidcur = ifelse(tkmm > tmfluidphase, etafluidmm[tmm], etafluidm[tmm])
    return max(etamin, etasolidcur, etafluidcur)
end

"Temperatures [K] of the tables of saturated liquid water"
const WATER_TABLE_T = SVector(
    273.16,
    280.0,
    290.0,
    300.0,
    320.0,
    340.0,
    360.0,
    380.0,
    400.0,
    420.0,
    440.0,
    460.0,
    480.0,
    500.0,
    520.0,
    540.0,
    550.0,
    560.0,
    580.0,
    600.0,
    620.0,
)

"Conductivity of saturated liquid water at `WATER_TABLE_T` [W/(m K)], IAPWS R15-11"
const WATER_TABLE_K = SVector(
    0.5556,
    0.5719,
    0.5922,
    0.6094,
    0.6369,
    0.6571,
    0.6711,
    0.6795,
    0.6829,
    0.6816,
    0.6766,
    0.6678,
    0.6553,
    0.6394,
    0.6202,
    0.5977,
    0.5852,
    0.5717,
    0.5420,
    0.5077,
    0.4674,
)

"Isobaric heat capacity of saturated liquid water from 273.16 to 550 K [J/(kg K)], IAPWS-95"
const WATER_TABLE_CP = SVector(
    4219.9,
    4201.4,
    4186.9,
    4180.9,
    4180.7,
    4188.5,
    4202.4,
    4224.1,
    4255.5,
    4299.0,
    4357.1,
    4433.4,
    4533.0,
    4663.5,
    4837.5,
    5077.0,
    5233.1,
)

"Heat [J/kg] that water takes up from 273.16 K to each temperature of `WATER_TABLE_CP`"
const WATER_TABLE_HEAT = SVector(
    ntuple(length(WATER_TABLE_CP)) do n
        return sum(1:(n - 1); init=0.0) do i
            dT = WATER_TABLE_T[i + 1] - WATER_TABLE_T[i]
            return dT * (WATER_TABLE_CP[i] + WATER_TABLE_CP[i + 1]) / 2
        end
    end,
)

# Interval of `WATER_TABLE_T` that holds T from 273.16 to 620 K: from 280 K on, all of its
# temperatures are multiples of 10 K
@inline function _water_table_interval(T::Float64)::Int
    k = unsafe_trunc(Int, (T - 270.0) / 10.0)
    k <= 3 && return k + 1
    k < 28 && return 4 + (k - 3) ÷ 2
    return k == 28 ? 17 : 18 + (k - 29) ÷ 2
end

# Linear between the table temperatures, and held at the first and the last value
@inline function _water_table_value(
    T::Float64, values::SVector{N,Float64}
)::Float64 where {N}
    @inbounds begin
        T <= WATER_TABLE_T[1] && return values[1]
        T >= WATER_TABLE_T[N] && return values[N]
        i = _water_table_interval(T)
        share = (T - WATER_TABLE_T[i]) / (WATER_TABLE_T[i + 1] - WATER_TABLE_T[i])
        return values[i] + share * (values[i + 1] - values[i])
    end
end

@inline function _check_pore_temperature(T::Real)::Float64
    isfinite(T) && T > 0.0 ||
        throw(DomainError(T, "Temperature T must be positive and finite"))
    return Float64(T)
end

"""
Conductivity of ice, `612 / T` (Carnahan et al., 2021) [W/(m K)].

$(SIGNATURES)

# Arguments
- `T`: temperature [K]

# Returns
- `Float64`: conductivity [W/(m K)]

# Throws
- `DomainError`: if `T` is not positive and finite
"""
@inline ice_conductivity(T::Real)::Float64 = 612.0 / _check_pore_temperature(T)

"""
Isobaric heat capacity of ice, `185 + 7.037 T`, within 2 % of IAPWS R10-06 from 130 to 273 K [J/(kg K)].

$(SIGNATURES)

# Arguments
- `T`: temperature [K]

# Returns
- `Float64`: heat capacity [J/(kg K)]

# Throws
- `DomainError`: if `T` is not positive and finite
"""
@inline ice_heat_capacity(T::Real)::Float64 = 185.0 + 7.037 * _check_pore_temperature(T)

"""
Conductivity of saturated liquid water [W/(m K)], held below 273.16 K and above 620 K.

$(SIGNATURES)

# Arguments
- `T`: temperature [K]

# Returns
- `Float64`: conductivity [W/(m K)]

# Throws
- `DomainError`: if `T` is not positive and finite
"""
@inline water_conductivity(T::Real)::Float64 =
    _water_table_value(_check_pore_temperature(T), WATER_TABLE_K)

"""
Isobaric heat capacity of saturated liquid water [J/(kg K)], held below 273.16 K and above 550 K.

$(SIGNATURES)

# Arguments
- `T`: temperature [K]

# Returns
- `Float64`: heat capacity [J/(kg K)]

# Throws
- `DomainError`: if `T` is not positive and finite
"""
@inline water_heat_capacity(T::Real)::Float64 =
    _water_table_value(_check_pore_temperature(T), WATER_TABLE_CP)

"""
Ice and water in the pores, with values that depend on temperature.

A call `filling(T)` returns the heat capacity per volume of pores [J/(m^3 K)] at `T` [K]. It does not
hold the heat of fusion.

# Fields
- `T_melt`: temperature at which the ice begins to melt [K]
- `dT_ice`: width of the melting range [K]
- `rho_ice`, `rho_water`: mass of ice and of water per volume of pores [kg/m^3]

# Throws
- `DomainError`: if a field is not positive and finite
"""
struct PoreFilling
    T_melt::Float64
    dT_ice::Float64
    rho_ice::Float64
    rho_water::Float64
    function PoreFilling(T_melt::Real, dT_ice::Real, rho_ice::Real, rho_water::Real)
        for value in (T_melt, dT_ice, rho_ice, rho_water)
            isfinite(value) && value > 0.0 ||
                throw(DomainError(value, "a field of PoreFilling must be positive"))
        end
        return new(T_melt, dT_ice, rho_ice, rho_water)
    end
end

# Melted share of the pore volume
@inline _melted_share(p::PoreFilling, T::Float64) =
    clamp((T - p.T_melt) / p.dT_ice, 0.0, 1.0)

@inline function (p::PoreFilling)(T::Real)::Float64
    T_f = _check_pore_temperature(T)
    f = _melted_share(p, T_f)
    ice = f < 1.0 ? (1.0 - f) * p.rho_ice * ice_heat_capacity(T_f) : 0.0
    return f > 0.0 ? ice + f * p.rho_water * water_heat_capacity(T_f) : ice
end

"""
Heat values of the pores: one number for all temperatures, or the values of ice and water.

$(SIGNATURES)

# Arguments
- `values`: [`PoreFilling`](@ref), or a number or vector of constants, of which the first counts
- `T`: temperature [K]

# Returns
- `pore_heat_capacity`: heat capacity per volume of pores [J/(m^3 K)]
- `pore_conductivity`: conductivity [W/(m K)]; ice and water mix by volume

# Throws
- `DomainError`: if `T` is not positive and finite, for a `PoreFilling`
"""
@inline pore_heat_capacity(p::PoreFilling, T::Real)::Float64 = p(T)
@inline pore_heat_capacity(values, T::Real) = @inbounds values[1]

@doc (@doc pore_heat_capacity) @inline function pore_conductivity(
    p::PoreFilling, T::Real
)::Float64
    T_f = _check_pore_temperature(T)
    f = _melted_share(p, T_f)
    return (1.0 - f) * ice_conductivity(T_f) + f * water_conductivity(T_f)
end
@inline pore_conductivity(values, T::Real) = @inbounds values[1]

# Heat [J/kg] that water takes up from T1 to T2 >= T1. In 1 interval of the table the heat capacity
# is linear; the sums of the table give the heat of whole intervals.
@inline function _water_heat(T1::Float64, T2::Float64)::Float64
    first_T, last_T = WATER_TABLE_T[1], WATER_TABLE_T[length(WATER_TABLE_CP)]
    linear(a, b) = (b - a) * (water_heat_capacity(a) + water_heat_capacity(b)) / 2
    (T2 <= first_T || T1 >= last_T) && return linear(T1, T2)
    T1 < first_T && return linear(T1, first_T) + _water_heat(first_T, T2)
    T2 > last_T && return _water_heat(T1, last_T) + linear(last_T, T2)
    i, j = _water_table_interval(T1), _water_table_interval(T2)
    i == j && return linear(T1, T2)
    @inbounds begin
        whole = WATER_TABLE_HEAT[j] - WATER_TABLE_HEAT[i + 1]
        return linear(T1, WATER_TABLE_T[i + 1]) + whole + linear(WATER_TABLE_T[j], T2)
    end
end

# Heat [J/m^3] of pores in the melting range, where Simpson's rule is exact between 2 temperatures of
# the table of water
function _melting_pore_heat(p::PoreFilling, T1::Float64, T2::Float64)::Float64
    heat, a = 0.0, T1
    while a < T2
        n = findfirst(>(a), WATER_TABLE_T)
        b = n === nothing ? T2 : min(T2, @inbounds(WATER_TABLE_T[n]))
        heat += (b - a) * (p(a) + 4.0 * p((a + b) / 2) + p(b)) / 6.0
        a = b
    end
    return heat
end

"""
Heat that the pores take up from `T1` to `T2`, the exact integral of their heat capacity.

$(SIGNATURES)

Between 2 temperatures of the table the heat capacity is a polynomial of degree 2 or less. The result
holds no heat of fusion.

# Arguments
- `p`: ice and water of the pores
- `T1`, `T2`: start and end temperature [K]

# Returns
- `Float64`: heat per volume of pores [J/m^3], negative for cooling

# Throws
- `DomainError`: if a temperature is not positive and finite
"""
function pore_heat(p::PoreFilling, T1::Real, T2::Real)::Float64
    a, b = _check_pore_temperature(T1), _check_pore_temperature(T2)
    a > b && return -pore_heat(p, b, a)
    T_melt, T_end = p.T_melt, p.T_melt + p.dT_ice
    heat = 0.0
    if a < T_melt
        stop = min(b, T_melt)
        heat += p.rho_ice * (stop - a) * ice_heat_capacity((a + stop) / 2)
    end
    if b > T_end
        heat += p.rho_water * _water_heat(max(a, T_end), b)
    end
    if a < T_end && b > T_melt
        heat += _melting_pore_heat(p, max(a, T_melt), min(b, T_end))
    end
    return heat
end

"""
Mean heat capacity of the pores between 2 temperatures, `pore_heat / (T2 - T1)` [J/(m^3 K)].

$(SIGNATURES)

# Arguments
- `p`: ice and water of the pores
- `T1`, `T2`: temperatures [K]; at equal temperatures the result is the heat capacity there

# Throws
- `DomainError`: if a temperature is not positive and finite
"""
@inline function mean_pore_heat_capacity(p::PoreFilling, T1::Real, T2::Real)::Float64
    return iszero(T2 - T1) ? p(T1) : pore_heat(p, T1, T2) / (T2 - T1)
end

"""
Heat of the pores from `T0` to `T` beyond the one with the heat capacity at `T0` [J/m^3].

$(SIGNATURES)

# Arguments
- `p`: ice and water of the pores, or `nothing` for a constant heat capacity, which gives 0
- `T0`, `T`: temperatures [K]
"""
@inline excess_pore_heat(p::PoreFilling, T0::Real, T::Real)::Float64 =
    pore_heat(p, T0, T) - p(T0) * (T - T0)
@inline excess_pore_heat(::Nothing, T0::Real, T::Real)::Float64 = 0.0

"""
Enthalpy of rock with pores, counted as a temperature [K].

$(SIGNATURES)

`H = T + a (h(T0, T) - c(T0) (T - T0)) + latent f(T)`, with the heat `h` of [`pore_heat`](@ref), the
heat capacity `c` of the pores and the melted fraction `f`. A heat per volume of rock divided by its
heat capacity `C` at `T0` changes `H` by just this number.

# Arguments
- `p`: ice and water of the pores
- `T`: temperature [K]

# Keyword Arguments
- `a`: porosity over the heat capacity `C` of the rock with its pores at `T0` [m^3 K/J]
- `T0`: temperature of the heat capacity `C` [K]
- `latent`: heat of fusion of all pore ice over `C` [K]

# Throws
- `DomainError`: if a temperature is not positive and finite
"""
@inline function pore_enthalpy(
    p::PoreFilling, T::Real; a::Real, T0::Real, latent::Real=0.0
)::Float64
    return T + a * excess_pore_heat(p, T0, T) + latent * _melted_share(p, Float64(T))
end

"""
Temperature [K] of rock with pores at the enthalpy `H`, the inverse of [`pore_enthalpy`](@ref).

$(SIGNATURES)

The melting range splits the temperatures into 3 parts. In the part that holds `H`, a Newton iteration
finds the root, and a bisection replaces a step that leaves the bracket.

# Arguments
- `p`: ice and water of the pores
- `H`: enthalpy [K]

# Keyword Arguments
- `a`, `T0`, `latent`: as in [`pore_enthalpy`](@ref)

# Throws
- `DomainError`: if `H` is not finite or belongs to no temperature above 1e-3 K, if `a` or `latent`
  is negative, or if the rock without its pores has no heat capacity
"""
function pore_enthalpy_temperature(
    p::PoreFilling, H::Real; a::Real, T0::Real, latent::Real=0.0
)::Float64
    isfinite(H) || throw(DomainError(H, "Enthalpy H must be finite"))
    (isfinite(latent) && latent >= 0.0) ||
        throw(DomainError(latent, "latent must be non-negative and finite"))
    solid = 1.0 - a * p(T0)
    (a >= 0.0 && solid > 0.0) ||
        throw(DomainError(a, "the rock needs a heat capacity without its pores"))
    enthalpy(T) = pore_enthalpy(p, T; a, T0, latent)
    T_melt, T_end = p.T_melt, p.T_melt + p.dT_ice
    H_melt, H_end = enthalpy(T_melt), enthalpy(T_end)
    lo, hi = if H <= H_melt
        1.0e-3, T_melt
    elseif H < H_end
        T_melt, T_end
    else
        T_end, T_end + (H - H_end) / solid
    end
    H <= H_melt &&
        enthalpy(lo) > H &&
        throw(DomainError(H, "Enthalpy H belongs to no positive temperature"))
    slope_melting = H_melt < H < H_end ? latent / p.dT_ice : 0.0
    T = clamp(Float64(H), lo, hi)
    for _ in 1:200
        error_H = enthalpy(T) - H
        error_H > 0.0 ? (hi = T) : (lo = T)
        T_new = T - error_H / (solid + a * p(T) + slope_melting)
        lo <= T_new <= hi || (T_new = (lo + hi) / 2)
        abs(T_new - T) <= 1.0e-12 && return T_new
        T = T_new
    end
    return error("no temperature found for the enthalpy $H K of rock with pores")
end

"""
Ice and water of the pores of a run whose values depend on temperature, or `nothing`.

$(SIGNATURES)

# Arguments
- `cfg`: simulation configuration

# Returns
- `PoreFilling` with `thermodynamics.pore_properties = :temperature`, else `nothing`

# Throws
- `DomainError`: if the brine settings of `cfg` are outside their range
"""
function pore_filling(cfg::SimulationConfig)::Union{Nothing,PoreFilling}
    th = cfg.thermodynamics
    th.pore_properties === :temperature || return nothing
    return PoreFilling(
        effective_fluid_melting_temperature(th),
        th.dT_ice,
        th.rho_ice,
        cfg.materials.rhofluidm[2],
    )
end

"""
Compute volumetric isobaric heat capacity of H₂O (fluid phase)
based on temperature.

$(SIGNATURES)

# Details
    
        - T: temperature [K]
        - mode: marker property computation mode
            - 1: dynamic, based on (Touloukian, 1970; Hobbs, 1974;
                 Travis and Schubert, 2005)
            - 9: value of rhocpfluidm
        - rhocpfluidm: constant fluid volumetric heat capacity array [J/(m³ K)], or a
          [`PoreFilling`](@ref) for ice and water with values that depend on temperature
        - tmfluidphase: fluid phase transition temperature [K]
        - Lᶠ: latent heat of fluid phase transition [J/kg]
        - rho_ice: frozen pore-ice density below `tmfluidphase` [kg/m³]

# Returns
    
        - ρᶠCₚᶠ: volumetric isobaric heat capacity of fluid
"""
function compute_rhocpfluidm(
    T,
    mode;
    rhocpfluidm=rhocpfluidm,
    tmfluidphase::Real=tmfluidphase,
    Lᶠ::Real=Lᶠ,
    rho_ice::Real=ρH₂Oᶠ,
)
    if mode == 1
        if T <= 0.0
            throw(DomainError(T, "Absolute temperature must be positive"))
        end
        (isfinite(rho_ice) && rho_ice > 0.0) ||
            throw(DomainError(rho_ice, "rho_ice must be positive and finite"))
        rho_ice_f = Float64(rho_ice)
        if T < tmfluidphase - 5.0
            ρᶠCₚᶠ = rho_ice_f * 7.67T
        elseif T < tmfluidphase
            ρᶠCₚᶠ = rho_ice_f * (7.67T + 0.1Lᶠ)
        elseif T < tmfluidphase + 5.0
            ρᶠCₚᶠ = ρH₂Oᶠ * (4200.0 + 0.1Lᶠ)
        elseif T < 410.0
            ρᶠCₚᶠ = ρH₂Oᶠ * 4200.0
        else
            ρᶠCₚᶠ = ρH₂Oᶠ * (-4.67e4 + 333T - 0.731T^2 + 5.4e-4T^3)
        end
    elseif mode == 9
        ρᶠCₚᶠ = pore_heat_capacity(rhocpfluidm, T)
    else
        throw(ArgumentError("unknown mode $mode"))
    end
    return ρᶠCₚᶠ
end # function compute_rhocpfluidm

"""
Compute the melted liquid fraction of pore water across `[tmfluidphase, tmfluidphase + dT_ice]`.

$(SIGNATURES)

# Arguments
- `T`: Local temperature [K].

# Keyword Arguments
- `tmfluidphase`: Pore-ice melting onset temperature [K] (default: `273.0`).
- `dT_ice`: Pore-ice melting interval width [K] (default: `2.0`).

# Returns
- `f_liq`: Melted liquid fraction in `[0, 1]` [-].

# Throws
- `DomainError`: If `T`, `tmfluidphase`, or `dT_ice` is non-positive or non-finite.
"""
@inline function compute_ice_liquid_fraction(
    T::Real; tmfluidphase::Real=tmfluidphase, dT_ice::Real=2.0
)::Float64
    (isfinite(T) && T > 0.0) ||
        throw(DomainError(T, "Temperature T must be positive and finite"))
    (isfinite(tmfluidphase) && tmfluidphase > 0.0) || throw(
        DomainError(tmfluidphase, "Melting onset tmfluidphase must be positive and finite"),
    )
    (isfinite(dT_ice) && dT_ice > 0.0) ||
        throw(DomainError(dT_ice, "Melting interval dT_ice must be positive and finite"))
    return clamp((Float64(T) - Float64(tmfluidphase)) / Float64(dT_ice), 0.0, 1.0)
end

"""
Convert the enthalpy of rock with melting pore ice to its temperature.

$(SIGNATURES)

The enthalpy counts as a temperature, `h = T + T_latent f(T)`, where `f` is the melted fraction
([`compute_ice_liquid_fraction`](@ref)). Below the melting range `T = h`, above it
`T = h - T_latent`, and inside it `T` rises linearly with `h`.

# Arguments
- `h`: Enthalpy per volume, divided by the heat capacity of the rock [K].
- `T_latent`: Heat of fusion of all pore ice per volume of rock, divided by the heat capacity [K].

# Keyword Arguments
- `tmfluidphase`: Pore-ice melting onset temperature [K].
- `dT_ice`: Pore-ice melting interval width [K].

# Returns
- `Float64`: Temperature [K].

# Throws
- `DomainError`: If `h`, `tmfluidphase` or `dT_ice` is not positive and finite, or if `T_latent`
  is negative or not finite.
"""
@inline function compute_ice_enthalpy_temperature(
    h::Real, T_latent::Real; tmfluidphase::Real, dT_ice::Real
)::Float64
    (isfinite(h) && h > 0.0) ||
        throw(DomainError(h, "Enthalpy h must be positive and finite"))
    (isfinite(T_latent) && T_latent >= 0.0) ||
        throw(DomainError(T_latent, "T_latent must be non-negative and finite"))
    (isfinite(tmfluidphase) && tmfluidphase > 0.0) || throw(
        DomainError(tmfluidphase, "Melting onset tmfluidphase must be positive and finite"),
    )
    (isfinite(dT_ice) && dT_ice > 0.0) ||
        throw(DomainError(dT_ice, "Melting interval dT_ice must be positive and finite"))
    h <= tmfluidphase && return h
    h >= tmfluidphase + dT_ice + T_latent && return h - T_latent
    return tmfluidphase + (h - tmfluidphase) * dT_ice / (dT_ice + T_latent)
end

"""
Enthalpy of rock with pore ice, counted as a temperature [K], and its inverse.

$(SIGNATURES)

With a constant heat capacity the enthalpy is `T + latent f(T)`, with the melted fraction `f`
([`compute_ice_enthalpy_temperature`](@ref)). With a [`PoreFilling`](@ref) it also holds the change
of the heat capacity ([`pore_enthalpy`](@ref)).

# Arguments
- `ice`: result of [`pore_heat_storage`](@ref) or [`pore_ice_melting`](@ref)
- `T`: temperature [K], or `H`: enthalpy [K]

# Keyword Arguments
- `a`: porosity over the heat capacity `C` of the rock at `T0` [m^3 K/J]
- `T0`: temperature of the heat capacity `C` [K]
- `latent`: heat of fusion of all pore ice over `C` [K]

# Throws
- `DomainError`: if a temperature is not positive and finite, or if no temperature has the enthalpy
"""
@inline function stored_enthalpy(ice::NamedTuple, T; a, T0, latent)::Float64
    filling = get(ice, :filling, nothing)
    filling === nothing || return pore_enthalpy(filling, T; a, T0, latent)
    return T + latent * compute_ice_liquid_fraction(T; ice.range...)
end

@doc (@doc stored_enthalpy) @inline function stored_enthalpy_temperature(
    ice::NamedTuple, H; a, T0, latent
)::Float64
    filling = get(ice, :filling, nothing)
    filling === nothing || return pore_enthalpy_temperature(filling, H; a, T0, latent)
    return compute_ice_enthalpy_temperature(H, latent; ice.range...)
end

"""
Melting range and heat of fusion of the pore ice of a run, or `nothing` where no ice melts.

$(SIGNATURES)

# Arguments
- `markers`: Marker arrays; a body of dry rock (`porosity.model = :henke2012`) holds no pore ice.
- `cfg`: Simulation configuration.

# Returns
- `nothing` without pore water or with `thermodynamics.ice_latent_heat = false`, else a named
  tuple: `range` with the keywords `tmfluidphase` and `dT_ice` [K] of the melting range, and
  `heat`, the heat of fusion per volume of pore ice [J/m^3].

# Raises
- `DomainError`: If the brine settings of `cfg` are outside their range.
"""
function pore_ice_melting(markers, cfg::SimulationConfig)
    th = cfg.thermodynamics
    (th.ice_latent_heat && has_pore_water(markers)) || return nothing
    range = (; tmfluidphase=effective_fluid_melting_temperature(th), dT_ice=th.dT_ice)
    return (; range, heat=th.rho_ice * th.Lᶠ)
end

"""
Heat of the pores that the heat capacity of a step does not hold, or `nothing` where there is none.

$(SIGNATURES)

# Arguments
- `markers`: Marker arrays; a body of dry rock (`porosity.model = :henke2012`) holds no water.
- `cfg`: Simulation configuration.

# Returns
- `nothing` for pores without ice that melts and with a constant heat capacity, else a named tuple:
  `range` and `heat` as in [`pore_ice_melting`](@ref), with `heat = 0` where no ice melts, and
  `filling`, the result of [`pore_filling`](@ref).

# Raises
- `DomainError`: If the brine settings of `cfg` are outside their range.
"""
function pore_heat_storage(markers, cfg::SimulationConfig)
    ice, filling = pore_ice_melting(markers, cfg), pore_filling(cfg)
    ice === nothing && filling === nothing && return nothing
    ice === nothing || return (; ice.range, ice.heat, filling)
    range = (; tmfluidphase=filling.T_melt, dT_ice=filling.dT_ice)
    return (; range, heat=0.0, filling)
end

"""
Compute thermal conductivity of silicate (solid phase) based on temperature.

$(SIGNATURES)

# Details
    
        - T: temperature [K]
        - mode:
            - 1: dynamic, based on (Gerya, 2019)
            - 9: constant parameter ksolidm
        - ksolidm: constant solid thermal conductivity array [W/(m K)]

# Returns
    
        - kᶠ: thermal conductivity of solid
"""
function compute_ksolidm(T, mode; ksolidm=ksolidm)
    if mode == 1
        if T <= 0.0
            throw(DomainError(T, "Absolute temperature must be positive"))
        end
        kˢ = 0.73 + 1293.0 / (T + 77.0)
    elseif mode == 9
        @inbounds kˢ = ksolidm[1]
    else
        throw(ArgumentError("unknown mode $mode"))
    end
    return kˢ
end # function compute_ksolidm

"""
Compute thermal conductivity of H₂O (fluid phase) based on temperature.

$(SIGNATURES)

# Details
    
        - T: temperature [K]
        - mode:
            - 1: dynamic, based on (Touloukian, 1970; Hobbs, 1974;
                 Grimm & Mcsween, 1989; Bland & Travis, 2017)
            - 9: value of kfluidm
        - kfluidm: constant fluid thermal conductivity array [W/(m K)], or a
          [`PoreFilling`](@ref) for ice and water with values that depend on temperature
        - tmfluidphase: fluid phase transition temperature [K]

# Returns
    
        - kᶠ: thermal conductivity of fluid
"""
function compute_kfluidm(T, mode; kfluidm=kfluidm, tmfluidphase::Real=tmfluidphase)
    if mode == 1
        if T <= 0.0
            throw(DomainError(T, "Absolute temperature must be positive"))
        end
        if T < tmfluidphase
            kᶠ = 0.465 + 488.0 / T
        elseif T < 410.0
            kᶠ = -0.581 + 6.34e-3T - 7.93e-6T^2
        else
            kᶠ = -0.142 + 4.12e-3T - 5.01e-6T^2
        end
    elseif mode == 9
        kᶠ = pore_conductivity(kfluidm, T)
    else
        throw(ArgumentError("unknown mode $mode"))
    end
    return kᶠ
end # function compute_kfluidm

"""
    compute_spherical_metric_heat_source!(Q_metric, tk, KX, KY, coords;
                                          xcenter, ycenter, rplanet, reg_cells=0.5)

Compute geometric metric volumetric heat source Q_metric [W/m³] on P-nodes
to account for 3D spherical divergence on a 2D Cartesian grid:

    Q_metric = (1 / r_eff²) * [ (x - xc) * q_x + (y - yc) * q_y ]

inside r <= rplanet, and 0 in sticky air. Here `q_x` and `q_y` are the means of the conductive
fluxes `k ∂T/∂x` and `k ∂T/∂y` on the 2 neighbouring faces.

# Arguments
- `Q_metric`: Output matrix [W/m³] of size (Ny1, Nx1)
- `tk`: Temperature field [K] of size (Ny1, Nx1)
- `KX`: Thermal conductivity at Vx nodes [W/(m K)]
- `KY`: Thermal conductivity at Vy nodes [W/(m K)]
- `coords`: Grid coordinate descriptors
- `xcenter`: Horizontal center coordinate [m]
- `ycenter`: Vertical center coordinate [m]
- `rplanet`: Planetesimal radius [m]
- `reg_cells`: Radial regularization parameter in grid cell units
"""
function compute_spherical_metric_heat_source!(
    Q_metric::AbstractMatrix{Float64},
    tk::AbstractMatrix{Float64},
    KX::AbstractMatrix{Float64},
    KY::AbstractMatrix{Float64},
    coords::GridCoordinates;
    xcenter::Real,
    ycenter::Real,
    rplanet::Real,
    reg_cells::Real=0.5,
)
    Ny1, Nx1 = coords.Ny1, coords.Nx1
    dx = coords.dx
    dy = coords.dy
    inv_dx = inv(dx)
    inv_dy = inv(dy)
    eps_r = reg_cells * min(dx, dy)
    eps_r2 = eps_r^2
    rplanet2 = rplanet^2

    fill!(Q_metric, 0.0)

    @inbounds for j in 2:(Nx1 - 1)
        xj = coords.xp[j]
        dx_c = xj - xcenter
        for i in 2:(Ny1 - 1)
            yi = coords.yp[i]
            dy_c = yi - ycenter
            r2 = dx_c^2 + dy_c^2
            if r2 <= rplanet2
                # Face fluxes keep the term finite across a conductivity jump.
                q_x =
                    0.5 *
                    (
                        KX[i, j] * (tk[i, j + 1] - tk[i, j]) +
                        KX[i, j - 1] * (tk[i, j] - tk[i, j - 1])
                    ) *
                    inv_dx
                q_y =
                    0.5 *
                    (
                        KY[i, j] * (tk[i + 1, j] - tk[i, j]) +
                        KY[i - 1, j] * (tk[i, j] - tk[i - 1, j])
                    ) *
                    inv_dy
                Q_metric[i, j] = (dx_c * q_x + dy_c * q_y) / (r2 + eps_r2)
            end
        end
    end
    return Q_metric
end

"""
    lerp(a, b, t)

Linear interpolation between `a` and `b` with blend factor `t`.
"""
@inline lerp(a, b, t) = a * (1.0 - t) + b * t

"""
    smoothstep(x0, x1, x)

Cubic smoothstep Hermite interpolation between 0 and 1 for `x` clamped to `[x0, x1]`.
"""
@inline function smoothstep(x0::Real, x1::Real, x::Real)
    x0 == x1 && return x >= x1 ? 1.0 : 0.0
    xi = clamp((x - x0) / (x1 - x0), 0.0, 1.0)
    return xi * xi * (3.0 - 2.0 * xi)
end

"""
    require_positive_finite(v, name)

Validate that `v` is positive and finite, otherwise throw `DomainError`.
"""
@inline function require_positive_finite(v::Real, name::AbstractString)
    (isfinite(v) && v > 0.0) ||
        throw(DomainError(v, string(name, " must be > 0 and finite")))
    return v
end

"""
    require_nonneg_finite(v, name)

Validate that `v` is non-negative and finite, otherwise throw `DomainError`.
"""
@inline function require_nonneg_finite(v::Real, name::AbstractString)
    (isfinite(v) && v >= 0.0) ||
        throw(DomainError(v, string(name, " must be non-negative and finite")))
    return v
end

"""
    require_unit_interval(v, name)

Validate that `v` is in unit interval [0, 1] and finite, otherwise throw `DomainError`.
"""
@inline function require_unit_interval(v::Real, name::AbstractString)
    (isfinite(v) && 0.0 <= v <= 1.0) ||
        throw(DomainError(v, string(name, " must be in [0, 1] and finite")))
    return v
end

"""
    flow_metric_face_weights(XW, XE, XP, YN, YS, YP, dx, dy) -> (mW, mE, mN, mS, wP)
    flow_metric_face_weights(i, j, coords; xcenter, ycenter) -> (mW, mE, mN, mS, wP)

Face multipliers of the flux-form spherical divergence on one P cell:

    div_sph(u) = div2D(w u) / w_P,  w = r = hypot(x - xc, y - yc),

so that `(mE uE - mW uW) / dx + (mS uS - mN uN) / dy` adds the out-of-plane term `u_r / r` of a sphere to the
2-D divergence. The face weights are `wF = r` at the face midpoints, and

    w_P = ((wE XE - wW XW) / dx + (wS YS - wN YN) / dy) / 3,

which is the discrete form of `div2D(r x) = 3 r`. With this `w_P` a uniform dilation `u = (X, Y)` gives
`div_sph = 3` to round-off, and a face shared by 2 cells carries one weight, so `w_P div_sph` telescopes.
The constant factor of the volume element (`2r`) cancels in `mF = wF / w_P`. On a regular grid
`w_P >= (dx + dy) / 6`, with equality when the centre is on the P node.

Away from the centre the operator is second order. Within a few cells of the centre its truncation error does
not fall with the grid spacing, and a flow through the centre (`u(0) != 0`) gives a term `u_r / r` that grows
as the cell size falls.

# Arguments
- `XW`, `XE`: x of the west and east faces relative to the centre [m]
- `XP`, `YP`: position of the P node relative to the centre [m]
- `YN`, `YS`: y of the north (`i - 1`) and south (`i`) faces relative to the centre [m]
- `dx`, `dy`: grid spacing [m]
- `i`, `j`, `coords`: P cell index and grid; the faces are `xvx[j-1]`, `xvx[j]`, `yvy[i-1]`, `yvy[i]`
- `xcenter`, `ycenter`: centre of the body [m]

# Returns
- `(mW, mE, mN, mS, wP)`: the 4 face multipliers (dimensionless) and `w_P` [m]

# Throws
- `DomainError`: if an input is not finite, `dx <= 0`, `dy <= 0`, `XE <= XW` or `YS <= YN`.
"""
@inline function flow_metric_face_weights(XW, XE, XP, YN, YS, YP, dx, dy)
    all(isfinite, (XW, XE, XP, YN, YS, YP, dx, dy)) || throw(
        DomainError((XW, XE, XP, YN, YS, YP, dx, dy), "face coordinates must be finite")
    )
    (dx > 0 && dy > 0) || throw(DomainError((dx, dy), "dx and dy must be positive"))
    (XE > XW && YS > YN) ||
        throw(DomainError((XW, XE, YN, YS), "faces must satisfy XE > XW and YS > YN"))
    wW = hypot(XW, YP)
    wE = hypot(XE, YP)
    wN = hypot(XP, YN)
    wS = hypot(XP, YS)
    wP = ((wE * XE - wW * XW) / dx + (wS * YS - wN * YN) / dy) / 3
    return (wW / wP, wE / wP, wN / wP, wS / wP, wP)
end

@inline function flow_metric_face_weights(
    i::Integer, j::Integer, coords::GridCoordinates; xcenter::Real, ycenter::Real
)
    xc = Float64(xcenter)
    yc = Float64(ycenter)
    return flow_metric_face_weights(
        coords.xvx[j - 1] - xc,
        coords.xvx[j] - xc,
        coords.xp[j] - xc,
        coords.yvy[i - 1] - yc,
        coords.yvy[i] - yc,
        coords.yp[i] - yc,
        coords.dx,
        coords.dy,
    )
end

# Rock made of silicate, metal and pores: shares, volumes and mixing rules.
# The metal share `x` (`Xfe_bulk`) is the volume of metal over the volume of metal and silicate
# before hydration. Water changes the volume of the silicate and not this share.

# Largest metal share in the amounts per mole of silicate, so that no amount becomes infinite
const METAL_SHARE_MAX = 1.0 - 1.0e-12

"""
Volume of the metal that comes with 1 mole of silicate.

$(SIGNATURES)

# Arguments
- `x`: volume of metal over the volume of metal and dry silicate [-]

# Returns
- `Float64`: volume [m^3/mol], 0 without metal

# Throws
- `DomainError`: if `x` is not in [0, 1]
"""
@inline function metal_molar_volume(x::Real)::Float64
    0.0 <= x <= 1.0 || throw(DomainError(x, "The metal share must be in [0, 1]"))
    x_held = min(Float64(x), METAL_SHARE_MAX)
    return VDˢ * x_held / (1.0 - x_held)
end

"""
Share of the metal in the present solid, which holds hydrated silicate.

$(SIGNATURES)

# Arguments
- `x`: volume of metal over the volume of metal and dry silicate [-]
- `X`: molar fraction of hydrated silicate [-]

# Returns
- `Float64`: volume of metal over the volume of the solid [-]; `x` for dry silicate

# Throws
- `DomainError`: if `x` or `X` is not in [0, 1]
"""
@inline function present_metal_share(x::Real, X::Real)::Float64
    0.0 <= x <= 1.0 || throw(DomainError(x, "The metal share must be in [0, 1]"))
    0.0 <= X <= 1.0 || throw(DomainError(X, "The hydrated fraction must be in [0, 1]"))
    growth = 1.0 + X * (VWˢ / VDˢ - 1.0)
    return x / (x + (1.0 - x) * growth)
end

"""
Volume of the solid of an amount of rock.

$(SIGNATURES)

# Arguments
- `n_rock`: amount of silicate [mol], or per metre of depth [mol/m]
- `X`: molar fraction of hydrated silicate [-]
- `v_metal`: volume of the metal [m^3], or per metre of depth [m^2]

# Returns
- `Float64`: volume of silicate and metal [m^3], or per metre of depth [m^2]
"""
@inline function solid_rock_volume(n_rock::Float64, X::Float64, v_metal::Float64)::Float64
    return n_rock * (VDˢ * (1.0 - X) + VWˢ * X) + v_metal
end

"""
Compute volume-weighted blended density of silicate and metal.

$(SIGNATURES)

# Arguments
- `rho_silicate`: Silicate matrix density [kg/m^3]
- `rho_metal`: Metal density [kg/m^3]
- `phi_m`: Metal volume fraction [-]

# Returns
- Effective composite density [kg/m^3].
"""
function metal_blended_density(rho_silicate::Real, rho_metal::Real, phi_m::Real)
    if rho_silicate <= 0.0 || !isfinite(rho_silicate)
        throw(DomainError(rho_silicate, "Silicate density must be positive and finite"))
    end
    if rho_metal <= 0.0 || !isfinite(rho_metal)
        throw(DomainError(rho_metal, "Metal density must be positive and finite"))
    end
    if !(0.0 <= phi_m <= 1.0) || !isfinite(phi_m)
        throw(DomainError(phi_m, "Metal volume fraction must be in [0, 1] and finite"))
    end

    return (1.0 - phi_m) * rho_silicate + phi_m * rho_metal
end

"""
Compute the thermal conductivity of a mixture of silicate and metal.

$(SIGNATURES)

The default is the rule of Bruggeman for a random mixture, `ktotal`, as used for chondrites by
Henke et al. (2016). Pure silicate and pure metal give back their value to the last bit.

# Arguments
- `k_silicate`: Silicate thermal conductivity [W/(m K)]
- `k_metal`: Metal thermal conductivity [W/(m K)]
- `phi_m`: Metal volume fraction [-]

# Keyword Arguments
- `mode`: `:bruggeman` (default), `:arithmetic` (parallel plates, above the largest value of a
  random mixture) or `:geometric`

# Returns
- Effective thermal conductivity [W/(m K)].
"""
function metal_blended_conductivity(
    k_silicate::Real, k_metal::Real, phi_m::Real; mode::Symbol=:bruggeman
)
    if k_silicate <= 0.0 || !isfinite(k_silicate)
        throw(DomainError(k_silicate, "Silicate conductivity must be positive and finite"))
    end
    if k_metal <= 0.0 || !isfinite(k_metal)
        throw(DomainError(k_metal, "Metal conductivity must be positive and finite"))
    end
    if !(0.0 <= phi_m <= 1.0) || !isfinite(phi_m)
        throw(DomainError(phi_m, "Metal volume fraction must be in [0, 1] and finite"))
    end

    if mode === :bruggeman
        iszero(phi_m) && return k_silicate
        isone(phi_m) && return k_metal
        return ktotal(k_silicate, k_metal, phi_m)
    elseif mode === :arithmetic
        return (1.0 - phi_m) * k_silicate + phi_m * k_metal
    elseif mode === :geometric
        return (k_silicate^(1.0 - phi_m)) * (k_metal^phi_m)
    else
        throw(
            ArgumentError("mode must be :bruggeman, :arithmetic or :geometric, got $mode")
        )
    end
end

"""
Compute volume-weighted volumetric heat capacity including metal phase.

$(SIGNATURES)

# Arguments
- `rhocp_silicate`: Silicate volumetric heat capacity [J/(m^3 K)]
- `rhocp_metal`: Metal volumetric heat capacity [J/(m^3 K)]
- `phi_m`: Metal volume fraction [-]

# Returns
- Effective volumetric heat capacity [J/(m^3 K)].
"""
function metal_blended_heat_capacity(rhocp_silicate::Real, rhocp_metal::Real, phi_m::Real)
    if rhocp_silicate <= 0.0 || !isfinite(rhocp_silicate)
        throw(
            DomainError(
                rhocp_silicate, "Silicate heat capacity must be positive and finite"
            ),
        )
    end
    if rhocp_metal <= 0.0 || !isfinite(rhocp_metal)
        throw(DomainError(rhocp_metal, "Metal heat capacity must be positive and finite"))
    end
    if !(0.0 <= phi_m <= 1.0) || !isfinite(phi_m)
        throw(DomainError(phi_m, "Metal volume fraction must be in [0, 1] and finite"))
    end

    return (1.0 - phi_m) * rhocp_silicate + phi_m * rhocp_metal
end
