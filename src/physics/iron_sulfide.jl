# Metal phase of the start rock: free iron and FeS, its phase diagram and its share of the rock

# Densities of the solids [kg/m^3], from the molar volumes 7.092 cm^3/mol (iron) and
# 18.20 cm^3/mol (troilite) of Robie and Hemingway (1995)
const RHO_IRON_SOLID = 7874.0
const RHO_FES_SOLID = 4830.0

# Liquidus of iron with FeS at 1 bar [K] as a polynomial in the mole share of FeS
# (Buono and Walker, 2011, Eq. 1), melting point of FeS and eutectic temperature [K]
const FE_FES_LIQUIDUS = (1808.9, -1412.0, 4610.8, -6349.1, 2370.4)
const T_MELT_FES = 1463.0
const T_EUTECTIC_FE_FES = 1263.0
# Coefficients of the slope of that polynomial [K]
const FE_FES_LIQUIDUS_SLOPE = ntuple(i -> i * FE_FES_LIQUIDUS[i + 1], 4)

# Free iron and FeS of rock without inputs [wt% of the dry rock]
const DEFAULT_ROCK_METAL = (iron=12.0, sulfide=8.0)
# FeO over the mass of the silicate of rock whose metal is a share by volume [-]
const W_FEO_SILICATE_OF_SHARE = 0.15
# Fixed concentration limits of hydrogen, carbon and nitrogen in metal [ppm by mass].
const METAL_LIMITS_PPM = (H=1.0e4, C=7.0e4, N=4.0e4)

"""
FeO of rock with `iron` wt% free iron when none is given [wt% of the dry rock].
"""
@inline _default_FeO(iron::Float64)::Float64 = max(0.0, 13.0 - iron / 2.0)

# Share of sulfur in the mass of FeS [-]
const W_S_FES = M_S / M_FeS

"""
Mass share of sulfur in iron with the mole share `x` of FeS [-].
"""
@inline _sulfur_mass_share(x::Float64)::Float64 = x * M_S / (M_Fe + x * M_S)

"""
Mole share of FeS on the iron side of the liquidus at `T` [K].

$(SIGNATURES)

Newton steps from pure iron or from a share of 0.9, beyond the eutectic. The liquidus has 1
inflection, at a share of 0.317 and 1646.3 K. From the end on the side of the root the steps do
not pass the root.

# Arguments
- `T`: temperature [K], from the eutectic temperature to the melting point of iron

# Returns
- `Float64`: moles of FeS over the moles of FeS and free iron [-]
"""
function _liquidus_fes_share(T::Float64)::Float64
    x = T > 1646.3 ? 0.0 : 0.9
    for _ in 1:60
        dx = (evalpoly(x, FE_FES_LIQUIDUS) - T) / evalpoly(x, FE_FES_LIQUIDUS_SLOPE)
        x -= dx
        abs(dx) <= 1.0e-14 && break
    end
    return x
end

# Share of sulfur in the mass of the eutectic melt [-]
const W_S_EUTECTIC = _sulfur_mass_share(_liquidus_fes_share(T_EUTECTIC_FE_FES))
# Sulfur of the melt per kelvin between the eutectic and FeS, a straight liquidus [1/K]
const DW_S_DT_FES_SIDE = (W_S_FES - W_S_EUTECTIC) / (T_MELT_FES - T_EUTECTIC_FE_FES)

"""
Check the sulfur share of a metal phase of iron and FeS, and keep round-off out of the range.
"""
@inline function _checked_sulfur_share(w_S::Real)::Float64
    w = Float64(w_S)
    (isfinite(w) && -1.0e-9 <= w <= W_S_FES + 1.0e-9) || throw(
        DomainError(w, "Sulfur share of the metal must be in [0, $(W_S_FES)], that of FeS"),
    )
    return clamp(w, 0.0, W_S_FES)
end

"""
Density of the solid metal phase, iron and FeS side by side.

$(SIGNATURES)

# Arguments
- `w_S`: sulfur over the mass of the metal phase [-], from 0 (iron) to 0.365 (FeS)

# Returns
- `Float64`: density [kg/m^3]

# Throws
- `DomainError`: if `w_S` is not in the range from iron to FeS
"""
@inline function metal_phase_density(w_S::Real)::Float64
    fes = _checked_sulfur_share(w_S) / W_S_FES
    return 1.0 / ((1.0 - fes) / RHO_IRON_SOLID + fes / RHO_FES_SOLID)
end

"""
Temperature above which a metal phase of iron and FeS is all liquid, at 1 bar.

$(SIGNATURES)

The iron side is Eq. 1 of Buono and Walker (2011). Between the eutectic and FeS a straight line
in the sulfur share goes to the melting point of FeS, 1463 K; that line is an assumption.

# Arguments
- `w_S`: sulfur over the mass of the metal phase [-], from 0 (iron) to 0.365 (FeS)

# Returns
- `Float64`: liquidus temperature [K]

# Throws
- `DomainError`: if `w_S` is not in the range from iron to FeS
"""
function iron_sulfide_liquidus(w_S::Real)::Float64
    w = _checked_sulfur_share(w_S)
    if w <= W_S_EUTECTIC
        return evalpoly(w * M_Fe / ((1.0 - w) * M_S), FE_FES_LIQUIDUS)
    end
    return T_EUTECTIC_FE_FES + (w - W_S_EUTECTIC) / DW_S_DT_FES_SIDE
end

"""
Melt share of the metal phase in equilibrium, its slope [1/K] and the sulfur share of the melt.

$(SIGNATURES)

The lever rule between iron and the liquidus, or between FeS and the liquidus.

# Arguments
- `T`: temperature [K], above the eutectic temperature
- `w_S`: sulfur over the mass of the metal phase [-]

# Returns
- `NamedTuple`: melt share `F` [-], slope `dF_dT` [1/K], sulfur share of the melt `w_S` [-]
"""
@inline function _lever_rule_melt(T::Float64, w_S::Float64)
    if w_S <= W_S_EUTECTIC
        T >= FE_FES_LIQUIDUS[1] && return (; F=1.0, dF_dT=0.0, w_S)
        x = _liquidus_fes_share(T)
        w_liquidus = _sulfur_mass_share(x)
        w_liquidus <= w_S && return (; F=1.0, dF_dT=0.0, w_S)
        dx_dT = 1.0 / evalpoly(x, FE_FES_LIQUIDUS_SLOPE)
        dw_dT = M_S * M_Fe / (M_Fe + x * M_S)^2 * dx_dT
        return (; F=w_S / w_liquidus, dF_dT=(-w_S * dw_dT / w_liquidus^2), w_S=w_liquidus)
    end
    w_liquidus = W_S_EUTECTIC + DW_S_DT_FES_SIDE * (T - T_EUTECTIC_FE_FES)
    w_liquidus >= w_S && T >= T_EUTECTIC_FE_FES && return (; F=1.0, dF_dT=0.0, w_S)
    iron = W_S_FES - w_liquidus
    F = (W_S_FES - w_S) / iron
    return (; F, dF_dT=F * DW_S_DT_FES_SIDE / iron, w_S=w_liquidus)
end

"""
Molten part of a metal phase of iron and FeS at a temperature.

$(SIGNATURES)

The equilibrium share follows from the lever rule in the phase diagram of iron and FeS at 1 bar
([`iron_sulfide_liquidus`](@ref)). 2 rules keep the heat of fusion resolved in time:

- The eutectic melt forms over the interval `dT_metal` above 1263 K and not at 1 temperature.
- Iron with little sulfur and FeS with little iron melt close to their own melting point ``T_m``,
  where the diagram melts them faster than ``1/\\Delta T``. For a distance ``d`` to the end member
  (the sulfur, or the missing sulfur) below ``c``, the distance at which the liquidus lies
  ``\\Delta T`` below ``T_m``, the last part melts on a straight line. With ``q = \\sqrt{d / c}``
  it starts at ``T_m - q\\,(T_m - T_l(c))`` and ends ``(1 - q)^2 \\Delta T`` above the liquidus
  ``T_l(d)``: over ``\\Delta T`` for the end member itself, and over nothing at ``d = c``.

From 1263 K + `dT_metal` on, all other compositions follow the diagram.

# Arguments
- `T`: temperature [K]
- `w_S`: sulfur over the mass of the metal phase [-], from 0 (iron) to 0.365 (FeS)

# Keyword Arguments
- `dT_metal`: interval in which 1 melting reaction takes place [K], at most 200 K

# Returns
- `NamedTuple`: mass of melt over the mass of the metal phase `F` [-], sulfur share of the melt
  `w_S` [-] and slope of the melt share `dF_dT` [1/K]

# Throws
- `DomainError`: if `T` is negative or not finite, if `w_S` is not in the range from iron to FeS,
  or if `dT_metal` is not in (0, 200]
"""
function iron_sulfide_melt(T::Real, w_S::Real; dT_metal::Real=50.0)
    (isfinite(T) && T >= 0.0) ||
        throw(DomainError(T, "Temperature must be non-negative and finite"))
    (0.0 < dT_metal <= T_MELT_FES - T_EUTECTIC_FE_FES) || throw(
        DomainError(dT_metal, "Melting interval of iron and FeS must be in (0, 200] K")
    )
    w = _checked_sulfur_share(w_S)
    T_K, dT = Float64(T), Float64(dT_metal)
    T_K <= T_EUTECTIC_FE_FES && return (; F=0.0, w_S=W_S_EUTECTIC, dF_dT=0.0)
    melt = _lever_rule_melt(T_K, w)
    F, dF_dT = melt.F, melt.dF_dT

    # Distance to the end member, its melting point, and sulfur per kelvin on its liquidus
    distance, T_member, dw_dT = if w <= W_S_EUTECTIC
        (w, FE_FES_LIQUIDUS[1], -M_S / (M_Fe * FE_FES_LIQUIDUS_SLOPE[1]))
    else
        (W_S_FES - w, T_MELT_FES, DW_S_DT_FES_SIDE)
    end
    if distance < dw_dT * dT
        # The last melt of a phase close to iron or FeS, on a straight line
        w_c = w <= W_S_EUTECTIC ? dw_dT * dT : W_S_FES - dw_dT * dT
        q = sqrt(distance / (dw_dT * dT))
        T_start = T_member - q * (T_member - iron_sulfide_liquidus(w_c))
        T_end = iron_sulfide_liquidus(w) + dT * (1.0 - q)^2
        if T_start <= T_K < T_end
            F_start = iszero(distance) ? 0.0 : _lever_rule_melt(T_start, w).F
            slope = (1.0 - F_start) / (T_end - T_start)
            F_line = F_start + slope * (T_K - T_start)
            F_line < F && ((F, dF_dT) = (F_line, slope))
        end
    end
    above = T_K - T_EUTECTIC_FE_FES
    if above < dT
        return (; F=F * above / dT, w_S=melt.w_S, dF_dT=(dF_dT * above + F) / dT)
    end
    return (; F, w_S=melt.w_S, dF_dT)
end

"""
Molten share of the volume of a metal phase, with melt and solid at the density of their solids.

$(SIGNATURES)

The metal volume of a marker counts iron and FeS with the density that they have as solids, so
that melting changes no volume and the parts of the metal add up when the melt moves.

# Arguments
- `w_S`: sulfur over the mass of the metal phase [-]
- `melt`: melt of that metal from [`iron_sulfide_melt`](@ref)

# Returns
- `Float64`: volume of the molten iron and FeS over the volume of all iron and FeS [-]
"""
@inline function molten_metal_share(w_S::Real, melt::NamedTuple)::Float64
    return min(1.0, melt.F * metal_phase_density(w_S) / metal_phase_density(melt.w_S))
end

"""
Volume of FeS over the volume of a metal phase of iron and FeS, both as solids.

$(SIGNATURES)

# Arguments
- `w_S`: sulfur over the mass of the metal phase [-]

# Returns
- `Float64`: volume share of FeS [-]
"""
@inline function sulfide_volume_share(w_S::Real)::Float64
    return _checked_sulfur_share(w_S) / W_S_FES * metal_phase_density(w_S) / RHO_FES_SOLID
end

"""
Sulfur over the mass of a metal phase from the volume share of its FeS.

$(SIGNATURES)

The inverse of [`sulfide_volume_share`](@ref).

# Arguments
- `sulfide`: volume of FeS over the volume of iron and FeS [-]; round-off outside [0, 1] is cut

# Returns
- `Float64`: sulfur share [-], from 0 (iron) to 0.365 (FeS)
"""
@inline function sulfur_of_sulfide_volume(sulfide::Real)::Float64
    s = clamp(Float64(sulfide), 0.0, 1.0)
    return W_S_FES * s * RHO_FES_SOLID / (s * RHO_FES_SOLID + (1.0 - s) * RHO_IRON_SOLID)
end

"""
Whether the rock takes its metal from the amounts of iron, FeS and FeO in `[rock_mix]`.

$(SIGNATURES)

# Arguments
- `cfg`: simulation configuration

# Returns
- `Bool`: `true` for rock with metal ([`has_metal`](@ref)) when the metal share by volume,
  `coreformation.Xfe_bulk`, is not given
"""
has_rock_mix(cfg::SimulationConfig)::Bool =
    has_metal(cfg) && isnan(cfg.coreformation.Xfe_bulk)

"""
Whether the markers carry H, C, N and S with their metal: metal partitioning or a rock mix.
"""
tracks_metal_volatiles(cfg::SimulationConfig)::Bool =
    cfg.metal_partition.active || has_rock_mix(cfg)

"""
Free iron over the mass of a metal phase with the sulfur share `w_S` [-]; the rest is FeS.
"""
@inline free_iron_share(w_S::Real)::Float64 = 1.0 - clamp(w_S / W_S_FES, 0.0, 1.0)

"""
Density [kg/m^3] of the metal of marker `m` and share of free iron in its mass [-].

$(SIGNATURES)

# Arguments
- `rho_metal`: density of metal whose sulfur is not counted [kg/m^3]
- `Xfe_S_m`: sulfur of a metal of iron and FeS [ppm], or `nothing` for metal that is all iron
- `m`: marker index

# Returns
- `Tuple{Float64,Float64}`: density and share of free iron
"""
@inline function _metal_of_marker(rho_metal::Real, Xfe_S_m, m::Integer)
    Xfe_S_m === nothing && return max(Float64(rho_metal), 100.0), 1.0
    w_S = min(Xfe_S_m[m] * 1.0e-6, W_S_FES)
    return metal_phase_density(w_S), free_iron_share(w_S)
end

"""
Add iron from the silicate to the metal of a marker, or take iron away.

$(SIGNATURES)

The dry rock of a marker keeps its volume, and iron takes the place of the same volume of
silicate. FeS keeps its mass. When iron oxidises, the silicate takes the H, C and N above
the fixed concentration limits of the residual metal. The packing limit of moving metal
does not apply to iron that forms where its FeO was.

# Arguments
- `metal`: arrays of the metal, with `Xfe_bulk` [-] and `Xfe_H_m`, `Xfe_C_m`, `Xfe_N_m`,
  `Xfe_S_m` [ppm of the metal]
- `m`: marker index
- `dw_iron`: iron that joins the metal, over the mass of the dry rock [-]
- `rho_silicate`: density of the dry silicate [kg/m^3]
- `silicate`: H, C and N of the silicate ([`silicate_amounts`](@ref)), or `nothing`

# Mutates
- the 5 arrays of the metal at marker `m`, and `silicate` when it takes H, C or N

# Returns
- `Float64`: mass of the dry rock before over its mass after [-]. An amount per kilogram of rock
  times this ratio is the same amount per kilogram of the new rock.

# Throws
- `DomainError`: if the metal holds less free iron than it has to lose, if it would fill more than
  the volume of the rock, or if a marker without silicate, which has no oxygen, loses iron
"""
function _add_iron_to_metal!(
    metal, m::Integer, dw_iron::Real, rho_silicate::Real, silicate=nothing
)::Float64
    share, w_S = metal.Xfe_bulk[m], metal.Xfe_S_m[m] * 1.0e-6
    rho = metal_phase_density(w_S)
    rock = share * rho + (1.0 - share) * rho_silicate
    sulfide = sulfide_volume_share(w_S) * share
    iron = share - sulfide + dw_iron * rock / RHO_IRON_SOLID
    iron >= -1.0e-9 * share ||
        throw(DomainError(dw_iron, "The metal of marker $m holds less free iron than this"))
    share < 1.0 ||
        dw_iron >= 0.0 ||
        throw(DomainError(dw_iron, "Marker $m has no silicate that can take iron"))
    # Rounding can leave a trace of iron, in which H, C and N would have no limit
    share_new = iron > 1.0e-12 * share ? sulfide + iron : sulfide
    share_new <= 1.0 ||
        throw(DomainError(share_new, "Metal cannot fill marker $m to more than its volume"))
    w_S_new = iszero(share_new) ? 0.0 : sulfur_of_sulfide_volume(sulfide / share_new)
    mass = share_new * metal_phase_density(w_S_new)
    metal.Xfe_bulk[m] = share_new
    metal.Xfe_S_m[m] = 1.0e6 * w_S_new
    if dw_iron < 0.0 || iszero(mass)
        _metal_volatiles_to_silicate!(
            silicate, metal, m, share * rho, mass, (1.0 - share) * rho_silicate
        )
    else
        for element in (metal.Xfe_H_m, metal.Xfe_C_m, metal.Xfe_N_m)
            element[m] *= share * rho / mass
        end
    end
    return rock / (mass + (1.0 - share_new) * rho_silicate)
end

"""
Return only the excess H, C and N of oxidised metal to the silicate.

$(SIGNATURES)

# Arguments
- `silicate`: silicate concentrations before the volume change, or `nothing` without tracking
- `metal`: metal concentrations [ppm by mass]
- `m`: marker index
- `before`, `after`: metal masses per unit volume of dry rock [kg/m^3]
- `sil`: silicate mass per unit volume of dry rock before oxidation [kg/m^3]

# Returns
- `nothing`. The caller rescales the silicate concentrations to the new silicate mass.
"""
function _metal_volatiles_to_silicate!(silicate, metal, m::Integer, before, after, sil)
    caps = METAL_LIMITS_PPM
    # The silicate counts H as water in wt%, and C and N in ppm.
    water = 1.0e-4 * M_H2O / (2.0 * M_H)
    for (element, field, limit, unit) in (
        (metal.Xfe_H_m, :XH2Om, caps.H, water),
        (metal.Xfe_C_m, :XCm, caps.C, 1.0),
        (metal.Xfe_N_m, :XNm, caps.N, 1.0),
    )
        amount = before * element[m]
        excess = max(0.0, amount - after * limit)
        element[m] = iszero(after) ? 0.0 : min(amount / after, limit)
        if excess > 0.0 && silicate !== nothing
            target = getfield(silicate, field)
            target === nothing || (target[m] += unit * excess / sil)
        end
    end
    return nothing
end

"""
Metal and FeO of rock with given amounts of iron, FeS and FeO.

$(SIGNATURES)

# Arguments
- `iron`, `sulfide`: free iron and FeS [wt% of the dry rock]
- `FeO`: FeO in the silicate [wt% of the dry rock], or `NaN` for the default of this iron
- `rho_silicate`: density of the dry silicate [kg/m^3]

# Returns
- `NamedTuple`: the fields of [`start_rock`](@ref)
"""
function _rock_of_mix(iron::Float64, sulfide::Float64, FeO::Float64, rho_silicate::Float64)
    # Rounding can lift rock that is all metal above 1
    w_metal = min(1.0, (iron + sulfide) / 100.0)
    w_FeO = (isnan(FeO) ? _default_FeO(iron) : FeO) / 100.0
    w_S = w_metal > 0.0 ? W_S_FES * sulfide / (iron + sulfide) : 0.0
    rho_metal = metal_phase_density(w_S)
    return (;
        share=metal_mass_to_volume_fraction(w_metal, rho_metal, rho_silicate),
        w_metal,
        w_S,
        # Rounding can lift silicate that is all FeO above 1
        w_FeO_silicate=w_metal < 1.0 ? min(1.0, w_FeO / (1.0 - w_metal)) : 0.0,
        rho_metal,
    )
end

"""
Metal and FeO of dry rock that holds the metal share `share` by volume, with FeS uncounted.
"""
function _rock_of_share(share::Float64, cf::CoreFormationConfig, rho_silicate::Float64)
    return (;
        share,
        w_metal=metal_volume_to_mass_fraction(share, cf.rho_metal, rho_silicate),
        w_S=0.0,
        w_FeO_silicate=W_FEO_SILICATE_OF_SHARE,
        rho_metal=cf.rho_metal,
    )
end

"""
Metal and FeO of the dry rock at the start of a run.

$(SIGNATURES)

With [`has_rock_mix`](@ref) the amounts of `[rock_mix]` count, 12 wt% iron, 8 wt% FeS and 7 wt%
FeO when none is given. Else the metal takes the share `coreformation.Xfe_bulk`, its sulfur is not
counted, and the silicate holds 15 wt% FeO.

# Arguments
- `cfg`: simulation configuration
- `material`: rock material, 1 or 2, whose silicate density counts

# Returns
- `NamedTuple`: volume of metal over the volume of metal and dry silicate `share` [-], metal over
  the mass of the dry rock `w_metal` [-], sulfur over the mass of the metal `w_S` [-], FeO over the
  mass of the silicate `w_FeO_silicate` [-], and the metal density `rho_metal` [kg/m^3] that
  belongs to `share` and `w_metal`
"""
function start_rock(cfg::SimulationConfig, material::Integer=1)
    rho_silicate = cfg.materials.rhosolidm[material]
    mix, cf = cfg.rock_mix, cfg.coreformation
    has_rock_mix(cfg) ||
        return _rock_of_share(has_metal(cfg) ? cf.Xfe_bulk : 0.0, cf, rho_silicate)
    isnan(mix.w_metal_iron) &&
        return _rock_of_mix(DEFAULT_ROCK_METAL..., mix.w_silicate_FeO, rho_silicate)
    return _rock_of_mix(
        mix.w_metal_iron, mix.w_metal_sulfide, mix.w_silicate_FeO, rho_silicate
    )
end

"""
Metal and FeO of the dry rock that a growing body takes up.

$(SIGNATURES)

The rock of the start ([`start_rock`](@ref)), unless `[accretion]` gives amounts of its own. With
a metal share by volume the accreted rock holds `Xfe_bulk_accreted`, 0.10 when it is not given.

# Arguments
- `cfg`: simulation configuration
- `material`: rock material, 1 or 2, whose silicate density counts

# Returns
- `NamedTuple`: the fields of [`start_rock`](@ref)
"""
function accreted_rock(cfg::SimulationConfig, material::Integer=2)
    acc = cfg.accretion
    rho_silicate = cfg.materials.rhosolidm[material]
    if !has_rock_mix(cfg)
        share = isnan(acc.Xfe_bulk_accreted) ? 0.10 : acc.Xfe_bulk_accreted
        return _rock_of_share(share, cfg.coreformation, rho_silicate)
    end
    isnan(acc.w_metal_iron_accreted) && return start_rock(cfg, material)
    return _rock_of_mix(
        acc.w_metal_iron_accreted,
        acc.w_metal_sulfide_accreted,
        acc.w_silicate_FeO_accreted,
        rho_silicate,
    )
end

"""
Density of the solid metal at the start [kg/m^3], from its iron and FeS or as given.
"""
function solid_metal_density(cfg::SimulationConfig)::Float64
    return has_rock_mix(cfg) ? start_rock(cfg).rho_metal : cfg.coreformation.rho_metal_solid
end

"""
Lowest temperature at which metal of the rock melts [K].
"""
function metal_melting_onset(cfg::SimulationConfig)::Float64
    return has_rock_mix(cfg) ? T_EUTECTIC_FE_FES : cfg.coreformation.T_eutectic
end

"""
Refuse amounts of iron, FeS and FeO that no rock can hold.

# Arguments
- `iron`, `sulfide`, `FeO`: amounts [wt% of the dry rock], or `NaN` for a value that is not given
- `name`: section and suffix of the 3 fields for the message, e.g. `"rock_mix"`

# Throws
- `ArgumentError`: if 1 of the 2 metal amounts is missing, if an amount is not in [0, 100], or if
  the sum is above 100
"""
function _validate_mix_amounts(iron::Float64, sulfide::Float64, FeO::Float64, name::String)
    isnan(iron) == isnan(sulfide) || throw(
        ArgumentError(
            "$name needs both amounts of the metal, w_metal_iron ($iron) and " *
            "w_metal_sulfide ($sulfide), or none",
        ),
    )
    all(w -> isnan(w) || 0.0 <= w <= 100.0, (iron, sulfide, FeO)) || throw(
        ArgumentError(
            "$name amounts must be in [0, 100] wt% of the dry rock, " *
            "got w_metal_iron = $iron, w_metal_sulfide = $sulfide, w_silicate_FeO = $FeO",
        ),
    )
    isnan(iron) && ((iron, sulfide) = DEFAULT_ROCK_METAL)
    metal = iron + sulfide
    oxide = isnan(FeO) ? _default_FeO(iron) : FeO
    metal + oxide <= 100.0 * (1.0 + 1.0e-12) || throw(
        ArgumentError(
            "$name holds more than the dry rock: $metal wt% iron and FeS with $oxide wt% FeO",
        ),
    )
    return nothing
end

"""
Validate the amounts of iron, FeS and FeO of the start rock and of the accreted rock.

$(SIGNATURES)

# Arguments
- `cfg`: simulation configuration

# Returns
- `nothing`

# Throws
- `ArgumentError`: if amounts are given for rock without metal or together with a metal share by
  volume, `Xfe_bulk` or `Xfe_bulk_accreted`; if a rock cannot hold them; if a field that only
  belongs to the share by volume (`sulfur_fraction`, `T_eutectic`, `rho_metal`,
  `rho_metal_solid`, `initial_metal_s_ppm`, `dynamic_sulfur_density`, `dT_transition`) is not at
  its default; if `metal_density_mode` is `:constant` or `dT_metal` above 200 K; or if the metal
  does not fit the packing limit `phi_pack` of moving metal
"""
function _validate_rock_mix(cfg::SimulationConfig)
    mix, acc, cf = cfg.rock_mix, cfg.accretion, cfg.coreformation
    start = (mix.w_metal_iron, mix.w_metal_sulfide, mix.w_silicate_FeO)
    accreted = (
        acc.w_metal_iron_accreted, acc.w_metal_sulfide_accreted, acc.w_silicate_FeO_accreted
    )
    if !has_rock_mix(cfg)
        fields = (
            :w_metal_iron_accreted, :w_metal_sulfide_accreted, :w_silicate_FeO_accreted
        )
        given = vcat(
            ["rock_mix.$n" for n in fieldnames(RockMixConfig) if !isnan(getfield(mix, n))],
            ["accretion.$n" for n in fields if !isnan(getfield(acc, n))],
        )
        isempty(given) && return nothing
        reason = if has_metal(cfg)
            "coreformation.Xfe_bulk ($(cf.Xfe_bulk)) gives its metal already; give 1 of the 2"
        else
            "no part of the run uses metal (60Fe heating, metal flow or metal partitioning)"
        end
        throw(
            ArgumentError(
                "$(join(given, ", ")) set the iron, FeS and FeO of the rock, but $reason"
            ),
        )
    end
    _validate_mix_amounts(start..., "rock_mix")
    _validate_mix_amounts(accreted..., "rock_mix of accreted rock (accretion.*_accreted)")
    for (section, names) in (
        (:coreformation, (:sulfur_fraction, :T_eutectic, :rho_metal, :rho_metal_solid)),
        (:metal_partition, (:dynamic_sulfur_density,)),
        (:phase_tracking, (:T_eutectic, :dT_transition)),
    )
        given = getfield(cfg, section)
        default = typeof(given)()
        for name in names
            isequal(getfield(given, name), getfield(default, name)) || throw(
                ArgumentError(
                    "$section.$name belongs to a metal share by volume (coreformation.Xfe_bulk); " *
                    "the metal of rock_mix takes it from its iron and FeS",
                ),
            )
        end
    end
    iszero(cfg.metal_partition.initial_metal_s_ppm) || throw(
        ArgumentError(
            "metal_partition.initial_metal_s_ppm must be 0 with rock_mix, whose FeS holds the sulfur",
        ),
    )
    isnan(acc.Xfe_bulk_accreted) || throw(
        ArgumentError(
            "accretion.Xfe_bulk_accreted belongs to a metal share by volume (coreformation.Xfe_bulk); " *
            "use w_metal_iron_accreted and w_metal_sulfide_accreted with rock_mix",
        ),
    )
    (isnan(acc.w_silicate_FeO_accreted) || !isnan(acc.w_metal_iron_accreted)) || throw(
        ArgumentError(
            "accretion.w_silicate_FeO_accreted needs w_metal_iron_accreted and " *
            "w_metal_sulfide_accreted; without them the accreted rock is that of rock_mix",
        ),
    )
    cf.dT_metal <= T_MELT_FES - T_EUTECTIC_FE_FES || throw(
        ArgumentError(
            "coreformation.dT_metal must be at most 200 K with rock_mix, got $(cf.dT_metal)",
        ),
    )
    cf.metal_density_mode === :constant && throw(
        ArgumentError(
            "coreformation.metal_density_mode = :constant has 1 density for every melt; " *
            "rock_mix needs :sanloup2000 or :morard2014",
        ),
    )
    if cf.percolation_active || cf.settling_active
        for (rock, source) in (
            (start_rock(cfg), "rock_mix"),
            (
                accreted_rock(cfg),
                "accretion.w_metal_iron_accreted and accretion.w_metal_sulfide_accreted",
            ),
        )
            rock.share <= cf.phi_pack || throw(
                ArgumentError(
                    "$source sets the metal share to $(rock.share) by volume, " *
                    "more than phi_pack ($(cf.phi_pack))",
                ),
            )
        end
    end
    return nothing
end
