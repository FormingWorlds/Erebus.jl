# Rock made of silicate, metal and pores: shares, volumes and mixing rules.
#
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
