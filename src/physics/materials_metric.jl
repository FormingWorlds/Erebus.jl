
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
Compute the viscosity of a rock marker from its temperature, its melt and its pore fluid.

$(SIGNATURES)

Rock has the viscosity `etasolidm` up to `tmsolidphase` and `etasolidmm` above it. With melting
on, the local melt weakens this value ([`compute_melt_weakened_viscosity`](@ref)). With melting
off, hot rock does not melt and keeps `etasolidmm`.

# Arguments
- `T`: Temperature [K]
- `tm`: Rock type (1: core and mantle, 2: crust)
- `F_m`: Local silicate melt fraction [-]; it counts only with `melting_active`
- `eta_fluid`: Viscosity of the pore fluid or ice [Pa s]

# Keyword Arguments
- `melting_active`: Whether rock melts
- `tmsolidphase`: Temperature above which `etasolidmm` holds [K]
- `etasolidm`, `etasolidmm`: Viscosities of cold and of hot solid rock per type [Pa s]
- `alpha_eta`, `phi_crit`, `eta_melt`: Weakening exponent [-], critical melt fraction [-] and
  viscosity of pure melt [Pa s]
- `etamin`: Lowest viscosity [Pa s]

# Returns
- `(; solid, total)`: Viscosity of the rock with its melt, and the largest of `etamin`, this value
  and `eta_fluid` [Pa s]

# Throws
- `DomainError`: If `T`, `eta_fluid` or the viscosity of solid rock is not positive and finite, if
  `F_m` is not finite, or if `tm` is not 1 or 2
"""
function rock_marker_viscosity(
    T::Real,
    tm::Integer,
    F_m::Real,
    eta_fluid::Real;
    melting_active::Bool=false,
    tmsolidphase::Real=1400.0,
    etasolidm=etasolidm,
    etasolidmm=etasolidmm,
    alpha_eta::Real=28.0,
    phi_crit::Real=0.4,
    eta_melt::Real=10.0,
    etamin::Real=1.0e12,
)
    1 <= tm <= 2 || throw(DomainError(tm, "Rock type must be 1 or 2"))
    isfinite(T) && T > 0.0 ||
        throw(DomainError(T, "Absolute temperature must be positive and finite"))
    isfinite(F_m) || throw(DomainError(F_m, "Melt fraction must be finite"))
    isfinite(eta_fluid) && eta_fluid > 0.0 ||
        throw(DomainError(eta_fluid, "Fluid viscosity must be positive and finite"))
    solid = Float64(T > tmsolidphase ? etasolidmm[tm] : etasolidm[tm])
    isfinite(solid) && solid > 0.0 ||
        throw(DomainError(solid, "Solid viscosity must be positive and finite"))
    if melting_active
        solid = compute_melt_weakened_viscosity(
            solid, F_m, tm; alpha_eta, phi_crit, eta_melt, etamin
        )
    end
    return (; solid, total=max(Float64(etamin), solid, Float64(eta_fluid)))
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
            - 9: constant parameter rhocpfluidm
        - rhocpfluidm: constant fluid volumetric heat capacity array [J/(m³ K)]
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
        @inbounds ρᶠCₚᶠ = rhocpfluidm[1]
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
            - 9: constant parameter kfluidm
        - kfluidm: constant fluid thermal conductivity array [W/(m K)]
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
        @inbounds kᶠ = kfluidm[1]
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
