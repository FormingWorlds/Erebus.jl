"""
    RockWithMetalValidation

Rock made of silicate, metal and pores: shares, mixing rule, reaction, decay heat, melting of the
metal and metal that moves. The references count the three parts by hand and do not call `Erebus`.
"""
module RockWithMetalValidation

using Erebus
using Logging

include("validation_rock_and_ice_volume.jl")
using .RockAndIceVolumeValidation: body_state, body_step!, with_fields
using .RockAndIceVolumeValidation.WaterBudgetValidation:
    M_DRY, M_WATER, V_DRY, V_HYDRATED, V_WATER, YEAR_S, small_body_config

const RHO_METAL = 5700.0      # kg/m^3, solid metal
const K_SILICATE = 3.0        # W/(m K)
const K_METAL = 40.0          # W/(m K)
const CP_SILICATE = 3.3e6     # J/(m^3 K)
const CP_METAL = 4.0e6        # J/(m^3 K)

# Henke et al. (2016), Table 4: metal share [-], their rule and their numerical solution [W/(m K)]
const HENKE_K_SILICATE = 5.188
const HENKE_K_METAL = 31.18
const HENKE_SHARE = [0.2, 0.4, 0.6, 0.8]
const HENKE_RULE = [7.785, 11.957, 17.589, 24.139]
const HENKE_NUMERICAL = [7.684, 11.494]

"""
    parts(x, X, phi) -> NamedTuple

Rock with 1 m^3 of dry solid, counted part by part.

# Arguments
- `x`: Volume of metal over the volume of metal and dry silicate [-].
- `X`: Molar fraction of hydrated silicate [-].
- `phi`: Porosity [-].

# Returns
- `NamedTuple`: amount of silicate `n` [mol], volumes `metal`, `silicate`, `solid`, `pores` and
  `total` [m^3], and the mass of the solid `mass` [kg] with metal of 5700 kg/m^3.
"""
function parts(x, X, phi)
    n = (1.0 - x) / V_DRY
    silicate = n * ((1.0 - X) * V_DRY + X * V_HYDRATED)
    solid = x + silicate
    pores = solid * phi / (1.0 - phi)
    mass = n * (M_DRY + X * M_WATER) + x * RHO_METAL
    return (; n, metal=x, silicate, solid, pores, total=solid + pores, mass)
end

"""
    bruggeman(k, f; tol=1.0e-14) -> Float64

Conductivity of a random mixture: root of `sum(f_i (k_i - k) / (k_i + 2 k)) = 0` by bisection.

# Arguments
- `k`: Conductivities of the parts [W/(m K)].
- `f`: Volume shares of the parts [-], with the sum 1.
- `tol`: Relative width of the last interval [-].

# Returns
- `Float64`: Conductivity of the mixture [W/(m K)].
"""
function bruggeman(k, f; tol=1.0e-14)
    lo, hi = extrema(k)
    while hi - lo > tol * hi
        mid = 0.5 * (lo + hi)
        lo < mid < hi || break
        sum(@. f * (k - mid) / (k + 2.0 * mid)) > 0.0 ? (lo = mid) : (hi = mid)
    end
    return 0.5 * (lo + hi)
end

"""
    hashin_shtrikman(k1, k2, f2) -> Tuple{Float64,Float64}

Lowest and highest conductivity of an isotropic mixture of two parts.

# Arguments
- `k1`, `k2`: Conductivities [W/(m K)], `k1 < k2`.
- `f2`: Volume share of the part with `k2` [-].

# Returns
- `Tuple`: lower and upper bound [W/(m K)].
"""
function hashin_shtrikman(k1, k2, f2)
    f1 = 1.0 - f2
    low = k1 + f2 / (1.0 / (k2 - k1) + f1 / (3.0 * k1))
    high = k2 + f1 / (1.0 / (k1 - k2) + f2 / (3.0 * k2))
    return low, high
end

"""
    marker_properties(x, X, phi, T; kwargs...) -> NamedTuple

Properties that the source gives to 1 rock marker.

# Arguments
- `x`: Metal share of the dry solid [-], or `nothing` for rock without a metal array.
- `X`: Molar fraction of hydrated silicate [-].
- `phi`: Porosity [-].
- `T`: Temperature [K].
- `kwargs`: Further options of `Erebus.compute_marker_properties!`.

# Returns
- `NamedTuple`: `rho` [kg/m^3], `rhocp` [J/(m^3 K)], `k` [W/(m K)], `hr` [W/m^3] and `Xfem` [-].
"""
function marker_properties(
    x, X, phi, T; hrsolid=[0.0, 0.0, 0.0], k_silicate=K_SILICATE, kwargs...
)
    out() = [0.0]
    rho, rhocp, eta, hr, k, Xfem = out(), out(), out(), out(), out(), out()
    metal = x === nothing ? (;) : (; Xfe_bulk=[x], Xfem=Xfem)
    Erebus.compute_marker_properties!(
        1,
        [1],
        [T],
        rho,
        rhocp,
        eta,
        hr,
        k,
        out(),
        out(),
        hrsolid,
        [0.0, 0.0, 0.0],
        [phi],
        [X],
        9,
        out();
        thermal_buoyancy=false,
        metal_density_mode_val=:constant,
        rho_metal_val=RHO_METAL,
        rho_metal_solid_val=RHO_METAL,
        k_metal_val=K_METAL,
        rhocp_metal_val=CP_METAL,
        ksolidm_val=[k_silicate, k_silicate, 3000.0],
        metal...,
        kwargs...,
    )
    return (; rho=rho[1], rhocp=rhocp[1], k=k[1], hr=hr[1], Xfem=Xfem[1])
end

"""
    react_parcel(x, X0, phi0, T; dt=1.0e13, coupling=true) -> NamedTuple

One reaction step of 1 rock marker with metal in the middle of a grid cell.

# Arguments
- `x`: Metal share of the dry solid [-].
- `X0`, `phi0`: Molar fraction of hydrated silicate and porosity at the start [-].
- `T`: Temperature [K].
- `dt`: Time step [s].
- `coupling`: Whether the water source stands in the pressure equation of the fluid.

# Returns
- `NamedTuple`: `X` and `phi` at the end [-], and the integrals over the step per volume of the
  marker at the end: `water` that left the silicate [-], `solid` growth [-] and `heat` [J/m^3].
"""
function react_parcel(x, X0, phi0, T; dt=1.0e13, coupling=true)
    co = GridCoordinates(GridConfig(; Nx=5, Ny=5, xsize=1.0e4, ysize=1.0e4))
    grid() = zeros(co.Ny1, co.Nx1)
    solid, heat, water, X, phi = grid(), grid(), grid(), [X0], [phi0]
    with_logger(NullLogger()) do
        return Erebus.perform_thermochemical_reaction!(
            solid,
            heat,
            grid(),
            grid(),
            grid(),
            grid(),
            fill(T, co.Ny1, co.Nx1),
            [1],
            [5.0e3],
            [5.0e3],
            [X0],
            X,
            [phi0],
            phi,
            [0.0],
            1,
            dt,
            2,
            1;
            coords=co,
            DQPF=water,
            DQPFSUM=grid(),
            cfg=ReactionConfig(;
                hydration_mode=9,
                dehydration_mode=9,
                dtreaction_hydration=1.0e11,
                dtreaction_dehydration=1.0e11,
                fluid_overpressure_coupling=coupling,
            ),
            phimin=1.0e-4,
            phimax=0.9999,
            Xfe_bulk=[x],
            rho_metal=RHO_METAL,
        )
    end
    k = argmax(abs.(water))
    return (;
        X=X[1], phi=phi[1], water=water[k] * dt, solid=solid[k] * dt, heat=heat[k] * dt
    )
end

"""
    metal_body_config(; x=0.2, kwargs...) -> SimulationConfig

The body of [`small_body_config`](@ref) with a metal array.

# Arguments
- `x`: Metal share of the dry solid [-].
- `flow`: Whether molten metal percolates.
- `kwargs`: Options of [`small_body_config`](@ref).

# Returns
- `SimulationConfig`: The configuration.
"""
function metal_body_config(; x=0.2, flow=false, kwargs...)
    cfg = small_body_config(; kwargs...)
    return with_fields(
        cfg;
        thermodynamics=with_fields(cfg.thermodynamics; hr_fe=true),
        coreformation=CoreFormationConfig(;
            percolation_active=flow, Xfe_bulk=x, metal_density_mode=:constant
        ),
    )
end

"""
    amounts(s) -> NamedTuple

Sums over the rock markers of the state `s`, from their amounts, porosity and composition.

# Arguments
- `s`: Result of `body_state`.

# Returns
- `NamedTuple`: volume of `metal`, `silicate` [mol], `bound` water [mol] and `pores`, per ring or
  per metre of depth.
"""
function amounts(s)
    core = s.state.markers.core
    x = s.state.markers.groups.metal.Xfe_bulk
    metal = silicate = bound = pores = 0.0
    for m in eachindex(core.tm)
        core.tm[m] < 3 || continue
        n, X, phi = core.n_rock_m[m], core.XWsolidm[m], core.phim[m]
        V_metal = n * V_DRY * x[m] / (1.0 - x[m])
        metal += V_metal
        silicate += n
        bound += n * X
        pores += (V_metal + n * ((1.0 - X) * V_DRY + X * V_HYDRATED)) * phi / (1.0 - phi)
    end
    return (; metal, silicate, bound, pores)
end

end # module
