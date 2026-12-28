"""
    RockWithMetalValidation

Rock made of silicate, metal and pores: shares, mixing rule, reaction, decay heat, melting of the
metal and metal that moves. The references count the three parts by hand and do not call `Erebus`.
"""
module RockWithMetalValidation

using Erebus
using LinearAlgebra: Tridiagonal
using Logging

include("validation_rock_and_ice_volume.jl")
using .RockAndIceVolumeValidation: body_state, body_step!, with_fields
using .RockAndIceVolumeValidation.WaterBudgetValidation:
    M_DRY, M_WATER, V_DRY, V_HYDRATED, V_WATER, YEAR_S, small_body_config, solid_volume

const RHO_METAL = 5700.0      # kg/m^3, solid metal
const K_SILICATE = 3.0        # W/(m K)
const K_METAL = 30.0          # W/(m K)
const CP_SILICATE = 3.3e6     # J/(m^3 K)
const CP_METAL = 4.0e6        # J/(m^3 K)

# Henke et al. (2016), Table 4: metal share [-], their rule and their numerical solution [W/(m K)]
const HENKE_K_SILICATE = 5.188
const HENKE_K_METAL = 31.18
const HENKE_SHARE = [0.2, 0.4, 0.6, 0.8]
const HENKE_RULE = [7.785, 11.957, 17.589, 24.139]
const HENKE_NUMERICAL = [7.684, 11.494]

# Henke et al. (2016), Table 3: conductivity of the minerals [W/(m K)] and their volume shares [-]
const HENKE_ROCK = (;
    H=(
        k=(4.349, 4.150, 4.660, 1.935, 4.6, 29.383),
        f=(0.399, 0.291, 0.061, 0.114, 0.039, 0.096),
    ),
    L=(
        k=(4.142, 3.965, 4.66, 1.985, 4.6, 25.757),
        f=(0.491, 0.253, 0.07, 0.109, 0.036, 0.041),
    ),
)
# Table 6: their numerical solution with 200 cells for pores that conduct 0.01 W/(m K)
const HENKE_POROSITY = [0.05, 0.10, 0.15, 0.20, 0.25, 0.30]
const HENKE_K_PORES = 0.01
const HENKE_ROCK_NUMERICAL = (;
    H=[4.504, 4.131, 3.755, 3.408, 3.060, 2.718],
    L=[3.862, 3.545, 3.222, 2.922, 2.630, 2.342],
)

# Henke et al. (2016), Eq. 18: measured stones extended to 0 % porosity, and the error [W/(m K)]
const HENKE_STONES = (4.3, 0.67)

# Yomogida and Matsui (1983), Table 5: conductivity [W/(m K)], weight [%] and density [kg/m^3] of
# olivine, 2 pyroxenes, plagioclase, troilite and metal, and their calculated rock without pores
const YOMOGIDA_K = (4.3, 3.9, 4.6, 1.9, 4.6, 21.0)
const YOMOGIDA_WEIGHT = (; H=(37, 25, 5, 8, 5, 20), L=(49, 23, 6, 8, 5, 9))
const YOMOGIDA_DENSITY = (;
    H=(3480, 3340, 3310, 2640, 4830, 7940), L=(3510, 3380, 3320, 2630, 4830, 7990)
)
const YOMOGIDA_ROCK = (; H=4.68, L=4.27)

# Yomogida and Matsui (1983), Tables 4 and 8: porosity [%] and conductivity at 300 K [W/(m K)]
const YOMOGIDA_STONES = [
    ("Monroe", :H, 5.9, 2.26),
    ("Wellman", :H, 6.1, 3.54),
    ("Gilgoin Station", :H, 5.0, 3.49),
    ("Gladstone", :H, 5.0, 2.28),
    ("Arapahoe", :L, 2.5, 2.55),
    ("Farmington", :L, 5.5, 2.44),
    ("Kunashak", :L, 5.2, 1.98),
    ("Bruderheim", :L, 8.0, 0.977),
    ("New Concord", :L, 9.2, 0.758),
    ("Leedey A", :L, 10.4, 0.423),
    ("Leedey B", :L, 10.6, 0.492),
    ("Y-74156", :H, 9.2, 1.55),
    ("Y-74647", :H, 9.1, 1.15),
    ("ALH-77294", :H, 12.9, 0.632),
    ("ALH-77288", :H, 2.0, 2.96),
    ("Y-74191", :L, 10.3, 1.32),
    ("Y-75097", :L, 10.3, 0.960),
    ("MET-78003", :L, 7.8, 1.58),
    ("ALH-78251", :L, 13.2, 0.718),
    ("ALH-78103", :L, 13.4, 0.687),
    ("ALH-77231", :L, 14.3, 1.13),
    ("ALH-769", :L, 19.4, 0.583),
]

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
    react_parcel(x, X0, phi0, T; dt=1.0e13, coupling=true, phimax=0.9999) -> NamedTuple

One reaction step of 1 rock marker with metal in the middle of a grid cell.

# Arguments
- `x`: Metal share of the dry solid [-].
- `X0`, `phi0`: Molar fraction of hydrated silicate and porosity at the start [-].
- `T`: Temperature [K].
- `dt`: Time step [s].
- `coupling`: Whether the water source stands in the pressure equation of the fluid.
- `phimax`: Largest porosity [-].

# Returns
- `NamedTuple`: `X` and `phi` at the end [-], and the integrals over the step per volume of the
  marker at the end: `water` that left the silicate [-], `solid` growth [-] and `heat` [J/m^3].
"""
function react_parcel(x, X0, phi0, T; dt=1.0e13, coupling=true, phimax=0.9999)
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
            phimax,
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

"""
    volume_shares(weight, density) -> NTuple

Volume shares [-] of the parts of a rock from their weights and densities [kg/m^3].
"""
function volume_shares(weight, density)
    volume = weight ./ density
    return volume ./ sum(volume)
end

"""
    conductivity_of_minerals(rule, k, f; k_pores=nothing, phi=0.0) -> Float64

Conductivity of a rock whose last mineral is the metal: the source `rule` mixes the silicate with
the metal, and `Erebus.ktotal` adds the pores.

# Arguments
- `rule`: Function of the conductivities of silicate and metal and the share of the metal.
- `k`, `f`: Conductivity [W/(m K)] and volume share [-] of each mineral; the metal is the last one.
- `k_pores`, `phi`: Conductivity [W/(m K)] and volume share [-] of the pores.

# Returns
- `Float64`: Conductivity of the rock [W/(m K)].
"""
function conductivity_of_minerals(rule, k, f; k_pores=nothing, phi=0.0)
    share = f[end] / sum(f)
    silicate = bruggeman(k[1:(end - 1)], f[1:(end - 1)] ./ sum(f[1:(end - 1)]))
    solid = rule(silicate, k[end], share)
    return k_pores === nothing ? solid : Erebus.ktotal(solid, k_pores, phi)
end

# Body of the comparison with the 1-D model
const SPHERE = (;
    R=50.0e3,
    T=170.0,
    start_yr=1.5e6,
    dt_yr=5.0e4,
    x=0.2,
    phi=0.2,
    k_water=2.0,
    C_water=1.0e6,
    box=140.0e3,
)

"""
    decay_heat(t, dt; x=SPHERE.x) -> NamedTuple

Mean decay heat of a step, counted from the atoms of Al and Fe in a chondrite.

The rock of the body has more metal than a chondrite (0.182 by weight), so its silicate holds the
Al of the chondritic silicate and its metal the Fe-60 of the chondritic metal.

# Arguments
- `t`: Start of the step after the formation of CAIs [s].
- `dt`: Length of the step [s].
- `x`: Metal share of the dry solid [-].

# Returns
- `NamedTuple`: heat of `silicate` and `metal` per volume of dry silicate and of metal [W/m^3].
"""
function decay_heat(t, dt; x=SPHERE.x)
    # Atoms per kg, start ratio, energy per decay [J] and half life [s]
    power(atoms, ratio, energy, half) = begin
        tau = half / log(2.0)
        atoms * ratio * energy * (exp(-t / tau) - exp(-(t + dt) / tau)) / dt
    end
    year = 31_540_000.0
    al = power(1.9e23, 5.0e-5, 5.0470e-13, 717_000.0 * year)
    fe = power(1.957e24, 1.15e-8, 4.34e-13, 2_620_000.0 * year)
    chondrite = 0.182
    x * 5450.0 / (x * 5450.0 + (1.0 - x) * 3300.0) > chondrite ||
        throw(DomainError(x, "the rock must hold more metal than a chondrite"))
    return (; silicate=3300.0 * al / (1.0 - chondrite), metal=5450.0 * fe / chondrite)
end

"""
    heated_sphere(steps; shells=400, conductivity=bruggeman, dt_yr=SPHERE.dt_yr) -> NamedTuple

Temperature of a sphere of silicate, metal and pores with decay heat, by finite volumes in 1-D
with backward Euler steps.

# Arguments
- `steps`: Numbers of the steps to return, in rising order.
- `shells`: Number of shells of equal thickness.
- `conductivity`: Rule for the solid, a function of the 2 conductivities and the 2 shares.
- `dt_yr`: Time step [yr].

# Returns
- `NamedTuple`: radii of the shells `r` [m] and temperatures `T` [K], 1 column per entry of `steps`.
"""
function heated_sphere(steps; shells=400, conductivity=bruggeman, dt_yr=SPHERE.dt_yr)
    (; R, x, phi, k_water, C_water) = SPHERE
    dt = dt_yr * YEAR_S
    solid = conductivity((K_SILICATE, K_METAL), (1.0 - x, x))
    k = bruggeman((k_water, solid), (phi, 1.0 - phi))
    C = (1.0 - phi) * ((1.0 - x) * CP_SILICATE + x * CP_METAL) + phi * C_water
    dr = R / shells
    volume = [((i * dr)^3 - ((i - 1) * dr)^3) / 3.0 for i in 1:shells]
    link = [(i * dr)^2 * k / dr for i in 1:shells]
    link[end] *= 2.0
    diagonal = C .* volume ./ dt .+ link .+ [0.0; link[1:(end - 1)]]
    A = Tridiagonal(-link[1:(end - 1)], diagonal, -link[1:(end - 1)])
    T, out = fill(SPHERE.T, shells), Vector{Float64}[]
    for n in 1:maximum(steps)
        q = decay_heat(SPHERE.start_yr * YEAR_S + (n - 1) * dt, dt)
        H = (1.0 - phi) * ((1.0 - x) * q.silicate + x * q.metal)
        b = C .* volume ./ dt .* T .+ H .* volume
        b[end] += link[end] * SPHERE.T
        T = A \ b
        n in steps && push!(out, T)
    end
    return (; r=[(i - 0.5) * dr for i in 1:shells], T=reduce(hcat, out))
end

"""
    sphere_config(Nx; flow=false) -> SimulationConfig

The body of [`heated_sphere`](@ref) on a grid with `Nx` nodes per side, with constant conductivity
of silicate and water, and without reaction, fusion of ice or flow of water. The nodes outside the
body keep the surface temperature.
"""
function sphere_config(Nx; flow=false)
    cfg = metal_body_config(;
        x=SPHERE.x, flow, phi0=SPHERE.phi, T0=SPHERE.T, reaction=false, heating=true, Nx
    )
    three(rock, air) = typeof(cfg.materials.ksolidm)((rock, rock, air))
    center = SPHERE.box / 2.0
    return with_fields(
        cfg;
        grid=GridConfig(; Nx=Nx, Ny=Nx, xsize=SPHERE.box, ysize=SPHERE.box),
        geometry=with_fields(
            cfg.geometry; rplanet=SPHERE.R, rcrust=SPHERE.R, xcenter=center, ycenter=center
        ),
        thermodynamics=with_fields(
            cfg.thermodynamics;
            ice_latent_heat=false,
            surface_radiation=false,
            surface_temperature=:fixed,
        ),
        materials=with_fields(
            cfg.materials;
            ksolidm=three(K_SILICATE, K_SILICATE),
            kfluidm=three(SPHERE.k_water, SPHERE.k_water),
            rhocpsolidm=three(CP_SILICATE, 3.0e6),
            rhocpfluidm=three(SPHERE.C_water, 3.0e6),
            etasolidm=three(1.0e25, 1.0e22),
            etasolidmm=three(1.0e25, 1.0e22),
        ),
        time=with_fields(
            cfg.time;
            start_time=SPHERE.start_yr,
            dt_initial=SPHERE.dt_yr,
            dt_longest=SPHERE.dt_yr,
            DTmax=1.0e3,
        ),
        disk=DiskConfig(;
            enabled=true, model=:fixed, t_ambient=SPHERE.T, dispersal_active=false
        ),
    )
end

"""
    run_sphere(Nx, steps) -> NamedTuple

Temperature on the grid nodes of the rock after the steps with the numbers `steps`.

# Arguments
- `Nx`: Nodes per side.
- `steps`: Numbers of the steps to return, in rising order.

# Returns
- `NamedTuple`: radii `r` [m] and temperatures `T` [K], 1 column per entry of `steps`.
"""
function run_sphere(Nx, steps)
    s = body_state(sphere_config(Nx))
    (; coords) = s
    radius = [
        hypot(x - coords.xcenter, y - coords.ycenter) for y in coords.yp, x in coords.xp
    ]
    rock = findall(<=(SPHERE.R), radius)
    order = sortperm(radius[rock])
    out = Vector{Float64}[]
    for n in 1:maximum(steps)
        body_step!(s, SPHERE.dt_yr * YEAR_S)
        isapprox(s.state.dt, SPHERE.dt_yr * YEAR_S; rtol=1.0e-12) ||
            error("the step $n was cut to $(s.state.dt) s")
        n in steps && push!(out, s.state.grids.tk2[rock][order])
    end
    return (; r=radius[rock][order], T=reduce(hcat, out))
end

"""
    on_radii(sphere, r) -> Matrix{Float64}

Temperatures [K] of [`heated_sphere`](@ref) at the radii `r` [m], with linear interpolation between
the shells, the central value inside the first shell and the surface temperature at the surface.
"""
function on_radii(sphere, r)
    radii = [0.0; sphere.r; SPHERE.R]
    T = vcat(sphere.T[1:1, :], sphere.T, fill(SPHERE.T, 1, size(sphere.T, 2)))
    k = clamp.(searchsortedlast.(Ref(radii), r), 1, length(radii) - 1)
    w = (r .- radii[k]) ./ (radii[k .+ 1] .- radii[k])
    return (1.0 .- w) .* T[k, :] .+ w .* T[k .+ 1, :]
end

"""
    melting_metal(; dt_yr=200.0, steps=120, T0=1190.0) -> NamedTuple

Heat a body through the melting range of its metal, without conduction or flow.

# Arguments
- `dt_yr`: Time step [yr].
- `steps`: Number of steps.
- `T0`: Start temperature [K].

# Returns
- `NamedTuple`: temperature `T` [K] of a marker near the centre and the heat `Q` that the decay
  gave to 1 m^3 of rock with its pores [J/m^3], both from the start on.
"""
function melting_metal(; dt_yr=200.0, steps=120, T0=1190.0)
    cfg = metal_body_config(;
        x=0.2, flow=true, phi0=0.2, T0, reaction=false, heating=true, dt_yr, ratio_al=2.0e-4
    )
    nothing_conducts = typeof(cfg.materials.ksolidm)((1.0e-9, 1.0e-9, 1.0e-9))
    cfg = with_fields(
        cfg;
        coreformation=with_fields(
            cfg.coreformation; k_metal=1.0e-9, k_metal_ref=1.0e-60, T_eutectic=1213.0
        ),
        materials=with_fields(
            cfg.materials; ksolidm=nothing_conducts, kfluidm=nothing_conducts
        ),
    )
    s = body_state(cfg)
    core = s.state.markers.core
    centre = hypot.(core.xm .- s.coords.xcenter, core.ym .- s.coords.ycenter)
    m = argmin(centre)
    T, Q = [core.tkm[m]], [0.0]
    for _ in 1:steps
        body_step!(s, dt_yr * YEAR_S)
        push!(T, core.tkm[m])
        push!(Q, Q[end] + core.hrtotalm[m] * s.state.dt)
    end
    return (; T, Q)
end

"""
    heat_of_rock(T; x=0.2, phi=0.2, T0=1190.0, latent=2.7e5) -> Float64

Heat [J/m^3] that rock without bound water takes from `T0` to `T` [K]: the heat capacity of its
parts, and the heat of fusion `latent` [J/kg] of its metal between 1213 and 1263 K.
"""
function heat_of_rock(T; x=0.2, phi=0.2, T0=1190.0, latent=2.7e5)
    solid = (1.0 - x) * CP_SILICATE + x * CP_METAL
    melted = clamp((T - 1213.0) / 50.0, 0.0, 1.0)
    fusion = x * RHO_METAL * latent * melted
    return (1.0 - phi) * (solid * (T - T0) + fusion) + phi * 1.0e6 * (T - T0)
end

"""
    heat_of_step_edges(T; x=0.2, phi=0.2, latent=2.7e5) -> Vector{Float64}

Heat [J/m^3] by which the temperatures `T` [K] of a run leave the curve of [`heat_of_rock`](@ref).

A step takes the heat capacity at its start. The step that reaches 1213 K therefore leaves out the
fusion between 1213 K and its end, and the step that passes 1263 K counts fusion up to its end.
"""
function heat_of_step_edges(T; x=0.2, phi=0.2, latent=2.7e5)
    past(limit) = begin
        k = findfirst(>(limit), T)
        [k !== nothing && n >= k ? T[k] - limit : 0.0 for n in eachindex(T)]
    end
    return (1.0 - phi) * x * RHO_METAL * latent / 50.0 .* (past(1213.0) .- past(1263.0))
end

"""
    falling_metal(; phi=(0.0, 0.3), steps=40, Nx=65, count_rock=false, half_markers=false) -> NamedTuple

Molten metal falls through a body with porosities between the 2 values of `phi`.

# Arguments
- `phi`: Lowest and highest porosity [-].
- `steps`: Number of steps of 5 x 10^9 s.
- `Nx`: Nodes per side.
- `count_rock`: Whether each marker brings the depth of its rock, or counts as a whole marker.
- `half_markers`: Whether every second rock marker is taken out.

# Returns
- `NamedTuple`: `heat` that the falling metal set free and its loss of potential energy `fall` [J],
  both for the density difference to the silicate; volume of the metal inside each of the radii
  `r` [m] at the start and at the end, `before` and `after` [m^3], and the share `moved` [-].
"""
function falling_metal(;
    phi=(0.0, 0.3), steps=40, Nx=65, count_rock=false, half_markers=false
)
    cfg = metal_body_config(; flow=true, X0=0.0, phi0=0.2, T0=1300.0, reaction=false, Nx)
    s = body_state(cfg)
    (; state, coords) = s
    core, metal, geo = state.markers.core, state.markers.groups.metal, cfg.geometry
    if half_markers
        out = findall(<(3), core.tm)[2:2:end]
        core.tm[out] .= 3
        core.v_metal_m[out] .= 0.0
        core.n_rock_m[out] .= 0.0
    end
    rock = findall(<(3), core.tm)
    core.phim[rock] .= phi[1] .+ (phi[2] - phi[1]) .* mod.(7 .* rock, 11) ./ 10
    core.n_rock_m[rock] .= 0.0
    Erebus.fill_rock_amounts!(
        core,
        coords;
        spherical_flow=true,
        xcenter=geo.xcenter,
        ycenter=geo.ycenter,
        Xfe_bulk=metal.Xfe_bulk,
    )
    metal.Xfem[rock] .= metal.Xfe_bulk[rock]
    r = hypot.(core.xm .- geo.xcenter, core.ym .- geo.ycenter)
    dry = core.n_rock_m .* V_DRY .+ core.v_metal_m
    depth = Erebus.dry_solid_depths(
        core, coords; spherical_metric=true, spherical_flow=true
    )
    core.phinewm .= core.phim
    rock_depth_m = if count_rock
        Erebus.rock_depths(core, coords; spherical_metric=true, spherical_flow=true)
    else
        nothing
    end
    drho, g, dt = cfg.coreformation.rho_metal - 3300.0, 0.01, 5.0e9
    energy() = sum(
        drho * g * r[m]^2 / (2.0 * geo.rplanet) * dry[m] * metal.Xfe_bulk[m] for m in rock
    )
    start, V0, Q, heat = energy(), dry .* metal.Xfe_bulk, zeros(coords.Ny1, coords.Nx1), 0.0
    for _ in 1:steps
        fill!(Q, 0.0)
        Erebus.apply_metal_segregation!(
            core.xm,
            core.ym,
            core.tm,
            core.tkm,
            core.phim,
            metal.Xfe_bulk,
            metal.Xfem,
            length(core.tm),
            dt,
            cfg.coreformation;
            coords,
            geo.xcenter,
            geo.ycenter,
            geo.rplanet,
            g_surf=g,
            rho_silicate=3300.0,
            Q_seg_grid=Q,
            sensible_heat_exchange=false,
            w3d_m=core.w3d_m,
            solid_depth_m=depth,
            rock_depth_m,
        )
        node = [
            2.0 * hypot(x - geo.xcenter, y - geo.ycenter) for y in coords.yp, x in coords.xp
        ]
        heat += sum(Q .* node) * coords.dx * coords.dy * dt
    end
    V1 = dry .* metal.Xfe_bulk
    radii = range(0.0, geo.rplanet; length=57)
    inside(V) = [sum(V[rock[r[rock] .<= R]]; init=0.0) for R in radii]
    return (;
        heat,
        fall=start - energy(),
        r=collect(radii),
        before=inside(V0),
        after=inside(V1),
        moved=sum(abs, V1 .- V0) / 2.0 / sum(V0),
    )
end

end # module
