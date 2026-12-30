"""
    PoreHeatValidation

Cases for ice and water in the pores whose conductivity and heat capacity depend on temperature.
The reference values of this file come from the IAPWS releases and not from `Erebus`.
"""
module PoreHeatValidation

using Erebus
using Erebus: PoreFilling
using LinearAlgebra: lu
using Logging: NullLogger, with_logger
using SparseArrays: sparse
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
Conductivity [W/(m K)] of saturated liquid water above 550 K [K => W/(m K)], from the same source.
"""
const HOT_WATER_K = (570.0 => 0.55738, 610.0 => 0.48836)

"""
Temperatures [K] between which the code takes water as linear.
"""
const WATER_BREAKS = [273.16; 280.0:10.0:620.0]

"""
    ice_conductivity_fits(T) -> NTuple{2,Float64}

Conductivity of ice [W/(m K)] at `T` [K] from 2 older fits, of Hobbs (1974) and Rabin (2000), as
given by Carnahan et al. (2021, supplement, Eqs. 1b and 1c). They bracket the measured values.
"""
ice_conductivity_fits(T) = (0.4685 + 488.12 / T, 2135.0 / T^1.235)

"""
    heat_by_quadrature(cp, T1, T2; breaks) -> Float64

Integral of `cp` from `T1` to `T2` with 3 Gauss points between each 2 of the temperatures `breaks` [K],
at which `cp` changes from 1 polynomial to the next. It is negative for `T2 < T1`.
"""
function heat_by_quadrature(cp, T1::Real, T2::Real; breaks)
    T2 < T1 && return -heat_by_quadrature(cp, T2, T1; breaks)
    T = sort([T1; filter(x -> T1 < x < T2, collect(breaks)); T2])
    x = sqrt(0.6)
    return sum(zip(T, T[2:end])) do (a, b)
        middle, half = (a + b) / 2, (b - a) / 2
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
- `steps`: Number of steps of the way up, and of the way down.
"""
function heating_cycle(; T_step::Real, salt::Real=0.0, Nx::Integer=5)
    dt_yr = 1.0e3
    cfg = box_config(;
        side=8.0e3, Nx, dt_yr, heating=false, pore_properties=:temperature, salt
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

# Mass of rock with 18.2 % of metal by mass per volume of its solid [kg/m^3]; silicate has 3300 and
# metal 5450 kg/m^3
const ROCK_DENSITY = 1.0 / (0.818 / 3300.0 + 0.182 / 5450.0)

"""
    decay_heat(t_yr) -> Float64

Heat of 26Al [W] per kg of rock at `t_yr` [yr] after the first solids: 1.9e23 atoms of Al per kg of
bulk rock, `26Al/27Al = 5e-5`, 5.047e-13 J per decay and a half-life of 717 000 yr of 3.154e7 s.
"""
function decay_heat(t_yr::Real)
    lifetime = 717_000.0 * 3.154e7 / log(2.0)
    return 1.9e23 * 5.0e-5 * 5.047e-13 / lifetime * exp(-t_yr * YEAR_S / lifetime)
end

# Start and width of the melting range [K]
_melting_range(filling::PoreFilling) = (filling.T_melt, filling.dT_ice)
_melting_range(::Tuple) = (273.0, 2.0)

"""
    sphere_1d(filling; porosity, radius, start_yr, years, shells=200, T_surface=170.0) -> NamedTuple

Temperature of a conducting sphere with pore ice, heated by 26Al, with a fixed surface temperature.

The model is not that of the 2-D code: it has 1 space dimension, takes explicit steps of the
enthalpy, and reads the temperature from a table of the enthalpy that sums the heat capacity in
steps of 0.02 K. Only the conductivity and the heat capacity at a temperature are the same functions.

# Arguments
- `filling`: Ice and water of the pores, or a `Tuple` of a constant heat capacity [J/(m^3 K)] and a
  constant conductivity [W/(m K)].
- `porosity`: Porosity [-].
- `radius`: Radius [m].
- `start_yr`, `years`: Start after the first solids, and length of the run [yr].
- `shells`: Number of shells of equal width.
- `T_surface`: Temperature of the surface and of the body at the start [K].

# Returns
- `t_yr`: Times since the start [yr], every 2000 yr.
- `centre`, `half`: Temperature [K] at the centre and at half the radius.
- `energy_error`: Heat of the body minus the decay heat and the heat through the surface, over the
  decay heat [-].
"""
function sphere_1d(
    filling;
    porosity::Real,
    radius::Real,
    start_yr::Real,
    years::Real,
    shells::Integer=200,
    T_surface::Real=170.0,
)
    phi = Float64(porosity)
    T_melt, dT_ice = _melting_range(filling)
    heat_capacity(T) = filling isa Tuple ? filling[1] : filling(T)
    conductivity(T) = filling isa Tuple ? filling[2] : Erebus.pore_conductivity(filling, T)
    # Enthalpy [J/m^3] and conductivity at T_first + (n - 1) step
    T_first, step = 160.0, 0.02
    T_table = T_first:step:1200.0
    capacity = [(1.0 - phi) * ROCK_HEAT_CAPACITY + phi * heat_capacity(T) for T in T_table]
    melted(T) = clamp((T - T_melt) / dT_ice, 0.0, 1.0)
    H_table = [0.0; cumsum((capacity[1:(end - 1)] .+ capacity[2:end]) .* (step / 2))]
    H_table .+= phi * ICE_HEAT .* melted.(T_table)
    k_table = [Erebus.ktotal(3.0, conductivity(T), phi) for T in T_table]
    read_table(table, x) = (n=floor(Int, x); table[n] + (x - n) * (table[n + 1] - table[n]))
    place(T) = (T - T_first) / step + 1.0

    dr = radius / shells
    volume = [((i * dr)^3 - ((i - 1) * dr)^3) / 3.0 for i in 1:shells]
    dt_max = 0.2 * dr^2 * minimum(capacity) / maximum(k_table)
    out_s = 2000.0 * YEAR_S
    substeps = ceil(Int, out_s / dt_max)
    dt = out_s / substeps
    T = fill(Float64(T_surface), shells)
    H = [read_table(H_table, place(x)) for x in T]
    H0, flux, k = copy(H), zeros(shells + 1), zeros(shells)
    centre, half = Float64[], Float64[]
    lost = given = 0.0
    n_out = round(Int, years / 2000.0)
    t = start_yr * YEAR_S
    for _ in 1:n_out
        for _ in 1:substeps
            k .= read_table.(Ref(k_table), place.(T))
            for i in 1:(shells - 1)
                k_face = 2.0 * k[i] * k[i + 1] / (k[i] + k[i + 1])
                flux[i + 1] = (i * dr)^2 * k_face * (T[i] - T[i + 1]) / dr
            end
            k_surface = read_table(k_table, place(T_surface))
            flux[end] = radius^2 * k_surface * (T[end] - T_surface) / (dr / 2)
            source = (1.0 - phi) * ROCK_DENSITY * decay_heat((t + dt / 2) / YEAR_S)
            for i in 1:shells
                H[i] += dt * (source + (flux[i] - flux[i + 1]) / volume[i])
                n = searchsortedlast(H_table, H[i])
                share = (H[i] - H_table[n]) / (H_table[n + 1] - H_table[n])
                T[i] = T_first + (n - 1 + share) * step
            end
            lost += dt * flux[end]
            given += dt * source * sum(volume)
            t += dt
        end
        push!(centre, T[1])
        push!(half, (T[shells ÷ 2] + T[shells ÷ 2 + 1]) / 2)
    end
    energy_error = (sum((H .- H0) .* volume) + lost - given) / given
    return (; t_yr=2000.0 .* (1:n_out), centre, half, energy_error, T)
end

"""
    sphere_2d(; Nx, porosity, start_yr, years, dt_yr, radius=50.0e3, pore_properties=:temperature)
        -> NamedTuple

Temperature of the sphere of [`sphere_1d`](@ref) from the 2-D code with `geometry.spherical_metric`.

Nothing flows and nothing reacts. The side of the box is 2.4 times the radius of the body.

# Arguments
- `Nx`: Number of basic nodes per side.
- `porosity`: Porosity [-].
- `start_yr`, `years`: Start after the first solids, and length of the run [yr].
- `dt_yr`: Time step [yr].
- `radius`: Radius of the body [m].
- `pore_properties`: `:temperature` or `:constant`.

# Returns
- `t_yr`: Times since the start [yr], after each step.
- `centre`: Mean temperature [K] of the rock within 1 cell of the centre.
- `half`: Mean temperature [K] of the rock between 0.48 and 0.52 of the radius.
"""
function sphere_2d(;
    Nx::Integer,
    porosity::Real,
    start_yr::Real,
    years::Real,
    dt_yr::Real,
    radius::Real=50.0e3,
    pore_properties::Symbol=:temperature,
)
    side = 2.4 * radius
    cfg = box_config(;
        side,
        Nx,
        dt_yr,
        radius,
        spherical=true,
        surface_temperature=:fixed,
        pore_properties,
        porosity,
        start_yr,
    )
    box = start_box(cfg; temperature=(x, y) -> 170.0)
    core, dx = box.state.markers.core, box.coords.dx
    t_yr, centre, half = Float64[], Float64[], Float64[]
    function shell_mean(r1, r2)
        sum_T = n = 0.0
        for m in eachindex(core.tm)
            core.tm[m] < 3 || continue
            r = hypot(core.xm[m] - side / 2, core.ym[m] - side / 2)
            r1 <= r < r2 && (sum_T += core.tkm[m]; n += 1.0)
        end
        return sum_T / n
    end
    for n in 1:round(Int, years / dt_yr)
        take_step!(box)
        push!(t_yr, n * dt_yr)
        push!(centre, shell_mean(0.0, dx))
        push!(half, shell_mean(0.48 * radius, 0.52 * radius))
    end
    return (; t_yr, centre, half)
end

"""
    melting_time(t_yr, T; T_end=275.0) -> Float64

Time [yr] at which `T` passes `T_end`, where the last ice melts, linear between 2 times.
"""
function melting_time(t_yr, T; T_end::Real=275.0)
    n = findfirst(>(T_end), T)
    (n === nothing || n == 1) && return NaN
    share = (T_end - T[n - 1]) / (T[n] - T[n - 1])
    return t_yr[n - 1] + share * (t_yr[n] - t_yr[n - 1])
end

const REACTION_METAL = 0.2             # volume of metal over the volume of the dry solid
const REACTION_HEAT = 40.0e3           # J per mol of bound water

"""
    reacting_sphere_1d(filling; radius=50.0e3, ice=0.25, porosity=reacting_porosity(ice),
        start_yr=2.5e6, years=6.5e6, shells=120, every=2000.0, breakdown=nothing, drain=false,
        contract=false) -> NamedTuple

Temperature of a conducting sphere with pore ice, metal and rock that binds water, with a fixed
surface at 170 K.

The model has 1 space dimension and takes explicit steps of the enthalpy, as [`sphere_1d`](@ref). Rock
binds water where all ice is melted, at the rate of `reaction.hydration_mode = 3`. The heat of the
reaction warms the rock at once, in substeps of at most 0.5 K. The shells keep their volume, unless
`contract` is set.

With `breakdown` the rock also releases its water, at the same rate, into the pores of its shell. Each
substep then solves the change of the wet share and of the temperature together.

# Arguments
- `filling`: Ice and water of the pores, or a `Tuple` of a constant heat capacity [J/(m^3 K)] and a
  constant conductivity [W/(m K)].
- `radius`: Radius [m].
- `ice`: Mass of ice over the mass of the body [-].
- `porosity`: Porosity at the start, full of ice [-].
- `start_yr`, `years`: Start after the first solids, and length of the run [yr].
- `shells`: Number of shells, with equal widths at the start.
- `every`: Time between 2 values of the results [yr].
- `breakdown`: Function that gives the temperature [K] at which half of the silicate holds water from
  the pressure of the rock [Pa]. With `nothing`, rock only binds water, with 667 K at all pressures.
- `drain`: Water that the rock releases leaves the body in place of the pores of its shell.
- `contract`: Each shell takes the volume of its rock, metal and water, which is smaller when the rock
  binds water. The surface temperature stays at `radius`, and the gap conducts as the outer shell does.
  The shell pressures and the weights for the mean wet fraction use the initial volumes.

# Returns
- `t_yr`: Times after the first solids [yr], a value `every` years.
- `peak`: Highest temperature [K] of the shells at these times.
- `share`: Share of the silicate that holds water at these times, by initial volume [-].
- `T_peak`, `t_peak`: Highest temperature [K] of the run and its time [yr].
- `bound`: Share of the silicate that holds water at the end, by initial volume [-].
- `water`: Water of the pores and of the rock at the end over the water at the start [-].
- `outer`: Radius of the outer shell at the end [m].
"""
function reacting_sphere_1d(
    filling;
    radius::Real=50.0e3,
    ice::Real=0.25,
    porosity::Real=reacting_porosity(ice),
    start_yr::Real=2.5e6,
    years::Real=6.5e6,
    shells::Integer=120,
    every::Real=2000.0,
    breakdown=nothing,
    drain::Bool=false,
    contract::Bool=false,
)
    phi = Float64(porosity)
    # Volumes of 1 mol of dry and of wet silicate [m^3], and silicate [mol] and metal per volume
    dry, wet, molar_water = 0.120 / 3300.0, 0.138015 / 2600.0, 0.018015
    silicate = (1.0 - phi) * (1.0 - REACTION_METAL) / dry
    metal = (1.0 - phi) * REACTION_METAL
    solid(X) = silicate * ((1.0 - X) * dry + X * wet)
    solid_capacity(X) = solid(X) * ROCK_HEAT_CAPACITY + metal * 4.0e6
    # Tables of the pores at T_first + (n - 1) step: heat [J/m^3] and conductivity
    T_first, step = 160.0, 0.05
    T_table = T_first:step:1500.0
    capacity = [filling isa Tuple ? filling[1] : filling(T) for T in T_table]
    k_pores = [
        filling isa Tuple ? filling[2] : Erebus.pore_conductivity(filling, T) for
        T in T_table
    ]
    h_table = [0.0; cumsum((capacity[1:(end - 1)] .+ capacity[2:end]) .* (step / 2))]
    T_melt, dT_ice = _melting_range(filling)
    T_wet = T_melt + dT_ice
    h_table .+= ICE_HEAT .* clamp.((T_table .- T_melt) ./ dT_ice, 0.0, 1.0)
    read_table(table, T) = begin
        x = (T - T_first) / step + 1.0
        n = floor(Int, x)
        table[n] + (x - n) * (table[n + 1] - table[n])
    end
    heat(T, X, w) = solid_capacity(X) * (T - T_first) + w * read_table(h_table, T)
    # Temperature of a shell from its heat, from the table interval of the last temperature
    function temperature(H, X, w, T)
        at(n) = solid_capacity(X) * (n - 1) * step + w * h_table[n]
        n = floor(Int, (T - T_first) / step) + 1
        while at(n) > H
            n -= 1
        end
        while at(n + 1) <= H
            n += 1
        end
        return T_first + (n - 1 + (H - at(n)) / (at(n + 1) - at(n))) * step
    end
    # Heat of the silicate (all 26Al) and of the metal (60Fe) per volume [W/m^3]
    function source(t)
        iron = 1.957e24 * 1.15e-8 * 4.34e-13 / (8.26348e13 / log(2.0))
        iron *= exp(-t * YEAR_S * log(2.0) / 8.26348e13)
        return silicate * 0.120 * decay_heat(t) / 0.818 + metal * 5450.0 * iron / 0.182
    end
    # Binds water for `time` [s]: the logit of X moves towards its equilibrium value
    function react(T, X, w, time)
        while time > 0.0 && T >= T_wet && w * 1000.0 > 1.0e-6
            pores = w / (w + solid(X) + metal)
            rate = 2.0e-11 * exp(-63.8e3 / 8.314 * (1.0 / T - 1.0 / 293.0))
            full = 4.60517 / (max(pores, 1.0e-4) * rate)
            logit = log(max(X, 1.0e-4) / (1.0 - min(X, 0.9999)))
            goal = clamp(4.0 * (2000.0 / 3.0 - T) / 10.0, -500.0, 500.0)
            h = min(time, 0.05 * full)
            X_new = 1.0 / (1.0 + exp(-(logit + (goal - logit) * h / full)))
            X_new = min(X_new, 0.9999, X + 1000.0 * w / (silicate * molar_water))
            n = round(Int, (T - T_first) / step) + 1
            C = solid_capacity(X) + w * capacity[n]
            dX = min(X_new - X, 0.5 * C / (REACTION_HEAT * silicate))
            dX > 1.0e-10 || break
            h *= dX / (X_new - X)
            T += dX * REACTION_HEAT * silicate / C
            X += dX
            w -= dX * silicate * molar_water / 1000.0
            time -= h
        end
        return T, X, max(w, 0.0)
    end
    # Moves X for `time` [s] towards its equilibrium with the breakdown temperature `T_half`
    function settle(T, X, w, time, T_half)
        while time > 0.0 && T >= T_wet
            T0, X0 = T, X
            pores = w / (w + solid(X0) + metal)
            rate = 2.0e-11 * exp(-63.8e3 / 8.314 * (1.0 / T0 - 1.0 / 293.0))
            full = 4.60517 / (max(pores, 1.0e-4) * rate)
            logit = log(clamp(X0, 1.0e-4, 0.9999) / (1.0 - clamp(X0, 1.0e-4, 0.9999)))
            goal(at) = clamp(4.0 * (T_half - at) / 10.0, -500.0, 500.0)
            h = full > time ? min(time, 0.1 * full) : time
            part = min(h / full, 1.0)
            n = round(Int, (T0 - T_first) / step) + 1
            warming = REACTION_HEAT * silicate / (solid_capacity(X0) + w * capacity[n])
            # Excess of the rate law over the change dX, at the temperature after the change
            function excess(dX)
                aim = logit + (goal(T0 + dX * warming) - logit) * part
                return 1.0 / (1.0 + exp(-aim)) - X0 - dX
            end
            most = max(min(0.9999 - X0, 1000.0 * w / (silicate * molar_water)), 0.0)
            low, high = goal(T0) > logit ? (0.0, most) : (min(1.0e-4 - X0, 0.0), 0.0)
            for _ in 1:40
                middle = (low + high) / 2
                excess(middle) > 0.0 ? (low = middle) : (high = middle)
            end
            dX = (low + high) / 2
            abs(dX) > 1.0e-10 || break
            largest = 0.5 / warming
            if abs(dX) > largest
                h *= largest / abs(dX)
                dX = copysign(largest, dX)
            end
            T += dX * warming
            X += dX
            drain && dX < 0.0 || (w = max(w - dX * silicate * molar_water / 1000.0, 0.0))
            time -= h
        end
        return T, X, w
    end

    dr = radius / shells
    volume = [((i * dr)^3 - ((i - 1) * dr)^3) / 3.0 for i in 1:shells]
    # Wet silicate takes more volume, so the share of the metal in the solid falls
    k_solid(X) = Erebus.ktotal(3.0, 40.0, metal / (solid(X) + metal))
    k_shell(T, X, w) =
        Erebus.ktotal(k_solid(X), read_table(k_pores, T), w / (w + solid(X) + metal))
    # Pressure at the middle of each shell, for solid metal and the density of the start
    density = silicate * 0.120 + metal * 5700.0 + 1000.0 * phi
    overburden(i) = 2.0 / 3.0 * pi * Erebus.G * density^2 * (radius^2 - ((i - 0.5) * dr)^2)
    pressure(i) = 1000.0 + overburden(i)
    T_half = breakdown === nothing ? nothing : [breakdown(pressure(i)) for i in 1:shells]
    T, X, w = fill(170.0, shells), zeros(shells), fill(phi, shells)
    H, flux, k = heat.(T, X, w), zeros(shells + 1), zeros(shells)
    edge = collect(range(0.0, Float64(radius); length=shells + 1))
    width = diff(edge)
    t_yr, peak, share = Float64[], Float64[], Float64[]
    t = Float64(start_yr)
    while t < start_yr + years - 1.0
        t_out = t + every
        while t < t_out - 1.0e-6
            k .= k_shell.(T, X, w)
            C = minimum(solid_capacity.(X) .+ w .* minimum(capacity))
            dt_yr = min(t_out - t, 0.2 * dr^2 * C / maximum(k) / YEAR_S)
            dt = dt_yr * YEAR_S
            for i in 1:(shells - 1)
                resistance = (width[i] / k[i] + width[i + 1] / k[i + 1]) / 2
                flux[i + 1] = edge[i + 1]^2 * (T[i] - T[i + 1]) / resistance
            end
            gap = radius - edge[end]
            flux[end] =
                edge[end] * radius * k[end] * (T[end] - 170.0) / (width[end] / 2 + gap)
            given = source(t + dt_yr / 2)
            for i in 1:shells
                H[i] += dt * (given + (flux[i] - flux[i + 1]) / volume[i])
                T[i] = temperature(H[i], X[i], w[i], T[i])
                T[i] >= T_wet || continue
                T[i], X[i], w[i] = if T_half === nothing
                    react(T[i], X[i], w[i], dt)
                else
                    settle(T[i], X[i], w[i], dt, T_half[i])
                end
                H[i] = heat(T[i], X[i], w[i])
            end
            if contract
                edge[2:end] .= cbrt.(3.0 .* cumsum(volume .* (w .+ solid.(X) .+ metal)))
                width .= diff(edge)
            end
            t += dt_yr
        end
        push!(t_yr, t)
        push!(peak, maximum(T))
        push!(share, sum(X .* volume) / sum(volume))
    end
    T_peak, n = findmax(peak)
    held = 1000.0 .* w .+ X .* silicate .* molar_water
    water = sum(held .* volume) / (1000.0 * phi * sum(volume))
    bound, outer = last(share), last(edge)
    return (; t_yr, peak, share, T_peak, t_peak=t_yr[n], bound, water, outer)
end

"Porosity of rock with 20 vol% of metal in its dry solid whose pores hold the mass share `ice`"
function reacting_porosity(ice::Real)
    rock = (1.0 - REACTION_METAL) * 3300.0 + REACTION_METAL * 5700.0
    return ice * rock / (ice * rock + (1.0 - ice) * 1000.0)
end

"""
    reacting_sphere_config(; Nx, pore_properties, years=6.5e6, ice=0.25) -> SimulationConfig

Configuration of the body of [`reacting_sphere_1d`](@ref) with a radius of 50 km, for a full run.

Water does not flow: the rock is stiff, strong and almost impermeable. The minerals do not press on
the pores as they grow (`reaction.fluid_overpressure_coupling = false`), because the model with 1
dimension has no stress. The value `true` adds the work of deformation, and the rock gets 8 to 9 K
hotter (33 and 65 nodes); the model with 1 dimension cannot check this heat.

# Arguments
- `Nx`: Number of basic nodes per side.
- `pore_properties`: `:temperature` or `:constant`.
- `years`: Length of the run [yr].
- `ice`: Mass of ice over the mass of the body [-].
"""
function reacting_sphere_config(;
    Nx::Integer, pore_properties::Symbol, years::Real=6.5e6, ice::Real=0.25
)
    strong = fill(1.0e15, 3)
    settings = Dict{String,Any}(
        "grid.Nx" => Nx,
        "grid.Ny" => Nx,
        "solver.randomize_composition" => false,
        "geometry.spherical_metric" => true,
        "geometry.spherical_flow" => true,
        "time.start_time" => 2.5e6,
        "time.endtime" => 2.5e6 + years,
        "time.dt_initial" => 1000.0,
        "time.dt_longest" => 5000.0,
        "time.n_steps" => 10^6,
        "thermodynamics.surface_temperature" => "fixed",
        "thermodynamics.phim0" => reacting_porosity(ice),
        "thermodynamics.hr_fe" => true,
        "thermodynamics.ice_latent_heat" => true,
        "thermodynamics.thermal_buoyancy" => false,
        "thermodynamics.pore_properties" => String(pore_properties),
        "coreformation.Xfe_bulk" => REACTION_METAL,
        "coreformation.k_metal" => 40.0,
        "coreformation.rho_metal" => 5450.0,
        "poroelasticity.hydrofracture" => false,
        "materials.kphim0" => fill(1.0e-30, 3),
        "materials.cohessolidm" => strong,
        "materials.tenssolidm" => strong,
        "reaction.equilibrium_mode" => "univariant",
        "reaction.delta_H" => REACTION_HEAT,
        "reaction.delta_S" => 60.0,
        "reaction.hydration_mode" => 3,
        "reaction.dehydration_mode" => 2,
        "reaction.fluid_overpressure_coupling" => false,
        "output.savematstep" => 10^7,
        "output.visstep" => 10^7,
        "output.mode" => "telemetry",
    )
    file = joinpath(@__DIR__, "..", "configs", "hydrothermal_reaction_on_32.toml")
    return override_config(load_config(file), settings)
end

"""
    reacting_sphere_2d(; Nx, pore_properties, years=6.5e6) -> NamedTuple

Run the body of [`reacting_sphere_config`](@ref) with all parts of the time loop.

# Arguments
- `Nx`, `pore_properties`, `years`: see [`reacting_sphere_config`](@ref)

# Returns
- `t_yr`, `peak`: Time after the first solids [yr] and highest temperature [K] of each step.
- `T_peak`, `t_peak`: Highest temperature [K] of the run and its time [yr].
- `bound`: Share of the silicate that holds water at the end, mean over the volume of the sphere [-].
- `steps`: Number of time steps.
- `wall`: Wall time of the run [s].
"""
function reacting_sphere_2d(; Nx::Integer, pore_properties::Symbol, years::Real=6.5e6)
    cfg = reacting_sphere_config(; Nx, pore_properties, years)
    return mktempdir() do dir
        run() = redirect_stderr(devnull) do
            return Erebus.simulation_loop(cfg; output_path=dir)
        end
        wall = @elapsed state = with_logger(run, NullLogger())
        rows = split.(readlines(joinpath(dir, "telemetry.csv")), ',')
        column(name) = parse.(Float64, getindex.(rows[2:end], findfirst(==(name), rows[1])))
        t_yr, peak = 1.0e6 .* column("time_Ma"), column("T_peak")
        T_peak, n = findmax(peak)
        core = state.markers.core
        rock = findall(<(3), core.tm)
        bound = sum(core.w3d_m[rock] .* core.XWsolidm[rock]) / sum(core.w3d_m[rock])
        return (; t_yr, peak, T_peak, t_peak=t_yr[n], bound, steps=state.timestep, wall)
    end
end

const ONSET_SIDE = 2.0e3       # m
const ONSET_DT = 5.0           # K between the top and the bottom
const ONSET_T = 300.0          # K, mean temperature

"""
    onset_scales(; porosity=0.2) -> NamedTuple

Values of wet rock at `ONSET_T`: conductivity `k` [W/(m K)] and heat capacity `C` [J/(m^3 K)] of the
rock with its water, heat capacity `Cf` [J/(m^3 K)] of the water, and the time `H^2 C / k` [s] in which
heat crosses the square. The values of the water are those of [`WATER`](@ref) with 1000 kg/m^3.
"""
function onset_scales(; porosity::Real=0.2)
    water = argmin(w -> abs(w.T - ONSET_T), WATER)
    Cf = 1000.0 * water.cp
    C = (1.0 - porosity) * ROCK_HEAT_CAPACITY + porosity * Cf
    k = Erebus.ktotal(3.0, water.k, porosity)
    return (; k, C, Cf, time=ONSET_SIDE^2 * C / k)
end

# Stream function of the flow in a closed square: `D2 psi = drive dT/dx`, 0 on the walls, at the
# corners between the cells. The matrix is that of 5 points.
function _stream_matrix(n::Int, h::Float64)
    id(i, j) = (j - 1) * (n - 1) + i
    I, J, V = Int[], Int[], Float64[]
    for j in 1:(n - 1), i in 1:(n - 1)
        for (di, dj, v) in
            ((0, 0, -4.0), (1, 0, 1.0), (-1, 0, 1.0), (0, 1, 1.0), (0, -1, 1.0))
            (1 <= i + di < n && 1 <= j + dj < n) || continue
            push!(I, id(i, j))
            push!(J, id(i + di, j + dj))
            push!(V, v / h^2)
        end
    end
    return lu(sparse(I, J, V))
end

"""
    onset_of_flow(; rayleigh, cells=32, steps=160, step=0.0025, porosity=0.2) -> NamedTuple

Speed of the water in a closed square of wet rock that is `ONSET_DT` warmer at its bottom.

The flow solve of `Erebus` holds the pressure at the edges of its box, so this case solves the flow in
the closed square itself. The heat that the water brings, the conductivity and the heat capacity of the
pores and the thermal solve are those of `Erebus`.

The run starts with 1 roll of 0.01 K. Below the Rayleigh number `4 pi^2` (Lapwood, 1948) the roll
decays, above it grows. A roll as wide as high changes as `exp(s t)` with
`s = (rayleigh - 4 pi^2) k / (2 C H^2)`.

# Arguments
- `rayleigh`: Rayleigh number `rho g alpha dT Cf K H / (eta k)`, with the permeability `K` and the values
  of [`onset_scales`](@ref).
- `cells`: Number of cells per side.
- `steps`, `step`: Number of time steps, and their length over the time in which heat crosses the
  square.
- `porosity`: Porosity [-].

# Returns
- `time`: Time after each step over the time in which heat crosses the square [-].
- `speed`: Largest Darcy flux at the start of each step [m/s].
- `rate`, `rate_exact`: `s` over the last half of the run and from the formula, times that time [-].
"""
function onset_of_flow(;
    rayleigh::Real,
    cells::Integer=32,
    steps::Integer=160,
    step::Real=0.0025,
    porosity::Real=0.2,
)
    n, H = Int(cells), ONSET_SIDE
    h = H / n
    scales = onset_scales(; porosity)
    dt = step * scales.time
    # 1 row of cells above and below the square holds the temperature of the wall
    coords = GridCoordinates(n + 1, n + 3; xsize=H, ysize=H + 2.0 * h)
    shape = (coords.Ny1, coords.Nx1)
    filling = PoreFilling(273.0, 2.0, 1000.0, 1000.0)
    y(i) = coords.yp[i] - h
    T_top, T_bottom = ONSET_T - ONSET_DT / 2, ONSET_T + ONSET_DT / 2
    T = [
        if i <= 2
            T_top
        elseif i >= n + 3
            T_bottom
        else
            T_top + ONSET_DT * y(i) / H + 0.01 * cospi(coords.xp[j] / H) * sinpi(y(i) / H)
        end for i in 1:shape[1], j in 1:shape[2]
    ]
    fixed = [i == 2 || i == n + 3 for i in 1:shape[1], j in 1:shape[2]]
    # Upward Darcy flux of water that is 1 K warmer than the water around it [m/(s K)]
    drive = rayleigh * scales.k / (scales.Cf * H * ONSET_DT)
    laplace = _stream_matrix(n, h)
    qx, qy, Q, KX, KY, RHOCP = (zeros(shape) for _ in 1:6)
    none = zeros(shape)
    speed = Float64[]
    capacity(T) = (1.0 - porosity) * ROCK_HEAT_CAPACITY + porosity * filling(T)
    conductivity(T) = Erebus.ktotal(3.0, Erebus.pore_conductivity(filling, T), porosity)
    for _ in 1:steps
        # Corner (i, j) of the square lies between the rows i + 2, i + 3 and the columns j + 1, j + 2
        rhs = [
            drive *
            (T[i + 2, j + 2] + T[i + 3, j + 2] - T[i + 2, j + 1] - T[i + 3, j + 1]) /
            (2.0 * h) for i in 1:(n - 1), j in 1:(n - 1)
        ]
        psi = zeros(n + 1, n + 1)
        psi[2:n, 2:n] .= reshape(laplace \ vec(rhs), n - 1, n - 1)
        # qx = d psi / dy, qy = - d psi / dx (y points down), without divergence in each cell
        for j in 1:(n + 1), i in 1:n
            qx[i + 2, j] = (psi[i + 1, j] - psi[i, j]) / h
        end
        for j in 1:n, i in 1:(n + 1)
            qy[i + 1, j + 1] = -(psi[i, j + 1] - psi[i, j]) / h
        end
        push!(speed, max(maximum(abs, qx), maximum(abs, qy)))
        k = conductivity.(T)
        for j in 1:shape[2], i in 1:shape[1]
            j < shape[2] && (KX[i, j] = (k[i, j] + k[i, j + 1]) / 2.0)
            # The wall is half a cell from the first row, so its face conducts 2 times as well
            wall = i == 2 || i == n + 2
            i < shape[1] && (KY[i, j] = (wall ? 2.0 : 1.0) * (k[i, j] + k[i + 1, j]) / 2.0)
        end
        RHOCP .= capacity.(T)
        compute_fluid_advection_heat!(Q, T, qx, qy, filling; coords)
        rhs_T = zeros(length(T))
        LT = Erebus.assemble_thermal_lse!(
            T, RHOCP, KX, KY, none, none, none, none, rhs_T, dt; coords, Q_fluid=Q, fixed
        )
        T = reshape(LT.cscmatrix \ rhs_T, shape)
    end
    half = steps ÷ 2
    rate = log(speed[end] / speed[half]) / ((steps - half) * step)
    return (;
        time=step .* (0:(steps - 1)), speed, rate, rate_exact=(rayleigh - 4.0 * pi^2) / 2.0
    )
end

end # module
