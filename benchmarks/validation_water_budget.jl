"""
    WaterBudgetValidation

Runs that sum the water of the rock (bound in hydrated silicate and free in the pores) and the
water that the surface vents remove, from the saved outputs of the simulation loop.
"""
module WaterBudgetValidation

using Erebus
using JLD2
using Logging
using StaticArrays

# Molar masses [kg/mol] and densities [kg/m^3] of dry silicate, hydrated silicate and water
const M_DRY = 0.120
const M_WATER = 2.0 * 0.001008 + 0.015999
const V_DRY = M_DRY / 3300.0
const V_HYDRATED = (M_DRY + M_WATER) / 2600.0
const V_WATER = M_WATER / 1000.0
const YEAR_S = 3.15576e7

# Limits of the water budget at the end of a run [-]
const REMAINDER_LIMIT = 1.0e-12
const REMAINDER_LIMIT_PER_STEP = 1.0e-16
const COUNTED_LIMIT = 1.0e-3

"""
    solid_volume(X) -> Float64

Molar volume of the solid [m^3 per mol silicate] at the molar fraction `X` [-] of hydrated silicate.
"""
solid_volume(X) = (1.0 - X) * V_DRY + X * V_HYDRATED

"""
    water_ratio(X, phi) -> Float64

Moles of bound and pore water per mole of silicate, at the molar fraction `X` [-] of hydrated
silicate and the porosity `phi` [-].
"""
water_ratio(X, phi) = X + phi / (1.0 - phi) * solid_volume(X) / V_WATER

"""
    small_body_config(; kwargs...) -> SimulationConfig

Configuration of a rock body of 7 km radius in sticky air, without yielding or metal.

Rock next to air passes no pore water (air permeability 1e-30 m^2), so the vents are the only exit.

# Arguments
- `X0`: Start molar fraction of hydrated silicate [-].
- `phi0`: Start porosity [-].
- `T0`: Start temperature [K].
- `k_rock`: Rock permeability at the reference porosity [m^2]; 1e-30 closes every cell.
- `venting`, `reaction`, `heating`: Switches for the surface vents, the reaction and 26Al heating.
- `beta_solid`, `beta_fluid`: Compressibilities of solid and water [1/Pa].
- `ratio_al`: Start 26Al/27Al ratio [-].
- `t_react`: Reaction time in both directions [s].
- `dt_yr`: Longest time step [yr].
- `n_steps`: Number of steps.
- `Nx`: Number of basic nodes per side.
- `spherical`: Spherical face weights of the flow, else planar flow.
- `surface_temperature`: Rule at the surface; `:insulated` lets no heat out through the surface.

# Returns
- `SimulationConfig`: Configuration that saves an output and a telemetry row at each step.
"""
function small_body_config(;
    X0=0.0,
    phi0=0.2,
    T0=300.0,
    k_rock=1.0e-30,
    venting=false,
    reaction=true,
    heating=false,
    beta_solid=2.5e-11,
    beta_fluid=4.0e-10,
    ratio_al=5.0e-5,
    t_react=1.0e11,
    dt_yr=1000.0,
    n_steps=5,
    Nx=11,
    spherical=true,
    surface_temperature=:insulated,
)
    side = 20_000.0
    eta = SVector(1.0e17, 1.0e17, 1.0e16)
    strength = SVector(1.0e12, 1.0e12, 1.0e12)
    return SimulationConfig(;
        grid=GridConfig(; Nx=Nx, Ny=Nx, xsize=side, ysize=side),
        geometry=GeometryConfig(;
            spherical_metric=spherical,
            spherical_flow=spherical,
            rplanet=7_000.0,
            rcrust=7_000.0,
            xcenter=side / 2,
            ycenter=side / 2,
        ),
        solver=SolverConfig(; randomize_composition=false, seed=42),
        thermodynamics=ThermalConfig(;
            hr_al=heating,
            hr_fe=false,
            ratio_al=ratio_al,
            phim0=phi0,
            thermal_buoyancy=false,
            surface_temperature=surface_temperature,
        ),
        poroelasticity=PoroelasticConfig(; betasolid=beta_solid, betafluid=beta_fluid),
        materials=MaterialConfig(;
            tkm0=SVector(T0, T0, T0),
            XWsolidm_init=SVector(X0, X0, 0.0),
            kphim0=SVector(k_rock, k_rock, 1.0e-30),
            etasolidm=eta,
            etasolidmm=eta,
            cohessolidm=strength,
            tenssolidm=strength,
        ),
        reaction=ReactionConfig(;
            active=reaction,
            hydration_mode=9,
            dehydration_mode=9,
            dtreaction_hydration=t_react,
            dtreaction_dehydration=t_react,
        ),
        venting=VentingConfig(; active=venting, ice_sealing=false),
        time=TimeConfig(;
            start_time=0.5e6, dt_initial=dt_yr, dt_longest=dt_yr, n_steps=n_steps
        ),
        output=OutputConfig(; savematstep=1, save_final=false, mode=:both),
    )
end

"""
    heated_body_config() -> SimulationConfig

The body of [`small_body_config`](@ref) made of hydrated rock at 655 K, with vents and strong 26Al
heating: it passes the breakdown temperature of 667 K and frees nearly all of its bound water.
"""
function heated_body_config()
    return small_body_config(;
        X0=0.95,
        phi0=0.01,
        T0=655.0,
        k_rock=1.0e-16,
        venting=true,
        heating=true,
        ratio_al=2.0e-4,
        t_react=1.0e12,
        n_steps=150,
        Nx=9,
    )
end

"""
    long_body_config(; Nx=65, tensile=5.0e4, coupling=true, n_steps=50_000, out_dir="output")
        -> SimulationConfig

Configuration of a dry rock body of 50 km radius with 20 % ice-filled pores, heated by 26Al and
60Fe from 1.5 Myr on: the ice melts, the rock takes up the water and frees it again near 667 K.
No heat leaves through the surface; the vented water carries its latent heat away.

# Arguments
- `Nx`: Number of basic nodes per side.
- `tensile`: Tensile strength of the rock [Pa].
- `coupling`: Water of the reaction in the pressure equation (`fluid_overpressure_coupling`).
- `n_steps`: Largest number of steps.
- `out_dir`: Directory of the outputs (each 25 steps) and of the telemetry (each step).

# Returns
- `SimulationConfig`: The run configuration.
"""
function long_body_config(;
    Nx=65, tensile=5.0e4, coupling=true, n_steps=50_000, out_dir="output"
)
    return SimulationConfig(;
        grid=GridConfig(; Nx=Nx, Ny=Nx),
        time=TimeConfig(;
            start_time=1.5e6,
            endtime=8.0e6,
            dt_initial=3168.80878,
            dt_longest=25_000.0,
            dxymax_air=0.25,
            n_steps=n_steps,
        ),
        solver=SolverConfig(;
            max_thermochemical_iterations=200,
            direct_solver=:mkl_pardiso,
            pardiso_nthreads=1,
            darcy_elimination=true,
            stokes_skip_active=true,
        ),
        thermodynamics=ThermalConfig(; hr_fe=true, surface_temperature=:insulated),
        poroelasticity=PoroelasticConfig(; hydrofracture=true),
        materials=MaterialConfig(;
            tenssolidm=SVector(tensile, tensile, 1.0e8),
            XWsolidm_init=SVector(0.0, 0.0, 0.0),
        ),
        reaction=ReactionConfig(; fluid_overpressure_coupling=coupling),
        venting=VentingConfig(; active=true, ice_sealing=true),
        output=OutputConfig(;
            output_dir=out_dir, savematstep=25, mode=:both, track_water_rock_ratio=true
        ),
    )
end

"""
    saved_water_budget(output) -> Union{Nothing,NamedTuple}

Read the water sums from a saved state.

# Arguments
- `output`: dictionary of the saved fields

# Returns
- A named tuple of water masses [kg], or [kg/m] for planar flow.
  Returns `nothing` if the state has no water budget.
"""
function saved_water_budget(output)
    acc = get(output, "accumulators", nothing)
    return hasproperty(acc, :water_budget) ? acc.water_budget : nothing
end

"""
    water_budget_of_outputs(dir; spherical=true, r_inner=2.0e3) -> Vector{NamedTuple}

Water of the rock markers in each saved output of `dir`, in the order of the steps.

A marker keeps its amount of silicate. It comes from the output (`n_rock_m`) where the output
holds it, else from the first output; a marker that joins later then counts with 0.
The pores of rock with metal lie between silicate and metal (`v_metal_m`).

# Arguments
- `dir`: Directory of the outputs.
- `spherical`: `true` for a run with spherical flow. With planar flow all masses and amounts are
  per metre of depth.
- `r_inner`: Radius of the inner part of the body [m].

# Returns
- One tuple per output: `step`, `time_yr`, `water` (bound and pore water of the rock [kg]),
  `ratio_inner` (moles of this water per mole of silicate within `r_inner` of the centre [-]),
  `vented` (pore water that the vents removed since the start [kg]), `rock` (silicate [mol]),
  `X_mean` (mean molar fraction of hydrated silicate [-]), `T_max` [K], `phi_min` and
  `phi_max` [-], and `budget` (water sums of the run, or `nothing` in an output without them).

# Raises
- `ArgumentError`: If `dir` holds no output.
- `FieldError`: If an output of a run with planar flow holds no water sums.
"""
function water_budget_of_outputs(
    dir::AbstractString; spherical::Bool=true, r_inner::Real=2.0e3
)
    files = filter(f -> occursin(r"output_\d+\.jld2$", f), readdir(dir; join=true))
    isempty(files) && throw(ArgumentError("no output_*.jld2 file in $dir"))
    # By number: the name of step 100000 comes before that of step 99999
    sort!(files; by=f -> parse(Int, match(r"output_(\d+)\.jld2$", f)[1]))
    n_start = Float64[]
    return map(files) do file
        s = load(file)
        rock = findall(<(3), s["tm"])
        X, phi, ring = s["XWsolidm"], s["phim"], s["w3d_m"]
        if isempty(n_start)
            area = s["dxm"] * s["dym"]
            n_start = map(eachindex(X)) do m
                s["tm"][m] < 3 || return 0.0
                volume = area * (spherical ? ring[m] : 1.0)
                return (1.0 - phi[m]) / solid_volume(X[m]) * volume
            end
        end
        n = haskey(s, "n_rock_m") ? s["n_rock_m"] : n_start
        moles(m) = m <= length(n) ? n[m] : 0.0
        metal = get(s, "v_metal_m", nothing)
        beside_metal(m) = metal === nothing ? 0.0 : phi[m] / (1.0 - phi[m]) * metal[m]
        function water(m)
            return M_WATER *
                   (moles(m) * water_ratio(X[m], phi[m]) + beside_metal(m) / V_WATER)
        end
        # The ring length is twice the distance to the centre
        inner = filter(m -> ring[m] < 2.0 * r_inner, rock)
        return (;
            step=s["timestep"],
            time_yr=s["timesum"] / YEAR_S,
            water=sum(water, rock),
            ratio_inner=sum(water, inner) / sum(moles, inner) / M_WATER,
            vented=spherical ? s["M_vent_total"] : saved_water_budget(s).vented,
            rock=sum(moles, rock),
            X_mean=sum(moles(m) * X[m] for m in rock) / sum(moles, rock),
            T_max=maximum(s["tkm"][rock]),
            phi_min=minimum(phi[rock]),
            phi_max=maximum(phi[rock]),
            budget=saved_water_budget(s),
        )
    end
end

"""
    run_water_budget(cfg) -> Vector{NamedTuple}

Run `cfg` with the simulation loop in a temporary directory and return
[`water_budget_of_outputs`](@ref) of its outputs.
"""
function run_water_budget(cfg::SimulationConfig)
    return mktempdir() do dir
        with_logger(NullLogger()) do
            redirect_stderr(devnull) do
                return simulation_loop(cfg; output_path=dir)
            end
        end
        return water_budget_of_outputs(dir; spherical=cfg.geometry.spherical_flow)
    end
end

"""
    telemetry_budget_error(dir, last_step) -> Float64

Largest absolute `water_budget_error` [-] in the telemetry file of a run.

# Arguments
- `dir`: Directory of the file `telemetry.csv`.
- `last_step`: Number of the last step of the run, which started at step 1.

# Returns
- `Float64`: Largest absolute error of all steps [-].

# Raises
- `ArgumentError`: If the rows are not the steps 1 to `last_step`, each of them 1 time.
"""
function telemetry_budget_error(dir::AbstractString, last_step::Integer)
    lines = split.(readlines(joinpath(dir, "telemetry.csv")), ",")
    column = findfirst(==("water_budget_error"), lines[1])
    rows = lines[2:end]
    last_step >= 1 && [parse(Int, r[1]) for r in rows] == 1:last_step ||
        throw(ArgumentError("the telemetry of $dir does not hold steps 1 to $last_step"))
    return maximum(abs(parse(Float64, r[column])) for r in rows)
end

"""
    water_budget_error(rows) -> Vector{Float64}

Relative error of rock water plus vented water against their sum in the first output, for each
output [-]. The outputs of a restarted run begin with water that has vented before.
"""
function water_budget_error(rows)
    total = rows[1].water + rows[1].vented
    return [(r.water + r.vented) / total - 1.0 for r in rows]
end

"""
    check_water_budget(wb, steps) -> Bool

Check the water budget of the last state of a run against the limits of its 2 numbers.

The size of the remainder may reach 1e-12 of the water at the start and the supply, or 1e-16 per
step in a run of more than 10000 steps, because rounding adds up. The counted changes may reach
1e-3 of the vented water, or of the start and the supply without vented water. Their share is large
while little water has vented, so only the last state counts. A run whose pores hold no water has no
budget and passes. Any other budget with a sum that is not finite fails.

# Arguments
- `wb`: water sums of the run (`water_budget` of the accumulators) [kg], or [kg/m] with planar flow
- `steps`: number of steps since the start of the budget

# Returns
- `Bool`: `true` for an untouched budget. Otherwise both numbers must meet their limits, all
  sums must be finite and the initial, current, supplied and vented masses must be nonnegative.

# Raises
- `ArgumentError`: If `steps` is below 1.
"""
function check_water_budget(wb::NamedTuple, steps::Integer)
    steps >= 1 || throw(ArgumentError("the run needs at least 1 step, got $steps"))
    Erebus._water_budget_untouched(wb) && return true
    all(isfinite, values(wb)) || return false
    parts = Erebus.water_budget_parts(wb)
    limit = max(REMAINDER_LIMIT, REMAINDER_LIMIT_PER_STEP * steps)
    any(<(0.0), (wb.start, wb.now, wb.supplied, wb.vented)) && return false
    return abs(parts.remainder) <= limit && parts.counted <= COUNTED_LIMIT
end

end # module
