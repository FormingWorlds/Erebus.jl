# Tutorial: Planetesimal Differentiation

This tutorial follows the drainage of molten iron and iron sulfide through a preheated planetesimal.
The benchmark sets a fixed sulfur fraction in the metal and does not track sulfur separately.
The short benchmark starts above the melting point of the metal but below the silicate solidus.
Two more examples follow: a separate calculation that starts with ice, and metal that forms inside a full core.

---

## Physical Overview

The body has a radius of 50 km in a square domain 140 km across.
The benchmark starts at 2.25 Ma with an interior temperature of 1350 K.
The silicate contains no bound water.
Water in the pores is above its melting point.
The reference porosity is `thermodynamics.phim0 = 0.20`.
With `solver.randomize_composition = true`, each rock marker gets a porosity $\phi$ between 0.10 and 0.30.

The density calculation assigns a volume fraction of 0.20 to Fe-FeS metal (`coreformation.Xfe_bulk`).
It splits the remaining 0.80 between silicate and pore fluid.
At $\phi = 0.20$, the density weights are 0.64 for silicate, 0.16 for fluid and 0.20 for metal.
The water budget instead counts pore water over the full marker volume, with weight $\phi$.
Use the volume of each rock marker to weight its contribution to that budget.

The sketch illustrates a possible outcome of a cold start.

```text
    Initial State (t = 0 Ma)              Possible differentiated state
   +------------------------+           +------------------------+
   |                        |           |       Sticky Air       |
   |      Cold Mixture      |   ====>   |  +------------------+  |
   |   (Ice + Rock + Metal) |           |  | Primordial Crust |  |
   |        T = 150 K       |           |  |  Silicate Mantle |  |
   |                        |           |  |   (Fe-FeS Core)  |  |
   +------------------------+           +--+------------------+--+
```

---

## Processes during a cold start

Which processes occur depends on the temperature and on the options you enable.
The short benchmark covers only the preheated case.

### 1. Early Radiogenic Heating

Heating is driven by the short-lived radionuclides $^{26}\text{Al}$ ($t_{1/2} = 0.717\text{ Ma}$) and $^{60}\text{Fe}$ ($t_{1/2} = 2.6\text{ Ma}$):
- Rock matrix heating: $^{26}\text{Al}$ decay power deposits directly into the solid rock matrix.
- Metallic phase heating: $^{60}\text{Fe}$ decay power follows the iron, which here is all in the metallic phase ($X_{\text{fe,bulk}}$) because the metal holds more iron than CI chondrite.

Because the interior is thermally insulating ($k_{\text{rock}} \approx 2.5\text{ W/(m}\cdot\text{K)}$), the interior heats rapidly.
In a real planetesimal the surface loses heat to its surroundings, so a cold crust stays above the hot interior.
No heat crosses the outer walls of the box.
The short benchmark sets `surface_temperature = "insulated"` to keep the surface heat sinks off.
Heat can still pass from the hot rock to the cooler air inside the box.

### 2. Pore Ice Melting and Hydrothermal Circulation

When the deep interior exceeds $T = 273.15\text{ K}$, pore ice melts to liquid water:
- Dynamic viscosity drops by 15 orders of magnitude, from ice ($\eta_{\text{ice}} \approx 10^{12}\text{ Pa}\cdot\text{s}$) to liquid water ($\eta_{\text{water}} \approx 10^{-3}\text{ Pa}\cdot\text{s}$).
- Thermal expansion of water ($\alpha_f \approx 5 \times 10^{-5}\text{ K}^{-1}$) produces Darcy thermal buoyancy, driving convective circulation in the permeable interior.

### 3. Hydrofracture Venting and Cryovolcanism

Heating and dehydration can raise the pore pressure $P_f$ above the total pressure $P_t$.
With hydrofracture active, permeability increases when $P_f - P_t$ exceeds the tensile strength $\sigma_t$ of the rock.
- Overpressured fluids discharge through surface fractures.
- Sublimation latent cooling ($L_{\text{sub}} \approx 2.83\times 10^6\text{ J/kg}$) buffers surface temperatures against runaway heating.

### 4. Silicate Melting and Magma Rheology

The rock starts to melt above the silicate solidus (1400 K at zero pressure).
- Below a melt fraction of 0.40, viscosity decreases exponentially with melt fraction (`melting.alpha_eta = 28` by default).
- Above this threshold, the logarithm of viscosity varies linearly with melt fraction toward the liquid value.
  The mechanical solver limits viscosity to the range from `solver.etamin` to `solver.etamax`.

### 5. Multi-Species Volatile Degassing and Atmospheric Escape

Dissolved volatiles partition between silicate melt and vapor phases:
- Water exsolves according to the Burnham-Dixon square-root solubility law.
- Under reducing conditions ($\Delta\text{IW} \le 0$), nitrogen dissolves chemically as nitride ($\text{N}^{3-}$).
- Homogeneous speciation computes equilibrium abundances for ten gas species ($\text{H}_2$, $\text{H}_2\text{O}$, $\text{CO}$, $\text{CO}_2$, $\text{CH}_4$, $\text{N}_2$, $\text{NH}_3$, $\text{H}_2\text{S}$, $\text{S}_2$, $\text{SO}_2$).
- Low-gravity escape strips light volatiles through a cubic Hermite transition between sound-speed hydrodynamic blow-off and kinetic Jeans effusion.

### 6. Metallic Core Formation

When temperatures reach the Fe-FeS eutectic melting point ($T_{\text{eutectic}} = 1213\text{ K}$):
1. **Porous Percolation ($F_{\text{silicate}} < F_{\text{settle\_start}} = 0.40$)**: Liquid Fe-FeS drains downward through permeable pore channels in the solid silicate matrix.
2. **Transition Regime ($0.40 \le F_{\text{silicate}} \le 0.50$)**: A $C^1$-continuous cubic Hermite polynomial smoothly blends percolation and settling velocities as melt pockets coalesce.
3. **Stokes Droplet Settling ($F_{\text{silicate}} > F_{\text{perc\_end}} = 0.50$)**: In regions where silicates melt extensively into a magma ocean, metal droplets separate and settle rapidly at terminal Stokes velocities modified by Richardson-Zaki hindrance.
4. **Droplet size.** The benchmark selects `coreformation.droplet_size_mode = "capillary_mean"`.
   Surface tension, density contrast and gravity set the diameter, subject to bounds on the radius.
5. **Core compaction.** Flow can fill the centre with metal up to the packing limit $\phi_{\text{pack}} = 0.65$.
   Segregation releases gravitational energy as heat.

---

## Simulation Configuration

A cold start and a preheated start answer different questions.
Use a cold start to follow the rock from the onset of radiogenic heating.

For the short benchmark, load `configs/core_formation_benchmark.toml`.
It requests 5 steps with the metal already above the Fe-FeS eutectic of 1213 K.
The first step can trigger a warning when the metal transport calculation reaches its limit of 2000 substeps.
Metal transport then stops for the rest of that trial time step.
The warning does not stop the simulation.
In this example the temperature change forces a shorter time step, and the run completes all 5 steps.
The settling calculation requires a silicate melt fraction of at least 0.40.
Selecting a droplet law does not guarantee that the body reaches this threshold.

These are the settings in the benchmark file.

```toml
[grid]
xsize = 140000.0        # horizontal domain size [m]
ysize = 140000.0        # vertical domain size [m]
Nx = 33                  # basic grid resolution in x
Ny = 33                  # basic grid resolution in y

[geometry]
rplanet = 50000.0       # planetesimal radius [m]
rcrust = 50000.0        # crust radius [m]
xcenter = 70000.0       # horizontal center [m]
ycenter = 70000.0       # vertical center [m]
psurface = 1.0e+3        # surface pressure anchor [Pa]

[time]
dt_initial = 3168.80878      # initial computational timestep [yr] (~1e11 s)
dt_longest = 3168.80878      # maximum allowed computational timestep [yr] (~1e11 s)
dtcoefdn = 0.5               # coefficient to decrease computational timestep
dtcoefup = 1.2               # coefficient to increase computational timestep
dtstep = 200                 # iterations before changing timestep
dxymax = 0.05                # max marker displacement per timestep [grid units]
vpratio = 0.3333333333333333 # weight of averaged velocity for moving markers
DTmax = 20.0                 # max temperature change per timestep [K]
start_time = 2.25e6          # initial simulation time [yr] (2.25 Ma)
endtime = 15.0e6             # maximum simulation time [yr] (15.0 Ma)
start_step = 1               # starting timestep counter
n_steps = 5                  # Last step number

[materials]
tkm0 = [1350.0, 1350.0, 170.0]  # planet interior preheated above Fe-FeS eutectic (1213 K)
XWsolidm_init = [0.0, 0.0, 0.0]  # No bound water in the rock

[solver]
max_plastic_iterations = 10000         # maximum inner viscoplastic iterations
max_dt_reductions = 5          # maximum dt reductions on non-convergence
yerrmax = 100.0         # yielding tolerance level
etawt = 0.0              # weight for old viscosity
dphimax = 0.1        # max porosity ratio change per timestep
seed = 42                # random seed for marker initialization
use_pardiso = false      # direct sparse solver selection
etaphikoef = 1.0         # bulk viscosity scaling factor
etamin = 1.0e+12         # lower viscosity cut-off [Pa s]
etamax = 1.0e+23         # upper viscosity cut-off [Pa s]

[poroelasticity]
betasolid = 2.5e-11      # solid silicate matrix compressibility [1/Pa]
betafluid = 4.0e-10      # pore fluid compressibility [1/Pa]
phimin = 1.0e-4          # minimum porosity floor [-]
phimax = 0.9999          # maximum porosity ceiling [-]

[thermodynamics]
surface_temperature = "insulated"  # closed box: no heat loss
hr_al = true             # 26Al decay heating active in solid phase
hr_fe = true             # 60Fe decay heating active in metallic phase

[melting]
active = true            # silicate melt tracking active

[coreformation]
percolation_active = true
settling_active = true
sulfur_fraction = 0.31
metal_density_mode = "sanloup2000"
rho_metal = 5450.0
rho_metal_solid = 5700.0
eta_metal = 1.0e-2
k_metal = 40.0
rhocp_metal = 4.0e6
Xfe_bulk = 0.20
phi_pack = 0.65
T_eutectic = 1213.0
dT_metal = 50.0
k_metal_ref = 1.0e-9
perm_exponent = 3.0
phi_crit_perc = 0.05
phi_residual = 0.02
phi0 = 0.1
droplet_size_mode = "capillary_mean"
droplet_diameter_fixed = 5.0e-3
sigma_metal_silicate = 1.0
We_crit = 10.0
hindered_exponent = 4.5
hadamard_rybczynski = false
F_settle_start = 0.40
F_perc_end = 0.50
segregation_heating = true
cfl_settling = 0.5
max_subcycles = 2000

[output]
output_dir = "output_core_benchmark"
savematstep = 1
```

---

## Running the Simulation

Execute the benchmark simulation in Julia:

```julia
using Erebus

# Load configuration
cfg = load_config("configs/core_formation_benchmark.toml")

# Run coupled simulation
run_simulation(cfg)
```

---

## Analyzing Results

Examine the benchmark checkpoint using `load_state`:

```julia
using Erebus

# Load configuration and checkpoint
cfg = load_config("configs/core_formation_benchmark.toml")
data = load_state("output_core_benchmark/output_00005.jld2")

# Temperature field on staggered grid [K]
T_grid = data["tk2"]
max_T = maximum(T_grid)
println("Maximum grid temperature (including air): ", round(max_T, digits=1), " K")

# Marker metal volume fraction
Xfe = data["Xfe_bulk"]
println("Maximum marker metal volume fraction: ", round(maximum(Xfe), digits=3))

# Arithmetic mean over rock markers only
phim = data["phim"][data["tm"] .< 3]
println("Mean rock marker porosity: ", round(sum(phim) / length(phim), digits=3))

# Integrated 3D core mass using canonical per-marker volume weighting
coords = GridCoordinates(cfg.grid)
marknum = length(data["xm"])
w3d_m = [
    marker_out_of_plane_length(
        data["xm"][m], data["ym"][m], coords.xcenter, coords.ycenter
    ) for m in 1:marknum
]
budgets = compute_core_volatile_budgets(
    data["xm"],
    data["ym"],
    data["tm"],
    Xfe,
    nothing,
    nothing,
    nothing,
    nothing,
    marknum;
    coords=coords,
    w3d_m=w3d_m,
    xcenter=coords.xcenter,
    ycenter=coords.ycenter,
    rplanet=cfg.geometry.rplanet,
    rho_metal=cfg.coreformation.rho_metal,
)
println("Integrated core metal mass: ", round(budgets.M_core_metal, sigdigits=4), " kg")
```

For a longer run, inspect the radial profiles for the following possible signs of differentiation.

1. **Central Metallic Core**: Dense Fe-FeS metal pool packed to $\phi_{\text{fe}} \approx 0.65$.
2. **Depleted Silicate Mantle**: High-temperature partially molten silicate shell stripped of metallic iron.
3. **Conductive Primordial Crust**: Cold, non-melted exterior retaining primordial ice, phyllosilicates, and fine-grained metal.

---

### Full Multi-Million Year Production Runs

To study a cold start over the first 3.5 Ma, change the benchmark settings as follows.
- Remove `surface_temperature = "insulated"` from `[thermodynamics]`.
  Set `disk.enabled = true` or `thermodynamics.surface_radiation = true`, so that the surface can lose heat.
  Both use the ambient temperature `disk.t_ambient`, which is 170 K by default.
- Set `materials.tkm0 = [150.0, 150.0, 150.0]` for an initial cold mixture.
  Keep `materials.XWsolidm_init = [0.0, 0.0, 0.0]` to start with no chemically bound water in the rock.
  The cold pores contain ice.
- Set `time.start_time = 0.0` and `time.endtime = 3.5e6` (years).
- Set `time.n_steps = 10000`.
  Increase `output.savematstep` if you do not need a checkpoint at every step.
  The run stops at this step limit or at the end time, whichever comes first.
- Set `venting.active = true` and `venting.mode = "hydrofracture_gated"`.
  This surface condition does not enable hydrofracture in the interior, which requires `poroelasticity.hydrofracture = true`.
- Set `escape.active = true` and `escape.multi_species = true`.
  Keep all 10 default entries in `escape.species_list`.
- Set `volatiles.active = true` to track the volatile inventories on the markers.
  Set `volatiles.initial_water_wtpct = 0.0` to exclude the default 1 wt% of dissolved water.
- Set `volatiles.speciation_active = true` to calculate the gas composition.

Speciation partitions the available elements among gas species.
It supplies no carbon, nitrogen or sulfur to the vent flux by itself.
Those elements require a supply from the mineral inventory through `retention.active` and `retention.venting_drainage_active`.

---

## Form metal inside a full core

A chemical reaction can form metal in a core that flow has already filled.
Flow into a cell stops at the packing limit, a metal volume fraction of 0.65.
This example compares 2 spheres of radius 7 km.
Only one contains organic carbon, at 1% of the mass of dry rock.

The script sets the temperature by hand and calls the reactions and the flow in turn.
It does not calculate the thermal history of either sphere.

1. At 1000 K, the organic carbon breaks down and takes oxygen from iron oxide.
2. At 1350 K, metal flows inward.
3. At 1800 K, the silicate melts and exchanges iron with the metal.
4. Metal flows again.

Run this command from the repository root with a new output directory.

```bash
julia --project=. scripts/export_validation_core_packing_data.jl output/packing_example
```

The file `output/packing_example/packing_share.csv` then holds these values.

```text
carbon,first_flow,exchange,second_flow
0.00,0.650000000000,0.650000000000,0.650000000000
0.01,0.650000000000,0.651080819746,0.651080819746
```

The column `carbon` is the initial mass fraction of organic carbon.
The other columns give the largest metal volume fraction after steps 2, 3 and 4.
Both cores reach the packing limit during the first flow.
Only the sphere with carbon exceeds it during the exchange, and the excess remains after the second flow.
The [validation case](../validation/core_formation.md#Metal-in-a-core-that-is-already-full) explains why this metal stays in the core.

## Related Documentation

- [Iron Core Formation & Metal Segregation (Explanations)](../explanations/core_formation.md)
- [Redox, Partitioning & Mineralogy (Explanations)](../explanations/redox_partitioning_mineralogy.md)
- [Core Formation (Validation)](../validation/core_formation.md)
- [Volatile Transport, Partitioning & Escape (Validation)](../validation/volatile_transport.md)
- [Silicate Melting & Soft Turbulence (Explanations)](../explanations/rock_melting.md)
- [Volatile Solubility & Cold Venting (Explanations)](../explanations/degassing_and_venting.md)
- [Atmospheres, Degassing & Escape (Explanations)](../explanations/atmospheric_coupling_and_escape.md)
- [Configuration Schema Reference](../reference/config_schema.md)

