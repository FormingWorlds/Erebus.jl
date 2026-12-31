# How to Configure Simulations

This guide shows how to configure simulation runs in `Erebus.jl` using `.toml` configuration files.

For the complete list of parameters, data types, physical units, and default values, see the [Configuration Schema Reference](../reference/config_schema.md).

---

## 1. Configure a short run with radiogenic heating

This example follows the first 10 steps of a cold body heated by radioactive decay.
The ice stays frozen.
Save these settings in `my_case.toml`.

```toml
[grid]
xsize = 140000.0  # Horizontal domain width [m]
ysize = 140000.0  # Vertical domain height [m]
Nx    = 33        # Grid points in x (>= 3)
Ny    = 33        # Grid points in y (>= 3)

[geometry]
rplanet  = 50000.0  # Planetesimal radius [m]
rcrust   = 50000.0  # Crustal boundary radius [m]
xcenter  = 70000.0  # Center x-coordinate [m]
ycenter  = 70000.0  # Center y-coordinate [m]
psurface = 1000.0   # Surface pressure anchor [Pa]
spherical_metric = false       # A 2-D disk, as in this example
gravity_mode     = "poisson2d" # Gravity of the disk

[time]
dt_initial = 3168.80878  # Initial timestep [Julian yr] (1e11 s)
dt_longest = 3168.80878  # Maximum timestep [Julian yr] (1e11 s)
start_time = 2.25e6      # Start time [Julian yr] (2.25 Ma after CAIs)
endtime    = 15.0e6      # End time [Julian yr] (15.0 Ma)
start_step = 1           # Starting step index
n_steps    = 10          # Last step number

[thermodynamics]
hr_al            = true   # Enable 26Al radiogenic decay heating
hr_fe            = false  # Disable 60Fe decay heating
ratio_al         = 5.0e-5 # Initial 26Al/27Al isotope ratio
thermal_buoyancy = true   # Enable Darcy thermal buoyancy
surface_temperature = "insulated"  # Closed box: no heat loss
```

This example is a closed box and retains all its decay heat.
The model age increases from 2.25 to about 2.282 million years (Myr) in 10 steps.
The run stops at step 10, well before the specified end time of 15 Myr.
For the benchmark configuration, see the [hydrothermal tutorial](../tutorials/hydrothermal_circulation.md).
A run of a real body needs a way to lose heat, for example the disk temperature.
Remove the line `surface_temperature = "insulated"` and add this block:

```toml
[disk]
enabled   = true     # The disk temperature cools the surface
t_ambient = 170.0    # Disk temperature [K]
```

Erebus stops before the first step when a run cannot lose heat and does not say `"insulated"`; [Heat loss and the insulated box](../explanations/boundary_conditions_and_limits.md#Heat-loss-and-the-insulated-box) explains why.

Run the example from Julia.

```julia
using Erebus

cfg = load_config("my_case.toml")
run_simulation(cfg)
```

---

## 2. Configure Cold Surface Venting and Atmospheric Loss

To model volatile drainage across a cold planetesimal lid and couple it to kinetic escape into space, add `[venting]` and `[escape]` sections:

```toml
[venting]
active      = true      # Enable surface boundary venting
mode        = "darcy_sink"  # Use "hydrofracture_gated" to require a tensile breach
k_vent      = 1.0e-11   # Surface boundary permeability [m^2]
ice_sealing = true      # Cryogenic conductance reduction below freezing
t_freeze    = 273.15    # Freezing temperature [K]
dt_seal     = 10.0      # Freezing transition width [K]

[escape]
active    = true   # Enable kinetic atmospheric escape
species   = "H2O"  # Volatile species ("H2O", "CO2", "N2", "CH4", "CO", "H2")
T_exobase = 200.0  # Exobase temperature [K]
```

When `ice_sealing = true`, cryogenic pore ice reduces surface boundary conductance below $273.15\text{ K}$, choking fluid expulsion across cold exterior faces.
A vent takes liquid pore water only.
Rock that is frozen at the surface keeps its ice, also without this option ([Ice Stays in the Rock](../explanations/degassing_and_venting.md#Ice-Stays-in-the-Rock)).

---

## 3. Scale Grid Resolution Dynamically

`Erebus.jl` dynamically allocates coordinates and field arrays from the input configuration. You can change domain sizes and grid resolutions without recompiling:

```toml
[grid]
xsize = 200000.0  # Enlarged domain width [m]
ysize = 200000.0  # Enlarged domain height [m]
Nx    = 65        # Higher horizontal resolution
Ny    = 65        # Higher vertical resolution
```

The code instantiates `GridCoordinates(cfg.grid)` at runtime. Grid resolution must satisfy $N_x \ge 3$ and $N_y \ge 3$. Domain sizes must be strictly positive ($xsize > 0$, $ysize > 0$).

---

## 4. Manage Checkpoints and Restart Simulations

To save simulation state at regular intervals, configure the `[output]` section:

```toml
[output]
output_dir        = "output_run1"  # Directory for JLD2 output files
savematstep       = 10             # Save checkpoint every 10 timesteps
visstep           = 1              # Accepted, but does not schedule plots
transfer_log_mode = "summary"      # "summary" (default), "full", or "none"
```

Set `transfer_log_mode = "summary"` (the default) for multi-Myr runs so `state.transfers` stores at most one aggregated `TransferRecord` per `(step, channel, element)`.
Summary records set `m = 0` and `x = y = 0.0`, so memory growth scales with the step count rather than the marker count.
Use `"full"` only for short diagnostic runs that inspect per-marker transfer coordinates, or `"none"` to skip transfer-log recording altogether.

To resume a simulation from a saved checkpoint, specify `restart_from`:

```toml
[output]
output_dir   = "output_run1"
restart_from = "output_run1/output_00010.jld2"
savematstep  = 10

[time]
n_steps = 50  # Advance through step 50
```

When `restart_from` is non-empty, `run_simulation` reloads marker distributions, field arrays, and time counters directly from the JLD2 checkpoint.
The simulation automatically resumes from the saved checkpoint step (`timestep + 1`).
Grid and `[geometry]` settings must match the checkpoint, also with `--force-restart-config`.
`geometry.spherical_flow` takes the value of `geometry.spherical_metric` when the file does not set it.
If the checkpoint has `spherical_metric = true` and `spherical_flow = false`, set `geometry.spherical_flow = false` in the restart file.

---

## 5. Model Protoplanetary Disk Thermal Evolution

To use this disk model with the first example, change `surface_temperature` from `"insulated"` to `"sticky_air"`.
Use a single `[disk]` section with the settings below.
To follow the full transition, increase both `time.n_steps` and `time.endtime`.

```toml
[disk]
enabled             = true                 # Enable disk temperature evolution
dispersal_active    = true                 # Enable smooth transition to vacuum space
model               = "class1_to_class2"   # Two-stage accretion-to-clearing model
orbital_distance_au = 2.5                  # Planetesimal semi-major axis [AU]
stellar_mass_msun   = 1.0                  # Central star mass [Solar masses]
t_dispersal_myr     = 3.0                  # Disk dispersal epoch [Myr]
dt_dispersal_myr    = 0.5                  # Dispersal transition duration [Myr]
p_amb_disk          = 1.0                  # Nebular gas pressure [Pa]
p_amb_space         = 1.0e-4               # Post-dispersal vacuum pressure [Pa]
albedo              = 0.06                 # Post-dispersal Bond albedo
```

The disk temperature gives way to solar radiative equilibrium as the gas disperses.
With `atmosphere.active = true`, [thermal escape and escape driven by extreme ultraviolet radiation](../explanations/atmospheric_coupling_and_escape.md) require zero disk gas density.
With the transition width above, some gas remains at 15 Myr, so these escape processes cannot start by then.
The escape calculation in section 2 has no such restriction when `atmosphere.active = false`.

---

## Further Reading

- [Configuration Schema Reference](../reference/config_schema.md): Exhaustive parameter definitions, data types, and units.
- [Running Simulations](running.md): Instructions for command-line execution and batch processing.
- [Outputs and Checkpoints](outputs.md): How to analyze JLD2 files and inspect marker data.
