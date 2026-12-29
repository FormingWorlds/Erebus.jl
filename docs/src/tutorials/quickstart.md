# Quickstart Tutorial

In this tutorial, you will execute a fast 2-step simulation of a porous planetesimal using the pre-configured `configs/test_quick.toml` input file.

---

## Step 1: Examine the Test Configuration

View the contents of `configs/test_quick.toml`:

```toml
[grid]
xsize = 140000.0
ysize = 140000.0
Nx = 33
Ny = 33

[time]
dt_initial = 3168.80878
dt_longest = 3168.80878
n_steps = 2

[thermodynamics]
surface_temperature = "insulated"  # closed box: no heat loss

[poroelasticity]
betasolid = 2.5e-11
betafluid = 4.0e-10

[output]
output_dir = "output_test"
savematstep = 2
```

In `Erebus.jl`, all `[time]` configuration parameters are specified in Julian years ($1\text{ yr} = 31,557,600\text{ s}$). The value `3168.80878` yr corresponds to $1.0 \times 10^{11}\text{ s}$ per timestep. This configuration runs 2 timesteps of $1.0 \times 10^{11}\text{ s}$ each, using the standard $33 \times 33$ staggered grid with $16,384$ markers.
The word `"insulated"` makes a closed box that keeps its heat; [a body that cools](../explanations/boundary_conditions_and_limits.md#Heat-loss-and-the-insulated-box) needs a disk, an atmosphere or surface radiation.

---

## Step 2: Run the Simulation

Launch the simulation from the Julia REPL:

```julia
using Erebus

# Load quick test configuration
cfg = load_config("configs/test_quick.toml")

# Run the simulation loop
simulation_loop(cfg)
```

The solver outputs information about each iteration:

```text
[ Info: Simulation layout Nx = 33 Ny = 33 xsize = 140000.0 ysize = 140000.0 marknum = 16384
[ Info: ********** begin timestep 1 - dt = 1.0e11 s **********
[ Info: thermochemical iter 1 - hydromechanical iter 1
[ Info: starting hydro-mechanical solver 1-1
[ Info: finished hydro-mechanical solver 1-1
[ Info: timestep 1 computed in 6 milliseconds
[ Info: total time = 2.253 Ma
[ Info: ********** begin timestep 2 - dt = 1.0e11 s **********
...
[ Info: timestep 2 computed in 15 milliseconds
[ Info: total time = 2.256 Ma
```

Find the line that starts with `UMFPACK solves=` in the final log messages.
Compare `max_before` with `max_after` to see how the largest residual changed.
Check `corrected` to see how many solves needed a correction and passed.
The [run summary](../reference/api_simulation.md#UMFPACK-run-summary) explains each field.

---

## Step 3: Inspect the Output

Check that the checkpoint was generated in `output_test`:

```julia
using JLD2

# Open the checkpoint file (named output_<timestep:05d>.jld2)
data = jldopen("output_test/output_00002.jld2", "r")
println("Saved keys: ", keys(data))
println("Max temperature: ", maximum(data["tk1"]), " K")
println("Solid velocity vx range: ", extrema(data["vx"]), " m/s")
close(data)
```

You have successfully completed a full simulation run with `Erebus.jl`.
