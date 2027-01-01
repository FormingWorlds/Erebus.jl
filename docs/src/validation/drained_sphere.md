# Vents of a Drained Sphere

## What this page checks

This page checks how pore water leaves a porous body through its surface.
Rock that heats up frees water, and this water flows through the pores to the vents at the surface.
A vent is a face between a cell of rock and a cell of air through which water leaves the body.
Validation here means that we run the code on a case where we know the right answer from another source.
The test then checks that the code gives that answer.
If this part were wrong, the body would keep water that it should lose, and its pore pressure would rise too high.
The temperature of the dried rock and the fracturing that depends on the pore pressure would then be wrong too.

The page checks 3 parts of the solve:

- the flow resistance between 2 cells of rock, which the code takes from the rock markers alone;
- the rule for the vents, which pass on the water that flows into their cells;
- the place of the vents, which are the outermost cells that hold at least half rock.

[Degassing and Venting](../explanations/degassing_and_venting.md) explains these rules.

**The test set-up.**

- The case uses a rigid sphere of radius $R = 50$ km in a square box of 140 km.
- `Nx` is the number of grid nodes on each side of the box.
- The rock has a uniform permeability $k = 10^{-13}$ m² and a porosity of 0.2.
- The water has a viscosity $\mu = 10^{-3}$ Pa s.
- `geometry.spherical_flow` is on, so the 2-D grid has the volumes and face areas of a sphere.
- The code takes the flow resistance and the density of the water from its markers, as in a simulation.
  Markers are the material points that carry the rock properties.
- The pressure at the surface is $P_\mathrm{vent} = 100$ Pa, the pressure of the disk around the body.

## A sphere that frees water and drains

**Why this check exists.**
One marker of air could close the face between 2 cells of rock, because air conducts almost no water.
A limit of the vents could count only the water that a cell holds at the start of the step.
Vent cells that hold no water at the start would then stay closed, although water flows in.
The vents could also stay at the starting radius of a body whose surface has sunk.
Each of these faults keeps freed water in the body and raises its pore pressure.

**What it tests.**
Each unit of volume of the body frees water at the same rate $s = 2 \times 10^{-14}$ 1/s for 10 time steps.
We compare the share of this water that has left the body with the exact solution after the last step.
We also compare the excess pressure $P_f - P_\mathrm{vent}$ at the node closest to the centre, with the pore pressure $P_f$ in Pa.
The test repeats the run with the centre of the body on a grid node, and 1/4 and 1/2 of a cell away from it.
In one set of runs the pores hold free water at the start.
In a second set the smallest porosity `poroelasticity.phimin` equals the porosity of the rock, so a vent can give only the water that flows in and the water that its rock frees in the step.
In a last set the surface of the body lies 1 or 2 cells below its starting radius.

**How we know the right answer.**
Water that flows through a uniform sphere to a surface at a fixed pressure obeys a diffusion equation with a source.
Its solution goes to a steady flow with the excess pressure

$$P_f - P_\mathrm{vent} = \frac{\mu\, s}{6\, k} \left(R^2 - r^2\right),$$

where $r$ is the distance from the centre in m.
Before the flow is steady, the rock stores a part of the freed water.
The share of the freed water that has left after the time $t$, in s, is

$$1 - \frac{1}{15\,\tau} \left(1 - \frac{90}{\pi^4} \sum_{n \ge 1} \frac{e^{-n^2 \pi^2 \tau}}{n^4}\right), \qquad \tau = \frac{D\, t}{R^2}.$$

Here $D$ is the diffusivity of the pore pressure in m²/s, and $\tau$ is the time without units.
The run ends at $\tau = 5$, and `0.9867` of the freed water has then left.
The test checks the formula at early times against the solution for a flat surface with a correction for the curvature, $4 \sqrt{\tau / \pi} - 3 \tau / 2$.

**Why it matters.**
Water that hydrated rock frees leaves a planetesimal by this path.
The bound and pore water of a run, its vented mass and its pore pressure all depend on it.

```@raw html
<div class="validation-fig-light">
```
![Excess pressure of the pore water against radius at Nx = 33 and 65 with the exact parabola, and the vented share of the freed water against time for 3 places of the centre and for a surface that sank by 2 cells, with the exact curve.](../assets/validation_drained_sphere_light.svg)
```@raw html
</div>
<div class="validation-fig-dark">
```
![Excess pressure of the pore water against radius at Nx = 33 and 65 with the exact parabola, and the vented share of the freed water against time for 3 places of the centre and for a surface that sank by 2 cells, with the exact curve.](../assets/validation_drained_sphere_dark.svg)
```@raw html
</div>
```

**How to read the plot.**
Panel (a) shows the excess pressure in the cells of the body after 10 steps against the scaled radius $r / R$.
The pressure is in units of its exact value at the centre.
The line is the exact parabola, and the marks are the cells of the runs with `Nx = 33` and 65.
The cells with a vent have an excess pressure close to 0.
A pass means that the marks inside follow the line and come closer to it on the finer grid.
Panel (b) shows the share of the freed water that has left the body against the time $\tau$, at `Nx = 33`.
The line is the exact solution for the full sphere.
The marks for the 3 places of the centre lie on top of each other when the result does not depend on the place of the body on the grid.
The triangles show the body whose surface lies 2 cells lower.
This body is smaller, so it drains faster and its marks lie slightly above the line.
The first marks lie above the line, because the long time step of the runs, 0.5 in units of $\tau$, does not resolve the start.
A pass means that all later marks follow the line, which goes to 1.

**Known limit.**
The vents sit at the centres of the outermost cells of rock, up to 1 cell below the surface.
The water therefore drains through a sphere that is slightly too small, and the pressure is too low.
At `Nx = 33` the excess pressure at the centre is 6 to 9 % too low, and at `Nx = 65` 4 to 5 %.
The error is of first order in the cell size.
The markers put the freed water on the grid, so a cell gets between 0.4 and 1.6 times the water of the formula.
For a body with its starting radius, the sum over the cells is `0.95` to `0.97` of the one of the formula at `Nx = 33`, and `0.98` at `Nx = 65`.
The share is taken from the water that the grid holds, so the total does not enter it, but the place of the water does.

!!! details "Test details"
    - Reference: the 2 formulas above, for the radius of the rock of each run.
    - Tolerance: `0.01` on the share, a relative `0.1` on the excess pressure at the centre, and `2.0e-3` between the shares of the 3 places of the centre, all at `Nx = 33`.
      For a surface that sank, the limit of the pressure is 0.1 times $R$ over the radius of the rock.
    - Test id: testsets "The exact solution of the drained sphere", "The cells of the body hold at least half rock or lie inside of it", "Water flows between rock cells through rock alone", "A sphere drains to its vents, wherever its centre lies in a cell" and "The vents follow a surface that sank" in `test/test_drained_sphere.jl`.
    - Command: `julia --project=. -e 'using Test; include("test/test_drained_sphere.jl")'`.
    - Figure: `julia --project=. scripts/export_validation_drained_sphere_data.jl <dir>`, then `python3 scripts/generate_validation_drained_sphere_figures.py <dir>`.

## Water at rest stays in the body

**Why this check exists.**
The pore water of a body is heavier than air, so its pressure rises with depth.
A vent cell has its node below the surface, and the water there has the pressure of the water above it.
A vent that compares this pressure with the pressure at the surface would drain a body whose water is at rest.

**What it tests.**
The sphere has the gravity of a uniform body, $g = a\, r$ with $a = 6 \times 10^{-7}$ 1/s², and no source of water.
Its pore water starts with the pressure of water at rest.
After 10 steps no vent may have given off more than $10^{-6}$ of the volume of its cell in a step, and the centre must keep its pressure.

**How we know the right answer.**
Water at rest carries its own weight:

$$P_f - P_\mathrm{vent} = \frac{\rho_f\, a}{2} \left(R^2 - r^2\right),$$

with the density of water $\rho_f$ in kg/m³.
Nothing drives a flow, so no water leaves.

**Why it matters.**
All bodies with pore water have this pressure.
Without the weight of the water in the rule, every run would lose water that no process drives out.

**How to read the plot.**
This case has no figure, because the right result is that nothing changes.

**Known limit.**
The cells near the surface make a staircase, so some nodes lie slightly above the surface circle.
These cells give off up to $7 \times 10^{-7}$ of their volume in a step.
The gravity of this case grows with the distance also outside of the body.
A full run has a gravity that falls as $1/r^2$ outside.
The vents then take the weight of the water above them too small, by 1 to 2 % on average and by up to 6 % at `Nx = 33`, and by up to 3 % at `Nx = 65`.
The centre then loses `0.1`% of the weight of its water in the 10 steps at `Nx = 33` and `0.04`% at `Nx = 65`.

!!! details "Test details"
    - Reference: the pressure of water at rest above.
    - Tolerance: `1.0e-6` on the outflow of a vent per step over the volume of its cell, and `1.0e-6` on the pressure that the centre loses, over the weight of its water, at `Nx = 33` for 3 places of the centre.
    - Test id: testset "Water at rest under its own weight stays in the pores" in `test/test_drained_sphere.jl`.
    - Command: `julia --project=. -e 'using Test; include("test/test_drained_sphere.jl")'`.
