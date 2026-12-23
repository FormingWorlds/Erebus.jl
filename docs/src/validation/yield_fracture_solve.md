# Yielding and Fracture Solve

## What this page checks

This page checks the joint solve of `Erebus.jl`.
It finds the flow, the viscosity of the yielding rock and the resistance of the fractured faces at the same time.
The code uses it in a time step where the ordinary passes of the plastic loop repeat or stall.
[Nonlinear Iterations](../explanations/nonlinear_iterations.md#Joint-Solution-of-Flow,-Yield-Viscosity,-and-Fracture-Resistance) explains the method.
Validation here means that we run the solve on a problem with a known solution and check that it finds this solution.
A wrong joint solve could accept a flow that breaks the yield law or the fracture law.
A solve that misses an existing solution could stop a run that has a valid next step.

The page has 3 cases:

- a fractured face with 3 flow solutions, which all have a closed form;
- a yielding node with a given strain rate, with and without a limit on its viscosity;
- a small planetesimal state that the ordinary passes do not close.

Three terms are used on the whole page.
A pass computes the flow at a fixed viscosity and resistance, and then a new viscosity and resistance from that flow.
An iteration is one step of the joint solve, which changes all three together.
The Terzaghi effective pressure is $P_\mathrm{eff} = P_t - P_f$, in Pa, with the total pressure $P_t$ and the pore fluid pressure $P_f$; the overpressure is $-P_\mathrm{eff}$.

## A face that can be closed, partly open or open

**Why this check exists.**
The resistance of a fractured face drops steeply when the overpressure passes the tensile strength.
A wrong form of this law in the solve would lead to a wrong resistance and to wrong pressures.
A solve that only follows the ordinary passes could never reach the partly open solution.

**What it tests.**
Two cells share one face.
The first cell is held at the overpressure $p_1 = 1.6\,T$, where $T$ is the tensile strength in Pa.
The second cell drains through a resistance of $0.05\,r_0$, where $r_0$ is the resistance of the closed face in Pa s / m².
The face follows the fracture law of the code with `kappa_frac = 1000`.
The solve starts close to each solution and must reach the exact resistance to a relative $10^{-8}$.
It does so with and without the rule that a step must lower a residual.
The test also measures how an ordinary pass changes a small error at each solution.

**How we know the right answer.**
The flux through the face equals the flux through the drain, so the overpressure $p_2$ of the second cell follows from the face resistance $r$:

$$p_2 = 1.6\,T\,\frac{0.05}{r / r_0 + 0.05}$$

The face opens when the mean overpressure of the 2 cells exceeds $T$.
Its resistance is then

$$\frac{r_0}{r} = 1 + 1000 \left(\frac{p_1 + p_2}{2 T} - 1\right)$$

Both equations together give a quadratic equation for $\rho = r / r_0$:

$$-199\,\rho^2 + 29.05\,\rho - 0.05 = 0$$

Its roots are the open face, $\rho \approx 0.001741956914$, and the partly open face, $\rho \approx 0.1442379426$.
The closed face, $\rho = 1$, is the third solution, because its mean overpressure stays below $T$.
A pass multiplies a very small error in $\ln r$ by the slope of the resistance after the pass against the resistance before it.
This slope is 22.057 at the partly open face, so the passes leave that solution.
The diagnostics of a run count both properties of a face ([Output Inspection](../howto/outputs.md#Joint-Solves-in-the-Telemetry-File)).
A face is partly open when its overpressure is above the tensile strength by at most 1 %.
A face is tipping when a pass enlarges a small change of its own $\ln r$ and keeps its sign, so when this slope is above 1.
The middle solution here is both: its overpressure is 0.6 % above the strength, and its slope is 22.057.

**Why it matters.**
A planetesimal that heats up can have many faces close to the tensile strength.
Plain passes move away from a partly open face with such a steep slope, with any fixed damping.

```@raw html
<div class="validation-fig-light">
```
![Resistance of the face after one pass against the resistance before it, with the 3 solutions on the line of unchanged resistance, and the distance from each solution against the iteration for 3 joint solves and for ordinary passes that start next to the partly open face.](../assets/validation_yield_fracture_face_light.svg)
```@raw html
</div>
<div class="validation-fig-dark">
```
![Resistance of the face after one pass against the resistance before it, with the 3 solutions on the line of unchanged resistance, and the distance from each solution against the iteration for 3 joint solves and for ordinary passes that start next to the partly open face.](../assets/validation_yield_fracture_face_dark.svg)
```@raw html
</div>
```

**How to read the plot.**
Panel (a) shows the resistance after one pass against the resistance before it, both in units of $r_0$.
A solution is a point where this curve crosses the dashed line, and the 3 marks are the exact solutions.
At the partly open face the curve is much steeper than the line, so a pass moves away from it.
Panel (b) shows the distance from the exact solution, $|\ln(r / r_\mathrm{exact})|$.
The 3 joint solves reach the exact values within 3 iterations.
An error of 0 is drawn at the bottom of the panel.
The dashed line with triangles starts $10^{-6}$ away from the partly open face.
The first ordinary passes multiply this distance by about 22.
The factor changes when the distance is no longer small, and the passes end at the closed face.

**Known limit.**
The case has one face and no yielding node.
The solve returns the solution next to its start; the test does not say which of the 3 a planetesimal would choose.

!!! details "Test details"
    - Reference: roots of the quadratic equation above, from `threshold_face_roots` in `benchmarks/validation_yield_fracture_solve.jl`.
    - Tolerance: relative $10^{-8}$ on the resistance and on $p_2$, relative $10^{-3}$ on the slope 22.057.
    - Test: `Threshold face with three flow solutions` in `test/test_joint_yield_fracture.jl`.
    - Command: `julia --project -e 'using Test; include("test/test_joint_yield_fracture.jl")'`.

## The viscosity of a yielding node

**Why this check exists.**
The solve changes the viscosity of a node on a logarithmic scale and stops it at the limits `solver.etamin` and `solver.etamax`.
A wrong rule at a limit could accept a node whose stress is still above its yield stress.

**What it tests.**
One node has a given strain rate $\dot{\varepsilon}$, in 1/s, and an old stress $\sigma_0$, in Pa.
The case covers a node that does not yield, a yielding node, a node at each viscosity limit, and a node without a solution.
The last node has no strength, and even the lowest viscosity leaves a stress of nearly 0.3 MPa.
The first four must reach the exact viscosity to a relative $10^{-8}$ from 3 different starts.
The solve must reject the last one.
A node that ends at the lower limit can keep a stress above its yield stress.
The solve accepts it only if the yield residual is below the yield tolerance `solver.yerrmax`, 100 Pa by default.
This residual is the root mean square of the difference between stress and yield stress over all yielding nodes.
Here there is only one node, so the residual is its own excess, 20 Pa.
With many yielding nodes, one of them can exceed 100 Pa although the state is accepted, because the limit holds for the root mean square and not for each node.

**How we know the right answer.**
With the shear modulus $G$, in Pa, and the time step $\Delta t$, in s, a node with the viscosity $\eta$, in Pa s, carries the stress

$$\sigma = \sigma_e \, \frac{\eta}{G \Delta t + \eta}, \qquad \sigma_e = 2 \dot{\varepsilon} G \Delta t + \sigma_0$$

where $\sigma_e$ is the stress without viscous relaxation.
If $\sigma_e$ is above the yield stress $\sigma_\mathrm{yield}$, the viscosity that brings the stress to the yield stress is

$$\eta = G \Delta t \, \frac{\sigma_\mathrm{yield}}{\sigma_e - \sigma_\mathrm{yield}}$$

It cannot leave the range from `solver.etamin` to `solver.etamax`, and it cannot exceed the viscosity without yielding.
At a limit the stress therefore differs from the yield stress.

**Why it matters.**
The viscosity of a yielding node can fall by several orders of magnitude in one time step.
It sets how fast the rock deforms around an overpressured region.

```@raw html
<div class="validation-fig-light">
```
![Relative error of the viscosity against the iteration for a yielding node and for nodes at the lower and the upper viscosity limit, with the test tolerance.](../assets/validation_yield_fracture_node_light.svg)
```@raw html
</div>
<div class="validation-fig-dark">
```
![Relative error of the viscosity against the iteration for a yielding node and for nodes at the lower and the upper viscosity limit, with the test tolerance.](../assets/validation_yield_fracture_node_dark.svg)
```@raw html
</div>
```

**How to read the plot.**
The plot shows the relative error of the viscosity against the iteration, for a start at the viscosity without yielding.
A line that ends below the dashed line passes.
The viscosity of the node at the lower limit must fall by 9 orders of magnitude.
One step changes $\ln \eta$ by at most 3, so this node needs at least 7 iterations; it takes 13.
The node that does not yield needs no iteration and is not drawn.

!!! details "Test details"
    - Reference: the closed form above, with the limits of the code.
    - Tolerance: relative $10^{-8}$ on the viscosity.
    - Tests: `Viscosity of one node with a given strain rate` and `Yield limit holds for the root mean square, not for each node` in `test/test_joint_yield_fracture.jl`.
    - Command: `julia --project -e 'using Test; include("test/test_joint_yield_fracture.jl")'`.

## A state that the ordinary passes do not close

**Why this check exists.**
The first two cases test the iteration without the flow equations of the code.
This case tests the complete call: the derivatives on the grid of the code, the choice of the start and the check by an ordinary pass.

**What it tests.**
The state has 9 by 9 nodes and uniform rock.
One cell starts with an overpressure of 0.25 MPa and gets fluid from a source.
Only 3 nodes in the area of this cell are weak, with tensile strengths from 45 to 90 kPa.
Without the joint solve the loop gives up after about 1100 passes.
With it the same call must converge.
The test runs both forms of the flow equations.
One has 4 unknowns per node: 2 rock velocities, the total pressure and the pore fluid pressure.
The other has 2 Darcy fluxes in addition.

**How we know the right answer.**
The solve accepts a state when one ordinary pass confirms it: the yield residual and the resistance change are within the limits of the loop, and no viscosity changes by $10^{-3}$ or more in $\ln \eta$.
This also holds for a state whose Newton iteration ended before the flow residual reached its own limit of $10^{-8}$.
The test asks for more than these limits.
The accepted flow must obey the yield law and the fracture law at the same time.
The test computes both laws from the solved pressures and stresses, without the functions of the solver.
Each yielding node must carry its yield stress within 1 Pa, and each face must have the resistance of the fracture law to a relative $10^{-4}$.
The two forms solve different matrices for the same equations, so they must agree.
The test also changes the viscosity of each yielding node and the resistance of each open face a little and runs a pass.
The changes after the pass give the matrix of the pass.
The largest real part of its eigenvalues must agree with the growth that the solve reports.

**Why it matters.**
A step that fails is repeated with at most half the time step, up to `solver.max_dt_reductions` times, and then the run stops.

```@raw html
<div class="validation-fig-light">
```
![Yield residual of about 1100 ordinary passes, which does not stay below the limit of 100 Pa, and yield residual of the joint solve, which falls below it within 12 iterations.](../assets/validation_yield_fracture_column_light.svg)
```@raw html
</div>
<div class="validation-fig-dark">
```
![Yield residual of about 1100 ordinary passes, which does not stay below the limit of 100 Pa, and yield residual of the joint solve, which falls below it within 12 iterations.](../assets/validation_yield_fracture_column_dark.svg)
```@raw html
</div>
```

**How to read the plot.**
Both panels show the yield residual, the root mean square of the excess stress over the yielding nodes.
The dashed line is the limit of the plastic loop.
In panel (a) the residual of the ordinary passes falls below the limit several times.
These passes do not count, because the resistances still change by more than their limit from pass to pass.
Panel (b) shows the joint solve from the first of its starts that converges, here the pass with the smallest residual.
Each point is a solve that stops after this number of iterations.
On another computer rounding can change the stored passes, and with them the start and the number of iterations.
Its residual rises between iterations 2 and 9, while the solve lowers the residual of the flow equations.
It then falls to 0.0025 Pa at iteration 12.

**Known limit.**
The case shows that the solve finds a solution, not that this solution is the only one.

!!! details "Test details"
    - Reference: the yield law and the fracture law at the solved state, and the agreement of the 2 forms of the equations.
    - Tolerance: 1 Pa on the stress of a yielding node, relative $10^{-4}$ on the resistance, $10^{-5}$ on $\ln \eta$ and $\ln r$ between the 2 forms, relative $10^{-4}$ on the growth.
    - Tests: `Column with yielding nodes and a threshold face closes`, `Both forms of the flow equations reach the same solution` and `Growth of an error from pass to pass` in `test/test_joint_yield_fracture.jl`.
    - Command: `julia --project -e 'using Test; include("test/test_joint_yield_fracture.jl")'`.
    - Figures: `scripts/export_validation_yield_fracture_data.jl` writes the data and `scripts/generate_validation_yield_fracture_figures.py` draws them.
