# Yielding and Fracture Solve

## What this page checks

This page checks the joint solve of `Erebus.jl`.
It finds the flow, the viscosity of the yielding rock and the resistance of the fractured faces at the same time.
The code uses it in a time step where the ordinary passes of the plastic loop repeat or stall.
[Nonlinear Iterations](../explanations/nonlinear_iterations.md#Joint-Solution-of-Flow,-Yield-Viscosity,-and-Fracture-Resistance) explains the method.
Validation here means that we run the solve on a problem with a known solution and check that it finds this solution.
A wrong joint solve could accept a flow that breaks the yield law or the fracture law.
A solve that misses an existing solution could stop a run that has a valid next step.

The page has 4 cases:

- a fractured face with 3 flow solutions, which all have a closed form;
- a yielding node with a given strain rate, with and without a limit on its viscosity;
- a small planetesimal state that the ordinary passes do not close;
- a planetesimal that heats up from 893 K to 910 K, which misses 2 of its 4 limits.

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
This includes a face that has reached the largest permeability `poroelasticity.k_frac_max`.
A face is tipping when a pass enlarges a small change of its own $\ln r$ and keeps its sign.
This is the case when this slope is above 1, with everything else held fixed.
A face at the largest permeability is never tipping, because its resistance no longer responds to the pressure.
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
This residual is the root mean square of the difference between stress and yield stress over a set of nodes.
Here there is only one node, so the residual is its own excess, 20 Pa.

The code uses 2 sets of nodes, and a node at a viscosity limit stays in both:

- The ordinary pass that confirms a state takes each node that yielded in the pass before or yields now.
  A node that has just stopped yielding still counts, and a stress below the yield stress counts like one above it.
- The joint iteration takes each node whose viscosity is below its value without yielding, or whose stress is above its yield stress.

The limit holds for the root mean square and not for each node, so one node of many can exceed it.
Two more tests check this.
The first one gives 4 nodes of a small grid known differences between stress and yield stress and runs one pass.
The second one holds 4 nodes at the lowest viscosity and runs the joint solve with its confirming pass.
There the excesses 150, 20, 20 and 20 Pa have a root mean square of 77 Pa, and the solve must accept the state.
With 210 Pa in place of 150 Pa the root mean square is 106 Pa, and the solve must reject it.

**How we know the right answer.**
With the shear modulus $G$, in Pa, and the time step $\Delta t$, in s, a node with the viscosity $\eta$, in Pa s, carries the stress

$$\sigma = \sigma_e \, \frac{\eta}{G \Delta t + \eta}, \qquad \sigma_e = 2 \dot{\varepsilon} G \Delta t + \sigma_0$$

where $\sigma_e$ is the stress without viscous relaxation.
If $\sigma_e$ is above the yield stress $\sigma_\mathrm{yield}$, the viscosity that brings the stress to the yield stress is

$$\eta = G \Delta t \, \frac{\sigma_\mathrm{yield}}{\sigma_e - \sigma_\mathrm{yield}}$$

It cannot leave the range from `solver.etamin` to `solver.etamax`, and it cannot exceed the viscosity without yielding.
At a limit the stress therefore differs from the yield stress.

In the tests with 4 nodes the viscosities are given, so the stress does not depend on the strength.
The strength of each node then sets its excess, and the root mean square follows by hand.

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
    - Reference for 1 node: the closed form above, with the limits of the code. Tolerance: relative $10^{-8}$ on the viscosity.
    - Reference for 4 nodes: the root mean square of the given differences. Tolerance: relative $10^{-12}$ on the residual of one pass, and $10^{-9}$ on that of the joint solve. A residual of exactly 100 Pa is refused.
    - Tests: `Viscosity of one node with a given strain rate`, `Yield limit holds for the root mean square, not for each node` and `A node above the yield limit is accepted with 3 others at the lowest viscosity` in `test/test_joint_yield_fracture.jl`.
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
The solve accepts a state when one ordinary pass confirms it.
In this pass the yield residual must be below 100 Pa, and no resistance may change by 0.05 or more in $\ln r$.
No viscosity may change by 0.001 or more in $\ln \eta$.
The iteration before it aims at a scaled flow residual below $10^{-8}$, which is the error of each flow equation divided by the size of its terms.
A state above this last limit is still accepted if the pass confirms it.
If the pass shortens the time step and then misses a limit, the state is not accepted, and the ordinary passes can go on from it.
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

## A planetesimal that heats up from 893 K to 910 K

!!! warning "2 of the 4 limits are not met"
    - **Failed solves.** The limit is 0 in each run. In 2 of the 6 tested runs 2 joint solves fail, and 1 time step is repeated with a smaller step.
    - **Effect of the time step.** Half the time step changes the mean temperature 1.89 times as fast as in the control runs. The limit is 1.5.

    Both runs with failed solves go on to 910 K, and their peak temperatures stay within the limit.
    The limits were set before the runs.
    Three further runs without a limit measure the effect of the time step, and 2 of them also have a step with 2 failed joint solves.
    Thus 4 of the 9 different runs with the joint solve repeat 1 time step with a smaller one.
    The effect of the time step is consistent with an error of first order in time.

**Why this check exists.**
The other cases test one time step.
Only a run over many steps shows whether the joint solve carries a planetesimal through a phase in which many faces are close to their strength.
It also shows how much the result depends on the time step and on the solution that the solve happens to choose.

**What it tests.**
The body has a radius of 50 km on a grid of 65 by 65 nodes and heats up by radioactive decay.
Its rock is weak and starts without bound water: the tensile strength is $5\times 10^4$ Pa, and the default is $6\times 10^7$ Pa.
High pore pressure can open fractures (`poroelasticity.hydrofracture = true`, off by default).
A step can take over the flow of the step before if little changed (`solver.stokes_skip_active = true`, off by default).
The record file lists all settings that differ from the defaults.
With ordinary passes alone this configuration stops at a peak temperature of about 893 K.
All runs with the joint solve that start there continue to 910 K.

- The reference run uses the time step that the code chooses.
- A second run uses at most half of this step.
- One time step of about 300 yr has 4 known solutions.
  Four runs start from these solutions, one each, and then go on freely.
  The reference run takes a step of 1699 yr at this time, so these runs also differ from it in their time steps.
- A control run without the further starts (`solver.joint_spread_starts = 0`) is the same as the reference run bit for bit.
  The reference run therefore does not test these starts.
- Two control runs without the joint solve cover the phase before, from 838 K to 892 K, with the full and with half the time step.

**How we know the right answer.**
There is no exact solution for this case.
The runs are compared with each other at the same time, against limits that were set before the runs.

| Quantity | Limit | Measured | Met |
|---|---|---|---|
| Failed joint solves in each run | 0 | 0 in 4 runs; 2 in the run with half the step and 2 in the run from solution 4 | no |
| Difference of the peak temperature from the reference run | 0.005 K | at most 0.0010 K | yes |
| Difference from the reference run for the 4 solutions: mean temperature | 0.15 K | at most 0.139 K | yes |
| Difference from the reference run for the 4 solutions: mean porosity | $3 \times 10^{-5}$ | at most $8.9 \times 10^{-6}$ | yes |
| Effect of half the time step on the mean temperature per time, relative to the control runs | 1.5 | 1.89 | no |

The 2 rows for the 4 solutions form one limit.
The 4 runs from these solutions are all colder than the reference run, by 0.132 to 0.139 K.
Compared with each other they differ by at most 0.036 K.
Their mean time step is 11 to 15 % shorter than that of the reference run, which also lowers the mean temperature.
The runs from solutions 3 and 4 have nearly the same mean step, 2827 and 2824 yr, and still differ by 0.035 K.
So the choice of the solution moves the mean temperature by up to about 0.036 K here.

The last row compares 0.302 K in 57.99 kyr with 0.427 K in 155.28 kyr.
The 2 pairs of runs differ in their mean time steps: 3321 and 1613 yr with the joint solve, 2053 and 935 yr in the control runs.
In a mean step on this page each step counts with the time that it covers, and the last step ends at the common end of the pair.
For the same difference in step length the ratio is 1.24.
Both ratios include the end of the control run with half the step, where it cuts its steps strongly.
Without this part the control pair ends at a peak temperature of 889 K, and the joint pair still covers 893 K to 910 K.
The ratios are then 2.72 per time and 1.58 for the same difference in step length.
The pairs cover different temperatures, so no ratio isolates the effect of the joint solve.

**How the result depends on the time step.**
Three further runs measure this dependence. They have no limit.
Two runs with the joint solve repeat the 2 control runs from 838 K to 892 K.
The third run uses at most a quarter of the time step of the reference run, from 893 K to 910 K.

| Pair of runs, long and short step | Peak temperature | Common time | Mean time steps | Difference of the mean temperature | Per time | Per time and step length |
|---|---|---|---|---|---|---|
| Control, full and half step | 838 to 889 K | 144.7 kyr | 1988 and 992 yr | 0.277 K | 0.00192 K/kyr | 0.00193 K/kyr² |
| Joint solve, full and half step | 838 to 889 K | 144.7 kyr | 1942 and 968 yr | 0.270 K | 0.00187 K/kyr | 0.00192 K/kyr² |
| Joint solve, full and half step | 893 to 910 K | 58.0 kyr | 3321 and 1613 yr | 0.302 K | 0.00521 K/kyr | 0.00305 K/kyr² |
| Joint solve, half and quarter step | 893 to 910 K | 58.0 kyr | 1613 and 818 yr | 0.156 K | 0.00269 K/kyr | 0.00338 K/kyr² |

In the last column the value per time is divided by the difference of the 2 mean steps.
The first 2 rows end at 889 K, because above it the control run with half the step cuts its steps to a mean of 158 yr.
In every pair the run with the shorter step has the lower mean temperature, and the peak temperatures differ by at most 0.0011 K.

- **The dependence is consistent with an error of first order in time.**
  From 893 K to 910 K the first halving of the step changes the mean temperature by 0.302 K and the second by 0.156 K, which is 0.52 of it.
  An error in proportion to the mean step gives $(1613 - 818) / (3321 - 1613) = 0.47$ for these runs.
  With this ratio the second change would be 0.141 K.
  The measured value is 0.015 K larger, which is less than the 0.036 K by which the choice of the solution moves the mean temperature.
  Three step lengths and this scatter do not measure the order itself.
- **In the same phase the step has nearly the same effect with and without the joint solve.**
  Up to 889 K the ratio of the pair with the joint solve to the control pair is 0.97 per time and 1.00 per time and step length.
  The joint solve acts in only 1 of the 85 steps of the run with the full step, so this only shows that the 2 kinds of run agree where it hardly acts.
- **From 893 K to 910 K the effect per step length is 1.58 times that of the control pair.**
  No run without the joint solve exists there, so the comparison cannot tell whether the phase or the solve causes the larger effect.

Failed solves also occur in 2 of these 3 runs.
In the run with half the step up to 892 K, and in the run with a quarter of the step, 2 joint solves fail in 1 time step.
Both runs repeat this step with a smaller one and go on, to 892 K and to 910 K.

**Why it matters.**
Half the time step lowers the mean temperature by 0.30 K while the reference run heats up by 2.9 K, which is about 10 % of the heating.
This difference is only about half of the error that remains in the reference run.
With an error in proportion to the mean step, a step of 0 would lower the mean temperature by $0.302 \times 3321 / (3321 - 1613) = 0.59$ K, about 20 % of the heating.
This value is an extrapolation and not a measurement.
A run for a publication therefore needs a repeat with half the time step.
The difference in mean temperature and the extrapolated error, about twice as large, must be given with the result.

This case has no figure, because the table holds all compared values.

**Known limit.**
The runs come from one body on one grid.
They have no venting to the surface (`venting.active = false`), and no coupled run with active vents has tested the joint solve yet.
No control run without the joint solve exists between 893 K and 910 K, because such a run stops at 893 K.

!!! details "Test details"
    - Reference: the run with the time step that the code chooses, with linear interpolation in time between its steps.
    - Limits: the table above.
    - Test: none of these runs is in the test suite, because each takes from 1.5 to 7 hours on one core. The test `Record of the runs with different time steps` in `test/test_time_step_comparison.jl` computes the ratios of this section from the record.
    - Record: `benchmarks/records/runs/yield_fracture_runs.toml` holds the configuration, the measured values of each run and each pair, and the SHA-256 of the start states. The start states and the telemetry files are not part of the repository.
    - Command for a pair: `julia scripts/compare_time_steps.jl <long step>.csv <short step>.csv [end time in Ma]` with the 2 `telemetry.csv` files.
