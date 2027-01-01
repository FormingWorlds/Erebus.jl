# Nonlinear Iterations and Timestep Control

Coupled mineral reactions, temperature-dependent fluid mobility, hydrofracture opening, and brittle-plastic yielding make each planetesimal time step strongly nonlinear.
`Erebus.jl` resolves those couplings inside two nested iteration loops: an outer loop for temperature, chemical reactions, and pore-fluid pressure, and an inner loop for plastic yielding and hydrofracturing.
This chapter explains both nonlinear loops, adaptive time-step limiters, and the ten safety checks that allow quiescent cooling steps to skip redundant Stokes-Darcy matrix solves.

Linear system assembly appears in [Linear System Solvers](linear_solvers.md), and outer boundary conditions appear in [Boundary Conditions & Limits](boundary_conditions_and_limits.md).

---

## Nested Picard and Anderson Plastic Iterations

### Outer Thermochemical and Inner Plastic Loops

Two nested fixed-point loops synchronize state-dependent properties within every step ([Model Overview](model_overview.md#Outer-Iteration-and-Timestep-Control)):
- **The outer thermochemical loop** repeats mineral hydration/dehydration, the Stokes-Darcy flow solve, and the implicit heat solve until pore-fluid pressure, phase-change enthalpy, and temperature increments all converge.
- **The inner plastic loop** adjusts yielded rock viscosities and hydrofractured face resistances inside each Stokes-Darcy solve until the root-mean-square stress residual over all yielding nodes falls below the yield tolerance (`100 Pa` by default):

$$\mathrm{YERRNOD} = \sqrt{\frac{1}{N_{\mathrm{yield}}}\sum_{i \in \mathrm{yield}}\left(\sigma_{\mathrm{II},i} - \sigma_{\mathrm{yield},i}\right)^2} < \texttt{yerrmax}$$

The plastic loop can stall, reach the iteration limit or cycle between yield or fracture states.
For rock with pore water and hydrofracturing, Erebus can then try a [joint solve](#Joint-Solution-of-Flow,-Yield-Viscosity,-and-Fracture-Resistance).
This requires `solver.hydromech_solver = "direct"`, `solver.anderson_depth > 0` and `poroelasticity.theta_frac = 1`.
If either nonlinear loop fails to converge, the solver restores the state at the start of the step.
It retries with the smaller of half the target time step and the next step proposed by the solver.

!!! details "Iteration caps, limit-cycle detection, and rollback exceptions"
    `solve_thermomechanical_iterations!` caps outer passes at `solver.max_thermochemical_iterations = 50` (checking `reaction.pferrmax`, `reaction.tkerrmax = 1e-3 K`, and `time.DTmax`), while `solve_stokes_darcy!` caps inner passes at `solver.max_plastic_iterations = 10000` (`solver.yerrmax = 100.0 Pa`).
    Periodic limit-cycle detection checks periods $p \in \{1,\dots,10\}$ over $\max(\texttt{solver.plastic\_cycle\_window}, 3p)$ passes (default window `10`, storing `41` states) to $10^{-9}$ normalized tolerance.
    The default `solver.max_dt_reductions = 5` allows 5 reductions before the solver raises `PlasticConvergenceError` or `ThermochemicalConvergenceError`.

**Where this is checked.** `test/test_numerics.jl` and `test/test_simulation_modular_steps.jl`.

### Anderson Acceleration of the Plastic Loop

Why do plain Picard iterations oscillate when brittle-plastic yielding and tensile hydrofracturing operate together?
Drucker-Prager shear yielding switches corner nodes between intact and yielded viscosities while hydrofracturing switches Darcy faces between tight and fractured permeabilities, creating two-state cycles.

When dynamic hydrofracturing is inactive or no pore water is present (with `solver.anderson_depth > 0` and `poroelasticity.theta_frac = 1.0`), the inner plastic loop suppresses yielding oscillations with undamped Type-II Anderson acceleration over the last $m$ fixed-point iterates ($m = 5$ by default) through a column-pivoted QR least-squares projection ([Walker and Ni, 2011](../reference/bibliography.md#Numerical-Methods-for-Nonlinear-Iterations); [Both et al., 2019](../reference/bibliography.md#Numerical-Methods-for-Nonlinear-Iterations)):

$$x_{k+1} = G(x_k) - \sum_{j=1}^{m_k}\gamma_j\left(\Delta x_j + \Delta f_j\right), \qquad f_k = G(x_k) - x_k$$

Here $x_k$ is the packed pressure and log-yielded viscosity state $(P_t, P_f, \ln\min(1, \eta/\eta_0))$, $G(x_k)$ is the output of one Stokes-Darcy solve and constitutive update, and $\gamma$ minimizes the weighted residual norm $\|w \odot (f_k - \Delta F\,\gamma)\|_2$.

When `poroelasticity.hydrofracture = true` with active pore water, `solver.anderson_depth > 0`, and `poroelasticity.theta_frac = 1.0`, tensile yielding pushes the viscosity target steeply toward `etamin` as $P_{\mathrm{eff}} \to -\sigma_t$.
At the same threshold, Darcy face resistances drop steeply as tensile overpressure exceeds $\sigma_t$.
Global affine extrapolation can overshoot these steep transitions.
Therefore, the coupled hydrofracture-plasticity loop runs per-component adaptive sign-flip trust-radius relaxation in dimensionless log-state $(\ln\min(1, \eta/\eta_0), \ln(r_x/R_x), \ln(r_y/R_y))$:

$$x_{k+1,i} = x_{k,i} + \Delta x_{k,i}, \qquad \Delta x_{k,i} = \mathrm{sign}(f_{k,i})\min\!\left(s_i,\;\beta_i\min(|f_{k,i}|, c)\right)$$

Each component $i$ adapts its own damping weight $\beta_i$ and trust-radius cap $s_i$ from consecutive residuals $f_{k,i} = G_i(x_k) - x_{k,i}$.
When $f_{k,i}$ reverses sign, the component multiplies $\beta_i$ by $0.65$ down to its floor $1.0\times 10^{-3}$.
If the previous realized step overshot the root ($|\Delta x_{k-1,i}| > 10^{-12}$ with opposite sign to $f_{k,i}$), the component takes the bracket midpoint $\Delta x_{k,i} = -0.5\,\Delta x_{k-1,i}$ and tightens $s_i$ to $\min(s_i, |\Delta x_{k,i}|)$.
If the sign flip occurred without self-overshoot, the component halves $s_i$ (floored at $\min(c, \max(10^{-8}, 10^{-4}c))$) and applies the capped step above.
After two consecutive matching-sign residual comparisons (starting on the third same-sign residual), the component expands $s_i$ by $1.5$ and multiplies $\beta_i$ by $1.25$ up to component ceilings.
During outer thermochemical passes within the same step, the loop warm-starts $(r_x, r_y)$ from the previous converged outer pass after re-clamping to current base resistances.
Every new time step or rollback retry resets the resistances cold.
Physical bounds clamp every updated viscosity and face resistance.
Exiting requires both yield convergence ($\mathrm{YERRNOD} < \texttt{yerrmax}$) and active-face log-resistance consistency ($\max|\ln(r_{\mathrm{raw}}/r_{\mathrm{eff}})| < 0.05$).

!!! details "State encoding, safeguards, stall counter, and surface venting refresh"
    With `solver.anderson_depth = 5` (`0` or `poroelasticity.theta_frac < 1` runs plain Picard), the non-hydrofracture path packs $x_k = (P_t, P_f, s)$ with $s = \ln\min(1, \eta/\eta_0)$ (resetting $s \ge -10^{-12}$ to $\eta_0$ and clamping $\eta_0 e^s$ to $[\texttt{etamin}, \max(\texttt{etamin}, \min(\texttt{etamax}, \eta_0))]$), weighted by $1/\max(\mathrm{RMS}(P), 1\;\text{Pa})$ on interior pressures.
    In that path, weights $\max|\gamma_j| \ge 10^3$ or non-finite states fall back to the Picard iterate and clear history.
    The coupled hydrofracture path packs $x_k = (\ln\min(1, \eta/\eta_0), \ln(r_x/R_x), \ln(r_y/R_y))$ over active internal Darcy faces with initial damping $\beta_{\eta,0} = 0.5$ (ceiling $1.0$), $\beta_{r,0} = 0.3$ (ceiling $0.6$), floor $\beta_{\min} = 10^{-3}$, and per-pass residual cap $c = 1.5$.
    On a cold start (`titer = 1`), pass 1 applies one damped resistance step from pre-solve pressures; on `titer > 1` within the same step, carried $(r_x, r_y)$ are re-clamped to $[r_{\min}, \max(R_0, r_{\min})]$ without a pass-0 jump, where $r_{\min} = \max(R_0\,k_{\phi} / \max(k_{\phi}, \texttt{k\_frac\_max}), r_{\mathrm{floor}})$ and $r_{\mathrm{floor}} = \texttt{rx\_floor\_prefactor}/\texttt{k\_frac\_max}$ (unpacking in log-state applies $r_{\mathrm{floor}}$ before the face-specific permeability ceiling projection).
    At exit, the $\Delta\ln r < 0.05$ check bounds the residual relative mismatch between assembled Darcy face resistances and post-solve constitutive values to at most about 5 % ($e^{0.05} - 1 \approx 5.1\;\%$) on active internal faces.
    A non-finite coupled state stops the loop immediately as not converged; a mid-pass $\Delta t$ cut resets relaxation history, trust radii, and the stall counter before continuing at the smaller $\Delta t$.
    The Anderson method uses $\mathrm{YERRNOD}$ as the measure of convergence.
    Plain Picard iteration (`solver.anderson_depth = 0`) skips the Anderson stall check.
    The coupled hydrofracture method uses $\max(\mathrm{YERRNOD}/\texttt{yerrmax}, \Delta\ln r / \texttt{hf\_tol})$, with $\texttt{hf\_tol} = 0.05$ by default.
    A decrease counts as progress if it exceeds $10^{-12}$ of the best value at the last such decrease.
    The loop stops after `solver.plastic_stall_passes` consecutive passes without progress (1000 by default).
    If the [inner loop](#Outer-Thermochemical-and-Inner-Plastic-Loops) cannot use the joint solve or that solve fails, Erebus retries with a shorter step.
    When `venting.active = true`, each pass repeats its linear solve until the state of every vent (closed, open or limited) belongs to the solved pressures (`settle_vents!`), and only then updates the viscosities and the face resistances.
    A surface crack opens with the pressures of the solve before.

**Where this is checked.** `test/test_numerics.jl`, `test/test_hydrofracture_stability.jl`, and `test/test_simulation_modular_steps.jl`.

### Rescue Mode for Stagnant Hydrofracture Solves

During strong overpressure transients, a Darcy face can take a tiny step and reverse residual sign when a neighbour shifts pore pressure.
Ordinary bracket bisection treats that reversal as a local root bracket, shrinks the trust radius to half the tiny step, and pins the face.
Long same-sign half-cycles along coupled fracture faces can also re-inflate the damping weight and trust radius before each reversal.

To preserve normal convergence, the coupled loop keeps its default update until `100` consecutive passes fail to improve the merit.
A pass improves the merit when the relative drop below the last qualifying best value strictly exceeds $10^{-12}$ with a finite best recorded.
Each pass checks finiteness first.
A finite converged pass exits the loop (clearing relaxation and cycle history if the time step changed).
A finite unconverged pass with another iteration available runs cycle detection, stall recording, and the relaxation step that latches rescue mode, except when an accepted monolithic Newton jump synchronizes the state and advances directly to the next pass while preserving stall counters.
When cycle detection is enabled (`plastic_cycle_window > 0`), an uninterrupted periodic cycle of tracked period $p \in [1, 10]$ starting at pass 1 stops first if $\max(\texttt{plastic\_cycle\_window}, 3p) + p \le 101$.
Solves with `solver.plastic_stall_passes <= 100` also stop before rescue can activate.
Once stagnation reaches `100` passes with a finite best merit, rescue latches on until reset, a non-finite exit, or a time-step change exceeding a relative $10^{-12}$.
A mid-loop time-step change resets both relaxation and cycle history before running the cycle check and stall recorder on the new step.
A non-finite field, yield residual, or convergence merit clears both relaxation and cycle history before stopping the loop.
Any trust radius already below its floor on rescue entry recovers geometrically at $1.5\times$ per same-sign growth pass without jumping upward.

In rescue mode, each component counts its own sign flips from activation onward, and two safeguards modify flip handling and growth.
- **Heuristic moving-target slope guard.**
  A component keeps ordinary midpoint bisection on its first rescue reversal so genuine steep brackets stay intact.
  From the second rescue reversal onward, bisection runs only when $|f_{k,i} - f_{k-1,i}| / |\Delta x_{k-1,i}| \le \lambda_{\max}$ with $\lambda_{\max} = 1.0\times 10^6$ (`1.0e6`), evaluated in `Float64`.
  Rejected flips halve the trust radius down to the smaller of the component floor and the inherited radius.
- **Flip-decayed resistance ceilings.**
  For Darcy face resistances only, the decay factor $d = 0.8^{\min(n_{\mathrm{flip},i},\,45)}$ scales the damping and trust-radius ceilings as $\beta_{\mathrm{ceil},i} = \max(0.002, 0.6\,d)$ and $s_{\mathrm{ceil},i} = \max(0.002, 1.5\,d)$.
  Both ceilings stay clamped inside each component's valid bounds and saturate at `0.002` by flip `26` for damping and flip `30` for trust radius.
  Viscosity components keep their original growth ceilings (`1.0` and `1.5`) and remain subject to sign-flip damping, bisection, and cycle detection.

The cycle tracker monitors a scalar rescue generation counter that increments by `1` at most once per pass on activation or when an effective resistance ceiling strictly decreases.
The coupled loop resets cycle history whenever that counter changes.
Viscosity flips and resistance flips after both ceilings reach `0.002` leave the counter unchanged so genuine stationary cycles still stop.

**Known limits.**
- The `1.0e6` slope check is a local heuristic rather than an exact test of own-component versus neighbour-induced reversals.
- From the second rescue reversal onward, it rejects genuine brackets steeper than `1.0e6` and can accept neighbour jumps at or below `1.0e6`.
- Permanent resistance ceiling decay can raise iteration counts on borderline slowly converging solves once rescue activates past `100` stalled passes.
- When multiple fracture states satisfy the convergence tolerances, rescue can converge to a different valid state than unrescued relaxation.
- Persistent open-fracture oscillations that fail to improve the merit for `solver.plastic_stall_passes` consecutive passes go to the joint solution below.
  If that fails, the step falls back to snapshot rollback and time-step reduction (or stops once the reduction budget runs out).

**Where this is checked.** `test/test_numerics.jl` and `test/test_hydrofracture_stability.jl`.

### Monolithic Sparse Newton Acceleration for Hydrofracturing

Along connected vertical hydrofracture chimneys, opening one Darcy face transfers pore-fluid overpressure into neighbouring faces.
This pressure coupling creates unstable fixed-point modes where decoupled log-resistance updates stall after plastic yielding settles.
When `solver.hydromech_solver = :direct` (`:umfpack` or `:mkl_pardiso`), the coupled hydrofracture loop accelerates those fixed-viscosity solves with an exact monolithic sparse Newton solver.
Eligibility begins at pass `20` (default `newton_after = 20`, disabled by `typemax(Int)` in direct calls to `solve_stokes_darcy!`).
On each eligible pass, the loop requires three conditions: the yield-stress check passes (`YERRNOD < solver.yerrmax` [Pa] over the union of previously and currently yielding nodes, or that union is empty), $\Delta\ln r \ge \texttt{hf\_tol}$, and another ordinary pass remains.

Holding the current rock viscosity fixed, the solver targets the hydromechanical state vector $u$ and active face log-resistances $z = \ln(r / r_0)$:

$$F(u, z) = L(e^z)\,u - R(e^z) = 0, \qquad G(u, z) = z - \ln\!\left(r_{\mathrm{raw}}(u) / r_0\right) = 0$$

The vector $u$ packs solid velocities ($v_x, v_y$ [m/s]), scaled pressures ($P_t / \texttt{Kcont}, P_f / \texttt{Kcont}$ [-]), and Darcy fluxes ($q_{xD}, q_{yD}$ [m/s]) in the 6-variable form.
Here `Kcont` [Pa] is the continuity pressure scaling factor, $P_t$ [Pa] is total pressure, and $P_f$ [Pa] is pore-fluid pressure.
The operator $L(e^z)$ and right-hand side $R(e^z)$ represent the discrete Stokes-Darcy system at effective resistances $r = r_0 e^z$ [Pa s / m²].
Here $r_0$ [Pa s / m²] is the baseline matrix resistance and $r_{\mathrm{raw}}(u)$ [Pa s / m²] is the constitutive resistance evaluated from $u$.
Let $\delta z_{\mathrm{raw}} = \ln(r_{\mathrm{raw}}(u) / r)$ denote the dimensionless log-resistance mismatch, let $F_z = \partial F / \partial z$, and let $G_u = -\partial(\ln r_{\mathrm{raw}}) / \partial u$.
Eliminating the linearized resistance increment $\Delta z = \delta z_{\mathrm{raw}} - G_u\,\Delta u$ yields one sparse linear system for the state update $\Delta u$:

$$\left(L(e^z) + J_{\mathrm{hf}}(u, z)\right)\Delta u = -F(u, z) - F_z\,\delta z_{\mathrm{raw}}, \qquad J_{\mathrm{hf}} = -F_z\,G_u$$

Each active open unsaturated face contributes to $G_u$ through the analytical derivative $\partial(\ln r_{\mathrm{raw}})/\partial P_{\mathrm{eff}}$ [Pa⁻¹], where $P_{\mathrm{eff}} = P_t - P_f$ [Pa] is the Terzaghi effective pressure.
In the 4-variable condensed form, $J_{\mathrm{hf}}$ differentiates the Darcy flux divergence inside fluid continuity rows using Cartesian or spherical continuity face weights.
In the 6-variable full form, $J_{\mathrm{hf}}$ differentiates the Darcy resistance term $r q_D$ directly inside each horizontal and vertical Darcy momentum row.
Every trial assembly keeps the states and permeabilities of the surface vents fixed and solves through temporary factorization caches so `ws.hydromech_cache` stays untouched.

The monolithic solver tries up to three exact-physics sub-solvers in sequence:
1. **Direct sparse Newton** solves the reduced system $F(u, \ln(r_{\mathrm{raw}}(u)/r_0)) = 0$ ($\delta z_{\mathrm{raw}} = 0$) with component-peak residual-norm scaling and Armijo backtracking (`8` iterations maximum).
   It accepts a trial when the row-scaled Euclidean norm satisfies Armijo decrease or the row-scaled infinity norm drops below `1.0e-8`.
2. **Coupled Schur-Newton** starts from the smooth pre-jump resistances $(r_x, r_y)$ and updates $(u, z)$ jointly with a `0.75` log-step trust cap (`14` iterations maximum).
   An unmodified verification solve checks the candidate; if that candidate stays finite but misses `hf_tol`, a direct Newton polish (`8` iterations maximum) follows.
3. **Isolated resistance-only adaptive relaxation** runs an initial verification solve followed by up to `4` bursts of `40` adaptive updates (with one verification solve after each update) using an isolated rescue-mode `AdaptiveRelaxationState` on resistances alone.
   It returns immediately when any verification passes; otherwise a direct Newton polish (`8` iterations maximum) runs after each burst, and a Schur-Newton polish (`10` iterations maximum) also runs from burst `2` onward.

An unmodified $L(e^z)\,u = R(e^z)$ verification solve checks every candidate before acceptance.
Acceptance requires finite fields and venting rates, strictly positive resistances in the inclusive constitutive floor-to-ceiling interval on all active non-dry faces, a row-scaled linear residual below `1.0e-8`, and $\Delta\ln r < \texttt{hf\_tol}$.
On failure or any exception, the solver releases both temporary caches independently and restores all grid, resistance, dry-mask, matrix, initialization-metadata, and right-hand-side buffers atomically.
Recognized direct-solver numerical failures fall back cleanly to later sub-solvers or outer adaptive relaxation.
Interrupts and unexpected programming errors rethrow after rollback and cache cleanup without masking the primary exception.
After an accepted Newton jump, the loop keeps existing damping weights, trust radii, flip counts, rescue latch, and stall counters.
It clears step-history buffers and cycle tracking, then tests joint convergence on the next ordinary pass.
If a post-Newton pass does not close the loop or a Newton attempt fails, the retry interval doubles up to `250` passes while ordinary adaptive relaxation continues.
If a post-Newton pass fails because `YERRNOD` rises back above `solver.yerrmax` and rescue mode activates independently, frozen-viscosity Newton pauses until a time-step cut resets the loop.
A mid-loop time-step cut resets adaptive history, cycle tracking, and the Newton schedule before any Newton eligibility check.

**Known limits.**
- Production TOML configurations always use the default `newton_after = 20`; disabling Newton requires passing `newton_after = typemax(Int)` directly in Julia.
- The monolithic solver runs only for direct linear solves (`:umfpack` and `:mkl_pardiso`).
  Eligible coupled iterative hydrofracture runs (`anderson_depth > 0` and `theta_frac == 1.0`) skip Newton and use adaptive relaxation alone, while other iterative settings fall back to plain Picard.
  Configuration validation rejects matrix-free hydrofracturing.
- The states and permeabilities of the surface vents stay fixed inside each Newton attempt, and the next ordinary pass sets them again.
- On open unsaturated faces with positive enhancement (`kappa_frac > 0`), sublinear fracture exponents ($\gamma_{\mathrm{frac}} < 1$ at `ramp_width = 0.0`, or $\gamma_{\mathrm{frac}} < 0.5$ at `ramp_width > 0.0`) have a singular analytical derivative as $x = (-P_{\mathrm{eff}} - \sigma_t)/\sigma_t \to 0^+$, where $\sigma_t$ [Pa] is the tensile strength and $\gamma_{\mathrm{frac}}$ [-] is the fracture exponent.
  Near onset the finite derivative can grow very large (with non-finite values falling back to zero), so convergence relies on backtracking and trust-capped Schur-Newton.
- When rock viscosity and fracture resistance oscillate together so every frozen-viscosity jump re-triggers yielding, Newton backs off exponentially and yields to joint adaptive rescue once stagnation triggers rescue mode.
  The joint solution of the next section treats these states when the rescue mode does not close them either.

**Where this is checked.** `test/test_hydrofracture_stability.jl` and `test/test_direct_solver_cache.jl`.

### Joint Solution of Flow, Yield Viscosity, and Fracture Resistance

Some states make the ordinary passes repeat or stall although the equations have a solution.
The joint solve is the last attempt in such a state, before the step is repeated with a shorter time step.
It solves for the flow, the viscosity of the yielding rock and the resistance of the fractured faces at the same time.

**Why the ordinary passes can fail.**
An ordinary pass computes the flow at fixed viscosity and resistance, and then a new viscosity and resistance from that flow.
A solution is a state that a pass leaves unchanged.
Close to a solution, a pass without damping changes a small error by a fixed matrix, the derivative of the pass.
When this matrix has an eigenvalue with a real part above 1, the passes move away from the solution.
A common damping factor for all updates cannot change that.

A fractured face shows the cause.
The face opens when the overpressure exceeds the tensile strength.
Its resistance then drops steeply: with the default `poroelasticity.kappa_frac = 1000` and the default linear law, an overpressure 1 % above the strength divides it by 11, unless the largest fracture permeability or the lowest resistance limits the drop.
The lower resistance changes the pressures on both sides of the face.
The face follows the mean overpressure of the two sides, which can react in two ways:
- The fluid leaves the overpressured side faster, the mean overpressure falls and the face closes again.
  If this reaction is strong, the passes swing between an open and a closed face.
- The fluid raises the pressure on the far side, the mean overpressure rises and the face opens further.
  If this reaction is strong, the same flow problem can have several solutions: a closed face, a partly open face and an open face.
  The [validation page](../validation/yield_fracture_solve.md) shows such a face, where a small error grows from pass to pass at the partly open solution.

**What the joint solve computes.**
The unknowns are the flow vector $u$ and, at each yielding node $i$, the logarithm $s_i = \ln(\eta_i / \eta_{0,i})$.
Here $\eta_i$ is the viscosity and $\eta_{0,i}$ the viscosity without yielding, both in Pa s.
The resistance of each face follows directly from $u$, so it needs no unknown of its own.
The solve looks for a zero of the flow equations and of the excess stress at the yielding nodes:

$$F(u, s) = L(s, r(u))\,u - R(s, r(u)) = 0, \qquad E_i(u, s) = \sigma_{\mathrm{II},i} - \sigma_{\mathrm{yield},i} = 0$$

Here $L$ is the matrix and $R$ the right-hand side of the Stokes-Darcy system.
The Darcy resistance $r(u)$, in Pa s / m², is that of the flow $u$.
The stress $\sigma_{\mathrm{II},i}$ and the yield stress $\sigma_{\mathrm{yield},i}$, both in Pa, also belong to that flow.
A Newton iteration solves both equations with one sparse matrix, which holds the derivatives of the two laws on their present branch (face open or closed, node yielding or not):

$$\begin{pmatrix} \partial F / \partial u & \partial F / \partial s \\ \partial E / \partial u & \partial E / \partial s \end{pmatrix} \begin{pmatrix} \Delta u \\ \Delta s \end{pmatrix} = - \begin{pmatrix} F \\ E \end{pmatrix}$$

Nodes enter the set of yielding nodes when their stress exceeds the yield stress, and leave it when their viscosity returns to $\eta_0$.

**When it runs.**
The loop calls the joint solve only where it would otherwise give up: when the passes repeat a cycle, when they stall, or when they reach `solver.max_plastic_iterations`.
A solve that the ordinary passes close never calls it.
A flow with values that are not finite does not start it either.

**Where it starts.**
A Newton iteration needs a good start.
The solve first tries three passes in this order: the pass with the smallest residual, the last pass, and the oldest of the last 80 passes.
A pass that has two of these roles is tried once, and a change of the time step starts a new list of passes.
The residual of a pass is the larger one of its yield residual and its resistance change, each divided by its limit.
For each start the solve accepts a step only when the step lowers the flow residual or the excess stress below that of each earlier iteration.
If all three fail, it tries them again with full steps, which need no decrease.
Each try takes at most 25 iterations.

The recent passes can all lie in a region from which the Newton iteration does not reach a solution, while an older pass leads to one.
If the three starts fail in both ways, the solve therefore tries passes from the whole history of the loop.
It takes up to `solver.joint_spread_starts` passes (8 by default), spread about evenly, and goes from the newest to the oldest.
It leaves out a pass with the same state as a start before it and takes the nearest other pass in its place.
Each of them gets one try with the decrease rule and one with full steps.
A value of 0 switches these further starts off.
A solve that one of the first three starts closes is the same with and without them.

The store for these passes has a fixed size, however long the loop runs.
It holds every $d$-th pass, with $d = 1$ at the start.
It can hold twice as many passes as there are further starts.
When it is full and the next $d$-th pass comes, it drops every second one and doubles $d$.
With the default this is at most 16 passes: about 100 MB on a grid of 513 by 513 nodes, next to about 500 MB for the last 80 passes.
All passes of a loop with 1700 passes would need about 11 GB.

**When a result counts.**
After each try with a valid flow, one ordinary pass judges the result with 3 limits:
- the yield residual `YERRNOD` is below `solver.yerrmax`;
- the resistance change $\Delta\ln r$ is below $\texttt{hf\_tol}$;
- no viscosity changes by $10^{-3}$ or more in $\ln \eta$.

The third limit finds a node that has a wrong viscosity but a stress close to its yield stress.
This pass does not use the weight `solver.etawt` of the old viscosity, because the weight would hide such an error.

With active vents (`venting.active = true`) a result must also meet a fourth limit.
The judging pass finds the state of each vent (closed, open or limited), but it takes the permeability of the vent from the pressures before the pass.
If the fracture of a vent opens, closes or changes in this pass, the solved flow has the wrong permeability at this vent.
The outflow is therefore computed again from the new pressures, and it must agree with that of the pass within 0.1 % at each vent.
Differences below $10^{-6}$ of the largest outflow do not count, so a vent with a very small outflow can differ by more than 0.1 %.
Only the judging pass of a joint solve checks this, and the ordinary passes do not.

If the pass rejects the result, all fields and the time step return to their values before the try.
If all tries fail, the step is repeated with at most half of the time step with which it was tried, up to `solver.max_dt_reductions` times.

The judging pass can shorten the time step, because it applies the [time-step limits](#Adaptive-Timestep-and-Cell-Limiters) to the new flow.
If it misses a limit after that, the ordinary passes go on from this state at the shorter step, with the new viscosity.
This needs a converged Newton iteration and at least one pass left before `solver.max_plastic_iterations`.
The pass that accepts a result comes on top of this number, so a time step can report one pass more.

**What the log reports.**
Each joint solve writes one log line, and `telemetry.csv` counts the joint solves ([Output Inspection](../howto/outputs.md#Joint-Solves-in-the-Telemetry-File)).
The line gives the start that closed, the number of tries that failed before it, the iterations of all tries, the residual and the stability of the accepted solution.
A start from the whole history has the name `spread_n`, where `n` is the number of the pass since the start of the loop or the last change of the time step.
The stability is the largest real part of the eigenvalues of the pass matrix described above.
A value above 1 means that ordinary passes with a common damping factor would leave this solution.
It is not the factor by which every error grows.

!!! details "Residual limits, step limits, and the pass matrix"
    The scaled flow residual of a row is the residual divided by $\sum_j |L_{ij}|\,u_{\max,j} + |R_i|$, where $u_{\max,j}$ is the largest absolute value of the same component of the flow, for example of the vertical velocity.
    The excess stress in the next two rules is that of the nodes whose viscosity can still reduce it, so a node at a viscosity limit does not count if it would have to go beyond this limit.
    A try ends when the largest scaled flow residual is below $10^{-8}$ and the largest excess stress is below $10^{-2}$ Pa.
    It also ends when that flow residual is below $10^{-8}$ and the root of the sum of the squared excess stresses is below 1 Pa, if no iteration is left or no smaller residual can be reached.
    The scales, the states of the vents and their permeabilities at the end state decide.
    If a state that met the limits misses them after this update, the iteration goes on as long as iterations are left.
    The iteration has converged if the yield residual of all yielding nodes, also of those at a limit, is then below `solver.yerrmax`.
    A step is shortened until it changes each $s_i$ by at most 3, or by at most 1 in the tries with full steps; then the viscosity limits apply.
    If a step is not accepted, the solve halves it, up to 15 lengths in total.
    A step that must lower a residual cannot raise the other one above 1000 times its start value (or 1000 times its limit: 1 for the flow, `solver.yerrmax` for the stress).
    At a limit of the viscosity (`solver.etamin`, `solver.etamax`) the derivative is the one that points into the allowed range.
    In the yield residual that `solver.yerrmax` limits, a node at `solver.etamin` with a stress above its yield stress counts as an excess, as in the ordinary loop.
    The pass matrix acts on $\ln \eta$ of the yielding nodes and $\ln r$ of the open faces, at fixed venting coefficients.
    Nodes at a viscosity limit and faces at the largest fracture permeability do not respond to a small change and are left out.
    It needs one factorisation of the flow matrix and one solution of a linear system for each of these nodes and faces.
    The time for its eigenvalues grows with the third power of their number, so they are not computed for more than 2000 nodes and faces.
    The value `index` in the log line is the sign of $\det(I - J)$, where $J$ is the pass matrix and $I$ the unit matrix.
    It is $-1$ when an odd number of real eigenvalues is above 1, and otherwise $1$.
    It is 0 when $I - J$ is singular or when the eigenvalues were not computed.

**Known limits.**
- The joint solve needs pore water, `poroelasticity.hydrofracture = true`, `solver.anderson_depth > 0`, `poroelasticity.theta_frac = 1.0` and a direct linear solver.
- When the equations have several solutions, the solve returns the first one that it reaches.
  Different start passes can lead to different solutions, and the accepted one can be unstable.
  The first note below gives the size of the differences in 1 time step.
- A yielding node whose viscosity without yielding is above `solver.etamax` cannot return to that viscosity inside the joint solve; `solver.etamax` is its highest value.
  The ordinary pass rejects the result if the stress there is too far below the yield stress for the yield limit.
- The starts do not reach every solution.
  A solve can fail although a solution exists, and the step is then repeated with a shorter time step.
- No coupled run with active vents has tested the joint solve yet, only tests on a small grid.
- A solve that fails with all starts costs up to 22 tries of 25 iterations each with the default number of further starts.
- The solve removes failures of the iteration only.
  A state without a solution still fails, for example if nodes at `solver.etamin` keep a stress so far above their yield stress that `YERRNOD` stays above `solver.yerrmax`.

!!! note "Several solutions in one failed time step"
    A body with a radius of 50 km on 65 by 65 nodes had a peak temperature of 906 K when a joint solve failed with all its 22 tries.
    The time step was 3914 yr.
    A separate test then made 192 further tries, from 96 stored passes and with up to 100 iterations each.
    The ordinary pass accepted 10 of the end states, and these form 9 different solutions.
    Two states count as the same solution when the logarithm of the viscosity differs by less than $10^{-3}$ at every node and the same nodes yield.
    Between 2 of these solutions the logarithm of the viscosity differs by more than 0.1 at 1 to 9 of the 4225 nodes.
    The largest difference at a single node is a factor of 1.4 to 51 in viscosity, depending on the pair.
    The run itself used none of them: it repeated the step with a smaller one.

    How the choice between these 9 solutions changes the later temperature was not measured.
    Two other checks are the nearest ones:
    - Four runs start from 4 solutions of another time step. Up to 910 K their mean temperatures differ from each other by at most 0.036 K, and from the reference run, which takes longer time steps, by at most 0.139 K ([Yielding and Fracture Solve](../validation/yield_fracture_solve.md)).
    - One time step of 601 yr was repeated 5 times with a relative noise of $10^{-12}$ on the marker temperatures. The peak temperatures agree within $10^{-6}$ K, and the largest pore pressures agree within 5 parts in $10^5$.

!!! note "Published results for viscoplastic flow"
    Failed iterations and solutions that are not unique are known from models of viscoplastic Stokes flow without pore fluid.
    With a yield stress that depends on the dynamic pressure, Newton iterations often fail, because the matrix of derivatives becomes singular ([Spiegelman et al., 2016](../reference/bibliography.md#Numerical-Methods-for-Nonlinear-Iterations)).
    The same work shows that a purely plastic layer in simple shear with a constant yield stress has infinitely many solutions, and that a viscous part in the law makes the solution unique.
    For a common viscosity law with a yield stress that does not depend on the dynamic pressure, a constant viscosity above 0, added to the law, makes the solution unique under suitable boundary conditions.
    Without it the solution is not necessarily unique ([Rudi et al., 2020](../reference/bibliography.md#Numerical-Methods-for-Nonlinear-Iterations)).
    These models have no fractured faces, so they do not explain the 9 solutions above.

**Where this is checked.** [Yielding and Fracture Solve](../validation/yield_fracture_solve.md) compares the solve with exact solutions, and with the yield law and the fracture law on a small grid.
`test/test_joint_yield_fracture.jl` checks the derivatives, the rollback, the vents and the pass matrix.

---

## Adaptive Timestep and Cell Limiters

### Solid, Fluid, and Rock-Halo Displacement Limits

Fast convection eddies inside the low-viscosity sticky-air buffer can restrict a global Courant step long after the rocky planetesimal interior has cooled and stiffened.
To prevent exterior air eddies from throttling secular cooling, the time-step controller enforces tight per-step displacement caps (5 % of a cell for solid flow, 15 % for pore-fluid seepage) on all rock cells and a 1-cell dilated protective halo.
Pure exterior sticky-air faces outside that halo can use an optional relaxed displacement cap.

### Porosity, Reaction, Segregation, and Re-Solve Consistency

Alongside velocity Courant bounds, four physical rate limiters cap every step $\Delta t$:
1. **Compaction porosity change** keeps single-step relative pore closure or dilation below 10 %.
2. **Serpentine reaction fluid release** bounds single-step dehydration water generation per cell.
3. **Core segregation subcycling** prevents a macro-step from exceeding the maximum allowed drift-flux subcycle count.
4. **Upwind fluid heat inflow** keeps the four-face Darcy thermal Courant sum at or below 1 so upwind advection never creates artificial temperature extrema.

Because Maxwell viscoelasticity and Biot poroelastic storage depend explicitly on $1/\Delta t$ inside the Stokes-Darcy matrix, whenever any limiter cuts $\Delta t$ after a flow solve, the Stokes-Darcy system immediately re-assembles and re-solves at the accepted smaller $\Delta t$.

!!! details "Courant inequalities, rock-halo dilation, and hydrofracture/venting cell budgets"
    In `compute_adaptive_timestep` ($\Delta t \in [1\;\text{s}, \Delta t_{\mathrm{longest}}]$), rock-halo faces (`ws.rock_halo_p`, dilated by 1 cell including diagonals via `update_rock_halo_mask!`) enforce $\Delta t\max|v_s| \le \texttt{time.dxymax}\,\Delta x$ (`0.05`) and $\Delta t\max|v_f| \le \texttt{time.dxymax\_fluid}\,\Delta x$ (`0.15`), while exterior air faces allow `time.dxymax_air` (up to `0.5` when $> \texttt{dxymax}$).
    Additional caps enforce $\Delta t \le \texttt{solver.dphimax}/\max|a_{\phi}|$ (`0.1`), $\Delta t \le \texttt{cfl\_reaction}\cdot\texttt{dphi\_reaction\_max}/\max|\mathrm{DQPF}|$ ($0.5\times 0.01$), $\Delta t \le \texttt{cfl\_settling}\cdot\min(\Delta x,\Delta y)/\max v_{\mathrm{seg}}\times\texttt{max\_subcycles}$, and $\Delta t \le 1/\max(\texttt{fluid\_advection\_inflow\_rate})$, triggering `postprocess_hydromechanical_solution!` re-solve whenever $\Delta t < \Delta t_{\mathrm{solve}}$.
    Darcy frictional heating uses hydrofracture-scaled resistance $R_{\mathrm{eff}} q_D^2$, and all vent faces of a surface cell share 1 limit $S_\mathrm{max}$ for the vented water ([Boundary Pressure Drainage](degassing_and_venting.md#Boundary-Pressure-Drainage,-Ice-Sealing,-and-Cold-Trap-Back-Pressure)).
    If the states of the vents do not settle within 20 repeated solves, the step does not converge, and the run repeats it with a shorter time step.

**Where this is checked.** `test/test_highres_stokes_skip.jl`, `test/test_numerics.jl`, `test/test_dehydration_darcy_coupling.jl`, and `test/test_venting_darcy_sink.jl`.

### Thermal Subcycles and Apparent-Heat-Capacity Lag

Whenever an implicit thermal solve changes any nodal temperature by more than the maximum allowed step increment (20 K by default), the time step scales down proportionally so phase boundaries are not skipped over in a single step.
Because silicate fusion apparent heat capacity evaluates from step-start marker temperatures without outer enthalpy iteration, a marker crossing the silicate solidus or liquidus registers the heat-capacity jump one step later, incurring a first-order $\mathcal{O}(\Delta t)$ enthalpy lag bounded by that maximum temperature step (`time.DTmax` in [Configuration Schema](../reference/config_schema.md)).

**Where this is checked.** [Melting Shell](../validation/melting_shell.md).

---

## Quiescent Stokes-Darcy Solve Skipping

### Reference-State Reuse and Automatic Full-Solve Fallback

During late million-year secular cooling, a solidified planetesimal is often subsolidus, unfractured, non-reacting, and nearly motionless, yet factoring the Stokes-Darcy matrix still dominates wall-clock cost on $1025\times 1025$ grids.
When quiescent Stokes-Darcy skipping is enabled, eligible cooling steps reuse the velocity, pressure, Darcy flux, and vent rate fields from the most recent full solve while still advancing viscoelastic stresses, adaptive Courant checks, and implicit thermal cooling.
If any post-check detects plastic yielding, hydrofracture opening, surface venting over-drainage, or a time-step cut, the skip aborts immediately, restores pre-check state, and executes a full matrix solve.

### Ten Safety Conditions for Skipping a Flow Solve

On the first outer pass, reuse requires all ten conditions.
While reuse continues, each later pass checks condition 5 before it tries reuse again.
After a full flow solve, all later passes of that step also solve for flow.
Each attempt to reuse the solution includes checks on the proposed time step, yield and fracture.
Active surface vents require further checks on every such pass.

The solver checks yield and volume sources across the grid.
The reference is the last full flow solution that the solver stored for reuse.
The solver selects pressure nodes in rock and a surrounding layer one cell wide to form a mask.
The solver uses this mask for temperature, displacement, stress, porosity and compaction viscosity.
It checks shear viscosity at a cell corner (a basic node) only if the mask includes all four adjacent pressure nodes.

1. Step 2 and any pause after velocity drift are over.
   The step writes no checkpoint and fewer than 10 consecutive steps used the same solution.
2. The step number exceeds the reference step number.
   The step advances without a retry or resynchronization after accretion.
3. Neither the reference solution nor the grid shows plastic yield or hydrofracture.
   The previous step needed at most one flow pass per outer iteration.
4. Radius and ambient pressure stay within tolerance of the reference.
5. Dehydration, solid reactions and active surface vents each change the volume by at most $10^{-4}$ of the cell volume per step.
   A [steam loss array](governing_equations.md#Solid-Momentum-and-Mass-Continuity) in `ws.hydromech.steam_loss` prevents reuse, even with zero rates.
   The first step without the array must compute a fresh solution.
   Later steps can reuse that solution if all ten conditions hold.
6. Rock stays below its solidus, with no silicate melt and negligible segregation speed.
7. The magnitude of the viscoelastic stress increment due to the strain rate is at most $25\;\text{kPa}$ per step.
8. Rock displacement summed since the reference, including this step, stays within 0.05 cells.
   Fluid displacement stays within 0.05 cells in this step alone.
9. Temperature changes by at most 5 K from the reference.
   Absolute changes in the natural logarithms of porosity and viscosity stay within 0.05 and 0.10, respectively.
10. The last step needed no thermal `DTmax` cut.
    If the next full solve shows velocity drift above $2\times 10^{-3}$ cells per step, the solver pauses reuse for at least two steps.

### Extra checks for surface vents

With active surface vents, the set of cells in the body must match that of the last solve.
A vent cell lies in the body and shares a face with the air.
Cells with prescribed pressure cannot hold a vent.
The solver applies the following checks to each vent cell.

- A vent needs a new solve if the last pressure solve used the water-limited state for that vent.
- At the last vent rate, the outflow over the proposed step must fit the available water supply.
  The supply is the liquid water available above the minimum porosity plus the net inflow over the step.
  If the outflow exceeds this supply, Erebus solves for flow again.
- For partly or fully melted pore water, the solver compares the natural logarithms of the melted fractions.
  With the default settings, the absolute difference from the last solve must be at most 0.10.
  A cell that starts to melt or freezes completely needs a new solve.
  A cell that stays frozen passes this check.

!!! details "Configuration keys and checkpoint state (solver.stokes_skip_active)"
    Enable via `solver.stokes_skip_active = true` (default `false`; [High-Resolution Cluster Runs](../howto/high_resolution_cluster_runs.md)).
    Thresholds in `_can_skip_stokes_darcy` (`ws.stokes_skip`) are `stokes_skip_max_interval = 10`, `stokes_skip_max_dphi_rxn = 1e-4`, `stokes_skip_max_v_seg = 1e-12 m/s`, `stokes_skip_max_ve_stress_Pa = 2.5e4 Pa`, `stokes_skip_max_disp_cells = 5e-2`, `stokes_skip_max_dT_K = 5.0 K`, `stokes_skip_max_dlog_phi = 0.05`, `stokes_skip_max_dlog_eta = 0.10`, and `stokes_skip_max_vel_err_cells = 2e-3` (`stokes_skip_max_dlog_eta` also limits the melted fraction of the surface cells, in `_solved_vent_rate_holds`; `output.savematstep` triggers full solves; `ws.stokes_skip` resets on restart while `state.accumulators.stokes_skips_total` persists).

**Known limits.**
- Skipped steps hold small cooling buoyancy changes fixed until the next full solve and bound state drift rather than cumulative trajectory error.
- Trajectories depend on checkpoint cadence because checkpoint steps always run a full solve and restarts reset the cached reference state.

**Where this is checked.** `test/test_highres_stokes_skip.jl`, `test/test_steam_loss.jl` and `test/test_rock_and_ice_volume.jl` for the melted fraction of the surface cells.
