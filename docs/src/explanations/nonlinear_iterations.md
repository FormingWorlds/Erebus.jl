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

If either nonlinear loop fails to converge, the solver restores the state at the start of the step.
It retries with the smaller of half the target time step and the next step proposed by the solver.
The plastic loop can fail if it stalls, reaches the iteration limit or cycles between yield or fracture states.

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
    The solver restores the snapshot and retries with the smaller of half the target step and the proposed next step.
    When `venting.active = true`, surface venting evaluates from the previous-pass pressures inside the linear solve (outside the inner convergence residual) and refreshes from the converged pressures immediately on exit (`_refresh_venting_rate!`).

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
- Persistent open-fracture oscillations that fail to improve the merit for `solver.plastic_stall_passes` consecutive passes fall back to snapshot rollback and time-step reduction (or stop once the reduction budget runs out).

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
Every trial assembly keeps surface-venting presolve pressures fixed and solves through temporary factorization caches so `ws.hydromech_cache` stays untouched.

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
- Surface venting stays frozen at presolve pressures inside each Newton attempt and refreshes on the next ordinary assembly and on successful convergence.
- On open unsaturated faces with positive enhancement (`kappa_frac > 0`), sublinear fracture exponents ($\gamma_{\mathrm{frac}} < 1$ at `ramp_width = 0.0`, or $\gamma_{\mathrm{frac}} < 0.5$ at `ramp_width > 0.0`) have a singular analytical derivative as $x = (-P_{\mathrm{eff}} - \sigma_t)/\sigma_t \to 0^+$, where $\sigma_t$ [Pa] is the tensile strength and $\gamma_{\mathrm{frac}}$ [-] is the fracture exponent.
  Near onset the finite derivative can grow very large (with non-finite values falling back to zero), so convergence relies on backtracking and trust-capped Schur-Newton.
- When rock viscosity and fracture resistance oscillate together so every frozen-viscosity jump re-triggers yielding, Newton backs off exponentially and yields to joint adaptive rescue once stagnation triggers rescue mode.

**Where this is checked.** `test/test_hydrofracture_stability.jl` and `test/test_direct_solver_cache.jl`.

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
    Darcy frictional heating uses hydrofracture-scaled resistance $R_{\mathrm{eff}} q_D^2$, and all open faces of a surface cell share 1 limit $S_{\max} = w_\mathrm{max}/\Delta t$ for the vented water ([Boundary Pressure Drainage](degassing_and_venting.md#Boundary-Pressure-Drainage,-Ice-Sealing,-and-Cold-Trap-Back-Pressure)).
    If this limit still cuts more than $10^{-6}$ of a cell volume after 20 passes for the vents alone, the step does not converge, and the run repeats it with a shorter time step.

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
If that pass reuses the flow solution, later passes recheck only condition 5 while reuse continues.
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

!!! details "Configuration keys and checkpoint state (solver.stokes_skip_active)"
    Enable via `solver.stokes_skip_active = true` (default `false`; [High-Resolution Cluster Runs](../howto/high_resolution_cluster_runs.md)).
    Thresholds in `_can_skip_stokes_darcy` (`ws.stokes_skip`) are `stokes_skip_max_interval = 10`, `stokes_skip_max_dphi_rxn = 1e-4`, `stokes_skip_max_v_seg = 1e-12 m/s`, `stokes_skip_max_ve_stress_Pa = 2.5e4 Pa`, `stokes_skip_max_disp_cells = 5e-2`, `stokes_skip_max_dT_K = 5.0 K`, `stokes_skip_max_dlog_phi = 0.05`, `stokes_skip_max_dlog_eta = 0.10`, and `stokes_skip_max_vel_err_cells = 2e-3` (`output.savematstep` triggers full solves; `ws.stokes_skip` resets on restart while `state.accumulators.stokes_skips_total` persists).

**Known limits.**
- Skipped steps hold small cooling buoyancy changes fixed until the next full solve and bound state drift rather than cumulative trajectory error.
- Trajectories depend on checkpoint cadence because checkpoint steps always run a full solve and restarts reset the cached reference state.

**Where this is checked.** `test/test_highres_stokes_skip.jl` and `test/test_steam_loss.jl`.
