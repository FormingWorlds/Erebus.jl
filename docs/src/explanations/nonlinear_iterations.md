# Nonlinear Iterations and Timestep Control

How does `Erebus.jl` converge coupled nonlinearities inside one time step, and how does it choose $\Delta t$?
Each step resolves nonlinearities in two nested loops: an outer loop for temperature, reactions, and pore pressure, and an inner loop for plastic yielding.
This page explains both loops, the adaptive limits on $\Delta t$, and the ten skip conditions for quiescent Stokes-Darcy steps.

Linear system assembly appears in [Linear System Solvers](linear_solvers.md).
Boundary conditions appear in [Boundary Conditions & Limits](boundary_conditions_and_limits.md).

---

## Nested Picard and Anderson Plastic Iterations

### Outer Thermochemical and Inner Plastic Loops

How does `Erebus.jl` resolve state-dependent viscosities, hydrofracture resistances, and phase reactions during one time step?
The short answer: `Erebus.jl` uses two nested loops.
The outer thermochemical loop (`titer`) iterates reaction rates, Darcy pressures, and temperatures, while the inner plastic loop (`iplast`) adjusts yielded viscosities until the root-mean-square (RMS) yield residual falls below `solver.yerrmax`.
If either loop fails to converge, the step rolls back to `StepSnapshot`.

On each outer pass (`solve_thermomechanical_iterations!`, capped at `solver.max_thermochemical_iterations = 50`), `titer` updates step-averaged radiogenic heating whenever `state.dt` changes and checks pore-pressure (`reaction.pferrmax`), thermal-enthalpy (`reaction.tkerrmax`), and $\Delta T_\max$ (`time.DTmax`) tolerances ([Model Overview](model_overview.md#Outer-Iteration-and-Timestep-Control)).
Inside Stage 5 (`solve_stokes_darcy!`), `iplast` iterates over all $N_\mathrm{yield}$ plastic basic nodes until the dimensional stress residual satisfies:

$$\mathrm{YERRNOD} = \sqrt{\frac{1}{N_\mathrm{yield}}\sum_{i \in \mathrm{yield}}\left(\sigma_{\mathrm{II},i} - \sigma_{\mathrm{yield},i}\right)^2} < \texttt{yerrmax}$$

The default `solver.yerrmax` is $100.0\;\text{Pa}$.
The inner loop stops early as non-converged if `iplast` reaches `solver.max_plastic_iterations` (`10000`), stagnates under Anderson acceleration, or enters a periodic limit cycle of period $p \in \{1,\dots,10\}$ over $\max(\texttt{solver.plastic\_cycle\_window}, 3p)$ passes (default window `10`, `0` disables).
The cycle check stores $\max(\texttt{solver.plastic\_cycle\_window}, 30) + 11$ states (`41` at default `10`, $\approx 55\;\text{MB}$ at $129\times 129$) and compares $\eta$, yield flags, hydrofracture resistances, $\mathrm{YERRNOD}$, $\Delta t$, and field-max-normalized velocities, pressures, and fluxes to $10^{-9}$ against both pass $k - p$ and a fixed phase anchor.
Because $10^{-9}$ lies below `krylov_rtol = 1e-6`, the cycle stop acts in practice with the direct solver (values below $\sim 10^{-5}$ of a field maximum can vary by $10^{-4}$ unseen, while stopping cycles early leaves the step sequence unchanged).
On failure, `restore_step_state!` restores `StepSnapshot`, halves $\Delta t$, and retries up to `solver.max_dt_reductions` (`5`) before throwing `PlasticConvergenceError` or `ThermochemicalConvergenceError`.

**Where this is checked.** `test/test_numerics.jl` and `test/test_simulation_modular_steps.jl` test cycle detection, snapshot rollback, and error contracts.

### Anderson Acceleration of the Plastic Loop

Why do plain Picard passes oscillate under fluid overpressure, and how does Anderson acceleration stabilize them?
The short answer: tensile hydrofracturing and Mohr-Coulomb yielding can flip back and forth between two viscosity states.
Type-II Anderson acceleration combines the last $m$ fixed-point iterates via weighted QR least squares to converge without oscillation (Section 3 of [Walker and Ni, 2011](../reference/bibliography.md#Numerical-Methods-for-Nonlinear-Iterations); coupled porous-media application in [Both et al., 2019](../reference/bibliography.md#Numerical-Methods-for-Nonlinear-Iterations)).

Anderson acceleration combines the last $m$ fixed-point iterates into an extrapolated next guess, where $m$ is the history depth `solver.anderson_depth` (default `5`).
Let $G(x_k)$ denote one Stokes-Darcy solve and yield update acting on state vector $x_k = (P_t, P_f, s)$, where $s = \ln\min(1, \eta/\eta_0)$ encodes yielded basic-node viscosity relative to unyielded $\eta_0$.
With active history $m_k = \min(k, m)$, coefficients $\gamma_j$ minimize $\|W(f_k - \Delta F\,\gamma)\|_2$ for residual $f_k = G(x_k) - x_k$ and difference matrices $(\Delta X, \Delta F)$:

$$x_{k+1} = G(x_k) - \sum_{j=1}^{m_k}\gamma_j\left(\Delta x_j + \Delta f_j\right)$$

Valid-state and stagnation safeguards enforce physical bounds on every accelerated iterate:
- Yielding nodes pack to $s \le -2\times 10^{-12}$.
- Updated nodes with $s \ge -10^{-12}$ reset to unyielded $\eta = \eta_0$, while $s < -10^{-12}$ yields $\eta = \eta_0 e^s$ clamped to $[\texttt{etamin}, \max(\texttt{etamin}, \min(\texttt{etamax}, \eta_0))]$.
- Diagonal weights $W$ use $1/\max(\mathrm{RMS}(P), 1\;\text{Pa})$ on interior pressure nodes ($0$ on ghost nodes) and $1$ on $s$, solved via column-pivoted QR (dropping diagonal R entries below $10^{-12}$ of the maximum).
- Non-finite states or $\max_j|\gamma_j| \ge 10^3$ fall back to $x_{k+1} = G(x_k)$ and clear the history; a $\Delta t$ shift above $10^{-12}$ restarts history from that pass and resets the stall counter.
- If $\mathrm{YERRNOD}$ fails to improve below $(1 - 10^{-12})$ of its best value for `solver.plastic_stall_passes` (`1000`) passes, the attempt stops and halves $\Delta t$ (converged calls can take up to 3095 total passes, so stalling counts only passes since the last new minimum).
- When `poroelasticity.theta_frac < 1` or `solver.anderson_depth = 0`, plain Picard passes run instead (`anderson_depth` and `plastic_stall_passes` may be changed on a checkpoint restart).

!!! details "Measured pass counts on hydrothermal test configurations (direct solver, unasserted reference)"
    | Case | Depth | Failed calls | Plastic passes | Simulated time |
    |:---|:---|:---|:---|:---|
    | `hydrothermal_benchmark` (400 steps) | `0` / `5` | `104` / `23` | `57,059` / `110,339` | `0.02535` / `0.02904 Myr` |
    | `hydrothermal_reaction_on_64` (200 steps) | `0` / `5` | `44` / `31` | `85,433` / `125,186` | `1.601402` / `1.601476 Myr` |
    | `hydrothermal_reaction_on_128` (200 steps) | `0` / `5` | stops at step 110 (`PlasticConvergenceError`) / `16` | `-` / `56,077` | `-` / `1.60144 Myr` |

    On `hydrothermal_benchmark` at matched times, depths `0` and `5` agree to $1.2\times 10^{-4}\;\text{K}$ in $T$ and $0.22\%$ / $0.094\%$ of field maxima in $P_f$ / $P_t$; no unit test asserts these reference counts.

**Where this is checked.** `test/test_numerics.jl` and `test/test_simulation_modular_steps.jl` test Anderson QR updates, bounds, and convergence.

---

## Adaptive Timestep and Cell Limiters

### Solid, Fluid, and Rock-Halo Sticky-Air Displacement Limits

How does `compute_adaptive_timestep` bound marker and pore-fluid motion without letting fast sticky-air eddies stall a long planetesimal run?
The short answer: Courant displacement caps limit solid velocity (`time.dxymax = 0.05`) and pore-fluid seepage velocity (`time.dxymax_fluid = 0.15`) inside a 1-cell-dilated rock halo, while optional `time.dxymax_air` relaxes the bound in exterior sticky air.

For solid velocity $(v_x, v_y)$ and pore-fluid velocity $\mathbf{v}_f = \mathbf{q}_D/\phi + \mathbf{v}_s$, each rock-domain face enforces:

$$\Delta t \max|v_x| \le \texttt{dxymax}\,\Delta x, \quad \Delta t \max|v_y| \le \texttt{dxymax}\,\Delta y, \quad \Delta t \max|v_{x,f}| \le \texttt{dxymax\_fluid}\,\Delta x, \quad \Delta t \max|v_{y,f}| \le \texttt{dxymax\_fluid}\,\Delta y$$

Both `dxymax` and `dxymax_fluid` must lie in $(0, 1]$ (giving $|q_D|\Delta t/h \le 0.2\phi$ per individual face at defaults, while `fluid_advection_inflow_rate` separately bounds the 4-face inflow sum).
When `time.dxymax_air > time.dxymax` (default `0.0` is a sentinel that uses `dxymax` everywhere, capped at `0.5`), `update_rock_halo_mask!` flags the 4 P nodes around every rock marker (`tm < 3`) and dilates that mask by 1 cell including diagonals (`ws.rock_halo_p`).
Velocity faces touching `rock_halo_p` enforce `dxymax` and `dxymax_fluid`, whereas pure sticky-air faces outside the halo allow `dxymax_air` for solid flow and $\max(\texttt{dxymax\_fluid}, \texttt{dxymax\_air})$ for fluid flow.

**Where this is checked.** `test/test_highres_stokes_skip.jl` and `test/test_numerics.jl` test rock-halo dilation and Courant scaling.

### Porosity-Rate, Reaction, and Segregation Limits with Re-Solve Consistency

What additional physical rates constrain $\Delta t$, and why must the Stokes-Darcy matrix re-solve whenever $\Delta t$ shrinks?
The short answer: `compute_adaptive_timestep` also caps relative porosity change, dehydration fluid production, metal segregation subcycles, and upwind fluid heat inflow inside `[dt_min, dt_longest]`, and `postprocess_hydromechanical_solution!` immediately re-solves Stokes-Darcy at the reduced $\Delta t$ so viscoelastic and poroelastic operators stay time-consistent.

Four additional bounds clamp $\Delta t$ (inside `[1 s, dt_longest]`):
1. **Compaction porosity rate.** $\Delta t \le \texttt{solver.dphimax} / \max_\mathrm{interior}|a_\phi|$ (`dphimax = 0.1`, where $a_\phi$ is relative compaction rate including $-S_\mathrm{vent}$ and excluding pressure anchor cell $(2, 2)$).
2. **Reaction fluid rate.** $\Delta t \le \texttt{reaction.cfl\_reaction}\cdot\texttt{reaction.dphi\_reaction\_max}/\max|\mathrm{DQPF}|$ ($0.5\times 0.01$ by default).
3. **Segregation subcycle ceiling.** $\Delta t \le \texttt{coreformation.cfl\_settling}\cdot\min(\Delta x, \Delta y)/\max v_\mathrm{seg}\times\texttt{max\_subcycles}$, preventing subcycle truncation.
4. **Upwind fluid heat inflow.** $\Delta t \le 1 / \max(\texttt{fluid\_advection\_inflow\_rate})$.

Because viscoelastic viscosity $\eta_\mathrm{eff} = \eta G\Delta t/(\eta + G\Delta t)$, stress memory $Z_\mathrm{visc} = \eta/(\eta + G\Delta t)$, and poroelastic storage $1/\Delta t$ depend explicitly on $\Delta t$, any cut $\Delta t < \Delta t_\mathrm{solve}$ triggers an immediate Stokes-Darcy re-assembly and re-solve at the accepted $\Delta t$.

**Where this is checked.** `test/test_numerics.jl` and `test/test_dehydration_darcy_coupling.jl`.

### Thermal Subcycles and Apparent-Heat-Capacity Lag

How do thermal subcycles bound temperature jumps per step, and what single-step lag arises across the silicate solidus?
The short answer: thermal substeps scale down whenever nodal temperature jumps exceed `time.DTmax` (`20.0 K`), while step-start evaluation of silicate apparent heat capacity introduces a first-order $\mathcal{O}(\Delta t)$ boundary-crossing lag.

If a thermal substep produces $\Delta T_\max = \max|T - T_\mathrm{old}| > \texttt{DTmax}$, the substep scales by $\texttt{DTmax}/\Delta T_\max$.
Because silicate apparent heat capacity is evaluated from step-start marker temperatures without outer enthalpy iteration, a marker crossing the solidus or liquidus incurs an $\mathcal{O}(\Delta t)$ single-step enthalpy lag measured in [Melting Shell](../validation/melting_shell.md).

**Where this is checked.** [Melting Shell](../validation/melting_shell.md).

### Hydrofracture Face Resistance and Corner Venting Budget

How do solved hydrofracture resistances and multi-face surface corners prevent viscous-heating or pore-drainage spikes?
The short answer: Darcy friction heating uses the exact solved hydrofracture face resistance, and surface cells with multiple exposed faces share one pore-drainage ceiling.

- **Hydrofracture face resistance and Darcy dissipation.** `evaluate_hydrofracture_resistance` scales base drag $R_\mathrm{base}$ by $R_\mathrm{eff} = R_\mathrm{base}\,k_\phi(\phi_f, k_{\phi 0})/k_\phi^\mathrm{eff}$ using local face porosity $\phi_f$ and hydrofracture-enhanced permeability $k_\phi^\mathrm{eff}$ ([Ice, Hydration & Hydrothermal Flow](hydration_and_hydrothermal.md#Tensile-Hydrofracture-Regularization-and-Surface-Venting)), depositing $R_\mathrm{eff} q_D^2$ equally onto the two adjacent P nodes.
- **Shared corner venting budget.** Surface cells with multiple exposed faces cap combined volumetric venting at $S_\max = \max(0, \phi - \phi_\min)/\Delta t$ (mass rate $S_\max\rho_f\Delta V$), scaling all exposed face fluxes symmetrically by $S_\max/\sum_f S_f$ when unconstrained drainage exceeds available pore water.

**Where this is checked.** `test/test_venting_darcy_sink.jl` and `test/test_hydrofracture_venting.jl`.

---

## Quiescent Stokes-Darcy Solve Skipping

### Reference State Reuse and Post-Check Fallback

When can `Erebus.jl` skip the expensive Stokes-Darcy linear solve without corrupting mechanical or thermal evolution?
The short answer: late in a run when a planetesimal is subsolidus, unfractured, and nearly motionless, `solver.stokes_skip_active = true` (default `false`) allows `solve_stokes_darcy!` to reuse the last converged velocity, pressure, and Darcy flux fields whenever 10 skip conditions hold.
If post-check yield, hydrofracture, venting, or Courant bounds trip, the skip stops and a full solve runs immediately.

The workspace `ws.stokes_skip` stores reference temperature, porosity, shear and bulk viscosities, velocities, planetesimal radius, and ambient pressure from the most recent full Stokes-Darcy solve.
On a candidate skip step, `solve_stokes_darcy!` retains $(v_x, v_y, P_t, P_f, q_{xD}, q_{yD})$ from the reference solve while still updating bulk viscosity, seepage velocities, adaptive $\Delta t$ bounds, viscoelastic stresses, and plastic yield checks.
If `compute_adaptive_timestep` cuts $\Delta t$, or if any cell yields, hydrofractures, or exceeds the surface venting sink cap during this check, the skip is aborted, pre-check viscosities and $\Delta t$ are restored, and a full linear solve runs immediately.

**Where this is checked.** `test/test_highres_stokes_skip.jl` verifies post-check fallback and state restoration.

### Skip Conditions 1 to 5: Cadence, Plasticity, Geometry, and Volume Sources

Which step-cadence, plasticity, geometry, and reaction skip conditions must hold before a Stokes-Darcy solve can be skipped?
The short answer: `_can_skip_stokes_darcy` requires a non-empty rock halo `ws.rock_halo_p` and rejects initial steps, snapshot steps, rollback retries, plastic or hydrofractured states, radius/pressure changes, and active reaction or venting pulses.

Skip conditions 1 through 5 require simultaneously:
1. **Step index, snapshot, and interval.** The step is beyond step 2, does not write a JLD2 checkpoint, has no active velocity-drift cooldown, and has skipped fewer than `solver.stokes_skip_max_interval` (`10`) consecutive steps.
2. **Monotone step progression.** The current step index exceeds the reference solve step and has not rolled back for a retry or accretion resynchronization pass.
3. **Purely viscoelastic reference and current grid.** The reference solve converged in 1 plastic pass with zero hydrofracture flips, and neither the reference nor current grid has plastic yielding (`YNY`) or hydrofractured cells (`ws.fractured_cells`).
4. **Fixed outer boundary.** Planetesimal radius $R_p$ and ambient pressure $P_\mathrm{amb}$ match the reference solve.
5. **Negligible volumetric reaction and venting sources.** On all P nodes, step-integrated pore-fluid reaction source $\mathrm{DQPF}$, solid source $\mathrm{DMP}$, and active venting sink $S_\mathrm{vent}$ do not exceed $\varepsilon_\mathrm{rxn}$ (`solver.stokes_skip_max_dphi_rxn = 1e-4`):

$$\Delta t\max|\mathrm{DQPF}| \le \varepsilon_\mathrm{rxn}, \qquad \Delta t\max|\mathrm{DMP}| \le \varepsilon_\mathrm{rxn}, \qquad \Delta t\max|S_\mathrm{vent}| \le \varepsilon_\mathrm{rxn}$$

**Where this is checked.** `test/test_highres_stokes_skip.jl` tests each of skip conditions 1 to 5 independently.

### Skip Conditions 6 to 10 and Trajectory Drift Limits

How does `Erebus.jl` bound melt, viscoelastic stress, marker drift, property drift, and cumulative velocity error over skipped steps?
The short answer: skip conditions 6 to 10 verify zero silicate melt, small viscoelastic stress increments, bounded cumulative halo displacements, small temperature/porosity/viscosity drift from the reference solve, and a post-skip velocity-drift check that triggers a 2-step cooldown if exceeded.

On the rock halo `ws.rock_halo_p`, skip conditions 6 through 10 require:
6. **Subsolidus, immobile melt/metal.** Every halo P node lies below `thermodynamics.tmsolidphase`, no rock marker has $F_m > 0$, and previous-step segregation speed satisfies $v_\mathrm{seg} \le \texttt{solver.stokes\_skip\_max\_v\_seg}$ ($10^{-12}\;\text{m/s}$).
7. **Viscoelastic stress increment.** $2[\eta_P G_P\Delta t/(G_P\Delta t + \eta_P)]|\dot{\varepsilon}_\mathrm{II}| \le \texttt{solver.stokes\_skip\_max\_ve\_stress\_Pa}$ ($2.5\times 10^4\;\text{Pa}$).
8. **Halo displacement.** Cumulative solid displacement over the skip window and single-step pore-fluid displacement each stay at or below `solver.stokes_skip_max_disp_cells` ($5\times 10^{-2}$ cells).
9. **State drift since reference solve.** $|T - T_\mathrm{ref}| \le 5.0\;\text{K}$ (`stokes_skip_max_dT_K`), $|\ln(\phi/\phi_\mathrm{ref})| \le 0.05$ (`stokes_skip_max_dlog_phi`), and $|\ln(\eta/\eta_\mathrm{ref})|, |\ln(\eta_\phi/\eta_{\phi,\mathrm{ref}})| \le 0.10$ (`stokes_skip_max_dlog_eta`).
10. **No `DTmax` cut and bounded velocity drift.** The prior step had no `DTmax` cut, and at the first full solve after skipping, halo velocity drift $\delta_\mathrm{vel} = \Delta t\max_\mathrm{rock}(|v_x - v_{x,\mathrm{ref}}|/\Delta x, |v_y - v_{y,\mathrm{ref}}|/\Delta y)$ exceeding `solver.stokes_skip_max_vel_err_cells` ($2\times 10^{-3}$ cells) enforces at least a 2-step cooldown.

**Known limits.** Skipped steps freeze small conductive-cooling buoyancy changes until the next full solve, bound input drift rather than final trajectory error, and depend on snapshot cadence (`output.savematstep`) and unserialized `ws.stokes_skip` state (while persisting `state.accumulators.stokes_skips_total` in JLD2 checkpoints).

**Where this is checked.** `test/test_highres_stokes_skip.jl` tests skip conditions 6 to 10, rollback cooldown persistence, and an 8-step cooling comparison.
