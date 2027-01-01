# Governing Equations

A warming planetesimal consists of porous silicate rock and metallic iron hosting pore ice, liquid water, or magma.
`Erebus.jl` evolves this mixture by solving four coupled conservation and field equations: mechanical force balance on the deforming rock matrix, Darcy filtration of pore fluid, thermal energy conservation, and self-gravity.

Spatial stencils and Marker-in-Cell projections appear in [Discretization & Numerics](discretization_numerics.md), and sparse direct and iterative linear solvers appear in [Linear System Solvers](linear_solvers.md).
Phase-specific closures appear in [Ice, Hydration & Hydrothermal Flow](hydration_and_hydrothermal.md), [Silicate Melting & Soft Turbulence](rock_melting.md), [Magma Ascent & Matrix Compaction](magma_compaction.md), and [Iron Core Formation and Metal Segregation](core_formation.md).

---

## Hydromechanical Conservation Equations

### Solid Momentum and Mass Continuity

Slow viscous rock creep has negligible mechanical inertia (matrix Reynolds number $\mathrm{Re} \ll 1$, while turbulent magma-ocean heat transport enters through an effective subgrid conductivity).
Total pressure gradients and deviatoric matrix stresses therefore balance self-gravity directly ([Gerya, 2019](../reference/bibliography.md#Primary-References)):

$$\frac{\partial \sigma'_{ij}}{\partial x_j} - \frac{\partial P_t}{\partial x_i} + \rho_\mathrm{total} g_i = 0$$

Here $\sigma'_{ij}$ is the solid deviatoric stress tensor in Pa, $P_t$ is total mixture pressure in Pa, $g_i$ is gravitational acceleration in $\text{m/s}^2$, and $\rho_\mathrm{total} = (1 - \phi)\rho_s + \phi\rho_f$ is the porosity-weighted bulk density of solid grains ($\rho_s$) and pore fluid ($\rho_f$).

The rock contracts as pores close or the solid grains compress.
Reactions can change the volume of the grains.
The full volume lost as steam enters the rock volume balance.
Pressure changes can absorb part of the loss, so the rock can contract by less than the volume lost in a short step.

The solid volume balance gives the divergence of the rock velocity $\mathbf{v}_s$ in $\text{s}^{-1}$.

$$\nabla \cdot \mathbf{v}_s = -\frac{P_t - P_f}{\eta_\phi(1 - \phi)} - \beta_d\left(\frac{\Delta P_t}{\Delta t} - K_\mathrm{BW}\frac{\Delta P_f}{\Delta t}\right) + \mathrm{DMP} - S_\mathrm{steam}$$

Here $P_f$ is pore pressure in Pa and $\eta_\phi$ is the bulk viscosity for pore compaction in $\text{Pa}\cdot\text{s}$.
The drained compressibility of the rock is $\beta_d$ in $\text{Pa}^{-1}$.
The Biot-Willis coefficient $K_\mathrm{BW}$ is dimensionless.
The changes in pressure $\Delta P_t$ and $\Delta P_f$ apply over the time step $\Delta t$ in seconds.
The solid reaction rate $\mathrm{DMP}$ measures the [volume change due to reactions](hydration_and_hydrothermal.md#Kinetic-Relaxation-Modes-and-Coupled-Enthalpy-Volume-Rates) per unit volume in $\text{s}^{-1}$.

When hydrated rock frees its water, the minerals shrink and the pores take up the water.
The minerals lose about 93 % of the volume of the released water.
If all the water stays and no porosity limit acts, the rock expands by about 7 % of that water volume.

The prescribed steam loss rate $S_\mathrm{steam}$ measures the volume lost per second per unit of current bulk volume in $\text{s}^{-1}$.
The bulk volume includes grains and pores.
A positive rate favours contraction.
The model assumes that no steam remains in the pores.
The fluid equation receives no source from this loss.

Configured runs supply no rate array for steam loss.
A caller can pass a rate array directly to either pressure assembly as `steam_loss`.
This call neither checks for rock markers nor controls reuse of a flow solution.

In a simulation, a caller can set `ws.hydromech.steam_loss` before the flow solve.
The simulation requires rock markers to contribute to each pressure node with a nonzero rate.
Any array in this field prevents [reuse of the flow solution](nonlinear_iterations.md#Ten-Safety-Conditions-for-Skipping-a-Flow-Solve), even if all rates are zero.
The solver clears the field when it finishes or rejects a step.

Both assemblies accept nonzero rates only at wet interior pressure nodes.
The interior excludes the outer two rows and columns on each side.
A wet node is one that the solver does not mark as dry.
The simulation marks the whole grid dry only in a run without pore water.
A wet node can therefore lack water locally.
The caller must check the available water before it accepts a loss and update the water mass and porosity separately.

!!! details "Errors for a prescribed loss"
    A rate array or a dry mask of the wrong size raises `DimensionMismatch`.
    A nonpositive or nonfinite step duration raises `DomainError`.
    The simulation checks for rock before the assembly checks individual rates.
    Any nonzero rate at a node without rock raises `ArgumentError` in the simulation.
    At a rock node, a negative or nonfinite rate or a loss $S_\mathrm{steam}\Delta t \geq 1$ raises `DomainError`.
    An otherwise valid nonzero rate at a dry node or outside the interior raises `ArgumentError`.
    An exception leaves the array in the workspace.
    Call `restore_step_state!` before another attempt.

!!! details "Compaction viscosity and reaction source coupling (`assemble_hydromechanical_lse!`)"
    Without reactions, incompressible grains conserve their volume even when steam escapes.
    For a material volume $V$ that moves with the solid, $(1-\phi)V$ stays constant.
    Thus $\nabla\cdot\mathbf{v}_s = -\mathrm{D}\ln(1 - \phi)/\mathrm{D}t$.
    In the discrete Stokes-Darcy matrix, $\eta_\phi = \texttt{solver.etaphikoef}\cdot\eta/\phi$, and $\mathrm{DMP}$ depends on `reaction.fluid_overpressure_coupling`.
    With `true` it is the volume change of the minerals, $\mathrm{DMP} = (1 - \phi_1)(1 - V_{s,0}/V_{s,1})/\Delta t$.
    Here $V_{s,0}$ and $V_{s,1}$ are the volumes of the solid in $\text{m}^3$ per mole of silicate before and after the reaction, and $\phi_1$ is the porosity after it.
    In this case $\mathrm{DMP} = -0.928\,\mathrm{DQPF}$ for hydration and for dehydration, because both follow from the same moles of water.
    This number needs pore water of $1000\;\text{kg/m}^3$ and a porosity that no limit cuts.
    With `false` it is the change of the whole rock with its pores, $(1 - RV)/\Delta t$, with the ratio $RV$ of the bulk density after the reaction to the bulk density before it.

**Where this is checked.** [Spherical Compaction](../validation/spherical_compaction.md), [Spherical Momentum](../validation/spherical_momentum.md) and, for the volume of the minerals, [Drying rock in closed pores](../validation/ice_hydration.md#Drying-rock-in-closed-pores,-and-ice-that-the-vents-leave).
In `test/test_steam_loss.jl`, a sealed cell holds total pressure constant and allows no fluid flow through its faces.
The test advances the two assembled volume equations directly to check contraction and pore pressure.
In the free body, the flow solver determines the rock velocity and both pressures.
The test compares the contraction and pressure terms with the imposed loss.

### Darcy Pore-Fluid Flux and Fluid Continuity

Liquid pore water percolates relative to the deforming rock framework under Darcy's law, driven by pore-pressure gradients and thermal fluid buoyancy:

$$\mathbf{q}_D = -\frac{k_\phi}{\eta_f(T)}\left(\nabla P_f - \rho_f(T)\mathbf{g}\right)$$

Here $\mathbf{q}_D = \phi(\mathbf{v}_f - \mathbf{v}_s)$ is the volumetric Darcy discharge flux in m/s, $k_\phi$ is porous rock permeability in $\text{m}^2$, and $\eta_f(T)$ and $\rho_f(T)$ are temperature-dependent pore-fluid viscosity and density.
The air around the body has pores that are almost closed, so a face between 2 rock cells (at least half of their markers are rock) takes $\eta_f/k_\phi$ and $\rho_f$ as means over the rock markers around it, without the air markers.
A face between a rock cell and the air conducts no better than air, and water leaves the body through the vents alone.

Fluid mass continuity balances the divergence of this Darcy flux against viscous pore expulsion, poroelastic fluid storage, water released during serpentine dehydration, and water that the surface vents take:

$$\nabla \cdot \mathbf{q}_D = \frac{P_t - P_f}{\eta_\phi(1 - \phi)} + \beta_d K_\mathrm{BW}\left(\frac{\Delta P_t}{\Delta t} - \frac{\Delta P_f}{B\,\Delta t}\right) + \mathrm{DQPF} - S_\mathrm{vent}$$

Here $B$ is the dimensionless Skempton pore-pressure coefficient, $\mathrm{DQPF}$ is the volumetric reaction water release rate in $\text{s}^{-1}$, and $S_\mathrm{vent}$ is the vent rate in $\text{s}^{-1}$, which is 0 in every cell without an open vent.

!!! details "Thermal fluid expansion and dehydration overpressure options"
    Above $T_\mathrm{melt} = 273.0\;\text{K}$ (`thermodynamics.tmfluidphase`), `compute_rhofluid` lowers water density from $\rho_{f0} = 1000\;\text{kg/m}^3$ (`materials.rhofluidm`) via $\rho_f(T) = \rho_{f0}\max(0.1, 1 - \alpha_f(T - T_\mathrm{melt}))$ (`materials.alphafluidm = 5e-5 K^-1` baseline; $2\times 10^{-4}$ to $5\times 10^{-4}\;\text{K}^{-1}$ for hydrothermal runs).

    The reaction source is $\mathrm{DQPF} = \Gamma_\mathrm{mass}/\rho_f^0$ with $\rho_f^0 = 1000\;\text{kg/m}^3$.
    Here $\Gamma_\mathrm{mass}$ in $\text{kg/(m}^3\cdot\text{s)}$ is the mass of water that the minerals free per volume of rock and time; it is negative when the rock takes up water.
    With `reaction.fluid_overpressure_coupling = true` (default) this source is in the Darcy continuity row.
    If no limit of the porosity acts, the solid row and the fluid row then hold the change of the rock with its pores together, $\mathrm{DMP} + \mathrm{DQPF} = (1 - RV)/\Delta t$.
    With `false` the solid row holds this change alone.
    In both cases $\mathrm{DQPF}$ limits the time step and decides if a solve can be skipped.

**Where this is checked.** [Spherical Darcy Flow](../validation/spherical_darcy_flow.md) and `test/test_dehydration_darcy_coupling.jl`.

### Pore Water of the Rock Markers and the Water Budget

Reactions move water between the minerals and the pores of the rock, and flow and vents carry the pore water away.
Each rock marker follows this water with a fixed amount of rock, so no step can create or lose water without a count.

**What a marker stores.**
A marker $m$ stands for $n_m$ moles of silicate, dry and hydrated together.
The code sets $n_m$ once, from the volume and the porosity of the marker when its rock joins the body.
The marker also stores its porosity $\phi_m$ and the molar fraction $X_{W,m}$ of hydrated silicate, both as numbers between 0 and 1.
Hydrated silicate holds 1 mole of water per mole of silicate.
The amount of water $N_m$ of the marker, in mol, is the bound water plus the pore water.
With planar flow all amounts and volumes of this section are per metre of depth:

$$N_m = n_m X_{W,m} + \frac{V_{p,m}}{V_f}, \qquad V_{p,m} = n_m V_s(X_{W,m})\,\frac{\phi_m}{1 - \phi_m}$$

Here $V_{p,m}$ is the pore volume in $\text{m}^3$, $V_s$ the molar volume of the solid and $V_f$ the molar volume of water, both in $\text{m}^3/\text{mol}$.

**The reaction.**
A reaction changes $X_{W,m}$ and $\phi_m$ together, so that $N_m$ stays the same.
Only where the new porosity would leave the range from `poroelasticity.phimin` to `poroelasticity.phimax`, the code takes the limit and counts the difference.

**The flow and the vents.**
The solved Darcy fluxes carry the volume $(\nabla\cdot\mathbf{q}_D) V \Delta t$ out of a grid cell in a time step.
Here $V$ is the cell volume in $\text{m}^3$ and $\Delta t$ the time step in s.
The vents take the volume $S_\mathrm{vent} V \Delta t$ from it, with the [vent rate](degassing_and_venting.md#Boundary-Pressure-Drainage,-Ice-Sealing,-and-Cold-Trap-Back-Pressure) $S_\mathrm{vent}$ in $\text{s}^{-1}$.
The markers around the pressure node of the cell share this loss.
A vent can take the liquid pore water of a marker, down to the smallest porosity `poroelasticity.phimin`.
In a run with vents, the markers of a cell without ice share the net loss by flow and vents in proportion to this liquid water.
In a cell with ice they share only the loss by the vents in this way, and the loss or gain by the flow follows their pore volume.
Where the cell does not hold enough of this liquid water, the rest of the loss follows the pore volume.
A net gain of a cell without ice follows the pore volume as well.
Without vents the loss by the flow always follows the pore volume.
Ice stays in the rock when a vent takes water ([Ice Stays in the Rock](degassing_and_venting.md#Ice-Stays-in-the-Rock)).
A marker that loses the share $f_m$ of its pore water keeps its rock.
The share is a number without a unit, and it is negative for a marker that gains water.
The new porosity is

$$\phi_m' = \frac{\phi_m (1 - f_m)}{1 - \phi_m f_m}$$

For fixed fluxes and a fixed volume of the solid, this step has no error that depends on $\Delta t$.
It holds as long as some pore water is left, $f_m < 1$, and as long as $\phi_m'$ lies between the limits `poroelasticity.phimin` and `poroelasticity.phimax`.
Outside of this range the porosity takes the value of the limit.

The step has a simple form where all cells around a marker lose the same volume $s = (\nabla\cdot\mathbf{q}_D + S_\mathrm{vent})\Delta t$ per cell volume, and where equal markers of porosity $\phi$ fill these cells exactly.
Each marker then loses the share $f_m = s/\phi$, and its new porosity is $\phi' = (\phi - s)/(1 - s)$.

**The budget.**
The run adds up the water of all rock markers in every step and compares it with the water that came in or went out.
Accreted rock, gas from hot rock or melt and the breakdown of organic matter bring new water.
Each source reports the water that it added at the place where the code adds it.
The code compares this report with the change of the water in the markers, so a source that puts another amount into the pores stops the run (limit `1e-10` of the water in the body).
The vents remove water.
Two small numerical changes have their own count:

- the net flow from nodes with pore water of rock to nodes without it, because air markers hold no water;
- the water that the porosity limits of the reaction and of the flow add or remove.

The telemetry file gives the size of these 2 changes and, apart from them, the remainder that no count explains.

The code checks 3 parts of a step: the time before the reaction, the reaction with the gas from melt, and the flow with the vents.
If 1 part changes the water by more than $10^{-10}$ of the total in another way, the run stops with an error.
Changes that pass this check can add up over many steps, so the remainder at the end of a run has a limit of its own.
[Output Inspection](../howto/outputs.md#Water-Budget-in-the-Telemetry-File) lists the columns and the limits.

**Known limits.**

- The first step sets the water at the start, so the check before the reaction begins with the second step.
- The budget does not check that the melt or the organic matter lost the amount that a source reports.
- Each [ordinary pass](degassing_and_venting.md#Boundary-Pressure-Drainage,-Ice-Sealing,-and-Cold-Trap-Back-Pressure) computes the flow at fixed viscosity and resistance.
  The pressures at its start determine whether a surface crack is open.
  A surface crack can therefore open or close a pass or a time step late.
- The budget counts all pore water with the density of $1000\;\text{kg/m}^3$, also as ice and as hot water.
- The solid velocity and the volume $n_m V_s / (1 - \phi_m)$ of a marker follow the same reaction, compaction and vents.
  The run does not compare the sum of these volumes with the space of the body on the grid.
- The flow takes ice and liquid water of partly melted rock in the same share as their volumes; only the vents tell them apart.
- The budget covers the bound water and the pore water of the rock, not the water that is dissolved in minerals or melt (`XH2Om`).
- Rock joins the body marker by marker.
  Accretion brings water only in the steps in which a marker turns to rock.

!!! details "Rock amount, shared loss, and marker replenishment (`n_rock_m`, `pore_water_loss`)"
    `fill_rock_amounts!` sets `n_rock_m` $= (1 - \phi_m) A_m L_m / V_s(X_{W,m})$ with the marker area $A_m$ in $\text{m}^2$ and the length $L_m$ in m.
    With `geometry.spherical_flow = true` this length is the ring length $2 r_m$ at the distance $r_m$ in m from the centre, and `n_rock_m` is in mol.
    With planar flow it is 1 m of depth, and `n_rock_m` is in mol/m.
    The molar volume of the solid is $V_s = (1 - X_W) V_D^s + X_W V_W^s$ with the molar volumes $V_D^s$ of dry and $V_W^s$ of hydrated silicate.
    Rock with the metal share $x$ also stores its volume of metal, `v_metal_m`, and $V_s$ then includes the metal volume $V_D^s x / (1 - x)$ per mole of silicate.

    `pore_water_loss` gives the pore volume of the markers, and their liquid pore water above `poroelasticity.phimin`, to the 4 pressure nodes around them with the bilinear weights of the marker interpolation.
    The lost share of a node is its lost volume divided by the volume that shares it, which is the liquid pore water or the pore volume.
    A marker adds the shares of its 4 nodes with the same weights and loses this share of its own liquid pore water or pore volume.
    Its total loss divided by its pore volume is $f_m$.
    A node without pore volume has the share 0: its vent takes nothing, and the flow that leaves or enters it counts as flow to air.
    The sum of the losses over the markers therefore equals the sum over the nodes to rounding.
    In a cell without ice, the vents first pass on the water that flows into the cell during the step.
    The rest of the outflow comes from water already in the pores.
    In a cell with ice, each marker splits its own vented water in this way, with its share of the inflow.
    The divergence uses the face fluxes and the face weights of the solved continuity row.

    A marker that fills a gap takes half of the rock of its nearest marker (`replenish_markers!`).
    A checkpoint without `n_rock_m` gets the amounts from the porosity and the position of its markers when it is loaded, if its rock holds no metal.
    With `reaction.fluid_overpressure_coupling = false` the reaction still changes the pore water of the markers, but the pressure equation does not contain this volume.

**Where this is checked.** [Ice, Hydration & Dehydration](../validation/ice_hydration.md#Water-budget-of-a-heated-rock-body) and `test/test_water_budget.jl`.

---

## Poroelasticity, Effective Stress, and Viscoelasticity

### Linear Biot Poroelastic Coefficients

Linear Biot poroelasticity links confining stress changes to pore-fluid pressure changes through solid grain compressibility $\beta_s$, fluid compressibility $\beta_f$, and elastic pore compliance $\beta_\phi = \phi/G$ (where $G$ is the rock shear modulus; [Wang, 2000](../reference/bibliography.md#Primary-References)):

$$\beta_d = \frac{\beta_\phi + \beta_s}{1 - \phi}, \qquad K_\mathrm{BW} = 1 - \frac{\beta_s}{\beta_d}, \qquad B = \frac{\beta_d - \beta_s}{\beta_d - \beta_s + \phi(\beta_f - \beta_s)}$$

When solid grains are much stiffer than the porous frame ($\beta_s \to 0$), the Biot-Willis coefficient $K_\mathrm{BW}$ approaches 1; as pores close ($\phi \to 0$), $K_\mathrm{BW}$ approaches 0.
When both grains and pore water are nearly incompressible, the undrained Skempton coefficient $B$ approaches 1 so an instantaneous confining-stress increase transfers directly onto pore pressure.

!!! details "Porosity clamping bounds"
    Evaluating $\beta_d$, $K_\mathrm{BW} \in [0, 1]$, and $B \in [0, 1]$ (`materials.gggsolidm` $= G$) clamps porosity to $[\texttt{poroelasticity.phimin}, \texttt{poroelasticity.phimax}]$ (`[1e-4, 0.9999]`) to avoid singular division near $\phi = 0$ or $\phi = 1$.

**Where this is checked.** [Spherical Pressure Diffusion](../validation/spherical_pressure_diffusion.md) and `test/test_physics.jl`.

### Terzaghi Effective Stress, Plastic Yield, and Maxwell Viscoelasticity

The Terzaghi effective pressure $P_\mathrm{eff} = P_t - P_f$ governs both brittle-plastic shear failure and tensile hydrofracturing in fluid-saturated rock ([Terzaghi, 1925](../reference/bibliography.md#Primary-References); [Gerya, 2019](../reference/bibliography.md#Primary-References)):

$$\sigma_\mathrm{yield} = C + \mu P_\mathrm{eff}$$

Here $\sigma_\mathrm{yield}$ is the Drucker-Prager shear yield strength in Pa, $C$ is rock cohesion in Pa, and $\mu$ is the internal friction coefficient.
High pore-fluid pressure lowers $P_\mathrm{eff}$ and weakens shear resistance; if fluid overpressure drives $P_\mathrm{eff}$ below negative rock tensile strength $-\sigma_t$, tensile hydrofractures open.

Below the yield envelope, rock deforms as a Maxwell viscoelastic solid combining viscous creep at shear viscosity $\eta$ with elastic shear memory at shear modulus $G$ under backward-Euler time integration.

!!! details "Maxwell backward-Euler stress update and material keys"
    Cohesion, friction, and tensile strength read `materials.cohessolidm`, `materials.frictsolidm`, and `materials.tenssolidm` ($6\times 10^7\;\text{Pa}$ default).
    Integrating $\dot{\varepsilon}'_{ij} = \sigma'_{ij}/(2\eta) + (1/[2G])\mathcal{D}\sigma'_{ij}/\mathcal{D}t$ (objective Jaumann derivative $\mathcal{D}/\mathcal{D}t$) over step $\Delta t$ from step-start $\sigma'^{(0)}_{ij}$ gives $\sigma'_{ij} = 2\eta_\mathrm{eff}\dot{\varepsilon}'_{ij} + Z_\mathrm{visc}\sigma'^{(0)}_{ij}$ with effective viscosity $\eta_\mathrm{eff} = \eta G\Delta t/(\eta + G\Delta t)$ and elastic memory weight $Z_\mathrm{visc} = \eta/(\eta + G\Delta t)$.

**Where this is checked.** `test/test_numerics.jl` and `test/test_hydrofracture_stability.jl`.

---

## Thermal Energy Conservation

Temperature evolves under an implicit energy balance coupling heat conduction to pore-fluid heat advection, short-lived radionuclide decay, mechanical work, and phase-change latent heats:

$$\rho_\mathrm{total} c_p \frac{\partial T}{\partial t} = \nabla \cdot (k\nabla T) + Q_\mathrm{fluid} + Q_\mathrm{radiogenic} + Q_\mathrm{adiabatic} + Q_\mathrm{shear} + Q_\mathrm{ice} + \mathrm{DHP} + Q_\mathrm{seg} + Q_\mathrm{lat}$$

Here $c_p$ is bulk specific heat capacity in $\text{J/(kg}\cdot\text{K)}$ (including silicate melting apparent heat capacity) and $k$ is effective thermal conductivity in $\text{W/(m}\cdot\text{K)}$ (including any subgrid hydrothermal or magma-ocean convective enhancement).
The volumetric heat sources and sinks on the right-hand side (all in $\text{W/m}^3$) represent:
- **Pore-fluid advection ($Q_\mathrm{fluid}$):** upwind heat transport by percolating Darcy water.
- **Radiogenic heating ($Q_\mathrm{radiogenic}$):** decay energy of short-lived $^{26}\mathrm{Al}$ and $^{60}\mathrm{Fe}$.
- **Mechanical heating ($Q_\mathrm{adiabatic} + Q_\mathrm{shear}$):** adiabatic pressure work plus viscous, compaction, and Darcy frictional dissipation.
- **Hydrous phase enthalpies ($Q_\mathrm{ice} + \mathrm{DHP}$):** 273 K pore-ice fusion and olivine-serpentine reaction heat.
- **Segregation and crystallization ($Q_\mathrm{seg} + Q_\mathrm{lat}$):** metal and melt gravitational dissipation, counterflow sensible heat, evaporative cooling of the vents, and subliquidus sill crystallization heat.

!!! details "Porous Bruggeman mixture conductivity and 2-D insulated-slab Fourier check"
    In wet two-phase rock (`porosity.model = :none`), `ktotal` blends solid conductivity $k_s$ and fluid conductivity $k_f$ with the symmetric Bruggeman root $k = \sqrt{k_s k_f / 2 + A^2 / 16} - A / 4$, where $A = k_s(3\phi - 2) + k_f(1 - 3\phi)$.
    At $k_s = 3.0$, $k_f = 0.6\;\text{W/(m}\cdot\text{K)}$, and $\phi = 0.20$, this root evaluates to `2.361 W/(m K)`, below the linear volume average `2.520 W/(m K)` (`test/test_physics.jl`).
    On a 2-D insulated Cartesian slab ([Carslaw and Jaeger, 1959](../reference/bibliography.md#Primary-References)), `test/test_thermal_slab.jl` verifies transient diffusion to $L_\infty < 10^{-3}$, $L_2 < 5\times 10^{-4}$, and energy conservation within $10^{-12}$.

**Where this is checked.** [Spherical Heat Conduction](../validation/thermal_conduction.md), `test/test_physics.jl`, `test/test_thermal_slab.jl`, and [Hydrothermal Convection & Spherical Cell Flow](../validation/hydrothermal_flow.md).

### Radiogenic Decay Kinetics and Hydration Volume Scaling

All short-lived $^{26}\mathrm{Al}$ resides in the silicate phase, while $^{60}\mathrm{Fe}$ splits between metallic iron and oxidized silicate iron relative to a bulk CI chondrite reference iron mass fraction ($18.2\%$).
Each radionuclide's exponential decay power is averaged analytically over every time step $\Delta t$ so coarse secular-cooling steps conserve exact cumulative decay energy:

$$\overline{Q}_i(t_n, \Delta t) = Q_i(t_n)\,\frac{1 - \exp(-\Delta t/\tau_i)}{\Delta t/\tau_i}$$

Here $Q_i(t_n)$ is the instantaneous specific decay power of isotope $i$ in W/kg at step start $t_n$ and $\tau_i$ is its radioactive mean lifetime in s.

Why must marker radiogenic power also include an anhydrous volume correction during serpentinization?
Hydrating dry olivine into lower-density serpentine swells solid grain volume by up to $46\%$ without creating new $^{26}\mathrm{Al}$ or $^{60}\mathrm{Fe}$ atoms.
Scaling volumetric grain heating by the anhydrous silicate volume share keeps the total decay power of every Lagrangian rock parcel invariant during hydration and dehydration ([Kimura et al., 2026](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)).

!!! details "CI chondrite phase split, anhydrous volume factor, and body-level limits"
    From host abundance $f_i$, initial isotopic ratio $r_{i,0}$, decay energy $E_i$, and mean life $\tau_i = t_{1/2,i}/\ln 2$, CI power $Q_i(t) = f_i r_{i,0}(E_i/\tau_i)e^{-t/\tau_i}$ splits at body metal mass fraction $w_m$ ($X_\mathrm{CI} = 0.182$, $X_m = \min(w_m, X_\mathrm{CI})$) into $Q_\mathrm{al,silicate} = Q_\mathrm{al}/(1 - X_m)$, $Q_\mathrm{fe,metal} = Q_\mathrm{fe}/X_\mathrm{CI}$, and $Q_\mathrm{fe,silicate} = (Q_\mathrm{fe}/X_\mathrm{CI})(X_\mathrm{CI} - X_m)/(1 - X_m)$ (using a 4-term Taylor series for $\Delta t/\tau_i < 10^{-8}$).

    In `radiogenic_heating!`, $Q_\mathrm{radiogenic} = (1 - \phi)f_{D,\mathrm{vol}}(X_W^s)[(1 - \phi_\mathrm{fe})\rho_s(\overline{Q}_\mathrm{al,silicate} + \overline{Q}_\mathrm{fe,silicate}) + \phi_\mathrm{fe}\rho_\mathrm{metal}\overline{Q}_\mathrm{fe,metal}] + \phi H_{r,\mathrm{fluid}}$, where `anhydrous_silicate_volume_fraction` evaluates $f_{D,\mathrm{vol}}(X_W^s) = V_D^s/[(1 - X_W^s)V_D^s + X_W^s V_W^s]$ ($0.685$ at $X_W^s = 1$; set to $1$ when `reaction.active = false` or `porosity.model = :henke2012`).
    Rock with metal uses its present metal share $m$ of [Rock That Holds Metal](porosity_sintering.md#Rock-That-Holds-Metal) in place of $\phi_\mathrm{fe}$, and $f_{D,\mathrm{vol}}$ then multiplies the silicate term only.
    Phase concentrations use body-level `coreformation.Xfe_bulk` and `materials.rhosolidm[1]`, without re-normalizing for `accretion.Xfe_bulk_accreted` or redox iron shifts.

**Where this is checked.** [Spherical Heat Conduction](../validation/thermal_conduction.md), `test/test_constants.jl`, `test/test_reaction_pathways.jl`, and [Ice, Hydration & Dehydration](../validation/ice_hydration.md).

### Pore-Ice Fusion and Mineral Reaction Enthalpy

Pore-ice melting at 273 K and reversible olivine-serpentine reactions enter the implicit heat equation as conservative step-integrated enthalpy sources stabilized by positive linearized heat-capacity slopes during outer iterations:

$$Q_\mathrm{ice} = -\phi_\mathrm{rock}^n \rho_\mathrm{ice} L_f \frac{f_\mathrm{liq}(T^{n+1}) - f_\mathrm{liq}(T^n)}{\Delta t}, \qquad \mathrm{DHP} = -\Gamma_\mathrm{mass}\frac{\Delta H_{WD}}{M_{\mathrm{H_2O}}}$$

Here $\phi_\mathrm{rock}^n$ is rock pore fraction, $\rho_\mathrm{ice}$ is pore-ice density, $L_f$ is water-ice fusion latent heat, $f_\mathrm{liq}(T)$ is liquid water fraction, $\Gamma_\mathrm{mass}$ is solid mass-loss rate into pore water in $\text{kg/(m}^3\cdot\text{s)}$, $\Delta H_{WD}$ is molar dehydration enthalpy in J/mol, and $M_{\mathrm{H_2O}}$ is the molar mass of water.
Full phase-equilibrium thermodynamics, kinetic relaxation modes, and Clapeyron pressure slopes appear in [Ice, Hydration & Hydrothermal Flow](hydration_and_hydrothermal.md).

The markers and the grid exchange the enthalpy of the rock with its pore ice, not the temperature alone.
[Heat of Fusion Between the Markers and the Grid](hydration_and_hydrothermal.md#Heat-of-Fusion-Between-the-Markers-and-the-Grid) explains this step.

**Where this is checked.** `test/test_energy_balance.jl`, `test/test_ice_melting_heat.jl` and [Ice, Hydration & Dehydration](../validation/ice_hydration.md).

### Spherical Conduction Metric and Surface Radiation

A 2-D Cartesian heat operator lacks the radial area-expansion term of a 3-D sphere ($\partial_r q_r + (2/r)q_r$ in 3-D versus $\partial_r q_r + (1/r)q_r$ in 2-D).
Adding a geometric radial curvature source $Q_\mathrm{metric}$ restores exact 3-D spherical radial conduction on the 2-D grid, while a series harmonic combination of half-cell rock conduction and linearized Stefan-Boltzmann radiation couples outer surface cells stably to ambient disk or space temperatures ([Gerya, 2019](../reference/bibliography.md#Primary-References)):

$$Q_\mathrm{metric} = \frac{k}{r_\mathrm{eff}^2}\left[(x - x_c)\frac{\partial T}{\partial x} + (y - y_c)\frac{\partial T}{\partial y}\right], \qquad k_\mathrm{interface}^\mathrm{eff} = \frac{2 k_\mathrm{rock} h_\mathrm{rad} \Delta}{2 k_\mathrm{rock} + h_\mathrm{rad} \Delta}$$

Here $(x_c, y_c)$ is the body center, $r_\mathrm{eff}$ is the center-regularized radial distance in m, $k_\mathrm{rock}$ is outer rock conductivity in $\text{W/(m}\cdot\text{K)}$, $h_\mathrm{rad}$ is linearized radiative conductance in $\text{W/(m}^2\cdot\text{K)}$, and $\Delta$ is cell spacing in m.

!!! details "Center regularization and radiative conductance formula"
    With `geometry.spherical_metric = true`, $r_\mathrm{eff} = \sqrt{(x - x_c)^2 + (y - y_c)^2 + \epsilon_r^2}$ regularizes $r = 0$ using $\epsilon_r = \texttt{geometry.metric\_regularization\_cells}\cdot\min(\Delta x, \Delta y)$ (default $0.5$ cells).
    Surface radiative flux $F_\mathrm{rad} = \epsilon\sigma_\mathrm{SB}(T_\mathrm{surf}^4 - T_\mathrm{disk}^4)$ factors into $h_\mathrm{rad} = \epsilon\sigma_\mathrm{SB}(T_\mathrm{surf}^2 + T_\mathrm{disk}^2)(T_\mathrm{surf} + T_\mathrm{disk})$ (`thermodynamics.sigma_sb`).

The solver takes $Q_\mathrm{metric}$ from the temperatures at the start of the step, and the rest of the conduction from the end of the step.
With one conductivity everywhere, a disturbance of the temperature dies out for any step.
Next to the center, however, one long step can turn a warm spot of 1 cell into a cold spot.
In a linear model with square cells, a spot of 1 K then falls to -0.6 K with the default regularization of 0.5 cells, and to -0.9 K with 0.25 cells.
`Erebus.jl` warns when `geometry.metric_regularization_cells` is below 0.25.
Cells that are more than twice as long as wide show this effect more strongly, and no warning covers them.
A jump of the conductivity can also make the term overshoot: it then moves more heat in one step than the well-conducting side can store.
At a surface with sticky air, the term moves about $\pi k_\mathrm{air} \Delta T \Delta t$ per metre of depth into the air, where $\Delta T$ is the temperature difference between rock and air in K.
The air spreads this heat over the box, which has no flux through its edges.
A disc of air with the radius $R_\mathrm{box}$ gives an estimate of the longest step for which a swing of the surface temperature does not grow:

$$\Delta t < (1 - f)\,\frac{(\rho c_p)_\mathrm{min} R_\mathrm{box}^2}{k_\mathrm{air}}, \qquad f = \max\left(0,\ \tfrac{1}{2}\ln\frac{R_\mathrm{box}}{R} - \tfrac{3}{8}\right)$$

Here $(\rho c_p)_\mathrm{min}$ is the lowest volumetric heat capacity in $\text{J/(m}^3\cdot\text{K)}$ and $R$ is the radius of the body in m.
The radius $R_\mathrm{box}$ is the short side of the box over $\sqrt{\pi}$, and at most $10 R$.
The share $f$ accounts for the air next to the body in a wide box, which cools more than the mean of the box.
For a body of 10 km in a box of 28 km the estimate is 7900 yr.
In a linear model of the step for such a box, a swing grows only above twice this value.
`Erebus.jl` warns when `time.dt_longest` is above the estimate.

Below the estimate, one step can still take the surface below the temperature of the air.
This happens when the surface temperature changes suddenly by a large amount $\Delta T$.
In a box up to about 3.7 body radii wide, the undershoot is at most $\Delta T$ times the step over the estimate; in a wider box it is at most $\Delta T$.
With 17 nodes per side, a step of 7500 yr takes the surface of a 400 K body in air of 170 K to 81 K, and with 141 nodes to 64 K.
A step of 790 yr causes no undershoot.
The undershoot then dies out.
The limit `time.DTmax` on the temperature change per step also limits its size.

Inside the body, liquid metal, soft turbulence or hydrothermal convection can make a region conduct much better than the rock around it.
The size of this region changes during a run, so no bound follows from the configuration.
There too, only `time.DTmax` limits the size of an overshoot.
`Erebus.jl` warns when this limit is above 20 K, the value of the [rain-out validation case](../validation/core_formation.md), and the body has a surface with sticky air, `melting.soft_turbulence` or `hydrothermal.active`.

**Where this is checked.** [Spherical Heat Conduction](../validation/thermal_conduction.md), `test/test_geometry_radiation.jl` and `test/test_spherical_term_step.jl`.

---

## Drift-Flux Segregation and Self-Gravity

### Core and Silicate Melt Drift-Flux Equations

Dense liquid iron and buoyant silicate magma migrate relative to the deforming rock matrix through operator-split finite-volume drift-flux transport rather than extra velocity rows in the Stokes-Darcy matrix:

$$\frac{\partial \phi_m}{\partial t} + \nabla \cdot (\phi_m \mathbf{v}_\mathrm{matrix}) + \nabla \cdot (\phi_m \mathbf{v}_\mathrm{seg}) = 0$$

Realized phase segregation flux $J$ across density contrast $\Delta\rho$ under gravity $g$ deposits local frictional heating $Q_\mathrm{diss} = \Delta\rho\,g\,J$ alongside conservative donor-receiver sensible heat exchange ([Iron Core Formation and Metal Segregation](core_formation.md); [Magma Ascent & Matrix Compaction](magma_compaction.md)).

**Where this is checked.** [Core Formation](../validation/core_formation.md) and `test/test_magma_transport.jl`.

### Two-Dimensional Poisson Self-Gravity

For planar 2-D disk runs, gravitational potential $\Phi$ satisfies a 2-D Cartesian Poisson equation whose source density is scaled by $2/3$ so interior radial gravity matches a uniform-density 3-D sphere ([Gerya, 2019](../reference/bibliography.md#Primary-References)):

$$\nabla^2 \Phi = 4\pi G \left(\frac{2}{3}\rho\right), \qquad \mathbf{g} = -\nabla\Phi$$

Outside a dense segregated core, however, a 2-D cylindrical Green's function decays as $1/r$ rather than $1/r^2$, overpredicting core-excess surface gravity on differentiated spheres by a factor of $R/r_c$ ($14.3\%$ total surface-gravity excess for a half-radius core at $7000\;\text{kg/m}^3$ inside a $3000\;\text{kg/m}^3$ mantle).

**Where this is checked.** `test/test_gravity_differentiated.jl`.

### Three-Dimensional Enclosed-Mass Self-Gravity

To capture exact $1/r^2$ exterior decay around a differentiating core, the default 3-D enclosed-mass gravity solver sums spherical marker masses into radial shells and integrates gravitational potential $\Phi(r)$ inward onto pressure nodes:

$$g(r) = \frac{G M_\mathrm{3D}(<r)}{r^2}$$

Differentiating this nodal potential on staggered cell faces guarantees exact zero discrete curl so hydrostatically stratified spheres develop no spurious circulation, and subtracting any net 2-D body-force asymmetry prevents rigid-body drift of the planetesimal in the box.

![Two-layer differentiated body self-gravity benchmark](../assets/gravity_two_layer_benchmark.png)

*Figure 1: Radial acceleration $g(r)$ (panel a) and core-excess gravity anomaly (panel b, comparing 3-D $1/r^2$ enclosed-mass decay against 2-D $1/r$ Poisson decay) for a differentiated body ($R = 50\;\text{km}$, $r_c = 25\;\text{km}$, $\rho_c = 7000\;\text{kg/m}^3$, $\rho_m = 3000\;\text{kg/m}^3$).*

!!! details "Radial binning, inner-bin regularization, and body-frame acceleration removal"
    Under `geometry.gravity_mode = :enclosed_mass` (default), rock markers (`tm < 3`) accumulate $M_{\mathrm{3D}}(<r) = \sum \rho_m A_m(2r_m)$ into $N_r = \texttt{geometry.gravity\_nr\_factor}\times N_x$ radial bins, ramping linearly $g(r) = g(r_1)r/r_1$ inside $r_1 = R/N_r$ so $g(0) = 0$ and integrating $\Phi(r) = -GM_{\mathrm{total}}/r_{\max} - \int_r^{r_{\max}} g(r')\,\mathrm{d}r'$.
    `remove_net_body_acceleration!` subtracts mass-weighted net accelerations $(a_x, a_y)$ from $(g_x, g_y)$ (adding $a_x(x - x_c) + a_y(y - y_c)$ to $\Phi$) so unweighted 2-D momentum forces sum to zero.

**Where this is checked.** `test/test_gravity_differentiated.jl`, [Core Formation](../validation/core_formation.md), and [3-D Spherical Geometry & Porous Melting Regimes](../validation/sphere_l16_3d.md).
