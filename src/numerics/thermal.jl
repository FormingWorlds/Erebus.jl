"""
Exception thrown when outer thermochemical iterations fail to converge within
`max_thermochemical_iterations` after exceeding `max_dt_reductions`.

$(FIELDS)
"""
struct ThermochemicalConvergenceError <: Exception
    step::Int
    tkerr::Float64
    pferr::Float64
    dt::Float64
    msg::String
end

function ThermochemicalConvergenceError(
    step::Int,
    tkerr::Float64,
    pferr::Float64,
    dt::Float64;
    msg::String="Thermochemical iterations failed to converge",
)
    return ThermochemicalConvergenceError(step, tkerr, pferr, dt, msg)
end

function Base.showerror(io::IO, e::ThermochemicalConvergenceError)
    return print(
        io,
        "ThermochemicalConvergenceError: ",
        e.msg,
        " at step ",
        e.step,
        " (tkerr: ",
        e.tkerr,
        " K, pferr: ",
        e.pferr,
        " Pa, dt: ",
        e.dt,
        " s)",
    )
end

"""
Return linearized phase-change diagonal rate `[W/(m^3 K)]` and RHS source `[W/m^3]` at P-node `(i, j)`.

$(SIGNATURES)

# Arguments
- `i`, `j`: P-grid indices (`Int`).
- `inv_dt`: Inverse timestep `1 / dt` [1/s].
- `C_extra`: Optional non-negative P-node phase/reaction heat capacity [J/(m^3 K)], or `nothing`.
- `tk_iter`: Optional P-node iterate temperature where `C_extra` and `Q_ice` are linearized [K], or `nothing`.
- `Q_ice`: Optional P-node conservative pore-ice enthalpy source [W/m^3], or `nothing`.

# Returns
- `(c_dt, rhs_add)`: LHS diagonal increment [W/(m^3 K)] and RHS increment [W/m^3].
"""
@inline function _extra_thermal_diag_and_rhs(
    i::Int, j::Int, inv_dt::Float64, C_extra, tk_iter, Q_ice
)
    c_dt = C_extra === nothing ? 0.0 : @inbounds(C_extra[i, j]) * inv_dt
    t_it = tk_iter === nothing ? 0.0 : @inbounds(tk_iter[i, j])
    q_ic = Q_ice === nothing ? 0.0 : @inbounds(Q_ice[i, j])
    return c_dt, c_dt * t_it + q_ic
end

"""
Assemble all thermal energy equations owned by grid column `j` into `sink` and `RT`.

$(SIGNATURES)

Dirichlet `fixed` interior nodes emit explicit `0.0` coefficients on their 4 off-diagonal
5-point stencil neighbors and `1.0` on the diagonal so the CSC sparsity pattern remains
invariant across changes to `fixed`.
"""
function _assemble_thermal_column!(sink, RT, ctx, j::Int)
    (;
        Ny1,
        Nx1,
        inv_dx2,
        inv_dy2,
        inv_dt,
        tk1,
        RHOCP,
        KX,
        KY,
        HR,
        HA,
        HS,
        DHP,
        Q_metric,
        Q_lat,
        Q_seg,
        Q_fluid,
        C_extra,
        tk_iter,
        Q_ice,
        fixed,
    ) = ctx

    @inbounds for i in 1:Ny1
        gk = (j - 1) * Ny1 + i
        if i == 1 || i == Ny1 || j == 1 || j == Nx1
            _add_lse!(sink, 1.0, gk, gk)
            if j == 1
                _add_lse!(sink, -1.0, gk, gk + Ny1)
            elseif j == Nx1
                _add_lse!(sink, -1.0, gk, gk - Ny1)
            end
            if i == 1 && 1 < j < Nx1
                _add_lse!(sink, -1.0, gk, gk + 1)
            elseif i == Ny1 && 1 < j < Nx1
                _add_lse!(sink, -1.0, gk, gk - 1)
            end
        elseif fixed !== nothing && fixed[i, j]
            _add_lse!(sink, 0.0, gk, gk - Ny1)
            _add_lse!(sink, 0.0, gk, gk - 1)
            _add_lse!(sink, 1.0, gk, gk)
            _add_lse!(sink, 0.0, gk, gk + 1)
            _add_lse!(sink, 0.0, gk, gk + Ny1)
            RT[gk] = tk1[i, j]
        else
            Kx1 = KX[i, j - 1]
            Kx2 = KX[i, j]
            Ky1 = KY[i - 1, j]
            Ky2 = KY[i, j]
            c_dt, rhs_phase = _extra_thermal_diag_and_rhs(
                i, j, inv_dt, C_extra, tk_iter, Q_ice
            )
            _add_lse!(sink, -Kx1 * inv_dx2, gk, gk - Ny1)
            _add_lse!(sink, -Ky1 * inv_dy2, gk, gk - 1)
            _add_lse!(
                sink,
                RHOCP[i, j] * inv_dt + c_dt + (Kx1 + Kx2) * inv_dx2 + (Ky1 + Ky2) * inv_dy2,
                gk,
                gk,
            )
            _add_lse!(sink, -Ky2 * inv_dy2, gk, gk + 1)
            _add_lse!(sink, -Kx2 * inv_dx2, gk, gk + Ny1)
            rhs =
                RHOCP[i, j] * inv_dt * tk1[i, j] +
                rhs_phase +
                HR[i, j] +
                HA[i, j] +
                HS[i, j] +
                DHP[i, j]
            Q_metric !== nothing && (rhs += Q_metric[i, j])
            Q_lat !== nothing && (rhs += Q_lat[i, j])
            Q_seg !== nothing && (rhs += Q_seg[i, j])
            Q_fluid !== nothing && (rhs += Q_fluid[i, j])
            RT[gk] = rhs
        end
    end
    return nothing
end

"""
Assemble the LHS sparse coefficient matrix and fill RHS coefficient vector
of the energy conservation (heat) equation.

$(SIGNATURES)

# Arguments
- `tk1`: Step-start temperature at P nodes [K].
- `RHOCP`: Sensible volumetric heat capacity at P nodes [J/(m^3 K)].
- `KX`: Thermal conductivity at Vx nodes [W/(m K)].
- `KY`: Thermal conductivity at Vy nodes [W/(m K)].
- `HR`: Radioactive heating at P nodes [W/m^3].
- `HA`: Adiabatic heating at P nodes [W/m^3].
- `HS`: Shear heating at P nodes [W/m^3].
- `DHP`: Mineral reaction enthalpy rate at P nodes [W/m^3].
- `RT`: Thermal RHS coefficient vector [W/m^3].
- `dt`: Current timestep duration [s].

# Keyword Arguments
- `coords`: Grid coordinates (`GridCoordinates`).
- `LT`: Optional `ExtendableSparseMatrix` buffer to reuse.
- `Q_metric`: Optional spherical metric heat source [W/m^3].
- `Q_lat`: Optional surface sublimation cooling source [W/m^3].
- `Q_seg`: Optional segregation heating source [W/m^3].
- `Q_fluid`: Optional pore-fluid advection heat source [W/m^3].
- `C_extra`: Optional linearized phase/reaction heat capacity [J/(m^3 K)].
- `tk_iter`: Optional temperature iterate paired with `C_extra` [K].
- `Q_ice`: Optional conservative pore-ice fusion enthalpy rate [W/m^3].
- `workspace`: Optional `ThermalLSEWorkspace` buffer.
- `fixed`: Optional `Bool` mask of interior P nodes held at `T = tk1`.

# Returns
- `LT`: Assembled LHS sparse coefficient matrix.

# Throws
- `ArgumentError`: If `fixed`, `C_extra`, `tk_iter`, or `Q_ice` dimensions differ from `size(tk1)`.
"""
function assemble_thermal_lse!(
    tk1,
    RHOCP,
    KX,
    KY,
    HR,
    HA,
    HS,
    DHP,
    RT,
    dt;
    coords::GridCoordinates=default_grid_coordinates(),
    LT=nothing,
    Q_metric=nothing,
    Q_lat=nothing,
    Q_seg=nothing,
    Q_fluid=nothing,
    C_extra=nothing,
    tk_iter=nothing,
    Q_ice=nothing,
    workspace=nothing,
    fixed=nothing,
)
    Ny1, Nx1 = size(tk1)
    @unpack_coords coords dx dy
    (fixed === nothing || size(fixed) == (Ny1, Nx1)) ||
        throw(ArgumentError("fixed must have the size of the P grid"))
    (C_extra === nothing || size(C_extra) == (Ny1, Nx1)) ||
        throw(ArgumentError("C_extra must have the size of the P grid"))
    (C_extra === nothing || (tk_iter !== nothing && size(tk_iter) == (Ny1, Nx1))) ||
        throw(ArgumentError("tk_iter must match the P grid when C_extra is provided"))
    (Q_ice === nothing || size(Q_ice) == (Ny1, Nx1)) ||
        throw(ArgumentError("Q_ice must have the size of the P grid"))
    inv_dt = inv(Float64(dt))

    use_ws =
        workspace !== nothing &&
        hasproperty(workspace, :Ny1) &&
        hasproperty(workspace, :Nx1) &&
        hasproperty(workspace, :LT) &&
        hasproperty(workspace, :is_initialized) &&
        workspace.Ny1 == Ny1 &&
        workspace.Nx1 == Nx1
    if use_ws && !workspace.is_initialized && !isempty(workspace.LT.cscmatrix.nzval)
        workspace.LT = ExtendableSparseMatrix(Ny1 * Nx1, Ny1 * Nx1)
    end
    use_csc_sink = use_ws && workspace.is_initialized

    LT = if use_ws
        workspace.LT
    elseif LT === nothing
        ExtendableSparseMatrix(Ny1 * Nx1, Ny1 * Nx1)
    else
        flush!(LT)
        if !isempty(LT.cscmatrix.nzval)
            fill!(LT.cscmatrix.nzval, 0.0)
        end
        LT
    end
    if use_csc_sink
        fill!(LT.cscmatrix.nzval, 0.0)
    end
    fill!(RT, 0.0)

    ctx = (;
        Ny1,
        Nx1,
        inv_dx2=inv(dx_val^2),
        inv_dy2=inv(dy_val^2),
        inv_dt,
        tk1,
        RHOCP,
        KX,
        KY,
        HR,
        HA,
        HS,
        DHP,
        Q_metric,
        Q_lat,
        Q_seg,
        Q_fluid,
        C_extra,
        tk_iter,
        Q_ice,
        fixed,
    )

    sink = use_csc_sink ? LT.cscmatrix : LT
    if use_csc_sink && Threads.nthreads() > 1
        Threads.@threads for j in 1:Nx1
            _assemble_thermal_column!(sink, RT, ctx, j)
        end
    else
        for j in 1:Nx1
            _assemble_thermal_column!(sink, RT, ctx, j)
        end
    end

    use_csc_sink || _finalize_assembled_lse!(LT, workspace, Ny1, Nx1)
    return LT
end # function assemble_thermal_lse!

"""
    compute_fixed_surface_mask!(fixed, coords; xcenter, ycenter, rplanet)

Mark the interior P nodes outside the planet, where the temperature is fixed.

$(SIGNATURES)

A node is fixed when its distance to the centre exceeds `rplanet`. The box-edge nodes keep
their zero-flux rows and are never fixed.

# Arguments
- `fixed`: Bool matrix of the P grid, overwritten
- `coords`: grid coordinates
- `xcenter`, `ycenter`: planet centre [m]
- `rplanet`: planet radius [m]

# Returns
- `Int`: the number of fixed nodes

# Throws
- `ArgumentError`: if `fixed` does not have the size of the P grid
- `DomainError`: if `rplanet` is not positive and finite, or the centre is not finite
"""
function compute_fixed_surface_mask!(
    fixed::AbstractMatrix{Bool},
    coords::GridCoordinates;
    xcenter::Real,
    ycenter::Real,
    rplanet::Real,
)
    size(fixed) == (coords.Ny1, coords.Nx1) ||
        throw(ArgumentError("fixed must have the size of the P grid"))
    (isfinite(rplanet) && rplanet > 0.0) ||
        throw(DomainError(rplanet, "rplanet must be positive and finite"))
    (isfinite(xcenter) && isfinite(ycenter)) ||
        throw(DomainError((xcenter, ycenter), "the planet centre must be finite"))
    fill!(fixed, false)
    r2max = Float64(rplanet)^2
    n = 0
    @inbounds for j in 2:(coords.Nx1 - 1), i in 2:(coords.Ny1 - 1)
        r2 = (coords.xp[j] - xcenter)^2 + (coords.yp[i] - ycenter)^2
        if r2 > r2max
            fixed[i, j] = true
            n += 1
        end
    end
    return n
end

# Distance [m] from the inside point (a, b) along +s to the circle a^2 + b^2 = R^2,
# where a is the coordinate along the face line and b the one across it.
@inline function _distance_to_circle(a, b, R, s)
    return sqrt(max(R^2 - b^2, 0.0)) - s * a
end

"""
    apply_cut_cell_conductance!(KX, KY, fixed, coords; xcenter, ycenter, rplanet,
                                d_floor=1.0e-3)

Place the fixed temperature at the planet radius on the faces between a free node and a
fixed node outside the planet.

$(SIGNATURES)

Such a face gets `K dx / d` (or `K dy / d`), where `K` is its conductivity on entry and
`d` the distance from the free node to the circle `r = rplanet` along the face line, at
least `d_floor dx`. The flux of the face is then `K (T_fixed - T) / d`, so the fixed value
acts at `rplanet` and not at the fixed node. A fixed node inside the planet keeps the face
as it is (distance `dx`). Other faces do not change.

# Arguments
- `KX`, `KY`: conductivity at Vx and Vy nodes [W/(m K)], changed in place
- `fixed`: Bool mask of the P grid from `compute_fixed_surface_mask!`
- `coords`: grid coordinates
- `xcenter`, `ycenter`: planet centre [m]
- `rplanet`: planet radius [m]
- `d_floor`: smallest distance in cells [-]

# Returns
- `Int`: the number of faces changed

# Throws
- `ArgumentError`: if an array does not have the size of the P grid
- `DomainError`: if `d_floor` is not in (0, 1]
"""
function apply_cut_cell_conductance!(
    KX::AbstractMatrix{Float64},
    KY::AbstractMatrix{Float64},
    fixed::AbstractMatrix{Bool},
    coords::GridCoordinates;
    xcenter::Real,
    ycenter::Real,
    rplanet::Real,
    d_floor::Real=1.0e-3,
)
    p_size = (coords.Ny1, coords.Nx1)
    all(a -> size(a) == p_size, (KX, KY, fixed)) ||
        throw(ArgumentError("KX, KY and fixed must have the size of the P grid"))
    (isfinite(d_floor) && 0.0 < d_floor <= 1.0) ||
        throw(DomainError(d_floor, "d_floor must be in (0, 1]"))
    R = Float64(rplanet)
    outside(i, j) = hypot(coords.xp[j] - xcenter, coords.yp[i] - ycenter) > R
    n = 0
    @inbounds for j in 2:(coords.Nx1 - 2), i in 2:(coords.Ny1 - 1)
        fixed[i, j] == fixed[i, j + 1] && continue
        jin, s = fixed[i, j] ? (j + 1, -1.0) : (j, 1.0)
        outside(i, fixed[i, j] ? j : j + 1) || continue
        a = coords.xp[jin] - xcenter
        b = coords.yp[i] - ycenter
        d = max(_distance_to_circle(a, b, R, s), d_floor * coords.dx)
        KX[i, j] *= min(coords.dx / d, inv(d_floor))
        n += 1
    end
    @inbounds for j in 2:(coords.Nx1 - 1), i in 2:(coords.Ny1 - 2)
        fixed[i, j] == fixed[i + 1, j] && continue
        iin, s = fixed[i, j] ? (i + 1, -1.0) : (i, 1.0)
        outside(fixed[i, j] ? i : i + 1, j) || continue
        a = coords.yp[iin] - ycenter
        b = coords.xp[j] - xcenter
        d = max(_distance_to_circle(a, b, R, s), d_floor * coords.dy)
        KY[i, j] *= min(coords.dy / d, inv(d_floor))
        n += 1
    end
    return n
end

# Upwind inflow rate rhocpf(T_up) * q / h of one face [W/(m^3 K)]; 0 for outflow.
@inline function _upwind_face_rate(q, T_up, h, rhocpf)
    isnan(q) && throw(DomainError(q, "Darcy flux must not be NaN"))
    q > 0.0 || return 0.0
    c = rhocpf(T_up)
    (isfinite(c) && c >= 0.0) ||
        throw(DomainError(c, "fluid heat capacity must be finite and not negative"))
    return c * q / h
end

"""
Return the upwind inflow volumetric heat contribution [W/m^3] across one cell face.

# Arguments
- `q`: Inward Darcy filtration flux [m/s].
- `T_up`: Upstream node temperature [K].
- `T_p`: Receiver P-node temperature [K].
- `h`: Grid spacing across the face [m].
- `rhocpf`: Fluid volumetric heat capacity function of temperature [J/(m^3 K)].

# Returns
- `Float64`: Volumetric heat rate [W/m^3]; `0.0` when `q <= 0`.

# Throws
- `DomainError`: If `q` is `NaN` or `rhocpf(T_up)` is negative or non-finite.
"""
@inline function _upwind_inflow_heat(q, T_up, T_p, h, rhocpf)
    return _upwind_face_rate(q, T_up, h, rhocpf) * (T_up - T_p)
end

"""
Validate finite planetesimal centre coordinates for spherical fluid heat advection.

# Arguments
- `spherical_flow`: Whether spherical-slice face weights are enabled (`Bool`).
- `xcenter`, `ycenter`: Planetesimal centre coordinates [m].

# Returns
- `(xc, yc)`: `Float64` centre coordinates [m].

# Throws
- `ArgumentError`: If `spherical_flow = true` and `(xcenter, ycenter)` is non-finite.
"""
@inline function _validate_fluid_advection_spherical(
    spherical_flow::Bool, xcenter::Real, ycenter::Real
)
    xc = Float64(xcenter)
    yc = Float64(ycenter)
    if spherical_flow && !(isfinite(xc) && isfinite(yc))
        throw(ArgumentError("spherical_flow = true needs a finite xcenter and ycenter"))
    end
    return xc, yc
end

"""
Return `(mW, mE, mN, mS)` inflow face multipliers `[-]` for P-node `(i, j)`.

# Arguments
- `spherical_flow`: Whether spherical-slice face weights are enabled (`Bool`).
- `i`, `j`: Interior P-node indices (`Int`).
- `coords`: Staggered grid coordinates (`GridCoordinates`).
- `xc`, `yc`: Planetesimal centre coordinates [m].

# Returns
- `NTuple{4,Float64}`: West, east, north, and south face multipliers `[-]`.

# Throws
- `DomainError`: If `spherical_flow = true` and `(xc, yc)` or grid coordinates are non-finite.
"""
@inline function _fluid_advection_face_weights(
    spherical_flow::Bool, i::Int, j::Int, coords::GridCoordinates, xc::Float64, yc::Float64
)
    if spherical_flow
        w = flow_metric_face_weights(i, j, coords; xcenter=xc, ycenter=yc)
        return w[1], w[2], w[3], w[4]
    end
    return 1.0, 1.0, 1.0, 1.0
end

"""
    compute_fluid_advection_heat!(
        Q, tk, qxD, qyD, rhocpf;
        coords=default_grid_coordinates(), spherical_flow=false, xcenter=NaN, ycenter=NaN
    )

Compute the volumetric heat rate from pore fluid advection at interior P nodes.

Each face with inflow adds `m_F * rhocpf(T_up) * |q| * (T_up - T) / h`, the first-order
upwind form of `-rhocp_f q . grad(T)` in the frame of the solid, where `m_F = 1` when
`spherical_flow = false` and `m_F = w_F / w_P` (`flow_metric_face_weights`) when
`spherical_flow = true`. With `spherical_flow = true`, constant `rhocpf`, and zero flux on
the outer boundary faces, the `w_P`-weighted 3-D volume sum `sum(w_P * Q * dx * dy)`
telescopes to zero on every discrete spherical divergence-free flow. Outflow faces add
nothing. An explicit step with this source alone brings a node no further than its upstream
nodes while `dt * fluid_advection_inflow_rate(...)` stays at or below 1. Ghost nodes hold
zero.

# Parameters
- `Q`: output heat rate at P nodes [W/m^3]
- `tk`: temperature at P nodes [K]
- `qxD`, `qyD`: Darcy flux at Vx and Vy nodes [m/s]
- `rhocpf`: function of temperature that returns the fluid heat capacity [J/(m^3 K)]
- `coords`: grid coordinates
- `spherical_flow`: multiply inflow face rates by `m_F = w_F / w_P` (`Bool`, default `false`)
- `xcenter`, `ycenter`: planetesimal centre coordinates [m], required finite when `spherical_flow = true`

# Returns
- `nothing`

# Raises
- `ArgumentError`: when array sizes differ from the P grid or `spherical_flow = true` with non-finite `xcenter` or `ycenter`
- `DomainError`: when `rhocpf` returns a negative or non-finite value on an inflow face
"""
function compute_fluid_advection_heat!(
    Q,
    tk,
    qxD,
    qyD,
    rhocpf;
    coords::GridCoordinates=default_grid_coordinates(),
    spherical_flow::Bool=false,
    xcenter::Real=NaN,
    ycenter::Real=NaN,
)
    @unpack_coords coords dx dy
    grid_size = (coords.Ny1, coords.Nx1)
    if size(Q) != grid_size ||
        size(tk) != grid_size ||
        size(qxD) != grid_size ||
        size(qyD) != grid_size
        throw(ArgumentError("Q, tk, qxD and qyD must have the P grid size $grid_size"))
    end
    xc, yc = _validate_fluid_advection_spherical(spherical_flow, xcenter, ycenter)
    fill!(Q, 0.0)
    @inbounds for j in 2:(coords.Nx1 - 1), i in 2:(coords.Ny1 - 1)
        mW, mE, mN, mS = _fluid_advection_face_weights(spherical_flow, i, j, coords, xc, yc)
        T_p = tk[i, j]
        Q[i, j] =
            mW * _upwind_inflow_heat(qxD[i, j - 1], tk[i, j - 1], T_p, dx_val, rhocpf) +
            mE * _upwind_inflow_heat(-qxD[i, j], tk[i, j + 1], T_p, dx_val, rhocpf) +
            mN * _upwind_inflow_heat(qyD[i - 1, j], tk[i - 1, j], T_p, dy_val, rhocpf) +
            mS * _upwind_inflow_heat(-qyD[i, j], tk[i + 1, j], T_p, dy_val, rhocpf)
    end
    return nothing
end

"""
    fluid_advection_inflow_rate(
        tk, qxD, qyD, RHOCP, rhocpf;
        coords=default_grid_coordinates(), spherical_flow=false, xcenter=NaN, ycenter=NaN
    )

Largest inflow rate of the upwind fluid heat term over the interior P nodes [1/s].

For each node the rate is the sum over inflow faces of `m_F * rhocpf(T_up) * |q| / (RHOCP * h)`,
with the same face multipliers and upstream temperatures as `compute_fluid_advection_heat!`.
An explicit step with `dt * rate <= 1` keeps the node between its upstream temperatures.

# Parameters
- `tk`: temperature at P nodes [K]
- `qxD`, `qyD`: Darcy flux at Vx and Vy nodes [m/s]
- `RHOCP`: bulk volumetric heat capacity at P nodes [J/(m^3 K)]
- `rhocpf`: function of temperature that returns the fluid heat capacity [J/(m^3 K)]
- `coords`: grid coordinates
- `spherical_flow`: multiply inflow face rates by `m_F = w_F / w_P` (`Bool`, default `false`)
- `xcenter`, `ycenter`: planetesimal centre coordinates [m], required finite when `spherical_flow = true`

# Returns
- `Float64`: the largest rate, 0 when no face has inflow

# Raises
- `ArgumentError`: when array sizes differ from the P grid or `spherical_flow = true` with non-finite `xcenter` or `ycenter`
- `DomainError`: when `rhocpf` is negative or not finite on an inflow face, or `RHOCP` is
  not positive at a node with a positive inflow rate
"""
function fluid_advection_inflow_rate(
    tk,
    qxD,
    qyD,
    RHOCP,
    rhocpf;
    coords::GridCoordinates=default_grid_coordinates(),
    spherical_flow::Bool=false,
    xcenter::Real=NaN,
    ycenter::Real=NaN,
)
    @unpack_coords coords dx dy
    grid_size = (coords.Ny1, coords.Nx1)
    if size(tk) != grid_size ||
        size(qxD) != grid_size ||
        size(qyD) != grid_size ||
        size(RHOCP) != grid_size
        throw(ArgumentError("tk, qxD, qyD and RHOCP must have the P grid size $grid_size"))
    end
    xc, yc = _validate_fluid_advection_spherical(spherical_flow, xcenter, ycenter)
    rate = 0.0
    @inbounds for j in 2:(coords.Nx1 - 1), i in 2:(coords.Ny1 - 1)
        mW, mE, mN, mS = _fluid_advection_face_weights(spherical_flow, i, j, coords, xc, yc)
        r =
            mW * _upwind_face_rate(qxD[i, j - 1], tk[i, j - 1], dx_val, rhocpf) +
            mE * _upwind_face_rate(-qxD[i, j], tk[i, j + 1], dx_val, rhocpf) +
            mN * _upwind_face_rate(qyD[i - 1, j], tk[i - 1, j], dy_val, rhocpf) +
            mS * _upwind_face_rate(-qyD[i, j], tk[i + 1, j], dy_val, rhocpf)
        r > 0.0 || continue
        RHOCP[i, j] > 0.0 || throw(
            DomainError(
                RHOCP[i, j],
                "RHOCP must be positive at a node with a positive inflow rate",
            ),
        )
        rate = max(rate, r / RHOCP[i, j])
    end
    return rate
end

"""
    apply_radiative_surface_boundary!(
        KX, KY, tk, coords, rplanet, xcenter, ycenter, T_amb;
        emissivity=0.9, sigma_sb=5.670374419e-8, k_rock=nothing,
        marker_property_mode=1, phi=0.0, kfluid=50.0, tau_LW=0.0,
        phi_dry_surface=nothing, phi_fe=0.0, k_metal=40.0
    )

Apply linearized Stefan-Boltzmann radiative cooling at planetesimal-sticky air
interface faces.

Modifies interface conductivities in KX and KY using harmonic series resistance:

    1 / U_eff = (Δ / (2 * k_bulk)) + (1 / h_rad)
    k_face = U_eff * Δ = 2 * k_bulk * (h_rad * Δ) / (2 * k_bulk + h_rad * Δ)

where `h_rad = compute_effective_radiation_htc(T_surf, T_amb, tau_LW; emissivity, sigma_sb)`,
and `k_bulk` is local rock thermal conductivity: evaluated dynamically from
`compute_ksolidm(T_surf, marker_property_mode)`, mixed with `k_metal` at the share `phi_fe`
([`metal_blended_conductivity`](@ref)) and then with the pores, when `k_rock === nothing`, or given by constant
scalar `k_rock` when specified.

# Arguments
- `KX`: Horizontal conductivity array at Vx nodes [W/(m K)]
- `KY`: Vertical conductivity array at Vy nodes [W/(m K)]
- `tk`: Temperature field [K] at P nodes
- `coords`: Grid coordinate descriptors
- `rplanet`: Planetesimal radius [m]
- `xcenter`: Center horizontal coordinate [m]
- `ycenter`: Center vertical coordinate [m]
- `T_amb`: Ambient disk temperature [K]
- `emissivity`: Radiative emissivity [-] (default: 0.9)
- `sigma_sb`: Stefan-Boltzmann constant [W/(m^2 K^4)] (default: 5.670374419e-8)
- `k_rock`: Rock thermal conductivity [W/(m K)] override
  (default: `nothing` for temperature-dependent calculation)
- `marker_property_mode`: Marker property regime index (default: 1)
- `phi`: Pore fluid fraction [-] (default: 0.0)
- `kfluid`: Pore fluid conductivity [W/(m K)] (default: 50.0)
- `tau_LW`: Infrared optical depth of atmosphere for greenhouse blanketing (default: 0.0)
- `phi_dry_surface`: Dry porosity of the surface rock for `porosity.model = :henke2012`;
  `k_bulk = k_porous(k_grain, phi_dry_surface)` (default: `nothing`, not used)
- `phi_fe`: Share of metal in the solid of the surface rock [-] (default: 0.0)
- `k_metal`: Metallic thermal conductivity [W/(m K)] (default: 40.0)

# Returns
- `nothing`

# Throws
- `DomainError`: If `phi_fe` is outside `[0, 1]` or non-finite, or if `phi_fe > 0` and
  `k_metal` is not positive and finite.
"""
function apply_radiative_surface_boundary!(
    KX::AbstractMatrix{Float64},
    KY::AbstractMatrix{Float64},
    tk::AbstractMatrix{Float64},
    coords::GridCoordinates,
    rplanet::Real,
    xcenter::Real,
    ycenter::Real,
    T_amb::Real;
    emissivity::Real=0.9,
    sigma_sb::Real=5.670374419e-8,
    k_rock::Union{Real,Nothing}=nothing,
    marker_property_mode::Int=1,
    phi::Real=0.0,
    kfluid::Real=50.0,
    tau_LW::Real=0.0,
    phi_dry_surface::Union{Nothing,Real}=nothing,
    phi_fe::Real=0.0,
    k_metal::Real=40.0,
)
    (isfinite(phi_fe) && 0.0 <= phi_fe <= 1.0) || throw(
        DomainError(
            phi_fe, "Surface metal volume fraction phi_fe must be finite and in [0, 1]"
        ),
    )
    if phi_fe > 0.0
        (isfinite(k_metal) && k_metal > 0.0) || throw(
            DomainError(
                k_metal,
                "Metal thermal conductivity k_metal must be positive and finite",
            ),
        )
    end
    Ny1, Nx1 = coords.Ny1, coords.Nx1
    dx = coords.dx
    dy = coords.dy
    rplanet2 = rplanet^2
    function face_k(T_surf, dl)
        h_rad = if T_surf > 0.0 && T_amb > 0.0 && isfinite(T_surf) && isfinite(T_amb)
            compute_effective_radiation_htc(
                T_surf, T_amb, tau_LW; emissivity=emissivity, sigma_sb=sigma_sb
            )
        else
            0.0
        end
        k_rad = h_rad * dl
        k_bulk = if k_rock !== nothing
            Float64(k_rock)
        else
            k_sil = compute_ksolidm(T_surf, marker_property_mode)
            k_solid = if phi_fe > 0.0
                metal_blended_conductivity(k_sil, k_metal, phi_fe)
            else
                k_sil
            end
            if phi_dry_surface !== nothing
                k_porous(k_solid, phi_dry_surface)
            else
                phi > 0.0 ? ktotal(k_solid, Float64(kfluid), Float64(phi)) : k_solid
            end
        end
        return (2.0 * k_bulk * k_rad) / (2.0 * k_bulk + k_rad)
    end

    # Horizontal faces KX[i, j] between P(i, j) and P(i, j+1)
    @inbounds for j in 1:(Nx1 - 1)
        xj1 = coords.xp[j] - xcenter
        xj2 = coords.xp[j + 1] - xcenter
        for i in 1:Ny1
            yi = coords.yp[i] - ycenter
            is_rock1 = (xj1^2 + yi^2) <= rplanet2
            is_rock2 = (xj2^2 + yi^2) <= rplanet2
            if is_rock1 != is_rock2
                T_surf = is_rock1 ? tk[i, j] : tk[i, j + 1]
                KX[i, j] = face_k(T_surf, dx)
            end
        end
    end

    # Vertical faces KY[i, j] between P(i, j) and P(i+1, j)
    @inbounds for j in 1:Nx1
        xj = coords.xp[j] - xcenter
        for i in 1:(Ny1 - 1)
            yi1 = coords.yp[i] - ycenter
            yi2 = coords.yp[i + 1] - ycenter
            is_rock1 = (xj^2 + yi1^2) <= rplanet2
            is_rock2 = (xj^2 + yi2^2) <= rplanet2
            if is_rock1 != is_rock2
                T_surf = is_rock1 ? tk[i, j] : tk[i + 1, j]
                KY[i, j] = face_k(T_surf, dy)
            end
        end
    end
    return nothing
end

"""
    compute_face_venting_permeability(
        k_v, breached, ice_sealing, T_surf, peff, sigma_t;
        t_freeze=273.15, dt_seal=10.0, k_seal_min_ratio=1.0e-6,
        kappa_frac=1.0e3, gamma_frac=1.0, k_frac_max=1.0e-9,
    )

Compute effective rock face permeability at the planetesimal surface, accounting for
tensile hydrofracture breaching or cryogenic pore ice sealing.

# Arguments
- `k_v::Real`: Reference matrix permeability [m^2].
- `breached::Bool`: Whether tensile failure has ruptured the rock lid.
- `ice_sealing::Bool`: Whether cryogenic pore ice sealing is active below freezing.
- `T_surf::Real`: Local surface rock temperature [K].
- `peff::Real`: Terzaghi effective stress `P_t - P_f` [Pa].
- `sigma_t::Real`: Rock tensile strength [Pa].

# Keywords
- `t_freeze::Real`: Water freezing temperature [K] (default: 273.15).
- `dt_seal::Real`: Temperature sealing interval [K] (default: 10.0).
- `k_seal_min_ratio::Real`: Minimum residual cryogenic permeability ratio (default: 1.0e-6).
- `kappa_frac::Real`: Hydrofracture multiplier (default: 1.0e3).
- `gamma_frac::Real`: Hydrofracture power-law exponent (default: 1.0).
- `k_frac_max::Real`: Maximum fractured permeability ceiling [m^2] (default: 1.0e-9).
- `ramp_width::Real`: Overpressure regularisation ramp width [-] (default: 0.0).

# Returns
- Effective face permeability [m^2].
"""
function compute_face_venting_permeability(
    k_v::Real,
    breached::Bool,
    ice_sealing::Bool,
    T_surf::Real,
    peff::Real,
    sigma_t::Real;
    species::Symbol=:H2O,
    t_freeze::Real=273.15,
    dt_seal::Real=10.0,
    k_seal_min_ratio::Real=1.0e-6,
    kappa_frac::Real=1.0e3,
    gamma_frac::Real=1.0,
    k_frac_max::Real=1.0e-9,
    ramp_width::Real=0.0,
)
    if breached
        return compute_hydrofracture_permeability(
            k_v,
            peff,
            sigma_t;
            active=true,
            kappa_frac=kappa_frac,
            gamma=gamma_frac,
            kmax=k_frac_max,
            ramp_width=ramp_width,
        )
    elseif ice_sealing && (species === :H2O || species === :water)
        return compute_ice_sealed_permeability(
            k_v,
            T_surf;
            T_freeze=t_freeze,
            delta_T_seal=dt_seal,
            k_min_ratio=k_seal_min_ratio,
        )
    else
        return Float64(k_v)
    end
end

# Face multiplier `mF` (dimensionless; side 1 to 4: W, E, N, S) of rock cell (i, j) with
# `spherical_flow`, else 1; `flow_metric_face_weights` throws for a non-finite centre.
@inline function _venting_face_weight(on::Bool, i, j, side::Int, coords, xc, yc)
    on || return 1.0
    return flow_metric_face_weights(i, j, coords; xcenter=xc, ycenter=yc)[side]
end

"""
Pore volume that the vents of a cell can take in 1 step, per cell volume.

$(SIGNATURES)

# Arguments
- `PHI`: porosity at the P nodes [-]
- `vent_pores`: liquid pore volume above `phimin` that the rock in the cell holds, per cell
  volume [-], or `nothing`
- `phimin`: smallest porosity [-]
- `i`, `j`: P node

# Returns
- `Float64`: pore volume per cell volume [-], at least 0
"""
@inline function _vent_pore_limit(PHI, vent_pores, phimin::Float64, i::Int, j::Int)::Float64
    open = max(0.0, PHI[i, j] - phimin)
    return vent_pores === nothing ? open : min(open, vent_pores[i, j])
end

"""
    apply_venting_surface_boundary!(
        L, R, tk, coords, rplanet, xcenter, ycenter, P_amb;
        k_vent=1.0e-11, conductance_factor=1.0, mode=:darcy_sink,
        hydrofracture=false,
        ice_sealing=false, t_freeze=273.15, dt_seal=10.0, k_seal_min_ratio=1.0e-6,
        kappa_frac=1.0e3, gamma_frac=1.0, k_frac_max=1.0e-9, ramp_width=0.0,
        pr=nothing, pf=nothing, TEN=nothing, PHI=nothing, phimin=1.0e-4, dt=1.0e10,
        eta_fluid_surf=1.0e-3, L_sub=2.83e6, Kcont=1.0e20, S_vent_out=nothing,
        spherical_flow=false, pf_solved=nothing, vent_pores=nothing, vent_liquid=nothing
    )

Apply permeable venting sink boundary condition at rock-air interface faces (`r = rplanet`).
Computes local venting pressure `P_vent = max(P_amb, P_sat,ice(T_surf))` and assembles Robin
conductance into the fluid continuity row (scaled by `Kcont`).

If `mode === :hydrofracture_gated`, venting requires `pr`, `pf`, and `TEN` to evaluate tensile
failure `Peff <= -sigma_t`. If any pressure array is missing or the lid is unbreached, the face
remains closed (`is_open = false`).
If `ice_sealing === true`, sub-freezing rock faces (`T_surf < t_freeze`) experience exponential
pore ice permeability sealing during unbreached porous flow (`:darcy_sink` mode).
When overpressure breaches the lid (`Peff <= -sigma_t` and `hydrofracture === true` or
`mode === :hydrofracture_gated`), enhanced hydrofracture permeability opens.
Only outward venting is permitted (`pf > P_vent`), and venting is fluid-limited: a cell gives at
most the pore volume above `phimin` in a step, and at most `vent_pores` where it is given, the
part of the cell volume [-] that the pores of its rock hold above `phimin` as liquid water.
Only liquid water flows out: the conductance of each face, also of a breached one, is multiplied
by `vent_liquid`, the melted fraction of the pore water of the cell [-], where it is given.
With `spherical_flow = true` the conductance of each face is multiplied by the face multiplier
`mF` of the rock cell (`flow_metric_face_weights`), as the other faces of its continuity row;
it throws an `ArgumentError` for a non-finite `xcenter` or `ycenter`.

`pf` decides which faces are open and sets their conductance `C`. The rate `S_vent_out` also
takes it, `C (pf - P_vent)`, unless `pf_solved` is given: then `S_vent_out` is
`C (pf_solved - P_vent)`, the sink of a continuity row that was assembled with `pf` and solved
to `pf_solved`. It is negative where `pf_solved` fell below `P_vent`.
"""
function apply_venting_surface_boundary!(
    L,
    R::Union{AbstractVector{Float64},Nothing},
    tk::AbstractMatrix{Float64},
    coords::GridCoordinates,
    rplanet::Real,
    xcenter::Real,
    ycenter::Real,
    P_amb::Real;
    species::Symbol=:H2O,
    k_vent::Real=1.0e-11,
    conductance_factor::Real=1.0,
    mode::Symbol=:darcy_sink,
    hydrofracture::Bool=false,
    ice_sealing::Bool=false,
    t_freeze::Real=273.15,
    dt_seal::Real=10.0,
    k_seal_min_ratio::Real=1.0e-6,
    kappa_frac::Real=1.0e3,
    gamma_frac::Real=1.0,
    k_frac_max::Real=1.0e-9,
    ramp_width::Real=0.0,
    pr::Union{AbstractMatrix{Float64},Nothing}=nothing,
    pf::Union{AbstractMatrix{Float64},Nothing}=nothing,
    TEN::Union{AbstractMatrix{Float64},Nothing}=nothing,
    PHI::Union{AbstractMatrix{Float64},Nothing}=nothing,
    phimin::Real=1.0e-4,
    dt::Real=1.0e10,
    eta_fluid_surf::Real=1.0e-3,
    L_sub::Real=2.83e6,
    Kcont::Real=1.0e20,
    S_vent_out::Union{AbstractMatrix{Float64},Nothing}=nothing,
    dof_stride::Int=6,
    spherical_flow::Bool=false,
    pf_solved::Union{AbstractMatrix{Float64},Nothing}=nothing,
    vent_pores::Union{AbstractMatrix{Float64},Nothing}=nothing,
    vent_liquid::Union{AbstractMatrix{Float64},Nothing}=nothing,
)
    spherical_flow &&
        !(isfinite(xcenter) && isfinite(ycenter)) &&
        throw(ArgumentError("spherical_flow = true needs a finite xcenter and ycenter"))
    Ny1, Nx1 = coords.Ny1, coords.Nx1
    dx = coords.dx
    dy = coords.dy
    if dx <= 0.0 || dy <= 0.0 || !isfinite(dx) || !isfinite(dy)
        throw(DomainError((dx, dy), "Grid spacing must be > 0 and finite"))
    end
    eta_f = Float64(eta_fluid_surf)
    if eta_f <= 0.0 || !isfinite(eta_f)
        throw(DomainError(eta_f, "eta_fluid_surf must be > 0 and finite"))
    end
    rplanet2 = Float64(rplanet)^2
    p_amb_val = Float64(P_amb)
    k_v = Float64(k_vent)
    c_factor = Float64(conductance_factor)
    kcont_val = Float64(Kcont)
    dt_val = max(Float64(dt), 1.0e-12)
    phimin_val = Float64(phimin)

    if S_vent_out !== nothing
        S_vent_out .= 0.0
    end

    S_darcy_tot = zeros(Ny1, Nx1)
    faces = Tuple{Int,Int,Float64,Float64,Float64}[]
    sizehint!(faces, 4 * (Nx1 + Ny1))

    # Horizontal faces between P(i, j) and P(i, j+1)
    @inbounds for j in 1:(Nx1 - 1)
        xj1 = coords.xp[j] - xcenter
        xj2 = coords.xp[j + 1] - xcenter
        for i in 1:Ny1
            yi = coords.yp[i] - ycenter
            r1_sq = xj1^2 + yi^2
            r2_sq = xj2^2 + yi^2
            is_rock1 = r1_sq <= rplanet2
            is_rock2 = r2_sq <= rplanet2
            if is_rock1 != is_rock2
                i_rock = i
                j_rock = is_rock1 ? j : (j + 1)

                # Skip domain boundary ghost and anchor nodes
                if i_rock < 2 || i_rock > Ny1 - 1 || j_rock < 2 || j_rock > Nx1 - 1
                    continue
                end

                breached = false
                peff = 0.0
                sigma_t = 0.0
                if (mode === :hydrofracture_gated || hydrofracture) &&
                    pr !== nothing &&
                    pf !== nothing &&
                    TEN !== nothing
                    peff = pr[i_rock, j_rock] - pf[i_rock, j_rock]
                    sigma_t = TEN[i_rock, j_rock]
                    breached = is_hydrofracture_breached(peff, sigma_t)
                end

                is_open = true
                if mode === :hydrofracture_gated && !breached
                    is_open = false
                end

                T_raw = tk[i_rock, j_rock]
                T_surf = isfinite(T_raw) ? max(T_raw, 1.0e-3) : 1.0e-3
                P_vent = compute_venting_pressure(
                    T_surf, p_amb_val; species=species, L_sub=L_sub
                )

                # One-sided venting condition: pore fluid must exceed venting pressure
                if pf !== nothing
                    pf_cur = pf[i_rock, j_rock]
                    if pf_cur <= P_vent
                        is_open = false
                    end
                end

                # Fluid-availability limit: no venting from dry rock
                phi_avail = 1.0
                if PHI !== nothing
                    phi_avail = _vent_pore_limit(
                        PHI, vent_pores, phimin_val, i_rock, j_rock
                    )
                    if phi_avail <= 0.0
                        is_open = false
                    end
                end

                if is_open
                    k_face = compute_face_venting_permeability(
                        k_v,
                        breached,
                        ice_sealing,
                        T_surf,
                        peff,
                        sigma_t;
                        species=species,
                        t_freeze=t_freeze,
                        dt_seal=dt_seal,
                        k_seal_min_ratio=k_seal_min_ratio,
                        kappa_frac=kappa_frac,
                        gamma_frac=gamma_frac,
                        k_frac_max=k_frac_max,
                        ramp_width=ramp_width,
                    )

                    C_face = (k_face / (eta_f * dx^2)) * c_factor
                    vent_liquid === nothing || (C_face *= vent_liquid[i_rock, j_rock])
                    C_face *= _venting_face_weight(
                        spherical_flow,
                        i_rock,
                        j_rock,
                        is_rock1 ? 2 : 1,
                        coords,
                        xcenter,
                        ycenter,
                    )
                    S_darcy = pf !== nothing ? C_face * (pf[i_rock, j_rock] - P_vent) : 0.0
                    push!(faces, (i_rock, j_rock, C_face, P_vent, S_darcy))
                    if S_darcy > 0.0
                        S_darcy_tot[i_rock, j_rock] += S_darcy
                    end
                end
            end
        end
    end

    # Vertical faces between P(i, j) and P(i+1, j)
    @inbounds for j in 1:Nx1
        xj = coords.xp[j] - xcenter
        for i in 1:(Ny1 - 1)
            yi1 = coords.yp[i] - ycenter
            yi2 = coords.yp[i + 1] - ycenter
            r1_sq = xj^2 + yi1^2
            r2_sq = xj^2 + yi2^2
            is_rock1 = r1_sq <= rplanet2
            is_rock2 = r2_sq <= rplanet2
            if is_rock1 != is_rock2
                i_rock = is_rock1 ? i : (i + 1)
                j_rock = j

                # Skip domain boundary ghost and anchor nodes
                if i_rock < 2 || i_rock > Ny1 - 1 || j_rock < 2 || j_rock > Nx1 - 1
                    continue
                end

                breached = false
                peff = 0.0
                sigma_t = 0.0
                if (mode === :hydrofracture_gated || hydrofracture) &&
                    pr !== nothing &&
                    pf !== nothing &&
                    TEN !== nothing
                    peff = pr[i_rock, j_rock] - pf[i_rock, j_rock]
                    sigma_t = TEN[i_rock, j_rock]
                    breached = is_hydrofracture_breached(peff, sigma_t)
                end

                is_open = true
                if mode === :hydrofracture_gated && !breached
                    is_open = false
                end

                T_raw = tk[i_rock, j_rock]
                T_surf = isfinite(T_raw) ? max(T_raw, 1.0e-3) : 1.0e-3
                P_vent = compute_venting_pressure(
                    T_surf, p_amb_val; species=species, L_sub=L_sub
                )

                # One-sided venting condition: pore fluid must exceed venting pressure
                if pf !== nothing
                    pf_cur = pf[i_rock, j_rock]
                    if pf_cur <= P_vent
                        is_open = false
                    end
                end

                # Fluid-availability limit: no venting from dry rock
                phi_avail = 1.0
                if PHI !== nothing
                    phi_avail = _vent_pore_limit(
                        PHI, vent_pores, phimin_val, i_rock, j_rock
                    )
                    if phi_avail <= 0.0
                        is_open = false
                    end
                end

                if is_open
                    k_face = compute_face_venting_permeability(
                        k_v,
                        breached,
                        ice_sealing,
                        T_surf,
                        peff,
                        sigma_t;
                        species=species,
                        t_freeze=t_freeze,
                        dt_seal=dt_seal,
                        k_seal_min_ratio=k_seal_min_ratio,
                        kappa_frac=kappa_frac,
                        gamma_frac=gamma_frac,
                        k_frac_max=k_frac_max,
                        ramp_width=ramp_width,
                    )

                    C_face = (k_face / (eta_f * dy^2)) * c_factor
                    vent_liquid === nothing || (C_face *= vent_liquid[i_rock, j_rock])
                    C_face *= _venting_face_weight(
                        spherical_flow,
                        i_rock,
                        j_rock,
                        is_rock1 ? 4 : 3,
                        coords,
                        xcenter,
                        ycenter,
                    )
                    S_darcy = pf !== nothing ? C_face * (pf[i_rock, j_rock] - P_vent) : 0.0
                    push!(faces, (i_rock, j_rock, C_face, P_vent, S_darcy))
                    if S_darcy > 0.0
                        S_darcy_tot[i_rock, j_rock] += S_darcy
                    end
                end
            end
        end
    end

    # Apply scaled face fluxes respecting the single cell drain budget
    for (i_rock, j_rock, C_face, P_vent, S_darcy) in faces
        kpf = ((j_rock - 1) * Ny1 + i_rock - 1) * dof_stride + dof_stride
        tot_darcy = S_darcy_tot[i_rock, j_rock]
        theta = 1.0
        if PHI !== nothing
            phi_avail = _vent_pore_limit(PHI, vent_pores, phimin_val, i_rock, j_rock)
            S_max = phi_avail / dt_val
            if tot_darcy > S_max && tot_darcy > 0.0
                theta = S_max / tot_darcy
            end
        end
        C_face_eff = theta * C_face
        S_vent_actual = if pf_solved === nothing
            theta * max(0.0, S_darcy)
        else
            C_face_eff * (pf_solved[i_rock, j_rock] - P_vent)
        end

        if L !== nothing && R !== nothing
            _add_lse!(L, kcont_val * C_face_eff, kpf, kpf)
            R[kpf] += C_face_eff * P_vent
        end

        if S_vent_out !== nothing
            S_vent_out[i_rock, j_rock] += S_vent_actual
        end
    end
    return nothing
end

"""
    compute_mean_surface_temperature(
        tk::AbstractMatrix{<:Real},
        coords::GridCoordinates,
        rplanet::Real,
        xcenter::Real,
        ycenter::Real;
        T_default::Real=300.0,
    )::Float64

Compute average temperature of planetesimal rock nodes at the surface boundary (r ≈ rplanet).
Returns `T_default` if no surface rock nodes are identified.
"""
function compute_mean_surface_temperature(
    tk::AbstractMatrix{<:Real},
    coords::GridCoordinates,
    rplanet::Real,
    xcenter::Real,
    ycenter::Real;
    T_default::Real=300.0,
)::Float64
    Ny1, Nx1 = coords.Ny1, coords.Nx1
    rplanet2 = Float64(rplanet)^2
    t_sum = 0.0
    count = 0
    visited = falses(Ny1, Nx1)
    # Horizontal rock-air interfaces
    @inbounds for j in 1:(Nx1 - 1)
        xj1 = coords.xp[j] - xcenter
        xj2 = coords.xp[j + 1] - xcenter
        for i in 1:Ny1
            yi = coords.yp[i] - ycenter
            is_rock1 = (xj1^2 + yi^2) <= rplanet2
            is_rock2 = (xj2^2 + yi^2) <= rplanet2
            if is_rock1 != is_rock2
                i_rock = i
                j_rock = is_rock1 ? j : (j + 1)
                if 2 <= i_rock <= Ny1 - 1 &&
                    2 <= j_rock <= Nx1 - 1 &&
                    !visited[i_rock, j_rock]
                    t_val = Float64(tk[i_rock, j_rock])
                    if isfinite(t_val) && t_val > 0.0
                        visited[i_rock, j_rock] = true
                        t_sum += t_val
                        count += 1
                    end
                end
            end
        end
    end
    # Vertical rock-air interfaces
    @inbounds for j in 1:Nx1
        xj = coords.xp[j] - xcenter
        for i in 1:(Ny1 - 1)
            yi1 = coords.yp[i] - ycenter
            yi2 = coords.yp[i + 1] - ycenter
            is_rock1 = (xj^2 + yi1^2) <= rplanet2
            is_rock2 = (xj^2 + yi2^2) <= rplanet2
            if is_rock1 != is_rock2
                i_rock = is_rock1 ? i : (i + 1)
                j_rock = j
                if 2 <= i_rock <= Ny1 - 1 &&
                    2 <= j_rock <= Nx1 - 1 &&
                    !visited[i_rock, j_rock]
                    t_val = Float64(tk[i_rock, j_rock])
                    if isfinite(t_val) && t_val > 0.0
                        visited[i_rock, j_rock] = true
                        t_sum += t_val
                        count += 1
                    end
                end
            end
        end
    end
    return count > 0 ? t_sum / count : Float64(T_default)
end

"""
Compute mean outward conductive/radiative heat flux across the planetesimal surface.

$(SIGNATURES)

Identifies all grid cell faces (both horizontal and vertical) that straddle the
planetesimal boundary at radius `rplanet` from `(xcenter, ycenter)` and averages
the outward heat flux `q_out = k_face * (T_in - T_out) / ds` across those faces.

Parameters
----------
tk : AbstractMatrix{<:Real}
    Nodal temperature field on pressure nodes [K] (`Ny1 x Nx1`).
KX : AbstractMatrix{<:Real}
    Horizontal thermal conductivity field [W/(m*K)] (`Ny1 x Nx1`).
KY : AbstractMatrix{<:Real}
    Vertical thermal conductivity field [W/(m*K)] (`Ny1 x Nx1`).
coords : GridCoordinates
    Grid coordinate specification.
rplanet : Real
    Planetesimal radius [m].
xcenter : Real
    Horizontal center coordinate [m].
ycenter : Real
    Vertical center coordinate [m].

Returns
-------
Float64
    Mean outward surface heat flux [W/m^2] (clamped to `>= 0.0`).
"""
function compute_mean_surface_heat_flux(
    tk::AbstractMatrix{<:Real},
    KX::AbstractMatrix{<:Real},
    KY::AbstractMatrix{<:Real},
    coords::GridCoordinates,
    rplanet::Real,
    xcenter::Real,
    ycenter::Real,
)::Float64
    if rplanet <= 0.0
        return 0.0
    end
    Ny1, Nx1 = coords.Ny1, coords.Nx1
    xp, yp = coords.xp, coords.yp
    dx, dy = Float64(coords.dx), Float64(coords.dy)
    r_sq_max = Float64(rplanet)^2

    flux_sum = 0.0
    n_faces = 0

    # Horizontal faces KX[i, j] between P(i, j) and P(i, j + 1)
    @inbounds for j in 1:(Nx1 - 1), i in 2:(Ny1 - 1)
        r_sq_left = (xp[j] - xcenter)^2 + (yp[i] - ycenter)^2
        r_sq_right = (xp[j + 1] - xcenter)^2 + (yp[i] - ycenter)^2
        in_left = r_sq_left <= r_sq_max
        in_right = r_sq_right <= r_sq_max
        if in_left != in_right
            T_in = Float64(in_left ? tk[i, j] : tk[i, j + 1])
            T_out = Float64(in_left ? tk[i, j + 1] : tk[i, j])
            k_face = Float64(KX[i, j])
            if isfinite(T_in) && isfinite(T_out) && isfinite(k_face)
                flux_sum += k_face * (T_in - T_out) / dx
                n_faces += 1
            end
        end
    end

    # Vertical faces KY[i, j] between P(i, j) and P(i + 1, j)
    @inbounds for j in 2:(Nx1 - 1), i in 1:(Ny1 - 1)
        r_sq_top = (xp[j] - xcenter)^2 + (yp[i] - ycenter)^2
        r_sq_bot = (xp[j] - xcenter)^2 + (yp[i + 1] - ycenter)^2
        in_top = r_sq_top <= r_sq_max
        in_bot = r_sq_bot <= r_sq_max
        if in_top != in_bot
            T_in = Float64(in_top ? tk[i, j] : tk[i + 1, j])
            T_out = Float64(in_top ? tk[i + 1, j] : tk[i, j])
            k_face = Float64(KY[i, j])
            if isfinite(T_in) && isfinite(T_out) && isfinite(k_face)
                flux_sum += k_face * (T_in - T_out) / dy
                n_faces += 1
            end
        end
    end

    if n_faces == 0
        return 0.0
    end
    return max(0.0, flux_sum / n_faces)
end

"""
Compute effective internal heat flux temperature `T_int = (F_int / sigma_sb)^(1/4)` at the planetesimal surface.

$(SIGNATURES)

Evaluates the mean outward conductive/radiative surface heat flux `F_int` across
planetesimal boundary faces via `compute_mean_surface_heat_flux` and converts it to
the intrinsic effective temperature `T_int` required by the Guillot (2010) radiative
equilibrium formulation.

Parameters
----------
tk : AbstractMatrix{<:Real}
    Nodal temperature field on pressure nodes [K] (`Ny1 x Nx1`).
KX : AbstractMatrix{<:Real}
    Horizontal thermal conductivity field [W/(m*K)] (`Ny1 x Nx1`).
KY : AbstractMatrix{<:Real}
    Vertical thermal conductivity field [W/(m*K)] (`Ny1 x Nx1`).
coords : GridCoordinates
    Grid coordinate specification.
rplanet : Real
    Planetesimal radius [m].
xcenter : Real
    Horizontal center coordinate [m].
ycenter : Real
    Vertical center coordinate [m].
sigma_sb : Real, optional
    Stefan-Boltzmann constant [W/(m^2*K^4)]. Default is `5.670374419e-8`.

Returns
-------
Float64
    Intrinsic internal temperature `T_int` [K] (non-negative).
"""
function compute_surface_internal_temperature(
    tk::AbstractMatrix{<:Real},
    KX::AbstractMatrix{<:Real},
    KY::AbstractMatrix{<:Real},
    coords::GridCoordinates,
    rplanet::Real,
    xcenter::Real,
    ycenter::Real;
    sigma_sb::Real=5.670374419e-8,
)::Float64
    sig_val = Float64(sigma_sb)
    if sig_val <= 0.0 || !isfinite(sig_val)
        throw(
            DomainError(
                sig_val, "Stefan-Boltzmann constant sigma_sb must be > 0 and finite"
            ),
        )
    end
    F_int = compute_mean_surface_heat_flux(tk, KX, KY, coords, rplanet, xcenter, ycenter)
    return (F_int / sig_val)^0.25
end

"""
Perform thermal iterations to time step thermal field at P nodes.

$(SIGNATURES)

# Details

    - tk0: previous temperature at P nodes 
	- tk1: current temperature at P nodes
	- tk2: next temperature at P nodes 
	- DT: calculated temperature difference at P nodes 
	- DT0: previous calculated temperature difference at P nodes
	- RHOCP: volumetric heat capacity at P nodes  
	- KX: thermal conductivity at Vx nodes
	- KY: thermal conductivity at Vy nodes 
	- HR: radioactive heating at P nodes
	- HA: adiabatic heating at P nodes 
	- HS: shear heating at P nodes
    - DHP: latent heating (HL) at P nodes
    - RT: thermal RHS coefficient vector
    - ST: thermal solution vector
	- dt: computational time step

# Returns

    - nothing
"""
function perform_thermal_iterations!(
    tk0,
    tk1,
    tk2,
    DT,
    DT0,
    RHOCP,
    KX,
    KY,
    HR,
    HA,
    HS,
    DHP,
    RT,
    ST,
    dt;
    coords::GridCoordinates=default_grid_coordinates(),
    Q_metric=nothing,
    Q_lat=nothing,
    DTmax_val::Real=20.0,
)
    # set up thermal iterations
    Ny1, Nx1 = size(tk1)
    tk0 .= tk1
    dtt = dt
    dttsum = 0.0
    titer = 1
    # perform thermal iterations until reaching time limit
    while dttsum < dt
        # fresh LHS coefficient matrix
        LT = assemble_thermal_lse!(
            tk1,
            RHOCP,
            KX,
            KY,
            HR,
            HA,
            HS,
            DHP,
            RT,
            dtt;
            coords=coords,
            Q_metric=Q_metric,
            Q_lat=Q_lat,
        )

        # solve system of equations
        ST .= LT \ RT # implicit: flush!(LT)
        # reshape solution vector to 2D array
        tk2 .= reshape(ST, Ny1, Nx1)
        # compute ΔT
        DT .= tk2 .- tk1
        maxDTcurrent = maximum(abs, DT)
        if maxDTcurrent > DTmax_val
            dtt *= DTmax_val * inv(maxDTcurrent)
        else
            dttsum += dtt
            tk1 .= tk2
            if dttsum >= dt || (dt - dttsum) <= 1e-14 * dt
                break
            end
            dtt = min(dtt, dt - dttsum)
        end
        # increase thermal iteration counter
        titer += 1
    end
    # finalize overall temperature change and advance temperature field
    DT .= tk2 .- tk0
    DT0 .= DT
    return nothing
end # function perform_thermal_iterations!

"""
Decide next-pass thermochemical iteration timestep under a `DTmax` ceiling.

$(SIGNATURES)

# Arguments
- `maxDTcurrent`: Maximum P-node temperature change `|tk2 - tk1|` [K].
- `dt`: Current timestep duration [s].
- `titer`: Current outer thermochemical iteration index (`Int`).
- `DTmax_val`: Maximum allowed P-node temperature change per step [K] (default: `20.0`).

# Keyword Arguments
- `dt_min_val`: Minimum allowed timestep floor [s] (default: `0.0`).
- `dt_prev_cut`: Previous settled timestep that exceeded `DTmax_val` [s] (default: `NaN`).
- `maxDT_prev_cut`: Previous settled `maxDTcurrent` at `dt_prev_cut` [K] (default: `NaN`).

# Returns
- `dt`: Adjusted timestep duration [s].
"""
function finalize_thermochemical_iteration_pass(
    maxDTcurrent,
    dt,
    titer,
    DTmax_val::Real=20.0;
    dt_min_val::Real=0.0,
    dt_prev_cut::Real=NaN,
    maxDT_prev_cut::Real=NaN,
)
    if maxDTcurrent > DTmax_val
        dt_prop = dt * (DTmax_val * inv(maxDTcurrent))
        dt_cand =
            if isfinite(dt_prev_cut) &&
                isfinite(maxDT_prev_cut) &&
                0.5 * dt_prev_cut < dt < dt_prev_cut &&
                DTmax_val < maxDTcurrent < min(maxDT_prev_cut, 1.25 * DTmax_val)
                slope = (maxDT_prev_cut - maxDTcurrent) * inv(dt_prev_cut - dt)
                dt_sec = dt - (maxDTcurrent - 0.999 * DTmax_val) * inv(slope)
                min(dt_prop, max(0.1 * dt, dt_sec))
            else
                dt_prop
            end
        dt = max(Float64(dt_min_val), Float64(dt_cand))
        @info "titer $titer: reducing dt due to maxDT: dt=$dt s"
    end
    return dt
end # function finalize_thermochemical_iteration_pass

"""
Assess convergence of an outer thermochemical iteration pass across pressure and temperature.

$(SIGNATURES)

# Arguments
- `DMP`: Mass-transfer rate array at P nodes [1/s].
- `pf`: Current-iterate fluid pressure array at P nodes [Pa].
- `pf0`: Previous-iterate fluid pressure array at P nodes [Pa].
- `titer`: Current outer thermochemical iteration index (`Int`).

# Keyword Arguments
- `pferrmax`: Fluid pressure fixed-point residual tolerance [Pa] (default: `1.0e5`).
- `maxDTcurrent`: Optional maximum P-node temperature increment `|tk2 - tk1|` [K], or `nothing`.
- `DTmax`: Optional maximum allowed temperature increment per step [K], or `nothing`.
- `tkerr`: Maximum P-node temperature change between consecutive iterates [K] (default: `0.0`).
- `tkerrmax`: Temperature fixed-point residual tolerance [K] (default: `1.0e-3`).
- `thermal_nonlinear_active`: Whether pore-ice fusion or nonlinear reaction enthalpy is active (`Bool`).
- `pferr`: Optional precomputed fluid pressure residual `max |pf - pf0|` [Pa], or `nothing`.

# Returns
- `converged`: `true` if pressure, temperature, iteration-floor, and `DTmax` criteria hold.
"""
function compute_thermochemical_iteration_outcome(
    DMP,
    pf,
    pf0,
    titer;
    pferrmax=1.0e5,
    maxDTcurrent::Union{Nothing,Real}=nothing,
    DTmax::Union{Nothing,Real}=nothing,
    tkerr::Real=0.0,
    tkerrmax::Real=1.0e-3,
    thermal_nonlinear_active::Bool=false,
    pferr::Union{Nothing,Real}=nothing,
)
    pferrcur = if pferr === nothing
        acc = 0.0
        @inbounds for k in eachindex(pf, pf0)
            acc = max(acc, abs(pf[k] - pf0[k]))
        end
        acc
    else
        Float64(pferr)
    end
    DMPmax = maximum(abs, DMP)
    dt_ok = (maxDTcurrent === nothing || DTmax === nothing) ? true : (maxDTcurrent <= DTmax)
    rxn_iter_ok = (titer > 2 || DMPmax <= 0.0)
    tk_ok = !(DMPmax > 0.0 || thermal_nonlinear_active) || (titer >= 2 && tkerr < tkerrmax)
    @info "end thermochemical iter $titer" pferrcur DMPmax tkerr
    return pferrcur < pferrmax && rxn_iter_ok && tk_ok && dt_ok
end # function compute_thermochemical_iteration_outcome
