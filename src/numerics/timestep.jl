"""
Evaluate face-masked peak solid and pore-fluid velocities inside vs outside `rock_halo_p`.

$(SIGNATURES)

# Arguments
- `vx`, `vy`: Solid velocities at staggered Vx and Vy faces [m/s].
- `vxf`, `vyf`: Fluid velocities at staggered Vx and Vy faces [m/s].
- `rock_halo_p`: `Ny1 x Nx1` P-node rock-halo mask.

# Returns
- `(; maxvx_r, maxvx_a, maxvy_r, maxvy_a, maxvxf_r, maxvxf_a, maxvyf_r, maxvyf_a)`
"""
function _halo_split_velocity_maxima(vx, vy, vxf, vyf, rock_halo_p::AbstractMatrix{Bool})
    Ny1, Nx1 = size(rock_halo_p)
    Nx = Nx1 - 1
    Ny = Ny1 - 1
    maxvx_r = 0.0
    maxvx_a = 0.0
    maxvxf_r = 0.0
    maxvxf_a = 0.0
    @inbounds for j in 1:Nx, i in 1:Ny1
        in_h = rock_halo_p[i, j] || rock_halo_p[i, j + 1]
        avx = abs(vx[i, j])
        avxf = abs(vxf[i, j])
        if in_h
            avx > maxvx_r && (maxvx_r = avx)
            avxf > maxvxf_r && (maxvxf_r = avxf)
        else
            avx > maxvx_a && (maxvx_a = avx)
            avxf > maxvxf_a && (maxvxf_a = avxf)
        end
    end
    maxvy_r = 0.0
    maxvy_a = 0.0
    maxvyf_r = 0.0
    maxvyf_a = 0.0
    @inbounds for j in 1:Nx1, i in 1:Ny
        in_h = rock_halo_p[i, j] || rock_halo_p[i + 1, j]
        avy = abs(vy[i, j])
        avyf = abs(vyf[i, j])
        if in_h
            avy > maxvy_r && (maxvy_r = avy)
            avyf > maxvyf_r && (maxvyf_r = avyf)
        else
            avy > maxvy_a && (maxvy_a = avy)
            avyf > maxvyf_a && (maxvyf_a = avyf)
        end
    end
    return (; maxvx_r, maxvx_a, maxvy_r, maxvy_a, maxvxf_r, maxvxf_a, maxvyf_r, maxvyf_a)
end

"""
Apply rock-halo and sticky-air velocity CFL bounds to `dt` using face-split maxima `vm`.

$(SIGNATURES)

# Arguments
- `dt`: Candidate timestep [s].
- `vm`: NamedTuple of rock-halo and sticky-air velocity maxima [m/s].
- `dx_val`, `dy_val`: Grid cell widths in x and y [m].
- `dxymax_val`: Maximum solid displacement per step inside `rock_halo_p` [grid units].
- `dxymax_fluid_val`: Maximum pore-fluid displacement per step inside `rock_halo_p` [grid units].
- `dxymax_air_val`: Maximum solid displacement per step in pure sticky air [grid units].

# Returns
- `Float64`: Velocity-limited timestep [s].
"""
function _limit_halo_displacement_dt(
    dt, vm, dx_val, dy_val, dxymax_val, dxymax_fluid_val, dxymax_air_val
)
    air_f_cap = max(Float64(dxymax_fluid_val), Float64(dxymax_air_val))
    @info "dt before velocity limitations = $dt s"
    dt = ifelse(
        dt * vm.maxvx_r > dxymax_val * dx_val, dxymax_val * dx_val * inv(vm.maxvx_r), dt
    )
    dt = ifelse(
        dt * vm.maxvx_a > dxymax_air_val * dx_val,
        dxymax_air_val * dx_val * inv(vm.maxvx_a),
        dt,
    )
    @info "dt after vx limitation = $dt s"
    dt = ifelse(
        dt * vm.maxvy_r > dxymax_val * dy_val, dxymax_val * dy_val * inv(vm.maxvy_r), dt
    )
    dt = ifelse(
        dt * vm.maxvy_a > dxymax_air_val * dy_val,
        dxymax_air_val * dy_val * inv(vm.maxvy_a),
        dt,
    )
    @info "dt after vy limitation = $dt s"
    dt = ifelse(
        dt * vm.maxvxf_r > dxymax_fluid_val * dx_val,
        dxymax_fluid_val * dx_val * inv(vm.maxvxf_r),
        dt,
    )
    dt = ifelse(
        dt * vm.maxvxf_a > air_f_cap * dx_val, air_f_cap * dx_val * inv(vm.maxvxf_a), dt
    )
    @info "dt after vxf limitation = $dt s"
    dt = ifelse(
        dt * vm.maxvyf_r > dxymax_fluid_val * dy_val,
        dxymax_fluid_val * dy_val * inv(vm.maxvyf_r),
        dt,
    )
    dt = ifelse(
        dt * vm.maxvyf_a > air_f_cap * dy_val, air_f_cap * dy_val * inv(vm.maxvyf_a), dt
    )
    @info "dt after vyf limitation = $dt s"
    return dt
end

"""
Compute velocity-/displacement-limited time step.

$(SIGNATURES)

# Details

    - vx: solid vx velocity at Vx nodes
    - vy: solid vy velocity at Vy nodes
    - vxf: fluid vx velocity at Vx nodes
    - vyf: fluid vy velocity at Vy nodes
    - dt: current time step
    - aphimax: maximum observed porosity coefficient
    - dxymax_val: largest solid displacement per step on rock-halo faces, in grid units
    - dxymax_fluid_val: largest pore fluid displacement per step on rock-halo faces, in grid units
    - dxymax_air_val: largest displacement per step on pure sticky-air faces outside `rock_halo_p`
    - rock_halo_p: optional `Ny1 x Nx1` boolean mask of 1-cell-dilated rock P-nodes
   
# Returns

    - dt: displacement time step
"""
function compute_displacement_timestep(
    vx,
    vy,
    vxf,
    vyf,
    dt,
    aphimax;
    coords::GridCoordinates=default_grid_coordinates(),
    dx_val=coords.dx,
    dy_val=coords.dy,
    dxymax_val::Real=0.05,
    dxymax_fluid_val::Real=0.15,
    dphimax_val::Real=0.1,
    dxymax_air_val::Real=dxymax_val,
    rock_halo_p::Union{Nothing,AbstractMatrix{Bool}}=nothing,
)
    use_halo =
        rock_halo_p !== nothing &&
        size(rock_halo_p) == size(vx) &&
        Float64(dxymax_air_val) > Float64(dxymax_val) &&
        any(rock_halo_p)
    if !use_halo
        maxvx = maximum(abs, vx)
        maxvy = maximum(abs, vy)
        maxvxf = maximum(abs, vxf)
        maxvyf = maximum(abs, vyf)
        @info "dt before velocity limitations = $dt s"
        dt = ifelse(dt * maxvx > dxymax_val * dx_val, dxymax_val * dx_val * inv(maxvx), dt)
        @info "dt after vx limitation = $dt s"
        dt = ifelse(dt * maxvy > dxymax_val * dy_val, dxymax_val * dy_val * inv(maxvy), dt)
        @info "dt after vy limitation = $dt s"
        dt = ifelse(
            dt * maxvxf > dxymax_fluid_val * dx_val,
            dxymax_fluid_val * dx_val * inv(maxvxf),
            dt,
        )
        @info "dt after vxf limitation = $dt s"
        dt = ifelse(
            dt * maxvyf > dxymax_fluid_val * dy_val,
            dxymax_fluid_val * dy_val * inv(maxvyf),
            dt,
        )
        @info "dt after vyf limitation = $dt s"
    else
        vm = _halo_split_velocity_maxima(vx, vy, vxf, vyf, rock_halo_p)
        dt = _limit_halo_displacement_dt(
            dt, vm, dx_val, dy_val, dxymax_val, dxymax_fluid_val, dxymax_air_val
        )
    end
    dt = ifelse(dt * aphimax > dphimax_val, dphimax_val * inv(aphimax), dt)
    @info "dt after aphimax limitation = $dt s"
    return dt
end # function compute_displacement_timestep

"""
    compute_adaptive_timestep(
        vx, vy, vxf, vyf, dt, aphimax;
        coords::GridCoordinates=default_grid_coordinates(),
        dx_val=coords.dx,
        dy_val=coords.dy,
        dxymax_val::Real=0.05,
        dxymax_fluid_val::Real=0.15,
        dphimax_val::Real=0.1,
        fluid_heat_rate::Real=0.0,
        maxDTcurrent=0.0,
        DTmax_val::Real=20.0,
        dt_longest_val::Real=1.0e11,
        dt_min=1.0,
        dxymax_air_val::Real=dxymax_val,
        rock_halo_p=nothing,
    )

Compute multi-criterion adaptive timestep constrained by velocity CFL, porosity compaction,
thermal variation, and stability bounds. A positive `fluid_heat_rate` [1/s] limits the step
to its inverse (see `fluid_advection_inflow_rate`).
"""
function compute_adaptive_timestep(
    vx,
    vy,
    vxf,
    vyf,
    dt,
    aphimax;
    coords::GridCoordinates=default_grid_coordinates(),
    dx_val=coords.dx,
    dy_val=coords.dy,
    dxymax_val::Real=0.05,
    dxymax_fluid_val::Real=0.15,
    dphimax_val::Real=0.1,
    dt_ref=nothing,
    maxDTcurrent=0.0,
    DTmax_val::Real=20.0,
    dt_longest_val::Real=1.0e11,
    dt_min=1.0,
    max_v_seg::Real=0.0,
    max_subcycles::Integer=2000,
    cfl_settling::Real=0.5,
    DQPF::Union{AbstractMatrix{<:Real},Nothing}=nothing,
    cfl_reaction::Real=0.5,
    dphi_reaction_max::Real=0.01,
    fluid_heat_rate::Real=0.0,
    dxymax_air_val::Real=dxymax_val,
    rock_halo_p::Union{Nothing,AbstractMatrix{Bool}}=nothing,
)
    dt_cand = compute_displacement_timestep(
        vx,
        vy,
        vxf,
        vyf,
        dt,
        aphimax;
        coords=coords,
        dx_val=dx_val,
        dy_val=dy_val,
        dxymax_val=dxymax_val,
        dxymax_fluid_val=dxymax_fluid_val,
        dphimax_val=dphimax_val,
        dxymax_air_val=dxymax_air_val,
        rock_halo_p=rock_halo_p,
    )
    ref_dt = dt_ref === nothing ? dt : dt_ref
    if maxDTcurrent > DTmax_val && maxDTcurrent > 0.0
        dt_cand = min(dt_cand, ref_dt * (DTmax_val * inv(maxDTcurrent)))
    end
    if max_v_seg > 0.0
        min_dx = min(dx_val, dy_val)
        dt_cfl_seg = cfl_settling * min_dx / max_v_seg
        dt_seg_bound = max_subcycles * dt_cfl_seg
        dt_cand = min(dt_cand, dt_seg_bound)
    end
    if DQPF !== nothing
        max_dqpf = maximum(abs, DQPF)
        if max_dqpf > 0.0
            dt_rxn = Float64(cfl_reaction) * Float64(dphi_reaction_max) / max_dqpf
            dt_cand = min(dt_cand, dt_rxn)
        end
    end
    if fluid_heat_rate > 0.0
        dt_cand = min(dt_cand, inv(Float64(fluid_heat_rate)))
    end
    dt_cand = clamp(dt_cand, dt_min, dt_longest_val)
    return dt_cand
end
