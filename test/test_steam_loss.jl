using Erebus
using SparseArrays
using Test

"""
Measure the two continuity rows at an interior node of a sealed cell.

# Arguments
- `dof`: Number of unknowns per node, 4 or 6.
- `phi`, `eta`, `dt`: Porosity, shear viscosity [Pa s] and step duration [s].
- `old`: Initial pore pressure relative to the constant total pressure [Pa].
- `rock`, `water`: Liquid reaction rates per unit volume [1/s].
- `options`: Additional assembly arguments, including the steam loss rate [1/s].

# Returns
- Matrix, right-hand side and indices of the rock and water equations.

# Throws
- Propagates errors from the assembly for invalid loss rates or grid sizes.
"""
function sealed_cell_rows(dof, phi, eta, dt; old=0.0, rock=0.0, water=0.0, options...)
    coords = GridCoordinates(9, 8)
    dims = (coords.Ny1, coords.Nx1)
    z = zeros(dims)
    viscosity = fill(eta, dims)
    shear = fill(1.0e10, dims)
    drag = fill(1.0e50, dims)
    rhs = zeros(dof * prod(dims))
    assemble! = if dof == 4
        Erebus.assemble_hydromechanical_4var_lse!
    else
        Erebus.assemble_hydromechanical_lse!
    end
    matrix = assemble!(
        viscosity,
        viscosity,
        shear,
        shear,
        z,
        z,
        z,
        z,
        z,
        z,
        drag,
        drag,
        viscosity / phi,
        fill(phi / 1.0e10, dims),
        fill(phi, dims),
        z,
        z,
        z,
        fill(old, dims),
        fill(rock, dims),
        dt,
        rhs;
        coords=coords,
        DQPF=fill(water, dims),
        betasolid=2.5e-11,
        betafluid=4.0e-10,
        options...,
    )
    pf = dof * LinearIndices(dims)[4, 5]
    return (; matrix=sparse(matrix), rhs, pr=pf - dof + 3, pf)
end

@testset "Steam loss at constant total pressure" begin
    steps = 4000
    dt = 25_000 * 31_557_600.0 / steps
    for dof in (4, 6), phi in (0.2, 0.5575), eta in (1.0e19, 1.0e21)
        args = (dof, phi, eta, dt)
        history = sealed_cell_rows(args...; old=1.0)
        pr, pf = history.pr, history.pf
        loss = 0.1 * phi
        rate = loss / (steps * dt)
        steam = zeros(9, 10)
        steam[4, 5] = rate
        for coupled in (false, true), reaction in (false, true)
            rock = reaction ? 0.07 * rate : 0.0
            water = reaction ? 0.11 * rate : 0.0
            liquid = (; rock, water, fluid_overpressure_coupling=coupled)
            control = sealed_cell_rows(args...; liquid...)
            cell = sealed_cell_rows(args...; liquid..., steam_loss=steam)
            expected = copy(control.rhs)
            expected[pr] -= rate
            @test isapprox(cell.rhs, expected; atol=1.0e-14 * rate, rtol=0.0)
            @test isapprox(cell.matrix, control.matrix; atol=0.0, rtol=0.0)

            # Pressure increments use 1.74 MPa as the origin. A unit increment in
            # the old pressure gives the two history coefficients.
            a = cell.matrix[pr, pf] / Erebus.Kcont
            h = cell.matrix[pf, pf] / Erebus.Kcont
            pressure = strain = 0.0
            for _ in 1:steps
                next = (history.rhs[pf] * pressure + cell.rhs[pf]) / h
                strain += dt * (cell.rhs[pr] + history.rhs[pr] * pressure - a * next)
                pressure = next
            end

            # Sum the geometric series for pressure. The sum of both rows
            # cancels compaction and leaves the elastic storage of pore water.
            storage = phi * (4.0e-10 - 2.5e-11)
            capacity = (phi / 1.0e10 + 2.5e-11) / (1 - phi) - 2.5e-11 + storage
            creep = phi / (eta * (1 - phi))
            source = coupled ? water : 0.0
            target = -source / creep * expm1(-steps * log1p(creep * dt / capacity))
            volume = (rock + source) * steps * dt - loss - storage * target
            @test isapprox(pressure, target; atol=0.01 * 1.74e6, rtol=0.0)
            @test isapprox(strain, volume; atol=1.0e-8 * loss, rtol=0.0)
        end
    end
end

@testset "Steam loss rate and grid size" begin
    for dof in (4, 6)
        args = (dof, 0.2, 1.0e21, 1.0e8)
        control = sealed_cell_rows(args...)
        zero_rate = sealed_cell_rows(args...; steam_loss=zeros(9, 10))
        @test isequal(zero_rate.rhs, control.rhs)
        @test_throws DimensionMismatch sealed_cell_rows(args...; steam_loss=zeros(10, 9))
        inactive = zeros(9, 10)
        inactive[2, 5] = 1.0e-15
        @test_throws ArgumentError sealed_cell_rows(args...; steam_loss=inactive)
        inactive[2, 5] = 0.0
        inactive[4, 5] = 1.0e-15
        @test_throws ArgumentError sealed_cell_rows(
            args...; steam_loss=inactive, dry_nodes=fill(true, 9, 10)
        )
        @test_throws DimensionMismatch sealed_cell_rows(
            args...; steam_loss=inactive, dry_nodes=fill(false, 10, 9)
        )
        for bad in (-1.0e-15, NaN, Inf, 1.0e-8)
            inactive[4, 5] = bad
            @test_throws DomainError sealed_cell_rows(args...; steam_loss=inactive)
        end
    end
end

@testset "A trial steam source requires a fresh pressure solution" begin
    for condensed in (false, true)
        mktempdir() do dir
            cfg = override_config(
                default_config(),
                Dict{String,Any}(
                    "grid.Nx" => 9,
                    "grid.Ny" => 9,
                    "solver.darcy_elimination" => condensed,
                    "solver.stokes_skip_active" => true,
                    "solver.randomize_composition" => false,
                    "reaction.active" => false,
                    "venting.active" => false,
                    "output.output_dir" => dir,
                ),
            )
            state, coords, ws, io, _ = init_simulation(cfg; output_path=dir)
            io !== nothing && close(io)
            Erebus.interpolate_markers_to_grid!(
                state,
                coords,
                cfg;
                p2m_workspace=ws.p2m,
                thread_buffers=ws.thread_buffers,
                interp_arrays=ws.interp_arrays,
                rock_sums=ws.rock_sums,
                rock_p_raw=ws.rock_p_raw,
                rock_halo_p=ws.rock_halo_p,
            )
            state.timestep = 2
            args = (state, coords, cfg, ws)
            hm = ws.hydromech
            bs, bf = cfg.poroelasticity.betasolid, cfg.poroelasticity.betafluid
            solve = (; titer=1, iplast=1, cur_betasolid=bs, cur_betafluid=bf)
            Erebus.assemble_and_solve_hydromechanical!(args...; solve...)
            control = copy(ws.R)
            unforced = copy(ws.S)
            Erebus._snapshot_stokes_skip_reference!(ws.stokes_skip, state)
            state.timestep = 3
            snap = snapshot_step_state(state, coords, ws)
            reuse = (; dt_rx=state.dt, step_did_skip=true)
            @test Erebus._can_skip_stokes_darcy(args...)
            @test last(Erebus._prepare_outer_thermomechanical_pass!(args..., 2; reuse...))

            rate = 1.0e-5 / state.dt
            hm.steam_loss = zeros(size(state.grids.DMP))
            hm.steam_loss[4, 5] = rate
            @test !Erebus._can_skip_stokes_darcy(args...)
            @test !last(Erebus._prepare_outer_thermomechanical_pass!(args..., 2; reuse...))
            row = (4 * coords.Ny1 + 3) * hm.dof_per_node + 3
            control[row] -= rate
            Erebus.assemble_and_solve_hydromechanical!(args...; solve...)
            @test isapprox(ws.R, control; atol=1.0e-12 * rate, rtol=0.0)
            # The full solve can also change the total pressure. The change in
            # divergence plus the pressure terms must recover the imposed loss.
            delta = ws.S - unforced
            residual = hm.L.cscmatrix * delta
            @test isapprox(residual[row], -rate; rtol=1.0e-8)
            @test isapprox(residual[row + hm.dof_per_node - 3], 0.0; atol=1.0e-8 * rate)
            Erebus._assemble_hm_for_hf_newton!(args..., bs, bf, nothing)
            @test isapprox(ws.R, control; atol=1.0e-12 * rate, rtol=0.0)
            @test all(iszero, state.grids.DMP)
            @test all(iszero, state.grids.DQPF)

            state.dt /= 2
            Erebus._resolve_shrunk_dt_hydromechanical!(args...; solve...)
            @test isapprox(ws.R[row], -rate; rtol=1.0e-10)
            @test isapprox(hm.steam_loss[4, 5], rate; rtol=1.0e-14)
            restore_step_state!(state, Ref(coords), ws, snap)
            @test isnothing(hm.steam_loss)
            @test !Erebus._can_skip_stokes_darcy(args...)
            state.dt = reuse.dt_rx / 2
            hm.steam_loss = zeros(size(state.grids.DMP))
            hm.steam_loss[4, 5] = 2 * rate
            Erebus.assemble_and_solve_hydromechanical!(args...; solve...)
            fresh = ws.R[row]
            Erebus._assemble_hm_for_hf_newton!(args..., bs, bf, nothing)
            @test isapprox(ws.R[row], fresh; atol=1.0e-12 * rate, rtol=0.0)
            Erebus._record_stokes_skip_step_end!(
                args...; step_did_skip=false, had_pl_or_fr=false, th_nonlinear=false
            )
            state.timestep += 1
            @test isnothing(hm.steam_loss)
            @test !ws.stokes_skip.has_ref
            @test !Erebus._can_skip_stokes_darcy(args...)

            Erebus.assemble_and_solve_hydromechanical!(args...; solve...)
            @test isapprox(ws.R[row] - fresh, 2 * rate; rtol=1.0e-10)
            Erebus._snapshot_stokes_skip_reference!(ws.stokes_skip, state)
            state.timestep += 1
            hm.steam_loss = zeros(size(state.grids.DMP))
            hm.steam_loss[4, 5] = rate
            @test !Erebus._solved_vent_rate_holds(state, cfg, hm)
            flow = Erebus.solve_stokes_darcy!(
                args...; titer=1, dt_step_initial=state.dt, skip_lse_solve=true
            )
            @test !flow.did_skip_lse
            @test !ws.stokes_skip.has_ref

            larger = Erebus.compute_telescoped_coordinates(coords)
            reset_workspaces_for_grid!(ws, larger, cfg, length(state.markers))
            @test isnothing(ws.hydromech.steam_loss)
            @test ws.hydromech.Ny1 == larger.Ny1
            Erebus._finalize_simulation_loop!(ws, nothing)
        end
    end
end
