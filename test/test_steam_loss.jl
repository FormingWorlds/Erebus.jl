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

            # A unit increment in the old pore pressure gives both history coefficients.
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
            @test isapprox(pressure, target; atol=1.0e-6, rtol=1.0e-11)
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
        trial = zeros(9, 10)
        for node in ((1, 5), (2, 5), (8, 5), (9, 5), (4, 1), (4, 2), (4, 9), (4, 10))
            trial[node...] = 1.0e-15
            @test_throws ArgumentError sealed_cell_rows(args...; steam_loss=trial)
            trial[node...] = 0.0
        end
        trial[3, 3] = trial[7, 8] = 1.0e-15
        corners = sealed_cell_rows(args...; steam_loss=trial)
        expected = zeros(length(control.rhs))
        for (i, j) in ((3, 3), (7, 8))
            expected[dof * (LinearIndices(trial)[i, j] - 1) + 3] = -1.0e-15
        end
        @test isapprox(corners.rhs - control.rhs, expected; rtol=1.0e-14)
        fill!(trial, 0.0)
        trial[4, 5] = 1.0e-15
        @test_throws ArgumentError sealed_cell_rows(
            args...; steam_loss=trial, dry_nodes=fill(true, 9, 10)
        )
        @test_throws DimensionMismatch sealed_cell_rows(
            args...; steam_loss=trial, dry_nodes=fill(false, 10, 9)
        )
        dry = fill(false, 9, 10)
        dry[4, 6] = true
        wet = sealed_cell_rows(args...; steam_loss=trial, dry_nodes=dry)
        @test isapprox(wet.rhs[wet.pr], -1.0e-15; rtol=1.0e-14)
        dry[4, 5] = true
        @test_throws ArgumentError sealed_cell_rows(
            args...; steam_loss=trial, dry_nodes=dry
        )
        for dt in (0.0, -1.0, NaN, Inf)
            @test_throws DomainError sealed_cell_rows(
                dof, 0.2, 1.0e21, dt; steam_loss=zeros(9, 10)
            )
        end
        # Test the assembly limit in isolation from the available water stock.
        trial[4, 5] = prevfloat(1.0e-8)
        limit = sealed_cell_rows(args...; steam_loss=trial)
        @test isapprox(limit.rhs[limit.pr], -trial[4, 5]; rtol=1.0e-14)
        for bad in (-1.0e-15, -Inf, NaN, Inf, 1.0e-8, 2.0e-8)
            trial[4, 5] = bad
            @test_throws DomainError sealed_cell_rows(args...; steam_loss=trial)
        end
    end
end

@testset "A trial steam source requires a fresh pressure solution" begin
    contractions = Float64[]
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
            @test !Erebus._can_skip_stokes_darcy(args...)
            @test !last(Erebus._prepare_outer_thermomechanical_pass!(args..., 2; reuse...))
            @test !Erebus._solved_vent_rate_holds(state, coords, cfg, hm)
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
            dof = hm.dof_per_node
            vx, vy = row - 2, row - 1
            @test cfg.geometry.spherical_flow
            acc = state.accumulators
            west, east, north, south, _ = Erebus.flow_metric_face_weights(
                4, 5, coords; xcenter=acc.xcenter, ycenter=acc.ycenter
            )
            div =
                (east * delta[vx] - west * delta[vx - dof * coords.Ny1]) / coords.dx +
                (south * delta[vy] - north * delta[vy - dof]) / coords.dy
            push!(contractions, -div / rate)
            dp = delta[row] * Erebus.Kcont
            df = delta[row + dof - 3] * Erebus.Kcont
            g = state.grids
            phi = g.PHI[4, 5]
            elastic = (g.BETAPHI[4, 5] + bs) / (1 - phi) - bs
            creep = 1 / (g.ETAPHI[4, 5] * (1 - phi))
            storage = bs * dp / state.dt + (elastic / state.dt + creep) * (dp - df)
            @test -rate < div < 0.0
            @test isapprox(div + storage, -rate; rtol=1.0e-8)
            cartesian =
                (delta[vx] - delta[vx - dof * coords.Ny1]) / coords.dx +
                (delta[vy] - delta[vy - dof]) / coords.dy
            @test abs(cartesian + storage + rate) > 0.05 * rate
            @test isapprox((hm.L.cscmatrix * delta)[row + dof - 3], 0.0; atol=1.0e-8 * rate)
            Erebus._assemble_hm_for_hf_newton!(args..., bs, bf, nothing)
            @test isapprox(ws.R, control; atol=1.0e-12 * rate, rtol=0.0)
            @test all(iszero, state.grids.DMP)
            @test all(iszero, state.grids.DQPF)

            state.dt /= 2
            # The rock row already contains the expected rate before the repeat pass.
            ws.R[row] = NaN
            Erebus._solve_pass_again!(args...; solve...)
            @test isapprox(ws.R[row], -rate; rtol=1.0e-10)
            @test isapprox(hm.steam_loss[4, 5], rate; rtol=1.0e-14)
            restore_step_state!(state, Ref(coords), ws, snap)
            @test isnothing(hm.steam_loss)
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

            Erebus.assemble_and_solve_hydromechanical!(args...; solve...)
            @test isapprox(ws.R[row] - fresh, 2 * rate; rtol=1.0e-10)
            Erebus._snapshot_stokes_skip_reference!(ws.stokes_skip, state)
            state.timestep += 1
            hm.steam_loss = zeros(size(state.grids.DMP))
            @test !Erebus._solved_vent_rate_holds(state, coords, cfg, hm)
            flow = Erebus.solve_stokes_darcy!(
                args...; titer=1, dt_step_initial=state.dt, skip_lse_solve=true
            )
            @test !flow.did_skip_lse
            @test !ws.stokes_skip.has_ref

            ws.stokes_skip.consecutive_skips = 2
            ws.stokes_skip.cum_disp_cells = 0.1
            Erebus._record_stokes_skip_step_end!(
                args...; step_did_skip=false, had_pl_or_fr=false, th_nonlinear=false
            )
            @test isnothing(hm.steam_loss)
            @test !ws.stokes_skip.has_ref
            @test iszero(ws.stokes_skip.consecutive_skips)
            @test iszero(ws.stokes_skip.cum_disp_cells)

            for (plastic, thermal) in ((false, true), (true, false))
                hm.steam_loss = zeros(size(state.grids.DMP))
                hm.steam_loss[4, 5] = rate
                ws.stokes_skip.has_ref = true
                Erebus._finalize_thermomechanical_step!(
                    args...;
                    plastic_converged=plastic,
                    thermochemical_converged=thermal,
                    step_did_skip=false,
                    max_plastic_passes=1,
                    n_flips_step_total=0,
                    dt_reduced_by_maxDT=false,
                )
                @test isnothing(hm.steam_loss)
                @test !ws.stokes_skip.has_ref
            end
            hm.steam_loss = zeros(size(state.grids.DMP))
            hm.steam_loss[4, 5] = rate
            larger = Erebus.compute_telescoped_coordinates(coords)
            reset_workspaces_for_grid!(ws, larger, cfg, length(state.markers))
            @test isnothing(ws.hydromech.steam_loss)
            @test ws.hydromech.Ny1 == larger.Ny1
            Erebus._finalize_simulation_loop!(ws, nothing)
        end
    end
    @test length(contractions) == 2
    @test isapprox(contractions[1], contractions[2]; rtol=1.0e-7)
end

@testset "Rock without pore water cannot supply steam" begin
    for condensed in (false, true)
        mktempdir() do dir
            cfg = override_config(
                default_config(),
                Dict{String,Any}(
                    "grid.Nx" => 9,
                    "grid.Ny" => 9,
                    "porosity.model" => "henke2012",
                    "materials.XWsolidm_init" => [0.0, 0.0, NaN],
                    "reaction.active" => false,
                    "solver.darcy_elimination" => condensed,
                    "solver.randomize_composition" => false,
                    "thermodynamics.surface_temperature" => "insulated",
                ),
            )
            state, coords, ws, io, _ = init_simulation(cfg; output_path=dir)
            try
                Erebus.interpolate_markers_to_grid!(
                    state, coords, cfg; rock_p_raw=ws.rock_p_raw, rock_halo_p=ws.rock_halo_p
                )
                state.timestep = 2
                @test !Erebus.has_pore_water(state.markers)
                @test ws.rock_p_raw[4, 5]
                ws.hydromech.steam_loss = zeros(size(state.grids.DMP))
                ws.hydromech.steam_loss[4, 5] = 1.0e-5 / state.dt
                @test_throws ArgumentError Erebus.solve_thermomechanical_iterations!(
                    state, coords, cfg, ws; dt_step_initial=state.dt
                )
                @test all(ws.hydromech.dry_nodes)
            finally
                Erebus._finalize_simulation_loop!(ws, io)
            end
        end
    end
end

@testset "Steam loss requires rock at the pressure node" begin
    for condensed in (false, true)
        mktempdir() do dir
            cfg = override_config(
                default_config(),
                Dict{String,Any}(
                    "grid.Nx" => 21,
                    "grid.Ny" => 21,
                    "solver.darcy_elimination" => condensed,
                    "solver.randomize_composition" => false,
                ),
            )
            state, coords, ws, io, _ = init_simulation(cfg; output_path=dir)
            io !== nothing && close(io)
            Erebus.interpolate_markers_to_grid!(
                state, coords, cfg; rock_p_raw=ws.rock_p_raw, rock_halo_p=ws.rock_halo_p
            )
            args = (state, coords, cfg, ws)
            bs, bf = cfg.poroelasticity.betasolid, cfg.poroelasticity.betafluid
            solve = (; titer=1, iplast=1, cur_betasolid=bs, cur_betafluid=bf)
            @test Erebus.has_pore_water(state.markers)
            @test ws.rock_p_raw[11, 11] && !ws.rock_p_raw[3, 3]
            @test ws.rock_halo_p[7, 3] && !ws.rock_p_raw[7, 3]
            ws.hydromech.steam_loss = zeros(3, 4)
            @test_throws DimensionMismatch Erebus._check_steam_support!(
                ws, state.markers, coords
            )
            @test_throws DimensionMismatch Erebus.assemble_and_solve_hydromechanical!(
                args...; solve...
            )
            @test_throws DimensionMismatch Erebus._assemble_hm_for_hf_newton!(
                args..., bs, bf, nothing
            )
            ws.hydromech.steam_loss = zeros(size(state.grids.DMP))
            rock, halo = ws.rock_p_raw, ws.rock_halo_p
            ws.rock_p_raw = fill(false, 3, 4)
            @test_throws DimensionMismatch Erebus._check_steam_support!(
                ws, state.markers, coords
            )
            ws.rock_p_raw = rock
            ws.rock_halo_p = fill(false, 3, 4)
            @test_throws DimensionMismatch Erebus._check_steam_support!(
                ws, state.markers, coords
            )
            ws.rock_halo_p = halo
            loss = ws.hydromech.steam_loss
            for bad in (NaN, Inf, -1.0e-15)
                loss[7, 3] = bad
                @test_throws ArgumentError Erebus.assemble_and_solve_hydromechanical!(
                    args...; solve...
                )
                @test_throws ArgumentError Erebus._assemble_hm_for_hf_newton!(
                    args..., bs, bf, nothing
                )
                loss[7, 3] = 0.0
                loss[11, 11] = bad
                @test_throws DomainError Erebus.assemble_and_solve_hydromechanical!(
                    args...; solve...
                )
                @test_throws DomainError Erebus._assemble_hm_for_hf_newton!(
                    args..., bs, bf, nothing
                )
                loss[11, 11] = 0.0
            end
            ws.hydromech.steam_loss[7, 3] = 1.0e-5 / state.dt
            # A mask from another step can still mark this air node as rock.
            ws.rock_p_raw[7, 3] = true
            @test_throws ArgumentError Erebus.assemble_and_solve_hydromechanical!(
                args...; solve...
            )
            ws.rock_p_raw[7, 3] = true
            @test_throws ArgumentError Erebus._assemble_hm_for_hf_newton!(
                args..., bs, bf, nothing
            )

            ws.hydromech.steam_loss[7, 3] = 0.0
            rate = 1.0e-5 / state.dt
            # The diagonal neighbour (7, 3) is air. The edge node still has rock.
            loss[8, 4] = rate
            Erebus.assemble_and_solve_hydromechanical!(args...; solve...)
            edge = (3 * coords.Ny1 + 7) * ws.hydromech.dof_per_node + 3
            @test isapprox(ws.R[edge], -rate; rtol=1.0e-8)
            loss[8, 4] = 0.0
            loss[11, 11] = rate
            ws.rock_p_raw[11, 11] = false
            flow = Erebus.solve_stokes_darcy!(
                args...; titer=1, dt_step_initial=state.dt, skip_lse_solve=true
            )
            @test flow.plastic_converged
            @test !flow.did_skip_lse
            @test ws.rock_p_raw[11, 11]
            row = (10 * coords.Ny1 + 10) * ws.hydromech.dof_per_node + 3
            @test isapprox(ws.hydromech.steam_loss[11, 11], rate; rtol=1.0e-12)
            @test isapprox(ws.R[row], -rate; rtol=1.0e-8)
            ws.stokes_skip.has_ref = true
            Erebus._finalize_thermomechanical_step!(
                args...;
                plastic_converged=flow.plastic_converged,
                thermochemical_converged=true,
                step_did_skip=false,
                max_plastic_passes=flow.n_plastic_passes,
                n_flips_step_total=flow.n_flips_step_total,
                dt_reduced_by_maxDT=false,
            )
            @test isnothing(ws.hydromech.steam_loss)
            @test !ws.stokes_skip.has_ref
            Erebus._finalize_simulation_loop!(ws, nothing)
        end
    end
end

@testset "Steam loss persists through the outer pressure iterations" begin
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
                state, coords, cfg; rock_p_raw=ws.rock_p_raw, rock_halo_p=ws.rock_halo_p
            )
            state.timestep = 2
            hm = ws.hydromech
            rate = 1.0e-5 / state.dt
            hm.steam_loss = zeros(size(state.grids.DMP))
            hm.steam_loss[4, 5] = rate
            # A large initial pressure error forces a second pass. Each pass
            # saves its input pressure before the flow solve.
            seed = 1.0e8
            fill!(state.grids.pf, seed)
            result = Erebus.solve_thermomechanical_iterations!(
                state, coords, cfg, ws; dt_step_initial=state.dt
            )
            @test result.plastic_converged
            @test result.thermochemical_converged
            @test abs(hm.pf_prev_iter[4, 5] - seed) > cfg.reaction.pferrmax
            row = (4 * coords.Ny1 + 3) * hm.dof_per_node + 3
            @test isapprox(ws.R[row], -rate; rtol=1.0e-8)
            @test isnothing(hm.steam_loss)
            @test !ws.stokes_skip.has_ref
            hm.steam_loss = zeros(size(state.grids.DMP))
            hm.steam_loss[4, 5] = -rate
            @test_throws DomainError Erebus.solve_thermomechanical_iterations!(
                state, coords, cfg, ws; dt_step_initial=state.dt
            )
            Erebus._finalize_simulation_loop!(ws, nothing)
        end
    end
end
