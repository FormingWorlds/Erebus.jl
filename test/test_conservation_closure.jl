# test/test_conservation_closure.jl
# 20-step integration test on magma_ocean_cooling_turb_on_32.toml verifying
# non-triviality, conservation in the rings of rock, 3D reservoir balance, cross-frame
# relations, and oxygen accounting in redox-off and redox-on regimes.

using Test
using Random
using Erebus
using Erebus.Config
using Erebus.Geometry
using Erebus.Numerics
using Erebus.Particles
using Erebus.Physics
using Erebus.Simulation

# Volume of the dry solid of marker `m` per metre of depth [m^2]: the silicate and the metal
function dry_solid_2d(core, m, cfg)
    depth = cfg.geometry.spherical_flow ? core.w3d_m[m] : 1.0
    return (core.n_rock_m[m] * Erebus.VDˢ + core.v_metal_m[m]) / depth
end

@testset "Conservation Closure Integration" begin
    # Metal given as a share of the volume, and rock with free iron and FeS (the default)
    @testset "Redox Off Base Integration, $(name)" for (name, metal) in (
        ("metal share by volume", Dict("coreformation.Xfe_bulk" => 0.20)),
        ("iron, FeS and FeO", Dict{String,Any}()),
    )
        cfg_base = load_config(
            normpath(
                joinpath(@__DIR__, "..", "configs", "magma_ocean_cooling_turb_on_32.toml")
            ),
        )
        cfg = Erebus.override_config(
            cfg_base,
            Dict(
                "grid.Nx" => 33,
                "grid.Ny" => 33,
                "time.n_steps" => 20,
                "time.dt_initial" => 0.05,
                "time.dt_longest" => 0.05,
                "solver.p2m_mode" => :tiled,
                "solver.hydromech_solver" => :direct,
                "solver.seed" => 42,
                "melting.active" => true,
                "volatiles.active" => true,
                "volatiles.initial_water_wtpct" => 1.0,
                "volatiles.initial_carbon_ppm" => 500.0,
                "volatiles.initial_nitrogen_ppm" => 50.0,
                "volatiles.initial_sulfur_ppm" => 1000.0,
                "venting.active" => true,
                "venting.species" => :H2,
                "retention.active" => true,
                "retention.venting_drainage_active" => true,
                "magma_degassing.active" => true,
                "magma_degassing.mode" => :dynamic_flux,
                "magma_degassing.degas_depth_fraction" => 0.90,
                "atmosphere.active" => true,
                "thermodynamics.surface_temperature" => "sticky_air",
                "escape.active" => true,
                "escape.multi_species" => true,
                "metal_partition.active" => true,
                "reaction.active" => false,
                "accretion.active" => false,
                "telescoping.active" => false,
                "magma_transport.active" => false,
                "coreformation.percolation_active" => false,
                "coreformation.settling_active" => false,
                "hydrothermal.active" => false,
                "phase_tracking.active" => false,
                "disk.enabled" => false,
                "volatile_mixture.active" => false,
                "refractory.active" => false,
                "mpi.enable" => false,
                "redox.active" => false,
                "output.mode" => :telemetry,
                "output.save_final" => false,
                "output.transfer_log_mode" => :full,
                "output.output_dir" => tempname(),
                metal...,
            ),
        )

        @test validate_config(cfg) === nothing
        res = simulation_loop(cfg)
        @test length(res.transfers) >= 100

        # 1. Non-triviality assertions
        degas_records = [
            r for r in res.transfers if r.channel === :degassing && r.dM2 > 0.0
        ]
        vent_records = [
            r for r in res.transfers if
            (r.channel === :venting || r.channel === :pore_venting) && r.dM2 > 0.0
        ]
        @test length(degas_records) >= 10
        @test length(vent_records) >= 10
        @test count(>(0.0), (res.atm.escaped.H,)) >= 1
        @test count(>(0.40), res.markers.Fm) >= 1

        # 2. Cross-frame geometric assertion (dM3 == dM2 * 2 * rm)
        xc = cfg.geometry.xcenter
        yc = cfg.geometry.ycenter
        max_cross_rel_err = 0.0
        for r in res.transfers
            rm = hypot(r.x - xc, r.y - yc)
            expected_dM3 = r.dM2 * (2.0 * rm)
            if abs(expected_dM3) > 0.0
                err = abs(r.dM3 - expected_dM3) / abs(expected_dM3)
                max_cross_rel_err = max(max_cross_rel_err, err)
            end
        end
        @test max_cross_rel_err < 1.0e-12
        @test isapprox(max_cross_rel_err, 0.0; atol=1.0e-12)

        # 3. 3D reservoir balance: atm.elem + atm.escaped == sum(dM3)
        elem_dM3 = Dict(:H => 0.0, :C => 0.0, :N => 0.0, :S => 0.0)
        for r in res.transfers
            if haskey(elem_dM3, r.element)
                elem_dM3[r.element] += r.dM3
            end
        end

        for E in [:H, :C, :N, :S]
            m_atm = getproperty(res.atm.elem, E)
            m_esc = getproperty(res.atm.escaped, E)
            tot_3d = m_atm + m_esc + (E === :C ? res.atm.m_graphite : 0.0)
            @test isapprox(tot_3d, elem_dM3[E]; rtol=1.0e-8, atol=1.0e-3)
        end

        # 4. Volatiles of the rings of rock: a marker that moves keeps its silicate and metal
        coords = GridCoordinates(
            cfg.grid.Nx, cfg.grid.Ny; xsize=cfg.grid.xsize, ysize=cfg.grid.ysize
        )
        Am = marker_area(coords)
        h_conv = (2.0 * M_H) / M_H2O
        rho_sil = cfg.materials.rhosolidm[1]
        start = Erebus.start_rock(cfg)
        metal_density(S_ppm) =
            if isempty(metal)
                metal_phase_density(S_ppm * 1.0e-6)
            else
                cfg.coreformation.rho_metal
            end
        rho_fluid = cfg.materials.rhofluidm[2]
        tm = res.markers.tm
        marknum = length(tm)
        Xfe_bulk = res.markers.Xfe_bulk

        # Final inventories
        H_fin = 0.0
        C_fin = 0.0
        N_fin = 0.0
        S_fin = 0.0
        for m in 1:marknum
            if tm[m] < 3
                phi_fe = Xfe_bulk !== nothing ? clamp(Float64(Xfe_bulk[m]), 0.0, 1.0) : 0.0
                phi_sil = max(0.0, 1.0 - phi_fe)
                depth = res.markers.w3d_m[m]
                dry = dry_solid_2d(res.markers, m, cfg) * depth
                m_sil = phi_sil * rho_sil * dry
                m_met = phi_fe * metal_density(res.markers.Xfe_S_m[m]) * dry
                m_pore = res.markers.phim[m] * rho_fluid * Am * depth

                H_fin += res.markers.XH2Om[m] * 0.01 * h_conv * m_sil + m_pore * h_conv
                C_fin += (res.markers.XCm[m] * 1.0e-6 + res.markers.X_graphite_m[m]) * m_sil
                N_fin += res.markers.XNm[m] * 1.0e-6 * m_sil
                S_fin += res.markers.XSm[m] * 1.0e-6 * m_sil

                if haskey(res.markers, :Xfe_H_m)
                    H_fin += res.markers.Xfe_H_m[m] * 1.0e-6 * m_met
                    C_fin += res.markers.Xfe_C_m[m] * 1.0e-6 * m_met
                    N_fin += res.markers.Xfe_N_m[m] * 1.0e-6 * m_met
                    S_fin += res.markers.Xfe_S_m[m] * 1.0e-6 * m_met
                end
            end
        end

        # Initial inventories recomputed from seed 42
        rng_i = MersenneTwister(cfg.solver.seed)
        (xm_i, ym_i, tm_i, tkm_i, sxxm_i, sxym_i, etavpm_i, phim_i, phinewm_i, pfm0_i, XWsolidm_i, XWsolidm0_i, Fm_i) = setup_marker_properties(
            marknum, coords; rng=rng_i
        )
        (Xfem_i, Xfem0_i, Xfe_bulk_i) = setup_marker_metal_properties(marknum)
        (rhotot_i, rhocptot_i, etatot_i, hrtot_i, ktot_i, tkm_rhocptot_i, etafluid_inv_k_i, inv_ggg_i, frict_i, cohes_i, tens_i, rhofluid_i, alphasolid_i, alphafluid_i) = setup_marker_properties_helpers(
            marknum; rng=rng_i
        )
        define_markers!(
            xm_i,
            ym_i,
            tm_i,
            phim_i,
            etavpm_i,
            rhotot_i,
            rhocptot_i,
            etatot_i,
            hrtot_i,
            ktot_i,
            tkm_i,
            inv_ggg_i,
            frict_i,
            cohes_i,
            tens_i,
            rhofluid_i,
            alphasolid_i,
            alphafluid_i,
            XWsolidm0_i;
            coords=coords,
            xcenter_val=cfg.geometry.xcenter,
            ycenter_val=cfg.geometry.ycenter,
            rplanet_val=cfg.geometry.rplanet,
            rcrust_val=cfg.geometry.rcrust,
            XWsolidm_init_val=cfg.materials.XWsolidm_init,
            phim0_val=cfg.thermodynamics.phim0,
            Xfe_bulk=Xfe_bulk_i,
            Xfem=Xfem_i,
            Xfem0=Xfem0_i,
            Xfe_bulk_val=start.share,
            tkm0_val=cfg.materials.tkm0,
            rng=rng_i,
        )

        depth_i = [2.0 * hypot(xm_i[m] - xc, ym_i[m] - yc) for m in 1:marknum]
        # Dry volume of the solid over its volume with bound water
        dry_of_solid(x, X) =
            1.0 / (x + (1.0 - x) * (1.0 + X * (Erebus.VWˢ / Erebus.VDˢ - 1.0)))
        H_init = 0.0
        C_init = 0.0
        N_init = 0.0
        S_init = 0.0
        for m in 1:marknum
            if tm_i[m] < 3
                phi_fe = clamp(Float64(Xfe_bulk_i[m]), 0.0, 1.0)
                phi_sil = max(0.0, 1.0 - phi_fe)
                dry =
                    (1.0 - phim_i[m]) *
                    Am *
                    depth_i[m] *
                    dry_of_solid(phi_fe, XWsolidm_i[m])
                m_sil = phi_sil * rho_sil * dry
                m_met = phi_fe * start.rho_metal * dry
                m_pore_init = phim_i[m] * rho_fluid * Am * depth_i[m]

                H_init +=
                    (cfg.volatiles.initial_water_wtpct * 0.01 * h_conv) * m_sil +
                    (cfg.metal_partition.initial_metal_h_ppm * 1.0e-6) * m_met +
                    m_pore_init * h_conv
                C_init +=
                    (cfg.volatiles.initial_carbon_ppm * 1.0e-6) * m_sil +
                    (cfg.metal_partition.initial_metal_c_ppm * 1.0e-6) * m_met
                N_init +=
                    (cfg.volatiles.initial_nitrogen_ppm * 1.0e-6) * m_sil +
                    (cfg.metal_partition.initial_metal_n_ppm * 1.0e-6) * m_met
                S_init +=
                    (cfg.volatiles.initial_sulfur_ppm * 1.0e-6) * m_sil +
                    (cfg.metal_partition.initial_metal_s_ppm * 1.0e-6 + start.w_S) * m_met
            end
        end

        # Unvented compaction loss of pore fluid in interior Darcy flow
        H_compaction_unvented = 0.0
        for m in 1:marknum
            if tm[m] < 3
                pores = phim_i[m] * depth_i[m] - res.markers.phim[m] * res.markers.w3d_m[m]
                H_compaction_unvented += pores * rho_fluid * Am * h_conv
            end
        end
        # Subtract vented pore fluid component already counted in elem_dM3[:H]
        H_vented_pore = 0.0
        for r in res.transfers
            if r.channel === :pore_venting && r.element === :H
                H_vented_pore += r.dM3
            end
        end
        H_compaction_unvented = max(0.0, H_compaction_unvented - H_vented_pore)

        @test isapprox(C_fin + elem_dM3[:C], C_init; rtol=1.0e-8, atol=1.0e-6)
        @test isapprox(N_fin + elem_dM3[:N], N_init; rtol=1.0e-8, atol=1.0e-6)
        @test isapprox(S_fin + elem_dM3[:S], S_init; rtol=1.0e-8, atol=1.0e-6)
        @test isapprox(
            H_fin + elem_dM3[:H] + H_compaction_unvented, H_init; rtol=1.0e-8, atol=1.0e-6
        )

        # Oxygen accounting in redox-off regime:
        # Reduced gas speciation (H2, CO, CH4, H2S, S2) exchanges O with the melt/rock buffer
        # tracked cumulatively in res.atm.dO_buffer.
        total_atm_esc_O = res.atm.elem.O + res.atm.escaped.O
        total_transfer_O = sum(
            r.dM3 * (M_O / (2.0 * M_H)) for r in res.transfers if r.element === :H
        )
        @test isapprox(
            total_atm_esc_O + res.atm.dO_buffer, total_transfer_O; rtol=1.0e-8, atol=1.0e-3
        )
        @test count(>(1.0e10), (total_atm_esc_O,)) >= 1
    end

    @testset "Redox On Integration" begin
        cfg_base = load_config(
            normpath(
                joinpath(@__DIR__, "..", "configs", "magma_ocean_cooling_turb_on_32.toml")
            ),
        )
        cfg = Erebus.override_config(
            cfg_base,
            Dict(
                "grid.Nx" => 33,
                "grid.Ny" => 33,
                "time.n_steps" => 20,
                "time.dt_initial" => 0.05,
                "time.dt_longest" => 0.05,
                "solver.p2m_mode" => :tiled,
                "solver.hydromech_solver" => :direct,
                "solver.seed" => 42,
                "melting.active" => true,
                "volatiles.active" => true,
                "volatiles.initial_water_wtpct" => 1.0,
                "volatiles.initial_carbon_ppm" => 500.0,
                "volatiles.initial_nitrogen_ppm" => 50.0,
                "volatiles.initial_sulfur_ppm" => 1000.0,
                "venting.active" => true,
                "venting.species" => :H2,
                "retention.active" => true,
                "retention.venting_drainage_active" => true,
                "magma_degassing.active" => true,
                "magma_degassing.mode" => :dynamic_flux,
                "magma_degassing.degas_depth_fraction" => 0.90,
                "atmosphere.active" => true,
                "thermodynamics.surface_temperature" => "sticky_air",
                "escape.active" => true,
                "escape.multi_species" => true,
                "metal_partition.active" => true,
                "reaction.active" => false,
                "accretion.active" => false,
                "telescoping.active" => false,
                "magma_transport.active" => false,
                "coreformation.percolation_active" => false,
                "coreformation.settling_active" => false,
                "hydrothermal.active" => false,
                "phase_tracking.active" => false,
                "disk.enabled" => false,
                "volatile_mixture.active" => false,
                "refractory.active" => false,
                "mpi.enable" => false,
                "redox.active" => true,
                "output.mode" => :telemetry,
                "output.save_final" => false,
                "output.transfer_log_mode" => :full,
                "output.output_dir" => tempname(),
            ),
        )

        @test validate_config(cfg) === nothing
        res = simulation_loop(cfg)
        @test length(res.transfers) >= 100

        # Oxygen accounting in redox-on regime
        total_atm_esc_O = res.atm.elem.O + res.atm.escaped.O
        total_transfer_O = sum(
            r.dM3 * (M_O / (2.0 * M_H)) for r in res.transfers if r.element === :H
        )
        @test isapprox(
            total_atm_esc_O + res.atm.dO_buffer, total_transfer_O; rtol=1.0e-8, atol=1.0e-3
        )
        @test count(>(1.0e10), (total_atm_esc_O,)) >= 1
    end

    @testset "Magma Segregation and Pore-Fluid Exsolution Multi-Iteration Conservation" begin
        cfg_base = load_config(
            normpath(
                joinpath(@__DIR__, "..", "configs", "magma_ocean_cooling_turb_on_32.toml")
            ),
        )
        for rxn_active in (false, true)
            cfg = Erebus.override_config(
                cfg_base,
                Dict(
                    "grid.Nx" => 21,
                    "grid.Ny" => 21,
                    "time.n_steps" => 2,
                    "time.dt_initial" => 0.01,
                    "time.dt_longest" => 0.01,
                    "solver.p2m_mode" => :tiled,
                    "solver.hydromech_solver" => :direct,
                    "solver.seed" => 42,
                    "melting.active" => true,
                    "volatiles.active" => true,
                    "volatiles.initial_water_wtpct" => 1.0,
                    "volatiles.initial_carbon_ppm" => 500.0,
                    "volatiles.initial_nitrogen_ppm" => 50.0,
                    "volatiles.initial_sulfur_ppm" => 1000.0,
                    "volatiles.carbon_active" => true,
                    "volatiles.sulfur_active" => true,
                    "venting.active" => false,
                    "retention.active" => false,
                    "magma_degassing.active" => false,
                    "atmosphere.active" => false,
                    "escape.active" => false,
                    "metal_partition.active" => false,
                    "reaction.active" => rxn_active,
                    "accretion.active" => false,
                    "telescoping.active" => false,
                    "magma_transport.active" => true,
                    "magma_transport.exsolution_active" => true,
                    "coreformation.percolation_active" => true,
                    "coreformation.settling_active" => false,
                    "coreformation.Xfe_bulk" => 0.20,
                    "hydrothermal.active" => false,
                    "phase_tracking.active" => false,
                    "disk.enabled" => false,
                    "volatile_mixture.active" => false,
                    "refractory.active" => false,
                    "mpi.enable" => false,
                    "redox.active" => false,
                    "output.mode" => :telemetry,
                    "output.save_final" => false,
                    "output.output_dir" => tempname(),
                ),
            )
            res = simulation_loop(cfg)
            coords = GridCoordinates(
                cfg.grid.Nx, cfg.grid.Ny; xsize=cfg.grid.xsize, ysize=cfg.grid.ysize
            )
            Am = marker_area(coords)
            rho_sil = cfg.materials.rhosolidm[1]
            tm = res.markers.tm
            marknum = length(tm)
            Xfe_bulk = res.markers.Xfe_bulk

            C_fin = 0.0
            N_fin = 0.0
            S_fin = 0.0
            C_init = 0.0
            N_init = 0.0
            S_init = 0.0
            for m in 1:marknum
                if tm[m] < 3
                    phi_sil = max(0.0, 1.0 - clamp(Float64(Xfe_bulk[m]), 0.0, 1.0))
                    m_sil_2d = phi_sil * rho_sil * Am
                    C_fin += res.markers.XCm[m] * 1.0e-6 * m_sil_2d
                    N_fin += res.markers.XNm[m] * 1.0e-6 * m_sil_2d
                    S_fin += res.markers.XSm[m] * 1.0e-6 * m_sil_2d
                    C_init += cfg.volatiles.initial_carbon_ppm * 1.0e-6 * m_sil_2d
                    N_init += cfg.volatiles.initial_nitrogen_ppm * 1.0e-6 * m_sil_2d
                    S_init += cfg.volatiles.initial_sulfur_ppm * 1.0e-6 * m_sil_2d
                end
            end
            # In pore-fluid exsolution mode (magma_degassing.active = false), C, N, S remain in the silicate matrix
            @test isapprox(C_fin, C_init; rtol=1.0e-12)
            @test isapprox(N_fin, N_init; rtol=1.0e-12)
            @test isapprox(S_fin, S_init; rtol=1.0e-12)

            # Verify multi-iteration idempotence and exact H2O mass conservation across _run_magma_segregation_step!
            (st_id, coords_id, ws_id, tel_io, _) = Erebus.init_simulation(cfg)
            tel_io !== nothing && close(tel_io)
            st_id.markers.core.Fm .= 0.5
            copyto!(st_id.markers.core.phinewm, st_id.markers.core.phim)
            Erebus.snapshot_step_start_inventories!(ws_id, st_id, cfg)
            rho_fl = cfg.materials.rhofluidm[2]
            # The volume of the solid of a marker stays the same, and the pores add to it
            phi_start = copy(st_id.markers.core.phinewm)
            function h2o_2d(st)
                total = 0.0
                for m in 1:length(st.markers)
                    st.markers.core.tm[m] < 3 || continue
                    V_solid = (1.0 - phi_start[m]) * Am
                    phi_sil = Erebus._marker_silicate_fraction(
                        st.markers.groups.metal.Xfe_bulk, m
                    )
                    phi = st.markers.core.phinewm[m]
                    bound = st.markers.groups.volatiles.XH2Om[m] * 0.01 * phi_sil * rho_sil
                    total += (bound + rho_fl * phi / (1.0 - phi)) * V_solid
                end
                return total
            end
            h2o_2d_before = h2o_2d(st_id)
            for iter in 1:2
                if rxn_active
                    copyto!(st_id.markers.core.phinewm, st_id.markers.core.phim)
                end
                Erebus._run_magma_segregation_step!(
                    st_id, coords_id, cfg, ws_id, length(st_id.markers)
                )
            end
            h2o_2d_after = h2o_2d(st_id)
            @test isapprox(h2o_2d_after, h2o_2d_before; rtol=1.0e-12)
        end
    end

    @testset "Refractory Organic Pyrolysis and Surface Venting Conservation" begin
        cfg_base = load_config(
            normpath(
                joinpath(@__DIR__, "..", "configs", "magma_ocean_cooling_turb_on_32.toml")
            ),
        )
        cfg = Erebus.override_config(
            cfg_base,
            Dict(
                "grid.Nx" => 17,
                "grid.Ny" => 17,
                "time.n_steps" => 3,
                "time.dt_initial" => 0.01,
                "time.dt_longest" => 0.01,
                "solver.p2m_mode" => :tiled,
                "solver.hydromech_solver" => :direct,
                "solver.seed" => 42,
                "melting.active" => false,
                "melting.soft_turbulence" => false,
                "volatiles.active" => true,
                "volatiles.initial_water_wtpct" => 0.5,
                "volatiles.initial_carbon_ppm" => 200.0,
                "volatiles.initial_nitrogen_ppm" => 20.0,
                "volatiles.initial_sulfur_ppm" => 100.0,
                "volatile_mixture.active" => true,
                "refractory.active" => true,
                "refractory.kinetics_active" => true,
                "venting.active" => true,
                "retention.active" => true,
                "retention.venting_drainage_active" => true,
                "magma_degassing.active" => false,
                "atmosphere.active" => true,
                "thermodynamics.surface_temperature" => "sticky_air",
                "escape.active" => true,
                "escape.multi_species" => true,
                "metal_partition.active" => false,
                "reaction.active" => false,
                "accretion.active" => false,
                "telescoping.active" => false,
                "magma_transport.active" => false,
                "coreformation.percolation_active" => true,
                "coreformation.settling_active" => false,
                "hydrothermal.active" => false,
                "phase_tracking.active" => false,
                "disk.enabled" => false,
                "mpi.enable" => false,
                "redox.active" => true,
                "redox.pyrolysis_redox" => true,
                "output.mode" => :telemetry,
                "output.save_final" => false,
                "output.transfer_log_mode" => :full,
                "output.output_dir" => tempname(),
            ),
        )
        (st_p, coords_p, ws_p, tel_p, _) = Erebus.init_simulation(cfg)
        tel_p !== nothing && close(tel_p)

        rho_sil = cfg.materials.rhosolidm[1]
        h_conv = (2.0 * M_H) / M_H2O
        core = st_p.markers.core
        vols = st_p.markers.groups.volatiles
        hcnspo = st_p.markers.groups.hcnspo
        rdx = st_p.markers.groups.redox
        Xfe_bulk = st_p.markers.groups.metal.Xfe_bulk
        core.tkm .= 750.0
        st_p.grids.tk2 .= 750.0
        st_p.grids.S_vent_grid .= 1.0e-5

        c_init = 0.0
        n_init = 0.0
        for m in 1:length(st_p.markers)
            if core.tm[m] < 3
                phi_sil = Erebus._marker_silicate_fraction(Xfe_bulk, m)
                m_sil_2d = phi_sil * rho_sil * dry_solid_2d(core, m, cfg)
                c_init +=
                    (
                        hcnspo.X_refr_C_m[m] +
                        vols.XCm[m] * 1.0e-6 +
                        vols.X_graphite_m[m] +
                        (
                            rdx.nC_graphite_m[m] +
                            rdx.nCO_m[m] +
                            rdx.nCO2_m[m] +
                            rdx.nCH4_m[m]
                        ) * M_C
                    ) * m_sil_2d
                n_init += (hcnspo.X_refr_N_m[m] + vols.XNm[m] * 1.0e-6) * m_sil_2d
            end
        end

        for step in 1:3
            st_p.timestep = step
            Erebus.update_pyrolysis!(st_p, coords_p, cfg)
            Erebus.vent_and_degas!(st_p, coords_p, cfg; Fm_step_start=ws_p.Fm_step_start)
            copyto!(core.phinewm, core.phim)
        end

        vent_c_2d = sum(
            r.dM2 for r in st_p.transfers if r.channel === :venting && r.element === :C;
            init=0.0,
        )
        vent_n_2d = sum(
            r.dM2 for r in st_p.transfers if r.channel === :venting && r.element === :N;
            init=0.0,
        )

        c_fin = vent_c_2d
        n_fin = vent_n_2d
        for m in 1:length(st_p.markers)
            if core.tm[m] < 3
                phi_sil = Erebus._marker_silicate_fraction(Xfe_bulk, m)
                m_sil_2d = phi_sil * rho_sil * dry_solid_2d(core, m, cfg)
                c_fin +=
                    (
                        hcnspo.X_refr_C_m[m] +
                        vols.XCm[m] * 1.0e-6 +
                        vols.X_graphite_m[m] +
                        (
                            rdx.nC_graphite_m[m] +
                            rdx.nCO_m[m] +
                            rdx.nCO2_m[m] +
                            rdx.nCH4_m[m]
                        ) * M_C
                    ) * m_sil_2d
                n_fin += (hcnspo.X_refr_N_m[m] + vols.XNm[m] * 1.0e-6) * m_sil_2d
            end
        end

        c_rem = c_fin - vent_c_2d
        n_rem = n_fin - vent_n_2d
        @test c_rem < c_init
        @test n_rem < n_init
        @test isapprox(c_fin, c_init; rtol=1.0e-11)
        @test isapprox(n_fin, n_init; rtol=1.0e-11)
    end

    @testset "Transfer Log Modes and Single-Copy Checkpoints" begin
        @testset "OutputConfig transfer_log_mode validation and restart rules" begin
            cfg_def = default_config()
            @test cfg_def.output.transfer_log_mode === :summary
            @test validate_config(cfg_def) === nothing

            for mode in (:summary, :full, :none)
                cfg_m = Erebus.override_config(
                    cfg_def, Dict("output.transfer_log_mode" => mode)
                )
                @test cfg_m.output.transfer_log_mode === mode
                @test validate_config(cfg_m) === nothing
                mktempdir() do d
                    p = joinpath(d, "cfg_$(mode).toml")
                    save_config(p, cfg_m)
                    cfg_rt = load_config(p)
                    @test cfg_rt.output.transfer_log_mode === mode
                end
            end

            @test_throws ArgumentError Erebus.override_config(
                cfg_def, Dict("output.transfer_log_mode" => :invalid_mode)
            )
            cfg_bad = SimulationConfig(;
                output=OutputConfig(; transfer_log_mode=:invalid_mode)
            )
            @test_throws ArgumentError validate_config(cfg_bad)

            cfg_full = Erebus.override_config(
                cfg_def, Dict("output.transfer_log_mode" => :full)
            )
            cfg_none = Erebus.override_config(
                cfg_def, Dict("output.transfer_log_mode" => :none)
            )
            @test isempty(Erebus.compare_restart_configs(cfg_full, cfg_def))
            @test isempty(Erebus.compare_restart_configs(cfg_full, cfg_none))
            cfg_grid_diff = Erebus.override_config(
                cfg_def, Dict("grid.Nx" => cfg_def.grid.Nx + 2)
            )
            @test !isempty(Erebus.compare_restart_configs(cfg_def, cfg_grid_diff))
        end

        @testset "Unit helper _append_transfer_records! modes and generic dst" begin
            recs = TransferRecord[
                TransferRecord(1, :degassing, :H, 10, 1.0, 2.0, 3.0, 6.0),
                TransferRecord(1, :degassing, :H, 11, 3.0, 4.0, 2.0, 4.0),
                TransferRecord(1, :degassing, :C, 12, 5.0, 6.0, 1.5, 3.0),
                TransferRecord(1, :degassing, :N, 13, 1.0, 1.0, 2.0, 4.0),
                TransferRecord(1, :degassing, :N, 14, 2.0, 2.0, -2.0, -4.0),
            ]

            dst_none = TransferRecord[]
            Erebus._append_transfer_records!(dst_none, recs, :none)
            @test isempty(dst_none)

            dst_full = TransferRecord[]
            Erebus._append_transfer_records!(dst_full, recs, :full)
            @test length(dst_full) == 5
            @test dst_full[1].m == 10

            # Generic Vector{Any} dst compatibility
            dst_any = Any[]
            Erebus._append_transfer_records!(dst_any, recs, :summary)
            @test length(dst_any) == 2
            @test dst_any[1].channel === :degassing && dst_any[1].element === :H
            @test dst_any[1].m == 0
            @test isapprox(dst_any[1].dM2, 5.0; rtol=1.0e-14)
            @test isapprox(dst_any[1].dM3, 10.0; rtol=1.0e-14)
            @test dst_any[2].channel === :degassing && dst_any[2].element === :C
            @test isapprox(dst_any[2].dM3, 3.0; rtol=1.0e-14)

            @test_throws ArgumentError Erebus._append_transfer_records!(
                TransferRecord[], recs, :bad_mode
            )
        end

        @testset "Direct advance_marker_thermo_porosity_venting! redox and pore-only summary" begin
            coords = Erebus.GridCoordinates(9, 9; xsize=20000.0, ysize=20000.0)
            n_m = 4
            cx = 0.5 * (coords.xp[4] + coords.xp[5])
            cy = 0.5 * (coords.yp[4] + coords.yp[5])
            xm = fill(cx, n_m)
            ym = fill(cy, n_m)
            tm = fill(Int64(1), n_m)
            DT = zeros(Float64, coords.Ny, coords.Nx)
            tk2 = fill(500.0, coords.Ny, coords.Nx)
            pore_loss = (;
                flow=zeros(coords.Ny1, coords.Nx1), vent=fill(0.04, coords.Ny1, coords.Nx1)
            )
            S_vent = fill(1.0e-6, coords.Ny, coords.Nx)
            w3d = fill(1000.0, n_m)
            ret_cfg = RetentionConfig(;
                active=true, venting_drainage_active=true, chi_vent=1.0
            )

            @test_throws ArgumentError Erebus.advance_marker_thermo_porosity_venting!(
                xm,
                ym,
                tm,
                fill(500.0, n_m),
                fill(0.25, n_m),
                DT,
                tk2,
                1.0e4,
                1,
                n_m;
                coords=coords,
                venting=true,
                S_vent_grid=S_vent,
                ret_cfg=ret_cfg,
                w3d_m=w3d,
                transfer_log_mode=:invalid_mode,
            )

            # Redox gas drainage (CO, CO2, CH4) + dissolved volatiles parity across modes
            run_direct = function (mode::Symbol; with_ret::Bool=true)
                tkm_c = fill(500.0, n_m)
                phim_c = fill(0.25, n_m)
                XH2O_c = fill(1.0, n_m)
                XC_c = fill(400.0, n_m)
                XN_c = fill(40.0, n_m)
                XS_c = fill(600.0, n_m)
                redox_p = (
                    nCO_m=fill(0.05, n_m),
                    nCO2_m=fill(0.04, n_m),
                    nCH4_m=fill(0.03, n_m),
                )
                res = Erebus.advance_marker_thermo_porosity_venting!(
                    xm,
                    ym,
                    tm,
                    tkm_c,
                    phim_c,
                    DT,
                    tk2,
                    1.0e4,
                    3,
                    n_m;
                    coords=coords,
                    venting=true,
                    S_vent_grid=S_vent,
                    ret_cfg=with_ret ? ret_cfg : nothing,
                    XH2Om=with_ret ? XH2O_c : nothing,
                    XCm=with_ret ? XC_c : nothing,
                    XNm=with_ret ? XN_c : nothing,
                    XSm=with_ret ? XS_c : nothing,
                    redox_props=with_ret ? redox_p : nothing,
                    w3d_m=w3d,
                    pore_loss=pore_loss,
                    n_rock_m=fill(1.0e9, n_m),
                    XWsolidm=zeros(n_m),
                    transfer_log_mode=mode,
                )
                return (
                    res=res,
                    phim=phim_c,
                    XH2Om=XH2O_c,
                    XCm=XC_c,
                    nCO=redox_p.nCO_m,
                    nCH4=redox_p.nCH4_m,
                )
            end

            d_full = run_direct(:full)
            d_sum = run_direct(:summary)
            d_none = run_direct(:none)
            @test length(d_full.res.records) >= 4 * 5
            @test length(d_sum.res.records) == 5
            @test all(r -> r.m == 0, d_sum.res.records)
            @test isempty(d_none.res.records)
            @test d_sum.nCO[1] < 0.05 && d_sum.nCH4[1] < 0.03
            for d_other in (d_sum, d_none)
                @test isapprox(d_other.phim, d_full.phim; rtol=1.0e-14)
                @test isapprox(d_other.XH2Om, d_full.XH2Om; rtol=1.0e-14)
                @test isapprox(d_other.XCm, d_full.XCm; rtol=1.0e-14)
                @test isapprox(d_other.nCO, d_full.nCO; rtol=1.0e-14)
                @test isapprox(d_other.nCH4, d_full.nCH4; rtol=1.0e-14)
            end
            for (ch, el) in (
                (:pore_venting, :H),
                (:venting, :H),
                (:venting, :C),
                (:venting, :N),
                (:venting, :S),
            )
                f3 = sum(
                    r.dM3 for
                    r in d_full.res.records if r.channel === ch && r.element === el
                )
                s3 = sum(
                    r.dM3 for r in d_sum.res.records if r.channel === ch && r.element === el
                )
                @test isapprox(s3, f3; rtol=1.0e-12)
            end

            # Pore-venting-only summary branch (vented_vols === nothing)
            p_full = run_direct(:full; with_ret=false)
            p_sum = run_direct(:summary; with_ret=false)
            @test p_sum.res.vented_vols === nothing
            @test length(p_sum.res.records) == 1
            @test p_sum.res.records[1].channel === :pore_venting
            @test isapprox(
                p_sum.res.records[1].dM3,
                sum(r.dM3 for r in p_full.res.records);
                rtol=1.0e-12,
            )
        end

        @testset "Coupled venting and degassing modes (:full vs :summary vs :none)" begin
            cfg_base = load_config(
                normpath(
                    joinpath(
                        @__DIR__, "..", "configs", "magma_ocean_cooling_turb_on_32.toml"
                    ),
                ),
            )
            make_mode_cfg(
                mode,
                outdir;
                degas_mode=:dynamic_flux,
                n_steps=2,
                venting=true,
                escape=true,
                out_mode=:snapshots,
                savematstep=2,
            ) = Erebus.override_config(
                cfg_base,
                Dict(
                    "grid.Nx" => 21,
                    "grid.Ny" => 21,
                    "time.n_steps" => n_steps,
                    "time.dt_initial" => 100.0,
                    "time.dt_longest" => 100.0,
                    "solver.seed" => 42,
                    "melting.active" => true,
                    "volatiles.active" => true,
                    "volatiles.speciation_active" => true,
                    "volatiles.carbon_active" => true,
                    "volatiles.sulfur_active" => true,
                    "volatiles.initial_water_wtpct" => 1.0,
                    "volatiles.initial_carbon_ppm" => 500.0,
                    "volatiles.initial_nitrogen_ppm" => 50.0,
                    "volatiles.initial_sulfur_ppm" => 1000.0,
                    "venting.active" => venting,
                    "retention.active" => venting,
                    "retention.venting_drainage_active" => venting,
                    "magma_degassing.active" => true,
                    "magma_degassing.mode" => degas_mode,
                    "magma_degassing.degas_depth_fraction" => 0.90,
                    "atmosphere.active" => true,
                    "thermodynamics.surface_temperature" => "sticky_air",
                    "escape.active" => escape,
                    "escape.multi_species" => escape,
                    "reaction.active" => false,
                    "output.mode" => out_mode,
                    "output.savematstep" => savematstep,
                    "output.save_final" => false,
                    "output.transfer_log_mode" => mode,
                    "output.output_dir" => outdir,
                ),
            )
            results = Dict{Symbol,Any}()
            mktempdir() do tmpdir
                for mode in (:full, :summary, :none)
                    results[mode] = simulation_loop(
                        make_mode_cfg(mode, joinpath(tmpdir, string(mode)))
                    )
                end

                r_full = results[:full]
                r_sum = results[:summary]
                r_none = results[:none]

                @test length(r_full.transfers) >= 100
                @test any(r -> r.channel === :pore_venting, r_full.transfers)
                @test any(r -> r.channel === :venting, r_full.transfers)
                @test any(r -> r.channel === :degassing, r_full.transfers)
                @test !isempty(r_sum.transfers)
                @test length(r_sum.transfers) <= 9 * 2
                @test allunique((r.step, r.channel, r.element) for r in r_sum.transfers)
                @test all(r -> r.m == 0, r_sum.transfers)
                @test isempty(r_none.transfers)

                # Elemental sums per (channel, element) match :full within 1e-12
                active_pairs = Tuple{Symbol,Symbol}[]
                for ch in (:pore_venting, :venting, :degassing)
                    for el in (:H, :C, :N, :S)
                        f2 = sum(
                            r.dM2 for
                            r in r_full.transfers if r.channel === ch && r.element === el;
                            init=0.0,
                        )
                        s2 = sum(
                            r.dM2 for
                            r in r_sum.transfers if r.channel === ch && r.element === el;
                            init=0.0,
                        )
                        f3 = sum(
                            r.dM3 for
                            r in r_full.transfers if r.channel === ch && r.element === el;
                            init=0.0,
                        )
                        s3 = sum(
                            r.dM3 for
                            r in r_sum.transfers if r.channel === ch && r.element === el;
                            init=0.0,
                        )
                        if !iszero(f3)
                            push!(active_pairs, (ch, el))
                            @test isapprox(s2, f2; rtol=1.0e-12)
                            @test isapprox(s3, f3; rtol=1.0e-12)
                        else
                            @test iszero(s2) && iszero(s3)
                        end
                    end
                end
                @test (:pore_venting, :H) in active_pairs
                @test (:venting, :H) in active_pairs
                @test (:degassing, :H) in active_pairs
                @test length(active_pairs) >= 5

                # Reservoir physics invariant across modes
                for mode in (:summary, :none)
                    rm = results[mode]
                    @test isapprox(
                        rm.accumulators.M_vent_total,
                        r_full.accumulators.M_vent_total;
                        rtol=1.0e-12,
                    )
                    for el in (:H, :C, :N, :S)
                        @test isapprox(
                            getproperty(rm.atm.elem, el),
                            getproperty(r_full.atm.elem, el);
                            rtol=1.0e-12,
                        )
                    end
                    @test isapprox(
                        rm.atm.m_graphite, r_full.atm.m_graphite; rtol=1.0e-12, atol=1.0e-12
                    )
                end

                # Checkpoint JLD2 stores only "transfers" (no duplicate "transfer_log" on disk)
                ckpt_full = joinpath(tmpdir, "full", "output_00002.jld2")
                @test isfile(ckpt_full)
                Erebus.JLD2.jldopen(ckpt_full, "r") do f
                    @test haskey(f, "transfers")
                    @test !haskey(f, "transfer_log")
                end

                # load_state aliases "transfers" and "transfer_log" in memory
                d_state = load_state(ckpt_full)
                @test haskey(d_state, "transfers")
                @test haskey(d_state, "transfer_log")
                @test d_state["transfer_log"] === d_state["transfers"]

                # Restarting a :full checkpoint under :summary compacts transfers preserving channels
                cfg_restart_sum = make_mode_cfg(
                    :summary,
                    joinpath(tmpdir, "restart_sum");
                    n_steps=4,
                    out_mode=:telemetry,
                )
                st_sum, _, _ = Erebus.load_simulation_state(
                    ckpt_full; current_cfg=cfg_restart_sum
                )
                @test length(st_sum.transfers) <= 9 * 2
                @test allunique((r.step, r.channel, r.element) for r in st_sum.transfers)
                @test all(r -> r.m == 0, st_sum.transfers)
                for ch in (:pore_venting, :venting, :degassing)
                    for el in (:H, :C, :N, :S)
                        f3 = sum(
                            r.dM3 for
                            r in r_full.transfers if r.channel === ch && r.element === el;
                            init=0.0,
                        )
                        c3 = sum(
                            r.dM3 for
                            r in st_sum.transfers if r.channel === ch && r.element === el;
                            init=0.0,
                        )
                        @test isapprox(c3, f3; rtol=1.0e-12, atol=1.0e-12)
                    end
                end

                # Restarting a :full checkpoint under :full preserves per-marker records
                cfg_restart_full = Erebus.override_config(
                    cfg_restart_sum, Dict("output.transfer_log_mode" => :full)
                )
                st_full, _, _ = Erebus.load_simulation_state(
                    ckpt_full; current_cfg=cfg_restart_full
                )
                @test st_full.transfers == r_full.transfers
                @test any(r -> r.m != 0, st_full.transfers)

                # Restarting a :full checkpoint under :none clears transfers on load
                cfg_restart_none = Erebus.override_config(
                    cfg_restart_sum, Dict("output.transfer_log_mode" => :none)
                )
                st_none, _, _ = Erebus.load_simulation_state(
                    ckpt_full; current_cfg=cfg_restart_none
                )
                @test isempty(st_none.transfers)

                # Additional mode-switch restarts (:summary -> :summary, :summary -> :full, :none -> :summary)
                ckpt_sum = joinpath(tmpdir, "summary", "output_00002.jld2")
                ckpt_none = joinpath(tmpdir, "none", "output_00002.jld2")
                st_s2s, _, _ = Erebus.load_simulation_state(
                    ckpt_sum; current_cfg=cfg_restart_sum
                )
                @test st_s2s.transfers == r_sum.transfers
                st_s2f, _, _ = Erebus.load_simulation_state(
                    ckpt_sum; current_cfg=cfg_restart_full
                )
                @test st_s2f.transfers == r_sum.transfers
                st_n2s, _, _ = Erebus.load_simulation_state(
                    ckpt_none; current_cfg=cfg_restart_sum
                )
                @test isempty(st_n2s.transfers)

                # Legacy checkpoint without transfer_log_mode upgrades to :summary and compacts on load
                legacy_ckpt = joinpath(tmpdir, "legacy_no_mode.jld2")
                raw_full = Erebus.JLD2.load(ckpt_full)
                old_cfg = raw_full["cfg"]
                out_keep = Tuple(
                    fn for fn in fieldnames(OutputConfig) if fn !== :transfer_log_mode
                )
                legacy_output = NamedTuple{out_keep}(
                    Tuple(getfield(old_cfg.output, fn) for fn in out_keep)
                )
                cfg_fnames = fieldnames(SimulationConfig)
                legacy_cfg = NamedTuple{cfg_fnames}(
                    Tuple(
                        fn === :output ? legacy_output : getfield(old_cfg, fn) for
                        fn in cfg_fnames
                    ),
                )
                raw_full["cfg"] = legacy_cfg
                Erebus.JLD2.jldopen(legacy_ckpt, "w") do f
                    for (k, v) in raw_full
                        f[k] = v
                    end
                end
                st_leg, _, cfg_leg = Erebus.load_simulation_state(legacy_ckpt)
                @test cfg_leg.output.transfer_log_mode === :summary
                @test all(r -> r.m == 0, st_leg.transfers)
                @test length(st_leg.transfers) == length(st_sum.transfers)
                @test isapprox(
                    sum(r.dM3 for r in st_leg.transfers),
                    sum(r.dM3 for r in r_full.transfers);
                    rtol=1.0e-12,
                )

                # load_state aliases the two keys for archives storing only "transfer_log"
                alias_path = joinpath(tmpdir, "transfer_log_only.jld2")
                Erebus.JLD2.jldopen(alias_path, "w") do f
                    f["transfer_log"] = TransferRecord[TransferRecord(
                        1, :venting, :H, 1, 0.0, 0.0, 1.0, 2.0
                    )]
                end
                d_alias = load_state(alias_path)
                @test haskey(d_alias, "transfers")
                @test d_alias["transfers"] === d_alias["transfer_log"]
                @test length(d_alias["transfers"]) == 1

                # Equilibrium degassing transfer_log_mode equivalence
                eq_res = Dict{Symbol,Any}()
                for mode in (:full, :summary, :none)
                    eq_res[mode] = simulation_loop(
                        make_mode_cfg(
                            mode,
                            joinpath(tmpdir, "eq_$(mode)");
                            degas_mode=:equilibrium,
                            n_steps=1,
                            venting=false,
                            escape=false,
                            out_mode=:telemetry,
                        ),
                    )
                end
                @test length(eq_res[:full].transfers) >= 10
                @test !isempty(eq_res[:summary].transfers)
                @test length(eq_res[:summary].transfers) <= 4
                @test allunique(
                    (r.step, r.channel, r.element) for r in eq_res[:summary].transfers
                )
                @test all(r -> r.m == 0, eq_res[:summary].transfers)
                @test isempty(eq_res[:none].transfers)
                for el in (:H, :C, :N, :S)
                    f3 = sum(
                        r.dM3 for r in eq_res[:full].transfers if r.element === el; init=0.0
                    )
                    s3 = sum(
                        r.dM3 for r in eq_res[:summary].transfers if r.element === el;
                        init=0.0,
                    )
                    @test isapprox(s3, f3; rtol=1.0e-12, atol=1.0e-12)
                    @test isapprox(
                        getproperty(eq_res[:none].atm.elem, el),
                        getproperty(eq_res[:full].atm.elem, el);
                        rtol=1.0e-12,
                        atol=1.0e-12,
                    )
                end
            end
        end
    end
end
