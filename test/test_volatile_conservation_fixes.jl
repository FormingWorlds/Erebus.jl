using Erebus
using JLD2
using Test

@testset "Coupled Volatile Conservation and Boundary Fixes" begin
    @testset "Cold and carbon-rich C-H-O-N-S gas speciation conservation" begin
        # 1. Cold reduced open-fO2 speciation (T = 273.15 K, 1 bar, IW-3.5)
        P_pa = 1.0e5
        T_cold = 273.15
        zH, zC, zN, zS = 0.30, 0.60, 0.05, 0.05
        sp_cold = Erebus.solve_chnos_speciation(
            P_pa, T_cold, -3.5; z_H=zH, z_C=zC, z_N=zN, z_S=zS, graphite_saturation=false
        )
        nH_atoms =
            2.0 * (sp_cold.p_H2_Pa + sp_cold.p_H2O_Pa + sp_cold.p_H2S_Pa) +
            4.0 * sp_cold.p_CH4_Pa +
            3.0 * sp_cold.p_NH3_Pa
        nC_atoms = sp_cold.p_CO_Pa + sp_cold.p_CO2_Pa + sp_cold.p_CH4_Pa
        nN_atoms = 2.0 * sp_cold.p_N2_Pa + sp_cold.p_NH3_Pa
        nS_atoms = sp_cold.p_H2S_Pa + 2.0 * sp_cold.p_S2_Pa + sp_cold.p_SO2_Pa
        n_tot = nH_atoms + nC_atoms + nN_atoms + nS_atoms
        p_sum =
            sp_cold.p_H2_Pa +
            sp_cold.p_H2O_Pa +
            sp_cold.p_CO_Pa +
            sp_cold.p_CO2_Pa +
            sp_cold.p_CH4_Pa +
            sp_cold.p_N2_Pa +
            sp_cold.p_NH3_Pa +
            sp_cold.p_H2S_Pa +
            sp_cold.p_S2_Pa +
            sp_cold.p_SO2_Pa

        @test isapprox(p_sum, P_pa; rtol=1.0e-10)
        @test isapprox(nH_atoms / n_tot, zH; rtol=1.0e-10)
        @test isapprox(nC_atoms / n_tot, zC; rtol=1.0e-10)
        @test isapprox(nN_atoms / n_tot, zN; rtol=1.0e-10)
        @test isapprox(nS_atoms / n_tot, zS; rtol=1.0e-10)
        # 3-class guards: at 273.15 K and z_H = 0.30, CH4 cannot exceed z_H / 4 of total atoms
        @test 1.0 < sp_cold.p_CH4_Pa < P_pa
        @test 4.0 * sp_cold.p_CH4_Pa <= nH_atoms * (1.0 + 1.0e-11)
        @test 1.0e3 < p_sum < 1.0e6

        # Ultra-reducing H-limited regime (IW-50, z_H = 0.30, z_C = 0.70): tests removal of 1e-30 pH2 floor
        sp_ultra = Erebus.solve_chnos_speciation(
            P_pa,
            273.15,
            -50.0;
            z_H=0.30,
            z_C=0.70,
            z_N=0.0,
            z_S=0.0,
            graphite_saturation=false,
        )
        nH_u = 2.0 * (sp_ultra.p_H2_Pa + sp_ultra.p_H2O_Pa) + 4.0 * sp_ultra.p_CH4_Pa
        nC_u = sp_ultra.p_CO_Pa + sp_ultra.p_CO2_Pa + sp_ultra.p_CH4_Pa
        @test isapprox(nH_u / (nH_u + nC_u), 0.30; rtol=1.0e-10)

        # 2. Closed-system zero-oxygen carbon-rich mixture precipitates graphite instead of deleting C
        elem_zero_O = Erebus.ElementInventory(1.0, 12.0, 0.0, 0.0, 0.0)
        res_zero_O = Erebus.speciate_closed_system(elem_zero_O, 500.0, P_pa)
        el_out_0 = Erebus.to_element_inventory(res_zero_O.species)
        @test hasproperty(res_zero_O, :m_graphite)
        @test isapprox(el_out_0.H, 1.0; rtol=1.0e-12)
        @test isapprox(el_out_0.C + res_zero_O.m_graphite, 12.0; rtol=1.0e-12)
        @test 8.5 < res_zero_O.m_graphite < 9.5

        # 3. Closed-system oxygen-shortfall carbon-rich mixture (T = 273.15 K and 400 K)
        elem_c_rich = Erebus.ElementInventory(1.0e10, 1.0e12, 1.0e10, 1.0e10, 3.0e11)
        for T_eval in (273.15, 400.0)
            res_cr = Erebus.speciate_closed_system(
                elem_c_rich, T_eval, P_pa; handle_excess_O=true
            )
            el_cr = Erebus.to_element_inventory(res_cr.species)
            @test isapprox(el_cr.H, elem_c_rich.H; rtol=1.0e-11)
            @test isapprox(el_cr.C + res_cr.m_graphite, elem_c_rich.C; rtol=1.0e-11)
            @test isapprox(el_cr.N, elem_c_rich.N; rtol=1.0e-11)
            @test isapprox(el_cr.S, elem_c_rich.S; rtol=1.0e-11)
            @test isapprox(el_cr.O + res_cr.excess_O, elem_c_rich.O; rtol=1.0e-10)
            @test 5.0e11 < res_cr.m_graphite < 1.0e12
        end

        # 4. French (1966) CCO graphite ceiling consistency between solve_chnos_speciation and compute_graphite_saturation_fugacity
        gs_1500 = Erebus.compute_graphite_saturation_fugacity(1500.0, -12.0)
        dIW_1500 = -12.0 - Erebus.compute_iron_wustite_fO2(1500.0; delta_IW=0.0)
        sp_gr_1500 = Erebus.solve_chnos_speciation(
            1.0e8,
            1500.0,
            dIW_1500;
            z_H=0.20,
            z_C=0.80,
            z_N=0.0,
            z_S=0.0,
            graphite_saturation=true,
        )
        @test isapprox(
            sp_gr_1500.p_CO2_Pa / sp_gr_1500.p_CO_Pa,
            gs_1500.f_CO2_max_bar / gs_1500.f_CO_max_bar;
            rtol=1.0e-12,
        )

        # 5. Pure C-O (H=N=S=0) and trace-H CCO boundary closed-system conservation
        for H_trace in (0.0, 1.0e3, 1.0e6)
            elem_co = Erebus.ElementInventory(H_trace, 1.0e11, 0.0, 0.0, 1.0e11)
            res_co = Erebus.speciate_closed_system(elem_co, 1000.0, P_pa)
            el_co = Erebus.to_element_inventory(res_co.species)
            @test isapprox(el_co.C + res_co.m_graphite, 1.0e11; rtol=1.0e-10)
            @test isapprox(el_co.O + res_co.excess_O, 1.0e11; rtol=1.0e-10)
            @test 2.0e10 < res_co.m_graphite < 6.0e10
        end

        # Trace-H continuity across H = 0 -> H = 1 kg when uncapped CO would supersaturate graphite (700 K, 1 bar)
        res_h0_700 = Erebus.speciate_closed_system(
            Erebus.ElementInventory(0.0, 1.0e11, 0.0, 0.0, 1.6e11), 700.0, P_pa
        )
        res_h1_700 = Erebus.speciate_closed_system(
            Erebus.ElementInventory(1.0, 1.0e11, 0.0, 0.0, 1.6e11), 700.0, P_pa
        )
        @test isapprox(res_h1_700.m_graphite, res_h0_700.m_graphite; rtol=1.0e-6)
        @test isapprox(res_h1_700.log10_fO2, res_h0_700.log10_fO2; rtol=1.0e-6)
        @test 3.0e10 < res_h1_700.m_graphite < 5.0e10

        # O-rich pure C-O mixture above CCO buffer (zero graphite, exact CO/CO2 split)
        res_co_ox = Erebus.speciate_closed_system(
            Erebus.ElementInventory(0.0, 1.2e11, 0.0, 0.0, 2.4e11), 1200.0, P_pa
        )
        el_co_ox = Erebus.to_element_inventory(res_co_ox.species)
        @test iszero(res_co_ox.m_graphite)
        @test isapprox(el_co_ox.C, 1.2e11; rtol=1.0e-12)
        @test isapprox(el_co_ox.O, 2.4e11; rtol=1.0e-12)

        # 6. Error contracts
        @test_throws DomainError Erebus.speciate_closed_system(elem_zero_O, -10.0, P_pa)
        @test_throws DomainError Erebus.speciate_closed_system(elem_zero_O, 500.0, 0.0)
    end

    @testset "Magma-ocean degassing graphite retention, oxygen shift, and dynamic-flux closure" begin
        cfg = Erebus.override_config(
            default_config(),
            Dict(
                "grid.Nx" => 17,
                "grid.Ny" => 17,
                "melting.active" => true,
                "volatiles.active" => true,
                "volatiles.initial_water_wtpct" => 0.3,
                "volatiles.initial_carbon_ppm" => 5000.0,
                "volatiles.initial_nitrogen_ppm" => 50.0,
                "volatiles.initial_sulfur_ppm" => 500.0,
                "volatiles.fO2_delta_IW" => -3.5,
                "magma_degassing.active" => true,
                "magma_degassing.mode" => :dynamic_flux,
                "magma_degassing.degas_depth_fraction" => 0.50,
                "atmosphere.active" => true,
                "escape.active" => true,
                "disk.enabled" => false,
            ),
        )
        state, coords, ws, _, _ = init_simulation(cfg)
        core = state.markers.core
        vols = state.markers.groups.volatiles
        core.tkm .= 1500.0
        core.Fm .= 0.80
        state.grids.tk1 .= 1500.0
        state.grids.tk2 .= 1500.0
        state.atm.P_surf = 1.0e7
        state.atm.T_surf_eq = 300.0

        Am = marker_area(coords)
        rho_sil = cfg.materials.rhosolidm[1]
        Xfe_b = if haskey(state.markers.groups, :metal)
            state.markers.groups.metal.Xfe_bulk
        else
            nothing
        end

        function total_budgets(st)
            mH = st.atm.elem.H + st.atm.escaped.H
            mC = st.atm.elem.C + st.atm.m_graphite + st.atm.escaped.C
            mN = st.atm.elem.N + st.atm.escaped.N
            mS = st.atm.elem.S + st.atm.escaped.S
            for m in 1:length(st.markers)
                st.markers.core.tm[m] < 3 || continue
                r2 =
                    (st.markers.core.xm[m] - st.accumulators.xcenter)^2 +
                    (st.markers.core.ym[m] - st.accumulators.ycenter)^2
                r2 <= st.accumulators.rplanet^2 || continue
                phi_s = Erebus._marker_silicate_fraction(Xfe_b, m)
                ms3d = rho_sil * phi_s * Am * st.markers.core.w3d_m[m]
                vg = st.markers.groups.volatiles
                mH += (vg.XH2Om[m] * 0.01) * (2.0 * Erebus.M_H / Erebus.M_H2O) * ms3d
                mC += (vg.XCm[m] * 1.0e-6 + vg.X_graphite_m[m]) * ms3d
                mN += (vg.XNm[m] * 1.0e-6) * ms3d
                mS += (vg.XSm[m] * 1.0e-6) * ms3d
            end
            return (; H=mH, C=mC, N=mN, S=mS)
        end

        b0 = total_budgets(state)
        for step in 1:3
            state.timestep = step
            vd = Erebus.vent_and_degas!(state, coords, cfg; Fm_step_start=ws.Fm_step_start)
            if step == 1
                @test vd.degas_rates isa Erebus.ElementInventory
                # Precipitated graphite must be retained on degassing-zone markers
                @test 1.0e-9 < sum(vols.X_graphite_m) < 1.0e2
            end
            Erebus.evolve_atmosphere!(state, coords, cfg; vent_degas_result=vd)
        end
        bf = total_budgets(state)

        @test isapprox(bf.H, b0.H; rtol=1.0e-11)
        @test isapprox(bf.C, b0.C; rtol=1.0e-11)
        @test isapprox(bf.N, b0.N; rtol=1.0e-11)
        @test isapprox(bf.S, b0.S; rtol=1.0e-11)

        # Redox-active graphite storage in nC_graphite_m [mol C / kg silicate]
        cfg_rdx = Erebus.override_config(cfg, Dict("redox.active" => true))
        st_rdx, coords_rdx, ws_rdx, _, _ = init_simulation(cfg_rdx)
        st_rdx.markers.core.tkm .= 1500.0
        st_rdx.markers.core.Fm .= 0.80
        st_rdx.grids.tk1 .= 1500.0
        st_rdx.grids.tk2 .= 1500.0
        st_rdx.atm.P_surf = 1.0e7
        st_rdx.atm.T_surf_eq = 300.0
        st_rdx.markers.groups.redox.deltaIW_m .= -3.5

        c_rdx_0 = sum(
            (
                st_rdx.markers.groups.volatiles.XCm[m] * 1.0e-6 +
                st_rdx.markers.groups.redox.nC_graphite_m[m] * Erebus.M_C
            ) *
            rho_sil *
            Erebus._marker_silicate_fraction(
                if haskey(st_rdx.markers.groups, :metal)
                    st_rdx.markers.groups.metal.Xfe_bulk
                else
                    nothing
                end,
                m,
            ) *
            Am *
            st_rdx.markers.core.w3d_m[m] for
            m in 1:length(st_rdx.markers) if st_rdx.markers.core.tm[m] < 3 &&
                hypot(
                    st_rdx.markers.core.xm[m] - st_rdx.accumulators.xcenter,
                    st_rdx.markers.core.ym[m] - st_rdx.accumulators.ycenter,
                ) <= st_rdx.accumulators.rplanet
        )
        vd_rdx = Erebus.vent_and_degas!(
            st_rdx, coords_rdx, cfg_rdx; Fm_step_start=ws_rdx.Fm_step_start
        )
        Erebus.evolve_atmosphere!(st_rdx, coords_rdx, cfg_rdx; vent_degas_result=vd_rdx)
        nC_gr_sum = sum(st_rdx.markers.groups.redox.nC_graphite_m)
        @test 1.0e-4 < nC_gr_sum < 1.0e4
        c_rdx_f =
            st_rdx.atm.elem.C +
            st_rdx.atm.m_graphite +
            st_rdx.atm.escaped.C +
            sum(
                (
                    st_rdx.markers.groups.volatiles.XCm[m] * 1.0e-6 +
                    st_rdx.markers.groups.redox.nC_graphite_m[m] * Erebus.M_C
                ) *
                rho_sil *
                Erebus._marker_silicate_fraction(
                    if haskey(st_rdx.markers.groups, :metal)
                        st_rdx.markers.groups.metal.Xfe_bulk
                    else
                        nothing
                    end,
                    m,
                ) *
                Am *
                st_rdx.markers.core.w3d_m[m] for
                m in 1:length(st_rdx.markers) if st_rdx.markers.core.tm[m] < 3 &&
                    hypot(
                        st_rdx.markers.core.xm[m] - st_rdx.accumulators.xcenter,
                        st_rdx.markers.core.ym[m] - st_rdx.accumulators.ycenter,
                    ) <= st_rdx.accumulators.rplanet
            )
        @test isapprox(c_rdx_f, c_rdx_0; rtol=1.0e-11)
    end

    @testset "AtmosphereState graphite tracking, JLD2 checkpoint fallback, and escape-only pressure" begin
        # 1. Constructing AtmosphereState from elem and stepping with empty Dict vent_rates keeps elem intact
        @test_throws DomainError Erebus.AtmosphereState(; m_graphite=-1.0)
        Rp = 50.0e3
        Mp = (4.0 / 3.0) * π * Rp^3 * 3000.0
        atm = Erebus.AtmosphereState(;
            elem=Erebus.ElementInventory(1.0e13, 5.0e13, 2.0e12, 1.0e13, 2.0e14),
            T_surf_eq=1200.0,
        )
        cfg_a = AtmosphereConfig(; active=true, crossover_active=true)
        Erebus.evolve_coupled_atmosphere_step!(
            atm,
            Dict{Symbol,Float64}(),
            1000.0 * Erebus.SECONDS_PER_YEAR,
            Mp,
            Rp,
            250.0,
            cfg_a;
            T_int=300.0,
            T_exobase=500.0,
            R_exobase=Rp,
            escape_active=true,
        )
        @test isapprox(atm.elem.H + atm.escaped.H, 1.0e13; rtol=1.0e-11)
        @test isapprox(atm.elem.C + atm.m_graphite + atm.escaped.C, 5.0e13; rtol=1.0e-11)

        # 2. Solid m_graphite must not contribute to gas surface pressure P_surf
        atm.m_graphite = 1.0e16
        Erebus.evolve_coupled_atmosphere_step!(
            atm,
            Erebus.ElementInventory(),
            10.0,
            Mp,
            Rp,
            1200.0,
            cfg_a;
            T_int=1200.0,
            escape_active=false,
        )
        g_s = Erebus.GRAVITATIONAL_CONSTANT * Mp / (Rp^2)
        P_gas_only = Erebus.total_mass(atm.species) * g_s / (4.0 * π * Rp^2)
        @test isapprox(atm.P_surf, P_gas_only; rtol=1.0e-10)
        @test 1.0e4 <
            abs(
                atm.P_surf -
                (Erebus.total_mass(atm.species) + 1.0e16) * g_s / (4.0 * π * Rp^2),
            ) <
            1.0e12

        # 3. JLD2 checkpoint round-trip for nonzero m_graphite and flat-key reconstruction
        mktempdir() do dir
            cfg = Erebus.override_config(
                default_config(),
                Dict("grid.Nx" => 17, "grid.Ny" => 17, "atmosphere.active" => true),
            )
            st, coords, _, _, _ = init_simulation(cfg)
            st.atm = Erebus.AtmosphereState(;
                M_atm=Dict(:H2O => 2.5e14, :CO2 => 1.2e14),
                M_escaped=Dict(:H2 => 3.0e12),
                P_surf=4.2e5,
                T_surf_eq=650.0,
                tau_LW=3.5,
                dO_buffer=1.5e11,
                m_graphite=8.4e13,
            )
            p_new = Erebus.save_state(joinpath(dir, "new_ckpt.jld2"), st, coords, cfg)
            loaded_new, _, _ = Erebus.load_simulation_state(p_new)
            @test loaded_new.atm isa Erebus.AtmosphereState
            @test isapprox(loaded_new.atm.M_atm[:H2O], 2.5e14; rtol=1.0e-12)
            @test isapprox(loaded_new.atm.m_graphite, 8.4e13; rtol=1.0e-12)

            # Reconstruct from flat atm_* keys when atm_state is not an AtmosphereState instance
            raw = JLD2.load(p_new)
            raw["atm_state"] = (; flat_key_fallback=true)
            delete!(raw, "atm_m_graphite")
            p_flat = joinpath(dir, "flat_ckpt.jld2")
            JLD2.save(p_flat, raw)

            loaded_flat, _, _ = Erebus.load_simulation_state(p_flat)
            @test loaded_flat.atm isa Erebus.AtmosphereState
            @test isapprox(loaded_flat.atm.M_atm[:H2O], 2.5e14; rtol=1.0e-12)
            @test isapprox(loaded_flat.atm.M_atm[:CO2], 1.2e14; rtol=1.0e-12)
            @test isapprox(loaded_flat.atm.dO_buffer, 1.5e11; rtol=1.0e-12)
            @test iszero(loaded_flat.atm.m_graphite)
        end

        # 4. Escape-only mode (atmosphere.active = false, escape.active = true) excludes solid :C_graphite from M_atm_total
        cfg_esc_only = Erebus.override_config(
            default_config(),
            Dict(
                "grid.Nx" => 17,
                "grid.Ny" => 17,
                "volatiles.active" => true,
                "volatiles.speciation_active" => true,
                "volatiles.fO2_delta_IW" => -6.5,
                "retention.active" => true,
                "retention.venting_drainage_active" => true,
                "atmosphere.active" => false,
                "escape.active" => true,
                "escape.multi_species" => true,
                "disk.enabled" => false,
            ),
        )
        st_eo, coords_eo, _, _, _ = init_simulation(cfg_esc_only)
        st_eo.dt = 100.0
        vv_eo = (;
            M_vent_H2O_3d=1.0e8, M_vent_C_3d=1.0e13, M_vent_N_3d=0.0, M_vent_S_3d=0.0
        )
        Erebus.evolve_atmosphere!(
            st_eo,
            coords_eo,
            cfg_esc_only;
            vent_degas_result=(;
                delta_m_vent_3d=0.0, vented_vols=vv_eo, degas_rates=nothing
            ),
        )
        m_gr_eo = get(st_eo.accumulators.M_atm_species, :C_graphite, 0.0)
        m_gas_eo = sum(
            v for (k, v) in st_eo.accumulators.M_atm_species if k !== :C_graphite; init=0.0
        )
        @test 5.0e12 < m_gr_eo <= 1.0e13
        @test isapprox(st_eo.accumulators.M_atm_total, m_gas_eo; rtol=1.0e-12)
        @test st_eo.accumulators.M_atm_total < 1.0e-2 * m_gr_eo

        # 5. equilibrate_atmospheric_speciation! re-equilibrates stored m_graphite with added O,
        # while species-mode AtmosphereState with nonzero M_atm stays in species mode even if m_graphite > 0
        atm_eq_gr = Erebus.AtmosphereState(;
            elem=Erebus.ElementInventory(0.0, 2.0e11, 0.0, 0.0, 7.0e11), m_graphite=1.0e11
        )
        Erebus.equilibrate_atmospheric_speciation!(atm_eq_gr, 1200.0, 1.0e5)
        @test iszero(atm_eq_gr.m_graphite)
        @test isapprox(atm_eq_gr.elem.C, 3.0e11; rtol=1.0e-12)
        @test isapprox(atm_eq_gr.elem.O, 7.0e11; rtol=1.0e-12)

        atm_sp_mode = Erebus.AtmosphereState(;
            M_atm=Dict(:H2O => 1.0e14, :CO2 => 2.0e14), m_graphite=5.0e11
        )
        Erebus.evolve_coupled_atmosphere_step!(
            atm_sp_mode,
            Dict(:N2 => 1.0e9),
            10.0,
            Mp,
            Rp,
            300.0,
            AtmosphereConfig(; active=true);
            escape_active=false,
        )
        @test isapprox(atm_sp_mode.M_atm[:H2O], 1.0e14; rtol=1.0e-12)
        @test isapprox(atm_sp_mode.M_atm[:CO2], 2.0e14; rtol=1.0e-12)
        @test isapprox(atm_sp_mode.M_atm[:N2], 1.0e10; rtol=1.0e-12)
        @test isapprox(atm_sp_mode.m_graphite, 5.0e11; rtol=1.0e-12)
    end

    @testset "Non-speciated surface venting H-S stoichiometry and drainage accumulators" begin
        cfg_ns = Erebus.override_config(
            default_config(),
            Dict(
                "grid.Nx" => 17,
                "grid.Ny" => 17,
                "volatiles.active" => true,
                "volatiles.speciation_active" => false,
                "venting.active" => true,
                "retention.active" => true,
                "retention.venting_drainage_active" => true,
            ),
        )
        dt_s = 1000.0
        vv = (;
            M_vent_H2O_3d=2.0e11, M_vent_C_3d=5.0e10, M_vent_N_3d=1.0e10, M_vent_S_3d=3.0e11
        )
        rates = Erebus.compute_surface_venting_rates(
            cfg_ns,
            1.0e11,
            vv,
            dt_s,
            100.0,
            400.0,
            nothing,
            0,
            Int[],
            Float64[],
            Float64[],
            50.0e3,
        )
        el_vent = Erebus.to_element_inventory(Erebus.SpeciesInventory(rates)) * dt_s
        mH_in = (1.0e11 + 2.0e11) * (2.0 * Erebus.M_H / Erebus.M_H2O)
        @test isapprox(el_vent.H, mH_in; rtol=1.0e-12)
        @test isapprox(el_vent.C, vv.M_vent_C_3d; rtol=1.0e-12)
        @test isapprox(el_vent.N, vv.M_vent_N_3d; rtol=1.0e-12)
        @test isapprox(el_vent.S, vv.M_vent_S_3d; rtol=1.0e-12)

        # Non-speciated venting with venting.species = :CO2 must not credit pore fluid as water O in dO_buffer
        cfg_ns_co2 = Erebus.override_config(cfg_ns, Dict("venting.species" => :CO2))
        step_co2 = Erebus._compute_surface_venting_step(
            cfg_ns_co2,
            1.0e11,
            nothing,
            dt_s,
            100.0,
            400.0,
            nothing,
            0,
            Int[],
            Float64[];
            ym=Float64[],
            rplanet_val=50.0e3,
        )
        @test iszero(step_co2.dO_buffer)
        @test isapprox(step_co2.rates[:CO2] * dt_s, 1.0e11; rtol=1.0e-12)

        # H-exhausted case (zero H2O, nonzero S): all S must route to S2 with zero spurious H2S
        vv_dry = (; M_vent_H2O_3d=0.0, M_vent_C_3d=0.0, M_vent_N_3d=0.0, M_vent_S_3d=4.0e10)
        rates_dry = Erebus.compute_surface_venting_rates(
            cfg_ns,
            0.0,
            vv_dry,
            dt_s,
            100.0,
            400.0,
            nothing,
            0,
            Int[],
            Float64[],
            Float64[],
            50.0e3,
        )
        @test iszero(get(rates_dry, :H2S, 0.0))
        @test isapprox(get(rates_dry, :S2, 0.0) * dt_s, 4.0e10; rtol=1.0e-12)

        # Drainage accumulator and direct retention venting when S_vent_grid > 0
        st_dr, coords_dr, ws_dr, _, _ = init_simulation(cfg_ns)
        st_dr.markers.core.tkm .= 1200.0
        st_dr.markers.groups.volatiles.XCm .= 5000.0
        st_dr.grids.S_vent_grid .= 1.0e-5
        vd_dr = Erebus.vent_and_degas!(
            st_dr, coords_dr, cfg_ns; Fm_step_start=ws_dr.Fm_step_start
        )
        @test vd_dr.vented_vols isa NamedTuple
        @test 1.0e8 < vd_dr.vented_vols.M_vent_C_3d < 1.0e20
        @test isapprox(
            st_dr.accumulators.M_vent_C_total, vd_dr.vented_vols.M_vent_C_3d; rtol=1.0e-12
        )
    end

    @testset "Metal-silicate partitioning dry reference silicate density" begin
        cfg_mp_base = Erebus.override_config(
            default_config(),
            Dict(
                "grid.Nx" => 17,
                "grid.Ny" => 17,
                "melting.active" => true,
                "volatiles.active" => true,
                "volatiles.initial_water_wtpct" => 0.8,
                "volatiles.initial_carbon_ppm" => 2000.0,
                "volatiles.initial_nitrogen_ppm" => 50.0,
                "volatiles.initial_sulfur_ppm" => 5000.0,
                "metal_partition.active" => true,
                "coreformation.Xfe_bulk" => 0.20,
            ),
        )
        mat_distinct = Erebus.MaterialConfig(;
            rhosolidm=Erebus.SVector{3,Float64}(3500.0, 2500.0, 1.0)
        )
        cfg_mp = SimulationConfig(
            (
                fn === :materials ? mat_distinct : getfield(cfg_mp_base, fn) for
                fn in fieldnames(SimulationConfig)
            )...,
        )
        st_mp, coords_mp, ws_mp, _, _ = init_simulation(cfg_mp)
        for m in 1:length(st_mp.markers)
            if st_mp.markers.core.tm[m] == 1
                st_mp.markers.core.tm[m] = 2
            end
        end
        st_mp.markers.core.tkm .= 1850.0
        Am = marker_area(coords_mp)
        rho_sil = cfg_mp.materials.rhosolidm[1]
        rho_met = cfg_mp.coreformation.rho_metal
        rho_fl = cfg_mp.materials.rhofluidm[2]
        phi_start = copy(st_mp.markers.core.phim)

        # The volume of the solid of a marker stays the same, and the pores add to it
        function part_totals(st)
            H_t, C_t, N_t, S_t = 0.0, 0.0, 0.0, 0.0
            vg = st.markers.groups.volatiles
            mg = st.markers.groups.metal
            for m in 1:length(st.markers)
                st.markers.core.tm[m] <= 2 || continue
                r2 =
                    (st.markers.core.xm[m] - st.accumulators.xcenter)^2 +
                    (st.markers.core.ym[m] - st.accumulators.ycenter)^2
                r2 <= st.accumulators.rplanet^2 || continue
                w = (1.0 - phi_start[m]) * Am * st.markers.core.w3d_m[m]
                ms = rho_sil * (1.0 - mg.Xfe_bulk[m]) * w
                mm = rho_met * mg.Xfe_bulk[m] * w
                phi = st.markers.core.phim[m]
                mpore = rho_fl * phi / (1.0 - phi) * w
                H_t +=
                    (vg.XH2Om[m] * 0.01 + mpore / max(ms, 1.0e-30)) *
                    (2.0 * Erebus.M_H / Erebus.M_H2O) *
                    ms + (mg.Xfe_H_m[m] * 1.0e-6) * mm
                C_t += (vg.XCm[m] * 1.0e-6) * ms + (mg.Xfe_C_m[m] * 1.0e-6) * mm
                N_t += (vg.XNm[m] * 1.0e-6) * ms + (mg.Xfe_N_m[m] * 1.0e-6) * mm
                S_t += (vg.XSm[m] * 1.0e-6) * ms + (mg.Xfe_S_m[m] * 1.0e-6) * mm
            end
            return (; H=H_t, C=C_t, N=N_t, S=S_t)
        end

        p0 = part_totals(st_mp)
        interpolate_markers_to_grid!(
            st_mp,
            coords_mp,
            cfg_mp;
            p2m_workspace=ws_mp.p2m,
            thread_buffers=ws_mp.thread_buffers,
            interp_arrays=ws_mp.interp_arrays,
        )
        p1 = part_totals(st_mp)

        @test 100.0 < maximum(st_mp.markers.groups.metal.Xfe_C_m) < 1.0e6
        @test isapprox(p1.H, p0.H; rtol=1.0e-12)
        @test isapprox(p1.C, p0.C; rtol=1.0e-12)
        @test isapprox(p1.N, p0.N; rtol=1.0e-12)
        @test isapprox(p1.S, p0.S; rtol=1.0e-12)
    end

    @testset "Metal segregation 2-D silicate counterflow, sub-cell contrast, titer reset, and retry snapshot" begin
        cfg_seg = Erebus.override_config(
            default_config(),
            Dict(
                "grid.Nx" => 17,
                "grid.Ny" => 17,
                "melting.active" => true,
                "volatiles.active" => true,
                "magma_degassing.active" => true,
                "metal_partition.active" => true,
                "coreformation.percolation_active" => true,
                "coreformation.settling_active" => true,
                "coreformation.Xfe_bulk" => 0.20,
            ),
        )
        st_s, coords_s, ws_s, _, _ = init_simulation(cfg_seg)
        core = st_s.markers.core
        vg = st_s.markers.groups.volatiles
        mg = st_s.markers.groups.metal
        xc, yc, rp = st_s.accumulators.xcenter,
        st_s.accumulators.ycenter,
        st_s.accumulators.rplanet

        # Radially stratified temperature & volatile distribution + sub-cell marker contrast (odd vs even index)
        for m in 1:length(st_s.markers)
            core.tm[m] < 3 || continue
            r_norm = hypot(core.xm[m] - xc, core.ym[m] - yc) / rp
            r_norm <= 1.0 || continue
            core.tkm[m] = 1900.0 - 800.0 * r_norm^2
            contrast = isodd(m) ? 1.25 : 0.75
            vg.XH2Om[m] = (0.1 + 0.8 * r_norm) * contrast
            vg.XCm[m] = (100.0 + 3000.0 * r_norm) * contrast
            vg.XNm[m] = (5.0 + 80.0 * r_norm) * contrast
            vg.XSm[m] = (200.0 + 4000.0 * r_norm) * contrast
            vg.X_graphite_m[m] = 1.0e-4 * r_norm * contrast
        end
        st_s.dt = 2000.0 * Erebus.SECONDS_PER_YEAR
        Erebus.prepare_step_ambient!(st_s, coords_s, cfg_seg, ws_s)
        Erebus.radiogenic_heating!(st_s, coords_s, cfg_seg)
        Erebus.snapshot_radiogenic_step_start!(ws_s, st_s, cfg_seg)
        interpolate_markers_to_grid!(
            st_s,
            coords_s,
            cfg_seg;
            p2m_workspace=ws_s.p2m,
            thread_buffers=ws_s.thread_buffers,
            interp_arrays=ws_s.interp_arrays,
            rock_sums=ws_s.rock_sums,
        )
        Erebus.solve_gravity!(
            st_s, coords_s, cfg_seg; F_grav=ws_s.F_grav, RP=ws_s.RP, SP=ws_s.SP
        )
        Erebus.apply_surface_radiation!(st_s, coords_s, cfg_seg)
        st_s.grids.ETAP .= 1.0e18
        st_s.grids.ETAPHI .= 1.0e20
        Erebus.snapshot_step_start_inventories!(ws_s, st_s, cfg_seg)

        rho_sil = cfg_seg.materials.rhosolidm[1]
        rho_met = cfg_seg.coreformation.rho_metal
        function seg_totals(st)
            H_t, C_t, N_t, S_t = 0.0, 0.0, 0.0, 0.0
            v = st.markers.groups.volatiles
            mt = st.markers.groups.metal
            for m in 1:length(st.markers)
                st.markers.core.tm[m] < 3 || continue
                hypot(st.markers.core.xm[m] - xc, st.markers.core.ym[m] - yc) <= rp ||
                    continue
                # Volume of the dry solid
                w =
                    st.markers.core.n_rock_m[m] * Erebus.VDˢ + st.markers.core.v_metal_m[m]
                ms = rho_sil * (1.0 - mt.Xfe_bulk[m]) * w
                mm = rho_met * mt.Xfe_bulk[m] * w
                H_t +=
                    (v.XH2Om[m] * 0.01) * (2.0 * Erebus.M_H / Erebus.M_H2O) * ms +
                    (mt.Xfe_H_m[m] * 1.0e-6) * mm
                C_t +=
                    (v.XCm[m] * 1.0e-6 + v.X_graphite_m[m]) * ms +
                    (mt.Xfe_C_m[m] * 1.0e-6) * mm
                N_t += (v.XNm[m] * 1.0e-6) * ms + (mt.Xfe_N_m[m] * 1.0e-6) * mm
                S_t += (v.XSm[m] * 1.0e-6) * ms + (mt.Xfe_S_m[m] * 1.0e-6) * mm
            end
            return (; H=H_t, C=C_t, N=N_t, S=S_t)
        end

        s0 = seg_totals(st_s)
        Erebus.solve_thermal_energy!(st_s, coords_s, cfg_seg, ws_s; titer=1)
        s1 = seg_totals(st_s)
        XCm_after_titer1 = copy(vg.XCm)

        # Second outer iteration (titer = 2) must reset to step-start rather than compounding silicate counterflow
        Erebus.solve_thermal_energy!(st_s, coords_s, cfg_seg, ws_s; titer=2)
        s2 = seg_totals(st_s)

        @test isapprox(s1.H, s0.H; rtol=1.0e-12)
        @test isapprox(s1.C, s0.C; rtol=1.0e-12)
        @test isapprox(s1.N, s0.N; rtol=1.0e-12)
        @test isapprox(s1.S, s0.S; rtol=1.0e-12)
        @test isapprox(vg.XCm, XCm_after_titer1; rtol=1.0e-13)

        # Retry snapshot must preserve and restore max_v_seg_prev
        st_s.accumulators.max_v_seg_prev = 1.23e-4
        snap = Erebus.snapshot_step_state(st_s, coords_s, ws_s)
        st_s.accumulators.max_v_seg_prev = 9.87e-2
        Erebus.restore_step_state!(st_s, Ref(coords_s), ws_s, snap)
        @test isapprox(st_s.accumulators.max_v_seg_prev, 1.23e-4; rtol=1.0e-15)

        # Directional counterflow check: metal settling from volatile-poor upper shell (0.1 wt%) into
        # volatile-rich lower shell (2.0 wt%) enriches the upper shell while cold crust stays invariant.
        st_dir, coords_dir, ws_dir, _, _ = init_simulation(cfg_seg)
        c_d = st_dir.markers.core
        v_d = st_dir.markers.groups.volatiles
        m_d = st_dir.markers.groups.metal
        for m in 1:length(st_dir.markers)
            c_d.tm[m] < 3 || continue
            rn = hypot(c_d.xm[m] - xc, c_d.ym[m] - yc) / rp
            rn <= 1.0 || continue
            if rn < 0.35
                c_d.tkm[m] = 1850.0
                c_d.Fm[m] = 0.80
                m_d.Xfe_bulk[m] = 0.05
                m_d.Xfem[m] = 0.05
                v_d.XH2Om[m] = 2.0
            elseif rn <= 0.65
                c_d.tkm[m] = 1850.0
                c_d.Fm[m] = 0.80
                m_d.Xfe_bulk[m] = 0.45
                m_d.Xfem[m] = 0.45
                v_d.XH2Om[m] = 0.10
            else
                c_d.tkm[m] = 350.0
                c_d.Fm[m] = 0.0
                m_d.Xfe_bulk[m] = 0.20
                m_d.Xfem[m] = 0.0
                v_d.XH2Om[m] = 0.77
            end
        end
        Erebus.solve_gravity!(
            st_dir, coords_dir, cfg_seg; F_grav=ws_dir.F_grav, RP=ws_dir.RP, SP=ws_dir.SP
        )
        outer_idx = [
            m for m in 1:length(st_dir.markers) if
            c_d.tm[m] < 3 && 0.88 < hypot(c_d.xm[m] - xc, c_d.ym[m] - yc) / rp < 0.98
        ]
        upper_idx = [
            m for m in 1:length(st_dir.markers) if
            c_d.tm[m] < 3 && 0.40 < hypot(c_d.xm[m] - xc, c_d.ym[m] - yc) / rp < 0.60
        ]
        outer_before = copy(v_d.XH2Om[outer_idx])
        Erebus.apply_metal_segregation!(
            c_d.xm,
            c_d.ym,
            c_d.tm,
            c_d.tkm,
            c_d.phim,
            m_d.Xfe_bulk,
            m_d.Xfem,
            length(st_dir.markers),
            500.0 * Erebus.SECONDS_PER_YEAR,
            cfg_seg.coreformation;
            coords=coords_dir,
            xcenter=xc,
            ycenter=yc,
            rplanet=rp,
            gx=st_dir.grids.gx,
            gy=st_dir.grids.gy,
            Fm=c_d.Fm,
            XH2Om=v_d.XH2Om,
            spherical_metric=true,
            w3d_m=c_d.w3d_m,
            workspace=ws_dir.metal_segregation,
        )
        upper_mean = sum(v_d.XH2Om[upper_idx]) / length(upper_idx)
        @test 0.35 < upper_mean < 2.0
        @test 0.10 <= minimum(v_d.XH2Om[upper_idx]) <= maximum(v_d.XH2Om) <= 2.0
        @test isapprox(v_d.XH2Om[outer_idx], outer_before; rtol=1.0e-14)
    end

    @testset "Equilibrium magma-ocean degassing depth cut and graphite separation" begin
        cfg_eq = Erebus.override_config(
            default_config(),
            Dict(
                "grid.Nx" => 17,
                "grid.Ny" => 17,
                "melting.active" => true,
                "volatiles.active" => true,
                "volatiles.fO2_delta_IW" => -6.5,
                "magma_degassing.active" => true,
                "magma_degassing.mode" => :equilibrium,
                "magma_degassing.degas_depth_fraction" => 0.80,
                "atmosphere.active" => true,
            ),
        )
        st_eq, coords_eq, ws_eq, _, _ = init_simulation(cfg_eq)
        core = st_eq.markers.core
        vg = st_eq.markers.groups.volatiles
        core.tkm .= 1500.0
        core.Fm .= 0.60
        vg.XH2Om .= 0.02
        vg.XCm .= 25_000.0
        vg.XNm .= 50.0
        vg.XSm .= 500.0

        xc, yc, rp = st_eq.accumulators.xcenter,
        st_eq.accumulators.ycenter,
        st_eq.accumulators.rplanet
        Am_eq = marker_area(coords_eq)
        rho_sil_eq = cfg_eq.materials.rhosolidm[1]
        mO_water_0 = sum(
            (vg.XH2Om[m] * 0.01) *
            (Erebus.M_O / Erebus.M_H2O) *
            rho_sil_eq *
            Am_eq *
            core.w3d_m[m] for m in 1:length(st_eq.markers) if
            core.tm[m] < 3 && hypot(core.xm[m] - xc, core.ym[m] - yc) <= rp
        )
        deep_idx = findfirst(
            m -> core.tm[m] < 3 && hypot(core.xm[m] - xc, core.ym[m] - yc) < 0.40 * rp,
            1:length(st_eq.markers),
        )
        shallow_idx = findfirst(
            m ->
                core.tm[m] < 3 &&
                0.85 * rp < hypot(core.xm[m] - xc, core.ym[m] - yc) < 0.98 * rp,
            1:length(st_eq.markers),
        )
        @test deep_idx isa Int && shallow_idx isa Int

        vd_eq = Erebus.vent_and_degas!(
            st_eq, coords_eq, cfg_eq; Fm_step_start=ws_eq.Fm_step_start
        )
        @test vd_eq.degas_rates isa AbstractDict
        # Deep marker inside r < 0.80 * R_p must not degas
        @test isapprox(vg.XH2Om[deep_idx], 0.02; rtol=1.0e-14)
        @test isapprox(vg.XCm[deep_idx], 25_000.0; rtol=1.0e-14)
        # Shallow marker in degassing zone must degas and store precipitated graphite separately
        @test 0.0 <= vg.XH2Om[shallow_idx] < 0.019
        @test 1.0e-8 < vg.X_graphite_m[shallow_idx] < 1.0e-1

        # Evolve atmosphere and verify equilibrium-mode oxygen buffer closure across melt + gas + dO_buffer
        Erebus.evolve_atmosphere!(st_eq, coords_eq, cfg_eq; vent_degas_result=vd_eq)
        mO_water_1 = sum(
            (vg.XH2Om[m] * 0.01) *
            (Erebus.M_O / Erebus.M_H2O) *
            rho_sil_eq *
            Am_eq *
            core.w3d_m[m] for m in 1:length(st_eq.markers) if
            core.tm[m] < 3 && hypot(core.xm[m] - xc, core.ym[m] - yc) <= rp
        )
        mO_gas_1 = Erebus.to_element_inventory(Erebus.SpeciesInventory(st_eq.atm.M_atm)).O
        @test isapprox(
            mO_water_1 + mO_gas_1 + st_eq.atm.dO_buffer, mO_water_0; rtol=1.0e-10
        )
    end

    @testset "EscapeConfig radius-mass cubic coupling in load_config and override_config" begin
        def_cfg = default_config()
        expected_M20 = def_cfg.escape.M_planet * (20_000.0 / 50_000.0)^3

        mktempdir() do dir
            toml_p = joinpath(dir, "small_body.toml")
            write(
                toml_p,
                """
                [geometry]
                rplanet = 20000.0
                rcrust = 18000.0

                [escape]
                active = true
                """,
            )
            cfg_l = load_config(toml_p)
            @test isapprox(cfg_l.escape.R_planet, 20_000.0; rtol=1.0e-12)
            @test isapprox(cfg_l.escape.R_exobase, 20_000.0; rtol=1.0e-12)
            @test isapprox(cfg_l.escape.M_planet, expected_M20; rtol=1.0e-12)
        end

        cfg_ov = Erebus.override_config(
            def_cfg,
            Dict(
                "geometry.rplanet" => 20_000.0,
                "geometry.rcrust" => 18_000.0,
                "escape.active" => true,
            ),
        )
        @test isapprox(cfg_ov.escape.R_planet, 20_000.0; rtol=1.0e-12)
        @test isapprox(cfg_ov.escape.R_exobase, 20_000.0; rtol=1.0e-12)
        @test isapprox(cfg_ov.escape.M_planet, expected_M20; rtol=1.0e-12)

        # Explicit escape.R_planet keeps escape.M_planet on the same body density, and custom R_exobase / M_planet persist
        cfg_exp_r = Erebus.override_config(
            def_cfg,
            Dict(
                "geometry.rplanet" => 20_000.0,
                "geometry.rcrust" => 18_000.0,
                "escape.R_planet" => 50_000.0,
            ),
        )
        @test isapprox(cfg_exp_r.escape.R_planet, 50_000.0; rtol=1.0e-12)
        @test isapprox(cfg_exp_r.escape.R_exobase, 50_000.0; rtol=1.0e-12)
        @test isapprox(cfg_exp_r.escape.M_planet, def_cfg.escape.M_planet; rtol=1.0e-12)

        cfg_cust_exo = Erebus.override_config(def_cfg, Dict("escape.R_exobase" => 80_000.0))
        cfg_cust_exo2 = Erebus.override_config(
            cfg_cust_exo,
            Dict("geometry.rplanet" => 20_000.0, "geometry.rcrust" => 18_000.0),
        )
        @test isapprox(cfg_cust_exo2.escape.R_exobase, 80_000.0; rtol=1.0e-12)

        cfg_cust_m = Erebus.override_config(def_cfg, Dict("escape.M_planet" => 5.0e20))
        cfg_cust_m2 = Erebus.override_config(
            cfg_cust_m, Dict("geometry.rplanet" => 20_000.0, "geometry.rcrust" => 18_000.0)
        )
        @test isapprox(cfg_cust_m2.escape.M_planet, 5.0e20; rtol=1.0e-12)
    end

    @testset "Continuous triple-point cold-trap venting pressure ceiling" begin
        p_170 = compute_venting_pressure(170.0, 10.0)
        p_250 = compute_venting_pressure(250.0, 10.0)
        p_t0_lo = compute_venting_pressure(273.159, 10.0)
        p_t0_hi = compute_venting_pressure(273.161, 10.0)
        p_400 = compute_venting_pressure(400.0, 10.0)
        p_700 = compute_venting_pressure(700.0, 10.0)

        # Continuity across triple point and monotone cold-trap ceiling at 611.66 Pa
        @test isapprox(p_170, 10.0; rtol=1.0e-6)
        @test p_250 > p_170
        @test isapprox(p_t0_lo, p_t0_hi; rtol=1.0e-3)
        @test isapprox(p_400, 611.66; rtol=1.0e-10)
        @test isapprox(p_700, 611.66; rtol=1.0e-10)
        # 3-class discrimination against liquid-water 22 MPa boiling curve and discontinuous 10 Pa drop
        @test 2.0e7 < abs(p_700 - 22.064e6) < 3.0e7
        @test 500.0 < p_400 < 700.0
        # High ambient pressure (> 611.66 Pa) still governs P_vent
        @test isapprox(compute_venting_pressure(400.0, 5.0e4), 5.0e4; rtol=1.0e-12)
        # Species-specific CO2 and S2 triple-point ceilings and C^0 continuity across T_triple
        @test isapprox(
            compute_venting_pressure(300.0, 10.0; species=:CO2), 5.18e5; rtol=1.0e-10
        )
        p_s2_lo = compute_venting_pressure(388.359, 1.0e-4; species=:S2)
        p_s2_hi = compute_venting_pressure(388.361, 1.0e-4; species=:S2)
        p_s2_700 = compute_venting_pressure(700.0, 1.0e-4; species=:S2)
        @test isapprox(p_s2_lo, p_s2_hi; rtol=1.0e-3)
        @test isapprox(p_s2_700, p_s2_hi; rtol=1.0e-12)
        @test 0.1 < p_s2_700 < 1.0
        @test_throws DomainError compute_venting_pressure(-5.0, 10.0)
        @test_throws DomainError compute_venting_pressure(300.0, -1.0)
    end
end
