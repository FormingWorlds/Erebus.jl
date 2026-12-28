using Test
using Erebus
using Erebus.Config
using Erebus.Physics
using Erebus.Particles
using Erebus.Numerics
using Erebus.Simulation
using LinearAlgebra
using StaticArrays
using TOML
using JLD2
using Random

@testset "Metal-Silicate Volatile Partitioning & Core Segregation Transport" begin
    @testset "MetalPartitionConfig Schema & Defaults" begin
        cfg_def = MetalPartitionConfig()
        @test !cfg_def.active
        @test cfg_def.model_carbon === :li2016
        @test cfg_def.model_nitrogen === :shi2022
        @test cfg_def.model_hydrogen === :tagawa2021
        @test cfg_def.model_sulfur === :boujibar2014
        @test isapprox(cfg_def.D_H_const, 0.5; atol=1.0e-12)
        @test isapprox(cfg_def.D_C_const, 500.0; atol=1.0e-12)
        @test isapprox(cfg_def.D_N_const, 20.0; atol=1.0e-12)
        @test isapprox(cfg_def.D_S_const, 200.0; atol=1.0e-12)
        @test isapprox(cfg_def.silicate_nbot, 2.2; atol=1.0e-12)
        @test isapprox(cfg_def.alloy_ni_wt, 0.05; atol=1.0e-12)
        @test !cfg_def.non_henrian_carbon
        @test cfg_def.dynamic_saturation_caps
        @test isapprox(cfg_def.equilibration_rate, 1.0; atol=1.0e-12)
        @test cfg_def.dynamic_sulfur_density
        @test isapprox(cfg_def.D_min, 1.0e-4; atol=1.0e-12)
        @test isapprox(cfg_def.D_max, 1.0e5; atol=1.0e-12)
        @test isapprox(cfg_def.initial_metal_h_ppm, 0.0; atol=1.0e-12)
        @test isapprox(cfg_def.initial_metal_c_ppm, 0.0; atol=1.0e-12)
        @test isapprox(cfg_def.initial_metal_n_ppm, 0.0; atol=1.0e-12)
        @test isapprox(cfg_def.initial_metal_s_ppm, 0.0; atol=1.0e-12)
        @test isapprox(cfg_def.core_radius_fraction, 0.5; atol=1.0e-12)
        @test isapprox(cfg_def.phi_core_threshold, 0.40; atol=1.0e-12)

        # SimulationConfig inclusion
        sim_cfg = SimulationConfig()
        @test sim_cfg.metal_partition isa MetalPartitionConfig
        @test !sim_cfg.metal_partition.active
    end

    @testset "MetalPartitionConfig Parameter Validation" begin
        # Active requires volatiles.active
        @test_throws ArgumentError validate_config(
            SimulationConfig(;
                volatiles=VolatilesConfig(; active=false),
                metal_partition=MetalPartitionConfig(; active=true),
            ),
        )

        # Valid active configuration
        valid_cfg = SimulationConfig(;
            volatiles=VolatilesConfig(; active=true),
            metal_partition=MetalPartitionConfig(; active=true),
        )
        @test validate_config(valid_cfg) === nothing

        # Invalid D_min
        @test_throws ArgumentError validate_config(
            SimulationConfig(; metal_partition=MetalPartitionConfig(; D_min=-1.0))
        )
        @test_throws ArgumentError validate_config(
            SimulationConfig(; metal_partition=MetalPartitionConfig(; D_min=0.0))
        )

        # Invalid D_max (< D_min)
        @test_throws ArgumentError validate_config(
            SimulationConfig(;
                metal_partition=MetalPartitionConfig(; D_min=10.0, D_max=5.0)
            ),
        )

        # Invalid equilibration_rate
        @test_throws ArgumentError validate_config(
            SimulationConfig(;
                metal_partition=MetalPartitionConfig(; equilibration_rate=-0.1)
            ),
        )
        @test_throws ArgumentError validate_config(
            SimulationConfig(;
                metal_partition=MetalPartitionConfig(; equilibration_rate=1.5)
            ),
        )

        # Invalid core thresholds
        @test_throws ArgumentError validate_config(
            SimulationConfig(;
                metal_partition=MetalPartitionConfig(; core_radius_fraction=-0.1)
            ),
        )
        @test_throws ArgumentError validate_config(
            SimulationConfig(;
                metal_partition=MetalPartitionConfig(; phi_core_threshold=1.2)
            ),
        )

        # Invalid constant partition coefficients
        @test_throws ArgumentError validate_config(
            SimulationConfig(; metal_partition=MetalPartitionConfig(; D_C_const=-5.0))
        )

        # Unsupported partition model symbols (:grewal2019 and :fischer2020 must be rejected)
        @test_throws ArgumentError validate_config(
            SimulationConfig(;
                metal_partition=MetalPartitionConfig(; model_carbon=:invalid_model)
            ),
        )
        @test_throws ArgumentError validate_config(
            SimulationConfig(;
                metal_partition=MetalPartitionConfig(; model_carbon=:fischer2020)
            ),
        )
        @test_throws ArgumentError validate_config(
            SimulationConfig(;
                metal_partition=MetalPartitionConfig(; model_carbon=:grewal2019)
            ),
        )
        @test_throws ArgumentError validate_config(
            SimulationConfig(;
                metal_partition=MetalPartitionConfig(; model_nitrogen=:grewal2019)
            ),
        )
        @test_throws ArgumentError validate_config(
            SimulationConfig(;
                metal_partition=MetalPartitionConfig(; model_nitrogen=:invalid_model)
            ),
        )
        @test_throws ArgumentError validate_config(
            SimulationConfig(;
                metal_partition=MetalPartitionConfig(; model_hydrogen=:invalid_model)
            ),
        )
        @test_throws ArgumentError validate_config(
            SimulationConfig(;
                metal_partition=MetalPartitionConfig(; model_sulfur=:invalid_model)
            ),
        )

        # Invalid silicate_nbot and alloy_ni_wt bounds (including NaN and boundary values)
        @test validate_config(
            SimulationConfig(;
                metal_partition=MetalPartitionConfig(; silicate_nbot=0.0, alloy_ni_wt=0.0)
            ),
        ) === nothing
        @test validate_config(
            SimulationConfig(;
                metal_partition=MetalPartitionConfig(; silicate_nbot=4.0, alloy_ni_wt=0.60)
            ),
        ) === nothing
        @test_throws ArgumentError validate_config(
            SimulationConfig(; metal_partition=MetalPartitionConfig(; silicate_nbot=-0.1))
        )
        @test_throws ArgumentError validate_config(
            SimulationConfig(; metal_partition=MetalPartitionConfig(; silicate_nbot=4.5))
        )
        @test_throws ArgumentError validate_config(
            SimulationConfig(; metal_partition=MetalPartitionConfig(; silicate_nbot=NaN))
        )
        @test_throws ArgumentError validate_config(
            SimulationConfig(; metal_partition=MetalPartitionConfig(; alloy_ni_wt=-0.01))
        )
        @test_throws ArgumentError validate_config(
            SimulationConfig(; metal_partition=MetalPartitionConfig(; alloy_ni_wt=0.65))
        )
        @test_throws ArgumentError validate_config(
            SimulationConfig(; metal_partition=MetalPartitionConfig(; alloy_ni_wt=NaN))
        )
    end

    @testset "MetalPartitionConfig TOML Serialization Round-Trip" begin
        custom_cfg = SimulationConfig(;
            volatiles=VolatilesConfig(; active=true),
            metal_partition=MetalPartitionConfig(;
                active=true,
                model_carbon=:blanchard2022,
                model_nitrogen=:grewal2021,
                model_hydrogen=:malavergne2019,
                model_sulfur=:suer2017,
                D_C_const=450.0,
                silicate_nbot=2.6,
                alloy_ni_wt=0.08,
                non_henrian_carbon=true,
                dynamic_saturation_caps=false,
                equilibration_rate=0.75,
                core_radius_fraction=0.45,
                phi_core_threshold=0.35,
            ),
        )
        buf = IOBuffer()
        save_config(buf, custom_cfg)
        toml_str = String(take!(buf))
        @test occursin("[metal_partition]", toml_str)
        @test occursin("model_carbon = \"blanchard2022\"", toml_str)
        @test occursin("non_henrian_carbon = true", toml_str)

        loaded_cfg = load_config(toml_str)
        @test loaded_cfg.metal_partition.active
        @test loaded_cfg.metal_partition.model_carbon === :blanchard2022
        @test loaded_cfg.metal_partition.model_nitrogen === :grewal2021
        @test loaded_cfg.metal_partition.model_hydrogen === :malavergne2019
        @test loaded_cfg.metal_partition.model_sulfur === :suer2017
        @test isapprox(loaded_cfg.metal_partition.D_C_const, 450.0; atol=1.0e-12)
        @test isapprox(loaded_cfg.metal_partition.silicate_nbot, 2.6; atol=1.0e-12)
        @test isapprox(loaded_cfg.metal_partition.alloy_ni_wt, 0.08; atol=1.0e-12)
        @test loaded_cfg.metal_partition.non_henrian_carbon
        @test !loaded_cfg.metal_partition.dynamic_saturation_caps
        @test isapprox(loaded_cfg.metal_partition.equilibration_rate, 0.75; atol=1.0e-12)
        @test isapprox(loaded_cfg.metal_partition.core_radius_fraction, 0.45; atol=1.0e-12)
        @test isapprox(loaded_cfg.metal_partition.phi_core_threshold, 0.35; atol=1.0e-12)
    end

    @testset "Partition Coefficient Parameterizations & Primary Literature Canaries" begin
        T_ref = 1800.0
        P_ref = 5.0e7
        dIW_ref = -2.0
        wS_fe = 0.0
        wS_eutectic = 0.31

        @test @inferred(
            compute_metal_silicate_partition_coefficient(:C, T_ref, P_ref, dIW_ref, wS_fe)
        ) isa Float64
        @test @inferred(
            compute_metal_silicate_partition_coefficient(:N, T_ref, P_ref, dIW_ref, wS_fe)
        ) isa Float64
        @test @inferred(
            compute_metal_silicate_partition_coefficient(:H, T_ref, P_ref, dIW_ref, wS_fe)
        ) isa Float64
        @test @inferred(
            compute_metal_silicate_partition_coefficient(:S, T_ref, P_ref, dIW_ref, wS_fe)
        ) isa Float64

        # Domain and keyword argument guards
        @test_throws DomainError compute_metal_silicate_partition_coefficient(
            :C, 0.0, P_ref, dIW_ref, wS_fe
        )
        @test_throws DomainError compute_metal_silicate_partition_coefficient(
            :C, -100.0, P_ref, dIW_ref, wS_fe
        )
        @test_throws DomainError compute_metal_silicate_partition_coefficient(
            :C, T_ref, -1.0, dIW_ref, wS_fe
        )
        @test_throws DomainError compute_metal_silicate_partition_coefficient(
            :C, T_ref, P_ref, NaN, wS_fe
        )
        @test_throws DomainError compute_metal_silicate_partition_coefficient(
            :C, T_ref, P_ref, dIW_ref, -0.05
        )
        @test_throws DomainError compute_metal_silicate_partition_coefficient(
            :C, T_ref, P_ref, dIW_ref, 1.05
        )
        @test_throws DomainError compute_metal_silicate_partition_coefficient(
            :C, T_ref, P_ref, dIW_ref, wS_fe; D_min=-1.0
        )
        @test_throws DomainError compute_metal_silicate_partition_coefficient(
            :C, T_ref, P_ref, dIW_ref, wS_fe; D_min=10.0, D_max=5.0
        )
        @test_throws DomainError compute_metal_silicate_partition_coefficient(
            :C, T_ref, P_ref, dIW_ref, wS_fe; silicate_nbot=-0.2
        )
        @test_throws DomainError compute_metal_silicate_partition_coefficient(
            :C, T_ref, P_ref, dIW_ref, wS_fe; silicate_nbot=NaN
        )
        @test_throws DomainError compute_metal_silicate_partition_coefficient(
            :C, T_ref, P_ref, dIW_ref, wS_fe; alloy_ni_wt=0.8
        )
        @test_throws DomainError compute_metal_silicate_partition_coefficient(
            :C, T_ref, P_ref, dIW_ref, wS_fe; w_C=-0.01
        )
        @test_throws DomainError compute_metal_silicate_partition_coefficient(
            :C, T_ref, P_ref, dIW_ref, wS_fe; w_H2O_wtpct=110.0
        )
        @test_throws ArgumentError compute_metal_silicate_partition_coefficient(
            :UnknownSpecies, T_ref, P_ref, dIW_ref, wS_fe
        )
        @test_throws ArgumentError compute_metal_silicate_partition_coefficient(
            :C, T_ref, P_ref, dIW_ref, wS_fe; model=:fischer2020
        )
        @test_throws ArgumentError compute_metal_silicate_partition_coefficient(
            :C, T_ref, P_ref, dIW_ref, wS_fe; model=:grewal2019
        )
        @test_throws ArgumentError compute_metal_silicate_partition_coefficient(
            :N, T_ref, P_ref, dIW_ref, wS_fe; model=:grewal2019
        )
        @test_throws ArgumentError compute_metal_silicate_partition_coefficient(
            :H, T_ref, P_ref, dIW_ref, wS_fe; model=:invalid_model
        )
        @test_throws ArgumentError compute_metal_silicate_partition_coefficient(
            :S, T_ref, P_ref, dIW_ref, wS_fe; model=:invalid_model
        )

        # Carbon (:li2016 + Grewal et al. 2019a Eq. 4 sulfur suppression):
        # Basalt canary (Li et al. 2016 Eqs. 3-4: 1873 K, 3 GPa, NBO/T = 1.0, fixed 0.30 wt% H2O)
        D_C_li_ox = compute_metal_silicate_partition_coefficient(
            :C, 1873.0, 3.0e9, 0.0, 0.0; model=:li2016, silicate_nbot=1.0, w_H2O_wtpct=0.30
        )
        D_C_li_crest = compute_metal_silicate_partition_coefficient(
            :C, 1873.0, 3.0e9, -1.5, 0.0; model=:li2016, silicate_nbot=1.0, w_H2O_wtpct=0.30
        )
        D_C_li_red = compute_metal_silicate_partition_coefficient(
            :C, 1873.0, 3.0e9, -4.5, 0.0; model=:li2016, silicate_nbot=1.0, w_H2O_wtpct=0.30
        )
        D_C_li_red_wet = compute_metal_silicate_partition_coefficient(
            :C, 1873.0, 3.0e9, -4.5, 0.0; model=:li2016, silicate_nbot=1.0, w_H2O_wtpct=1.20
        )
        @test 1200.0 < D_C_li_ox < 1900.0
        @test 1900.0 < D_C_li_crest < 2700.0
        @test D_C_li_crest > 1.15 * D_C_li_ox
        @test D_C_li_crest > 2.5 * D_C_li_red
        @test D_C_li_red > 2.5 * D_C_li_red_wet

        # High-water C1 mass-action continuation: strictly decreasing and siderophile at IW-2
        D_C_w05 = compute_metal_silicate_partition_coefficient(
            :C, 1600.0, 1.0e8, -2.0, 0.01; model=:li2016, w_H2O_wtpct=0.50
        )
        D_C_w20 = compute_metal_silicate_partition_coefficient(
            :C, 1600.0, 1.0e8, -2.0, 0.01; model=:li2016, w_H2O_wtpct=2.00
        )
        D_C_w80 = compute_metal_silicate_partition_coefficient(
            :C, 1600.0, 1.0e8, -2.0, 0.01; model=:li2016, w_H2O_wtpct=8.00
        )
        @test D_C_w05 > D_C_w20 > D_C_w80 > 1.5

        # Carbon suppression by sulfur vs nitrogen stability
        D_C_fe = compute_metal_silicate_partition_coefficient(
            :C, T_ref, P_ref, dIW_ref, wS_fe; model=:li2016
        )
        D_C_eutectic = compute_metal_silicate_partition_coefficient(
            :C, T_ref, P_ref, dIW_ref, wS_eutectic; model=:li2016
        )
        D_N_fe = compute_metal_silicate_partition_coefficient(
            :N, T_ref, P_ref, dIW_ref, wS_fe; model=:shi2022
        )
        D_N_eutectic = compute_metal_silicate_partition_coefficient(
            :N, T_ref, P_ref, dIW_ref, wS_eutectic; model=:shi2022
        )
        @test 250.0 < D_C_fe < 1200.0
        @test 1.0 < D_C_eutectic < 20.0
        @test D_C_fe > 50.0 * D_C_eutectic
        @test 20.0 < D_N_fe < 120.0
        @test (D_C_fe / D_C_eutectic) > 10.0 * (D_N_fe / D_N_eutectic)

        # Carbon (:chi2014 + Campbell et al. 2009 IW buffer): Moon vs Mars Table 5 scaling
        D_C_chi_moon = compute_metal_silicate_partition_coefficient(
            :C, 2150.0, 3.75e9, -1.5, 0.0; model=:chi2014, silicate_nbot=2.80
        )
        D_C_chi_mars = compute_metal_silicate_partition_coefficient(
            :C, 2100.0, 14.0e9, -1.5, 0.0; model=:chi2014, silicate_nbot=2.55
        )
        @test 400.0 < D_C_chi_moon < 1200.0
        @test 1.0e4 < D_C_chi_mars < 4.5e4
        @test D_C_chi_mars > 15.0 * D_C_chi_moon
        # The fit of this law contains the buffer of Campbell et al. (2009). The buffer of the
        # rest of the code (1 bar) would double the first value and halve the second
        D_C_chi_body = compute_metal_silicate_partition_coefficient(
            :C, 1700.0, 1.0e7, -1.5, 0.0; model=:chi2014, silicate_nbot=2.80
        )
        @test isapprox(D_C_chi_moon, 605.7817664; rtol=1e-9)
        @test isapprox(D_C_chi_body, 395.3706976; rtol=1e-9)

        # Carbon (:blanchard2022) at deep Earth magma ocean (45 GPa, 3500 K, IW-2): stays siderophile
        D_C_bl_deep = compute_metal_silicate_partition_coefficient(
            :C, 3500.0, 45.0e9, -2.0, 0.02; model=:blanchard2022
        )
        D_C_bl_ox = compute_metal_silicate_partition_coefficient(
            :C, 3500.0, 45.0e9, 0.0, 0.02; model=:blanchard2022
        )
        @test 100.0 < D_C_bl_deep < 450.0
        @test D_C_bl_deep > 8.0 * D_C_bl_ox

        # Non-Henrian carbon-undersaturated factor (Grewal et al. 2021): C-poor core has lower D_C
        D_C_sat = compute_metal_silicate_partition_coefficient(
            :C, 1973.0, 3.0e9, -2.0, 0.0; model=:li2016, w_C=0.055, non_henrian_carbon=true
        )
        D_C_poor = compute_metal_silicate_partition_coefficient(
            :C, 1973.0, 3.0e9, -2.0, 0.0; model=:li2016, w_C=0.004, non_henrian_carbon=true
        )
        @test D_C_sat > 3.0 * D_C_poor
        @test 40.0 < D_C_poor < 350.0

        # Nitrogen (:shi2022, :grewal2021, :grewal2019b): positive redox slope (reducing lowers D_N)
        D_N_shi_ox = compute_metal_silicate_partition_coefficient(
            :N, 2000.0, 3.0e9, -0.5, 0.02; model=:shi2022
        )
        D_N_shi_red = compute_metal_silicate_partition_coefficient(
            :N, 2000.0, 3.0e9, -4.5, 0.02; model=:shi2022
        )
        @test D_N_shi_ox > 20.0 * D_N_shi_red
        @test 0.2 < D_N_shi_red < 5.0

        # Grewal et al. (2021) Table S5 canary (Dasgupta et al. 2024 Fig. 6: 2273.15 K, 5 wt% S, 2 wt% C)
        D_N_gr21 = compute_metal_silicate_partition_coefficient(
            :N, 2273.15, 5.0e9, -1.85, 0.05; model=:grewal2021, w_C=0.02, silicate_nbot=2.2
        )
        D_N_gr21_highC = compute_metal_silicate_partition_coefficient(
            :N, 2273.15, 5.0e9, -1.85, 0.05; model=:grewal2021, w_C=0.08, silicate_nbot=2.2
        )
        @test isapprox(D_N_gr21, 17.2; rtol=0.25)
        @test D_N_gr21 > 2.0 * D_N_gr21_highC

        D_N_gr19b_ox = compute_metal_silicate_partition_coefficient(
            :N, 2100.0, 4.0e9, -1.0, 0.02; model=:grewal2019b
        )
        D_N_gr19b_red = compute_metal_silicate_partition_coefficient(
            :N, 2100.0, 4.0e9, -4.0, 0.02; model=:grewal2019b
        )
        @test D_N_gr19b_ox > 3.0 * D_N_gr19b_red

        # Hydrogen (:tagawa2021, :malavergne2019, :clesi2018)
        D_H_lowP = compute_metal_silicate_partition_coefficient(
            :H, 1800.0, 1.0e8, -2.0, 0.02; model=:tagawa2021
        )
        D_H_highP = compute_metal_silicate_partition_coefficient(
            :H, 3300.0, 40.0e9, -2.0, 0.02; model=:tagawa2021
        )
        @test 0.01 < D_H_lowP < 0.15
        @test 15.0 < D_H_highP < 80.0

        D_H_mal_25 = compute_metal_silicate_partition_coefficient(
            :H, 2000.0, 5.0e9, -2.5, 0.0; model=:malavergne2019
        )
        D_H_mal_40 = compute_metal_silicate_partition_coefficient(
            :H, 2000.0, 5.0e9, -4.0, 0.0; model=:malavergne2019
        )
        @test isapprox(D_H_mal_25, D_H_mal_40; rtol=1.0e-12)
        @test 0.10 < D_H_mal_25 < 0.60

        D_H_cl_pure = compute_metal_silicate_partition_coefficient(
            :H, 2245.0, 5.0e9, -1.37, 0.0; model=:clesi2018, w_C=0.0, w_H2O_wtpct=0.40
        )
        D_H_cl_alloy = compute_metal_silicate_partition_coefficient(
            :H, 2245.0, 5.0e9, -1.37, 0.27; model=:clesi2018, w_C=0.04, w_H2O_wtpct=0.40
        )
        @test D_H_cl_pure > 1.8 * D_H_cl_alloy
        @test 0.01 < D_H_cl_alloy < 0.80

        # Sulfur (:boujibar2014 and :suer2017): negative T slope, positive redox slope, S self-enhancement
        D_S_cool = compute_metal_silicate_partition_coefficient(
            :S, 1750.0, 2.0e9, -1.5, 0.10; model=:boujibar2014
        )
        D_S_hot = compute_metal_silicate_partition_coefficient(
            :S, 2600.0, 2.0e9, -1.5, 0.10; model=:boujibar2014
        )
        D_S_red = compute_metal_silicate_partition_coefficient(
            :S, 2000.0, 2.0e9, -4.5, 0.05; model=:boujibar2014
        )
        D_S_ox = compute_metal_silicate_partition_coefficient(
            :S, 2000.0, 2.0e9, -1.0, 0.05; model=:boujibar2014
        )
        D_S_pure_fe = compute_metal_silicate_partition_coefficient(
            :S, 2000.0, 2.0e9, -1.5, 0.0; model=:boujibar2014, alloy_ni_wt=0.0, w_C=0.0
        )
        D_S_srich = compute_metal_silicate_partition_coefficient(
            :S, 2000.0, 2.0e9, -1.5, 0.25; model=:boujibar2014, alloy_ni_wt=0.0, w_C=0.0
        )
        @test D_S_cool > 1.15 * D_S_hot
        @test D_S_ox > 5.0 * D_S_red
        @test 10.0 < D_S_pure_fe < 200.0
        @test D_S_srich > 3.0 * D_S_pure_fe

        D_S_suer_deep = compute_metal_silicate_partition_coefficient(
            :S, 3500.0, 50.0e9, -1.5, 0.05; model=:suer2017
        )
        D_S_suer_red = compute_metal_silicate_partition_coefficient(
            :S, 3500.0, 50.0e9, -4.5, 0.05; model=:suer2017
        )
        @test 15.0 < D_S_suer_deep < 150.0
        @test D_S_suer_deep > 5.0 * D_S_suer_red

        # Table 1 of Suer et al. (2017): P [GPa], T [K], molar D, moles of FeO in the silicate, of
        # O and of Si in the metal. Equal molar masses turn the ratio of masses into one of moles
        suer(comp, T, P) = Erebus._compute_log10_D_sulfur(:suer2017, T, P, comp)
        suer_comp(x_FeO, x_O, x_Si; x_C=0.0, M_alloy=Erebus.M_SILICATE_MEAN) =
            (; X_FeO_mol=x_FeO, x_O, x_Si, x_C, M_alloy)
        misfit = [
            suer(suer_comp(x_FeO, x_O, x_Si), T, P) - log10(D) for
            (P, T, D, x_FeO, x_O, x_Si) in (
                (46.0, 3100.0, 20.94, 0.10, 0.11, 0.03),
                (52.0, 3700.0, 13.59, 0.14, 0.19, 0.03),
                (58.0, 3600.0, 10.34, 0.13, 0.14, 0.06),
                (59.0, 3500.0, 22.12, 0.21, 0.13, 0.01),
                (60.0, 3300.0, 54.47, 0.17, 0.13, 0.04),
                (66.0, 3600.0, 13.60, 0.17, 0.21, 0.05),
                (74.0, 3700.0, 17.04, 0.02, 0.14, 0.02),
                (85.0, 4000.0, 15.30, 0.14, 0.17, 0.04),
                (91.0, 4100.0, 7.96, 0.12, 0.17, 0.06),
            )
        ]
        @test abs(sum(misfit) / length(misfit)) < 0.25
        @test maximum(abs, misfit) < 0.5
        # Only oxygen of the metal enters the law, and the coefficient is a ratio of masses
        base = suer(suer_comp(0.1, 0.0, 0.0), 1900.0, 0.1)
        @test isapprox(
            suer(suer_comp(0.1, 0.0, 0.1; x_C=0.1), 1900.0, 0.1), base; atol=1e-12
        )
        @test isapprox(
            suer(suer_comp(0.1, 0.1, 0.0), 1900.0, 0.1) - base,
            14.0 * log10(0.9);
            atol=1e-12,
        )
        half = 0.5 * Erebus.M_SILICATE_MEAN
        @test isapprox(
            suer(suer_comp(0.1, 0.0, 0.0; M_alloy=half), 1900.0, 0.1) - base,
            log10(2.0);
            atol=1e-12,
        )

        # Constant model and clamping bounds
        D_c_test = compute_metal_silicate_partition_coefficient(
            :C, T_ref, P_ref, dIW_ref, wS_fe; model=:constant, D_const=777.0
        )
        @test isapprox(D_c_test, 777.0; atol=1.0e-12)
        D_c_clamp_hi = compute_metal_silicate_partition_coefficient(
            :C, T_ref, P_ref, dIW_ref, wS_fe; model=:constant, D_const=1.0e8, D_max=1.0e4
        )
        @test isapprox(D_c_clamp_hi, 1.0e4; atol=1.0e-12)
        D_c_clamp_lo = compute_metal_silicate_partition_coefficient(
            :C, T_ref, P_ref, dIW_ref, wS_fe; model=:constant, D_const=1.0e-8, D_min=1.0e-3
        )
        @test isapprox(D_c_clamp_lo, 1.0e-3; atol=1.0e-12)

        # Batch coefficients parity with scalar keywords
        cfg_part = MetalPartitionConfig(;
            silicate_nbot=1.8, alloy_ni_wt=0.07, non_henrian_carbon=true
        )
        batch = @inferred(
            compute_metal_silicate_partition_coefficients(
                T_ref, P_ref, dIW_ref, 0.04, cfg_part; w_C=0.008, w_H2O_wtpct=0.6
            )
        )
        @test isapprox(
            batch.D_C,
            compute_metal_silicate_partition_coefficient(
                :C,
                T_ref,
                P_ref,
                dIW_ref,
                0.04;
                model=cfg_part.model_carbon,
                silicate_nbot=1.8,
                alloy_ni_wt=0.07,
                w_C=0.008,
                w_H2O_wtpct=0.6,
                non_henrian_carbon=true,
            );
            rtol=1.0e-12,
        )
        @test isapprox(
            batch.D_N,
            compute_metal_silicate_partition_coefficient(
                :N,
                T_ref,
                P_ref,
                dIW_ref,
                0.04;
                model=cfg_part.model_nitrogen,
                silicate_nbot=1.8,
                alloy_ni_wt=0.07,
                w_C=0.008,
            );
            rtol=1.0e-12,
        )
        @test isapprox(
            batch.D_H,
            compute_metal_silicate_partition_coefficient(
                :H,
                T_ref,
                P_ref,
                dIW_ref,
                0.04;
                model=cfg_part.model_hydrogen,
                silicate_nbot=1.8,
                alloy_ni_wt=0.07,
                w_C=0.008,
                w_H2O_wtpct=0.6,
            );
            rtol=1.0e-12,
        )
        @test isapprox(
            batch.D_S,
            compute_metal_silicate_partition_coefficient(
                :S,
                T_ref,
                P_ref,
                dIW_ref,
                0.04;
                model=cfg_part.model_sulfur,
                silicate_nbot=1.8,
                alloy_ni_wt=0.07,
                w_C=0.008,
            );
            rtol=1.0e-12,
        )

        # Pinned rtol = 1e-3 point evaluations for all 11 partition laws and documented benchmarks
        @test isapprox(
            compute_metal_silicate_partition_coefficient(:C, 2000.0, 5.0e9, -0.5, 0.0),
            312.382;
            rtol=1.0e-3,
        )
        @test isapprox(
            compute_metal_silicate_partition_coefficient(
                :C, 2000.0, 5.0e9, -1.5, 0.05; w_C=0.004, non_henrian_carbon=true
            ),
            101.845;
            rtol=1.0e-3,
        )
        @test isapprox(
            compute_metal_silicate_partition_coefficient(
                :C, 2000.0, 3.0e9, -1.5, 0.0; model=:chi2014
            ),
            1267.518;
            rtol=1.0e-3,
        )
        @test isapprox(
            compute_metal_silicate_partition_coefficient(
                :C, 3500.0, 50.0e9, -2.0, 0.02; model=:blanchard2022
            ),
            208.232;
            rtol=1.0e-3,
        )
        @test isapprox(
            compute_metal_silicate_partition_coefficient(
                :N, 2000.0, 3.0e9, -1.5, 0.0; model=:shi2022
            ),
            63.966;
            rtol=1.0e-3,
        )
        @test isapprox(
            compute_metal_silicate_partition_coefficient(
                :N, 2000.0, 3.0e9, -1.5, 0.05; model=:grewal2021, w_C=0.01
            ),
            94.207;
            rtol=1.0e-3,
        )
        @test isapprox(
            compute_metal_silicate_partition_coefficient(
                :N, 2000.0, 3.0e9, -1.5, 0.05; model=:grewal2019b, w_C=0.01
            ),
            27.644;
            rtol=1.0e-3,
        )
        @test isapprox(
            compute_metal_silicate_partition_coefficient(
                :H, 3000.0, 35.0e9, -1.5, 0.02; model=:tagawa2021
            ),
            16.911;
            rtol=1.0e-3,
        )
        @test isapprox(
            compute_metal_silicate_partition_coefficient(
                :H, 1800.0, 0.5e9, -2.0, 0.05; model=:tagawa2021
            ),
            0.054292;
            rtol=1.0e-3,
        )
        @test isapprox(
            compute_metal_silicate_partition_coefficient(
                :H, 2200.0, 10.0e9, -1.5, 0.0; model=:malavergne2019
            ),
            0.42837;
            rtol=1.0e-3,
        )
        @test isapprox(
            compute_metal_silicate_partition_coefficient(
                :H, 2000.0, 5.0e9, -2.0, 0.02; model=:clesi2018, w_H2O_wtpct=0.8
            ),
            0.25847;
            rtol=1.0e-3,
        )
        @test isapprox(
            compute_metal_silicate_partition_coefficient(
                :S, 2000.0, 2.0e9, -1.5, 0.05; model=:boujibar2014
            ),
            28.953;
            rtol=1.0e-3,
        )
        @test isapprox(
            compute_metal_silicate_partition_coefficient(
                :S, 3500.0, 50.0e9, -1.5, 0.05; model=:suer2017
            ),
            117.238;
            rtol=1.0e-3,
        )

        # Documented benchmark values in core_geochemistry.md and core_formation.md
        d_n_a0 = compute_metal_silicate_partition_coefficient(:N, 1800.0, 1.0e8, 0.0, 0.05)
        d_n_am4 = compute_metal_silicate_partition_coefficient(
            :N, 1800.0, 1.0e8, -4.0, 0.05
        )
        d_s_am2 = compute_metal_silicate_partition_coefficient(
            :S, 1800.0, 1.0e8, -2.0, 0.05
        )
        d_s_am4 = compute_metal_silicate_partition_coefficient(
            :S, 1800.0, 1.0e8, -4.0, 0.05
        )
        d_c_b0 = compute_metal_silicate_partition_coefficient(:C, 1800.0, 1.0e8, -2.0, 0.0)
        d_c_b31 = compute_metal_silicate_partition_coefficient(
            :C, 1800.0, 1.0e8, -2.0, 0.31
        )
        d_n_b0 = compute_metal_silicate_partition_coefficient(:N, 1800.0, 1.0e8, -2.0, 0.0)
        d_n_b31 = compute_metal_silicate_partition_coefficient(
            :N, 1800.0, 1.0e8, -2.0, 0.31
        )
        d_h_b0 = compute_metal_silicate_partition_coefficient(:H, 1800.0, 1.0e8, -2.0, 0.0)
        d_s_b0 = compute_metal_silicate_partition_coefficient(:S, 1800.0, 1.0e8, -2.0, 0.0)
        d_h_c_lo = compute_metal_silicate_partition_coefficient(
            :H, 1800.0, 1.0e8, -2.0, 0.10
        )
        d_h_c_hi = compute_metal_silicate_partition_coefficient(
            :H, 2400.0, 30.0e9, -2.0, 0.10
        )
        @test isapprox(d_n_a0, 331.9; rtol=2.0e-3)
        @test isapprox(d_n_am4, 4.31; rtol=3.0e-3)
        @test isapprox(d_s_am2, 17.7; rtol=3.0e-3)
        @test isapprox(d_s_am4, 2.51; rtol=3.0e-3)
        @test isapprox(d_c_b0, 398.8; rtol=2.0e-3)
        @test isapprox(d_c_b0, 399.0; rtol=2.0e-3)
        @test isapprox(d_c_b31, 3.46; rtol=2.0e-3)
        @test isapprox(d_n_b0, 44.7; rtol=3.0e-3)
        @test isapprox(d_n_b31, 15.5; rtol=3.0e-3)
        @test isapprox(d_c_b0 / d_n_b0, 8.93; rtol=3.0e-3)
        @test isapprox(d_c_b31 / d_n_b31, 0.224; rtol=3.0e-3)
        @test isapprox(d_h_b0, 0.0487; rtol=3.0e-3)
        @test isapprox(d_s_b0, 8.98; rtol=3.0e-3)
        @test isapprox(d_h_c_lo, 0.0523; rtol=3.0e-3)
        @test isapprox(d_h_c_hi, 12.9; rtol=3.0e-3)

        # Panel (f) 0-D closed-system core allocation at x_met = 0.095332622528, t_step = 1526.92792105 K -> T = 1650 K
        x_met_f = 0.095332622528
        x_sil_f = 1.0 - x_met_f
        t_step_f = 1526.9279210488255
        w_s_f, w_c_f = 0.05, 0.005
        for _ in 1:5
            ds_f = compute_metal_silicate_partition_coefficient(
                :S, t_step_f, 5.0e7, -2.0, w_s_f; w_C=w_c_f
            )
            w_s_f = clamp((0.025 * ds_f) / (x_sil_f + x_met_f * ds_f), 0.0, 0.365)
            ws_si_f =
                Erebus._alloy_equilibrium_composition(t_step_f, -2.0, w_s_f, 0.05, w_c_f).w_Si
            ccap_f = compute_alloy_carbon_saturation_ppmw(
                t_step_f, 5.0e7, w_s_f; w_Si=ws_si_f
            )
            dc_f = compute_metal_silicate_partition_coefficient(
                :C, t_step_f, 5.0e7, -2.0, w_s_f; w_C=w_c_f
            )
            w_c_f =
                1.0e-6 * clamp((3500.0 * dc_f) / (x_sil_f + x_met_f * dc_f), 0.0, ccap_f)
        end
        ds_fin = compute_metal_silicate_partition_coefficient(
            :S, 1650.0, 5.0e7, -2.0, w_s_f; w_C=w_c_f
        )
        dc_fin = compute_metal_silicate_partition_coefficient(
            :C, 1650.0, 5.0e7, -2.0, w_s_f; w_C=w_c_f
        )
        dn_fin = compute_metal_silicate_partition_coefficient(
            :N, 1650.0, 5.0e7, -2.0, w_s_f; w_C=w_c_f
        )
        dh_fin = compute_metal_silicate_partition_coefficient(
            :H, 1650.0, 5.0e7, -2.0, w_s_f; w_C=w_c_f
        )
        @test isapprox(
            100.0 * (x_met_f * ds_fin) / (x_sil_f + x_met_f * ds_fin), 81.6; atol=0.1
        )
        @test isapprox(
            100.0 * (x_met_f * dc_fin) / (x_sil_f + x_met_f * dc_fin), 85.7; atol=0.1
        )
        @test isapprox(
            100.0 * (x_met_f * dn_fin) / (x_sil_f + x_met_f * dn_fin), 76.7; atol=0.1
        )
        @test isapprox(
            100.0 * (x_met_f * dh_fin) / (x_sil_f + x_met_f * dh_fin), 0.3; atol=0.06
        )
    end

    @testset "Dynamic Alloy Saturation Ceilings (Tsuno 2018 & Speelmanns 2018)" begin
        # Tsuno et al. (2018, GCA 238, 477) Eq. 3 exact canaries at 2073 K, 6 GPa, 5 wt% Ni
        c_sat_0 = compute_alloy_carbon_saturation_ppmw(2073.0, 6.0e9, 0.0; alloy_ni_wt=0.05)
        c_sat_19 = compute_alloy_carbon_saturation_ppmw(
            2073.0, 6.0e9, 0.19; alloy_ni_wt=0.05
        )
        c_sat_30 = compute_alloy_carbon_saturation_ppmw(
            2073.0, 6.0e9, 0.30; alloy_ni_wt=0.05
        )
        @test isapprox(c_sat_0, 57_760.0; rtol=5.0e-3)
        @test isapprox(c_sat_19, 11_870.0; rtol=5.0e-3)
        @test isapprox(c_sat_30, 3_970.0; rtol=5.0e-3)

        # Speelmanns et al. (2018, GRL 45, 7434) Eq. 7 pressure and sulfur scaling
        n_sat_1mpa = compute_alloy_nitrogen_saturation_ppmw(1750.0, 1.0e6, 0.0)
        n_sat_100mpa = compute_alloy_nitrogen_saturation_ppmw(1750.0, 1.0e8, 0.0)
        n_sat_6gpa = compute_alloy_nitrogen_saturation_ppmw(2273.0, 6.0e9, 0.0)
        n_sat_6gpa_s = compute_alloy_nitrogen_saturation_ppmw(2273.0, 6.0e9, 0.25)
        @test 2_000.0 < n_sat_1mpa < n_sat_100mpa < 5_000.0
        @test isapprox(n_sat_6gpa, 61_460.0; rtol=5.0e-3)
        @test n_sat_6gpa > 1.4 * n_sat_6gpa_s

        @test_throws DomainError compute_alloy_carbon_saturation_ppmw(0.0, 1.0e9, 0.0)
        @test_throws DomainError compute_alloy_carbon_saturation_ppmw(2000.0, -1.0, 0.0)
        @test_throws DomainError compute_alloy_carbon_saturation_ppmw(2000.0, 1.0e9, 1.2)
        @test_throws DomainError compute_alloy_nitrogen_saturation_ppmw(NaN, 1.0e9, 0.0)
        @test_throws DomainError compute_alloy_nitrogen_saturation_ppmw(2000.0, 1.0e9, -0.1)
    end

    @testset "Setup Marker Metal Volatile Properties" begin
        nmarks = 50
        (Xfe_H_m, Xfe_C_m, Xfe_N_m, Xfe_S_m) = setup_marker_metal_volatile_properties(
            nmarks;
            initial_h_ppm=12.0,
            initial_c_ppm=150.0,
            initial_n_ppm=25.0,
            initial_s_ppm=310000.0,
        )
        @test length(Xfe_H_m) == nmarks
        @test length(Xfe_C_m) == nmarks
        @test length(Xfe_N_m) == nmarks
        @test length(Xfe_S_m) == nmarks
        @test all(x -> isapprox(x, 12.0; atol=1.0e-12), Xfe_H_m)
        @test all(x -> isapprox(x, 150.0; atol=1.0e-12), Xfe_C_m)
        @test all(x -> isapprox(x, 25.0; atol=1.0e-12), Xfe_N_m)
        @test all(x -> isapprox(x, 310000.0; atol=1.0e-12), Xfe_S_m)
    end

    @testset "Equilibrate Metal-Silicate Volatiles Mass Conservation" begin
        # Set up a single marker with silicate melt and molten metal
        cfg = MetalPartitionConfig(;
            active=true,
            model_carbon=:li2016,
            model_nitrogen=:shi2022,
            model_hydrogen=:tagawa2021,
            model_sulfur=:boujibar2014,
            equilibration_rate=1.0,
        )

        nmarks = 1
        m = 1
        rho_sil = 3300.0
        rho_met = 7000.0
        F_fe = 0.80 # 80% molten metal
        F_melt = 0.40 # 40% molten silicate
        phi_fe_bulk = 0.20 # 20 vol% bulk metal
        phi_fe_liq = phi_fe_bulk * F_fe

        T_val = 1750.0
        P_val = 1.0e8
        fO2_val = -2.0

        # Initial concentrations
        init_H2O_wtpct = 1.5
        init_C_ppm = 120.0
        init_N_ppm = 35.0
        init_S_ppm = 800.0

        init_fe_H_ppm = 0.0
        init_fe_C_ppm = 0.0
        init_fe_N_ppm = 0.0
        init_fe_S_ppm = 0.0

        Xfe_bulk = [phi_fe_bulk]
        Xfem = [phi_fe_liq]
        XH2Om = [init_H2O_wtpct]
        XCm = [init_C_ppm]
        XNm = [init_N_ppm]
        XSm = [init_S_ppm]
        Xfe_H_m = [init_fe_H_ppm]
        Xfe_C_m = [init_fe_C_ppm]
        Xfe_N_m = [init_fe_N_ppm]
        Xfe_S_m = [init_fe_S_ppm]

        # Stoichiometric conversion for H: 1 wt% H2O = f_H ppmw H
        f_H = (2.0 * M_H / M_H2O) * 1.0e4
        m_sil = (1.0 - phi_fe_bulk) * rho_sil
        m_met = phi_fe_bulk * rho_met

        # Initial elemental volatile masses in marker
        M_H_init = m_sil * (init_H2O_wtpct * f_H) + m_met * init_fe_H_ppm
        M_C_init = m_sil * init_C_ppm + m_met * init_fe_C_ppm
        M_N_init = m_sil * init_N_ppm + m_met * init_fe_N_ppm
        M_S_init = m_sil * init_S_ppm + m_met * init_fe_S_ppm

        # Perform equilibration
        equilibrate_metal_silicate_volatiles!(
            m,
            F_fe,
            F_melt,
            T_val,
            P_val,
            fO2_val,
            Xfe_bulk,
            Xfem,
            XH2Om,
            XCm,
            XNm,
            XSm,
            Xfe_H_m,
            Xfe_C_m,
            Xfe_N_m,
            Xfe_S_m,
            cfg;
            rho_silicate=rho_sil,
            rho_metal=rho_met,
            equilibration_fraction=cfg.equilibration_rate,
        )

        # Final elemental volatile masses in marker
        M_H_final = m_sil * (XH2Om[1] * f_H) + m_met * Xfe_H_m[1]
        M_C_final = m_sil * XCm[1] + m_met * Xfe_C_m[1]
        M_N_final = m_sil * XNm[1] + m_met * Xfe_N_m[1]
        M_S_final = m_sil * XSm[1] + m_met * Xfe_S_m[1]

        # Verify exact mass conservation
        @test isapprox(M_H_final, M_H_init; rtol=1.0e-12)
        @test isapprox(M_C_final, M_C_init; rtol=1.0e-12)
        @test isapprox(M_N_final, M_N_init; rtol=1.0e-12)
        @test isapprox(M_S_final, M_S_init; rtol=1.0e-12)

        # Unconstrained coupled melt-frame equilibrium: D_i evaluated at converged marker state
        w_S_eq = clamp(Xfe_S_m[1] * 1.0e-6, 0.0, 0.365)
        w_C_eq = clamp(Xfe_C_m[1] * 1.0e-6, 0.0, 0.20)
        w_H2O_melt_eq = clamp(XH2Om[1] / F_melt, 0.0, 100.0)
        D_C_test = compute_metal_silicate_partition_coefficient(
            :C,
            T_val,
            P_val,
            fO2_val,
            w_S_eq;
            model=cfg.model_carbon,
            silicate_nbot=cfg.silicate_nbot,
            alloy_ni_wt=cfg.alloy_ni_wt,
            w_C=w_C_eq,
            w_H2O_wtpct=w_H2O_melt_eq,
            non_henrian_carbon=cfg.non_henrian_carbon,
            D_min=cfg.D_min,
            D_max=cfg.D_max,
        )
        D_N_test = compute_metal_silicate_partition_coefficient(
            :N,
            T_val,
            P_val,
            fO2_val,
            w_S_eq;
            model=cfg.model_nitrogen,
            silicate_nbot=cfg.silicate_nbot,
            alloy_ni_wt=cfg.alloy_ni_wt,
            w_C=w_C_eq,
            D_min=cfg.D_min,
            D_max=cfg.D_max,
        )
        D_S_test = compute_metal_silicate_partition_coefficient(
            :S,
            T_val,
            P_val,
            fO2_val,
            w_S_eq;
            model=cfg.model_sulfur,
            silicate_nbot=cfg.silicate_nbot,
            alloy_ni_wt=cfg.alloy_ni_wt,
            w_C=w_C_eq,
            D_min=cfg.D_min,
            D_max=cfg.D_max,
        )
        D_H_test = compute_metal_silicate_partition_coefficient(
            :H,
            T_val,
            P_val,
            fO2_val,
            w_S_eq;
            model=cfg.model_hydrogen,
            silicate_nbot=cfg.silicate_nbot,
            alloy_ni_wt=cfg.alloy_ni_wt,
            w_C=w_C_eq,
            w_H2O_wtpct=w_H2O_melt_eq,
            D_min=cfg.D_min,
            D_max=cfg.D_max,
        )

        @test isapprox(Xfe_C_m[1], D_C_test * (XCm[1] / F_melt); rtol=1.0e-7)
        @test isapprox(Xfe_N_m[1], D_N_test * (XNm[1] / F_melt); rtol=1.0e-7)
        @test isapprox(Xfe_S_m[1], D_S_test * (XSm[1] / F_melt); rtol=1.0e-7)
        @test isapprox(Xfe_H_m[1], D_H_test * ((XH2Om[1] * f_H) / F_melt); rtol=1.0e-7)

        # Direct analytical verification from M_tot / (m_sil * F_melt + m_met * D)
        C_sil_melt_C_expected = M_C_init / (m_sil * F_melt + m_met * D_C_test)
        @test isapprox(Xfe_C_m[1], D_C_test * C_sil_melt_C_expected; rtol=1.0e-7)
        @test isapprox(XCm[1], F_melt * C_sil_melt_C_expected; rtol=1.0e-7)

        # Idempotence of coupled fixed-point solve: a second alpha=1.0 call leaves state invariant
        snap_before_2nd = (
            XH2Om[1], XCm[1], XNm[1], XSm[1], Xfe_H_m[1], Xfe_C_m[1], Xfe_N_m[1], Xfe_S_m[1]
        )
        equilibrate_metal_silicate_volatiles!(
            m,
            F_fe,
            F_melt,
            T_val,
            P_val,
            fO2_val,
            Xfe_bulk,
            Xfem,
            XH2Om,
            XCm,
            XNm,
            XSm,
            Xfe_H_m,
            Xfe_C_m,
            Xfe_N_m,
            Xfe_S_m,
            cfg;
            rho_silicate=rho_sil,
            rho_metal=rho_met,
            equilibration_fraction=1.0,
        )
        snap_after_2nd = (
            XH2Om[1], XCm[1], XNm[1], XSm[1], Xfe_H_m[1], Xfe_C_m[1], Xfe_N_m[1], Xfe_S_m[1]
        )
        for k in 1:8
            @test isapprox(snap_after_2nd[k], snap_before_2nd[k]; rtol=1.0e-8)
        end

        # Seeded 600-state randomized idempotence & convergence across all 3 model regimes
        rng_idem = MersenneTwister(9801)
        cfgs_idem = (
            MetalPartitionConfig(; active=true),
            MetalPartitionConfig(; active=true, non_henrian_carbon=true),
            MetalPartitionConfig(;
                active=true,
                model_carbon=:chi2014,
                model_nitrogen=:grewal2021,
                model_hydrogen=:clesi2018,
                model_sulfur=:suer2017,
            ),
        )
        max_idem_rel = 0.0
        for cfg_id in cfgs_idem
            for _ in 1:200
                T_r = 1300.0 + 1500.0 * rand(rng_idem)
                P_r = 10.0^(6.0 + 4.0 * rand(rng_idem))
                dIW_r = -5.5 + 5.5 * rand(rng_idem)
                Fm_r = 0.02 + 0.98 * rand(rng_idem)
                Ffe_r = 0.10 + 0.90 * rand(rng_idem)
                xfe_r = [0.02 + 0.50 * rand(rng_idem)]
                xfem_r = [xfe_r[1] * Ffe_r]
                xh2o_r = [3.0 * rand(rng_idem)]
                xc_r = [10.0^(1.0 + 4.0 * rand(rng_idem))]
                xn_r = [10.0^(0.5 + 3.5 * rand(rng_idem))]
                xs_r = [10.0^(1.5 + 4.3 * rand(rng_idem))]
                mh_r = [100.0 * rand(rng_idem)]
                mc_r = [5000.0 * rand(rng_idem)]
                mn_r = [1000.0 * rand(rng_idem)]
                ms_r = [50000.0 * rand(rng_idem)]
                equilibrate_metal_silicate_volatiles!(
                    1,
                    Ffe_r,
                    Fm_r,
                    T_r,
                    P_r,
                    dIW_r,
                    xfe_r,
                    xfem_r,
                    xh2o_r,
                    xc_r,
                    xn_r,
                    xs_r,
                    mh_r,
                    mc_r,
                    mn_r,
                    ms_r,
                    cfg_id;
                    equilibration_fraction=1.0,
                )
                st1 = (
                    xh2o_r[1], xc_r[1], xn_r[1], xs_r[1], mh_r[1], mc_r[1], mn_r[1], ms_r[1]
                )
                equilibrate_metal_silicate_volatiles!(
                    1,
                    Ffe_r,
                    Fm_r,
                    T_r,
                    P_r,
                    dIW_r,
                    xfe_r,
                    xfem_r,
                    xh2o_r,
                    xc_r,
                    xn_r,
                    xs_r,
                    mh_r,
                    mc_r,
                    mn_r,
                    ms_r,
                    cfg_id;
                    equilibration_fraction=1.0,
                )
                st2 = (
                    xh2o_r[1], xc_r[1], xn_r[1], xs_r[1], mh_r[1], mc_r[1], mn_r[1], ms_r[1]
                )
                for (v1, v2) in zip(st1, st2)
                    max_idem_rel = max(max_idem_rel, abs(v2 - v1) / max(abs(v2), 1.0e-6))
                end
            end
        end
        @test max_idem_rel <= 1.0e-8

        # Verify explicit non-convergence indicator when _max_iter = 1 on a coupled state
        _, _, conv_cap1 = Erebus._solve_coupled_volatile_targets(
            2000.0,
            2.0e9,
            -2.0,
            0.5,
            2400.0,
            1400.0,
            (2.0e4, 5.0e3, 3.0e3, 100.0),
            (0.0, 0.0, 0.0, 0.0),
            (true, true, true, true),
            cfg;
            _max_iter=1,
        )
        @test !conv_cap1

        # Silicate concentrations must have dropped accordingly
        @test XCm[1] < init_C_ppm
        @test XNm[1] < init_N_ppm
        @test XSm[1] < init_S_ppm
        @test XH2Om[1] < init_H2O_wtpct

        # Test subsolidus no-op: when F_melt == 0, equilibration does not modify inventories
        C_c_prev = XCm[1]
        C_c_met_prev = Xfe_C_m[1]
        equilibrate_metal_silicate_volatiles!(
            m,
            F_fe,
            0.0, # 0% silicate melt
            T_val,
            P_val,
            fO2_val,
            Xfe_bulk,
            Xfem,
            XH2Om,
            XCm,
            XNm,
            XSm,
            Xfe_H_m,
            Xfe_C_m,
            Xfe_N_m,
            Xfe_S_m,
            cfg;
            rho_silicate=rho_sil,
            rho_metal=rho_met,
            equilibration_fraction=1.0,
        )
        @test isapprox(XCm[1], C_c_prev; atol=1.0e-12)
        @test isapprox(Xfe_C_m[1], C_c_met_prev; atol=1.0e-12)

        # Test partial kinetic equilibration (alpha_eq = 0.5)
        XH2Om[1] = init_H2O_wtpct
        XCm[1] = init_C_ppm
        XNm[1] = init_N_ppm
        XSm[1] = init_S_ppm
        Xfe_H_m[1] = 0.0
        Xfe_C_m[1] = 0.0
        Xfe_N_m[1] = 0.0
        Xfe_S_m[1] = 0.0

        equilibrate_metal_silicate_volatiles!(
            m,
            F_fe,
            F_melt,
            T_val,
            P_val,
            fO2_val,
            Xfe_bulk,
            Xfem,
            XH2Om,
            XCm,
            XNm,
            XSm,
            Xfe_H_m,
            Xfe_C_m,
            Xfe_N_m,
            Xfe_S_m,
            cfg;
            rho_silicate=rho_sil,
            rho_metal=rho_met,
            equilibration_fraction=0.5,
        )

        M_C_partial = m_sil * XCm[1] + m_met * Xfe_C_m[1]
        @test isapprox(M_C_partial, M_C_init; rtol=1.0e-12)
        @test 0.0 < Xfe_C_m[1] < (M_C_init / m_met)
    end

    @testset "Metal-Silicate Cap-Firing Mirrored Silicate Write (V8)" begin
        m = 1
        rho_sil = 3000.0
        rho_met = 7000.0
        F_fe = 0.50
        F_melt = 0.50
        phi_fe_bulk = 0.20
        phi_fe_liq = phi_fe_bulk * F_fe
        m_sil = (1.0 - phi_fe_bulk) * rho_sil
        m_met = phi_fe_bulk * rho_met

        T_val = 1800.0
        P_val = 2.0e8
        fO2_val = -2.5

        # Carbon saturation cap in liquid metal: 7.0e4 ppmw
        C_met_C_max = 7.0e4
        init_C_sil = 5.0e4
        init_C_met = 0.0
        M_C_tot = m_sil * init_C_sil + m_met * init_C_met

        cfg = MetalPartitionConfig(;
            active=true,
            model_carbon=:constant,
            D_C_const=500.0,
            dynamic_saturation_caps=false,
            equilibration_rate=1.0,
        )

        Xfe_bulk = [phi_fe_bulk]
        Xfem = [phi_fe_liq]
        XH2Om = [0.0]
        XCm = [init_C_sil]
        Xfe_H_m = [0.0]
        Xfe_C_m = [init_C_met]
        Xfe_N_m = [0.0]
        Xfe_S_m = [0.0]

        equilibrate_metal_silicate_volatiles!(
            m,
            F_fe,
            F_melt,
            T_val,
            P_val,
            fO2_val,
            Xfe_bulk,
            Xfem,
            XH2Om,
            XCm,
            nothing,
            nothing,
            Xfe_H_m,
            Xfe_C_m,
            Xfe_N_m,
            Xfe_S_m,
            cfg;
            rho_silicate=rho_sil,
            rho_metal=rho_met,
            equilibration_fraction=1.0,
        )

        # Metal must sit exactly at the ceiling
        @test isapprox(Xfe_C_m[1], C_met_C_max; atol=1.0e-12)
        # Silicate update mirrors applied metal change
        dC_met_applied = Xfe_C_m[1] - init_C_met
        dC_sil_expected = -dC_met_applied * (m_met / m_sil)
        @test isapprox(XCm[1] - init_C_sil, dC_sil_expected; rtol=1.0e-12)
        # Whole-marker mass is invariant to 1.0e-12
        M_C_final = m_sil * XCm[1] + m_met * Xfe_C_m[1]
        @test isapprox(M_C_final, M_C_tot; rtol=1.0e-12)

        # Kinetic approach (alpha_eq = 0.4) under metal cap firing
        XCm[1] = init_C_sil
        Xfe_C_m[1] = init_C_met
        equilibrate_metal_silicate_volatiles!(
            m,
            F_fe,
            F_melt,
            T_val,
            P_val,
            fO2_val,
            Xfe_bulk,
            Xfem,
            XH2Om,
            XCm,
            nothing,
            nothing,
            Xfe_H_m,
            Xfe_C_m,
            Xfe_N_m,
            Xfe_S_m,
            cfg;
            rho_silicate=rho_sil,
            rho_metal=rho_met,
            equilibration_fraction=0.4,
        )
        dC_met_kinetic = Xfe_C_m[1] - init_C_met
        @test isapprox(dC_met_kinetic, 0.4 * (C_met_C_max - init_C_met); atol=1.0e-12)
        @test isapprox(XCm[1] - init_C_sil, -dC_met_kinetic * (m_met / m_sil); rtol=1.0e-12)
        @test isapprox(m_sil * XCm[1] + m_met * Xfe_C_m[1], M_C_tot; rtol=1.0e-12)
    end

    @testset "Metal-Silicate Silicate Melt Ceilings and Multi-Cap Saturation (V9)" begin
        m = 1
        rho_sil = 3000.0
        rho_met = 7000.0
        F_fe = 0.50
        F_melt = 0.02
        phi_fe_bulk = 0.20
        phi_fe_liq = phi_fe_bulk * F_fe
        m_sil = (1.0 - phi_fe_bulk) * rho_sil
        m_met = phi_fe_bulk * rho_met

        T_val = 1800.0
        P_val = 1.0e8
        fO2_val = -2.0
        f_H = (2.0 * M_H / M_H2O) * 1.0e4

        # -------------------------------------------------------------
        # Case 1: Silicate cap binds only (D is small, metal absorbs excess)
        # -------------------------------------------------------------
        reset_metal_silicate_cap_warning_count!()
        cfg_sil_only = MetalPartitionConfig(;
            active=true,
            model_carbon=:constant,
            D_C_const=0.01,
            model_hydrogen=:constant,
            D_H_const=0.001,
            dynamic_saturation_caps=false,
            equilibration_rate=1.0,
        )

        init_C = 3.0e4
        M_C_tot = m_sil * init_C
        Xfe_bulk = [phi_fe_bulk]
        Xfem = [phi_fe_liq]
        XH2Om = [0.1]
        XCm = [init_C]
        XNm = [0.0]
        XSm = [0.0]
        Xfe_H_m = [0.0]
        Xfe_C_m = [0.0]
        Xfe_N_m = [0.0]
        Xfe_S_m = [0.0]

        equilibrate_metal_silicate_volatiles!(
            m,
            F_fe,
            F_melt,
            T_val,
            P_val,
            fO2_val,
            Xfe_bulk,
            Xfem,
            XH2Om,
            XCm,
            XNm,
            XSm,
            Xfe_H_m,
            Xfe_C_m,
            Xfe_N_m,
            Xfe_S_m,
            cfg_sil_only;
            rho_silicate=rho_sil,
            rho_metal=rho_met,
            equilibration_fraction=1.0,
        )
        @test isapprox(XCm[1], 0.02 * 1.0e6; atol=1.0e-12)
        @test isapprox(Xfe_C_m[1], (M_C_tot - m_sil * 2.0e4) / m_met; atol=1.0e-12)
        @test Xfe_C_m[1] < 7.0e4
        @test isapprox(m_sil * XCm[1] + m_met * Xfe_C_m[1], M_C_tot; rtol=1.0e-12)
        @test get_metal_silicate_cap_warning_count() == 0

        # Hydrogen test for Case 1 (initial H2O = 3.0 wt% > 2.0 wt% ceiling)
        init_H2O = 3.0
        M_H_tot = m_sil * (init_H2O * f_H)
        XH2Om[1] = init_H2O
        Xfe_H_m[1] = 0.0
        equilibrate_metal_silicate_volatiles!(
            m,
            F_fe,
            F_melt,
            T_val,
            P_val,
            fO2_val,
            Xfe_bulk,
            Xfem,
            XH2Om,
            nothing,
            nothing,
            nothing,
            Xfe_H_m,
            Xfe_C_m,
            Xfe_N_m,
            Xfe_S_m,
            cfg_sil_only;
            rho_silicate=rho_sil,
            rho_metal=rho_met,
            equilibration_fraction=1.0,
        )
        @test isapprox(XH2Om[1], 0.02 * 100.0; atol=1.0e-12)
        expected_fe_H = (M_H_tot - m_sil * (2.0 * f_H)) / m_met
        @test isapprox(Xfe_H_m[1], expected_fe_H; atol=1.0e-12)
        @test Xfe_H_m[1] < 1.0e4
        @test isapprox(m_sil * (XH2Om[1] * f_H) + m_met * Xfe_H_m[1], M_H_tot; rtol=1.0e-12)
        @test get_metal_silicate_cap_warning_count() == 0

        # -------------------------------------------------------------
        # Case 2: Metal cap binds only (D is large, metal reaches ceiling)
        # -------------------------------------------------------------
        cfg_met_only = MetalPartitionConfig(;
            active=true,
            model_carbon=:constant,
            D_C_const=1000.0,
            model_nitrogen=:constant,
            D_N_const=1000.0,
            model_sulfur=:constant,
            D_S_const=1000.0,
            model_hydrogen=:constant,
            D_H_const=1000.0,
            dynamic_saturation_caps=false,
            equilibration_rate=1.0,
        )

        init_C = 4.5e4
        M_C_tot = m_sil * init_C
        XCm[1] = init_C
        Xfe_C_m[1] = 0.0
        XH2Om[1] = 0.0
        Xfe_H_m[1] = 0.0
        equilibrate_metal_silicate_volatiles!(
            m,
            F_fe,
            F_melt,
            T_val,
            P_val,
            fO2_val,
            Xfe_bulk,
            Xfem,
            XH2Om,
            XCm,
            nothing,
            nothing,
            Xfe_H_m,
            Xfe_C_m,
            Xfe_N_m,
            Xfe_S_m,
            cfg_met_only;
            rho_silicate=rho_sil,
            rho_metal=rho_met,
            equilibration_fraction=1.0,
        )
        @test isapprox(Xfe_C_m[1], 7.0e4; atol=1.0e-12)
        @test isapprox(XCm[1], (M_C_tot - m_met * 7.0e4) / m_sil; rtol=1.0e-12)
        @test (XCm[1] / F_melt) < 1.0e6
        @test isapprox(m_sil * XCm[1] + m_met * Xfe_C_m[1], M_C_tot; rtol=1.0e-12)
        @test get_metal_silicate_cap_warning_count() == 0

        # -------------------------------------------------------------
        # Case 3: Both caps bind (M_tot > M_sil_max + M_met_max)
        # -------------------------------------------------------------
        reset_metal_silicate_cap_warning_count!()
        @test get_metal_silicate_cap_warning_count() == 0

        # Carbon dual saturation
        init_C_dual = 1.0e5
        M_C_dual_tot = m_sil * init_C_dual
        XCm[1] = init_C_dual
        Xfe_C_m[1] = 0.0
        XH2Om[1] = 0.0
        Xfe_H_m[1] = 0.0

        equilibrate_metal_silicate_volatiles!(
            m,
            F_fe,
            F_melt,
            T_val,
            P_val,
            fO2_val,
            Xfe_bulk,
            Xfem,
            XH2Om,
            XCm,
            nothing,
            nothing,
            Xfe_H_m,
            Xfe_C_m,
            Xfe_N_m,
            Xfe_S_m,
            cfg_met_only;
            rho_silicate=rho_sil,
            rho_metal=rho_met,
            equilibration_fraction=1.0,
        )
        @test isapprox(Xfe_C_m[1], 7.0e4; atol=1.0e-12)
        expected_sil_C_dual = (M_C_dual_tot - m_met * 7.0e4) / m_sil
        @test isapprox(XCm[1], expected_sil_C_dual; atol=1.0e-12)
        @test isapprox(m_sil * XCm[1] + m_met * Xfe_C_m[1], M_C_dual_tot; rtol=1.0e-12)
        @test get_metal_silicate_cap_warning_count() == 1

        # Hydrogen dual saturation
        init_H2O_dual = 15.0
        M_H_dual_tot = m_sil * (init_H2O_dual * f_H)
        XH2Om[1] = init_H2O_dual
        Xfe_H_m[1] = 0.0
        Xfe_C_m[1] = 0.0

        equilibrate_metal_silicate_volatiles!(
            m,
            F_fe,
            F_melt,
            T_val,
            P_val,
            fO2_val,
            Xfe_bulk,
            Xfem,
            XH2Om,
            nothing,
            nothing,
            nothing,
            Xfe_H_m,
            Xfe_C_m,
            Xfe_N_m,
            Xfe_S_m,
            cfg_met_only;
            rho_silicate=rho_sil,
            rho_metal=rho_met,
            equilibration_fraction=1.0,
        )
        @test isapprox(Xfe_H_m[1], 1.0e4; atol=1.0e-12)
        expected_sil_H_dual = (M_H_dual_tot - m_met * 1.0e4) / m_sil
        @test isapprox(XH2Om[1] * f_H, expected_sil_H_dual; rtol=1.0e-12)
        @test isapprox(
            m_sil * (XH2Om[1] * f_H) + m_met * Xfe_H_m[1], M_H_dual_tot; rtol=1.0e-12
        )
        @test get_metal_silicate_cap_warning_count() == 2

        # Nitrogen dual saturation
        init_N_dual = 1.0e5
        M_N_dual_tot = m_sil * init_N_dual
        XNm[1] = init_N_dual
        Xfe_N_m[1] = 0.0
        XH2Om[1] = 0.0
        Xfe_H_m[1] = 0.0

        equilibrate_metal_silicate_volatiles!(
            m,
            F_fe,
            F_melt,
            T_val,
            P_val,
            fO2_val,
            Xfe_bulk,
            Xfem,
            XH2Om,
            nothing,
            XNm,
            nothing,
            Xfe_H_m,
            Xfe_C_m,
            Xfe_N_m,
            Xfe_S_m,
            cfg_met_only;
            rho_silicate=rho_sil,
            rho_metal=rho_met,
            equilibration_fraction=1.0,
        )
        @test isapprox(Xfe_N_m[1], 4.0e4; atol=1.0e-12)
        expected_sil_N_dual = (M_N_dual_tot - m_met * 4.0e4) / m_sil
        @test isapprox(XNm[1], expected_sil_N_dual; rtol=1.0e-12)
        @test isapprox(m_sil * XNm[1] + m_met * Xfe_N_m[1], M_N_dual_tot; rtol=1.0e-12)
        @test get_metal_silicate_cap_warning_count() == 3

        # Sulfur dual saturation
        init_S_dual = 5.0e5
        M_S_dual_tot = m_sil * init_S_dual
        XSm[1] = init_S_dual
        Xfe_S_m[1] = 0.0
        XH2Om[1] = 0.0
        Xfe_H_m[1] = 0.0

        equilibrate_metal_silicate_volatiles!(
            m,
            F_fe,
            F_melt,
            T_val,
            P_val,
            fO2_val,
            Xfe_bulk,
            Xfem,
            XH2Om,
            nothing,
            nothing,
            XSm,
            Xfe_H_m,
            Xfe_C_m,
            Xfe_N_m,
            Xfe_S_m,
            cfg_met_only;
            rho_silicate=rho_sil,
            rho_metal=rho_met,
            equilibration_fraction=1.0,
        )
        @test isapprox(Xfe_S_m[1], 3.65e5; atol=1.0e-12)
        expected_sil_S_dual = (M_S_dual_tot - m_met * 3.65e5) / m_sil
        @test isapprox(XSm[1], expected_sil_S_dual; rtol=1.0e-12)
        @test isapprox(m_sil * XSm[1] + m_met * Xfe_S_m[1], M_S_dual_tot; rtol=1.0e-12)
        @test get_metal_silicate_cap_warning_count() == 4

        # Dynamic coupled S -> C saturation suppression on first pass from S-free initial metal
        cfg_dyn_cap = MetalPartitionConfig(;
            active=true, dynamic_saturation_caps=true, equilibration_rate=1.0
        )
        XCm_d = [2.5e4]
        XSm_d = [1.8e5]
        XH2Om_d = [0.2]
        XNm_d = [2.0e3]
        Xfe_H_d = [0.0]
        Xfe_C_d = [0.0]
        Xfe_N_d = [0.0]
        Xfe_S_d = [0.0]
        M_C_d0 = m_sil * XCm_d[1]
        M_S_d0 = m_sil * XSm_d[1]
        equilibrate_metal_silicate_volatiles!(
            m,
            0.9,
            0.5,
            2073.0,
            6.0e9,
            -1.5,
            Xfe_bulk,
            Xfem,
            XH2Om_d,
            XCm_d,
            XNm_d,
            XSm_d,
            Xfe_H_d,
            Xfe_C_d,
            Xfe_N_d,
            Xfe_S_d,
            cfg_dyn_cap;
            rho_silicate=rho_sil,
            rho_metal=rho_met,
            equilibration_fraction=1.0,
        )
        w_S_d_eq = clamp(Xfe_S_d[1] * 1.0e-6, 0.0, 0.365)
        w_C_d_eq = clamp(Xfe_C_d[1] * 1.0e-6, 0.0, 0.20)
        w_Si_d_eq = Erebus._alloy_equilibrium_composition(
            2073.0, -1.5, w_S_d_eq, cfg_dyn_cap.alloy_ni_wt, w_C_d_eq
        ).w_Si
        c_cap_expected = compute_alloy_carbon_saturation_ppmw(
            2073.0, 6.0e9, w_S_d_eq; alloy_ni_wt=cfg_dyn_cap.alloy_ni_wt, w_Si=w_Si_d_eq
        )
        @test 0.20 < w_S_d_eq <= 0.365
        @test isapprox(Xfe_C_d[1], c_cap_expected; rtol=1.0e-6)
        @test Xfe_C_d[1] < 1.5e4
        @test isapprox(m_sil * XCm_d[1] + m_met * Xfe_C_d[1], M_C_d0; rtol=1.0e-12)
        @test isapprox(m_sil * XSm_d[1] + m_met * Xfe_S_d[1], M_S_d0; rtol=1.0e-12)

        # Reduced-silicon suppression of dynamic alloy carbon ceiling at ΔIW = -5.5 vs -1.0
        cfg_si_cap = MetalPartitionConfig(;
            active=true,
            model_carbon=:constant,
            D_C_const=1000.0,
            dynamic_saturation_caps=true,
            equilibration_rate=1.0,
        )
        XCm_ox = [7.0e4]
        XSm_ox = [0.0]
        Xfe_H_ox, Xfe_C_ox, Xfe_N_ox, Xfe_S_ox = [0.0], [0.0], [0.0], [0.0]
        equilibrate_metal_silicate_volatiles!(
            m,
            0.9,
            0.5,
            2400.0,
            4.0e9,
            -1.0,
            Xfe_bulk,
            Xfem,
            [0.0],
            XCm_ox,
            nothing,
            XSm_ox,
            Xfe_H_ox,
            Xfe_C_ox,
            Xfe_N_ox,
            Xfe_S_ox,
            cfg_si_cap;
            rho_silicate=rho_sil,
            rho_metal=rho_met,
            equilibration_fraction=1.0,
        )
        XCm_red = [7.0e4]
        XSm_red = [0.0]
        Xfe_H_red, Xfe_C_red, Xfe_N_red, Xfe_S_red = [0.0], [0.0], [0.0], [0.0]
        M_C_red0 = m_sil * XCm_red[1]
        equilibrate_metal_silicate_volatiles!(
            m,
            0.9,
            0.5,
            2400.0,
            4.0e9,
            -5.5,
            Xfe_bulk,
            Xfem,
            [0.0],
            XCm_red,
            nothing,
            XSm_red,
            Xfe_H_red,
            Xfe_C_red,
            Xfe_N_red,
            Xfe_S_red,
            cfg_si_cap;
            rho_silicate=rho_sil,
            rho_metal=rho_met,
            equilibration_fraction=1.0,
        )
        w_C_red_eq = clamp(Xfe_C_red[1] * 1.0e-6, 0.0, 0.20)
        w_Si_red = Erebus._alloy_equilibrium_composition(
            2400.0, -5.5, 0.0, cfg_si_cap.alloy_ni_wt, w_C_red_eq
        ).w_Si
        c_cap_red_expected = compute_alloy_carbon_saturation_ppmw(
            2400.0, 4.0e9, 0.0; alloy_ni_wt=cfg_si_cap.alloy_ni_wt, w_Si=w_Si_red
        )
        @test w_Si_red > 0.05
        @test isapprox(Xfe_C_red[1], c_cap_red_expected; rtol=1.0e-6)
        @test Xfe_C_red[1] < 0.75 * Xfe_C_ox[1]
        @test isapprox(m_sil * XCm_red[1] + m_met * Xfe_C_red[1], M_C_red0; rtol=1.0e-12)
    end

    @testset "Metal-Silicate Domain Validation Contracts" begin
        m = 1
        Xfe_bulk = [0.2]
        Xfem = [0.1]
        XH2Om = [1.0]
        XCm = [100.0]
        XNm = [10.0]
        XSm = [200.0]
        Xfe_H_m = [0.0]
        Xfe_C_m = [0.0]
        Xfe_N_m = [0.0]
        Xfe_S_m = [0.0]
        cfg = MetalPartitionConfig(; active=true)

        # Negative F_melt must throw DomainError
        @test_throws DomainError equilibrate_metal_silicate_volatiles!(
            m,
            0.5,
            -0.01,
            1500.0,
            1.0e8,
            -2.0,
            Xfe_bulk,
            Xfem,
            XH2Om,
            XCm,
            XNm,
            XSm,
            Xfe_H_m,
            Xfe_C_m,
            Xfe_N_m,
            Xfe_S_m,
            cfg,
        )

        # Negative F_fe must throw DomainError
        @test_throws DomainError equilibrate_metal_silicate_volatiles!(
            m,
            -0.01,
            0.5,
            1500.0,
            1.0e8,
            -2.0,
            Xfe_bulk,
            Xfem,
            XH2Om,
            XCm,
            XNm,
            XSm,
            Xfe_H_m,
            Xfe_C_m,
            Xfe_N_m,
            Xfe_S_m,
            cfg,
        )

        # Non-positive or non-finite temperature
        @test_throws DomainError equilibrate_metal_silicate_volatiles!(
            m,
            0.5,
            0.5,
            0.0,
            1.0e8,
            -2.0,
            Xfe_bulk,
            Xfem,
            XH2Om,
            XCm,
            XNm,
            XSm,
            Xfe_H_m,
            Xfe_C_m,
            Xfe_N_m,
            Xfe_S_m,
            cfg,
        )
        @test_throws DomainError equilibrate_metal_silicate_volatiles!(
            m,
            0.5,
            0.5,
            -100.0,
            1.0e8,
            -2.0,
            Xfe_bulk,
            Xfem,
            XH2Om,
            XCm,
            XNm,
            XSm,
            Xfe_H_m,
            Xfe_C_m,
            Xfe_N_m,
            Xfe_S_m,
            cfg,
        )
        @test_throws DomainError equilibrate_metal_silicate_volatiles!(
            m,
            0.5,
            0.5,
            NaN,
            1.0e8,
            -2.0,
            Xfe_bulk,
            Xfem,
            XH2Om,
            XCm,
            XNm,
            XSm,
            Xfe_H_m,
            Xfe_C_m,
            Xfe_N_m,
            Xfe_S_m,
            cfg,
        )

        # Negative or non-finite pressure
        @test_throws DomainError equilibrate_metal_silicate_volatiles!(
            m,
            0.5,
            0.5,
            1500.0,
            -1.0,
            -2.0,
            Xfe_bulk,
            Xfem,
            XH2Om,
            XCm,
            XNm,
            XSm,
            Xfe_H_m,
            Xfe_C_m,
            Xfe_N_m,
            Xfe_S_m,
            cfg,
        )
        @test_throws DomainError equilibrate_metal_silicate_volatiles!(
            m,
            0.5,
            0.5,
            1500.0,
            Inf,
            -2.0,
            Xfe_bulk,
            Xfem,
            XH2Om,
            XCm,
            XNm,
            XSm,
            Xfe_H_m,
            Xfe_C_m,
            Xfe_N_m,
            Xfe_S_m,
            cfg,
        )

        # Non-finite fO2
        @test_throws DomainError equilibrate_metal_silicate_volatiles!(
            m,
            0.5,
            0.5,
            1500.0,
            1.0e8,
            NaN,
            Xfe_bulk,
            Xfem,
            XH2Om,
            XCm,
            XNm,
            XSm,
            Xfe_H_m,
            Xfe_C_m,
            Xfe_N_m,
            Xfe_S_m,
            cfg,
        )

        # F_melt and F_fe upper bounds (> 1.0)
        @test_throws DomainError equilibrate_metal_silicate_volatiles!(
            m,
            0.5,
            1.2,
            1500.0,
            1.0e8,
            -2.0,
            Xfe_bulk,
            Xfem,
            XH2Om,
            XCm,
            XNm,
            XSm,
            Xfe_H_m,
            Xfe_C_m,
            Xfe_N_m,
            Xfe_S_m,
            cfg,
        )
        @test_throws DomainError equilibrate_metal_silicate_volatiles!(
            m,
            1.2,
            0.5,
            1500.0,
            1.0e8,
            -2.0,
            Xfe_bulk,
            Xfem,
            XH2Om,
            XCm,
            XNm,
            XSm,
            Xfe_H_m,
            Xfe_C_m,
            Xfe_N_m,
            Xfe_S_m,
            cfg,
        )

        # Equilibration fraction bounds
        @test_throws DomainError equilibrate_metal_silicate_volatiles!(
            m,
            0.5,
            0.5,
            1500.0,
            1.0e8,
            -2.0,
            Xfe_bulk,
            Xfem,
            XH2Om,
            XCm,
            XNm,
            XSm,
            Xfe_H_m,
            Xfe_C_m,
            Xfe_N_m,
            Xfe_S_m,
            cfg;
            equilibration_fraction=-0.1,
        )
        @test_throws DomainError equilibrate_metal_silicate_volatiles!(
            m,
            0.5,
            0.5,
            1500.0,
            1.0e8,
            -2.0,
            Xfe_bulk,
            Xfem,
            XH2Om,
            XCm,
            XNm,
            XSm,
            Xfe_H_m,
            Xfe_C_m,
            Xfe_N_m,
            Xfe_S_m,
            cfg;
            equilibration_fraction=1.5,
        )

        # Density bounds
        @test_throws DomainError equilibrate_metal_silicate_volatiles!(
            m,
            0.5,
            0.5,
            1500.0,
            1.0e8,
            -2.0,
            Xfe_bulk,
            Xfem,
            XH2Om,
            XCm,
            XNm,
            XSm,
            Xfe_H_m,
            Xfe_C_m,
            Xfe_N_m,
            Xfe_S_m,
            cfg;
            rho_silicate=0.0,
        )
        @test_throws DomainError equilibrate_metal_silicate_volatiles!(
            m,
            0.5,
            0.5,
            1500.0,
            1.0e8,
            -2.0,
            Xfe_bulk,
            Xfem,
            XH2Om,
            XCm,
            XNm,
            XSm,
            Xfe_H_m,
            Xfe_C_m,
            Xfe_N_m,
            Xfe_S_m,
            cfg;
            rho_metal=-100.0,
        )

        # Zero or sub-threshold melt fraction is a safe no-op
        init_C_val = XCm[1]
        equilibrate_metal_silicate_volatiles!(
            m,
            0.0,
            0.5,
            1500.0,
            1.0e8,
            -2.0,
            Xfe_bulk,
            Xfem,
            XH2Om,
            XCm,
            XNm,
            XSm,
            Xfe_H_m,
            Xfe_C_m,
            Xfe_N_m,
            Xfe_S_m,
            cfg,
        )
        @test isapprox(XCm[1], init_C_val; atol=1.0e-12)
    end

    @testset "Advective Volatile Segregation & Conservation in apply_metal_segregation!" begin
        cfg_sim = default_config()
        coords = GridCoordinates(cfg_sim.grid)
        Ny_val, Nx_val = coords.Ny, coords.Nx

        cfg_core = CoreFormationConfig(;
            percolation_active=true,
            settling_active=true,
            phi_crit_perc=0.05,
            phi_residual=0.01,
            sulfur_fraction=0.05,
            metal_density_mode=:sanloup2000,
        )
        cfg_part = MetalPartitionConfig(; active=true, dynamic_sulfur_density=true)

        nmarks = coords.start_marknum
        (xm, ym, tm, tkm, sxxm, sxym, etavpm, phim, phinewm, pfm0, XWsolidm, XWsolidm0, Fm) = setup_marker_properties(
            nmarks, coords
        )
        Xfem, Xfem0, Xfe_bulk = setup_marker_metal_properties(nmarks)
        (Xfe_H_m, Xfe_C_m, Xfe_N_m, Xfe_S_m) = setup_marker_metal_volatile_properties(
            nmarks;
            initial_h_ppm=15.0,
            initial_c_ppm=400.0,
            initial_n_ppm=40.0,
            initial_s_ppm=50000.0,
        )

        rplanet = cfg_sim.geometry.rplanet
        xc = cfg_sim.geometry.xcenter
        yc = cfg_sim.geometry.ycenter

        for i in 1:nmarks
            frac = i / nmarks
            r_val = 0.6 * rplanet * sqrt(frac)
            theta = 2.0 * pi * frac
            xm[i] = xc + r_val * cos(theta)
            ym[i] = yc + r_val * sin(theta)
            tm[i] = 1 # rock marker
            tkm[i] = 1600.0 # hot
            Fm[i] = 0.50 # silicate melt
            Xfe_bulk[i] = 0.25
            Xfem[i] = 0.25
            Xfe_H_m[i] = 15.0
            Xfe_C_m[i] = 400.0
            Xfe_N_m[i] = 40.0
            Xfe_S_m[i] = 50000.0
        end

        rho_m = cfg_core.rho_metal
        r_floor_part = 0.5e-12 * min(coords.dx, coords.dy)
        w3d_seg = [
            2.0 * max(distance(xm[m], ym[m], xc, yc), r_floor_part) for m in 1:nmarks
        ]
        init_total_metal = sum(Xfe_bulk .* rho_m .* w3d_seg)
        init_total_H = sum(Xfe_bulk .* rho_m .* w3d_seg .* (Xfe_H_m .* 1.0e-6))
        init_total_C = sum(Xfe_bulk .* rho_m .* w3d_seg .* (Xfe_C_m .* 1.0e-6))
        init_total_N = sum(Xfe_bulk .* rho_m .* w3d_seg .* (Xfe_N_m .* 1.0e-6))
        init_total_S = sum(Xfe_bulk .* rho_m .* w3d_seg .* (Xfe_S_m .* 1.0e-6))

        @test init_total_metal > 0.0
        @test init_total_C > 0.0

        gx = zeros(Float64, Ny_val, Nx_val)
        gy = zeros(Float64, Ny_val, Nx_val)
        for j in 1:Nx_val, i in 1:Ny_val
            dx = coords.x[j] - xc
            dy = coords.y[i] - yc
            rm = max(sqrt(dx^2 + dy^2), 1000.0)
            gx[i, j] = -9.81 * (dx / rm)
            gy[i, j] = -9.81 * (dy / rm)
        end
        ETA = fill(1.0e19, Ny_val - 1, Nx_val - 1)

        dt = 1.0e9

        seg_res = apply_metal_segregation!(
            xm,
            ym,
            tm,
            tkm,
            phim,
            Xfe_bulk,
            Xfem,
            nmarks,
            dt,
            cfg_core;
            coords=coords,
            xcenter=xc,
            ycenter=yc,
            rplanet=rplanet,
            gx=gx,
            gy=gy,
            rho_silicate=3300.0,
            eta_silicate=1.0e19,
            ETA=ETA,
            Fm=Fm,
            T_solidus_silicate=1400.0,
            T_liquidus_silicate=1800.0,
            cfg_partition=cfg_part,
            Xfe_H_m=Xfe_H_m,
            Xfe_C_m=Xfe_C_m,
            Xfe_N_m=Xfe_N_m,
            Xfe_S_m=Xfe_S_m,
        )

        @test seg_res.max_v_seg >= 0.0

        final_total_metal = sum(Xfe_bulk .* rho_m .* w3d_seg)
        final_total_H = sum(Xfe_bulk .* rho_m .* w3d_seg .* (Xfe_H_m .* 1.0e-6))
        final_total_C = sum(Xfe_bulk .* rho_m .* w3d_seg .* (Xfe_C_m .* 1.0e-6))
        final_total_N = sum(Xfe_bulk .* rho_m .* w3d_seg .* (Xfe_N_m .* 1.0e-6))
        final_total_S = sum(Xfe_bulk .* rho_m .* w3d_seg .* (Xfe_S_m .* 1.0e-6))

        @test isapprox(final_total_metal, init_total_metal; rtol=1.0e-12)
        @test isapprox(final_total_H, init_total_H; rtol=1.0e-12)
        @test isapprox(final_total_C, init_total_C; rtol=1.0e-12)
        @test isapprox(final_total_N, init_total_N; rtol=1.0e-12)
        @test isapprox(final_total_S, init_total_S; rtol=1.0e-12)

        @test all(x -> x >= 0.0, Xfe_H_m)
        @test all(x -> x >= 0.0, Xfe_C_m)
        @test all(x -> x >= 0.0, Xfe_N_m)
        @test all(x -> x >= 0.0, Xfe_S_m)
    end

    @testset "Compute Core Volatile Budgets & Geochemical Benchmark" begin
        nmarks = 100
        xc = 70000.0
        yc = 70000.0
        rplanet = 50000.0
        xm = fill(xc, nmarks)
        ym = fill(yc, nmarks)
        tm = fill(1, nmarks)

        for i in 1:50
            xm[i] = xc + 3000.0 * (i / 50)
            ym[i] = yc
        end
        for i in 51:100
            xm[i] = xc + 40000.0
            ym[i] = yc
        end

        Xfe_bulk = fill(0.50, nmarks)
        for i in 51:100
            Xfe_bulk[i] = 0.05
        end

        Xfe_H_m = fill(5.0, nmarks)
        Xfe_C_m = fill(350.0, nmarks)
        Xfe_N_m = fill(25.0, nmarks)
        Xfe_S_m = fill(20000.0, nmarks)

        budgets = @inferred(
            compute_core_volatile_budgets(
                xm,
                ym,
                tm,
                Xfe_bulk,
                Xfe_H_m,
                Xfe_C_m,
                Xfe_N_m,
                Xfe_S_m,
                nmarks;
                xcenter=xc,
                ycenter=yc,
                rplanet=rplanet,
                rho_metal=7000.0,
                core_radius_fraction=0.4,
                phi_core_threshold=0.40,
            )
        )

        @test budgets.M_core_metal > 0.0
        @test budgets.M_core_C > 0.0
        @test budgets.M_core_N > 0.0
        @test budgets.M_core_S > 0.0
        @test budgets.M_core_H > 0.0

        @test isapprox(budgets.w_core_C_ppm, 350.0; atol=1.0e-10)
        @test isapprox(budgets.w_core_N_ppm, 25.0; atol=1.0e-10)
        @test isapprox(budgets.w_core_H_ppm, 5.0; atol=1.0e-10)
        @test isapprox(budgets.w_core_S_ppm, 20000.0; atol=1.0e-10)
        @test isapprox(budgets.w_core_S_wtpct, 2.0; atol=1.0e-10)

        @test 20.0 <= budgets.w_core_C_ppm <= 5000.0
        @test 5.0 <= budgets.w_core_N_ppm <= 150.0
        @test 0.1 <= budgets.w_core_S_wtpct <= 10.0
        @test 0.1 <= budgets.w_core_H_ppm <= 50.0
    end

    @testset "Simulation Loop & Checkpoint Round-Trip with Metal Partitioning" begin
        output_dir = mktempdir()
        try
            cfg = SimulationConfig(;
                grid=GridConfig(; Nx=8, Ny=8, xsize=70000.0, ysize=70000.0),
                time=TimeConfig(; n_steps=2, dt_initial=1.0e8),
                thermodynamics=ThermalConfig(;
                    hr_al=true, hr_fe=true, surface_temperature=:insulated
                ),
                melting=MeltingConfig(; active=true),
                coreformation=CoreFormationConfig(;
                    percolation_active=true, settling_active=true, sulfur_fraction=0.10
                ),
                volatiles=VolatilesConfig(;
                    active=true,
                    initial_water_wtpct=0.5,
                    initial_carbon_ppm=100.0,
                    initial_nitrogen_ppm=20.0,
                    initial_sulfur_ppm=500.0,
                ),
                metal_partition=MetalPartitionConfig(;
                    active=true,
                    model_carbon=:li2016,
                    model_nitrogen=:shi2022,
                    initial_metal_c_ppm=10.0,
                    initial_metal_n_ppm=2.0,
                    initial_metal_s_ppm=10000.0,
                ),
                output=OutputConfig(; output_dir=output_dir, savematstep=1),
            )

            res_sim = run_simulation(cfg)
            @test res_sim isa SimulationState

            ckpt1 = joinpath(output_dir, "output_00001.jld2")
            ckpt2 = joinpath(output_dir, "output_00002.jld2")
            @test isfile(ckpt1)
            @test isfile(ckpt2)

            data2 = load_state(ckpt2)
            @test haskey(data2, "Xfe_H_m")
            @test haskey(data2, "Xfe_C_m")
            @test haskey(data2, "Xfe_N_m")
            @test haskey(data2, "Xfe_S_m")
            @test haskey(data2, "core_budgets")
            @test data2["timestep"] == 2

            # Resume from step 1 for 1 step
            cfg_resume = SimulationConfig(;
                grid=cfg.grid,
                time=TimeConfig(; n_steps=2, start_step=2, dt_initial=1.0e8),
                thermodynamics=cfg.thermodynamics,
                melting=cfg.melting,
                coreformation=cfg.coreformation,
                volatiles=cfg.volatiles,
                metal_partition=cfg.metal_partition,
                output=OutputConfig(;
                    output_dir=output_dir, restart_from=ckpt1, savematstep=1
                ),
            )
            res_resume = run_simulation(cfg_resume)
            @test res_resume isa SimulationState
            @test isfile(ckpt2)

            # Verify JLD2 checkpoint configuration reconstruction (_upgrade_reconstructed_config)
            upgraded_cfg = Erebus._upgrade_reconstructed_config(cfg)
            @test upgraded_cfg isa SimulationConfig
            @test upgraded_cfg.metal_partition.model_carbon === :li2016
            @test Erebus._upgrade_reconstructed_config("not_a_cfg") === nothing

            legacy_mp = (;
                active=true,
                model_carbon=:grewal2019,
                model_nitrogen=:grewal2019,
                model_hydrogen=:clesi2018,
                model_sulfur=:boujibar2014,
                D_C_const=420.0,
            )
            legacy_raw = (;
                grid=cfg.grid,
                geometry=cfg.geometry,
                time=cfg.time,
                volatiles=cfg.volatiles,
                metal_partition=legacy_mp,
            )
            upgraded_legacy = @test_logs (
                :warn,
                "Checkpoint metal_partition.model_carbon=:grewal2019 mapped to :li2016",
            ) (
                :warn,
                "Checkpoint metal_partition.model_nitrogen=:grewal2019 mapped to :shi2022",
            ) (
                :warn,
                "Checkpoint metal_partition.model_hydrogen=:clesi2018 now evaluates calibrated Clesi et al. (2018) equations",
            ) (
                :warn,
                "Checkpoint metal_partition.model_sulfur=:boujibar2014 now evaluates calibrated Boujibar et al. (2014) equations",
            ) Erebus._upgrade_reconstructed_config(legacy_raw)
            @test upgraded_legacy isa SimulationConfig
            @test upgraded_legacy.metal_partition.model_carbon === :li2016
            @test upgraded_legacy.metal_partition.model_nitrogen === :shi2022
            @test upgraded_legacy.metal_partition.model_hydrogen === :clesi2018
            @test isapprox(upgraded_legacy.metal_partition.D_C_const, 420.0; atol=1.0e-12)
            @test isapprox(upgraded_legacy.metal_partition.silicate_nbot, 2.2; atol=1.0e-12)
            @test !upgraded_legacy.metal_partition.dynamic_saturation_caps

            fischer_raw = (;
                grid=cfg.grid,
                geometry=cfg.geometry,
                time=cfg.time,
                volatiles=cfg.volatiles,
                metal_partition=(; active=true, model_carbon=:fischer2020),
            )
            upgraded_fischer = @test_logs (
                :warn,
                "Checkpoint metal_partition.model_carbon=:fischer2020 mapped to :li2016",
            ) Erebus._upgrade_reconstructed_config(fischer_raw)
            @test upgraded_fischer.metal_partition.model_carbon === :li2016
            @test !upgraded_fischer.metal_partition.dynamic_saturation_caps

            # Authentic JLD2 ReconstructedMutable checkpoint deserialization and restart guard
            ckpt_recon = joinpath(output_dir, "reconstructed_schema.jld2")
            raw_ckpt1 = JLD2.load(ckpt1)
            m_old = Module(:PreCalibSchemaMock)
            Core.eval(m_old, :(struct PreCalibMP
                active::Bool
                model_carbon::Symbol
                model_nitrogen::Symbol
                model_hydrogen::Symbol
                model_sulfur::Symbol
                D_C_const::Float64
            end))
            Core.eval(m_old, :(struct PreCalibCfg
                grid::Any
                geometry::Any
                time::Any
                thermodynamics::Any
                melting::Any
                coreformation::Any
                volatiles::Any
                metal_partition::PreCalibMP
                output::Any
            end))
            old_mp_inst = Base.invokelatest(
                Base.invokelatest(getfield, m_old, :PreCalibMP),
                true,
                :grewal2019,
                :grewal2019,
                :tagawa2021,
                :suer2017,
                500.0,
            )
            old_cfg_inst = Base.invokelatest(
                Base.invokelatest(getfield, m_old, :PreCalibCfg),
                cfg.grid,
                cfg.geometry,
                cfg.time,
                cfg.thermodynamics,
                cfg.melting,
                cfg.coreformation,
                cfg.volatiles,
                old_mp_inst,
                cfg.output,
            )
            raw_ckpt1["cfg"] = old_cfg_inst
            JLD2.save(ckpt_recon, raw_ckpt1)
            _, _, saved_no_override = load_simulation_state(ckpt_recon)
            @test !saved_no_override.metal_partition.dynamic_saturation_caps
            @test_throws Erebus.CheckpointError load_simulation_state(
                ckpt_recon; cfg=cfg_resume, force_restart_config=false
            )
            st_forced, _, eff_up = load_simulation_state(
                ckpt_recon; cfg=cfg_resume, force_restart_config=true
            )
            @test st_forced isa SimulationState
            @test eff_up.metal_partition.dynamic_saturation_caps
        finally
            rm(output_dir; recursive=true, force=true)
        end
    end

    @testset "3D Spherical Volume Weighting for Core Budgets" begin
        # Shipped grid lattice with 65x65 nodes and 4x4 markers per cell
        coords = GridCoordinates(65, 65; xsize=140_000.0, ysize=140_000.0, Nxmc=4, Nymc=4)
        R_planet = 50_000.0
        R_core = 0.5 * R_planet
        rho_metal = 7000.0
        xc, yc = coords.xcenter, coords.ycenter
        dxm, dym = coords.dxm, coords.dym
        tol_lattice = 2.0 * dxm / R_core

        xm = Float64[]
        ym = Float64[]
        tm = Int[]
        Xfe_bulk_core = Float64[]
        Xfe_bulk_shell = Float64[]
        Xfe_H_m = Float64[]
        Xfe_C_m = Float64[]
        Xfe_N_m = Float64[]
        Xfe_S_m = Float64[]

        r_inner = 0.9 * R_planet

        for jm in 1:coords.Nxm, im in 1:coords.Nym
            x = dxm / 2.0 + (jm - 1) * dxm
            y = dym / 2.0 + (im - 1) * dym
            r = hypot(x - xc, y - yc)
            if r <= R_planet
                push!(xm, x)
                push!(ym, y)
                push!(tm, 1)
                push!(Xfe_bulk_core, r <= R_core ? 1.0 : 0.0)
                push!(Xfe_bulk_shell, (r >= r_inner && r <= R_planet) ? 1.0 : 0.0)
                push!(Xfe_H_m, 10.0)
                push!(Xfe_C_m, 200.0)
                push!(Xfe_N_m, 30.0)
                push!(Xfe_S_m, 15000.0)
            end
        end
        marknum = length(xm)
        w3d_m = [marker_out_of_plane_length(xm[m], ym[m], xc, yc) for m in 1:marknum]

        # Test 1: Core of radius 0.5R with metal fraction 1 returns (4/3)*pi*(0.5R)^3*rho_metal
        exact_core_mass = (4.0 / 3.0) * pi * R_core^3 * rho_metal
        wrong_core_mass_2d = 2.0 * exact_core_mass
        budgets_core = compute_core_volatile_budgets(
            xm,
            ym,
            tm,
            Xfe_bulk_core,
            Xfe_H_m,
            Xfe_C_m,
            Xfe_N_m,
            Xfe_S_m,
            marknum;
            coords=coords,
            w3d_m=w3d_m,
            xcenter=xc,
            ycenter=yc,
            rplanet=R_planet,
            rho_metal=rho_metal,
            core_radius_fraction=0.5,
        )
        @test isapprox(budgets_core.M_core_metal, exact_core_mass; rtol=tol_lattice)
        @test abs(budgets_core.M_core_metal - wrong_core_mass_2d) > 0.5 * exact_core_mass
        @test 1.0e17 < budgets_core.M_core_metal < 1.0e18

        # Test 2: Metal confined to shell 0.9R..R yields metal mass matching analytic shell volume * rho_metal to 1%
        exact_shell_mass = (4.0 / 3.0) * pi * (R_planet^3 - r_inner^3) * rho_metal
        # 2D area fraction is (1 - 0.9^2) = 0.19 vs 3D spherical shell fraction (1 - 0.9^3) = 0.271.
        wrong_shell_mass_2d = (0.19 / 0.271) * exact_shell_mass
        budgets_shell = compute_core_volatile_budgets(
            xm,
            ym,
            tm,
            Xfe_bulk_shell,
            Xfe_H_m,
            Xfe_C_m,
            Xfe_N_m,
            Xfe_S_m,
            marknum;
            coords=coords,
            w3d_m=w3d_m,
            xcenter=xc,
            ycenter=yc,
            rplanet=R_planet,
            rho_metal=rho_metal,
            core_radius_fraction=0.5,
        )
        @test isapprox(budgets_shell.M_total_metal, exact_shell_mass; rtol=0.01)
        @test abs(budgets_shell.M_total_metal - wrong_shell_mass_2d) >
            0.1 * exact_shell_mass
        @test 5.0e17 < budgets_shell.M_total_metal < 2.0e18

        # Test 3: DomainError for rplanet <= 0.0, and zero markers inside planet returns zeros
        @test_throws DomainError compute_core_volatile_budgets(
            xm,
            ym,
            tm,
            Xfe_bulk_core,
            Xfe_H_m,
            Xfe_C_m,
            Xfe_N_m,
            Xfe_S_m,
            marknum;
            coords=coords,
            rplanet=-1000.0,
        )
        @test_throws DomainError compute_core_volatile_budgets(
            xm,
            ym,
            tm,
            Xfe_bulk_core,
            Xfe_H_m,
            Xfe_C_m,
            Xfe_N_m,
            Xfe_S_m,
            marknum;
            coords=coords,
            rplanet=0.0,
        )

        # Empty planet bounds returns zeroed budgets
        empty_budgets = compute_core_volatile_budgets(
            [200_000.0],
            [200_000.0],
            [1],
            [1.0],
            [0.0],
            [0.0],
            [0.0],
            [0.0],
            1;
            coords=coords,
            xcenter=xc,
            ycenter=yc,
            rplanet=R_planet,
        )
        @test iszero(empty_budgets.M_core_metal)
        @test iszero(empty_budgets.M_total_metal)
        @test iszero(empty_budgets.M_core_C)
        @test iszero(empty_budgets.w_core_C_ppm)

        # DimensionMismatch when w3d_m is shorter than marknum
        @test_throws DimensionMismatch compute_core_volatile_budgets(
            xm,
            ym,
            tm,
            Xfe_bulk_core,
            Xfe_H_m,
            Xfe_C_m,
            Xfe_N_m,
            Xfe_S_m,
            marknum;
            coords=coords,
            w3d_m=w3d_m[1:(marknum - 1)],
            rplanet=R_planet,
        )

        # Test 4: compute_regional_mineral_modes domain errors, dimension checks, and analytical mass
        @test_throws DimensionMismatch compute_regional_mineral_modes(
            xm,
            ym,
            tm,
            fill(1200.0, marknum),
            Xfe_bulk_core,
            Xfe_S_m,
            Xfe_C_m,
            Xfe_N_m,
            marknum;
            coords=coords,
            w3d_m=w3d_m[1:(marknum - 1)],
            rplanet=R_planet,
        )
        @test_throws DomainError compute_regional_mineral_modes(
            xm,
            ym,
            tm,
            fill(1200.0, marknum),
            Xfe_bulk_core,
            Xfe_S_m,
            Xfe_C_m,
            Xfe_N_m,
            marknum;
            coords=coords,
            rplanet=-500.0,
        )
        @test_throws DomainError compute_regional_mineral_modes(
            xm,
            ym,
            tm,
            fill(1200.0, marknum),
            Xfe_bulk_core,
            Xfe_S_m,
            Xfe_C_m,
            Xfe_N_m,
            marknum;
            coords=coords,
            rplanet=0.0,
        )

        modes_core = compute_regional_mineral_modes(
            xm,
            ym,
            tm,
            fill(1200.0, marknum),
            Xfe_bulk_core,
            Xfe_S_m,
            Xfe_C_m,
            Xfe_N_m,
            marknum;
            coords=coords,
            w3d_m=w3d_m,
            xcenter=xc,
            ycenter=yc,
            rplanet=R_planet,
            rho_metal=rho_metal,
            cfg=PhaseTrackingConfig(r_core_norm=0.5, r_mantle_norm=0.85),
        )
        @test isapprox(modes_core.M_core_metal, exact_core_mass; rtol=tol_lattice)
        @test isapprox(modes_core.M_total_metal, exact_core_mass; rtol=tol_lattice)
        @test iszero(modes_core.M_mantle_metal)
        @test iszero(modes_core.M_crust_metal)

        empty_modes = compute_regional_mineral_modes(
            [200_000.0],
            [200_000.0],
            [1],
            [1200.0],
            [1.0],
            [0.0],
            [0.0],
            [0.0],
            1;
            coords=coords,
            xcenter=xc,
            ycenter=yc,
            rplanet=R_planet,
        )
        @test iszero(empty_modes.M_total_metal)
        @test iszero(empty_modes.M_core_metal)
        @test iszero(empty_modes.M_mantle_metal)
        @test iszero(empty_modes.M_crust_metal)
    end
end
