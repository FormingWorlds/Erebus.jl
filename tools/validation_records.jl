using TOML
using Printf
using SHA

include(joinpath(@__DIR__, "pore_heat_record.jl"))

const DEFAULT_RECORDS_DIR = normpath(joinpath(@__DIR__, "..", "benchmarks", "records"))
const VALIDATION_DOCS_DIR = normpath(joinpath(@__DIR__, "..", "docs", "src"))

const REQUIRED_METADATA_KEYS = (
    "id",
    "title",
    "src_commit",
    "timestamp_utc",
    "julia_version",
    "config_sha256",
    "reference_type",
    "reference_citation",
)

# The CI record of the melting shell and its suite record at Nx 129 share the keys.
const MELTING_SHELL_CONFIG_KEYS = (
    "Nx",
    "Nr_reference",
    "n_steps",
    "dt_yr",
    "t_form_yr",
    "phi_init",
    "porosity_model",
    "R_planet_m",
    "L_box_m",
    "ratio_al",
    "L_melt_J_kg",
    "T_solidus_K",
    "T_liquidus_K",
    "rho_melt_kg_m3",
    "rhocp_rock_J_m3K",
    "k_rock_W_mK",
    "T_space_K",
    "surface_temperature",
    "tmax_l2_T_min_K",
    "melt_radius_atol_cells",
    "seed",
    "spherical_metric",
    "spherical_flow",
)

const MAGMA_OCEAN_CONDUCTIVITY_CONFIG_KEYS = (
    "Nx",
    "Nr_reference",
    "n_steps",
    "dt_yr",
    "t_form_yr",
    "phi_init",
    "porosity_model",
    "R_planet_m",
    "L_box_m",
    "ratio_al",
    "L_melt_J_kg",
    "T_solidus_K",
    "T_liquidus_K",
    "rho_melt_kg_m3",
    "soft_turbulence",
    "turb_exponent",
    "eta_fluid_silicate_Pa_s",
    "F_turb_start",
    "F_turb_end",
    "etamin_Pa_s",
    "rhocp_rock_J_m3K",
    "k_rock_W_mK",
    "T_space_K",
    "surface_temperature",
    "tmax_l2_T_min_K",
    "radius_atol_cells",
    "seed",
    "spherical_metric",
    "spherical_flow",
)

const CORE_FORMATION_CONFIG_KEYS = (
    "Nx",
    "Nr_reference",
    "n_steps",
    "dt_yr",
    "t_form_yr",
    "phi_init",
    "porosity_model",
    "R_planet_m",
    "L_box_m",
    "ratio_al",
    "Xfe_bulk",
    "rho_metal_kg_m3",
    "rho_metal_solid_kg_m3",
    "L_metal_J_kg",
    "T_eutectic_K",
    "dT_metal_K",
    "k_metal_W_mK",
    "rhocp_metal_J_m3K",
    "k_metal_ref_m2",
    "phi_crit_perc",
    "phi_residual",
    "phi_pack",
    "droplet_diameter_m",
    "hindered_exponent",
    "F_settle_start",
    "F_perc_end",
    "max_subcycles",
    "L_melt_J_kg",
    "T_solidus_K",
    "T_liquidus_K",
    "etasolid_Pa_s",
    "etamin_Pa_s",
    "eta_fluid_silicate_Pa_s",
    "T_space_K",
    "seed",
    "spherical_metric",
    "spherical_flow",
)

const CORE_FORMATION_SUITE_CONFIG_KEYS = (
    "tags",
    "Nx",
    "R_planet_m",
    "L_box_m",
    "t_form_myr",
    "phi_init",
    "n_steps",
    "dt_yr",
    "dT_max_K",
    "dt_yr_reference_rainout",
    "Nr_reference",
    "Xfe_bulk",
    "k_metal_ref_m2",
    "droplet_diameter_m",
    "etasolid_Pa_s",
    "etamin_Pa_s",
    "eta_fluid_silicate_Pa_s",
    "seed",
    "porosity_model",
    "spherical_metric",
    "spherical_flow",
)

const ICE_HYDRATION_CONFIG_KEYS = (
    "Nx",
    "Nr_reference",
    "n_steps",
    "dt_yr",
    "t_form_yr",
    "phi_init",
    "porosity_model",
    "R_planet_m",
    "L_box_m",
    "ratio_al",
    "T_melt_ice_K",
    "dT_ice_K",
    "L_ice_J_kg",
    "rho_ice_kg_m3",
    "ice_latent_heat",
    "equilibrium_mode",
    "dT_dehydration_K",
    "delta_H_J_mol",
    "delta_S_J_molK",
    "hydration_mode",
    "dehydration_mode",
    "dtreaction_hydration_yr",
    "dtreaction_dehydration_yr",
    "k_rock_W_mK",
    "k_fluid_W_mK",
    "rhocp_rock_J_m3K",
    "rhocp_fluid_J_m3K",
    "T_space_K",
    "surface_temperature",
    "radius_atol_cells",
    "seed",
    "spherical_metric",
    "spherical_flow",
)

const ICE_HYDRATION_SUITE_CONFIG_KEYS = (
    "tags",
    "Nx",
    "R_planet_m",
    "L_box_m",
    "t_form_myr",
    "phi_init",
    "n_steps",
    "hydration_mode",
    "dt_yr",
    "Nr_reference",
    "dT_ice_K",
    "L_ice_J_kg",
    "rho_ice_kg_m3",
    "equilibrium_mode",
    "dT_dehydration_K",
    "delta_H_J_mol",
    "delta_S_J_molK",
    "T_space_K",
    "seed",
    "porosity_model",
    "spherical_metric",
    "spherical_flow",
)

const HYDROTHERMAL_FLOW_CONFIG_KEYS = (
    "Nx",
    "Nr_polar",
    "Ntheta_polar",
    "n_steps",
    "dt_yr",
    "Ra_subcritical",
    "Ra_supercritical",
    "R_planet_m",
    "L_box_m",
    "phi_init",
    "porosity_model",
    "T_surface_K",
    "dT_conductive_K",
    "k_rock_W_mK",
    "k_fluid_W_mK",
    "rhocp_rock_J_m3K",
    "rhocp_fluid_J_m3K",
    "alpha_fluid_1_K",
    "mu_fluid_Pa_s",
    "eta_solid_Pa_s",
    "k_air_m2",
    "surface_temperature",
    "seed",
    "spherical_metric",
    "spherical_flow",
)

const HYDROTHERMAL_FLOW_SUITE_CONFIG_KEYS = (
    "tags",
    "Nx_grid_pair",
    "R_planet_m",
    "L_box_m",
    "phi_init",
    "sweep_permeabilities_m2",
    "sweep_t_form_myr",
    "sweep_t_end_myr",
    "geom_Ra_sph",
    "geom_seeds",
    "geom_arms",
    "Nr_polar",
    "Ntheta_polar",
    "Nr_chond_polar",
    "Ntheta_chond_polar",
    "porosity_model",
    "hydrothermal_subgrid_active",
)

const VOLATILE_TRANSPORT_CONFIG_KEYS = (
    "Nx",
    "Nr_reference",
    "n_steps",
    "dt_yr",
    "t_form_yr",
    "R_planet_m",
    "L_box_m",
    "ratio_al",
    "Xfe_bulk",
    "rho_silicate_kg_m3",
    "rho_metal_kg_m3",
    "rho_metal_solid_kg_m3",
    "L_metal_J_kg",
    "L_melt_J_kg",
    "T_eutectic_K",
    "T_solidus_K",
    "T_liquidus_K",
    "k_metal_ref_m2",
    "droplet_diameter_m",
    "max_subcycles",
    "fO2_delta_IW",
    "initial_water_wtpct",
    "initial_carbon_ppm",
    "initial_nitrogen_ppm",
    "initial_sulfur_ppm",
    "F_melt_threshold",
    "degas_depth_fraction",
    "graphite_saturation",
    "atmosphere_mode",
    "crossover_active",
    "T_ambient_K",
    "T_exobase_K",
    "etasolid_Pa_s",
    "etamin_Pa_s",
    "eta_fluid_silicate_Pa_s",
    "porosity_model",
    "seed",
    "spherical_metric",
    "spherical_flow",
)

const VOLATILE_TRANSPORT_SUITE_CONFIG_KEYS = (
    "tags",
    "case_specs",
    "Nx_grid_triplet",
    "dt_yr",
    "dt_half_yr",
    "R_planet_m",
    "L_box_m",
    "mo_sweep_t_form_myr",
    "hyd_sweep_t_form_myr",
    "escape_sweep_R_planet_km",
    "Nr_reference",
    "Nr_hydrous_reference",
    "hyd_n_steps_2d_cap",
    "Xfe_bulk",
    "fO2_delta_IW",
    "initial_water_wtpct",
    "initial_carbon_ppm",
    "initial_nitrogen_ppm",
    "initial_sulfur_ppm",
    "F_melt_threshold",
    "degas_depth_fraction",
    "hyd_XW_init",
    "hyd_phi_init",
    "hyd_phimin",
    "hyd_k_rock_m2",
    "hyd_k_vent_m2",
    "T_ambient_K",
    "T_exobase_K",
    "porosity_model",
    "seed",
    "spherical_metric",
    "spherical_flow",
)

const ACCRETION_TELESCOPING_CONFIG_KEYS = (
    "Nx_init",
    "Nx_final",
    "Nr_reference",
    "n_steps",
    "dt_yr",
    "t_start_myr",
    "t_duration_myr",
    "R_initial_m",
    "R_target_m",
    "L_box_init_m",
    "L_box_final_m",
    "accretion_mode",
    "telescoping_active",
    "r_threshold_fraction",
    "phi_accreted",
    "rho_bulk_kg_m3",
    "cp_rock_J_kgK",
    "h_impact",
    "ratio_al",
    "T_ambient_K",
    "T_melt_ice_K",
    "dT_ice_K",
    "L_ice_J_kg",
    "delta_H_J_mol",
    "dT_dehydration_K",
    "porosity_model",
    "seed",
    "spherical_metric",
    "spherical_flow",
)

const ACCRETION_TELESCOPING_SUITE_CONFIG_KEYS = (
    "tags",
    "case_specs",
    "Nx_grid_triplet",
    "dt_yr",
    "dt_half_yr",
    "R_initial_m",
    "R_target_m",
    "L_box_init_m",
    "L_box_final_m",
    "duration_sweep_myr",
    "Nr_reference",
    "phi_accreted",
    "rho_bulk_kg_m3",
    "ratio_al",
    "T_ambient_K",
    "embryo_R_initial_m",
    "embryo_R_target_m",
    "embryo_h_impact",
    "porosity_model",
    "seed",
    "spherical_metric",
    "spherical_flow",
)

const I2ELVIS_CROSSCODE_CONFIG_KEYS = (
    "Nx",
    "Nr_reference",
    "n_steps",
    "dt_yr",
    "R_planet_m",
    "L_box_m",
    "t_form_yr",
    "phi_init_l1",
    "surface_temperature",
    "gravity_mode_disk",
    "sinter_A_Pa_n_s",
    "sinter_E_act_J_mol",
    "grain_radius_m",
    "eta_min_Pa_s",
    "ratio_al",
    "f_al_matched",
    "E_al_matched_J",
    "t_half_al_matched_s",
    "rho_sil_kg_m3",
    "cp_sil_J_kgK",
    "k_sil_W_mK",
    "k_air_W_mK",
    "rhocp_air_J_m3K",
    "T_space_K",
    "seed",
    "i2elvis_reference_sha",
)

const I2ELVIS_CROSSCODE_SUITE_CONFIG_KEYS = (
    "tags",
    "cases_spec",
    "i2elvis_reference_sha",
    "baselines",
    "baselines_spec",
    "Nx_canonical",
    "Nx_convergence",
    "dt_yr",
    "dt_half_yr",
    "Nr_reference",
    "phi_init_l1",
    "ratio_al",
    "f_al_matched_l0",
    "f_al_matched_l3",
    "E_al_matched_J",
    "t_half_al_matched_s",
    "rho_sil_kg_m3",
    "cp_sil_l0_J_kgK",
    "cp_sil_l2_J_kgK",
    "k_sil_W_mK",
    "k_metal_W_mK",
    "T_space_K",
    "T_solidus_K",
    "T_liquidus_K",
    "L_melt_J_kg",
    "turb_exponent",
    "eta_min_Pa_s",
    "seed",
)

const SPHERE_L16_3D_CONFIG_KEYS = (
    "Nx",
    "Nr_reference",
    "R_planet_m",
    "L_box_m",
    "t_form_geom_yr",
    "dt_geom_yr",
    "n_steps_geom",
    "t_form_solid_yr",
    "t_form_magma_yr",
    "dt_l16_yr",
    "n_steps_l16",
    "phi_init_l16",
    "grain_radius_m",
    "T_sinter_K",
    "sinter_A_Pa_n_s",
    "sinter_E_act_J_mol",
    "sinter_n",
    "ratio_al_matched",
    "ratio_al_l16",
    "rho_sil_kg_m3",
    "rho_melt_kg_m3",
    "cp_sil_J_kgK",
    "k_sil_W_mK",
    "T_space_K",
    "T_solidus_K",
    "T_liquidus_K",
    "L_melt_J_kg",
    "turb_exponent",
    "eta_fluid_silicate_Pa_s",
    "eta_min_Pa_s",
    "seed",
)

const SPHERE_L16_3D_SUITE_CONFIG_KEYS = (
    "tags",
    "cases_spec",
    "L_box_factor",
    "L_box_factor_large_molten",
    "Nr_reference",
    "grain_radius_m",
    "T_sinter_K",
    "sinter_A_Pa_n_s",
    "sinter_E_act_J_mol",
    "sinter_n",
    "ratio_al_matched",
    "ratio_al_l16",
    "rho_sil_kg_m3",
    "rho_melt_kg_m3",
    "cp_sil_J_kgK",
    "k_sil_W_mK",
    "T_space_K",
    "T_solidus_K",
    "T_liquidus_K",
    "L_melt_J_kg",
    "turb_exponent",
    "eta_fluid_silicate_Pa_s",
    "F_turb_start",
    "F_turb_end",
    "eta_min_Pa_s",
    "l16_fixed_box_m",
    "l16_grid3d_nodes",
    "seed",
)

const AQUEOUS_ISOTOPES_CONFIG_KEYS = (
    "Nx",
    "R_planet_m",
    "L_box_m",
    "T_init_rock_K",
    "T_init_air_K",
    "w_salt_brine",
    "T_eutectic_brine_K",
    "n_steps",
    "dt_yr",
    "path_length_m",
    "inner_shell_frac",
    "seed",
    "spherical_metric",
    "spherical_flow",
)

const REQUIRED_CONFIG_KEYS = Dict{String,NTuple{N,String} where N}(
    "pore_heat" => (
        "shells",
        "nodes",
        "start_Myr",
        "duration_Myr",
        "pore_properties",
        "archive",
        "late_Myr",
        "late_shares",
        "driver_sha256",
        "binaries",
        "coarser_shares",
        "commands",
        "c_source",
        "c_sha256",
        "external",
    ),
    "spherical_conduction" => (
        "Nx_coarse",
        "Nx_fine",
        "n_steps",
        "dt_yr",
        "R_planet_m",
        "L_box_m",
        "k_W_mK",
        "rho_kg_m3",
        "cp_J_kgK",
        "T_surf_K",
        "H_steady_W_m3",
        "spherical_metric",
        "spherical_flow",
        "reg_cells",
        "disk_enabled",
    ),
    "spherical_compaction" => (
        "Nx",
        "R_planet_m",
        "L_box_m",
        "mu_f_Pa_s",
        "k_m2",
        "phi",
        "delta_m",
        "zeta_Pa_s",
        "eta_ratio",
        "eta_air_Pa_s",
        "Pe_R_Pa",
        "k_vent_m2",
        "T_surf_K",
        "P_amb_Pa",
        "dt_yr",
        "inner_fraction",
        "spherical_metric",
        "darcy_elimination",
    ),
    "spherical_darcy_flow" => (
        "Nx",
        "R_planet_m",
        "L_box_m",
        "mu_f_Pa_s",
        "k_m2",
        "k_core_m2",
        "a_jump_m",
        "S_source_per_s",
        "phi",
        "eta_solid_Pa_s",
        "k_vent_m2",
        "T_surf_K",
        "P_amb_Pa",
        "inner_fraction",
        "spherical_metric",
        "darcy_elimination",
    ),
    "spherical_pressure_diffusion" => (
        "Nx",
        "R_planet_m",
        "L_box_m",
        "mu_f_Pa_s",
        "k_m2",
        "phi",
        "beta_phi_per_Pa",
        "beta_s_per_Pa",
        "beta_s_alt_per_Pa",
        "beta_f_per_Pa",
        "storage_per_Pa",
        "kbw",
        "P0_Pa",
        "P_amb_Pa",
        "k_vent_m2",
        "T_surf_K",
        "eta_rock_Pa_s",
        "shear_modulus_Pa",
        "tau_end",
        "n_steps",
        "dt_s",
        "inner_fraction",
        "spherical_metric",
        "darcy_elimination",
    ),
    "spherical_momentum" => (
        "Nx",
        "R_planet_m",
        "L_box_m",
        "eta_Pa_s",
        "eta_zeta_ratio",
        "phi",
        "k_m2",
        "mu_f_Pa_s",
        "rho_kg_m3",
        "rho_f_kg_m3",
        "shear_modulus_Pa",
        "F0_N_m3",
        "U0_m_s",
        "b_power",
        "c_power",
        "eta_zeta_ratio_c",
        "P_amb_c_Pa",
        "dt_yr",
        "P_amb_Pa",
        "fit_rho_min",
        "fit_rho_max",
        "fit_degree",
        "spherical_metric",
        "darcy_elimination",
    ),
    "porous_shell" => (
        "Nx",
        "Nr_reference",
        "n_steps",
        "dt_yr",
        "t_form_yr",
        "phi_init",
        "porosity_model",
        "R_planet_m",
        "L_box_m",
        "ratio_al",
        "k_rock_W_mK",
        "k_air_W_mK",
        "rhocp_rock_J_m3K",
        "rhocp_air_J_m3K",
        "T_space_K",
        "shell_dphi",
        "shell_depth_rel_bound",
        "seed",
        "spherical_metric",
        "spherical_flow",
    ),
    "porous_shell_suite" => (
        "tags",
        "Nx",
        "t_form_myr",
        "phi_init",
        "n_steps",
        "air_matched",
        "k_air_W_mK",
        "dt_yr",
        "Nr_reference",
        "R_planet_m",
        "L_box_m",
        "seed",
        "porosity_model",
        "shell_dphi",
        "shell_depth_rel_bound",
        "tmax_rel_l2_limit",
        "tmax_nx_min",
        "spherical_metric",
        "spherical_flow",
    ),
    "melting_shell" => MELTING_SHELL_CONFIG_KEYS,
    "melting_shell_suite" => MELTING_SHELL_CONFIG_KEYS,
    "magma_ocean_conductivity" => MAGMA_OCEAN_CONDUCTIVITY_CONFIG_KEYS,
    "magma_ocean_conductivity_suite" => MAGMA_OCEAN_CONDUCTIVITY_CONFIG_KEYS,
    "core_formation" => CORE_FORMATION_CONFIG_KEYS,
    "core_formation_suite" => CORE_FORMATION_SUITE_CONFIG_KEYS,
    "ice_hydration" => ICE_HYDRATION_CONFIG_KEYS,
    "ice_hydration_suite" => ICE_HYDRATION_SUITE_CONFIG_KEYS,
    "hydrothermal_flow" => HYDROTHERMAL_FLOW_CONFIG_KEYS,
    "hydrothermal_flow_suite" => HYDROTHERMAL_FLOW_SUITE_CONFIG_KEYS,
    "volatile_transport" => VOLATILE_TRANSPORT_CONFIG_KEYS,
    "volatile_transport_suite" => VOLATILE_TRANSPORT_SUITE_CONFIG_KEYS,
    "accretion_telescoping" => ACCRETION_TELESCOPING_CONFIG_KEYS,
    "accretion_telescoping_suite" => ACCRETION_TELESCOPING_SUITE_CONFIG_KEYS,
    "i2elvis_crosscode" => I2ELVIS_CROSSCODE_CONFIG_KEYS,
    "i2elvis_crosscode_suite" => I2ELVIS_CROSSCODE_SUITE_CONFIG_KEYS,
    "sphere_l16_3d" => SPHERE_L16_3D_CONFIG_KEYS,
    "sphere_l16_3d_suite" => SPHERE_L16_3D_SUITE_CONFIG_KEYS,
    "aqueous_isotopes" => AQUEOUS_ISOTOPES_CONFIG_KEYS,
)

const REQUIRED_METRIC_KEYS = (
    "id",
    "case",
    "description",
    "nx",
    "value",
    "reference",
    "atol",
    "rtol",
    "comparison",
    "units",
    "status",
)

"""
Reason of the volatile metrics that miss their limit (see `KNOWN_FAILURES`).
"""
const THICK_LID_REASON = "On the grid the cold lid of the body is up to 1 cell thicker than in the 1-D model. The zone that melts and loses its gas is then smaller: 16 % of its volume at Nx = 65. The relative difference falls with each finer grid."

const SPHERE_DEFICIT_REASON = "The deficit decreases from 33 to 129 nodes. Its cause is unknown."

"""
Metrics that miss their limit for a known reason, as
`(record id, metric id, comparison, value, band, reason)`.

The limit stays as it is. The record holds the status `"KNOWN FAIL"` and the reason under
`known_failure`. The reason explains one value: a metric further than `band` from `value` is an
error, and so is one that meets its limit again, so that the entry is taken out. The metric
must stand in its record, with the comparison named here and a tolerance above 0.
"""
const KNOWN_FAILURES = (
    ("pore_heat", "nodes_33", "isapprox", 0.63, 0.005, SPHERE_DEFICIT_REASON),
    ("pore_heat", "nodes_65", "isapprox", 0.66, 0.005, SPHERE_DEFICIT_REASON),
    ("pore_heat", "nodes_129", "isapprox", 0.68, 0.005, SPHERE_DEFICIT_REASON),
    (
        "i2elvis_crosscode_suite",
        "rcore_frac_erebus_l3_small_nx101",
        "isapprox",
        0.0,
        1.0e-6,
        "The centre of the 10 km body peaks near 1224 K, 11 K above the start of melting of the metal. Less than a quarter of the metal is then liquid, 4.6 % of the volume. This is just below the 5 % at which it percolates, so no core forms.",
    ),
    (
        "core_formation_suite",
        "rainout_depleted_xfe_nx65",
        "le_atol",
        0.0155,
        0.004,
        "With cells of 1.9 km the outer mantle peaks a few kelvin colder than in the 1-D model. Metal stays trapped from a radius of 40 km outwards and not from 45 km, and its inner edge lies in the band from 34 to 40 km.",
    ),
    ("volatile_transport", "f_core_C_nx65", "isapprox", 0.5470, 0.0138, THICK_LID_REASON),
    ("volatile_transport", "f_outgas_C_nx65", "isapprox", 0.0194, 0.0014, THICK_LID_REASON),
    ("volatile_transport", "f_outgas_N_nx65", "isapprox", 0.0701, 0.002, THICK_LID_REASON),
    (
        "volatile_transport_suite",
        "f_core_C_nx33",
        "isapprox",
        0.4894,
        0.025,
        THICK_LID_REASON,
    ),
    (
        "volatile_transport_suite",
        "f_core_S_nx33",
        "isapprox",
        0.4528,
        0.025,
        THICK_LID_REASON,
    ),
    (
        "volatile_transport_suite",
        "f_outgas_H_nx33",
        "isapprox",
        0.3805,
        0.03,
        THICK_LID_REASON,
    ),
    (
        "volatile_transport_suite",
        "f_outgas_C_nx33",
        "isapprox",
        0.0129,
        0.0019,
        THICK_LID_REASON,
    ),
    (
        "volatile_transport_suite",
        "f_core_C_nx65",
        "isapprox",
        0.5470,
        0.0138,
        THICK_LID_REASON,
    ),
    (
        "volatile_transport_suite",
        "f_outgas_C_nx65",
        "isapprox",
        0.0194,
        0.0014,
        THICK_LID_REASON,
    ),
    (
        "volatile_transport_suite",
        "f_outgas_C_nx129",
        "isapprox",
        0.0357,
        0.001,
        THICK_LID_REASON,
    ),
    (
        "volatile_transport_suite",
        "f_core_C_dt_half_nx65",
        "isapprox",
        0.5215,
        0.0138,
        THICK_LID_REASON,
    ),
    (
        "volatile_transport_suite",
        "mo_f_core_C_tf0p35",
        "isapprox",
        0.5470,
        0.0138,
        THICK_LID_REASON,
    ),
    (
        "volatile_transport_suite",
        "mo_f_retained_H_tf0p42",
        "isapprox",
        0.6270,
        0.0175,
        THICK_LID_REASON,
    ),
    (
        "volatile_transport_suite",
        "mo_f_core_C_tf0p42",
        "isapprox",
        0.5096,
        0.0138,
        THICK_LID_REASON,
    ),
    (
        "volatile_transport_suite",
        "hyd_f_bound_H2O_tf1p10",
        "isapprox",
        0.3132,
        0.015,
        "The cold outer shell that keeps its bound water is 4 km thick in the 1-D model, about 2 cells at Nx = 65. On the grid it is about 1 cell thicker, so more water stays bound. The error halves with the cell size: 0.17 at Nx = 33 and 0.08 at Nx = 65.",
    ),
)

"""
    known_failure(record_id, metric_id) -> Union{Nothing,String}

Return the reason why a metric misses its limit, or `nothing` if it must meet it
(see `KNOWN_FAILURES`).

Parameters
----------
record_id : AbstractString
    `metadata.id` of the validation record.
metric_id : AbstractString
    `id` of the metric in this record.

Returns
-------
Union{Nothing,String}
    Reason, or `nothing` for a metric or a record that the list does not name.

Raises
------
Nothing. An unknown name is no error.
"""
function known_failure(
    record_id::AbstractString, metric_id::AbstractString
)::Union{Nothing,String}
    for (rec, id, _, _, _, reason) in KNOWN_FAILURES
        rec == record_id && id == metric_id && return reason
    end
    return nothing
end

"""
    fits_known_failure(record_id, metric_id, value) -> Bool

Whether `value` is the one that the reason of the known failure explains, within its band.

Parameters
----------
record_id : AbstractString
    `metadata.id` of the validation record.
metric_id : AbstractString
    `id` of the metric in this record.
value : Real
    Measured value in the units of the metric (field `units` of the record).

Returns
-------
Bool
    `false` for a metric that the list does not name and for a value that is not finite.

Raises
------
Nothing. Every real value gives an answer.
"""
function fits_known_failure(
    record_id::AbstractString, metric_id::AbstractString, value::Real
)::Bool
    return any(KNOWN_FAILURES) do (rec, id, _, known, band, _)
        return rec == record_id && id == metric_id && abs(value - known) <= band
    end
end

"""
    render_validation_markdown_block(data::Dict{String,Any}) -> String

Render a deterministic Markdown summary table for a validation record.

Parameters
----------
data : Dict{String,Any}
    Parsed validation record dictionary containing `metadata` and `metrics`.

Returns
-------
String
    Fenced Markdown block bounded by `VALIDATION_RECORD_START` and `VALIDATION_RECORD_END`.
"""
function render_validation_markdown_block(data::Dict{String,Any})::String
    meta = data["metadata"]
    rec_id = String(meta["id"])
    commit_short = first(String(meta["src_commit"]), 8)
    rec_id == "pore_heat" && return render_pore_heat_record(data)
    cfg_short = first(String(meta["config_sha256"]), 12)
    lines = String[
        "```@raw html",
        "<!-- VALIDATION_RECORD_START: $(rec_id) -->",
        "```",
        "",
        "**Validation record**: `benchmarks/records/$(rec_id).toml` (Source commit `$(commit_short)`, config SHA-256 `$(cfg_short)`)",
        "",
        "| Case | Metric | Grid `Nx` | Measured | Reference | Tolerance | Units | Status |",
        "| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |",
    ]
    for m in data["metrics"]
        case_str = replace(String(m["case"]), "|" => "\\|")
        desc_str = replace(String(m["description"]), "|" => "\\|")
        nx_str = Int(m["nx"]) > 0 ? string(Int(m["nx"])) : "1D"
        val_str = @sprintf("%.4e", Float64(m["value"]))
        ref_str = @sprintf("%.4e", Float64(m["reference"]))
        comp = String(m["comparison"])
        tol_str = if comp == "le_atol"
            @sprintf("<= %.2e", Float64(m["atol"]))
        else
            @sprintf("atol=%.2e, rtol=%.2e", Float64(m["atol"]), Float64(m["rtol"]))
        end
        raw_unit = isempty(String(m["units"])) ? "dimensionless" : String(m["units"])
        unit_str = replace(raw_unit, "|" => "\\|")
        stat_str = String(m["status"])
        push!(
            lines,
            "| `$(case_str)` | $(desc_str) | $(nx_str) | `$(val_str)` | `$(ref_str)` | `$(tol_str)` | $(unit_str) | **$(stat_str)** |",
        )
    end
    append!(lines, ["", "```@raw html", "<!-- VALIDATION_RECORD_END: $(rec_id) -->", "```"])
    return join(lines, "\n")
end

"""
    record_doc_span(doc_text, rec_id)

# Arguments
- `doc_text`: Markdown source of the validation page.
- `rec_id`: Identifier of the record on the page.

# Returns
The range of the table including its markers, or `nothing` for missing, repeated
or reversed markers.

# Throws
No exception for missing or invalid markers.
"""
function record_doc_span(doc_text, rec_id)
    start_mark = "```@raw html\n<!-- VALIDATION_RECORD_START: $(rec_id) -->"
    end_mark = "<!-- VALIDATION_RECORD_END: $(rec_id) -->\n```"
    starts = findall(start_mark, doc_text)
    stops = findall(end_mark, doc_text)
    length(starts) == length(stops) == 1 || return nothing
    first_at, last_at = only(starts), only(stops)
    last(first_at) < first(last_at) || return nothing
    return first(first_at):last(last_at)
end

"""
    update_record_doc_block!(data::Dict{String,Any}; docs_dir::String=VALIDATION_DOCS_DIR) -> Bool

Replace the record table on the documentation page of a validation record.

Parameters
----------
data : Dict{String,Any}
    Parsed TOML dictionary of a validation record.
docs_dir : String, optional
    Root directory of documentation markdown files.

Returns
-------
Bool
    `true` if the page holds the rendered table afterwards, `false` if the page or its markers
    are missing, repeated or out of order.
"""
function update_record_doc_block!(
    data::Dict{String,Any}; docs_dir::String=VALIDATION_DOCS_DIR
)::Bool
    rec_id = String(data["metadata"]["id"])
    doc_path = joinpath(docs_dir, String(data["metadata"]["page"]))
    isfile(doc_path) || return false
    doc_text = read(doc_path, String)
    span = record_doc_span(doc_text, rec_id)
    isnothing(span) && return false
    block = render_validation_markdown_block(data)
    write(
        doc_path,
        doc_text[1:prevind(doc_text, first(span))] *
        block *
        doc_text[nextind(doc_text, last(span)):end],
    )
    return true
end

"""
    validate_record_dict(data::Dict{String,Any}; docs_dir::String=VALIDATION_DOCS_DIR, require_doc_pages::Bool=false, check_doc_sync::Bool=true) -> Tuple{Bool,Vector{String}}

Validate the schema, metric tolerances, and optional documentation block of a validation record.
Metrics using `comparison = "le_atol"` represent upper-bound magnitude checks and must store
`reference = 0.0`. The required `[config]` keys come from `REQUIRED_CONFIG_KEYS` under
`metadata.id`; a record id without an entry is an error. The `REQUIRED_METADATA_KEYS`,
`metadata.page` and the metric keys `id`, `case`, `description`, `comparison`, `units` and
`status` must hold strings, and the metric key `nx` an integer; another TOML type is a
schema error. The reference must be finite, and `atol` and `rtol` finite and not negative.
Each entry of `KNOWN_FAILURES` for this record must be present, and no other metric can hold a
`known_failure`.

Parameters
----------
data : Dict{String,Any}
    Parsed TOML dictionary of a validation record.
docs_dir : String, optional
    Root directory of documentation markdown files.
require_doc_pages : Bool, optional
    Whether a missing target documentation page is treated as an error.
check_doc_sync : Bool, optional
    Whether to compare the page with the record. A candidate record that is not yet the
    committed one passes `false`.

Returns
-------
Tuple{Bool,Vector{String}}
    Boolean pass flag and vector of diagnostic error messages.
"""
function validate_record_dict(
    data::Dict{String,Any};
    docs_dir::String=VALIDATION_DOCS_DIR,
    require_doc_pages::Bool=false,
    check_doc_sync::Bool=true,
)::Tuple{Bool,Vector{String}}
    errors = String[]
    for section in ("metadata", "config", "metrics")
        if !haskey(data, section)
            push!(errors, "Missing top-level section '$section'")
        end
    end
    !isempty(errors) && return (false, errors)

    meta = data["metadata"]
    if !(meta isa AbstractDict)
        push!(errors, "Section 'metadata' must be a table")
        return (false, errors)
    end
    meta_keys_ok = true
    for k in REQUIRED_METADATA_KEYS
        if !haskey(meta, k) || isempty(strip(string(meta[k])))
            push!(errors, "Metadata missing non-empty key '$k'")
            meta_keys_ok = false
        elseif !(meta[k] isa AbstractString)
            push!(errors, "Metadata key '$k' must be a string")
            meta_keys_ok = false
        end
    end
    if haskey(meta, "page") && !(meta["page"] isa AbstractString)
        push!(errors, "Metadata key 'page' must be a string")
    end
    src_commit = get(meta, "src_commit", nothing)
    if src_commit isa AbstractString && !occursin(r"^[0-9a-f]{40}$", src_commit)
        push!(errors, "metadata.src_commit must be a 40-character lowercase hex SHA-1")
    end
    config_sha = get(meta, "config_sha256", nothing)
    if config_sha isa AbstractString && !occursin(r"^[0-9a-f]{64}$", config_sha)
        push!(errors, "metadata.config_sha256 must be a 64-character lowercase hex SHA-256")
    end

    cfg = data["config"]
    if !(cfg isa AbstractDict)
        push!(errors, "Section 'config' must be a table")
        return (false, errors)
    end
    rec_id = get(meta, "id", nothing) isa AbstractString ? String(meta["id"]) : ""
    if haskey(REQUIRED_CONFIG_KEYS, rec_id)
        for k in REQUIRED_CONFIG_KEYS[rec_id]
            if !haskey(cfg, k)
                push!(errors, "Config section missing required key '$k'")
            end
        end
    else
        push!(
            errors,
            "Unknown record id '$rec_id' has no required config keys in REQUIRED_CONFIG_KEYS",
        )
    end

    metrics = data["metrics"]
    if !(metrics isa Vector) || isempty(metrics)
        push!(errors, "Record must contain at least one [[metrics]] entry")
        return (false, errors)
    end

    seen_ids = Set{String}()
    all_metric_keys_ok = true
    for (idx, m) in enumerate(metrics)
        if !(m isa AbstractDict)
            push!(errors, "Metric #$idx must be a table")
            all_metric_keys_ok = false
            continue
        end
        missing_key = false
        for k in REQUIRED_METRIC_KEYS
            if !haskey(m, k)
                push!(errors, "Metric #$idx missing key '$k'")
                missing_key = true
            end
        end
        if missing_key
            all_metric_keys_ok = false
            continue
        end
        bad_type = false
        for k in ("id", "case", "description", "comparison", "units", "status")
            if !(m[k] isa AbstractString)
                push!(errors, "Metric #$idx key '$k' must be a string")
                bad_type = true
            end
        end
        if !(m["nx"] isa Integer) || m["nx"] isa Bool
            push!(errors, "Metric #$idx key 'nx' must be an integer")
            bad_type = true
        end
        if bad_type
            all_metric_keys_ok = false
            continue
        end

        mid = String(m["id"])
        if mid in seen_ids
            push!(errors, "Duplicate metric id '$mid'")
        end
        push!(seen_ids, mid)

        if !(
            m["value"] isa Real &&
            m["reference"] isa Real &&
            m["atol"] isa Real &&
            m["rtol"] isa Real
        )
            push!(
                errors, "Metric '$mid' must have numeric value, reference, atol, and rtol"
            )
            continue
        end
        val = Float64(m["value"])
        ref = Float64(m["reference"])
        atol = Float64(m["atol"])
        rtol = Float64(m["rtol"])
        comp = string(m["comparison"])
        status = string(m["status"])

        record_id = string(get(meta, "id", ""))
        reason = known_failure(record_id, mid)
        known = reason !== nothing
        # A known failure passes when its comparison is false, as it is for every NaN
        isfinite(ref) || push!(errors, "Metric '$mid' has a non-finite reference ($ref)")
        if !all(t -> isfinite(t) && t >= 0.0, (atol, rtol))
            push!(errors, "Metric '$mid' has an invalid tolerance (atol=$atol, rtol=$rtol)")
        elseif known && atol + rtol == 0.0
            push!(errors, "Metric '$mid' is a known failure without a tolerance")
        end
        expected_status = known ? "KNOWN FAIL" : "PASS"
        if status != expected_status
            push!(
                errors, "Metric '$mid' has status '$status' (expected '$expected_status')"
            )
        end
        if known && string(get(m, "known_failure", "")) != reason
            push!(errors, "Metric '$mid' is a known failure without its reason")
        end
        if !known && haskey(m, "known_failure")
            push!(errors, "Metric '$mid' has a known_failure but is not in KNOWN_FAILURES")
        end
        for (rec, id, known_comp) in KNOWN_FAILURES
            rec == record_id &&
                id == mid &&
                comp != known_comp &&
                push!(
                    errors,
                    "Metric '$mid' has comparison '$comp' (expected '$known_comp' for its known failure)",
                )
        end
        if known && !fits_known_failure(record_id, mid, val)
            push!(
                errors,
                "Metric '$mid' value $val is not the value that the reason of its known failure explains",
            )
        end
        passed = if comp == "isapprox"
            isapprox(val, ref; atol=atol, rtol=rtol)
        elseif comp == "le_atol"
            if ref != 0.0
                push!(
                    errors,
                    "Metric '$mid' with comparison 'le_atol' must have reference = 0.0 (got $ref)",
                )
            end
            isfinite(val) && 0.0 <= val <= atol
        else
            push!(errors, "Metric '$mid' has unsupported comparison '$comp'")
            false
        end
        if known
            passed && push!(
                errors,
                "Metric '$mid' value $val meets its limit again: take it out of KNOWN_FAILURES",
            )
        elseif !passed
            push!(
                errors,
                "Metric '$mid' value $val fails comparison '$comp' against reference $ref (atol=$atol, rtol=$rtol)",
            )
        end
    end

    for (rec, id) in KNOWN_FAILURES
        rec == rec_id &&
            !(id in seen_ids) &&
            push!(errors, "Known failure '$id' is missing from record '$rec_id'")
    end

    if rec_id == "pore_heat" && isempty(errors)
        append!(errors, pore_heat_record_errors(data))
    end

    if check_doc_sync && isempty(errors) && haskey(meta, "page")
        doc_path = joinpath(docs_dir, String(meta["page"]))
        if isfile(doc_path)
            doc_text = read(doc_path, String)
            expected_block = render_validation_markdown_block(data)
            span = record_doc_span(doc_text, rec_id)
            if isnothing(span) || doc_text[span] != expected_block
                push!(
                    errors,
                    "Documentation page '$(meta["page"])' is out of sync with validation record '$(meta["id"])'",
                )
            end
        elseif require_doc_pages
            push!(errors, "Target documentation page not found: $doc_path")
        end
    end

    return (isempty(errors), errors)
end

"""
    check_validation_records(records_dir::String=DEFAULT_RECORDS_DIR; docs_dir::String=VALIDATION_DOCS_DIR, require_doc_pages::Bool=false) -> Bool

Validate all TOML validation records in `records_dir`.

Parameters
----------
records_dir : String, optional
    Directory containing validation record `.toml` files.
docs_dir : String, optional
    Documentation source directory for optional page synchronization checks.
require_doc_pages : Bool, optional
    Whether missing documentation pages are treated as errors.

Returns
-------
Bool
    `true` when at least one record exists and all records pass validation.
"""
function check_validation_records(
    records_dir::String=DEFAULT_RECORDS_DIR;
    docs_dir::String=VALIDATION_DOCS_DIR,
    require_doc_pages::Bool=false,
)::Bool
    if !isdir(records_dir)
        println(stderr, "Validation records directory not found: $records_dir")
        return false
    end
    record_files = sort(filter(f -> endswith(f, ".toml"), readdir(records_dir)))
    if isempty(record_files)
        println(stderr, "No validation record TOML files found in $records_dir")
        return false
    end

    all_ok = true
    for fname in record_files
        fpath = joinpath(records_dir, fname)
        data = TOML.parsefile(fpath)
        ok, errs = validate_record_dict(
            data; docs_dir=docs_dir, require_doc_pages=require_doc_pages
        )
        if !ok
            all_ok = false
            for e in errs
                println(stderr, "[$fname] $e")
            end
        end
    end
    return all_ok
end

"""
    _canonical_field_repr(val)

Return a fixed text form of a config value for the config hash: Bool, integer, float,
Symbol, String and `nothing` in fixed forms, tuples and vectors element by element,
dictionaries with their pairs sorted by key, and any other value by `string(val)`.

Parameters
----------
val : Any
    Value of a config field or of a hashed module constant.

Returns
-------
String
    Text form of `val`.

Raises
------
InexactError
    If `val` is an integer outside the `Int64` range.
"""
function _canonical_field_repr(val)::String
    if val isa Bool
        return val ? "true" : "false"
    elseif val isa Integer
        return string(Int64(val))
    elseif val isa AbstractFloat
        return repr(Float64(val))
    elseif val isa Symbol
        return ":" * String(val)
    elseif val isa AbstractString
        return repr(String(val))
    elseif val === nothing
        return "nothing"
    elseif val isa Tuple || val isa AbstractVector
        return "[" * join((_canonical_field_repr(x) for x in val), ", ") * "]"
    elseif val isa AbstractDict
        isempty(val) && return "{}"
        sorted_pairs = sort!(collect(pairs(val)); by=p -> string(first(p)))
        inner = join(
            [
                "$(_canonical_field_repr(k)) => $(_canonical_field_repr(v))" for
                (k, v) in sorted_pairs
            ],
            ", ",
        )
        return "{$inner}"
    end
    return string(val)
end

"""
    digest_value(val) -> String

Text of a number for the digest of a suite: a float with 12 significant digits, so that a
difference in the last bits between processors does not change the digest. A tuple or a
named tuple gives its elements in brackets.

# Arguments
- `val`: A number, a tuple of numbers, a named tuple or a numeric dictionary.

# Returns
- `String`: Text of `val`.
"""
function digest_value(val)::String
    val isa AbstractFloat && return @sprintf("%.11e", val)
    val isa Real && return string(val)
    val isa AbstractDict && return _canonical_field_repr(val)
    items = if val isa NamedTuple
        ["$k=$(digest_value(v))" for (k, v) in pairs(val)]
    else
        [digest_value(v) for v in val]
    end
    return "[" * join(items, ", ") * "]"
end

function _is_numeric(val)::Bool
    val isa Union{Tuple,NamedTuple} && return !isempty(val) && all(_is_numeric, val)
    val isa AbstractDict && return !isempty(val) && all(v -> v isa Real, values(val))
    return val isa Real
end

# Constants of the small live case, of its rerun and of its wrong variants: not of a suite
const NON_SUITE_CONSTANTS = r"^(CI_|REPLAY_|SEED_BAND_|REGIME_|LAG_DT_DIVISOR$|PHYSICS_REGRESSION_BANDS$|_PINNED_SUITE_REFS$)|MUTANT"
# Reference solvers can use material properties of another case, including viscosity caps.
const OTHER_SUITE_CONSTANTS = r"LIMIT|ATOL|^(SUITE|NX|N_STEPS|SEED)_|SWEEP"

"""
    suite_digest_text(mod; limit=mod.suite_limit, reference=mod.suite_reference) -> String

Text of the numbers that decide whether a suite record passes, for the digest of the record:
the limit of each metric, its pinned reference and all numeric constants of the module.

The digest includes the values and bands of known failures for this suite.
Tolerances use full precision. Derived constants use 12 significant digits.
A numeric constant in a shared module can affect more than one suite.

# Arguments
- `mod::Module`: Validation module of the suite. It defines `suite_metric_ids()` and the
  tuple `DIGEST_SOURCES` of other modules whose physical constants its reference uses.
- `limit`: Function of a metric id that returns `(; atol, rtol, comparison)`.
- `reference`: Function of a metric id that returns its pinned reference, or `nothing` where
  the references are computed from the constants.

# Returns
- `String`: One `name=value` line per number, after an empty first line.
"""
function suite_digest_text(
    mod::Module; limit=mod.suite_limit, reference=mod.suite_reference
)::String
    io = IOBuffer()
    println(io)
    for id in mod.suite_metric_ids()
        lim = limit(id)
        tol = _canonical_field_repr((lim.atol, lim.rtol))
        println(io, "limit.", id, "=", lim.comparison, tol)
        reference === nothing ||
            println(io, "reference.", id, "=", digest_value(reference(id)))
    end
    for (record, id, _, value, band, _) in KNOWN_FAILURES
        record == mod.SUITE_RECORD_ID || continue
        println(io, "known_failure.", id, "=", digest_value((value, band)))
    end
    for m in (mod, mod.DIGEST_SOURCES...), name in sort!(names(m; all=true))
        text = String(name)
        isdefined(m, name) && isconst(m, name) && _is_numeric(getfield(m, name)) || continue
        occursin(NON_SUITE_CONSTANTS, text) && continue
        m !== mod && occursin(OTHER_SUITE_CONSTANTS, text) && continue
        prefix = m === mod ? "constant." : "constant.$(nameof(m))."
        println(io, prefix, text, "=", digest_value(getfield(m, name)))
    end
    return String(take!(io))
end

"""
    config_sections_text(cfg, prefix) -> String

One line `prefix.section.field=value` for each field of each section of the configuration.

# Arguments
- `cfg::SimulationConfig`: Configuration of a run.
- `prefix::AbstractString`: Start of each line.

# Returns
- `String`: Lines in the order of the sections and fields.
"""
function config_sections_text(cfg, prefix::AbstractString)::String
    io = IOBuffer()
    for sec in propertynames(cfg)
        sub = getproperty(cfg, sec)
        for f in propertynames(sub)
            println(
                io,
                prefix,
                ".",
                sec,
                ".",
                f,
                "=",
                _canonical_field_repr(getproperty(sub, f)),
            )
        end
    end
    return String(take!(io))
end

"""
    push_limit_errors!(errors, m, lim) -> Vector{String}

Compare the tolerances and the comparison that a record holds for a metric with the limit of
the code. This also covers a metric that is a known failure.

# Arguments
- `errors::Vector{String}`: Messages, extended in place.
- `m::AbstractDict`: Metric of the record.
- `lim`: Limit of the code, `(; atol, rtol, comparison)`.

# Returns
- `Vector{String}`: `errors`.
"""
function push_limit_errors!(errors::Vector{String}, m::AbstractDict, lim)
    atol, rtol, comp = Float64(m["atol"]), Float64(m["rtol"]), String(m["comparison"])
    same =
        comp == lim.comparison &&
        isapprox(atol, lim.atol; rtol=1.0e-12, atol=0.0) &&
        isapprox(rtol, lim.rtol; rtol=1.0e-12, atol=0.0)
    same || push!(
        errors,
        "Recorded tolerance of '$(m["id"])' ($comp, atol=$atol, rtol=$rtol) differs from the limit of the code ($(lim.comparison), atol=$(lim.atol), rtol=$(lim.rtol))",
    )
    return errors
end

"""
    _same_julia_major_minor(recorded_ver, current_ver=VERSION)

Return whether the Julia version of a record and the running version share major and minor.

Parameters
----------
recorded_ver : AbstractString
    Julia version stored in the record, for example `"1.12.1"`.
current_ver : VersionNumber, optional
    Running Julia version.

Returns
-------
Bool
    `true` when major and minor agree; `false` when they differ or `recorded_ver` does not
    start with a version.
"""
function _same_julia_major_minor(
    recorded_ver::AbstractString, current_ver::VersionNumber=VERSION
)::Bool
    m = match(r"^v?(\d+)\.(\d+)(?:\.|\b|$)", strip(recorded_ver))
    m === nothing && return false
    return parse(Int, m.captures[1]) == current_ver.major &&
           parse(Int, m.captures[2]) == current_ver.minor
end

"""
    set_rock_cells!(core, coords, inside)

Fill the cells of a body that is set on the grid with rock markers, and all others with air.

The vents of the solve sit at the cells that the rock markers fill.

Parameters
----------
core : CoreGroup
    Core marker arrays; `tm` changes.
coords : GridCoordinates
    Staggered grid coordinates.
inside : Function
    `inside(coords, i, j)` tells whether the cell of the P node `(i, j)` belongs to the body.

Returns
-------
Nothing
"""
function set_rock_cells!(core, coords, inside)
    for m in eachindex(core.tm)
        i = argmin(abs.(coords.yp .- core.ym[m]))
        j = argmin(abs.(coords.xp .- core.xm[m]))
        core.tm[m] = inside(coords, i, j) ? 1 : 3
    end
    return nothing
end
