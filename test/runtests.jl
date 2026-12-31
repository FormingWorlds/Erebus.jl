using Erebus
using ExtendableSparse
using JLD2
using LinearSolve
using Random
using StaticArrays
using Test

include("../src/constants.jl")
include("../tools/test_sharding.jl")
include("test_helpers.jl")

test_group = get(ENV, "EREBUS_TEST_GROUP", "all")
test_shard = strip(get(ENV, "EREBUS_TEST_SHARD", ""))

unit_tests = [
    "test_config.jl",
    "test_constants.jl",
    "test_geometry.jl",
    "test_dynamic_grid.jl",
    "test_threading.jl",
    "test_solver_optimization.jl",
    "test_direct_solver_cache.jl",
    "test_direct_solver_residual.jl",
    "test_darcy_elimination.jl",
    "test_iterative_solver.jl",
    "test_multigrid.jl",
    "test_gpu_acceleration.jl",
    "test_distributed_mpi.jl",
    "test_physics.jl",
    "test_particles.jl",
    "test_subgrid_temperature.jl",
    "test_fixed_surface_temperature.jl",
    "test_insulated_box.jl",
    "test_spherical_term_step.jl",
    "test_fluid_advection_heat.jl",
    "test_ice_melting_heat.jl",
    "test_pore_heat.jl",
    "test_rock_and_ice_volume.jl",
    "test_rock_metal.jl",
    "test_rock_metal_moves.jl",
    "test_rock_metal_budgets.jl",
    "test_rock_metal_limits.jl",
    "test_numerics.jl",
    "test_simulation.jl",
    "test_workspace.jl",
    "test_numerical_accelerations.jl",
    "test_geometry_radiation.jl",
    "test_flow_metric.jl",
    "test_spherical_flow_rows.jl",
    "test_s33_storage.jl",
    "test_spherical_momentum.jl",
    "test_spherical_face_fluxes.jl",
    "test_gravity_differentiated.jl",
    "test_reaction_pathways.jl",
    "test_stefan_benchmark.jl",
    "test_thermal_slab.jl",
    "test_melting.jl",
    "test_soft_turbulence.jl",
    "test_magma_transport.jl",
    "test_sill_cooling.jl",
    "test_venting_thermodynamics.jl",
    "test_venting_darcy_sink.jl",
    "test_drained_sphere.jl",
    "test_hydrofracture_venting.jl",
    "test_hydrofracture_stability.jl",
    "test_boiling.jl",
    "test_joint_yield_fracture.jl",
    "test_time_step_comparison.jl",
    "test_volatile_solubility.jl",
    "test_volatile_solubility_hcns.jl",
    "test_volatile_retention.jl",
    "test_redox.jl",
    "test_meteorite_suite.jl",
    "test_jeans_escape.jl",
    "test_core_formation.jl",
    "test_core_volatile_partitioning.jl",
    "test_normative_accessory_minerals.jl",
    "test_hydrothermal_convection.jl",
    "test_accretion.jl",
    "test_multistage_accretion.jl",
    "test_volatile_mixtures.jl",
    "test_atmosphere.jl",
    "test_dehydration_darcy_coupling.jl",
    "test_steam_loss.jl",
    "test_magma_degassing.jl",
    "test_xuv_escape.jl",
    "test_telescoping.jl",
    "test_p2m_tiled.jl",
    "test_telemetry.jl",
    "test_tooling.jl",
    "test_determinism_ratchet.jl",
    "test_grid_ssot.jl",
    "test_marker_container.jl",
    "test_simulation_state.jl",
    "test_simulation_steps.jl",
    "test_simulation_modular_steps.jl",
    "test_crash_paths.jl",
    "test_energy_balance.jl",
    "test_volatile_init.jl",
    "test_degassing_budgets.jl",
    "test_hydromech_fixes.jl",
    "test_porosity_henke.jl",
    "test_redox_metal.jl",
    "test_config_hygiene.jl",
    "test_mutation.jl",
    "test_volatile_conservation_fixes.jl",
    "test_highres_stokes_skip.jl",
    "test_aqueous_isotope_library.jl",
    "test_aqueous_isotope_evolution.jl",
    "test_water_budget.jl",
    "test_body_diagnostics.jl",
]

fast_integration_tests = [
    "test_venting_integration.jl",
    "test_ensemble.jl",
    "test_tutorial_lunar_growth.jl",
    "test_integration.jl",
    "test_conservation_closure.jl",
    "test_switch_sensitivity.jl",
    "test_reference_runs.jl",
]

validation_tests = [
    "test_validation_spherical_conduction.jl",
    "test_validation_spherical_darcy_flow.jl",
    "test_validation_spherical_compaction.jl",
    "test_validation_spherical_pressure_diffusion.jl",
    "test_validation_spherical_momentum.jl",
    "test_validation_porous_shell.jl",
    "test_suite_digests.jl",
    "test_melting_shell.jl",
    "test_magma_ocean_conductivity.jl",
    "test_validation_core_formation.jl",
    "test_validation_ice_hydration.jl",
    "test_validation_hydrothermal_flow.jl",
    "test_validation_volatile_transport.jl",
    "test_validation_accretion_telescoping.jl",
    "test_validation_i2elvis_crosscode.jl",
    "test_validation_sphere_l16_3d.jl",
    "test_validation_aqueous_isotopes.jl",
]

all_test_files = filter(f -> endswith(f, ".jl") && f != "runtests.jl", readdir(@__DIR__))
listed_tests = Set(vcat(unit_tests, fast_integration_tests, validation_tests))
for f in all_test_files
    if f ∉ listed_tests &&
        f != "test_helpers.jl" &&
        f != "golden_helpers.jl" &&
        f != "test_constants.jl" &&
        f != "mpi_worker_tests.jl"
        error(
            "Test file $f is not listed in runtests.jl (neither unit nor integration group).",
        )
    end
end

files_to_run = select_test_group(
    test_group, unit_tests, fast_integration_tests, validation_tests
)

if isempty(files_to_run)
    error("No tests found to run!")
end

if !isempty(test_shard)
    total_before = length(files_to_run)
    files_to_run = select_test_shard(files_to_run, test_shard)
    println(
        "Running EREBUS_TEST_GROUP=$(test_group) shard $(test_shard): $(length(files_to_run)) of $(total_before) files",
    )
end

if isempty(files_to_run)
    println("No test files assigned to shard $(test_shard); exiting cleanly.")
else
    @testset verbose=true "Erebus.jl" begin
        for f in files_to_run
            include(f)
        end
    end
end
