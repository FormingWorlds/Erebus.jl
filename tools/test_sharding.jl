# Deterministic weighted test-file sharding for parallel CI execution.

const DEFAULT_FAST_TEST_WEIGHT = 0.20

# Median minutes from 6 coverage runs on ubuntu-latest with Julia 1.12, unless noted,
# for all validation files and other files of about 0.5 min or more. Without coverage,
# only the validation group takes about half as long in total.
const DEFAULT_TEST_WEIGHTS = (
    "test_validation_volatile_transport.jl" => 20.8,
    "test_magma_ocean_conductivity.jl" => 18.9,
    "test_validation_core_formation.jl" => 18.8,
    "test_validation_ice_hydration.jl" => 16.0,
    "test_validation_sphere_l16_3d.jl" => 13.9,
    "test_melting_shell.jl" => 9.6,
    "test_steam_loss.jl" => 8.2,  # 1 Linux coverage run on 1 CPU
    "test_validation_hydrothermal_flow.jl" => 6.9,
    "test_validation_porous_shell.jl" => 6.6,
    "test_validation_i2elvis_crosscode.jl" => 5.9,
    "test_hydrofracture_stability.jl" => 5.4,
    "test_validation_accretion_telescoping.jl" => 5.4,
    "test_porosity_henke.jl" => 4.6,
    "test_validation_spherical_conduction.jl" => 3.8,
    "test_direct_solver_cache.jl" => 3.7,
    "test_fluid_advection_heat.jl" => 3.1,
    "test_validation_spherical_pressure_diffusion.jl" => 2.7,
    "test_simulation.jl" => 2.5,
    "test_validation_spherical_compaction.jl" => 2.4,
    "test_numerics.jl" => 2.3,
    "test_ensemble.jl" => 2.1,
    "test_ice_melting_heat.jl" => 2.1,
    "test_particles.jl" => 2.1,
    "test_dynamic_grid.jl" => 2.0,
    "test_fixed_surface_temperature.jl" => 1.9,
    "test_aqueous_isotope_evolution.jl" => 1.7,
    "test_validation_spherical_momentum.jl" => 1.7,
    "test_core_formation.jl" => 1.6,
    "test_conservation_closure.jl" => 1.5,
    "test_body_diagnostics.jl" => 1.4,  # 4 runs
    "test_simulation_steps.jl" => 1.4,
    "test_switch_sensitivity.jl" => 1.4,
    "test_tooling.jl" => 1.2,
    "test_config.jl" => 1.1,
    "test_accretion.jl" => 1.0,
    "test_distributed_mpi.jl" => 1.0,
    "test_spherical_flow_rows.jl" => 1.0,
    "test_water_budget.jl" => 0.9,
    "test_core_volatile_partitioning.jl" => 0.8,
    "test_energy_balance.jl" => 0.8,
    "test_highres_stokes_skip.jl" => 0.8,
    "test_simulation_modular_steps.jl" => 0.8,
    "test_subgrid_temperature.jl" => 0.8,
    "test_magma_degassing.jl" => 0.7,
    "test_marker_container.jl" => 0.7,
    "test_simulation_state.jl" => 0.7,
    "test_atmosphere.jl" => 0.6,
    "test_telescoping.jl" => 0.6,
    "test_tutorial_lunar_growth.jl" => 0.6,
    "test_validation_aqueous_isotopes.jl" => 0.6,
    "test_aqueous_isotope_library.jl" => 0.5,
    "test_s33_storage.jl" => 0.5,
    "test_spherical_face_fluxes.jl" => 0.5,
    "test_volatile_retention.jl" => 0.5,
    "test_validation_spherical_darcy_flow.jl" => 0.2,
    # Estimates for the pore heat, metal and joint solve tests
    "test_pore_heat.jl" => 5.0,
    "test_suite_digests.jl" => 2.0,
    "test_rock_metal.jl" => 2.0,
    "test_rock_metal_moves.jl" => 2.0,
    "test_rock_metal_budgets.jl" => 2.0,
    "test_joint_yield_fracture.jl" => 1.5,
    "test_rock_and_ice_volume.jl" => 0.7,
)

"""
    parse_shard_spec(spec::AbstractString) -> Tuple{Int,Int}

Parse a `"k/N"` shard selector into `(shard_index, shard_count)`.

# Arguments
- `spec::AbstractString`: Shard selector string with strict `"k/N"` syntax (`1 <= k <= N`).

# Returns
- `Tuple{Int,Int}`: `(k, N)` with `1 <= k <= N` and `N >= 1`.

# Throws
- `ArgumentError`: If `spec` does not match `"k/N"` with in-range positive `Int` values
  and `k <= N`.
"""
function parse_shard_spec(spec::AbstractString)::Tuple{Int,Int}
    m = match(r"\A([1-9][0-9]*)/([1-9][0-9]*)\z", spec)
    m === nothing && throw(
        ArgumentError("Invalid shard spec '$(spec)': expected 'k/N' with 1 <= k <= N.")
    )
    k = tryparse(Int, m.captures[1])
    n = tryparse(Int, m.captures[2])
    (k === nothing || n === nothing) && throw(
        ArgumentError("Invalid shard spec '$(spec)': shard index or count overflows Int."),
    )
    k <= n || throw(
        ArgumentError("Invalid shard spec '$(spec)': shard index $(k) exceeds count $(n)."),
    )
    return (k, n)
end

"""
    select_test_group(group, unit, fast_integration, validation) -> Vector{String}

Return the test files that one setting of `EREBUS_TEST_GROUP` runs, in the order of the lists.

# Arguments
- `group::AbstractString`: `"all"`, `"unit"`, `"fast"` (unit and fast integration tests),
  `"integration"` (fast integration and validation tests) or `"validation"`.
- `unit`, `fast_integration`, `validation`: File names of the 3 lists of test files.

# Returns
- `Vector{String}`: Files of the group.

# Throws
- `ArgumentError`: If `group` is not one of the 5 names.
"""
function select_test_group(
    group::AbstractString,
    unit::AbstractVector{<:AbstractString},
    fast_integration::AbstractVector{<:AbstractString},
    validation::AbstractVector{<:AbstractString},
)::Vector{String}
    group == "all" && return vcat(unit, fast_integration, validation)
    group == "unit" && return collect(String, unit)
    group == "fast" && return vcat(unit, fast_integration)
    group == "integration" && return vcat(fast_integration, validation)
    group == "validation" && return collect(String, validation)
    return throw(ArgumentError("Unknown EREBUS_TEST_GROUP: $(group)"))
end

"""
    select_test_shard(files, shard_spec; weights=DEFAULT_TEST_WEIGHTS,
        default_weight=DEFAULT_FAST_TEST_WEIGHT) -> Vector{String}

Partition `files` into `N` balanced shards using Longest-Processing-Time-first bin packing
and return the files assigned to shard `k` in their original relative order.

# Arguments
- `files::AbstractVector{<:AbstractString}`: Ordered test file names.
- `shard_spec::AbstractString`: Shard selector `"k/N"` (`1 <= k <= N`).
- `weights`: Mapping (dict or tuple of `filename => weight` pairs) of positive finite
  estimated file durations in minutes.
- `default_weight::Float64`: Positive finite fallback duration in minutes for files absent
  from `weights`.

# Returns
- `Vector{String}`: Files assigned to shard `k`, preserving their original order.

# Throws
- `ArgumentError`: If `shard_spec` is invalid or any resolved weight is non-finite or
  non-positive.
"""
function select_test_shard(
    files::AbstractVector{<:AbstractString},
    shard_spec::AbstractString;
    weights=DEFAULT_TEST_WEIGHTS,
    default_weight::Float64=DEFAULT_FAST_TEST_WEIGHT,
)::Vector{String}
    k, n = parse_shard_spec(shard_spec)
    (isfinite(default_weight) && default_weight > 0.0) || throw(
        ArgumentError("default_weight must be positive and finite, got $(default_weight)."),
    )

    weight_map = weights isa AbstractDict ? weights : Dict{String,Float64}(weights)
    n_files = length(files)
    file_weights = Vector{Float64}(undef, n_files)
    for i in 1:n_files
        f = String(files[i])
        w = Float64(get(weight_map, f, default_weight))
        (isfinite(w) && w > 0.0) ||
            throw(ArgumentError("Weight for '$(f)' must be positive and finite, got $(w)."))
        file_weights[i] = w
    end

    n == 1 && return collect(String, files)

    # Sort indices by descending weight with original index as deterministic tie-breaker.
    order = sort(collect(1:n_files); by=i -> (-file_weights[i], i))

    loads = zeros(Float64, n)
    buckets = [Int[] for _ in 1:n]
    for idx in order
        target = argmin(loads)
        push!(buckets[target], idx)
        loads[target] += file_weights[idx]
    end

    chosen = sort(buckets[k])
    return [String(files[i]) for i in chosen]
end
