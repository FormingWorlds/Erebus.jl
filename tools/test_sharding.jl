# Deterministic weighted test-file sharding for parallel CI execution.

const DEFAULT_FAST_TEST_WEIGHT = 0.20

# Durations (minutes, without coverage) on ubuntu-latest with Julia 1.12, for the test files
# that take at least 0.5 min. Each value is the median of 4 full runs.
const DEFAULT_TEST_WEIGHTS = (
    "test_validation_core_formation.jl" => 10.0,
    "test_validation_volatile_transport.jl" => 9.5,  # estimate, with the live hot case
    "test_magma_ocean_conductivity.jl" => 9.4,
    "test_validation_sphere_l16_3d.jl" => 6.2,
    "test_hydrofracture_stability.jl" => 6.0,
    "test_validation_ice_hydration.jl" => 5.5,
    "test_validation_hydrothermal_flow.jl" => 4.4,
    "test_melting_shell.jl" => 4.2,
    "test_direct_solver_cache.jl" => 3.7,
    "test_highres_stokes_skip.jl" => 3.7,
    "test_validation_porous_shell.jl" => 3.6,
    "test_validation_spherical_conduction.jl" => 3.2,
    "test_validation_accretion_telescoping.jl" => 3.1,
    "test_validation_i2elvis_crosscode.jl" => 2.9,
    "test_dynamic_grid.jl" => 2.7,
    "test_ensemble.jl" => 2.7,
    "test_porosity_henke.jl" => 2.4,
    "test_validation_spherical_momentum.jl" => 2.4,
    "test_fluid_advection_heat.jl" => 2.1,
    "test_ice_melting_heat.jl" => 2.0,  # estimate from a local run
    "test_pore_heat.jl" => 5.0,  # estimate from a local run
    "test_suite_digests.jl" => 2.0,  # estimate from a local run
    "test_rock_metal.jl" => 2.0,  # estimate from a local run
    "test_rock_metal_moves.jl" => 2.0,  # estimate from a local run
    "test_rock_metal_budgets.jl" => 2.0,  # estimate from a local run
    "test_rock_mix.jl" => 2.0,  # estimate from a local run
    "test_rock_mix_core.jl" => 3.0,  # estimate from a local run
    "test_validation_spherical_pressure_diffusion.jl" => 2.0,
    "test_aqueous_isotope_evolution.jl" => 1.8,
    "test_subgrid_temperature.jl" => 1.8,
    "test_tooling.jl" => 1.8,
    "test_validation_spherical_compaction.jl" => 1.8,
    "test_core_formation.jl" => 1.6,
    "test_joint_yield_fracture.jl" => 1.5,
    "test_simulation_steps.jl" => 1.5,
    "test_simulation_modular_steps.jl" => 1.4,
    "test_config.jl" => 1.3,
    "test_switch_sensitivity.jl" => 1.3,
    "test_conservation_closure.jl" => 1.2,
    "test_numerics.jl" => 1.2,
    "test_simulation.jl" => 1.2,
    "test_simulation_state.jl" => 1.0,
    "test_accretion.jl" => 0.9,
    "test_fixed_surface_temperature.jl" => 0.9,
    "test_iterative_solver.jl" => 0.9,
    "test_core_volatile_partitioning.jl" => 0.7,
    "test_energy_balance.jl" => 0.7,
    "test_rock_and_ice_volume.jl" => 0.7,  # estimate from a local run
    "test_telescoping.jl" => 0.7,
    "test_atmosphere.jl" => 0.6,
    "test_magma_transport.jl" => 0.6,
    "test_marker_container.jl" => 0.6,
    "test_tutorial_lunar_growth.jl" => 0.6,
    "test_validation_aqueous_isotopes.jl" => 0.6,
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
