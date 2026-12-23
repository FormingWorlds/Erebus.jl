# Deterministic weighted test-file sharding for parallel CI execution.

const DEFAULT_FAST_TEST_WEIGHT = 0.20

# Measured un-instrumented durations (minutes) on ubuntu-latest for slow test files.
const DEFAULT_TEST_WEIGHTS = (
    "test_magma_ocean_conductivity.jl" => 8.30,
    "test_validation_core_formation.jl" => 7.30,
    "test_validation_sphere_l16_3d.jl" => 5.68,
    "test_validation_ice_hydration.jl" => 5.60,
    "test_melting_shell.jl" => 4.28,
    "test_validation_hydrothermal_flow.jl" => 3.56,
    "test_validation_spherical_conduction.jl" => 3.25,
    "test_validation_porous_shell.jl" => 3.21,
    "test_joint_yield_fracture.jl" => 3.00,
    "test_validation_volatile_transport.jl" => 2.87,
    "test_highres_stokes_skip.jl" => 2.82,
    "test_validation_i2elvis_crosscode.jl" => 2.39,
    "test_validation_accretion_telescoping.jl" => 2.25,
    "test_porosity_henke.jl" => 1.85,
    "test_ensemble.jl" => 1.71,
    "test_validation_spherical_compaction.jl" => 1.67,
    "test_dynamic_grid.jl" => 1.54,
    "test_direct_solver_cache.jl" => 1.39,
    "test_validation_spherical_momentum.jl" => 1.15,
    "test_aqueous_isotope_evolution.jl" => 1.12,
    "test_validation_spherical_pressure_diffusion.jl" => 1.10,
    "test_validation_aqueous_isotopes.jl" => 1.05,
    "test_config.jl" => 1.04,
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
