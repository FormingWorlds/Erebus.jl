using Coverage

const MIN_COVERAGE_RATIO = 0.90

"""
    normalize_coverage_path(path::AbstractString; base_dir::AbstractString=pwd()) -> String

Normalize a source or directory path to canonical repo-relative POSIX form.

# Arguments
- `path::AbstractString`: Raw file or directory path from `.cov` or LCOV `SF:` records.
- `base_dir::AbstractString`: Base directory used to convert paths inside `base_dir` to
  relative paths.

# Returns
- `String`: POSIX-normalized path without leading `./`.
"""
function normalize_coverage_path(
    path::AbstractString; base_dir::AbstractString=pwd()
)::String
    raw = replace(String(path), '\\' => '/')
    base_norm = replace(normpath(abspath(String(base_dir))), '\\' => '/')
    if isabspath(raw)
        abs_norm = replace(normpath(raw), '\\' => '/')
        if abs_norm == base_norm
            return "."
        elseif startswith(abs_norm, base_norm * "/")
            raw = abs_norm[(length(base_norm) + 2):end]
        else
            raw = abs_norm
        end
    end
    normed = replace(normpath(raw), '\\' => '/')
    while startswith(normed, "./")
        normed = normed[3:end]
    end
    return normed
end

"""
    has_cov_files(dirs::AbstractVector{<:AbstractString}) -> Bool

Return `true` if at least one Julia `.cov` trace file exists under any existing directory
in `dirs`.

# Arguments
- `dirs::AbstractVector{<:AbstractString}`: Directories to search recursively.

# Returns
- `Bool`: Whether any `.cov` file exists under `dirs`.
"""
function has_cov_files(dirs::AbstractVector{<:AbstractString})::Bool
    for d in dirs
        isdir(d) || continue
        for (_, _, files) in walkdir(String(d))
            for f in files
                endswith(f, ".cov") && return true
            end
        end
    end
    return false
end

"""
    _scan_coverage_dirs(unique_dirs::Vector{String}) -> Vector{FileCoverage}

Process each existing directory in `unique_dirs` and return concatenated `FileCoverage`
records.

# Arguments
- `unique_dirs::Vector{String}`: Deduplicated normalized directory paths.

# Returns
- `Vector{FileCoverage}`: Raw records returned by `Coverage.process_folder`.
"""
function _scan_coverage_dirs(unique_dirs::Vector{String})::Vector{FileCoverage}
    cov = FileCoverage[]
    for d in unique_dirs
        isdir(d) && append!(cov, process_folder(d))
    end
    return cov
end

"""
    collect_folder_coverage(dirs::AbstractVector{<:AbstractString};
        amend::Bool=true) -> Vector{FileCoverage}

Process `.cov` files across deduplicated normalized directories.

# Arguments
- `dirs::AbstractVector{<:AbstractString}`: Directories to scan (for example `["src", "ext"]`).
- `amend::Bool`: When `false`, sets `DISABLE_AMEND_COVERAGE_FROM_SRC=yes` so only raw
  compiler `.cov` counts are collected.

# Returns
- `Vector{FileCoverage}`: Concatenated file coverage records with normalized filenames.
"""
function collect_folder_coverage(
    dirs::AbstractVector{<:AbstractString}; amend::Bool=true
)::Vector{FileCoverage}
    seen = Set{String}()
    unique_dirs = String[]
    for d in dirs
        nd = normalize_coverage_path(d)
        if !(nd in seen)
            push!(seen, nd)
            push!(unique_dirs, nd)
        end
    end

    raw_cov = if amend
        _scan_coverage_dirs(unique_dirs)
    else
        withenv("DISABLE_AMEND_COVERAGE_FROM_SRC" => "yes") do
            return _scan_coverage_dirs(unique_dirs)
        end
    end

    return [
        FileCoverage(normalize_coverage_path(fc.filename), fc.source, fc.coverage) for
        fc in raw_cov
    ]
end

"""
    amend_merged_coverage!(cov::Vector{FileCoverage}) -> Vector{FileCoverage}

Apply `Coverage.amend_coverage_from_src!` once after merging shard counts for every record
whose source file exists on disk, matching an unsharded `process_folder` run without
per-shard AST inflation.

# Arguments
- `cov::Vector{FileCoverage}`: Merged file coverage records.

# Returns
- `Vector{FileCoverage}`: The amended coverage vector.
"""
function amend_merged_coverage!(cov::Vector{FileCoverage})::Vector{FileCoverage}
    for i in eachindex(cov)
        fc = cov[i]
        isfile(fc.filename) || continue
        src = read(fc.filename, String)
        nlines = countlines(IOBuffer(src))
        counts = copy(fc.coverage)
        if length(counts) < nlines
            append!(counts, fill(nothing, nlines - length(counts)))
        end
        fc_full = FileCoverage(fc.filename, src, counts)
        Coverage.amend_coverage_from_src!(fc_full)
        cov[i] = fc_full
    end
    return cov
end

"""
    _report_and_check_floor(covered::Int, total::Int;
        min_ratio::Float64=MIN_COVERAGE_RATIO) -> Int

Print line coverage summary and enforce strict `covered / total > min_ratio`.

# Arguments
- `covered::Int`: Covered executable lines.
- `total::Int`: Total executable lines.
- `min_ratio::Float64`: Exclusive lower bound on line coverage ratio.

# Returns
- `Int`: `0` when coverage exceeds `min_ratio`, `1` otherwise.
"""
function _report_and_check_floor(
    covered::Int, total::Int; min_ratio::Float64=MIN_COVERAGE_RATIO
)::Int
    ratio = covered / total
    println(
        "Test coverage: ", round(ratio * 100; digits=2), "% ($(covered)/$(total) lines)"
    )
    if !(ratio > min_ratio)
        println(
            stderr,
            "Error: Coverage $(round(ratio * 100; digits=2))% is not strictly above $(round(min_ratio * 100; digits=1))% floor!",
        )
        return 1
    end
    return 0
end

"""
    write_lcov_report(out_path::AbstractString,
        dirs::AbstractVector{<:AbstractString}) -> Int

Collect raw compiler `.cov` data from `dirs` (without per-shard AST amendment) and write
an LCOV trace file to `out_path`.

# Arguments
- `out_path::AbstractString`: Destination LCOV file path.
- `dirs::AbstractVector{<:AbstractString}`: Directories to scan for `.cov` files.

# Returns
- `Int`: Exit code (`0` on success, `1` when no `.cov` files or zero covered lines exist).
"""
function write_lcov_report(
    out_path::AbstractString, dirs::AbstractVector{<:AbstractString}
)::Int
    if !has_cov_files(dirs)
        println(stderr, "Error: No .cov files found under $(join(dirs, ", "))!")
        return 1
    end
    cov = collect_folder_coverage(dirs; amend=false)
    covered, total = get_summary(cov)
    if total == 0 || covered == 0
        println(
            stderr, "Error: No executed coverage lines collected for $(join(dirs, ", "))!"
        )
        return 1
    end
    LCOV.writefile(String(out_path), cov)
    ratio = covered / total
    println(
        "Shard coverage ($(join(dirs, ", "))): ",
        round(ratio * 100; digits=2),
        "% ($(covered)/$(total) lines) -> $(out_path)",
    )
    return 0
end

"""
    merge_and_check_lcov(out_path, input_paths; expected_shards=0,
        min_ratio=MIN_COVERAGE_RATIO) -> Int

Merge LCOV shard files with path normalization, apply single-pass source amendment for
on-disk source files, write the combined LCOV report to `out_path`, and enforce a strict
`ratio > min_ratio` project coverage floor.

# Arguments
- `out_path::AbstractString`: Destination merged LCOV file path.
- `input_paths::AbstractVector{<:AbstractString}`: Distinct input shard LCOV file paths.
- `expected_shards::Int`: Required shard count (`0` skips count check).
- `min_ratio::Float64`: Exclusive lower bound on line coverage ratio (default `0.90`).

# Returns
- `Int`: Exit code (`0` when coverage exceeds `min_ratio`, `1` on failure).
"""
function merge_and_check_lcov(
    out_path::AbstractString,
    input_paths::AbstractVector{<:AbstractString};
    expected_shards::Int=0,
    min_ratio::Float64=MIN_COVERAGE_RATIO,
)::Int
    if isempty(input_paths)
        println(stderr, "Error: No LCOV shard files supplied to --merge.")
        return 1
    end
    if expected_shards > 0 && length(input_paths) != expected_shards
        println(
            stderr,
            "Error: Expected $(expected_shards) LCOV shards, got $(length(input_paths)).",
        )
        return 1
    end

    out_abs = abspath(String(out_path))
    seen_inputs = Set{String}()
    shard_covs = Vector{FileCoverage}[]
    for path in input_paths
        if !isfile(path)
            println(stderr, "Error: LCOV shard file not found: $(path)")
            return 1
        end
        in_abs = abspath(String(path))
        if in_abs == out_abs
            println(stderr, "Error: Output path overlaps input shard: $(path)")
            return 1
        end
        if in_abs in seen_inputs
            println(stderr, "Error: Duplicate LCOV shard path supplied: $(path)")
            return 1
        end
        push!(seen_inputs, in_abs)

        raw_sc = LCOV.readfile(String(path))
        sc = [
            FileCoverage(normalize_coverage_path(fc.filename), fc.source, fc.coverage) for
            fc in raw_sc
        ]
        scov, stot = get_summary(sc)
        if stot == 0 || scov == 0
            println(stderr, "Error: LCOV shard file contains zero covered lines: $(path)")
            return 1
        end
        push!(shard_covs, sc)
    end

    merged = merge_coverage_counts(shard_covs...)
    amend_merged_coverage!(merged)
    covered, total = get_summary(merged)
    if total == 0
        println(stderr, "Error: Merged coverage contains zero executable lines.")
        return 1
    end

    LCOV.writefile(String(out_path), merged)
    return _report_and_check_floor(covered, total; min_ratio=min_ratio)
end

"""
    _run_direct_coverage_cli() -> Int

Run direct coverage checking over `src` and `ext` in the current directory.

# Returns
- `Int`: Exit code (`0` pass, `1` missing data or coverage at or below 90%).
"""
function _run_direct_coverage_cli()::Int
    dirs = ["src", "ext"]
    if !has_cov_files(dirs)
        println(stderr, "Error: No .cov files found under src, ext!")
        return 1
    end
    cov = collect_folder_coverage(dirs; amend=true)
    covered, total = get_summary(cov)
    if total == 0 || covered == 0
        println(stderr, "Error: No coverage data collected! (total lines = $(total))")
        return 1
    end
    return _report_and_check_floor(covered, total)
end

"""
    _run_write_lcov_cli(args::Vector{String}) -> Int

Parse arguments and execute `--write-lcov` mode.

# Arguments
- `args::Vector{String}`: Full CLI argument vector starting with `"--write-lcov"`.

# Returns
- `Int`: Exit code (`0` pass, `1` data failure, `2` usage error).
"""
function _run_write_lcov_cli(args::Vector{String})::Int
    if length(args) < 2 || isempty(args[2]) || startswith(args[2], "-")
        println(stderr, "Usage: check_coverage.jl --write-lcov <out.info> [--dirs src,ext]")
        return 2
    end
    out_path = args[2]
    dirs = ["src", "ext"]
    i = 3
    while i <= length(args)
        if args[i] == "--dirs" && i + 1 <= length(args)
            dirs = [strip(d) for d in split(args[i + 1], ",") if !isempty(strip(d))]
            i += 2
        else
            println(stderr, "Unknown option: $(args[i])")
            return 2
        end
    end
    isempty(dirs) && (println(stderr, "Error: --dirs cannot be empty."); return 2)
    return write_lcov_report(out_path, dirs)
end

"""
    _run_merge_cli(args::Vector{String}) -> Int

Parse arguments and execute `--merge` mode.

# Arguments
- `args::Vector{String}`: Full CLI argument vector starting with `"--merge"`.

# Returns
- `Int`: Exit code (`0` pass, `1` coverage/data failure, `2` usage error).
"""
function _run_merge_cli(args::Vector{String})::Int
    if length(args) < 3 || isempty(args[2]) || startswith(args[2], "-")
        println(
            stderr,
            "Usage: check_coverage.jl --merge <out.info> [--expected-shards N] <in1.info> ...",
        )
        return 2
    end
    out_path = args[2]
    expected_shards = 0
    inputs = String[]
    i = 3
    while i <= length(args)
        if args[i] == "--expected-shards" && i + 1 <= length(args)
            parsed = tryparse(Int, args[i + 1])
            if parsed === nothing || parsed < 1
                println(stderr, "Invalid --expected-shards value: $(args[i + 1])")
                return 2
            end
            expected_shards = parsed
            i += 2
        elseif startswith(args[i], "-")
            println(stderr, "Unknown option: $(args[i])")
            return 2
        else
            push!(inputs, args[i])
            i += 1
        end
    end
    return merge_and_check_lcov(out_path, inputs; expected_shards=expected_shards)
end

"""
    run_coverage_cli(args::Vector{String}=ARGS) -> Int

Execute the coverage checker CLI in direct, `--write-lcov`, or `--merge` mode.

# Arguments
- `args::Vector{String}`: Command-line arguments.

# Returns
- `Int`: Exit code (`0` pass, `1` coverage/data failure, `2` usage error).
"""
function run_coverage_cli(args::Vector{String}=ARGS)::Int
    isempty(args) && return _run_direct_coverage_cli()
    mode = args[1]
    mode == "--write-lcov" && return _run_write_lcov_cli(args)
    mode == "--merge" && return _run_merge_cli(args)
    println(stderr, "Unknown mode: $(mode)")
    return 2
end

if abspath(PROGRAM_FILE) == @__FILE__
    exit(run_coverage_cli(ARGS))
end
