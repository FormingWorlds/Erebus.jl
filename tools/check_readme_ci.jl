#!/usr/bin/env julia
# tools/check_readme_ci.jl
# Verifies that README.md accurately describes the CI workflow defined in .github/workflows/CI.yml,
# and verifies that all documentation capability, architecture, and restart claims map to real test files
# or CI jobs as defined in tools/readme_claim_map.toml.

using TOML

const ROOT_DIR = normpath(joinpath(@__DIR__, ".."))
const CI_YML_PATH = joinpath(ROOT_DIR, ".github", "workflows", "CI.yml")
const README_PATH = joinpath(ROOT_DIR, "README.md")
const CLAIM_MAP_PATH = joinpath(@__DIR__, "readme_claim_map.toml")

"""
    _strip_yaml_comment(line::AbstractString) -> String

Remove an unquoted trailing `# ...` YAML comment from `line`.

# Arguments
- `line::AbstractString`: Single raw YAML line.

# Returns
- `String`: Line content before any unquoted `#` comment, right-trimmed.
"""
function _strip_yaml_comment(line::AbstractString)::String
    in_single = false
    in_double = false
    chars = collect(line)
    for (i, ch) in enumerate(chars)
        if ch == '\'' && !in_double
            in_single = !in_single
        elseif ch == '"' && !in_single
            in_double = !in_double
        elseif ch == '#' && !in_single && !in_double && (i == 1 || isspace(chars[i - 1]))
            return rstrip(String(chars[1:(i - 1)]))
        end
    end
    return rstrip(String(line))
end

"""
    parse_ci_workflow(ci_path::AbstractString) -> NamedTuple

Parse `.github/workflows/CI.yml` to extract top-level job IDs, test-job Julia versions,
test groups, and per-event test matrix entries (`pr_matrix` and `push_only_matrix`).

# Arguments
- `ci_path::AbstractString`: Path to the GitHub Actions workflow YAML file.

# Returns
- `NamedTuple`: `(jobs, versions, groups, pr_matrix, push_only_matrix)`.
"""
function parse_ci_workflow(ci_path::AbstractString)
    isfile(ci_path) || error("CI workflow file not found: $ci_path")
    content = read(ci_path, String)
    lines = split(content, "\n")

    jobs = String[]
    job_versions = Dict{String,Vector{String}}()
    job_groups = Dict{String,Vector{String}}()
    job_push_only = Dict{String,Bool}()

    in_jobs = false
    current_job = ""
    in_version = false
    version_indent = -1

    add_unique!(vec::Vector{String}, val::AbstractString) =
        val in vec ? vec : push!(vec, String(val))

    for raw_line in lines
        line = _strip_yaml_comment(raw_line)
        isempty(strip(line)) && continue
        indent = length(line) - length(lstrip(line, ' '))

        if indent == 0
            if occursin(r"^jobs:\s*$", line)
                in_jobs = true
            else
                in_jobs = false
            end
            current_job = ""
            in_version = false
            version_indent = -1
            continue
        end

        in_jobs || continue

        # Top-level job keys under jobs: have indent 2
        if indent == 2
            m = match(r"^  ([a-zA-Z0-9_\-]+):\s*$", line)
            if m !== nothing
                current_job = String(m.captures[1])
                push!(jobs, current_job)
                job_versions[current_job] = String[]
                job_groups[current_job] = String[]
                job_push_only[current_job] = false
                in_version = false
                version_indent = -1
                continue
            end
        end

        isempty(current_job) && continue
        is_test_job = startswith(current_job, "test") && current_job != "test-quality"

        # Job-level event filter (indent 4)
        if indent == 4 &&
            occursin(r"^\s*if:\s*.*github\.event_name\s*==\s*['\"]push['\"]", line)
            job_push_only[current_job] = true
        end

        # Reset version-list block when indentation returns to <= version_indent
        if in_version && indent <= version_indent
            in_version = false
            version_indent = -1
        end

        # Enter block-list version: section
        if occursin(r"^\s*version:\s*$", line)
            in_version = true
            version_indent = indent
            continue
        end

        if is_test_job
            if in_version
                m_ver = match(r"^\s*-\s*['\"]?([0-9]+\.[0-9]+)['\"]?\s*$", line)
                if m_ver !== nothing
                    add_unique!(job_versions[current_job], m_ver.captures[1])
                end
            end

            # Flow-list or scalar version: '1.12' / "1.12" / 1.12 / ['1.12', '1.13']
            m_vkey = match(r"^\s*version:\s*(.+)$", line)
            if m_vkey !== nothing
                rhs = strip(m_vkey.captures[1])
                if startswith(rhs, "[") && endswith(rhs, "]")
                    for m_fv in eachmatch(r"['\"]?([0-9]+\.[0-9]+)['\"]?", rhs)
                        add_unique!(job_versions[current_job], m_fv.captures[1])
                    end
                else
                    m_sv = match(r"^['\"]?([0-9]+\.[0-9]+)['\"]?$", rhs)
                    if m_sv !== nothing
                        add_unique!(job_versions[current_job], m_sv.captures[1])
                    end
                end
            end

            # EREBUS_TEST_GROUP (quoted or unquoted)
            m_grp = match(
                r"^\s*EREBUS_TEST_GROUP:\s*['\"]?([a-zA-Z0-9_\-]+)['\"]?\s*$", line
            )
            if m_grp !== nothing
                add_unique!(job_groups[current_job], m_grp.captures[1])
            end
        end
    end

    test_versions = String[]
    test_groups = String[]
    pr_matrix = Tuple{String,String}[]
    push_only_matrix = Tuple{String,String}[]

    for j in jobs
        (startswith(j, "test") && j != "test-quality") || continue
        for v in job_versions[j]
            add_unique!(test_versions, v)
        end
        for g in job_groups[j]
            add_unique!(test_groups, g)
        end
        target = job_push_only[j] ? push_only_matrix : pr_matrix
        for v in job_versions[j], g in job_groups[j]
            pair = (v, g)
            pair in target || push!(target, pair)
        end
    end

    return (
        jobs=jobs,
        versions=test_versions,
        groups=test_groups,
        pr_matrix=pr_matrix,
        push_only_matrix=push_only_matrix,
    )
end

function _format_matrix_clause(pairs::Vector{Tuple{String,String}})::String
    parts = ["group `$(g)` on Julia $(v)" for (v, g) in pairs]
    length(parts) == 1 && return parts[1]
    length(parts) == 2 && return "$(parts[1]) and $(parts[2])"
    return join(parts[1:(end - 1)], ", ") * ", and " * parts[end]
end

function generate_readme_ci_sentence(ci_info)::String
    pr_clause = _format_matrix_clause(ci_info.pr_matrix)
    push_clause = if isempty(ci_info.push_only_matrix)
        ""
    else
        " (plus " * _format_matrix_clause(ci_info.push_only_matrix) * " on pushes to `main`)"
    end

    return "3. Open a pull request against `main`. Continuous Integration verifies the sharded test suite (`test`: $pr_clause on `ubuntu-latest`$push_clause), MKL_jll PARDISO extension (`mkl_extension`), merged coverage (`coverage`), quick simulation on `macos-latest` (`macos-test`), documentation (`docs`), code style formatting (`format`), and dedicated checks for architecture ratchet (`check_architecture`), performance budget (`check_budget`), bitwise determinism (`check_determinism`), sharded validation records (`check_validation`), the hydrated fraction figure (`pore_heat_figure`), and test quality standards (`test-quality`)."
end

function check_readme_ci(; rewrite::Bool=false)
    ci_info = parse_ci_workflow(CI_YML_PATH)
    if isempty(ci_info.versions) || isempty(ci_info.groups) || isempty(ci_info.pr_matrix)
        println(
            stderr,
            "FAIL: Could not extract test Julia versions or EREBUS_TEST_GROUP from CI.yml.",
        )
        return false
    end
    expected_sentence = generate_readme_ci_sentence(ci_info)

    readme_content = read(README_PATH, String)
    lines = split(readme_content, "\n")

    # Locate the CI line in Contributing and Code Style
    ci_line_idx = 0
    for (i, line) in enumerate(lines)
        if occursin(r"^3\.\s+Open a pull request against `main`", line)
            ci_line_idx = i
            break
        end
    end

    ci_line_idx > 0 || error("Could not find pull request item 3 in README.md")

    current_line = lines[ci_line_idx]

    if rewrite
        if current_line != expected_sentence
            println("Updating README.md line $(ci_line_idx) to match CI workflow...")
            lines[ci_line_idx] = expected_sentence
            write(README_PATH, join(lines, "\n"))
            println("README.md updated.")
            current_line = expected_sentence
        else
            println("README.md line $(ci_line_idx) is already up to date.")
        end
    end

    # Verification assertions
    all_ok = true

    # Assert exact sentence match
    if current_line != expected_sentence
        println(
            stderr,
            "FAIL: README.md line $(ci_line_idx) does not match CI workflow definition.",
        )
        println(stderr, "  Expected: ", expected_sentence)
        println(stderr, "  Got:      ", current_line)
        all_ok = false
    end

    # Assert required jobs exist in CI.yml and appear as backticked tokens in README.md
    required_jobs = [
        "test",
        "mkl_extension",
        "coverage",
        "macos-test",
        "docs",
        "format",
        "check_architecture",
        "check_budget",
        "check_determinism",
        "check_validation",
        "pore_heat_figure",
        "test-quality",
    ]
    for j in required_jobs
        if !(j in ci_info.jobs)
            println(stderr, "FAIL: Required job '$j' missing from CI.yml")
            all_ok = false
        end
        if !occursin("`$j`", current_line) && !rewrite
            println(
                stderr,
                "FAIL: Required job '`$j`' is not mentioned in README.md line $(ci_line_idx)",
            )
            all_ok = false
        end
    end

    # Verify claim mappings if claim map exists
    if isfile(CLAIM_MAP_PATH)
        claim_map = TOML.parsefile(CLAIM_MAP_PATH)
        target_doc_rel = get(claim_map, "target_doc", "")
        claim_target_path = if !isempty(target_doc_rel)
            joinpath(ROOT_DIR, target_doc_rel)
        else
            README_PATH
        end
        isfile(claim_target_path) ||
            error("Claim target file not found: $claim_target_path")
        claim_content = read(claim_target_path, String)

        # Verify capabilities
        if haskey(claim_map, "capabilities")
            for (claim, test_target) in claim_map["capabilities"]
                if !occursin(claim, claim_content)
                    println(
                        stderr,
                        "FAIL: Capability claim not found in $(claim_target_path): '$claim'",
                    )
                    all_ok = false
                end
                target_path = joinpath(ROOT_DIR, test_target)
                if !isfile(target_path)
                    println(
                        stderr,
                        "FAIL: Test file mapped to capability claim does not exist: '$test_target'",
                    )
                    all_ok = false
                end
            end
        end

        # Verify architecture
        if haskey(claim_map, "architecture")
            for (mod_name, test_target) in claim_map["architecture"]
                if !occursin(mod_name, claim_content)
                    println(
                        stderr,
                        "FAIL: Architecture module '$mod_name' not found in $(claim_target_path)",
                    )
                    all_ok = false
                end
                target_path = joinpath(ROOT_DIR, test_target)
                if !isfile(target_path)
                    println(
                        stderr,
                        "FAIL: Test file mapped to architecture module does not exist: '$test_target'",
                    )
                    all_ok = false
                end
            end
        end

        # Verify restart
        if haskey(claim_map, "restart")
            for (claim, test_target) in claim_map["restart"]
                if !occursin(claim, claim_content)
                    println(
                        stderr,
                        "FAIL: Restart claim '$claim' not found in $(claim_target_path)",
                    )
                    all_ok = false
                end
                target_path = joinpath(ROOT_DIR, test_target)
                if !isfile(target_path)
                    println(
                        stderr,
                        "FAIL: Test file mapped to restart claim does not exist: '$test_target'",
                    )
                    all_ok = false
                end
            end
        end
    end

    return all_ok
end

function main()
    rewrite = "--rewrite" in ARGS || "--fix" in ARGS
    ok = check_readme_ci(; rewrite=rewrite)

    if ok
        println("All documentation CI description and claim checks passed.")
        exit(0)
    else
        println(stderr, "README CI check failed.")
        exit(1)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
