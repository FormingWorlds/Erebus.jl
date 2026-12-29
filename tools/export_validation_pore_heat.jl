#!/usr/bin/env julia
# Export the archived fractions without a simulation.
Base.include(
    @__MODULE__, joinpath(@__DIR__, "..", "benchmarks", "validation_bound_share.jl")
)
using .BoundShareValidation:
    DEFAULT_RECORDS_DIR, VALIDATION_DOCS_DIR, validate_record_dict, update_record_doc_block!
using TOML

"""
    export_pore_heat!(args; path, docs_dir)

# Arguments
- `args`: Command line arguments. The exporter accepts none.
- `path`: File name of the archived sphere record.
- `docs_dir`: Root directory of the documentation source.

# Returns
Exit code 0 on success, 1 for invalid data or missing table markers, 2 for a usage error.

# Throws
An input or output error if a file cannot be read or written.
"""
function export_pore_heat!(
    args; path=joinpath(DEFAULT_RECORDS_DIR, "pore_heat.toml"), docs_dir=VALIDATION_DOCS_DIR
)
    if !isempty(args)
        println(stderr, "Usage: julia --project=tools tools/export_validation_pore_heat.jl")
        return 2
    end
    data = TOML.tryparsefile(path)
    if data isa TOML.ParserError
        println(stderr, sprint(showerror, data))
        return 1
    end
    ok, errors = validate_record_dict(data; check_doc_sync=false)
    if !ok || data["metadata"]["id"] != "pore_heat"
        println(stderr, "Invalid sphere record: ", join(errors, "\n"))
        return 1
    end
    if !update_record_doc_block!(data; docs_dir)
        println(stderr, "Missing sphere table or page")
        return 1
    end
    return 0
end

if abspath(PROGRAM_FILE) == @__FILE__
    exit(export_pore_heat!(ARGS))
end
