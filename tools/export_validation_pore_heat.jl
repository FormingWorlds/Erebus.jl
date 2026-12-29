#!/usr/bin/env julia
# Export the archived fractions without a simulation.
include(joinpath(@__DIR__, "..", "benchmarks", "validation_bound_share.jl"))
using .BoundShareValidation:
    check_bound_share_record, update_record_doc_block!, DEFAULT_RECORDS_DIR
using TOML

let path = joinpath(DEFAULT_RECORDS_DIR, "pore_heat.toml")
    ok, errors = check_bound_share_record(path; check_doc_sync=false)
    ok || error(join(errors, "\n"))
    update_record_doc_block!(TOML.parsefile(path)) || error("Missing table or page")
end
