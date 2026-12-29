"""Check the hydrated silicate fraction on the grids of the reacting sphere."""
module BoundShareValidation

include(joinpath(@__DIR__, "..", "tools", "validation_records.jl"))

"""
    check_bound_share_record(path; check_doc_sync=true)

# Arguments
- `path`: File name of the sphere record.
- `check_doc_sync`: Compare the table with the validation page.

# Returns
A success flag and the errors in the record.

# Throws
`DomainError` for an empty path and an input error for an unreadable file.
"""
function check_bound_share_record(path::String; check_doc_sync::Bool=true)
    data, errors = read_bound_share_record(path; check_doc_sync)
    return (!isnothing(data), errors)
end

"""
    read_bound_share_record(path; check_doc_sync)

# Arguments
- `path`: File name of the sphere record.
- `check_doc_sync`: Compare the table with the validation page.

# Returns
The validated record or `nothing`, and the list of errors.

# Throws
`DomainError` for an empty path and an input error for an unreadable file.
"""
function read_bound_share_record(path::String; check_doc_sync::Bool)
    isempty(path) && throw(DomainError(path, "Record path must be non-empty"))
    isfile(path) || return (nothing, ["Record not found: $path"])
    data = TOML.tryparsefile(path)
    data isa TOML.ParserError && return (nothing, [sprint(showerror, data)])
    meta = get(data, "metadata", nothing)
    (meta isa AbstractDict && get(meta, "id", "") == "pore_heat") ||
        return (nothing, ["Expected the pore_heat record"])
    ok, errors = validate_record_dict(data; require_doc_pages=true, check_doc_sync)
    return (ok ? data : nothing, errors)
end

end
