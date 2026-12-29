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
    isempty(path) && throw(DomainError(path, "Record path must be non-empty"))
    isfile(path) || return (false, ["Record not found: $path"])
    data = TOML.tryparsefile(path)
    data isa TOML.ParserError && return (false, [sprint(showerror, data)])
    meta = get(data, "metadata", nothing)
    (meta isa AbstractDict && get(meta, "id", "") == "pore_heat") ||
        return (false, ["Expected the pore_heat record"])
    return validate_record_dict(data; require_doc_pages=true, check_doc_sync)
end

end
