#!/usr/bin/env julia
# Re-run the validation benchmarks of VALIDATION_CASES and verify reproducibility against the committed TOML records.

using Erebus
using TOML

const VALIDATION_RECORDS_DIR = normpath(joinpath(@__DIR__, "..", "benchmarks", "records"))
const VALIDATION_BENCHMARKS_DIR = normpath(joinpath(@__DIR__, "..", "benchmarks"))
const DEFAULT_SPHERICAL_RECORD = joinpath(
    VALIDATION_RECORDS_DIR, "spherical_conduction.toml"
)
const DEFAULT_DARCY_RECORD = joinpath(VALIDATION_RECORDS_DIR, "spherical_darcy_flow.toml")
const DEFAULT_COMPACTION_RECORD = joinpath(
    VALIDATION_RECORDS_DIR, "spherical_compaction.toml"
)
const DEFAULT_DIFFUSION_RECORD = joinpath(
    VALIDATION_RECORDS_DIR, "spherical_pressure_diffusion.toml"
)
const DEFAULT_MOMENTUM_RECORD = joinpath(VALIDATION_RECORDS_DIR, "spherical_momentum.toml")
const DEFAULT_POROUS_SHELL_RECORD = joinpath(VALIDATION_RECORDS_DIR, "porous_shell.toml")
const DEFAULT_POROUS_SHELL_SUITE_RECORD = joinpath(
    VALIDATION_RECORDS_DIR, "porous_shell_suite.toml"
)
const DEFAULT_MELTING_SHELL_RECORD = joinpath(VALIDATION_RECORDS_DIR, "melting_shell.toml")
const DEFAULT_MELTING_SHELL_SUITE_RECORD = joinpath(
    VALIDATION_RECORDS_DIR, "melting_shell_suite.toml"
)
const DEFAULT_MAGMA_OCEAN_CONDUCTIVITY_RECORD = joinpath(
    VALIDATION_RECORDS_DIR, "magma_ocean_conductivity.toml"
)
const DEFAULT_MAGMA_OCEAN_CONDUCTIVITY_SUITE_RECORD = joinpath(
    VALIDATION_RECORDS_DIR, "magma_ocean_conductivity_suite.toml"
)
const DEFAULT_CORE_FORMATION_RECORD = joinpath(
    VALIDATION_RECORDS_DIR, "core_formation.toml"
)
const DEFAULT_CORE_FORMATION_SUITE_RECORD = joinpath(
    VALIDATION_RECORDS_DIR, "core_formation_suite.toml"
)
const DEFAULT_ICE_HYDRATION_RECORD = joinpath(VALIDATION_RECORDS_DIR, "ice_hydration.toml")
const DEFAULT_ICE_HYDRATION_SUITE_RECORD = joinpath(
    VALIDATION_RECORDS_DIR, "ice_hydration_suite.toml"
)
const DEFAULT_HYDROTHERMAL_FLOW_RECORD = joinpath(
    VALIDATION_RECORDS_DIR, "hydrothermal_flow.toml"
)
const DEFAULT_HYDROTHERMAL_FLOW_SUITE_RECORD = joinpath(
    VALIDATION_RECORDS_DIR, "hydrothermal_flow_suite.toml"
)
const DEFAULT_VOLATILE_TRANSPORT_RECORD = joinpath(
    VALIDATION_RECORDS_DIR, "volatile_transport.toml"
)
const DEFAULT_VOLATILE_TRANSPORT_SUITE_RECORD = joinpath(
    VALIDATION_RECORDS_DIR, "volatile_transport_suite.toml"
)
const DEFAULT_ACCRETION_TELESCOPING_RECORD = joinpath(
    VALIDATION_RECORDS_DIR, "accretion_telescoping.toml"
)
const DEFAULT_ACCRETION_TELESCOPING_SUITE_RECORD = joinpath(
    VALIDATION_RECORDS_DIR, "accretion_telescoping_suite.toml"
)
const DEFAULT_I2ELVIS_CROSSCODE_RECORD = joinpath(
    VALIDATION_RECORDS_DIR, "i2elvis_crosscode.toml"
)
const DEFAULT_I2ELVIS_CROSSCODE_SUITE_RECORD = joinpath(
    VALIDATION_RECORDS_DIR, "i2elvis_crosscode_suite.toml"
)
const DEFAULT_SPHERE_L16_3D_RECORD = joinpath(VALIDATION_RECORDS_DIR, "sphere_l16_3d.toml")
const DEFAULT_SPHERE_L16_3D_SUITE_RECORD = joinpath(
    VALIDATION_RECORDS_DIR, "sphere_l16_3d_suite.toml"
)
const DEFAULT_AQUEOUS_ISOTOPES_RECORD = joinpath(
    VALIDATION_RECORDS_DIR, "aqueous_isotopes.toml"
)

# Ordered table of the validation records: the no-argument run checks them in this order.
const VALIDATION_CASES = (
    (;
        id="spherical_conduction",
        module_name=:SphericalConductionValidation,
        file="validation_spherical_conduction.jl",
        record=DEFAULT_SPHERICAL_RECORD,
        evaluate=:evaluate_spherical_conduction_benchmark,
        bench_keyword=:bench,
    ),
    (;
        id="spherical_darcy_flow",
        module_name=:SphericalDarcyFlowValidation,
        file="validation_spherical_darcy_flow.jl",
        record=DEFAULT_DARCY_RECORD,
        evaluate=:evaluate_spherical_darcy_flow_benchmark,
        bench_keyword=:darcy_bench,
    ),
    (;
        id="spherical_compaction",
        module_name=:SphericalCompactionValidation,
        file="validation_spherical_compaction.jl",
        record=DEFAULT_COMPACTION_RECORD,
        evaluate=:evaluate_spherical_compaction_benchmark,
        bench_keyword=:compaction_bench,
    ),
    (;
        id="spherical_pressure_diffusion",
        module_name=:SphericalPressureDiffusionValidation,
        file="validation_spherical_pressure_diffusion.jl",
        record=DEFAULT_DIFFUSION_RECORD,
        evaluate=:evaluate_spherical_pressure_diffusion_benchmark,
        bench_keyword=:diffusion_bench,
    ),
    (;
        id="spherical_momentum",
        module_name=:SphericalMomentumValidation,
        file="validation_spherical_momentum.jl",
        record=DEFAULT_MOMENTUM_RECORD,
        evaluate=:evaluate_spherical_momentum_benchmark,
        bench_keyword=:momentum_bench,
    ),
    (;
        id="porous_shell",
        module_name=:PorousShellValidation,
        file="validation_porous_shell.jl",
        record=DEFAULT_POROUS_SHELL_RECORD,
        evaluate=:evaluate_porous_shell_benchmark,
        bench_keyword=:porous_shell_bench,
    ),
    (;
        id="melting_shell",
        module_name=:MeltingShellValidation,
        file="validation_melting_shell.jl",
        record=DEFAULT_MELTING_SHELL_RECORD,
        evaluate=:evaluate_melting_shell_benchmark,
        bench_keyword=:melting_shell_bench,
    ),
    (;
        id="magma_ocean_conductivity",
        module_name=:MagmaOceanConductivityValidation,
        file="validation_magma_ocean_conductivity.jl",
        record=DEFAULT_MAGMA_OCEAN_CONDUCTIVITY_RECORD,
        evaluate=:evaluate_magma_ocean_benchmark,
        bench_keyword=:magma_ocean_conductivity_bench,
    ),
    (;
        id="core_formation",
        module_name=:CoreFormationValidation,
        file="validation_core_formation.jl",
        record=DEFAULT_CORE_FORMATION_RECORD,
        evaluate=:evaluate_core_formation_benchmark,
        bench_keyword=:core_formation_bench,
    ),
    (;
        id="ice_hydration",
        module_name=:IceHydrationValidation,
        file="validation_ice_hydration.jl",
        record=DEFAULT_ICE_HYDRATION_RECORD,
        evaluate=:evaluate_ice_hydration_benchmark,
        bench_keyword=:ice_hydration_bench,
    ),
    (;
        id="hydrothermal_flow",
        module_name=:HydrothermalFlowValidation,
        file="validation_hydrothermal_flow.jl",
        record=DEFAULT_HYDROTHERMAL_FLOW_RECORD,
        evaluate=:evaluate_hydrothermal_flow_benchmark,
        bench_keyword=:hydrothermal_flow_bench,
    ),
    (;
        id="volatile_transport",
        module_name=:VolatileTransportValidation,
        file="validation_volatile_transport.jl",
        record=DEFAULT_VOLATILE_TRANSPORT_RECORD,
        evaluate=:evaluate_volatile_transport_benchmark,
        bench_keyword=:volatile_transport_bench,
    ),
    (;
        id="accretion_telescoping",
        module_name=:AccretionTelescopingValidation,
        file="validation_accretion_telescoping.jl",
        record=DEFAULT_ACCRETION_TELESCOPING_RECORD,
        evaluate=:evaluate_accretion_telescoping_benchmark,
        bench_keyword=:accretion_telescoping_bench,
    ),
    (;
        id="i2elvis_crosscode",
        module_name=:I2ElvisCrossCodeValidation,
        file="validation_i2elvis_crosscode.jl",
        record=DEFAULT_I2ELVIS_CROSSCODE_RECORD,
        evaluate=:evaluate_i2elvis_crosscode_benchmark,
        bench_keyword=:i2elvis_crosscode_bench,
    ),
    (;
        id="sphere_l16_3d",
        module_name=:SphereL16ThreeDValidation,
        file="validation_sphere_l16_3d.jl",
        record=DEFAULT_SPHERE_L16_3D_RECORD,
        evaluate=:evaluate_sphere_l16_3d_benchmark,
        bench_keyword=:sphere_l16_3d_bench,
    ),
    (;
        id="aqueous_isotopes",
        module_name=:AqueousIsotopesValidation,
        file="validation_aqueous_isotopes.jl",
        record=DEFAULT_AQUEOUS_ISOTOPES_RECORD,
        evaluate=:evaluate_aqueous_isotopes_benchmark,
        bench_keyword=:aqueous_isotopes_bench,
    ),
)

# Records of runs too long for CI: a static check verifies them without a rerun, after
# the cases of VALIDATION_CASES.
const STATIC_VALIDATION_CASES = (
    (;
        id="pore_heat",
        module_name=:BoundShareValidation,
        file="validation_bound_share.jl",
        record=joinpath(VALIDATION_RECORDS_DIR, "pore_heat.toml"),
        check=:check_bound_share_record,
    ),
    (;
        id="porous_shell_suite",
        module_name=:PorousShellValidation,
        file="validation_porous_shell.jl",
        record=DEFAULT_POROUS_SHELL_SUITE_RECORD,
        check=:check_suite_record_static,
    ),
    (;
        id="melting_shell_suite",
        module_name=:MeltingShellValidation,
        file="validation_melting_shell.jl",
        record=DEFAULT_MELTING_SHELL_SUITE_RECORD,
        check=:check_suite_record_static,
    ),
    (;
        id="magma_ocean_conductivity_suite",
        module_name=:MagmaOceanConductivityValidation,
        file="validation_magma_ocean_conductivity.jl",
        record=DEFAULT_MAGMA_OCEAN_CONDUCTIVITY_SUITE_RECORD,
        check=:check_suite_record_static,
    ),
    (;
        id="core_formation_suite",
        module_name=:CoreFormationValidation,
        file="validation_core_formation.jl",
        record=DEFAULT_CORE_FORMATION_SUITE_RECORD,
        check=:check_suite_record_static,
    ),
    (;
        id="ice_hydration_suite",
        module_name=:IceHydrationValidation,
        file="validation_ice_hydration.jl",
        record=DEFAULT_ICE_HYDRATION_SUITE_RECORD,
        check=:check_suite_record_static,
    ),
    (;
        id="hydrothermal_flow_suite",
        module_name=:HydrothermalFlowValidation,
        file="validation_hydrothermal_flow.jl",
        record=DEFAULT_HYDROTHERMAL_FLOW_SUITE_RECORD,
        check=:check_suite_record_static,
    ),
    (;
        id="volatile_transport_suite",
        module_name=:VolatileTransportValidation,
        file="validation_volatile_transport.jl",
        record=DEFAULT_VOLATILE_TRANSPORT_SUITE_RECORD,
        check=:check_suite_record_static,
    ),
    (;
        id="accretion_telescoping_suite",
        module_name=:AccretionTelescopingValidation,
        file="validation_accretion_telescoping.jl",
        record=DEFAULT_ACCRETION_TELESCOPING_SUITE_RECORD,
        check=:check_suite_record_static,
    ),
    (;
        id="i2elvis_crosscode_suite",
        module_name=:I2ElvisCrossCodeValidation,
        file="validation_i2elvis_crosscode.jl",
        record=DEFAULT_I2ELVIS_CROSSCODE_SUITE_RECORD,
        check=:check_suite_record_static,
    ),
    (;
        id="sphere_l16_3d_suite",
        module_name=:SphereL16ThreeDValidation,
        file="validation_sphere_l16_3d.jl",
        record=DEFAULT_SPHERE_L16_3D_SUITE_RECORD,
        check=:check_suite_record_static,
    ),
)

"""
    static_validation_case(id::AbstractString) -> Union{NamedTuple,Nothing}

Return the entry of `STATIC_VALIDATION_CASES` with the record id `id`.

Parameters
----------
id : AbstractString
    Record id, the `metadata.id` of a validation record.

Returns
-------
Union{NamedTuple,Nothing}
    The table entry, or `nothing` when no entry has this id.
"""
function static_validation_case(id::AbstractString)
    idx = findfirst(c -> c.id == id, STATIC_VALIDATION_CASES)
    return idx === nothing ? nothing : STATIC_VALIDATION_CASES[idx]
end

"""
    run_static_record_check(case::NamedTuple, record_path::String) -> Bool

Verify the record `record_path` of a `STATIC_VALIDATION_CASES` entry with the static check
of its module, without a rerun. The errors are printed with the prefix `[static]`; an
exception in the check is reported with its stack trace as a failed check.

Parameters
----------
case : NamedTuple
    Entry of `STATIC_VALIDATION_CASES`.
record_path : String
    Path to the TOML record file.

Returns
-------
Bool
    `true` when the static check passes.

Raises
------
DomainError
    If `isempty(record_path)`.
InterruptException
    If the run is interrupted.
"""
function run_static_record_check(case::NamedTuple, record_path::String)::Bool
    isempty(record_path) && throw(DomainError(record_path, "Record path must be non-empty"))
    mod = validation_module(case)
    ok, errs = try
        Base.invokelatest(Base.invokelatest(getfield, mod, case.check), record_path)
    catch err
        err isa InterruptException && rethrow()
        (false, ["$(case.id) check stopped: $(_error_report(err, catch_backtrace()))"])
    end
    if !ok
        for e in errs
            println(stderr, "[static] $e")
        end
        return false
    end
    println("check_validation: static check of $record_path passed")
    return true
end

"""
    validation_case(id::AbstractString) -> Union{NamedTuple,Nothing}

Return the entry of `VALIDATION_CASES` with the record id `id`.

Parameters
----------
id : AbstractString
    Record id, the `metadata.id` of a validation record.

Returns
-------
Union{NamedTuple,Nothing}
    The table entry, or `nothing` when no entry has this id.
"""
function validation_case(id::AbstractString)
    idx = findfirst(c -> c.id == id, VALIDATION_CASES)
    return idx === nothing ? nothing : VALIDATION_CASES[idx]
end

"""
    validation_module(case::NamedTuple; host::Module=@__MODULE__) -> Module

Return the benchmark module of a `VALIDATION_CASES` entry from `host`. A module not yet
defined in `host` is loaded there from `benchmarks/` first, so the check runs from a script
and from a test that loaded only some of the modules.

Parameters
----------
case : NamedTuple
    Entry of `VALIDATION_CASES`.
host : Module, optional
    Module that holds the benchmark modules (default: the module that includes this file).

Returns
-------
Module
    The benchmark module.
"""
function validation_module(case::NamedTuple; host::Module=@__MODULE__)::Module
    if !Base.invokelatest(isdefined, host, case.module_name)
        Base.include(host, joinpath(VALIDATION_BENCHMARKS_DIR, case.file))
    end
    return Base.invokelatest(getfield, host, case.module_name)
end

"""
    _error_report(err, backtrace) -> String

Return the message of `err` followed by its stack trace.

Parameters
----------
err : Exception
    Caught exception.
backtrace : Vector
    Backtrace of the catch, from `catch_backtrace()`.

Returns
-------
String
    Message and stack trace as `showerror` prints them.
"""
_error_report(err, backtrace) = sprint(showerror, err, backtrace)

"""
    run_record_check(case::NamedTuple, record_path::String; bench=nothing, raw=nothing) -> Bool

Run the benchmark of a `VALIDATION_CASES` entry (or use `bench`) and verify the schema and
the reproducibility of the record `record_path`. A record that is not valid TOML and an
exception in the benchmark or in the reproducibility check are reported, the latter with its
stack trace, as a failed check; an `InterruptException` stops the check.

Parameters
----------
case : NamedTuple
    Entry of `VALIDATION_CASES`.
record_path : String
    Path to the TOML validation record file.
bench : Any, optional
    Pre-evaluated benchmark tuple, or `nothing` to run the `evaluate` function of the case.
raw : Union{Dict{String,Any},Nothing}, optional
    The record already parsed from `record_path`, or `nothing` to parse it here.

Returns
-------
Bool
    `true` when all validation and reproducibility checks pass.

Raises
------
DomainError
    If `isempty(record_path)`.
InterruptException
    If the run is interrupted.
"""
function run_record_check(
    case::NamedTuple,
    record_path::String;
    bench=nothing,
    raw::Union{Dict{String,Any},Nothing}=nothing,
)::Bool
    isempty(record_path) && throw(DomainError(record_path, "Record path must be non-empty"))
    if !isfile(record_path)
        println(stderr, "Validation record file not found: $record_path")
        return false
    end
    if raw === nothing
        raw = try
            TOML.parsefile(record_path)
        catch err
            err isa InterruptException && rethrow()
            println(stderr, "[schema] Cannot parse $record_path: $(sprint(showerror, err))")
            return false
        end
    end
    mod = validation_module(case)
    # A module loaded by `validation_module` is newer than this method: read its bindings
    # in the latest world.
    binding(name) = Base.invokelatest(getfield, mod, name)
    ok_schema, schema_errs = Base.invokelatest(
        binding(:validate_record_dict), raw; require_doc_pages=false, check_doc_sync=false
    )
    if !ok_schema
        for e in schema_errs
            println(stderr, "[schema] $e")
        end
        return false
    end
    ok_repro, repro_errs = try
        bench_res = bench === nothing ? Base.invokelatest(binding(case.evaluate)) : bench
        Base.invokelatest(
            binding(:check_validation_reproducibility), bench_res, record_path
        )
    catch err
        err isa InterruptException && rethrow()
        (false, ["$(case.id) check stopped: $(_error_report(err, catch_backtrace()))"])
    end
    if !ok_repro
        for e in repro_errs
            println(stderr, "[reproducibility] $e")
        end
        return false
    end
    println("check_validation: all metrics reproduced and verified against $record_path")
    return true
end

"""
    run_validation_check(record_path::String=DEFAULT_SPHERICAL_RECORD; bench=nothing) -> Bool

Execute the spherical conduction validation benchmark and verify schema and metric
reproducibility against `record_path` (see `run_record_check`).

Parameters
----------
record_path : String, optional
    Path to the TOML validation record file.
bench : Any, optional
    Pre-evaluated benchmark tuple, or `nothing` to run
    `SphericalConductionValidation.evaluate_spherical_conduction_benchmark()`.

Returns
-------
Bool
    `true` when all validation and reproducibility checks pass.

Raises
------
DomainError
    If `isempty(record_path)`.
InterruptException
    If the run is interrupted.
"""
function run_validation_check(
    record_path::String=DEFAULT_SPHERICAL_RECORD; bench=nothing
)::Bool
    return run_record_check(
        validation_case("spherical_conduction"), record_path; bench=bench
    )
end

"""
    run_darcy_validation_check(record_path::String=DEFAULT_DARCY_RECORD; bench=nothing) -> Bool

Execute the spherical Darcy flow validation benchmark and verify schema and metric
reproducibility against `record_path` (see `run_record_check`).

Parameters
----------
record_path : String, optional
    Path to the TOML validation record file.
bench : Any, optional
    Pre-evaluated benchmark tuple, or `nothing` to run
    `SphericalDarcyFlowValidation.evaluate_spherical_darcy_flow_benchmark()`.

Returns
-------
Bool
    `true` when all validation and reproducibility checks pass.

Raises
------
DomainError
    If `isempty(record_path)`.
InterruptException
    If the run is interrupted.
"""
function run_darcy_validation_check(
    record_path::String=DEFAULT_DARCY_RECORD; bench=nothing
)::Bool
    return run_record_check(
        validation_case("spherical_darcy_flow"), record_path; bench=bench
    )
end

"""
    run_compaction_validation_check(record_path::String=DEFAULT_COMPACTION_RECORD; bench=nothing) -> Bool

Execute the spherical compaction validation benchmark and verify schema and metric
reproducibility against `record_path` (see `run_record_check`).

Parameters
----------
record_path : String, optional
    Path to the TOML validation record file.
bench : Any, optional
    Pre-evaluated benchmark tuple, or `nothing` to run
    `SphericalCompactionValidation.evaluate_spherical_compaction_benchmark()`.

Returns
-------
Bool
    `true` when all validation and reproducibility checks pass.

Raises
------
DomainError
    If `isempty(record_path)`.
InterruptException
    If the run is interrupted.
"""
function run_compaction_validation_check(
    record_path::String=DEFAULT_COMPACTION_RECORD; bench=nothing
)::Bool
    return run_record_check(
        validation_case("spherical_compaction"), record_path; bench=bench
    )
end

"""
    run_diffusion_validation_check(record_path::String=DEFAULT_DIFFUSION_RECORD; bench=nothing) -> Bool

Execute the spherical pressure diffusion validation benchmark and verify schema and metric
reproducibility against `record_path` (see `run_record_check`).

Parameters
----------
record_path : String, optional
    Path to the TOML validation record file.
bench : Any, optional
    Pre-evaluated benchmark tuple, or `nothing` to run
    `SphericalPressureDiffusionValidation.evaluate_spherical_pressure_diffusion_benchmark()`.

Returns
-------
Bool
    `true` when all validation and reproducibility checks pass.

Raises
------
DomainError
    If `isempty(record_path)`.
InterruptException
    If the run is interrupted.
"""
function run_diffusion_validation_check(
    record_path::String=DEFAULT_DIFFUSION_RECORD; bench=nothing
)::Bool
    return run_record_check(
        validation_case("spherical_pressure_diffusion"), record_path; bench=bench
    )
end

"""
    run_momentum_validation_check(record_path::String=DEFAULT_MOMENTUM_RECORD; bench=nothing) -> Bool

Execute the spherical momentum validation benchmark and verify schema and metric
reproducibility against `record_path` (see `run_record_check`).

Parameters
----------
record_path : String, optional
    Path to the TOML validation record file.
bench : Any, optional
    Pre-evaluated benchmark tuple, or `nothing` to run
    `SphericalMomentumValidation.evaluate_spherical_momentum_benchmark()`.

Returns
-------
Bool
    `true` when all validation and reproducibility checks pass.

Raises
------
DomainError
    If `isempty(record_path)`.
InterruptException
    If the run is interrupted.
"""
function run_momentum_validation_check(
    record_path::String=DEFAULT_MOMENTUM_RECORD; bench=nothing
)::Bool
    return run_record_check(validation_case("spherical_momentum"), record_path; bench=bench)
end

"""
    run_porous_shell_validation_check(record_path::String=DEFAULT_POROUS_SHELL_RECORD; bench=nothing) -> Bool

Execute the porous shell validation benchmark and verify schema and metric
reproducibility against `record_path` (see `run_record_check`).

Parameters
----------
record_path : String, optional
    Path to the TOML validation record file.
bench : Any, optional
    Pre-evaluated benchmark tuple, or `nothing` to run
    `PorousShellValidation.evaluate_porous_shell_benchmark()`.

Returns
-------
Bool
    `true` when all validation and reproducibility checks pass.

Raises
------
DomainError
    If `isempty(record_path)`.
InterruptException
    If the run is interrupted.
"""
function run_porous_shell_validation_check(
    record_path::String=DEFAULT_POROUS_SHELL_RECORD; bench=nothing
)::Bool
    return run_record_check(validation_case("porous_shell"), record_path; bench=bench)
end

"""
    run_melting_shell_validation_check(record_path::String=DEFAULT_MELTING_SHELL_RECORD; bench=nothing) -> Bool

Execute the melting shell validation benchmark and verify schema and metric
reproducibility against `record_path` (see `run_record_check`).

Parameters
----------
record_path : String, optional
    Path to the TOML validation record file.
bench : Any, optional
    Pre-evaluated benchmark tuple, or `nothing` to run
    `MeltingShellValidation.evaluate_melting_shell_benchmark()`.

Returns
-------
Bool
    `true` when all validation and reproducibility checks pass.

Raises
------
DomainError
    If `isempty(record_path)`.
InterruptException
    If the run is interrupted.
"""
function run_melting_shell_validation_check(
    record_path::String=DEFAULT_MELTING_SHELL_RECORD; bench=nothing
)::Bool
    return run_record_check(validation_case("melting_shell"), record_path; bench=bench)
end

"""
    run_magma_ocean_conductivity_validation_check(record_path::String=DEFAULT_MAGMA_OCEAN_CONDUCTIVITY_RECORD; bench=nothing) -> Bool

Execute the magma-ocean conductivity validation benchmark and verify schema and metric
reproducibility against `record_path` (see `run_record_check`).

Parameters
----------
record_path : String, optional
    Path to the TOML validation record file.
bench : Any, optional
    Pre-evaluated benchmark tuple, or `nothing` to run
    `MagmaOceanConductivityValidation.evaluate_magma_ocean_benchmark()`.

Returns
-------
Bool
    `true` when all validation and reproducibility checks pass.

Raises
------
DomainError
    If `isempty(record_path)`.
InterruptException
    If the run is interrupted.
"""
function run_magma_ocean_conductivity_validation_check(
    record_path::String=DEFAULT_MAGMA_OCEAN_CONDUCTIVITY_RECORD; bench=nothing
)::Bool
    return run_record_check(
        validation_case("magma_ocean_conductivity"), record_path; bench=bench
    )
end

"""
    run_core_formation_validation_check(record_path::String=DEFAULT_CORE_FORMATION_RECORD; bench=nothing) -> Bool

Execute the core-formation validation benchmark and verify schema and metric
reproducibility against `record_path` (see `run_record_check`).

Parameters
----------
record_path : String, optional
    Path to the TOML validation record file.
bench : Any, optional
    Pre-evaluated benchmark tuple, or `nothing` to run
    `CoreFormationValidation.evaluate_core_formation_benchmark()`.

Returns
-------
Bool
    `true` when all validation and reproducibility checks pass.

Raises
------
DomainError
    If `isempty(record_path)`.
InterruptException
    If the run is interrupted.
"""
function run_core_formation_validation_check(
    record_path::String=DEFAULT_CORE_FORMATION_RECORD; bench=nothing
)::Bool
    return run_record_check(validation_case("core_formation"), record_path; bench=bench)
end

"""
    run_ice_hydration_validation_check(record_path::String=DEFAULT_ICE_HYDRATION_RECORD; bench=nothing) -> Bool

Execute the ice-hydration validation benchmark and verify schema and metric
reproducibility against `record_path` (see `run_record_check`).

Parameters
----------
record_path : String, optional
    Path to the TOML validation record file.
bench : Any, optional
    Pre-evaluated benchmark tuple, or `nothing` to run
    `IceHydrationValidation.evaluate_ice_hydration_benchmark()`.

Returns
-------
Bool
    `true` when all validation and reproducibility checks pass.

Raises
------
DomainError
    If `isempty(record_path)`.
InterruptException
    If the run is interrupted.
"""
function run_ice_hydration_validation_check(
    record_path::String=DEFAULT_ICE_HYDRATION_RECORD; bench=nothing
)::Bool
    return run_record_check(validation_case("ice_hydration"), record_path; bench=bench)
end

"""
    run_hydrothermal_flow_validation_check(record_path::String=DEFAULT_HYDROTHERMAL_FLOW_RECORD; bench=nothing) -> Bool

Execute the hydrothermal-flow validation benchmark and verify schema and metric
reproducibility against `record_path` (see `run_record_check`).

Parameters
----------
record_path : String, optional
    Path to the TOML validation record file.
bench : Any, optional
    Pre-evaluated benchmark tuple, or `nothing` to run
    `HydrothermalFlowValidation.evaluate_hydrothermal_flow_benchmark()`.

Returns
-------
Bool
    `true` when all validation and reproducibility checks pass.

Raises
------
DomainError
    If `isempty(record_path)`.
InterruptException
    If the run is interrupted.
"""
function run_hydrothermal_flow_validation_check(
    record_path::String=DEFAULT_HYDROTHERMAL_FLOW_RECORD; bench=nothing
)::Bool
    return run_record_check(validation_case("hydrothermal_flow"), record_path; bench=bench)
end

"""
    run_volatile_transport_validation_check(record_path::String=DEFAULT_VOLATILE_TRANSPORT_RECORD; bench=nothing) -> Bool

Execute the volatile-transport validation benchmark and verify schema and metric
reproducibility against `record_path` (see `run_record_check`).

Parameters
----------
record_path : String, optional
    Path to the TOML validation record file.
bench : Any, optional
    Pre-evaluated benchmark tuple, or `nothing` to run
    `VolatileTransportValidation.evaluate_volatile_transport_benchmark()`.

Returns
-------
Bool
    `true` when all validation and reproducibility checks pass.

Raises
------
DomainError
    If `isempty(record_path)`.
InterruptException
    If the run is interrupted.
"""
function run_volatile_transport_validation_check(
    record_path::String=DEFAULT_VOLATILE_TRANSPORT_RECORD; bench=nothing
)::Bool
    return run_record_check(validation_case("volatile_transport"), record_path; bench=bench)
end

"""
    run_accretion_telescoping_validation_check(record_path::String=DEFAULT_ACCRETION_TELESCOPING_RECORD; bench=nothing) -> Bool

Execute the accretion-and-telescoping validation benchmark and verify schema and metric
reproducibility against `record_path` (see `run_record_check`).

Parameters
----------
record_path : String, optional
    Path to the TOML validation record file.
bench : Any, optional
    Pre-evaluated benchmark tuple, or `nothing` to run
    `AccretionTelescopingValidation.evaluate_accretion_telescoping_benchmark()`.

Returns
-------
Bool
    `true` when all validation and reproducibility checks pass.

Raises
------
DomainError
    If `isempty(record_path)`.
InterruptException
    If the run is interrupted.
"""
function run_accretion_telescoping_validation_check(
    record_path::String=DEFAULT_ACCRETION_TELESCOPING_RECORD; bench=nothing
)::Bool
    return run_record_check(
        validation_case("accretion_telescoping"), record_path; bench=bench
    )
end

"""
    run_i2elvis_crosscode_validation_check(record_path::String=DEFAULT_I2ELVIS_CROSSCODE_RECORD; bench=nothing) -> Bool

Execute the i2elvis cross-code validation benchmark and verify schema and metric
reproducibility against `record_path` (see `run_record_check`).

Parameters
----------
record_path : String, optional
    Path to the TOML validation record file.
bench : Any, optional
    Pre-evaluated benchmark tuple, or `nothing` to run
    `I2ElvisCrossCodeValidation.evaluate_i2elvis_crosscode_benchmark()`.

Returns
-------
Bool
    `true` when all validation and reproducibility checks pass.

Raises
------
DomainError
    If `isempty(record_path)`.
InterruptException
    If the run is interrupted.
"""
function run_i2elvis_crosscode_validation_check(
    record_path::String=DEFAULT_I2ELVIS_CROSSCODE_RECORD; bench=nothing
)::Bool
    return run_record_check(validation_case("i2elvis_crosscode"), record_path; bench=bench)
end

"""
    run_sphere_l16_3d_validation_check(record_path::String=DEFAULT_SPHERE_L16_3D_RECORD; bench=nothing) -> Bool

Execute the 3-D spherical geometry and Lichtenberg et al. (2016a) validation benchmark and
verify schema and metric reproducibility against `record_path` (see `run_record_check`).

Parameters
----------
record_path : String, optional
    Path to the TOML validation record file.
bench : Any, optional
    Pre-evaluated benchmark tuple, or `nothing` to run
    `SphereL16ThreeDValidation.evaluate_sphere_l16_3d_benchmark()`.

Returns
-------
Bool
    `true` when all validation and reproducibility checks pass.

Raises
------
DomainError
    If `isempty(record_path)`.
InterruptException
    If the run is interrupted.
"""
function run_sphere_l16_3d_validation_check(
    record_path::String=DEFAULT_SPHERE_L16_3D_RECORD; bench=nothing
)::Bool
    return run_record_check(validation_case("sphere_l16_3d"), record_path; bench=bench)
end

"""
    run_aqueous_isotopes_validation_check(record_path::String=DEFAULT_AQUEOUS_ISOTOPES_RECORD; bench=nothing) -> Bool

Execute the aqueous-isotopes validation benchmark and verify schema and metric
reproducibility against `record_path` (see `run_record_check`).

Parameters
----------
record_path : String, optional
    Path to the TOML validation record file.
bench : Any, optional
    Pre-evaluated benchmark tuple, or `nothing` to run
    `AqueousIsotopesValidation.evaluate_aqueous_isotopes_benchmark()`.

Returns
-------
Bool
    `true` when all validation and reproducibility checks pass.

Raises
------
DomainError
    If `isempty(record_path)`.
InterruptException
    If the run is interrupted.
"""
function run_aqueous_isotopes_validation_check(
    record_path::String=DEFAULT_AQUEOUS_ISOTOPES_RECORD; bench=nothing
)::Bool
    return run_record_check(validation_case("aqueous_isotopes"), record_path; bench=bench)
end

"""
    select_validation_shard(cases, shard_index::Int, shard_count::Int) -> Vector

Select the deterministic round-robin subset of validation `cases` assigned to shard
`shard_index` out of `shard_count`.

Parameters
----------
cases : AbstractVector or Tuple
    Ordered collection of validation case descriptors.
shard_index : Int
    1-based shard index (`1 <= shard_index <= shard_count`).
shard_count : Int
    Total number of shards (`shard_count >= 1`).

Returns
-------
Vector
    Subset of `cases` where `mod1(i, shard_count) == shard_index`.

Raises
------
ArgumentError
    If `shard_count < 1` or `shard_index` is outside `1:shard_count`.
"""
function select_validation_shard(cases, shard_index::Int, shard_count::Int)
    shard_count >= 1 || throw(ArgumentError("shard_count must be >= 1, got $shard_count"))
    1 <= shard_index <= shard_count ||
        throw(ArgumentError("shard_index must lie in 1:$shard_count, got $shard_index"))
    return [case for (i, case) in enumerate(cases) if mod1(i, shard_count) == shard_index]
end

"""
    _parse_validation_shard(spec::AbstractString) -> Union{Nothing,Tuple{Int,Int}}

Parse a `"k/N"` shard selector string for `run_validation_cli`.

Parameters
----------
spec : AbstractString
    Shard selector string of the form `"k/N"` with positive integers `1 <= k <= N`.

Returns
-------
Union{Nothing,Tuple{Int,Int}}
    `(k, N)` on valid input, or `nothing` when the format, range, or `Int` bounds are invalid.
"""
function _parse_validation_shard(spec::AbstractString)::Union{Nothing,Tuple{Int,Int}}
    m = match(r"\A([1-9][0-9]*)/([1-9][0-9]*)\z", spec)
    m === nothing && return nothing
    k = tryparse(Int, m.captures[1])
    n = tryparse(Int, m.captures[2])
    (k === nothing || n === nothing || k > n) && return nothing
    return (k, n)
end

"""
    run_validation_cli(args::Vector{String}=ARGS; bench=nothing, darcy_bench=nothing, compaction_bench=nothing, diffusion_bench=nothing, momentum_bench=nothing, porous_shell_bench=nothing, melting_shell_bench=nothing, magma_ocean_conductivity_bench=nothing, core_formation_bench=nothing, ice_hydration_bench=nothing, hydrothermal_flow_bench=nothing, volatile_transport_bench=nothing, accretion_telescoping_bench=nothing, i2elvis_crosscode_bench=nothing, sphere_l16_3d_bench=nothing, aqueous_isotopes_bench=nothing) -> Int

Run the command-line validation check. Without a record path it checks every record of
`VALIDATION_CASES` in order and collects garbage after each case, then runs the static
check of every record of `STATIC_VALIDATION_CASES`. When `--shard=k/N` is passed, only the
round-robin subset for shard `k` out of `N` is checked across both tables. With a record
path it checks that record only, with the entry of `VALIDATION_CASES` or
`STATIC_VALIDATION_CASES` whose id is the `metadata.id` of the record; a missing or
unreadable file and an id outside both tables are reported as errors. An argument other than
`--check` or `--shard=k/N` that starts with `-`, combining `--shard=k/N` with a record path,
and a second record path are usage errors.

Parameters
----------
args : Vector{String}, optional
    Command-line arguments (`--check`, optional `--shard=k/N`, or at most one `record_path`).
bench : Any, optional
    Pre-evaluated conduction benchmark tuple, or `nothing` to evaluate on demand.
darcy_bench : Any, optional
    Pre-evaluated Darcy flow benchmark tuple, or `nothing` to evaluate on demand.
compaction_bench : Any, optional
    Pre-evaluated compaction benchmark tuple, or `nothing` to evaluate on demand.
diffusion_bench : Any, optional
    Pre-evaluated pressure diffusion benchmark tuple, or `nothing` to evaluate on demand.
momentum_bench : Any, optional
    Pre-evaluated momentum benchmark tuple, or `nothing` to evaluate on demand.
porous_shell_bench : Any, optional
    Pre-evaluated porous shell benchmark tuple, or `nothing` to evaluate on demand.
melting_shell_bench : Any, optional
    Pre-evaluated melting shell benchmark tuple, or `nothing` to evaluate on demand.
magma_ocean_conductivity_bench : Any, optional
    Pre-evaluated magma-ocean conductivity benchmark tuple, or `nothing` to evaluate on demand.
core_formation_bench : Any, optional
    Pre-evaluated core-formation benchmark tuple, or `nothing` to evaluate on demand.
ice_hydration_bench : Any, optional
    Pre-evaluated ice-hydration benchmark tuple, or `nothing` to evaluate on demand.
hydrothermal_flow_bench : Any, optional
    Pre-evaluated hydrothermal-flow benchmark tuple, or `nothing` to evaluate on demand.
volatile_transport_bench : Any, optional
    Pre-evaluated volatile-transport benchmark tuple, or `nothing` to evaluate on demand.
accretion_telescoping_bench : Any, optional
    Pre-evaluated accretion-telescoping benchmark tuple, or `nothing` to evaluate on demand.
i2elvis_crosscode_bench : Any, optional
    Pre-evaluated i2elvis cross-code benchmark tuple, or `nothing` to evaluate on demand.
sphere_l16_3d_bench : Any, optional
    Pre-evaluated 3-D spherical geometry and L16a benchmark tuple, or `nothing` to evaluate on demand.
aqueous_isotopes_bench : Any, optional
    Pre-evaluated aqueous-isotopes benchmark tuple, or `nothing` to evaluate on demand.

Returns
-------
Int
    Exit code (`0` on pass, `1` on validation failure, `2` on invalid command line).

Raises
------
InterruptException
    If the run is interrupted.
"""
function run_validation_cli(
    args::Vector{String}=ARGS;
    bench=nothing,
    darcy_bench=nothing,
    compaction_bench=nothing,
    diffusion_bench=nothing,
    momentum_bench=nothing,
    porous_shell_bench=nothing,
    melting_shell_bench=nothing,
    magma_ocean_conductivity_bench=nothing,
    core_formation_bench=nothing,
    ice_hydration_bench=nothing,
    hydrothermal_flow_bench=nothing,
    volatile_transport_bench=nothing,
    accretion_telescoping_bench=nothing,
    i2elvis_crosscode_bench=nothing,
    sphere_l16_3d_bench=nothing,
    aqueous_isotopes_bench=nothing,
    record_checker=run_record_check,
    static_checker=run_static_record_check,
)::Int
    benches = (;
        bench,
        darcy_bench,
        compaction_bench,
        diffusion_bench,
        momentum_bench,
        porous_shell_bench,
        melting_shell_bench,
        magma_ocean_conductivity_bench,
        core_formation_bench,
        ice_hydration_bench,
        hydrothermal_flow_bench,
        volatile_transport_bench,
        accretion_telescoping_bench,
        i2elvis_crosscode_bench,
        sphere_l16_3d_bench,
        aqueous_isotopes_bench,
    )
    usage_msg = "Usage: julia --project=. tools/check_validation.jl [--check] [--shard=k/N | record_path]"
    record_path = nothing
    shard = nothing
    for arg in args
        arg == "--check" && continue
        if startswith(arg, "--shard=")
            if shard !== nothing
                println(stderr, usage_msg)
                return 2
            end
            parsed = _parse_validation_shard(arg[9:end])
            if parsed === nothing
                println(stderr, usage_msg)
                return 2
            end
            shard = parsed
            continue
        end
        if startswith(arg, "-") || record_path !== nothing
            println(stderr, usage_msg)
            return 2
        end
        record_path = arg
    end
    if shard !== nothing && record_path !== nothing
        println(stderr, usage_msg)
        return 2
    end
    if record_path === nothing
        dyn_cases = if shard === nothing
            VALIDATION_CASES
        else
            select_validation_shard(VALIDATION_CASES, shard[1], shard[2])
        end
        stat_cases = if shard === nothing
            STATIC_VALIDATION_CASES
        else
            select_validation_shard(STATIC_VALIDATION_CASES, shard[1], shard[2])
        end
        all_ok = true
        for case in dyn_cases
            ok = record_checker(
                case, case.record; bench=getfield(benches, case.bench_keyword)
            )
            all_ok &= ok
            GC.gc()
        end
        for case in stat_cases
            all_ok &= static_checker(case, case.record)
        end
        return all_ok ? 0 : 1
    end
    if !isfile(record_path)
        println(stderr, "Validation record file not found: $record_path")
        return 1
    end
    raw = try
        TOML.parsefile(record_path)
    catch err
        err isa InterruptException && rethrow()
        println(stderr, "[schema] Cannot parse $record_path: $(sprint(showerror, err))")
        return 1
    end
    meta = get(raw, "metadata", Dict{String,Any}())
    rec_id = meta isa AbstractDict ? string(get(meta, "id", "")) : ""
    case = validation_case(rec_id)
    if case === nothing
        static_case = static_validation_case(rec_id)
        if static_case === nothing
            println(stderr, "[schema] Unknown record id '$rec_id' in $record_path")
            return 1
        end
        return run_static_record_check(static_case, record_path) ? 0 : 1
    end
    ok = run_record_check(
        case, record_path; bench=getfield(benches, case.bench_keyword), raw=raw
    )
    return ok ? 0 : 1
end

if abspath(PROGRAM_FILE) == @__FILE__
    exit(Base.invokelatest(run_validation_cli, ARGS))
end
