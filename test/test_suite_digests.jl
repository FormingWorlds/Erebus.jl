# The digest of each suite record holds the limits, the references and the constants of the
# suite, and the static check compares the rules of the record with those of the code.
using Test
using TOML

const SD_BENCHMARKS = normpath(joinpath(@__DIR__, "..", "benchmarks"))
for (file, mod) in (
    ("sphere_l16_3d", :SphereL16ThreeDValidation),
    ("accretion_telescoping", :AccretionTelescopingValidation),
    ("hydrothermal_flow", :HydrothermalFlowValidation),
)
    isdefined(@__MODULE__, mod) || include(joinpath(SD_BENCHMARKS, "validation_$file.jl"))
end
const SD_ATV = AccretionTelescopingValidation
const SD_CFV = SD_ATV.CFV
const SD_PSV = SD_CFV.PSV

# Suite => constants outside the metric rules that the digest must hold
const SD_SUITES = (
    ("accretion_telescoping", SD_ATV, ("T_DEHYD_EQ_0", "M_H2O_REF", "GL_PANELS")),
    ("core_formation", SD_CFV, ("GL_PANELS", "GL_ORDER", "T_SOL")),
    ("hydrothermal_flow", HydrothermalFlowValidation, ("RATIO_AL_CHOND", "K_ROCK_CASE")),
    (
        "i2elvis_crosscode",
        SphereL16ThreeDValidation.ICV,
        ("SUITE_D6_WET_SHELL_SHIFT_REF", "I2ELVIS_TAU_DENOM_S", "F_DISAGG_THRESHOLD"),
    ),
    ("ice_hydration", SD_ATV.IHV, ("LOG_COMP_REF", "T_DEHYD_EQ_0")),
    ("magma_ocean_conductivity", SD_CFV.MOSV, ("GL_PANELS", "GL_ORDER", "T_SOL")),
    ("melting_shell", SD_CFV.MSV, ("GL_PANELS", "GL_ORDER")),
    ("porous_shell", SD_PSV, ("GL_PANELS", "GL_ORDER")),
    ("sphere_l16_3d", SphereL16ThreeDValidation, ("K_TURB_FLOOR_REF", "T_SINTER_REF")),
    ("volatile_transport", SD_ATV.VTV, ("M_H2O_REF", "R_GAS_REF", "GL_PANELS")),
)

_wider(lim) = merge(lim, (; atol=1.5 * lim.atol, rtol=1.5 * lim.rtol))
_change_one(f, id, change) = x -> x == id ? change(f(x)) : f(x)

@testset "Digests of the suite records" begin
    @testset "$name" for (name, mod, constants) in SD_SUITES
        path = joinpath(SD_BENCHMARKS, "records", "$(name)_suite.toml")
        raw = TOML.parsefile(path)
        sha = mod.suite_config_sha256()
        @test raw["metadata"]["config_sha256"] == sha

        # The text holds 1 rule of each metric, so a wider limit of any of them changes it
        text = SD_PSV.suite_digest_text(mod)
        ids = mod.suite_metric_ids()
        @test all(id -> occursin("\nlimit.$id=", text), ids)
        @test all(ids) do id
            wide = _change_one(mod.suite_limit, id, _wider)
            return SD_PSV.suite_digest_text(mod; limit=wide) != text
        end
        wide = _change_one(mod.suite_limit, last(ids), _wider)
        @test mod.suite_config_sha256(; limit=wide) != sha

        # The constants that set the reference solution, not only the limits
        @test all(c -> occursin(Regex("constant\\.([A-Za-z0-9]+\\.)?$c="), text), constants)
        @test !occursin("constant.CI_", text)
        @test !occursin("REPLAY_", text)
    end

    @testset "A changed reference changes the digest" begin
        for (name, mod, _) in SD_SUITES
            name in ("i2elvis_crosscode", "sphere_l16_3d") && continue
            id = first(mod.suite_metric_ids())
            moved = _change_one(mod.suite_reference, id, x -> x + 1.0e-3 * max(1.0, abs(x)))
            text = SD_PSV.suite_digest_text(mod; reference=moved)
            @test count("\nreference.", text) == length(mod.suite_metric_ids())
            @test mod.suite_config_sha256(; reference=moved) != mod.suite_config_sha256()
        end
    end

    @testset "Numbers in a fixed form" begin
        # Differences in the last bits between processors do not change the digest
        last_bit = nextfloat(log(0.01))
        @test isequal(SD_PSV.digest_value(log(0.01)), SD_PSV.digest_value(last_bit))
        @test SD_PSV.digest_value(0.35) != SD_PSV.digest_value(0.35 * (1.0 + 1.0e-9))
        @test isequal(SD_PSV.digest_value((65, 8.0)), "[65, 8.00000000000e+00]")
        @test isequal(SD_PSV.digest_value((; b=1, a=2.5)), "[b=1, a=2.50000000000e+00]")
        entries = [(:H2, :CO2) => 4.09e21, (:H2, :N2) => 4.71e21]
        text = SD_PSV.digest_value(Dict(entries))
        @test SD_PSV.digest_value(Dict(reverse(entries))) == text
        @test SD_PSV.digest_value(Dict((:H2, :CO2) => 4.09e21)) != text
    end

    @testset "Step histories retain their case names in sorted order" begin
        steps = SD_ATV.VTV.read_steps_2d()
        tags = String.(collect(keys(SD_ATV.VTV.STEPS_2D)))
        @test tags == sort!(collect(keys(steps)))
        @test all(t -> isequal(SD_ATV.VTV.steps_2d(t), steps[t]), tags)
    end

    @testset "Known failure values and bands belong to their suite" begin
        for (name, mod, _) in SD_SUITES
            lines = split(SD_PSV.suite_digest_text(mod), '\n')
            bands = filter(x -> first(x) == name * "_suite", SD_PSV.KNOWN_FAILURES)
            @test count(startswith("known_failure."), lines) == length(bands)
            for (_, id, _, value, band, _) in bands
                pair = SD_PSV.digest_value((value, band))
                @test any(isequal("known_failure.$id=$pair"), lines)
            end
        end
    end

    @testset "Reference coefficients and cross-case limits" begin
        for (mod, key, value) in (
            (SD_PSV, "COLD_PRESSURE_BAR", 0.13),
            (SD_ATV, "TELESCOPING_CENTRE_LIMIT_K", 2.5),
            (HydrothermalFlowValidation, "CORE_COOLING_MIN_K", 75.0),
            (SphereL16ThreeDValidation.ICV, "CORE_RADIUS_CONTRAST_MIN", 0.15),
            (SphereL16ThreeDValidation, "FIG11_T_REF_K", 1579.0),
        )
            lines = split(SD_PSV.suite_digest_text(mod), '\n')
            @test any(isequal("constant.$key=$(SD_PSV.digest_value(value))"), lines)
        end
        for mod in (SphereL16ThreeDValidation.ICV, SphereL16ThreeDValidation)
            lines = split(SD_PSV.suite_digest_text(mod), '\n')
            for (key, value) in (
                ("COLD_PRESSING_REF", mod.Erebus.COLD_PRESSING),
                ("SINTERING_REF", mod.Erebus.SINTERING),
                ("POROUS_K_REF", mod.Erebus.POROUS_CONDUCTIVITY),
            )
                field = ".$key=$(SD_PSV.digest_value(value))"
                @test any(endswith(field), lines)
            end
        end
        for mod in (SD_ATV.VTV, SD_ATV)
            lines = split(SD_PSV.suite_digest_text(mod), '\n')
            eta = SD_PSV.digest_value(SD_CFV.ETA_MAX_CASE)
            @test any(isequal("constant.CoreFormationValidation.ETA_MAX_CASE=$eta"), lines)
            for key in (
                "SPECIES_MOLAR_KG",
                "SPECIES_AMU_REF",
                "SPECIES_DIAM_PM_REF",
                "MOL_B1000_REF",
            )
                @test any(line -> occursin(".$key=", line), lines)
            end
        end
    end

    @testset "Diffusion at 1000 K affects both volatile references" begin
        vtv = SD_ATV.VTV
        table = vtv.MOL_B1000_REF
        key = (:H2, :CO2)
        original = table[key]
        suites = (vtv, SD_ATV)
        hashes = map(mod -> mod.suite_config_sha256(), suites)
        try
            table[key] = 2 * original
            b = vtv.binary_diffusion_1d(:H2, :CO2, 1000.0)
            @test isapprox(b, 2 * original; rtol=1.0e-14)
            for (mod, sha) in zip(suites, hashes)
                @test mod.suite_config_sha256() != sha
            end
        finally
            table[key] = original
        end
        @test map(mod -> mod.suite_config_sha256(), suites) == hashes
    end

    @testset "Each comparison field affects the limit independently" begin
        mod = SphereL16ThreeDValidation
        id = "profile_rmse_1d_geom_small_l0_sph_nx65"
        lim = mod.suite_limit(id)
        sha = mod.suite_config_sha256()
        m = Dict{String,Any}(
            "id" => id,
            "atol" => lim.atol,
            "rtol" => lim.rtol,
            "comparison" => lim.comparison,
        )
        @test isempty(SD_PSV.push_limit_errors!(String[], m, lim))
        for delta in ((; atol=35.000000000042), (; rtol=0.01), (; comparison="isapprox"))
            changed = merge(lim, delta)
            errors = SD_PSV.push_limit_errors!(String[], m, changed)
            @test any(e -> occursin("Recorded tolerance of '$id'", e), errors)
            limit = _change_one(mod.suite_limit, id, x -> merge(x, delta))
            @test mod.suite_config_sha256(; limit) != sha
        end
    end

    @testset "Incomplete references in $name" for (name, mod) in (
        ("accretion_telescoping", SD_ATV),
        ("i2elvis_crosscode", SphereL16ThreeDValidation.ICV),
        ("sphere_l16_3d", SphereL16ThreeDValidation),
        ("volatile_transport", SD_ATV.VTV),
    )
        path = joinpath(SD_BENCHMARKS, "records", "$(name)_suite.toml")
        raw = TOML.parsefile(path)
        metrics = raw["metrics"]
        refs = Dict{String,Float64}(m["id"] => m["reference"] for m in metrics)
        check = mod.check_suite_record_static
        ok, errors = check(path; refs, check_doc_sync=false)
        @test ok
        @test isempty(errors)
        k = something(findfirst(m -> haskey(m, "known_failure"), metrics), 1)
        id = metrics[k]["id"]
        partial = delete!(copy(refs), id)
        ok, errors = check(path; refs=partial, check_doc_sync=false)
        @test !ok
        @test any(e -> occursin("'$id'", e), errors)
        mktempdir() do dir
            bad = joinpath(dir, "bad.toml")
            metrics[k]["atol"] *= 1.01
            open(io -> TOML.print(io, raw), bad, "w")
            for supplied in (refs, partial)
                ok, errors = check(bad; refs=supplied, check_doc_sync=false)
                @test !ok
                @test any(e -> occursin("Recorded tolerance of '$id'", e), errors)
            end
        end
    end

    @testset "I2ELVIS rejects a record from another suite" begin
        path = joinpath(SD_BENCHMARKS, "records", "melting_shell_suite.toml")
        ok, errors = SphereL16ThreeDValidation.ICV.check_suite_record_static(
            path; refs=Dict{String,Float64}(), check_doc_sync=false
        )
        @test !ok
        @test any(e -> occursin("Expected id 'i2elvis_crosscode_suite'", e), errors)
    end

    @testset "Other rules in the record of $name" for (name, mod, _) in SD_SUITES
        path = joinpath(SD_BENCHMARKS, "records", "$(name)_suite.toml")
        metrics = TOML.parsefile(path)["metrics"]
        # The 1-D references of these 2 suites take long, so the check gets the recorded ones
        refs = if name in ("i2elvis_crosscode", "sphere_l16_3d")
            (; refs=Dict{String,Float64}(m["id"] => m["reference"] for m in metrics))
        else
            (;)
        end
        known = findfirst(m -> haskey(m, "known_failure"), metrics)
        mktempdir() do dir
            for k in unique((1, something(known, 1)))
                for (key, change) in (
                    ("atol", x -> 1.01x + 1.0e-6),
                    ("reference", x -> x + 1.0e-3 * max(1.0, abs(x))),
                )
                    raw = TOML.parsefile(path)
                    m = raw["metrics"][k]
                    m[key] = change(Float64(m[key]))
                    bad = joinpath(dir, "bad.toml")
                    open(io -> TOML.print(io, raw), bad, "w")
                    ok, errs = mod.check_suite_record_static(
                        bad; check_doc_sync=false, refs...
                    )
                    @test !ok
                    @test any(e -> occursin("'$(m["id"])'", e), errs)
                end
            end
        end
    end
end
