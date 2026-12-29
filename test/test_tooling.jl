# test/test_tooling.jl
# Self-tests for developer tooling and linter infrastructure.

using Test
using TOML
using Erebus

include(joinpath(@__DIR__, "..", "tools", "check_doc_numbers.jl"))
include(joinpath(@__DIR__, "..", "tools", "check_test_quality.jl"))
include(joinpath(@__DIR__, "..", "tools", "check_architecture.jl"))

@testset "Hydrated silicate in the sphere agrees with the record on the page" begin
    path = joinpath(DEFAULT_RECORDS_DIR, "pore_heat.toml")
    record = TOML.parsefile(path)
    project_root = normpath(joinpath(@__DIR__, ".."))
    @test sphere_input_digest(project_root) == record["metadata"]["config_sha256"]
    @test first(validate_record_dict(record; require_doc_pages=true))
    checks = Module(:SphereRecordChecks)
    Base.include(checks, joinpath(@__DIR__, "..", "tools", "check_validation.jl"))
    cli = Base.invokelatest(getfield, checks, :run_validation_cli)
    @test Base.invokelatest(cli, [path]) == 0
    fine = only(filter(m -> m["id"] == "shells_1920", record["metrics"]))
    @test isapprox(fine["value"], 0.713; atol=0.002, rtol=0.0)
    for (change, message) in (
        (r -> delete!(r["config"], "shells"), "missing required key 'shells'"),
        (r -> delete!(r["metadata"], "page"), "Expected the pore heat page"),
        (r -> (r["metadata"]["config_sha256"] = repeat("0", 64)), "sphere inputs"),
        (r -> reverse!(r["config"]["nodes"]), "sphere grids"),
        (r -> (r["config"]["coarser_shares"][end] = 0.713), "archived measurements"),
        (r -> pop!(r["config"]["commands"]), "sphere commands"),
        (r -> (r["config"]["c_sha256"] = ""), "source digest"),
        (r -> pop!(r["config"]["external"]), "external measurements"),
        (r -> delete!(r["config"]["external"][1], "args"), "external measurements"),
        (r -> popfirst!(r["metrics"]), "four sphere grids"),
        (r -> (r["metrics"][1]["value"] = 0.7109), "fails comparison"),
        (r -> (r["metrics"][2]["age_Myr"] = 4.49), "comparison for nodes_33"),
        (r -> reverse!(r["config"]["coarser_shares"]), "archived measurements"),
        (r -> (r["config"]["external"][1]["share"] = 0.2), "archived measurements"),
        (r -> (r["config"]["external"][1]["front_km"] = true), "external measurements"),
        (
            r -> (r["config"]["external"][1]["args"] = repeat("x | ", 5) * "y"),
            "external measurements",
        ),
        (r -> (r["config"]["c_sha256"] *= "\n"), "source digest"),
        (r -> (r["metrics"][1]["rtol"] = false), "comparison for shells_1920"),
        (r -> (r["metrics"][2]["nx"] = 65), "comparison for nodes_33"),
        (r -> (r["metrics"][3]["value"] = NaN), "not the value"),
        (r -> (r["metrics"][4]["value"] = 0.713), "meets its limit"),
        (r -> (r["metrics"][4]["value"] -= 0.001), "archived measurements"),
        (r -> (r["metrics"][1]["reference"] = 0.7125), "comparison for shells_1920"),
        (r -> (r["metrics"][1]["atol"] = 0.003), "comparison for shells_1920"),
        (r -> (r["metrics"][2]["age_Myr"] = 4.5), "comparison for nodes_33"),
        (r -> pop!(r["config"]["late_shares"]), "sphere grids"),
        (r -> (r["config"]["external"][1]["args"] = "x"), "external measurements"),
        (
            r -> (
                r["config"]["external"][1]["args"] =
                    "x" * r["config"]["external"][1]["args"]
            ),
            "external measurements",
        ),
        (r -> (r["config"]["external"][1]["program"] = "unknown"), "external measurements"),
        (r -> (r["config"]["external"][1]["share"] = NaN), "external measurements"),
        (r -> (r["config"]["driver_sha256"] = ["abc"]), "driver digest"),
        (r -> (r["config"]["binaries"]["f2000"] = "abc"), "binary digest"),
        (r -> (r["config"]["late_Myr"] = 8.0), "sphere grids"),
    )
        bad = deepcopy(record)
        change(bad)
        ok, errors = validate_record_dict(bad; check_doc_sync=false)
        @test !ok
        @test any(e -> occursin(message, e), errors)
    end
    for (key, value) in (
        ("pore_properties", "constant"),
        ("archive", 123),
        ("archive", "  "),
        ("c_source", Any[]),
        ("c_source", ""),
        ("coarser_shares", record["config"]["coarser_shares"][1:4]),
    )
        bad = deepcopy(record)
        bad["config"][key] = value
        @test bad != record
        errors = pore_heat_record_errors(bad)
        @test errors == ["Invalid sphere field $key"]
    end
    edited = deepcopy(record)
    edited["metadata"]["title"] *= " in the sphere"
    @test first(validate_record_dict(edited; check_doc_sync=false))
    mktempdir() do root
        for file in (
            "configs/hydrothermal_reaction_on_32.toml",
            "benchmarks/validation_pore_heat.jl",
            "benchmarks/validation_ice_melting.jl",
        )
            mkpath(dirname(joinpath(root, file)))
            cp(joinpath(@__DIR__, "..", file), joinpath(root, file))
        end
        model = joinpath(root, "benchmarks", "validation_pore_heat.jl")
        open(io -> println(io, "# End of the benchmark"), model, "a")
        @test isempty(pore_heat_record_errors(record; root))
        source = read(model, String)
        for (old, new) in (
            (
                "    file = joinpath(@__DIR__",
                "    # Configuration\n    file = joinpath(@__DIR__",
            ),
            ("        wall = @elapsed", "\n        wall = @elapsed"),
            ("    decay_heat(t_yr) -> Float64", "decay_heat(t_yr) -> Float64"),
        )
            @test count(old, source) == 1
            write(model, replace(source, old => new))
            @test read(model, String) != source
            @test sphere_input_digest(root) == record["metadata"]["config_sha256"]
        end
        for (old, new) in (
            ("(filling.T_melt, filling.dT_ice)", "(250.0, 20.0)"),
            ("_melting_range(::Tuple) = (273.0", "_melting_range(::Tuple) = (253.0"),
        )
            @test count(old, source) == 1
            write(model, replace(source, old => new))
            @test occursin(new, read(model, String))
            @test any(
                occursin("sphere inputs", e) for e in pore_heat_record_errors(record; root)
            )
        end
        marker = "const REACTION_METAL = 0.2"
        @test count(marker, source) == 1
        for method in (
            "decay_heat(x::Int)::Float64 = 0.0",
            "decay_heat(x::T) where {T<:Integer} = 0.0",
            "@inline decay_heat(x::Float64) = 0.0",
        )
            write(model, replace(source, marker => marker * "\n" * method))
            @test count(method, read(model, String)) == 1
            @test_throws ArgumentError sphere_input_digest(root)
            @test any(
                occursin("decay_heat", e) for e in pore_heat_record_errors(record; root)
            )
        end
        for (invalid, reason) in (
            (replace(source, marker => ""), "REACTION_METAL"),
            (replace(source, marker => marker * "\n" * marker), "REACTION_METAL"),
            (source * "\nmodule Extra end\n", "one benchmark module"),
        )
            write(model, invalid)
            @test read(model, String) != source
            @test_throws ArgumentError sphere_input_digest(root)
            @test any(occursin(reason, e) for e in pore_heat_record_errors(record; root))
        end
        write(model, replace(source, "\n" => "\r\n"))
        @test isempty(pore_heat_record_errors(record; root))
        write(model, source)
        ice = joinpath(root, "benchmarks", "validation_ice_melting.jl")
        text = read(ice, String)
        changed = replace(text, "333.55e3" => "100.0e3")
        @test changed != text
        write(ice, changed)
        @test any(e -> occursin("sphere inputs", e), pore_heat_record_errors(record; root))
        repinned = deepcopy(record)
        repinned["metadata"]["config_sha256"] = sphere_input_digest(root)
        errors = pore_heat_record_errors(repinned; root)
        @test any(occursin("archived measurements", e) for e in errors)
        write(ice, replace(text, "ICE_HEAT = 1000.0" => "ICE_HEAT =\n    1000.0"))
        @test read(ice, String) != text
        @test isempty(pore_heat_record_errors(record; root))
        write(ice, replace(read(ice, String), "333.55e3" => "100.0e3"))
        @test any(
            occursin("sphere inputs", e) for e in pore_heat_record_errors(record; root)
        )
    end
    sphere = Base.invokelatest(getfield, checks, :BoundShareValidation)
    check = Base.invokelatest(getfield, sphere, :check_bound_share_record)
    @test_throws DomainError Base.invokelatest(check, "")
    mktempdir() do dir
        file = joinpath(dir, "bad.toml")
        @test !first(Base.invokelatest(check, file))
        write(file, "[")
        @test !first(Base.invokelatest(check, file))
        write(file, "[metadata]\nid = 'wrong'")
        @test !first(Base.invokelatest(check, file))
        bad = deepcopy(record)
        reverse!(bad["config"]["coarser_shares"])
        open(io -> TOML.print(io, bad), file, "w")
        @test Base.invokelatest(cli, [file]) == 1
        page = record["metadata"]["page"]
        mkpath(dirname(joinpath(dir, page)))
        text = read(joinpath(VALIDATION_DOCS_DIR, page), String)
        for mode in ("light", "dark")
            name = "validation_pore_heat_share_$(mode).svg"
            @test isfile(joinpath(VALIDATION_DOCS_DIR, "assets", name))
            @test occursin("](../assets/$name)", text)
        end
        block = render_validation_markdown_block(record)
        @test occursin(block, text)
        stale = replace(block, string(fine["value"]) => "0.7109")
        @test stale != block
        write(joinpath(dir, page), replace(text, block => stale))
        @test !first(validate_record_dict(record; docs_dir=dir))
        exporter = Module(:SphereExport)
        Base.include(
            exporter, joinpath(@__DIR__, "..", "tools", "export_validation_pore_heat.jl")
        )
        export_page = Base.invokelatest(getfield, exporter, :export_pore_heat!)
        @test Base.invokelatest(export_page, ["--bad"]; docs_dir=dir) == 2
        for (name, reason) in (
            (joinpath(dir, "absent.toml"), "Record not found"),
            (
                joinpath(DEFAULT_RECORDS_DIR, "porous_shell.toml"),
                "Expected the pore_heat record",
            ),
        )
            log = joinpath(dir, "message.txt")
            code = open(log, "w") do io
                redirect_stderr(io) do
                    Base.invokelatest(export_page, String[]; path=name, docs_dir=dir)
                end
            end
            @test code == 1
            @test occursin(reason, read(log, String))
        end
        @test Base.invokelatest(export_page, String[]; path=file, docs_dir=dir) == 1
        write(file, "[")
        @test Base.invokelatest(export_page, String[]; path=file, docs_dir=dir) == 1
        @test occursin(stale, read(joinpath(dir, page), String))
        @test Base.invokelatest(export_page, String[]; docs_dir=dir) == 0
        @test read(joinpath(dir, page), String) == text
        write(joinpath(dir, page), "No table")
        @test Base.invokelatest(export_page, String[]; docs_dir=dir) == 1
        @test read(joinpath(dir, page), String) == "No table"
        start = "```@raw html\n<!-- VALIDATION_RECORD_START: pore_heat -->"
        stop = "<!-- VALIDATION_RECORD_END: pore_heat -->\n```"
        for damaged in
            ("$stop\n$start", "$start\n$block", "$block\n$stop", "$block\n$stale")
            write(joinpath(dir, page), damaged)
            @test !first(validate_record_dict(record; docs_dir=dir))
            @test Base.invokelatest(export_page, String[]; docs_dir=dir) == 1
            @test read(joinpath(dir, page), String) == damaged
        end
        @test_throws DomainError Base.invokelatest(export_page, String[]; path="")
    end
end

@testset "Tooling Infrastructure Verification" begin
    @testset "check_doc_numbers validation and rejection self-tests" begin
        # Valid empty map
        mktempdir() do tmpdir
            empty_map = joinpath(tmpdir, "empty_map.toml")
            write(empty_map, "# empty map\n")
            valid, errors = check_doc_numbers(empty_map)
            @test valid == true
            @test length(errors) == 0

            # Missing file error contract
            missing_map = joinpath(tmpdir, "nonexistent.toml")
            valid_missing, errors_missing = check_doc_numbers(missing_map)
            @test valid_missing == false
            @test length(errors_missing) == 1

            # Valid passing map using custom docs_dir and test_dir
            mock_doc = joinpath(tmpdir, "mock_page.md")
            mock_test = joinpath(tmpdir, "mock_test.jl")
            write(mock_doc, "Documented speed = 299792458 m/s.\n")
            write(mock_test, "@test speed == 299792458\n")
            valid_map = joinpath(tmpdir, "valid_map.toml")
            open(valid_map, "w") do io
                println(io, "[[entry]]")
                println(io, "page = \"mock_page.md\"")
                println(io, "number = \"299792458\"")
                println(io, "test_name = \"mock_test.jl\"")
            end
            valid_res, errors_res = check_doc_numbers(
                valid_map; docs_dir=tmpdir, test_dir=tmpdir
            )
            @test valid_res == true
            @test isempty(errors_res)

            # Planted invalid entry with non-existent number in existing files
            planted_map_num = joinpath(tmpdir, "planted_num_map.toml")
            open(planted_map_num, "w") do io
                println(io, "[[entry]]")
                println(io, "page = \"mock_page.md\"")
                println(io, "number = \"999999999999\"")
                println(io, "test_name = \"mock_test.jl\"")
            end
            valid_p_num, errors_p_num = check_doc_numbers(
                planted_map_num; docs_dir=tmpdir, test_dir=tmpdir
            )
            @test valid_p_num == false
            @test length(errors_p_num) == 2
            @test any(occursin("does not contain number", err) for err in errors_p_num)

            # Planted invalid entry with missing documentation and test files
            missing_file_map = joinpath(tmpdir, "missing_file_map.toml")
            open(missing_file_map, "w") do io
                println(io, "[[entry]]")
                println(io, "page = \"nonexistent_doc.md\"")
                println(io, "number = \"299792458\"")
                println(io, "test_name = \"nonexistent_test.jl\"")
            end
            valid_mf, errors_mf = check_doc_numbers(
                missing_file_map; docs_dir=tmpdir, test_dir=tmpdir
            )
            @test valid_mf == false
            @test length(errors_mf) == 2
            @test any(occursin("Documentation page not found", err) for err in errors_mf)
            @test any(occursin("Test file not found", err) for err in errors_mf)

            # Entry with missing required key
            incomplete_map = joinpath(tmpdir, "incomplete_map.toml")
            write(incomplete_map, "[[entry]]\npage = \"mock_page.md\"\n")
            valid_inc, errors_inc = check_doc_numbers(
                incomplete_map; docs_dir=tmpdir, test_dir=tmpdir
            )
            @test valid_inc == false
            @test any(occursin("missing required keys", err) for err in errors_inc)

            # CLI wrapper verification
            empty_rec_dir = joinpath(tmpdir, "empty_records")
            mkpath(empty_rec_dir)
            @test run_doc_numbers_cli(String[]) == 0
            @test run_doc_numbers_cli([missing_map]) == 1
            @test run_doc_numbers_cli(String[]; records_dir=empty_rec_dir) == 1
        end
    end

    @testset "check_test_quality AST linter detection self-tests" begin
        # 1. Float equality detection on literal and typed float operands
        expr_float_literal = Meta.parse("@test x == 1.0")
        violations1 = Violation[]
        check_float_equality(expr_float_literal, "planted.jl", 10, violations1)
        @test length(violations1) == 1
        @test violations1[1].rule === :float_equality

        expr_typed_float = Meta.parse("@test x::Float64 == y")
        violations2 = Violation[]
        check_float_equality(expr_typed_float, "planted.jl", 20, violations2)
        @test length(violations2) == 1
        @test violations2[1].rule === :float_equality

        expr_valid_approx = Meta.parse("@test x ≈ 1.0 rtol=1e-6")
        violations_valid = Violation[]
        check_float_equality(expr_valid_approx, "planted.jl", 30, violations_valid)
        @test length(violations_valid) == 0

        # 2. Weak assert detection on !== nothing and numeric thresholds
        expr_nothing = Meta.parse("@test res !== nothing")
        violations3 = Violation[]
        check_weak_asserts(expr_nothing, "planted.jl", 40, violations3)
        @test length(violations3) == 1
        @test violations3[1].rule === :weak_assert

        expr_positivity_zero = Meta.parse("@test temperature > 0.0")
        violations4 = Violation[]
        check_weak_asserts(expr_positivity_zero, "planted.jl", 50, violations4)
        @test length(violations4) == 1
        @test violations4[1].rule === :weak_assert

        expr_threshold = Meta.parse("@test flux > 1e-5")
        violations5 = Violation[]
        check_weak_asserts(expr_threshold, "planted.jl", 60, violations5)
        @test length(violations5) == 1
        @test violations5[1].rule === :weak_assert

        # Valid error bound and memory allocation checks do NOT produce weak_assert violations
        expr_err_bound = Meta.parse("@test rel_diff < 1e-12")
        violations_err = Violation[]
        check_weak_asserts(expr_err_bound, "planted.jl", 65, violations_err)
        @test length(violations_err) == 0

        expr_alloc_bound = Meta.parse("@test alloc_ldiv < 1024")
        violations_alloc = Violation[]
        check_weak_asserts(expr_alloc_bound, "planted.jl", 66, violations_alloc)
        @test length(violations_alloc) == 0

        # Negativity / zero upper bound assertions
        expr_neg_zero = Meta.parse("@test x < 0")
        violations_neg = Violation[]
        check_weak_asserts(expr_neg_zero, "planted.jl", 67, violations_neg)
        @test length(violations_neg) == 1
        @test violations_neg[1].rule === :weak_assert

        expr_neg_zero_f = Meta.parse("@test x <= 0.0")
        violations_neg_f = Violation[]
        check_weak_asserts(expr_neg_zero_f, "planted.jl", 68, violations_neg_f)
        @test length(violations_neg_f) == 1
        @test violations_neg_f[1].rule === :weak_assert

        # Reversed operand checks
        expr_rev_pos = Meta.parse("@test 0 < speed")
        violations_rev_pos = Violation[]
        check_weak_asserts(expr_rev_pos, "planted.jl", 69, violations_rev_pos)
        @test length(violations_rev_pos) == 1
        @test violations_rev_pos[1].rule === :weak_assert

        expr_rev_type = Meta.parse("@test Float64 === typeof(val)")
        violations_rev_type = Violation[]
        check_weak_asserts(expr_rev_type, "planted.jl", 70, violations_rev_type)
        @test length(violations_rev_type) == 1
        @test violations_rev_type[1].rule === :weak_assert

        # Macro kwargs support (e.g. broken=true)
        expr_broken_float = Meta.parse("@test broken=true x == 1.0")
        violations_broken = Violation[]
        check_float_equality(expr_broken_float, "planted.jl", 71, violations_broken)
        @test length(violations_broken) == 1
        @test violations_broken[1].rule === :float_equality

        # @test_broken macro support
        expr_tb_float = Meta.parse("@test_broken x == 1.0")
        violations_tb = Violation[]
        check_float_equality(expr_tb_float, "planted.jl", 72, violations_tb)
        @test length(violations_tb) == 1
        @test violations_tb[1].rule === :float_equality

        # Valid concrete type assert produces zero violations
        expr_isa = Meta.parse("@test res isa NamedTuple")
        violations_isa = Violation[]
        check_weak_asserts(expr_isa, "planted.jl", 70, violations_isa)
        @test length(violations_isa) == 0

        # 3. Testset assertion count verification
        expr_single_assert_testset = Meta.parse(
            "@testset \"Single\" begin @test 1 == 1 end"
        )
        violations_testset = Violation[]
        check_testsets(expr_single_assert_testset, "planted.jl", 80, violations_testset)
        @test length(violations_testset) == 1
        @test violations_testset[1].rule === :min_asserts

        # Parameterized testset with single assertion triggers :min_asserts
        expr_for_testset = Meta.parse("@testset \"Loop\" for i in 1:3 @test i == i end")
        violations_for_testset = Violation[]
        check_testsets(expr_for_testset, "planted.jl", 85, violations_for_testset)
        @test length(violations_for_testset) == 1
        @test violations_for_testset[1].rule === :min_asserts
    end

    @testset "GoldenHelpers bitwise comparator self-tests" begin
        include(joinpath(@__DIR__, "golden_helpers.jl"))
        using .GoldenHelpers: compare_golden

        # Identical NamedTuples match
        nt1 = (; a=1.0, b=[2.0, NaN], c="test")
        nt2 = (; a=1.0, b=[2.0, NaN], c="test")
        @test compare_golden(nt1, nt2) == true

        # NamedTuple vs Dict with same string/symbol keys matches
        dict_rep = Dict("a" => 1.0, "b" => [2.0, NaN], "c" => "test")
        @test compare_golden(nt1, dict_rep) == true
        @test compare_golden(dict_rep, nt1) == true

        # Key set mismatch throws
        dict_mismatch = Dict("a" => 1.0, "b" => [2.0, NaN])
        @test_throws ErrorException compare_golden(nt1, dict_mismatch)

        # Array size mismatch throws
        nt_size_mismatch = (; a=1.0, b=[2.0], c="test")
        @test_throws ErrorException compare_golden(nt1, nt_size_mismatch)

        # Array eltype mismatch throws
        nt_eltype_mismatch = (; a=1.0, b=Float32[2.0, NaN], c="test")
        @test_throws ErrorException compare_golden(nt1, nt_eltype_mismatch)

        # Signed zero (+0.0 vs -0.0) throws
        nt_pos_zero = (; z=0.0)
        nt_neg_zero = (; z=-0.0)
        @test_throws ErrorException compare_golden(nt_pos_zero, nt_neg_zero)
    end

    @testset "check_architecture ratchet self-tests" begin
        mktempdir() do tmpdir
            mock_src = joinpath(tmpdir, "src")
            mkdir(mock_src)
            mock_allowlist = joinpath(tmpdir, "allowlist.txt")
            mock_baseline = joinpath(tmpdir, "baseline.json")

            write(mock_allowlist, "approved_const\n")
            write(
                mock_baseline,
                """
{
    "coords_guard_count": 0,
    "includes": [],
    "function_max_positional_args": {},
    "function_line_spans": {}
}
""",
            )

            # 1. Clean code passes
            clean_file = joinpath(mock_src, "clean.jl")
            write(
                clean_file,
                """
const approved_const = 42
function safe_func(x, y)
    return x + y
end
""",
            )
            ok1, errs1 = check_architecture(;
                src_dir=mock_src,
                baseline_path=mock_baseline,
                allowlist_path=mock_allowlist,
                exit_on_failure=false,
            )
            @test ok1 == true
            @test isempty(errs1)

            # 2. Planted unapproved global binding
            write(
                clean_file,
                """
const approved_const = 42
unapproved_var = 100
""",
            )
            ok2, errs2 = check_architecture(;
                src_dir=mock_src,
                baseline_path=mock_baseline,
                allowlist_path=mock_allowlist,
                exit_on_failure=false,
            )
            @test ok2 == false
            @test any(occursin("[GLOBAL_BINDING]", e) for e in errs2)

            # 3. Planted mutable const
            write(
                clean_file,
                """
const approved_const = zeros(3)
""",
            )
            ok3, errs3 = check_architecture(;
                src_dir=mock_src,
                baseline_path=mock_baseline,
                allowlist_path=mock_allowlist,
                exit_on_failure=false,
            )
            @test ok3 == false
            @test any(occursin("[MUTABLE_GLOBAL]", e) for e in errs3)

            # 4. Planted unapproved rand() call
            write(
                clean_file,
                """
const approved_const = 42
function unapproved_rand_caller()
    return rand()
end
""",
            )
            ok4, errs4 = check_architecture(;
                src_dir=mock_src,
                baseline_path=mock_baseline,
                allowlist_path=mock_allowlist,
                exit_on_failure=false,
            )
            @test ok4 == false
            @test any(occursin("[RNG_THREAD_SAFETY]", e) for e in errs4)

            # 5. Planted coords guard exceeds baseline
            write(
                clean_file,
                """
const approved_const = 42
function check_c(coords)
    if isnothing(coords)
        return 0
    end
    return 1
end
""",
            )
            ok5, errs5 = check_architecture(;
                src_dir=mock_src,
                baseline_path=mock_baseline,
                allowlist_path=mock_allowlist,
                exit_on_failure=false,
            )
            @test ok5 == false
            @test any(occursin("[COORDS_GUARD_RATCHET]", e) for e in errs5)
        end
    end

    @testset "render_validation_markdown_block escapes pipe characters in descriptions" begin
        mock_record = Dict{String,Any}(
            "metadata" => Dict{String,Any}(
                "id" => "mock_pipe_rec",
                "src_commit" => repeat("a", 40),
                "config_sha256" => repeat("b", 64),
            ),
            "metrics" => Any[Dict{String,Any}(
                "case" => "c1",
                "description" => "Absolute difference |T(Erebus) - T(1D-FV)| (Nx=65)",
                "nx" => 65,
                "value" => 1.25,
                "reference" => 0.0,
                "atol" => 5.0,
                "rtol" => 0.0,
                "comparison" => "le_atol",
                "units" => "K",
                "status" => "PASS",
            )],
        )
        md_block = render_validation_markdown_block(mock_record)
        table_lines = filter(l -> startswith(l, "|"), split(md_block, "\n"))
        @test length(table_lines) == 3
        split_cells(line) = strip.(split(strip(line), r"(?<!\\)\|")[2:(end - 1)])
        for line in table_lines
            @test length(split_cells(line)) == 8
        end
        row_cells = split_cells(table_lines[3])
        @test row_cells[1] == "`c1`"
        @test row_cells[2] == "Absolute difference \\|T(Erebus) - T(1D-FV)\\| (Nx=65)"
        @test row_cells[7] == "K"
        @test row_cells[8] == "**PASS**"
        # Negative guard: unescaped pipe row splits into 10 cells instead of 8.
        unescaped_row = replace(table_lines[3], "\\|" => "|")
        @test length(split_cells(unescaped_row)) == 10
    end

    @testset "Architecture figures, FWL theme, and front-door link integrity" begin
        repo_root = normpath(joinpath(@__DIR__, ".."))
        assets_dir = joinpath(repo_root, "docs", "src", "assets")
        scripts_readme = read(joinpath(repo_root, "scripts", "README.md"), String)
        readme_text =
            scripts_readme *
            "\n" *
            read(joinpath(repo_root, "benchmarks", "README.md"), String)

        # Unpaired single-mode architecture SVGs stay absent while all 4 paired light/dark SVGs exist
        @test !isfile(joinpath(assets_dir, "erebus_execution_pipeline.svg"))
        @test !isfile(joinpath(assets_dir, "erebus_planetesimal_stages.svg"))
        for base in ("erebus_execution_pipeline", "erebus_planetesimal_stages")
            light_path = joinpath(assets_dir, "$(base)_light.svg")
            dark_path = joinpath(assets_dir, "$(base)_dark.svg")
            for svg_path in (light_path, dark_path)
                stem = basename(svg_path)
                @test isfile(svg_path)
                @test 20_000 <= filesize(svg_path) <= 500_000
                svg_content = read(svg_path, String)
                @test occursin("<svg", svg_content)
                @test occursin("viewBox=", svg_content)
                @test occursin("</svg>", svg_content)
                @test occursin(stem, scripts_readme)
            end
            light_svg = lowercase(read(light_path, String))
            dark_svg = lowercase(read(dark_path, String))
            @test light_svg != dark_svg
            @test count("#010305", light_svg) > count("#010305", dark_svg)
            @test count("#e3e8ec", dark_svg) > count("#e3e8ec", light_svg)
        end

        # Brand identity vector assets (emblems, lockups, and multi-size favicon)
        brand_svgs = (
            "logo.svg",
            "logo-dark.svg",
            "logo-mono.svg",
            "erebus_lockup_light.svg",
            "erebus_lockup_dark.svg",
        )
        for stem in brand_svgs
            svg_path = joinpath(assets_dir, stem)
            @test isfile(svg_path)
            if isfile(svg_path)
                @test 1_000 <= filesize(svg_path) <= 20_000
                svg_content = read(svg_path, String)
                @test startswith(strip(svg_content), "<svg ")
                @test endswith(strip(svg_content), "</svg>")
                @test occursin("viewBox=", svg_content)
                @test occursin("<title>", svg_content)
                @test !occursin("<image", lowercase(svg_content))
                @test !occursin("<text", lowercase(svg_content))
                @test occursin(stem, scripts_readme)
            end
        end
        if isfile(joinpath(assets_dir, "logo.svg")) &&
            isfile(joinpath(assets_dir, "logo-dark.svg")) &&
            isfile(joinpath(assets_dir, "logo-mono.svg"))
            logo_light = lowercase(read(joinpath(assets_dir, "logo.svg"), String))
            logo_dark = lowercase(read(joinpath(assets_dir, "logo-dark.svg"), String))
            logo_mono = lowercase(read(joinpath(assets_dir, "logo-mono.svg"), String))
            @test logo_light != logo_dark
            @test logo_mono != logo_light
            @test logo_mono != logo_dark
            @test count("<polygon ", logo_light) == 16
            @test count("<polygon ", logo_dark) == 16
            @test count("<polygon ", logo_mono) == 14
            @test count("fill-rule=\"evenodd\"", logo_mono) == 1
            @test !occursin("#ffffff", logo_mono)
            @test occursin("fill-opacity=\"0.38\"", logo_mono)
            for hx in (
                "#7bd0ea",
                "#3ea2c6",
                "#29a86a",
                "#1e8555",
                "#166643",
                "#0e3928",
                "#de6029",
                "#f2b130",
            )
                @test occursin(hx, logo_light)
            end
            for hx in (
                "#a8e0f1",
                "#60beda",
                "#33bd78",
                "#289767",
                "#1e764f",
                "#133e2d",
                "#e56d38",
                "#f5bc42",
            )
                @test occursin(hx, logo_dark)
            end
            @test !occursin("silhouette-backing", logo_light)
            @test !occursin("silhouette-backing", logo_dark)
        end
        if isfile(joinpath(assets_dir, "erebus_lockup_light.svg")) &&
            isfile(joinpath(assets_dir, "erebus_lockup_dark.svg"))
            lockup_light = lowercase(
                read(joinpath(assets_dir, "erebus_lockup_light.svg"), String)
            )
            lockup_dark = lowercase(
                read(joinpath(assets_dir, "erebus_lockup_dark.svg"), String)
            )
            @test lockup_light != lockup_dark
            @test count("<polygon ", lockup_light) == 16
            @test count("<polygon ", lockup_dark) == 16
            light_paths = [
                m.captures[1] for m in eachmatch(r"<path d=\"([^\"]+)\"", lockup_light)
            ]
            dark_paths = [
                m.captures[1] for m in eachmatch(r"<path d=\"([^\"]+)\"", lockup_dark)
            ]
            @test length(light_paths) == 6
            @test length(dark_paths) == 6
            @test all(length(d) > 30 for d in light_paths)
            @test all(length(d) > 30 for d in dark_paths)
            @test occursin("#111c24", lockup_light)
            @test occursin("#f3f6f9", lockup_dark)
        end
        favicon_path = joinpath(assets_dir, "favicon.ico")
        @test isfile(favicon_path)
        if isfile(favicon_path)
            ico_bytes = read(favicon_path)
            @test 512 <= length(ico_bytes) <= 65_536
            @test ico_bytes[1:4] == UInt8[0x00, 0x00, 0x01, 0x00]
            ico_count = Int(ico_bytes[5]) + 256 * Int(ico_bytes[6])
            @test ico_count == 3
            ico_dims = Tuple{Int,Int}[]
            png_magic = UInt8[0x89, 0x50, 0x4e, 0x47, 0x0d, 0x0a, 0x1a, 0x0a]
            for idx in 0:(ico_count - 1)
                base = 6 + 16 * idx
                w = Int(ico_bytes[base + 1])
                h = Int(ico_bytes[base + 2])
                push!(ico_dims, (w, h))
                frame_len = Int(reinterpret(UInt32, ico_bytes[(base + 9):(base + 12)])[1])
                frame_off = Int(reinterpret(UInt32, ico_bytes[(base + 13):(base + 16)])[1])
                @test frame_off + frame_len <= length(ico_bytes)
                @test ico_bytes[(frame_off + 1):(frame_off + 8)] == png_magic
            end
            @test sort(ico_dims) == [(16, 16), (32, 32), (48, 48)]
            @test occursin("favicon.ico", scripts_readme)
        end

        # Media-asset catalog completeness, zero orphan assets, and generator allowlist across docs/src/assets/
        media_exts = (".svg", ".png", ".pdf", ".gif", ".mp4")
        asset_files = sort(
            filter(f -> any(endswith(f, ext) for ext in media_exts), readdir(assets_dir))
        )
        @test length(asset_files) == 115
        undocumented = [
            f for f in asset_files if !occursin(
                Regex(
                    "(?<![A-Za-z0-9_.-])" * replace(f, "." => "\\.") * "(?![A-Za-z0-9_.-])"
                ),
                readme_text,
            ) &&
                !occursin(
                    Regex(
                        "`" *
                        replace(splitext(f)[1], "." => "\\.") *
                        "\\.[A-Za-z0-9]+`\\s*/\\s*`\\" *
                        splitext(f)[2] *
                        "`",
                    ),
                    readme_text,
                )
        ]
        @test isempty(undocumented)

        catalog_table_assets(md_txt::AbstractString) = begin
            found = Set{String}()
            for line in split(md_txt, '\n')
                startswith(strip(line), "|") || continue
                cols = split(line, '|')
                length(cols) >= 3 || continue
                asset_col = cols[2]
                for m in eachmatch(
                    r"`([A-Za-z0-9_.-]+\.(?:svg|png|pdf|gif|mp4))`(?:\s*/\s*`(\.(?:svg|png|pdf|gif|mp4))`)?",
                    asset_col,
                )
                    primary = String(m.captures[1])
                    push!(found, primary)
                    if m.captures[2] !== nothing
                        push!(found, splitext(primary)[1] * String(m.captures[2]))
                    end
                end
            end
            found
        end
        @test catalog_table_assets("| `foo.png` / `.svg` | `gen.py` | desc |\n") ==
            Set(["foo.png", "foo.svg"])
        @test !("gen.py" in catalog_table_assets("| `a.png` | `gen.py` | `note.png` |\n"))
        cataloged_assets = union(
            catalog_table_assets(scripts_readme),
            catalog_table_assets(
                read(joinpath(repo_root, "benchmarks", "README.md"), String)
            ),
        )
        @test cataloged_assets == Set(asset_files)

        all_docs_md = String[]
        for (r, _, fs) in walkdir(joinpath(repo_root, "docs", "src"))
            for f in sort(fs)
                endswith(f, ".md") && push!(all_docs_md, joinpath(r, f))
            end
        end
        combined_docs_text = join((read(p, String) for p in all_docs_md), "\n")
        unreferenced_assets(files, corpus::AbstractString) = [
            f for f in files if !occursin(
                Regex("\\]\\([^)\\s]*/?" * replace(f, "." => "\\.") * "(?:[\")\\s#?])"),
                corpus,
            )
        ]
        @test unreferenced_assets(
            ["present.svg", "prose_only.png"],
            "![x](assets/present.svg)\nMentioning prose_only.png in text.",
        ) == ["prose_only.png"]
        figure_assets = filter(f -> !(f in brand_svgs), asset_files)
        @test length(figure_assets) == 110
        @test isempty(unreferenced_assets(figure_assets, combined_docs_text))
        svg_assets = filter(f -> endswith(f, ".svg"), figure_assets)
        light_stems = sort([
            replace(f, "_light.svg" => "") for f in svg_assets if endswith(f, "_light.svg")
        ])
        dark_stems = sort([
            replace(f, "_dark.svg" => "") for f in svg_assets if endswith(f, "_dark.svg")
        ])
        @test light_stems == dark_stems
        @test 2 * length(light_stems) == length(svg_assets)

        allowed_asset_writer(script_name::AbstractString) =
            script_name in (
                "generate_architecture_figures.py",
                "generate_erebus_logo.py",
                "generate_disk_temperature_plots.py",
                "generate_hydrothermal_benchmark.py",
                "generate_gravity_two_layer_benchmark.py",
                "generate_lunar_growth_benchmarks.py",
            ) || (
                startswith(script_name, "generate_validation_") &&
                endswith(script_name, "_figures.py")
            )
        has_docs_assets_target(stxt::AbstractString) =
            occursin("docs/src/assets", stxt) || occursin(
                r"[\"']docs[\"']\s*[,/]\s*[\"']src[\"']\s*[,/]\s*[\"']assets[\"']", stxt
            )
        @test allowed_asset_writer("generate_validation_core_formation_figures.py")
        @test !allowed_asset_writer("generate_core_geochemistry_benchmarks.py")
        @test has_docs_assets_target("REPO_ROOT / \"docs\" / \"src\" / \"assets\"")
        @test !has_docs_assets_target(
            "os.path.join(repo_root, \"output_files\", \"benchmarks\")"
        )
        unauthorized_writers = String[]
        for dir_rel in ("benchmarks", "scripts")
            dir_abs = joinpath(repo_root, dir_rel)
            for fname in sort(readdir(dir_abs))
                endswith(fname, ".py") || continue
                allowed_asset_writer(fname) && continue
                stxt = read(joinpath(dir_abs, fname), String)
                if has_docs_assets_target(stxt)
                    push!(unauthorized_writers, "$(dir_rel)/$(fname)")
                end
            end
        end
        @test isempty(unauthorized_writers)

        # Absence of reference/benchmarks directory and integrity of reference/number_map.toml
        @test !isdir(joinpath(repo_root, "docs", "src", "reference", "benchmarks"))
        nmap_path = joinpath(repo_root, "docs", "src", "reference", "number_map.toml")
        @test isfile(nmap_path)
        if isfile(nmap_path)
            nmap_entries = get(TOML.parsefile(nmap_path), "entry", Any[])
            @test length(nmap_entries) >= 596
            @test !any(
                startswith(String(e["page"]), "reference/benchmarks/") for e in nmap_entries
            )
            nmap_triples = [
                (String(e["page"]), string(e["number"]), String(e["test_name"])) for
                e in nmap_entries
            ]
            @test length(unique(nmap_triples)) == length(nmap_triples)
        end

        # FWL Documenter theme CSS, custom domain wiring, referenced webfont targets, Symbols, and domain-split API Reference wiring
        make_jl = read(joinpath(repo_root, "docs", "make.jl"), String)
        readme_md = read(joinpath(repo_root, "README.md"), String)
        fwl_css_path = joinpath(assets_dir, "fwl.css")
        @test isfile(fwl_css_path)
        @test isdir(joinpath(assets_dir, "fwl-fonts"))
        extract_call_kw(src_jl::AbstractString, fn_name::Symbol, kw_name::Symbol) = begin
            vals = Any[]
            walk(node) = begin
                node isa Expr || return nothing
                if node.head === :call && !isempty(node.args)
                    callee = node.args[1]
                    matched =
                        callee === fn_name || (
                            callee isa Expr &&
                            callee.head === :(.) &&
                            length(callee.args) == 2 &&
                            callee.args[2] == QuoteNode(fn_name)
                        )
                    if matched
                        for a in node.args[2:end]
                            if a isa Expr && a.head === :parameters
                                for kw in a.args
                                    if kw isa Expr && kw.head === :kw && kw.args[1] === kw_name
                                        push!(vals, kw.args[2])
                                    end
                                end
                            elseif a isa Expr && a.head === :kw && a.args[1] === kw_name
                                push!(vals, a.args[2])
                            end
                        end
                    end
                end
                for a in node.args
                    walk(a)
                end
                nothing
            end
            walk(Meta.parseall(src_jl))
            vals
        end
        @test isempty(
            extract_call_kw(
                "# deploydocs(; cname=\"erebus-code.org\")\n", :deploydocs, :cname
            ),
        )
        @test isempty(
            extract_call_kw("makedocs(; cname=\"erebus-code.org\")\n", :deploydocs, :cname)
        )
        @test extract_call_kw(make_jl, :HTML, :canonical) ==
            ["https://erebus-code.org/stable/"]
        @test extract_call_kw(make_jl, :deploydocs, :cname) == ["erebus-code.org"]
        @test extract_call_kw(
            "deploydocs(; push_preview=true)\n", :deploydocs, :push_preview
        ) == [true]
        @test extract_call_kw(make_jl, :deploydocs, :push_preview) == [false]
        html_assets_exprs = extract_call_kw(make_jl, :HTML, :assets)
        @test length(html_assets_exprs) == 1
        html_asset_list = [String(a) for a in html_assets_exprs[1].args if a isa String]
        @test length(unique(html_asset_list)) == length(html_asset_list)
        @test "assets/favicon.ico" in html_asset_list
        @test "assets/fwl.css" in html_asset_list
        for asset_rel in html_asset_list
            @test isfile(joinpath(repo_root, "docs", "src", asset_rel))
        end
        pic_blocks = collect(eachmatch(r"<picture>([\s\S]*?)</picture>", readme_md))
        @test length(pic_blocks) == 1
        if !isempty(pic_blocks)
            pic_body = String(pic_blocks[1].captures[1])
            @test occursin(
                r"<source\s+media=\"\(prefers-color-scheme:\s*dark\)\"\s+srcset=\"docs/src/assets/erebus_lockup_dark\.svg\">",
                pic_body,
            )
            @test occursin(
                r"<img\s+alt=\"Erebus\.jl\"\s+src=\"docs/src/assets/erebus_lockup_light\.svg\"\s+width=\"360\">",
                pic_body,
            )
        end
        @test count("https://erebus-code.org/", readme_md) >= 10
        @test !occursin(
            r"(?i)(?:formingworlds\.github\.io|proteus-framework\.org)/Erebus\.jl", make_jl
        )
        @test occursin("\"assets/fwl.css\"", make_jl)
        @test occursin("\"reference/symbols.md\"", make_jl)
        uncommented_nav_targets(src_jl::AbstractString) = begin
            targets = Set{String}()
            function collect_pages!(node, inside_pages::Bool)
                node isa Expr || return nothing
                if node.head === :kw && length(node.args) == 2 && node.args[1] === :pages
                    collect_pages!(node.args[2], true)
                    return nothing
                end
                if inside_pages &&
                    node.head === :call &&
                    length(node.args) == 3 &&
                    node.args[1] === :(=>)
                    rhs = node.args[3]
                    if rhs isa String && endswith(rhs, ".md")
                        push!(targets, rhs)
                    else
                        collect_pages!(rhs, true)
                    end
                    return nothing
                end
                for arg in node.args
                    collect_pages!(arg, inside_pages)
                end
                return nothing
            end
            collect_pages!(Meta.parseall(src_jl), false)
            targets
        end
        @test "explanations/a.md" in uncommented_nav_targets(
            "makedocs(; pages=[\"C# Title\" => \"explanations/a.md\"])\n"
        )
        @test !(
            "explanations/b.md" in uncommented_nav_targets(
                "d = Dict(\"x\" => \"explanations/b.md\")\nmakedocs(; pages=[#= \"B\" => \"explanations/b.md\" =#])\n",
            )
        )
        live_make_targets = uncommented_nav_targets(make_jl)
        for exp_file in sort(readdir(joinpath(repo_root, "docs", "src", "explanations")))
            endswith(exp_file, ".md") || continue
            @test "explanations/$(exp_file)" in live_make_targets
        end
        @test !any(startswith(t, "reference/benchmarks/") for t in live_make_targets)
        api_subpages = (
            "reference/api_config_state.md",
            "reference/api_simulation.md",
            "reference/api_physics.md",
            "reference/api_numerics.md",
        )
        @test "reference/api.md" in live_make_targets
        for api_rel in api_subpages
            @test api_rel in live_make_targets
        end

        extract_autodocs_pages(md_txt::AbstractString) = begin
            pages = String[]
            in_autodocs = false
            block_buf = IOBuffer()
            for line in split(md_txt, '\n')
                s = strip(line)
                if !in_autodocs && startswith(s, "```@autodocs")
                    in_autodocs = true
                    truncate(block_buf, 0)
                    continue
                elseif in_autodocs && startswith(s, "```")
                    in_autodocs = false
                    ex = Meta.parseall(String(take!(block_buf)))
                    for stmt in ex.args
                        if stmt isa Expr &&
                            stmt.head === :(=) &&
                            length(stmt.args) == 2 &&
                            stmt.args[1] === :Pages &&
                            stmt.args[2] isa Expr &&
                            stmt.args[2].head === :vect
                            for item in stmt.args[2].args
                                item isa String && push!(pages, item)
                            end
                        end
                    end
                    continue
                end
                in_autodocs && println(block_buf, line)
            end
            pages
        end
        autodocs_partition_errors(
            documented_files::Vector{String}, page_lists::Vector{Vector{String}}
        ) = begin
            errs = String[]
            norm_lists = [[normpath(p) for p in lst] for lst in page_lists]
            for f in sort(documented_files)
                nf = normpath(f)
                hits = sum(
                    any(endswith(nf, p) for p in lst) ? 1 : 0 for lst in norm_lists;
                    init=0,
                )
                if hits == 0
                    push!(errs, "missing:$(f)")
                elseif hits > 1
                    push!(errs, "duplicate:$(f)")
                end
            end
            errs
        end
        @test extract_autodocs_pages(
            "```@autodocs\nModules = [Erebus]\nPages = [\"src/a.jl\", \"src/b.jl\"]\n```\n"
        ) == ["src/a.jl", "src/b.jl"]
        @test autodocs_partition_errors(
            [
                "src/numerics/stokes_darcy.jl",
                "src/simulation/steps/solve_stokes_darcy.jl",
                "src/unlisted.jl",
            ],
            [["stokes_darcy.jl"], ["src/simulation/steps/solve_stokes_darcy.jl"]],
        ) == [
            "duplicate:src/simulation/steps/solve_stokes_darcy.jl",
            "missing:src/unlisted.jl",
        ]
        documented_src_files = Set{String}()
        for (_, multidoc) in Base.Docs.meta(Erebus)
            for (_, docstr) in multidoc.docs
                raw_path = get(docstr.data, :path, nothing)
                raw_path === nothing && continue
                p_norm = normpath(string(raw_path))
                if startswith(p_norm, repo_root)
                    push!(documented_src_files, relpath(p_norm, repo_root))
                end
            end
        end
        @test length(documented_src_files) >= 60
        live_api_lists = [
            if isfile(joinpath(repo_root, "docs", "src", rel))
                extract_autodocs_pages(
                    read(joinpath(repo_root, "docs", "src", rel), String)
                )
            else
                String[]
            end for rel in api_subpages
        ]
        @test isempty(
            autodocs_partition_errors(collect(documented_src_files), live_api_lists)
        )
        fwl_css_text = read(fwl_css_path, String)
        font_urls = [
            m.captures[1] for m in eachmatch(r"url\([\"']?([^\"')]+)[\"']?\)", fwl_css_text)
        ]
        @test length(font_urls) >= 10
        for rel_font in font_urls
            startswith(rel_font, "data:") && continue
            @test isfile(normpath(joinpath(assets_dir, rel_font)))
        end

        # Paired light/dark SVG embedding contract on index.md and model_overview.md
        index_txt = read(joinpath(repo_root, "docs", "src", "index.md"), String)
        overview_txt = read(
            joinpath(repo_root, "docs", "src", "explanations", "model_overview.md"), String
        )
        @test occursin("erebus_planetesimal_stages_light.svg", index_txt)
        @test occursin("erebus_planetesimal_stages_dark.svg", index_txt)
        @test occursin("erebus_planetesimal_stages_light.svg", overview_txt)
        @test occursin("erebus_planetesimal_stages_dark.svg", overview_txt)
        @test occursin("erebus_execution_pipeline_light.svg", overview_txt)
        @test occursin("erebus_execution_pipeline_dark.svg", overview_txt)
    end

    @testset "Documentation anchor, config-key, and symbol-binding verifiers" begin
        repo_root = normpath(joinpath(@__DIR__, ".."))

        # Documenter-compatible heading and `@raw html` `<a id="...">` anchor collector
        slugify_heading(raw_heading::AbstractString) = begin
            h = strip(raw_heading)
            h = replace(h, r"`([^`]*)`" => s"\1")
            h = replace(h, r"\[([^\]]+)\]\([^)]+\)" => s"\1")
            h = replace(h, r"\*\*([^*]+)\*\*" => s"\1")
            h = replace(h, r"\*([^*]+)\*" => s"\1")
            s = replace(strip(h), r"\s+" => "-")
            s = replace(s, r"&" => "-and-")
            s = replace(s, r"[^\p{L}\p{P}\d\-]+" => "")
            String(strip(replace(s, r"\-\-+" => "-"), '-'))
        end
        doc_heading_slugs(md_text::AbstractString) = begin
            slugs = Set{String}()
            counts = Dict{String,Int}()
            in_fence = false
            in_raw_html = false
            for line in split(md_text, '\n')
                stripped = lstrip(line)
                if startswith(stripped, "```") || startswith(stripped, "~~~")
                    if !in_fence
                        in_fence = true
                        in_raw_html = startswith(stripped, "```@raw html")
                    else
                        in_fence = false
                        in_raw_html = false
                    end
                    continue
                end
                if in_fence
                    if in_raw_html
                        for am in eachmatch(r"<a\s+id=\"([^\"]+)\"\s*>", line)
                            push!(slugs, String(am.captures[1]))
                        end
                    end
                    continue
                end
                m = match(r"^#{1,6}\s+(.+?)\s*$", line)
                m === nothing && continue
                base = slugify_heading(m.captures[1])
                n = get(counts, base, 0)
                counts[base] = n + 1
                push!(slugs, n == 0 ? base : "$(base)-$(n)")
            end
            slugs
        end
        @test "A-and-B:-(c)" in doc_heading_slugs("## A & B: (c)")
        @test "Analytical-Darcy-Elimination-(4-Variable-System)" in
            doc_heading_slugs("## Analytical Darcy Elimination (4-Variable System)")
        @test "Dup-1" in doc_heading_slugs("## Dup\n## Dup")
        @test "melting" in
            doc_heading_slugs("```@raw html\n<a id=\"melting\"></a>\n```\n## `[melting]`")
        @test !("bare" in doc_heading_slugs("<a id=\"bare\"></a>\n## Heading"))
        @test !("Hidden" in doc_heading_slugs("```md\n# Hidden\n```\n# Visible"))
        @test !(
            "Nonexistent-Anchor" in doc_heading_slugs("# Sample Heading\n## Sub Section")
        )

        # SimulationConfig, SimulationState, and Erebus module symbol verification
        cfg_default = Erebus.default_config()
        cfg_fields_by_section = Dict{String,Set{String}}()
        for sec_sym in fieldnames(typeof(cfg_default))
            sub = getfield(cfg_default, sec_sym)
            cfg_fields_by_section[String(sec_sym)] = Set(String.(fieldnames(typeof(sub))))
        end
        state_props = Set(
            String.([
                fieldnames(Erebus.SimulationState)...,
                fieldnames(Erebus.SimulationAccumulators)...,
                fieldnames(Erebus.GridArrays)...,
            ]),
        )
        accum_props = Set(String.(fieldnames(Erebus.SimulationAccumulators)))
        erebus_names = Set(String.(names(Erebus; all=true)))
        valid_doc_config_tokens(md_text::AbstractString) = begin
            bad = String[]
            for span in eachmatch(r"`([^`\n]+)`", md_text)
                code = span.captures[1]
                for m in
                    eachmatch(r"(?<![\w./])state\.accumulators\.([\p{L}\p{N}_]+)", code)
                    fld = m.captures[1]
                    (fld in accum_props) || push!(bad, "state.accumulators.$(fld)")
                end
                for m in eachmatch(
                    r"(?<![\w./])(?:cfg\.)?([A-Za-z_]\w*)\.([\p{L}\p{N}_]+)", code
                )
                    sec, fld = m.captures[1], m.captures[2]
                    if sec == "state"
                        (fld in state_props) || push!(bad, "state.$(fld)")
                        continue
                    end
                    haskey(cfg_fields_by_section, sec) || continue
                    (fld in cfg_fields_by_section[sec]) || push!(bad, "$(sec).$(fld)")
                end
                for m in eachmatch(r"^\[([A-Za-z_]\w*)\]\s+([\p{L}\p{N}_]+)", strip(code))
                    sec, fld = m.captures[1], m.captures[2]
                    haskey(cfg_fields_by_section, sec) || continue
                    (fld in cfg_fields_by_section[sec]) || push!(bad, "[$(sec)] $(fld)")
                end
            end
            for m in eachmatch(
                r"\\texttt\{(?:cfg\.)?([A-Za-z_]\w*)\.([A-Za-z0-9_\\]+)\}", md_text
            )
                sec = m.captures[1]
                fld = replace(m.captures[2], "\\_" => "_")
                haskey(cfg_fields_by_section, sec) || continue
                (fld in cfg_fields_by_section[sec]) || push!(bad, "$(sec).$(fld)")
            end
            bad
        end
        invalid_symbols_table_bindings(md_text::AbstractString) = begin
            bad = String[]
            for line in split(md_text, '\n')
                startswith(line, "|") || continue
                clean_line = replace(line, r"\$[^$]*\$" => "MATH")
                cols = strip.(split(clean_line, '|'))
                length(cols) >= 5 || continue
                src_col = cols[end - 1]
                (
                    src_col == "Source Function or Config Key" ||
                    startswith(src_col, ":---")
                ) && continue
                for m in eachmatch(r"`([^`]+)`", src_col)
                    tok = m.captures[1]
                    (endswith(tok, ".jl") || occursin('.', tok)) && continue
                    (tok in erebus_names) || push!(bad, tok)
                end
            end
            bad
        end
        @test isempty(
            valid_doc_config_tokens(
                "`thermodynamics.Lᶠ`, `cfg.solver.direct_solver = :umfpack`, `materials.etasolidm[3]`, `state.accumulators.rcore`, \$\\texttt{solver.etaphikoef}\$, `state.timestep`, `[melting] phi_crit`",
            ),
        )
        @test valid_doc_config_tokens(
            "`poroelasticity.sigma_tensile`, `geometry.spherical_flwo = true`, `materials.etasolidmm_bad[3]`, `state.accumulators.rcoreXX`, `state.step`, \$\\texttt{geometry.reg\\_cells}\$, and `[thermodynamics] L_ice`",
        ) == [
            "poroelasticity.sigma_tensile",
            "geometry.spherical_flwo",
            "materials.etasolidmm_bad",
            "state.accumulators.rcoreXX",
            "state.step",
            "[thermodynamics] L_ice",
            "geometry.reg_cells",
        ]
        @test isempty(
            invalid_symbols_table_bindings(
                "| **I** | \\\$|x|\\\$ | m | u | `_percolation_interstitial_velocity`, `TimeConfig` (`src/config.jl`) |",
            ),
        )
        @test invalid_symbols_table_bindings(
            "| **IV** | s | m | u | `nonexistent_epoch_fn` (`src/physics/core_dynamics.jl`) |\n| s | m | u | `metal_percolation_velocity` (`src/physics/core_dynamics.jl`) |",
        ) == ["nonexistent_epoch_fn", "metal_percolation_velocity"]

        # Balanced-parenthesis link checker (also resolving deployed `erebus-code.org/(dev|stable)/<path>/#frag` URLs to `docs/src/<path>.md`)
        link_re = r"\]\(([^)#?\s]*)(?:\?[^)#\s]*)?(?:#((?:[^()\s\"]|\([^()\s\"]*\))+))?(?:\s+\"[^\"]*\")?\)"
        check_page_links(page_path::AbstractString) = begin
            errs = String[]
            page_dir = dirname(page_path)
            page_content = read(page_path, String)
            page_slugs = doc_heading_slugs(page_content)
            for m in eachmatch(link_re, page_content)
                target = m.captures[1]
                frag = m.captures[2]
                (isempty(target) && frag === nothing) && continue
                startswith(target, "mailto:") && continue
                if startswith(target, "http")
                    dm = match(r"^https://erebus-code\.org/(?:dev|stable)/([^#?]+?)/?$", target)
                    dm === nothing && continue
                    rel_doc = dm.captures[1]
                    cand_md = joinpath(repo_root, "docs", "src", "$(rel_doc).md")
                    cand_idx = joinpath(repo_root, "docs", "src", rel_doc, "index.md")
                    resolved = isfile(cand_md) ? cand_md : cand_idx
                    isfile(resolved) || (push!(errs, "missing:$(target)"); continue)
                    if frag !== nothing &&
                        !(frag in doc_heading_slugs(read(resolved, String)))
                        push!(errs, "anchor:$(target)#$(frag)")
                    end
                elseif isempty(target)
                    (frag in page_slugs) || push!(errs, "self:#$(frag)")
                else
                    resolved = normpath(joinpath(page_dir, target))
                    isfile(resolved) || (push!(errs, "missing:$(target)"); continue)
                    if frag !== nothing &&
                        endswith(resolved, ".md") &&
                        !(frag in doc_heading_slugs(read(resolved, String)))
                        push!(errs, "anchor:$(target)#$(frag)")
                    end
                end
            end
            errs
        end
        mktempdir() do tmp_docs
            write(joinpath(tmp_docs, "ok.md"), "# Real Heading\n")
            bad_page = joinpath(tmp_docs, "caller.md")
            write(
                bad_page,
                "# Caller\nSee [bad file](missing.md), [titled](gone.md \"Title\"), [bad site](https://erebus-code.org/stable/no_such_page/), [mail](mailto:a@b.org), [q](ok.md?x=1#Real-Heading), [bad anchor](ok.md#Wrong-Anchor), and [bad self](#No-Such).\n",
            )
            @test check_page_links(bad_page) == [
                "missing:missing.md",
                "missing:gone.md",
                "missing:https://erebus-code.org/stable/no_such_page/",
                "anchor:ok.md#Wrong-Anchor",
                "self:#No-Such",
            ]
        end

        # Explanation section-lead variation guard across all docs/src/explanations/*.md pages
        strip_non_prose_qmarks(line::AbstractString) = begin
            t = replace(line, r"`[^`]*`" => "")
            t = replace(t, r"\$\$[^$]*\$\$|\$[^$]*\$" => "")
            t = replace(t, r"\]\([^)]*\)" => "]")
            replace(t, r"https?://\S+" => "")
        end
        explanation_opener_violations(md_text::AbstractString) = begin
            errs = String[]
            n_short = count(
                _ -> true,
                eachmatch(r"(?i)\b(?:the\s+)?short\s+answer\**\s*[:\-]", md_text),
            )
            n_short > 0 && push!(errs, "short_answer:$(n_short)")
            fence_marker = ""
            in_lead = false
            lead_started = false
            lead_has_question = false
            in_admonition = false
            n_questions = 0
            flush_lead!() = begin
                if in_lead && lead_has_question
                    n_questions += 1
                end
                in_lead = false
                lead_started = false
                lead_has_question = false
            end
            for raw_line in split(md_text, '\n')
                s = strip(raw_line)
                if isempty(fence_marker)
                    if startswith(s, "```") || startswith(s, "~~~")
                        flush_lead!()
                        in_admonition = false
                        fence_marker = startswith(s, "```") ? "```" : "~~~"
                        continue
                    end
                else
                    startswith(s, fence_marker) && (fence_marker = "")
                    continue
                end
                if in_admonition
                    if isempty(s) || startswith(raw_line, "    ")
                        continue
                    end
                    in_admonition = false
                end
                if startswith(s, "!!!")
                    flush_lead!()
                    in_admonition = true
                    continue
                end
                if startswith(s, "#")
                    flush_lead!()
                    in_lead = true
                    lead_has_question = occursin('?', strip_non_prose_qmarks(s))
                    continue
                end
                if isempty(s)
                    lead_started && flush_lead!()
                    continue
                end
                if in_lead
                    startswith(s, "<") && continue
                    lead_started = true
                    occursin('?', strip_non_prose_qmarks(s)) &&
                        (lead_has_question = true)
                end
            end
            flush_lead!()
            n_questions > 1 && push!(errs, "question_openers:$(n_questions)")
            errs
        end
        @test isempty(
            explanation_opener_violations(
                "# Page\n\nPlain lead with `?` and [link](https://x.org/a?b=1) and \$f(x)?\$ and \$\$g(x)?\$\$.\n\n## Sec A\n\nWhy does rock melt?\nDirect summary.\n\n## Sec B\n\n```julia\n# Not a heading?\nWhy inside code?\n```\n~~~text\n# Tilde heading?\nWhy inside tilde?\n~~~\n!!! note \"Box?\"\n    Why inside box?\nDeclarative summary mentioning the short answer without a prefix or xshort answer: token.\n",
            ),
        )
        @test explanation_opener_violations("# P\n\n**Short answer**: X.\n") ==
            ["short_answer:1"]
        @test explanation_opener_violations("# P\n\nThe short answer - X.\n") ==
            ["short_answer:1"]
        @test explanation_opener_violations(
            "# P\n\nWhy after blank line?\n\n## B\n\nSentence one.\nWhy on line two?\n\n## C\n\n(Why in parens?)\n",
        ) == ["question_openers:3"]
        @test explanation_opener_violations(
            "# Heading question?\n\nDeclarative.\n\n## B\n\n[Why in link text?](u)\n"
        ) == ["question_openers:2"]
        @test explanation_opener_violations(
            read(joinpath(repo_root, "docs/src/explanations/rock_melting.md"), String) *
            "\n## Extra\n\nWhy again?\n",
        ) == ["question_openers:2"]

        # Dedicated partition reference section check on redox_partitioning_mineralogy.md
        missing_partition_pins(sec_txt::AbstractString) = begin
            pin_patterns = (
                "1873" => r"(?<!\d)1873\s*K",
                "2000" => r"(?<!\d)2000\s*K",
                "1800" => r"(?<!\d)1800\s*K",
                "0.31" => r"(?<!\d)0\.31(?!\d)",
                "331.9" => r"(?<!\d)331\.9(?!\d)",
                "4.31" => r"(?<!\d)4\.31(?!\d)",
                "17.7" => r"(?<!\d)17\.7(?!\d)",
                "2.51" => r"(?<!\d)2\.51(?!\d)",
                "398.8" => r"(?<!\d)398\.8(?!\d)",
                "3.46" => r"(?<!\d)3\.46(?!\d)",
                "44.7" => r"(?<!\d)44\.7(?!\d)",
                "15.5" => r"(?<!\d)15\.5(?!\d)",
                "0.0523" => r"(?<!\d)0\.0523(?!\d)",
                "12.9" => r"(?<!\d)12\.9(?!\d)",
                "81.6%" => r"(?<!\d)81\.6\s*\\?%",
                "85.7%" => r"(?<!\d)85\.7\s*\\?%",
                "76.7%" => r"(?<!\d)76\.7\s*\\?%",
                "0.3%" => r"(?<!\d)0\.3\s*\\?%",
            )
            [lbl for (lbl, pat) in pin_patterns if !occursin(pat, sec_txt)]
        end
        redox_txt = read(
            joinpath(
                repo_root, "docs", "src", "explanations", "redox_partitioning_mineralogy.md"
            ),
            String,
        )
        @test occursin("### Pinned Partition Reference Evaluations", redox_txt)
        if occursin("### Pinned Partition Reference Evaluations", redox_txt)
            pin_sec = split(
                redox_txt, "### Pinned Partition Reference Evaluations"; limit=2
            )[2]
            pin_sec = split(pin_sec, "\n## "; limit=2)[1]
            @test isempty(missing_partition_pins(pin_sec))
            @test missing_partition_pins(replace(pin_sec, r"0\.3\s*\\?%" => "removed")) ==
                ["0.3%"]
        end

        # Full-tree Markdown link, #Anchor, `src/...jl` path, benchmark-path absence, and `section.field` config-key verification
        rules_md = read(
            joinpath(repo_root, ".github", ".claude", "rules", "erebus-tests.md"), String
        )
        for m in eachmatch(r"`(docs/src/[A-Za-z0-9_./-]+\.md)`", rules_md)
            @test isfile(joinpath(repo_root, m.captures[1]))
        end
        @test isempty(
            invalid_symbols_table_bindings(
                read(joinpath(repo_root, "docs/src/reference/symbols.md"), String)
            ),
        )
        for exp_file in sort(readdir(joinpath(repo_root, "docs", "src", "explanations")))
            endswith(exp_file, ".md") || continue
            exp_path = joinpath(repo_root, "docs", "src", "explanations", exp_file)
            @test explanation_opener_violations(read(exp_path, String)) == String[]
        end
        all_checked_pages = ["README.md"]
        for (r, _, fs) in walkdir(joinpath(repo_root, "docs", "src"))
            for f in sort(fs)
                endswith(f, ".md") || continue
                push!(all_checked_pages, relpath(joinpath(r, f), repo_root))
            end
        end
        @test length(all_checked_pages) >= 50
        for rel_page in all_checked_pages
            page_path = joinpath(repo_root, rel_page)
            @test isfile(page_path)
            isfile(page_path) || continue
            page_content = read(page_path, String)
            @test !occursin("reference/benchmarks/", page_content)
            @test !occursin(
                r"(?i)(?:formingworlds\.github\.io|proteus-framework\.org)/Erebus\.jl",
                page_content,
            )
            @test isempty(check_page_links(page_path))
            for m in eachmatch(r"`(src/[A-Za-z0-9_./-]+\.jl)`", page_content)
                @test isfile(joinpath(repo_root, m.captures[1]))
            end
            if startswith(rel_page, "docs/src/")
                @test isempty(valid_doc_config_tokens(page_content))
            end
        end
    end

    @testset "CI parallel test sharding, LCOV merge, and validation sharding" begin
        repo_root = normpath(joinpath(@__DIR__, ".."))

        @testset "test_sharding.jl exact partition, balance, and error contracts" begin
            sharding_path = joinpath(repo_root, "tools", "test_sharding.jl")
            @test isfile(sharding_path)
            sharding_mod = Module(:TestShardingSandbox)
            Base.include(sharding_mod, sharding_path)

            # Strict shard-spec parsing including newline and Int-overflow rejection
            @test sharding_mod.parse_shard_spec("1/1") == (1, 1)
            @test sharding_mod.parse_shard_spec("3/7") == (3, 7)
            for bad in (
                "",
                "0/2",
                "3/2",
                "1/0",
                "-1/2",
                "a/2",
                "1/b",
                "1/2/3",
                "1 / 2",
                "1",
                "1/2\n",
                "1/99999999999999999999999",
            )
                @test_throws ArgumentError sharding_mod.parse_shard_spec(bad)
            end

            # Reject non-positive or non-finite default_weight and per-file weights
            for bad_w in (0.0, -1.0, Inf, NaN)
                @test_throws ArgumentError sharding_mod.select_test_shard(
                    ["a.jl"], "1/1"; default_weight=bad_w
                )
                @test_throws ArgumentError sharding_mod.select_test_shard(
                    ["a.jl", "b.jl"], "1/2"; weights=Dict("a.jl" => bad_w)
                )
            end

            # Custom weights/default_weight kwargs steer heavy files into separate shards
            custom_s1 = sharding_mod.select_test_shard(
                ["fast1.jl", "fast2.jl", "heavy1.jl", "heavy2.jl"],
                "1/2";
                weights=Dict("heavy1.jl" => 10.0, "heavy2.jl" => 10.0),
                default_weight=0.5,
            )
            custom_s2 = sharding_mod.select_test_shard(
                ["fast1.jl", "fast2.jl", "heavy1.jl", "heavy2.jl"],
                "2/2";
                weights=Dict("heavy1.jl" => 10.0, "heavy2.jl" => 10.0),
                default_weight=0.5,
            )
            @test ("heavy1.jl" in custom_s1) != ("heavy2.jl" in custom_s1)
            @test sort(vcat(custom_s1, custom_s2)) ==
                ["fast1.jl", "fast2.jl", "heavy1.jl", "heavy2.jl"]

            # Every weighted filename in DEFAULT_TEST_WEIGHTS exists in test/
            default_weight_map = Dict(sharding_mod.DEFAULT_TEST_WEIGHTS)
            for fname in keys(default_weight_map)
                @test isfile(joinpath(repo_root, "test", fname))
            end

            # Fast files precede heavy files (matching runtests.jl) so omitting LPT sort fails < 1.05
            sample_files = ["test_fast_$(i).jl" for i in 1:60]
            append!(
                sample_files,
                [
                    "test_config.jl",
                    "test_magma_ocean_conductivity.jl",
                    "test_validation_core_formation.jl",
                    "test_validation_sphere_l16_3d.jl",
                    "test_validation_ice_hydration.jl",
                    "test_melting_shell.jl",
                    "test_validation_hydrothermal_flow.jl",
                    "test_validation_spherical_conduction.jl",
                    "test_validation_porous_shell.jl",
                    "test_validation_volatile_transport.jl",
                    "test_validation_i2elvis_crosscode.jl",
                    "test_validation_accretion_telescoping.jl",
                    "test_highres_stokes_skip.jl",
                    "test_ensemble.jl",
                    "test_dynamic_grid.jl",
                    "test_direct_solver_cache.jl",
                    "test_porosity_henke.jl",
                    "test_validation_spherical_compaction.jl",
                    "test_validation_spherical_momentum.jl",
                    "test_validation_spherical_pressure_diffusion.jl",
                    "test_brand_new_unweighted.jl",
                ],
            )

            for n_shards in (1, 2, 4, 7)
                shards = [
                    sharding_mod.select_test_shard(sample_files, "$(k)/$(n_shards)") for
                    k in 1:n_shards
                ]
                combined = reduce(vcat, shards)
                @test length(combined) == length(sample_files)
                @test sort(combined) == sort(sample_files)
                @test all(!isempty, shards)
                # Relative order preserved within each shard
                pos = Dict(f => i for (i, f) in enumerate(sample_files))
                for s in shards
                    idxs = [pos[f] for f in s]
                    @test issorted(idxs)
                end
            end

            # Weighted LPT balance on 7 shards stays tightly balanced
            weights_7 = [
                sum(
                    get(default_weight_map, f, sharding_mod.DEFAULT_FAST_TEST_WEIGHT) for
                    f in sharding_mod.select_test_shard(sample_files, "$(k)/7")
                ) for k in 1:7
            ]
            @test maximum(weights_7) / minimum(weights_7) < 1.05
            # The longest part is at most 2 % above the mean, whatever the total time is
            @test maximum(weights_7) < 1.02 * sum(weights_7) / 7
        end

        @testset "Sharded workflow jobs run every test file exactly once" begin
            sharding_mod = Module(:WorkflowShardSandbox)
            Base.include(sharding_mod, joinpath(repo_root, "tools", "test_sharding.jl"))

            # The assignments of runtests.jl, evaluated once per group with its own code
            lists = Module(:RuntestsLists)
            Base.include(lists, joinpath(repo_root, "tools", "test_sharding.jl"))
            list_names = (:unit_tests, :fast_integration_tests, :validation_tests)
            runtests = Meta.parseall(read(joinpath(@__DIR__, "runtests.jl"), String)).args
            assigned(name) =
                only(filter(ex -> Meta.isexpr(ex, :(=)) && ex.args[1] === name, runtests))
            unit, fast, validation = [
                Core.eval(lists, assigned(name))::Vector{String} for name in list_names
            ]
            function group_files(group)
                Core.eval(lists, :(test_group = $group))
                return Core.eval(lists, assigned(:files_to_run))::Vector{String}
            end
            on_disk = filter(readdir(@__DIR__)) do f
                startswith(f, "test_") && endswith(f, ".jl") && f != "test_helpers.jl"
            end
            @test sort(group_files("all")) == sort(on_disk)
            @test group_files("all") == vcat(unit, fast, validation)
            @test group_files("unit") == unit
            @test group_files("fast") == vcat(unit, fast)
            @test group_files("integration") == vcat(fast, validation)
            @test group_files("validation") == validation
            @test_throws ArgumentError group_files("nightly")

            # Per sharded job: number of shards, group, shards of the matrix, shards in the name
            function sharded_jobs(text)
                # A setting in a comment has no effect
                text = join(
                    filter(l -> !startswith(lstrip(l), "#"), split(text, "\n")), "\n"
                )
                jobs = @NamedTuple{n::Int, group::String, matrix::Vector{Int}, named::Bool}[]
                for block in split(text, r"\n(?=  [\w-]+:\n)")
                    spec = match(
                        r"EREBUS_TEST_SHARD: \"\$\{\{ matrix\.shard \}\}/(\d+)\"", block
                    )
                    spec === nothing && continue
                    n = parse(Int, spec[1])
                    matrix = match(r"shard: \[([\d, ]+)\]", block)
                    group = match(r"EREBUS_TEST_GROUP: (\w+)", block)
                    push!(
                        jobs,
                        (;
                            n,
                            group=String(group[1]),
                            matrix=parse.(Int, split(matrix[1], ",")),
                            named=occursin("(shard \${{ matrix.shard }}/$(n))", block),
                        ),
                    )
                end
                return jobs
            end
            workflow(name) = read(joinpath(repo_root, ".github", "workflows", name), String)
            nightly = workflow("nightly.yml")
            for (text, expected) in (
                (workflow("CI.yml"), [(7, "all"), (2, "fast"), (4, "validation")]),
                (nightly, [(6, "all")]),
            )
                jobs = sharded_jobs(text)
                @test [(job.n, job.group) for job in jobs] == expected
                for job in jobs
                    @test job.matrix == 1:(job.n)
                    @test job.named
                    files = group_files(job.group)
                    run = reduce(
                        vcat,
                        [
                            sharding_mod.select_test_shard(files, "$(k)/$(job.n)") for
                            k in 1:(job.n)
                        ],
                    )
                    @test sort(run) == sort(files)
                    @test allunique(run)
                end
            end
            # Without its setting each part would run the full suite, a second job repeats it
            no_setting = replace(nightly, "EREBUS_TEST_SHARD:" => "# EREBUS_TEST_SHARD:")
            @test no_setting != nightly
            @test isempty(sharded_jobs(no_setting))
            job_text = nightly[(findfirst("\n  test:\n", nightly)[1] + 1):end]
            second_job =
                rstrip(nightly) * "\n" * replace(job_text, "  test:" => "  extra-job:")
            @test [(job.n, job.group) for job in sharded_jobs(second_job)] == [(6, "all"), (6, "all")]

            # The longest nightly part leaves at least 15 of its 45 minutes for the steps
            # outside the tests (4 to 8 on ubuntu-latest) and for a slow runner
            weight_map = Dict(sharding_mod.DEFAULT_TEST_WEIGHTS)
            minutes = [
                sum(
                    get(weight_map, f, sharding_mod.DEFAULT_FAST_TEST_WEIGHT) for
                    f in sharding_mod.select_test_shard(group_files("all"), "$(k)/6")
                ) for k in 1:6
            ]
            @test maximum(minutes) < 30.0
            @test maximum(minutes) / minimum(minutes) < 1.05
        end

        @testset "check_coverage.jl LCOV shard export, merge, and >90% floor" begin
            cov_script = joinpath(repo_root, "tools", "check_coverage.jl")
            @test isfile(cov_script)
            tools_proj = joinpath(repo_root, "tools")

            cov_driver = """
            using Test
            include($(repr(cov_script)))

            mktempdir() do tmpdir
                # Synthetic src/ and ext/ with real function definitions so amend_coverage_from_src!
                # would emit 0-hit AST lines if unguarded when no .cov files exist.
                mkpath(joinpath(tmpdir, "src"))
                mkpath(joinpath(tmpdir, "ext"))
                write(
                    joinpath(tmpdir, "src", "m.jl"),
                    join(
                        [
                            "function f1(x)",
                            "    a = x + 1",
                            "    b = a + 1",
                            "    c = b + 1",
                            "    d = c + 1",
                            "    e = d + 1",
                            "    f = e + 1",
                            "    g = f + 1",
                            "    h = g + 1",
                            "    return h",
                            "end",
                            "function f2(y)",
                            "    return y + 1",
                            "end",
                        ],
                        "\\n",
                    ) * "\\n",
                )
                write(
                    joinpath(tmpdir, "ext", "e.jl"),
                    "function g1(z)\\n    return z + 1\\nend\\n",
                )

                # Zero .cov files must fail even when .jl files contain function ASTs
                cd(tmpdir) do
                    @test run_coverage_cli(String[]) == 1
                    @test run_coverage_cli([
                        "--write-lcov", joinpath(tmpdir, "empty.info"), "--dirs", "src"
                    ]) == 1
                end

                # Direct mode rejects 9/10 = 90.0% under strict >90% floor
                write(
                    joinpath(tmpdir, "src", "m.jl.1.cov"),
                    join(
                        [
                            "        - function f1(x)",
                            "        1     a = x + 1",
                            "        1     b = a + 1",
                            "        1     c = b + 1",
                            "        1     d = c + 1",
                            "        1     e = d + 1",
                            "        1     f = e + 1",
                            "        1     g = f + 1",
                            "        1     h = g + 1",
                            "        1     return h",
                            "        - end",
                            "        - function f2(y)",
                            "        0     return y + 1",
                            "        - end",
                        ],
                        "\\n",
                    ) * "\\n",
                )
                cd(tmpdir) do
                    @test run_coverage_cli(String[]) == 1
                end

                # Add ext/ .cov (1/1) -> 10/11 = 90.91% (> 90%), test --dirs filtering & default
                write(
                    joinpath(tmpdir, "ext", "e.jl.1.cov"),
                    "        - function g1(z)\\n        3     return z + 1\\n        - end\\n",
                )
                lcov_default = joinpath(tmpdir, "default.info")
                lcov_src_only = joinpath(tmpdir, "src_only.info")
                cd(tmpdir) do
                    @test run_coverage_cli(String[]) == 0
                    @test run_coverage_cli(["--write-lcov", lcov_default]) == 0
                    @test run_coverage_cli([
                        "--write-lcov", lcov_src_only, "--dirs", "src,./src,nonexistent"
                    ]) == 0
                end
                dtxt = read(lcov_default, String)
                stxt = read(lcov_src_only, String)
                @test occursin("SF:src/m.jl", dtxt)
                @test occursin("SF:ext/e.jl", dtxt)
                @test occursin("SF:src/m.jl", stxt)
                @test !occursin("SF:ext/e.jl", stxt)
                @test count("SF:src/m.jl", stxt) == 1

                # Verify single-pass post-merge amendment matches unsharded process_folder bit-for-bit
                # (no phantom uncovered lines from multi-line keyword/struct expressions)
                sh_dir = joinpath(tmpdir, "sharded_amend")
                mkpath(joinpath(sh_dir, "src"))
                src_multi = join(
                    [
                        "function multi_fn(;",
                        "    a::Int=1,",
                        "    b::Int=2,",
                        ")",
                        "    return a + b",
                        "end",
                        "function untouched_fn(x)",
                        "    return x * 2",
                        "end",
                    ],
                    "\\n",
                ) * "\\n"
                write(joinpath(sh_dir, "src", "multi.jl"), src_multi)
                cov_shard1 = join(
                    [
                        "        - function multi_fn(;",
                        "        -     a::Int=1,",
                        "        -     b::Int=2,",
                        "        - )",
                        "        2     return a + b",
                        "        - end",
                        "        - function untouched_fn(x)",
                        "        -     return x * 2",
                        "        - end",
                    ],
                    "\\n",
                ) * "\\n"
                cov_shard2 = join(
                    [
                        "        - function multi_fn(;",
                        "        -     a::Int=1,",
                        "        -     b::Int=2,",
                        "        - )",
                        "        -     return a + b",
                        "        - end",
                        "        - function untouched_fn(x)",
                        "        3     return x * 2",
                        "        - end",
                    ],
                    "\\n",
                ) * "\\n"
                sh1_info = joinpath(tmpdir, "am_sh1.info")
                sh2_info = joinpath(tmpdir, "am_sh2.info")
                am_merged = joinpath(tmpdir, "am_merged.info")
                cd(sh_dir) do
                    write(joinpath("src", "multi.jl.1.cov"), cov_shard1)
                    @test run_coverage_cli(["--write-lcov", sh1_info, "--dirs", "src"]) == 0
                    rm(joinpath("src", "multi.jl.1.cov"))
                    write(joinpath("src", "multi.jl.2.cov"), cov_shard2)
                    @test run_coverage_cli(["--write-lcov", sh2_info, "--dirs", "src"]) == 0
                    # Unsharded baseline with both .cov files present
                    write(joinpath("src", "multi.jl.1.cov"), cov_shard1)
                    unsharded = collect_folder_coverage(["src"]; amend=true)
                    u_cov, u_tot = get_summary(unsharded)
                    @test run_coverage_cli([
                        "--merge", am_merged, "--expected-shards", "2", sh1_info, sh2_info
                    ]) == 0
                    m_fc = LCOV.readfile(am_merged)
                    m_cov, m_tot = get_summary(m_fc)
                    @test (m_cov, m_tot) == (u_cov, u_tot)
                    @test m_cov == 2 && m_tot == 2
                end

                # Usage errors return exit code 2 (including flag consumed as out_path)
                @test run_coverage_cli(["--write-lcov"]) == 2
                @test run_coverage_cli(["--write-lcov", "--dirs"]) == 2
                @test run_coverage_cli(["--write-lcov", lcov_default, "--dirs", ""]) == 2
                @test run_coverage_cli(["--write-lcov", lcov_default, "--bogus"]) == 2
                @test run_coverage_cli(["--merge", lcov_default]) == 2
                @test run_coverage_cli(["--merge", "--expected-shards", "2", lcov_default]) == 2
                @test run_coverage_cli([
                    "--merge", lcov_default, "--expected-shards", "0", lcov_default
                ]) == 2
                @test run_coverage_cli([
                    "--merge", lcov_default, "--expected-shards", "abc", lcov_default
                ]) == 2
                @test run_coverage_cli([
                    "--merge", lcov_default, "--unknown-flag", lcov_default
                ]) == 2
                @test run_coverage_cli(["--unknown-mode"]) == 2

                # Multi-shard LCOV merge with overlapping positive DA counts & path normalization
                s1 = joinpath(tmpdir, "lcov-shard-1.info")
                s2 = joinpath(tmpdir, "lcov-mkl.info")
                s_zero = joinpath(tmpdir, "lcov-zero.info")
                s_allzero_da = joinpath(tmpdir, "lcov-allzero-da.info")
                out_ok = joinpath(tmpdir, "merged-ok.info")
                write(
                    s1,
                    join(
                        [
                            "SF:./src/a.jl",
                            "DA:1,2",
                            "DA:2,1",
                            "DA:3,1",
                            "DA:4,1",
                            "DA:5,0",
                            "DA:6,0",
                            "DA:7,0",
                            "DA:8,0",
                            "DA:9,0",
                            "LH:4",
                            "LF:9",
                            "end_of_record",
                        ],
                        "\\n",
                    ) * "\\n",
                )
                write(
                    s2,
                    join(
                        [
                            "SF:src/a.jl",
                            "DA:1,3",
                            "DA:2,0",
                            "DA:3,0",
                            "DA:4,0",
                            "DA:5,2",
                            "DA:6,3",
                            "DA:7,1",
                            "DA:8,4",
                            "DA:9,0",
                            "LH:5",
                            "LF:9",
                            "end_of_record",
                            "SF:ext/synth_mkl_ext.jl",
                            "DA:1,1",
                            "DA:2,1",
                            "LH:2",
                            "LF:2",
                            "end_of_record",
                        ],
                        "\\n",
                    ) * "\\n",
                )
                write(s_zero, "SF:src/empty.jl\\nLH:0\\nLF:0\\nend_of_record\\n")
                write(
                    s_allzero_da,
                    "SF:src/unhit.jl\\nDA:1,0\\nDA:2,0\\nLH:0\\nLF:2\\nend_of_record\\n",
                )

                # Merge sums overlapping DA:1 (2 + 3 = 5) and normalizes ./src/a.jl == src/a.jl
                @test run_coverage_cli([
                    "--merge", out_ok, "--expected-shards", "2", s1, s2
                ]) == 0
                merged_txt = read(out_ok, String)
                @test count("SF:src/a.jl", merged_txt) == 1
                @test occursin("DA:1,5", merged_txt)
                @test occursin("DA:5,2", merged_txt)
                @test occursin("DA:8,4", merged_txt)
                @test occursin("DA:9,0", merged_txt)
                @test occursin("LH:8", merged_txt)
                @test occursin("LF:9", merged_txt)
                @test occursin("SF:ext/synth_mkl_ext.jl", merged_txt)
                @test occursin("LH:2", merged_txt)

                # Rejection paths: wrong shard count, duplicate shard, out==in overlap,
                # empty list, missing file, zero-line shard, zero-hit shard, <=90%
                @test run_coverage_cli([
                    "--merge", out_ok, "--expected-shards", "3", s1, s2
                ]) == 1
                @test run_coverage_cli([
                    "--merge", out_ok, "--expected-shards", "2", s1, s1
                ]) == 1
                @test run_coverage_cli([
                    "--merge", s1, "--expected-shards", "2", s1, s2
                ]) == 1
                @test run_coverage_cli(["--merge", out_ok, "--expected-shards", "1"]) == 1
                @test run_coverage_cli([
                    "--merge", out_ok, joinpath(tmpdir, "absent.info")
                ]) == 1
                @test run_coverage_cli(["--merge", out_ok, s_zero]) == 1
                @test run_coverage_cli(["--merge", out_ok, s_allzero_da]) == 1
                @test run_coverage_cli([
                    "--merge", joinpath(tmpdir, "low.info"), "--expected-shards", "1", s1
                ]) == 1

                s_eq = joinpath(tmpdir, "lcov-90.info")
                write(
                    s_eq,
                    "SF:src/b.jl\\n" *
                    join(["DA:\$(i),1" for i in 1:9], "\\n") *
                    "\\nDA:10,0\\nLH:9\\nLF:10\\nend_of_record\\n",
                )
                @test run_coverage_cli([
                    "--merge", joinpath(tmpdir, "eq.info"), "--expected-shards", "1", s_eq
                ]) == 1
            end
            println("COVERAGE_DRIVER_OK")
            """
            cov_flag = Base.JLOptions().code_coverage
            cov_args = cov_flag == 1 ? ["--code-coverage=user"] : String[]
            driver_out = read(
                `$(Base.julia_cmd()) $(cov_args) --project=$(tools_proj) -e $(cov_driver)`,
                String,
            )
            @test occursin("10/11", driver_out)
            @test occursin("COVERAGE_DRIVER_OK", driver_out)
        end

        @testset "check_validation.jl --shard=k/N CLI and partition contracts" begin
            val_script = joinpath(repo_root, "tools", "check_validation.jl")
            @test isfile(val_script)
            val_mod = Module(:CheckValidationShardSandbox)
            Base.include(val_mod, val_script)

            # Invalid shard specs (including newline, overflow, duplicate, record_path) return exit code 2
            for bad_args in (
                ["--check", "--shard=0/2"],
                ["--check", "--shard=3/2"],
                ["--check", "--shard=bad"],
                ["--check", "--shard=1/2\n"],
                ["--check", "--shard=1/99999999999999999999999"],
                ["--check", "--shard=1/2", "--shard=2/2"],
                ["--check", "--shard=1/2", "benchmarks/records/porous_shell.toml"],
            )
                @test val_mod.run_validation_cli(bad_args) == 2
            end
            @test_throws ArgumentError val_mod.select_validation_shard(
                val_mod.VALIDATION_CASES, 1, 0
            )
            @test_throws ArgumentError val_mod.select_validation_shard(
                val_mod.VALIDATION_CASES, 0, 2
            )
            @test_throws ArgumentError val_mod.select_validation_shard(
                val_mod.VALIDATION_CASES, 3, 2
            )

            # Exact per-shard round-robin partition of VALIDATION_CASES and STATIC_VALIDATION_CASES
            for n_shards in (1, 2, 3)
                for k in 1:n_shards
                    exp_dyn = [
                        c.id for (i, c) in enumerate(val_mod.VALIDATION_CASES) if
                        mod1(i, n_shards) == k
                    ]
                    got_dyn = [
                        c.id for c in val_mod.select_validation_shard(
                            val_mod.VALIDATION_CASES, k, n_shards
                        )
                    ]
                    @test got_dyn == exp_dyn

                    exp_stat = [
                        c.id for (i, c) in enumerate(val_mod.STATIC_VALIDATION_CASES) if
                        mod1(i, n_shards) == k
                    ]
                    got_stat = [
                        c.id for c in val_mod.select_validation_shard(
                            val_mod.STATIC_VALIDATION_CASES, k, n_shards
                        )
                    ]
                    @test got_stat == exp_stat
                end
            end

            # Execute valid --shard=1/2 and --shard=2/2 dispatch paths via fast stubbed callbacks
            dispatched_dyn = String[]
            dispatched_stat = String[]
            fail_id = Ref{String}("")
            stub_rec =
                (case, record_path; bench=nothing, raw=nothing) -> begin
                    push!(dispatched_dyn, case.id)
                    return case.id != fail_id[]
                end
            stub_stat = (case, record_path) -> begin
                push!(dispatched_stat, case.id)
                return case.id != fail_id[]
            end
            @test val_mod.run_validation_cli(
                ["--check", "--shard=1/2"];
                record_checker=stub_rec,
                static_checker=stub_stat,
            ) == 0
            @test dispatched_dyn == [
                c.id for (i, c) in enumerate(val_mod.VALIDATION_CASES) if mod1(i, 2) == 1
            ]
            @test dispatched_stat == [
                c.id for
                (i, c) in enumerate(val_mod.STATIC_VALIDATION_CASES) if mod1(i, 2) == 1
            ]
            empty!(dispatched_dyn)
            empty!(dispatched_stat)
            fail_id[] = val_mod.VALIDATION_CASES[2].id
            @test val_mod.run_validation_cli(
                ["--check", "--shard=2/2"];
                record_checker=stub_rec,
                static_checker=stub_stat,
            ) == 1
            @test dispatched_dyn == [
                c.id for (i, c) in enumerate(val_mod.VALIDATION_CASES) if mod1(i, 2) == 2
            ]
        end

        @testset "check_readme_ci.jl matches sharded CI workflow and README.md" begin
            rc_script = joinpath(repo_root, "tools", "check_readme_ci.jl")
            @test isfile(rc_script)
            tools_proj = joinpath(repo_root, "tools")
            cmd_rc = `$(Base.julia_cmd()) --project=$(tools_proj) $(rc_script) --check`
            out_rc = read(cmd_rc, String)
            @test occursin("passed", out_rc)
            @test !isfile(joinpath(repo_root, ".github", "workflows", "Coverage.yml"))

            # Verify live CI.yml extraction including PR vs push-only split
            rc_mod = Module(:CheckReadmeCISandbox)
            Base.include(rc_mod, rc_script)
            info = rc_mod.parse_ci_workflow(
                joinpath(repo_root, ".github", "workflows", "CI.yml")
            )
            @test info.versions == ["1.12", "1.13"]
            @test info.groups == ["all", "fast", "validation"]
            @test info.pr_matrix == [("1.12", "all"), ("1.13", "fast")]
            @test info.push_only_matrix == [("1.13", "validation")]
            @test "mkl_extension" in info.jobs
            @test "coverage" in info.jobs
            @test "pore_heat_figure" in info.jobs
            @test occursin("`pore_heat_figure`", rc_mod.generate_readme_ci_sentence(info))
            mktempdir() do root
                script = joinpath(root, "tools", "check_readme_ci.jl")
                workflow = joinpath(root, ".github", "workflows", "CI.yml")
                mkpath(dirname(script))
                mkpath(dirname(workflow))
                cp(rc_script, script)
                cp(joinpath(repo_root, "README.md"), joinpath(root, "README.md"))
                cp(joinpath(repo_root, ".github", "workflows", "CI.yml"), workflow)
                sandbox = Module(:FigureJob)
                Base.include(sandbox, script)
                check = Base.invokelatest(getfield, sandbox, :check_readme_ci)
                @test Base.invokelatest(check)
                yaml = read(workflow, String)
                @test count("  pore_heat_figure:", yaml) == 1
                write(workflow, replace(yaml, "  pore_heat_figure:" => "  other:"))
                @test !Base.invokelatest(check)
            end

            # Verify synthetic workflow with 8-space matrix version list, comments, quotes,
            # push-only filter, and distinct versions in non-test jobs
            mktempdir() do tmpdir
                syn_ci = joinpath(tmpdir, "CI.yml")
                write(
                    syn_ci,
                    """
                    name: SyntheticCI
                    jobs:
                      test: # main matrix
                        strategy:
                          matrix:
                            version:
                              - '1.12'
                            os:
                              - ubuntu-latest
                        steps:
                          - run: echo ok # EREBUS_TEST_GROUP: bogus
                            env:
                              EREBUS_TEST_GROUP: "all"
                      test_next:
                        if: github.event_name == 'push'
                        steps:
                          - uses: julia-actions/setup-julia@v1
                            with:
                              version: "1.13"
                          - run: echo ok
                            env:
                              EREBUS_TEST_GROUP: validation
                      docs:
                        steps:
                          - uses: julia-actions/setup-julia@v1
                            with:
                              version: '1.11'
                      test-quality:
                        steps:
                          - uses: julia-actions/setup-julia@v1
                            with:
                              version: '1.10'
                            env:
                              EREBUS_TEST_GROUP: unit
                    """,
                )
                sinfo = rc_mod.parse_ci_workflow(syn_ci)
                @test sinfo.versions == ["1.12", "1.13"]
                @test sinfo.groups == ["all", "validation"]
                @test sinfo.pr_matrix == [("1.12", "all")]
                @test sinfo.push_only_matrix == [("1.13", "validation")]
            end
        end
    end
end
