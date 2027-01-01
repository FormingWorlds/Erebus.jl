using Test
using Erebus
using JLD2

@testset "Streaming Telemetry & Output Modes" begin
    @testset "Telemetry File Initialization & Streaming" begin
        mktempdir() do tmpdir
            io = init_telemetry(tmpdir, "test_telemetry.csv")
            @test isopen(io)

            stream_telemetry_row!(
                io,
                1,
                0.01,
                100.0,
                50000.0,
                15000.0,
                1200.0,
                800.0,
                0.25,
                0.10,
                1.5e15,
                1.2e15,
                2.0e14,
                1.0e13,
                0.40,
                0.05,
            )
            close(io)

            csv_path = joinpath(tmpdir, "test_telemetry.csv")
            @test isfile(csv_path)

            lines = readlines(csv_path)
            @test length(lines) == 2

            header_cols = split(lines[1], ",")
            @test length(header_cols) == 32
            @test header_cols[1] == "step"
            @test header_cols[2] == "time_Ma"
            @test header_cols[10] == "M_outgassed_total"
            @test header_cols[15] == "F_melt_mean"
            @test header_cols[16] == "dt_aphimax_max"
            @test header_cols[17] == "n_flips_last"
            @test header_cols[18] == "n_flips_total"
            @test header_cols[11] == "M_vent_H2O_dissolved"
            @test header_cols[19:32] == [
                "M_vent_H2O_pore",
                "water_budget_error",
                "M_H2O_cutoff",
                "M_H2O_to_air",
                "water_budget_remainder",
                "water_counted_per_vented",
                "n_joint_solves",
                "n_joint_failed",
                "n_joint_unstable",
                "n_joint_partly_open",
                "n_joint_tipping",
                "joint_growth_max",
                "n_joint_failed_starts",
                "joint_starts",
            ]

            row_cols = split(lines[2], ",")
            @test parse(Int, row_cols[1]) == 1
            @test isapprox(parse(Float64, row_cols[2]), 0.01; atol=1e-6)
            @test isapprox(parse(Float64, row_cols[4]), 50000.0; atol=1e-3)
            @test isapprox(parse(Float64, row_cols[10]), 1.5e15; rtol=1e-6)
            @test parse(Int, row_cols[17]) == 0
            @test parse(Int, row_cols[18]) == 0
            @test length(row_cols) == 32
            @test all(isapprox.(parse.(Float64, row_cols[19:24]), 0.0; atol=1.0e-15))
            @test parse.(Int, row_cols[25:29]) == zeros(Int, 5)
            @test isapprox(parse(Float64, row_cols[30]), 0.0; atol=1.0e-15)
            @test row_cols[31:32] == ["0", "none"]

            # Test append=true on existing file
            io_append = init_telemetry(tmpdir, "test_telemetry.csv"; append=true)
            stream_telemetry_row!(
                io_append,
                2,
                0.02,
                100.0,
                50000.0,
                15000.0,
                400.0,
                320.0,
                0.24,
                0.09,
                1.6e15,
                1.3e15,
                2.1e14,
                1.1e13,
                0.38,
                0.04,
            )
            close(io_append)
            lines_app = readlines(csv_path)
            @test length(lines_app) == 3  # Header + 2 data rows (no duplicate header)
            @test split(lines_app[3], ",")[1] == "2"
        end
    end

    @testset "Water budget in the telemetry row" begin
        # 10 kg at the start, 2 kg of supply, 3 kg vented, 0.5 kg to air, 0.1 kg cut off, and
        # 0.6 kg lost without a count
        wb = (; start=10.0, now=8.0, supplied=2.0, vented=3.0, to_air=0.5, cutoff=0.1)
        # Water of the next step does not count yet
        wb = (; wb..., new=7.0, melt_gas=5.0)
        io = IOBuffer()
        stream_telemetry_row!(io, 1, zeros(14)...; M_vent_pore=30.0, water_budget=wb)
        cols = parse.(Float64, split(String(take!(io)), ",")[19:24])
        @test isapprox(cols[1:4], [30.0, -1.0 / 12.0, 0.1, 0.5]; rtol=1.0e-12)
        # The counted 0.5 kg and 0.1 kg stand against the 3 kg that the budget vented
        @test isapprox(cols[5:6], [-0.6 / 12.0, 0.6 / 3.0]; rtol=1.0e-12)
        @test isapprox(cols[2], Erebus.water_budget_error(wb); rtol=1.0e-12)
    end

    @testset "Restart into the telemetry file of a run with fewer columns" begin
        mktempdir() do tmpdir
            path = joinpath(tmpdir, "telemetry.csv")
            close(init_telemetry(tmpdir))
            header = readline(path)
            short =
                "step,time_Ma,dt_yr,rplanet,rcore,T_peak,T_mean,phi_max,phi_mean," *
                "M_outgassed_total,M_vent_H2O,M_atm,M_escaped,F_melt_max,F_melt_mean," *
                "dt_aphimax_max,n_flips_last,n_flips_total"
            rows = [join(k:(k + 17), ",") for k in 1:3]
            write(path, join([short; rows], "\n") * "\n")
            # A file of another program with a name close to the telemetry file
            other = path * ".tmp"
            write(other, "other data")
            io = init_telemetry(tmpdir; append=true)
            stream_telemetry_row!(io, 4, zeros(14)...)
            close(io)
            lines = readlines(path)
            @test lines[1] == header
            @test all(l -> count(==(','), l) == 31, lines)
            # Values of the old rows stay, and the new columns are empty there
            @test lines[2:4] == rows .* ","^14
            @test length(lines) == 5 && startswith(lines[5], "4,")
            @test read(other, String) == "other data"
            @test length(readdir(tmpdir)) == 2

            # Rows of a later version below a shorter header have more columns than it
            fewer = join(split(short, ",")[1:16], ",")
            mixed = [join(1:16, ","), rows[2], rows[3] * ",7.0"]
            write(path, join([fewer; mixed], "\n") * "\n")
            close(init_telemetry(tmpdir; append=true))
            lines = readlines(path)
            @test lines[1] == header && length(lines) == 4
            @test lines[2:4] == mixed .* [","^16, ","^14, ","^13]

            # A file without content gets the header
            write(path, "")
            close(init_telemetry(tmpdir; append=true))
            @test readlines(path) == [header]

            # The water columns stay in place when a restart adds the joint solves.
            for n in (22, 24)
                prefix = join(split(header, ",")[1:n], ",")
                row = join(1:n, ",")
                write(path, prefix * "\n" * row * "\n")
                close(init_telemetry(tmpdir; append=true))
                @test readlines(path) == [header, row * ","^(32 - n)]
            end

            # The joint columns can follow the water transferred to air directly.
            names = split(header, ",")
            joint_header = join([names[1:22]; names[25:32]], ",")
            row = join(1:30, ",")
            write(path, joint_header * "\n" * row * "\n")
            io = init_telemetry(tmpdir; append=true)
            joint = (;
                Erebus._joint_solve_summary(Erebus.JointSolveRecord[])...,
                n_solves=71,
                starts="last",
            )
            stream_telemetry_row!(io, 2, zeros(14)...; joint)
            close(io)
            labels, old, current = split.(readlines(path), ',')
            @test labels == names
            @test length(old) == length(labels) == length(current) == 32
            @test old == [string.(1:22); ""; ""; string.(23:30)]
            i = findfirst(==("n_joint_solves"), labels)
            j = findfirst(==("joint_starts"), labels)
            @test old[i] == "23" && old[j] == "30"
            @test current[i] == "71" && current[j] == "last"

            # A restart can append rows with a different set of diagnostics.
            short_row = join(1:22, ",")
            water_row = join(41:64, ",")
            complete = join(101:132, ",")
            mixed_rows = [short_row, water_row, row, complete]
            expected = [
                header, short_row * ","^10, water_row * ","^8, join(old, ","), complete
            ]
            headers = (join(names[1:22], ","), join(names[1:24], ","), joint_header, header)
            for first_line in headers
                write(path, join([first_line; mixed_rows], "\n") * "\n")
                close(init_telemetry(tmpdir; append=true))
                @test readlines(path) == expected
                close(init_telemetry(tmpdir; append=true))
                @test readlines(path) == expected
            end

            # The water writer stops at column 24. A longer row below a short
            # header has joint data directly after the common columns.
            for first_line in headers[1:3], n in 25:29
                write(path, first_line * "\n" * join(1:n, ",") * "\n")
                close(init_telemetry(tmpdir; append=true))
                labels, fields = split.(readlines(path), ',')
                @test labels == names
                @test fields == [string.(1:22); ""; ""; string.(23:n); fill("", 30 - n)]
            end

            # One 24-field or 30-field row requires a rewrite even under the full header.
            for (input, output) in ((water_row, expected[3]), (row, expected[4]))
                write(path, header * "\n" * input * "\n")
                close(init_telemetry(tmpdir; append=true))
                @test readlines(path) == [header, output]
            end

            # Field 23 is a joint count only under the joint header.
            for first_line in headers
                write(path, first_line * "\n" * join(1:23, ",") * "\n")
                close(init_telemetry(tmpdir; append=true))
                last_field = first_line == joint_header ? ",,23" * ","^7 : "23" * ","^9
                @test readlines(path) == [header, short_row * "," * last_field]
            end

            # Under a full header, an incomplete row can include both water fields.
            for n in 25:29
                input = join(1:n, ",")
                write(path, header * "\n" * input * "\n")
                close(init_telemetry(tmpdir; append=true))
                @test readlines(path) == [header, input * ","^(32 - n)]
            end

            legacy = replace(header, ",M_vent_H2O_dissolved," => ",M_vent_H2O,")
            write(path, legacy * "\n" * complete * "\n")
            close(init_telemetry(tmpdir; append=true))
            @test readlines(path) == [header, complete]
            @test !Erebus._extend_telemetry_columns!(path, header)

            write(path, header * "\n" * complete)
            io = init_telemetry(tmpdir; append=true)
            stream_telemetry_row!(io, 3, zeros(14)...)
            close(io)
            lines = readlines(path)
            @test lines[2] == complete
            @test length(lines) == 3 && startswith(lines[3], "3,")

            # A file with another header keeps its content
            write(path, "step,my_column\n1,2\n")
            close(init_telemetry(tmpdir; append=true))
            @test read(path, String) == "step,my_column\n1,2\n"
        end
    end

    @testset "Output Configuration Validation" begin
        cfg_def = default_config()
        @test cfg_def.output.mode == :snapshots
        @test cfg_def.output.telemetrystep == 1
        @test cfg_def.output.telemetry_file == "telemetry.csv"
        @test cfg_def.output.save_final == true

        # Rejection of invalid output modes
        @test_throws ArgumentError validate_config(
            override_config(cfg_def, Dict("output.mode" => "invalid_mode"))
        )

        # Rejection of invalid telemetry step (< 1)
        @test_throws ArgumentError validate_config(
            override_config(cfg_def, Dict("output.telemetrystep" => 0))
        )

        # Rejection of empty telemetry file
        @test_throws ArgumentError validate_config(
            override_config(cfg_def, Dict("output.telemetry_file" => ""))
        )
    end

    @testset "Simulation Output Mode Integration" begin
        mktempdir() do tmpdir
            # 1. Test :both mode (snapshots + telemetry)
            out_both = joinpath(tmpdir, "both")
            cfg_both = override_config(
                load_config("configs/test_quick.toml"),
                Dict(
                    "output.output_dir" => out_both,
                    "output.mode" => "both",
                    "output.savematstep" => 1,
                    "output.telemetrystep" => 1,
                ),
            )
            simulation_loop(cfg_both)

            telemetry_path = joinpath(out_both, "telemetry.csv")
            @test isfile(telemetry_path)
            lines = readlines(telemetry_path)
            @test length(lines) >= 3  # Header + at least 2 steps

            # Checkpoints must exist
            @test isfile(joinpath(out_both, "output_00000.jld2"))
            @test isfile(joinpath(out_both, "output_00001.jld2"))
            @test isfile(joinpath(out_both, "output_00002.jld2"))

            # 2. Test :telemetry mode with save_final=true
            out_telem = joinpath(tmpdir, "telem")
            cfg_telem = override_config(
                load_config("configs/test_quick.toml"),
                Dict(
                    "output.output_dir" => out_telem,
                    "output.mode" => "telemetry",
                    "output.savematstep" => 1,
                    "output.telemetrystep" => 1,
                    "output.save_final" => true,
                ),
            )
            simulation_loop(cfg_telem)

            @test isfile(joinpath(out_telem, "telemetry.csv"))
            # Step 0 and 1 should be skipped because mode is :telemetry
            @test !isfile(joinpath(out_telem, "output_00000.jld2"))
            @test !isfile(joinpath(out_telem, "output_00001.jld2"))
            # Final step 2 should be saved because save_final is true
            @test isfile(joinpath(out_telem, "output_00002.jld2"))
        end
    end
end
