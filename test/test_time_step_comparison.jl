using Test
using TOML

include(joinpath(@__DIR__, "..", "scripts", "compare_time_steps.jl"))

@testset "Comparison of Runs With Different Time Steps" begin
    compare_runs = TimeStepComparison.compare_runs
    read_run = TimeStepComparison.read_run

    """
        first_order_run(steps; t0=2.0, slope=0.05, coeff=3.0e-3) -> NamedTuple

    Run with the time steps `steps` [yr] whose mean temperature rises by `slope` [K/kyr] and
    falls behind the exact one by `coeff` [K/kyr²] times the time times the step.
    """
    function first_order_run(steps; t0=2.0, slope=0.05, coeff=3.0e-3)
        kyr = cumsum(steps) ./ 1.0e3
        lag = coeff .* cumsum((steps ./ 1.0e3) .^ 2)
        return (;
            time_Ma=t0 .+ kyr ./ 1.0e3,
            dt_yr=collect(Float64, steps),
            T_peak=800.0 .+ slope .* kyr,
            T_mean=400.0 .+ slope .* kyr .- lag,
            phi_mean=fill(0.2, length(steps)),
        )
    end

    @testset "An error of first order gives its coefficient for each pair of steps" begin
        runs = [first_order_run(fill(h, round(Int, 48000 / h))) for h in (4000, 2000, 1000)]
        first_half = compare_runs(runs[1], runs[2])
        second_half = compare_runs(runs[2], runs[3])
        for (pair, h) in ((first_half, 4000.0), (second_half, 2000.0))
            @test isapprox(pair.duration_kyr, 48.0; rtol=1.0e-9)
            @test isapprox(pair.step_ref_yr, h; rtol=1.0e-9)
            @test isapprox(pair.step_run_yr, h / 2; rtol=1.0e-9)
            @test isapprox(pair.rate_per_step, 3.0e-3; rtol=1.0e-7)
        end
        # The run with the shorter step falls behind less: 3e-3 * 48 * 2 K, and half of it
        @test isapprox(first_half.dT_mean_K, 0.288; rtol=1.0e-7)
        @test isapprox(second_half.dT_mean_K, 0.144; rtol=1.0e-7)
        @test isapprox(first_half.dT_peak_K, 0.0; atol=1.0e-9)
    end

    @testset "The difference with the largest size, with its sign" begin
        ref = first_order_run(fill(1000, 5))
        run = (;
            ref...,
            T_mean=ref.T_mean .+ [0.01, -0.3, 0.2, 0.1, 0.05],
            T_peak=ref.T_peak .+ [0.0, 0.1, 0.4, -0.2, 0.1],
            phi_mean=ref.phi_mean .+ [0.0, 1.0e-5, 0.0, -3.0e-5, 2.0e-5],
        )
        pair = compare_runs(ref, run)
        @test isapprox(pair.dT_mean_K, -0.3; rtol=1.0e-9)
        @test isapprox(pair.dT_peak_K, 0.4; rtol=1.0e-9)
        @test isapprox(pair.dphi_mean, -3.0e-5; rtol=1.0e-9)
        @test isapprox(pair.rate, 0.3 / 5.0; rtol=1.0e-9)
    end

    @testset "A step counts with the time that it covers" begin
        # 3 steps of 1 kyr and 1 of 5 kyr: (3 * 1 + 5 * 5) / 8 kyr, not the plain mean of 2 kyr
        run = first_order_run([1000, 1000, 1000, 5000])
        t0 = TimeStepComparison.start_time(run)
        @test isapprox(t0, 2.0; atol=1.0e-12)
        @test isapprox(TimeStepComparison.mean_step(run, t0, 3.0), 3500.0; rtol=1.0e-9)
        # Ends inside the first and the last step cut them: (0.5 + 2 * 1 + 1 * 5) / 3.5
        cut = TimeStepComparison.mean_step(run, t0 + 5.0e-4, t0 + 4.0e-3)
        @test isapprox(cut, 7500 / 3.5; rtol=1.0e-9)
    end

    @testset "The end of the comparison and the common time" begin
        long, short = first_order_run(fill(2000, 10)), first_order_run(fill(1000, 14))
        # The shorter run ends after 14 kyr, a limit ends the comparison earlier
        @test isapprox(compare_runs(long, short).duration_kyr, 14.0; rtol=1.0e-9)
        part = compare_runs(long, short; t_end=2.006 + 1.0e-12)
        @test isapprox(part.duration_kyr, 6.0; rtol=1.0e-6)
        @test isapprox(part.dT_mean_K, 3.0e-3 * 6.0; rtol=1.0e-6)
        # A run that starts later is compared from its start
        later = first_order_run(fill(1000, 4); t0=2.004)
        @test isapprox(compare_runs(long, later).duration_kyr, 4.0; rtol=1.0e-6)
        @test_throws ArgumentError compare_runs(long, first_order_run([1000]; t0=3.0))
        @test_throws DomainError TimeStepComparison.value_at(long, :T_mean, 3.0)
        @test isapprox(TimeStepComparison.value_at(long, :T_peak, 2.003), 800.15; rtol=1e-9)
    end

    @testset "Reading a telemetry file" begin
        header = "step,time_Ma,dt_yr,T_peak,T_mean,phi_mean"
        write_file(lines...) = (p=tempname(); write(p, join(lines, "\n") * "\n"); p)
        good = write_file(
            header, "1,2.001,1000.0,800,400,0.2", "2,2.003,2000.0,801,401,0.1"
        )
        run = read_run(good)
        @test isapprox(run.T_mean, [400.0, 401.0]) && isapprox(run.phi_mean, [0.2, 0.1])
        # A missing row would give a wrong mean step
        for lines in (
            (header, "1,2.001,1000.0,800,400,0.2", "3,2.005,2000.0,801,401,0.1"),
            (header, "1,2.001,1000.0,800,400,0.2", "2,2.0,2000.0,801,401,0.1"),
            (header,),
            ("step,time_Ma", "1,2.0"),
            (),
        )
            @test_throws ArgumentError read_run(write_file(lines...))
        end
    end

    @testset "Record of the runs with different time steps" begin
        root = joinpath(@__DIR__, "..")
        record = TOML.parsefile(
            joinpath(root, "benchmarks", "records", "runs", "yield_fracture_runs.toml")
        )
        page = read(joinpath(root, "docs", "src", record["metadata"]["page"]), String)
        pairs = record["comparison"]
        pair(ref, run; cut=false) = only(
            c for c in pairs if
            c["ref"] == ref && c["run"] == run && haskey(c, "t_end_Ma") == cut
        )
        rate(c) = abs(c["dT_mean_K"]) / c["duration_kyr"]
        per_step(c) = rate(c) / (c["step_ref_yr"] - c["step_run_yr"]) * 1.0e3
        joint = pair("joint_full", "joint_half")
        quarter = pair("joint_half", "joint_quarter")
        control = pair("control_full", "control_half")
        control_cut = pair("control_full", "control_half"; cut=true)
        early = pair("joint_early_full", "joint_early_half"; cut=true)
        second_to_first = quarter["dT_mean_K"] / joint["dT_mean_K"]
        steps = [joint["step_ref_yr"], joint["step_run_yr"], quarter["step_run_yr"]]
        first_order = (steps[2] - steps[3]) / (steps[1] - steps[2])
        for (value, text) in (
            (rate(joint) / rate(control), "1.89"),
            (per_step(joint) / per_step(control), "1.24"),
            (rate(joint) / rate(control_cut), "2.72"),
            (per_step(joint) / per_step(control_cut), "1.58"),
            (rate(early) / rate(control_cut), "0.97"),
            (per_step(early) / per_step(control_cut), "1.00"),
            (second_to_first, "0.52"),
            (first_order, "0.47"),
            (abs(joint["dT_mean_K"]) * first_order, "0.141"),
            (abs(joint["dT_mean_K"]) * steps[1] / (steps[1] - steps[2]), "0.59"),
        )
            @test isapprox(value, parse(Float64, text); atol=5.0e-3)
            @test occursin(text, page)
        end
        # Steps of the control run with half the step after the end of the cut comparison
        covered = [c["duration_kyr"] for c in (control, control_cut)]
        steps_run = [c["step_run_yr"] for c in (control, control_cut)]
        late = (covered[1] * steps_run[1] - covered[2] * steps_run[2]) / -(covered...)
        @test isapprox(late, 158.0; atol=3.0) && occursin("a mean of 158 yr", page)
        rows = (control_cut, early, joint, quarter)
        for (c, texts) in zip(
            rows,
            (
                ("1988 and 992 yr", "0.277 K", "0.00192 K/kyr", "0.00193 K/kyr²"),
                ("1942 and 968 yr", "0.270 K", "0.00187 K/kyr", "0.00192 K/kyr²"),
                ("3321 and 1613 yr", "0.302 K", "0.00521 K/kyr", "0.00305 K/kyr²"),
                ("1613 and 818 yr", "0.156 K", "0.00269 K/kyr", "0.00338 K/kyr²"),
            ),
        )
            @test occursin(join(texts, " | "), page)
            number(k) = parse(Float64, first(split(texts[k])))
            @test isapprox(abs(c["dT_mean_K"]), number(2); atol=6.0e-4)
            @test isapprox(rate(c), number(3); atol=6.0e-6)
            @test isapprox(per_step(c), number(4); atol=6.0e-6)
        end

        limits = record["limits"]
        failed = Dict(r["id"] => r["failed_joint_solves"] for r in record["run"])
        with_joint = filter(
            id -> !startswith(id, "control") && id != "no_spread_starts", keys(failed)
        )
        @test length(with_joint) == 9
        @test count(id -> failed[id] > limits["failed_joint_solves"], with_joint) == 4
        @test rate(joint) / rate(control) > limits["rate_ratio"]
        gap = abs(quarter["dT_mean_K"]) - abs(joint["dT_mean_K"]) * first_order
        @test isapprox(gap, 0.015; atol=5.0e-4) && occursin("0.015 K larger", page)
        near = pair("solution_3", "solution_4")
        @test isapprox(abs(near["dT_mean_K"]), 0.035; atol=5.0e-4)
        @test isapprox([near["step_ref_yr"], near["step_run_yr"]], [2827, 2824]; atol=1.0)
        @test occursin("2827 and 2824 yr, and still differ by 0.035 K", page)
        start = [pair("joint_full", "solution_$k") for k in 1:4]
        among = [pair("solution_$a", "solution_$b") for a in 1:3 for b in (a + 1):4]
        spread(cs, key) = maximum(abs(c[key]) for c in cs)
        @test isapprox(spread(start, "dT_mean_K"), 0.139; atol=6.0e-4)
        @test spread(start, "dT_mean_K") < limits["solutions_dT_mean_K"]
        @test spread(start, "dphi_mean") < limits["solutions_dphi_mean"]
        @test spread([start; joint], "dT_peak_K") < limits["dT_peak_K"]
        @test isapprox(spread(among, "dT_mean_K"), 0.036; atol=6.0e-4)
    end
end
