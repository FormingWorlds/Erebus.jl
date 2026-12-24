# Compare 2 runs over their common time, for example with different time steps, from their
# telemetry files with 1 row for each time step.
#
#   julia scripts/compare_time_steps.jl <reference run>.csv <other run>.csv [end time in Ma]

module TimeStepComparison

const COLUMNS = (:time_Ma, :dt_yr, :T_peak, :T_mean, :phi_mean)

"""
    read_run(path) -> NamedTuple

Read the columns that [`compare_runs`](@ref) needs from a `telemetry.csv` with one row for
each time step.

# Arguments
- `path`: path of the file

# Returns
- Vectors `time_Ma` [Ma], `dt_yr` [yr], `T_peak` [K], `T_mean` [K] and `phi_mean` [-]

# Throws
- `ArgumentError`: a column is missing, the file has no row, the times do not increase, or
  a row is missing between 2 times, so that a step does not start at the end of the one before
"""
function read_run(path::AbstractString)
    lines = filter(!isempty, readlines(path))
    isempty(lines) && throw(ArgumentError("$path is empty"))
    header = split(lines[1], ',')
    idx = map(COLUMNS) do name
        i = findfirst(==(string(name)), header)
        i === nothing && throw(ArgumentError("$path has no column $name"))
        return i
    end
    rows = [split(line, ',') for line in lines[2:end]]
    isempty(rows) && throw(ArgumentError("$path has no row"))
    run = NamedTuple{COLUMNS}(map(i -> [parse(Float64, r[i]) for r in rows], idx))
    all(>(0), diff(run.time_Ma)) || throw(ArgumentError("times in $path do not increase"))
    gap = abs.(diff(run.time_Ma) .* 1.0e6 .- run.dt_yr[2:end])
    all(gap .<= 1.0e-3 .* run.dt_yr[2:end] .+ 1.0e-3) ||
        throw(ArgumentError("$path does not hold every time step"))
    return run
end

"""
    value_at(run, name, t) -> Float64

Value of the column `name` at the time `t` [Ma], linear between 2 rows.

# Arguments
- `run`: run from [`read_run`](@ref)
- `name`: name of the column
- `t`: time between the first and the last row [Ma]

# Returns
- The value in the unit of the column

# Throws
- `DomainError`: `t` is outside the rows of the run
"""
function value_at(run, name::Symbol, t::Real)
    time, y = run.time_Ma, getproperty(run, name)
    time[1] <= t <= time[end] || throw(DomainError(t, "outside the times of the run"))
    i = clamp(searchsortedfirst(time, t), 2, max(2, length(time)))
    length(time) == 1 && return y[1]
    w = (t - time[i - 1]) / (time[i] - time[i - 1])
    return (1 - w) * y[i - 1] + w * y[i]
end

"""
    start_time(run) -> Float64

Start of the first step of a run [Ma].
"""
start_time(run) = run.time_Ma[1] - run.dt_yr[1] / 1.0e6

"""
    mean_step(run, t_start, t_end) -> Float64

Mean time step [yr] from `t_start` to `t_end`. Each step counts with the time that it covers
between these 2 times, so a step across `t_start` or `t_end` counts with a part of its length.

# Arguments
- `run`: run from [`read_run`](@ref)
- `t_start`, `t_end`: limits of the comparison [Ma]

# Returns
- Mean time step [yr]
"""
function mean_step(run, t_start::Real, t_end::Real)
    start = run.time_Ma .- run.dt_yr ./ 1.0e6
    covered = max.(min.(run.time_Ma, t_end) .- max.(start, t_start), 0.0)
    return sum(covered .* run.dt_yr) / sum(covered)
end

"""
    compare_runs(ref, run; t_end=Inf) -> NamedTuple

Differences `run - ref` over the common time of 2 runs, at the times of `run`. The values of
`ref` are interpolated between its steps.

# Arguments
- `ref`, `run`: runs from [`read_run`](@ref); for the effect of the time step `ref` is the run
  with the longer step
- `t_end`: largest time of the comparison [Ma]; the shorter run can end it earlier

# Returns
- `duration_kyr`: common time, from the later one of the 2 starts [kyr]
- `step_ref_yr`, `step_run_yr`: mean time steps from [`mean_step`](@ref) [yr]
- `dT_mean_K`, `dT_peak_K`, `dphi_mean`: difference with the largest size
- `rate`: size of `dT_mean_K` per time [K/kyr]
- `rate_per_step`: `rate` per difference of the mean steps [K/kyr²]; without a meaning for
  runs with the same mean step

# Throws
- `ArgumentError`: the runs have no common time
"""
function compare_runs(ref, run; t_end::Real=Inf)
    t0 = max(start_time(ref), start_time(run))
    t1 = min(ref.time_Ma[end], run.time_Ma[end], t_end)
    times = filter(t -> max(t0, ref.time_Ma[1]) <= t <= t1, run.time_Ma)
    isempty(times) && throw(ArgumentError("the runs have no common time"))
    function largest(name)
        d = [value_at(run, name, t) - value_at(ref, name, t) for t in times]
        return d[argmax(abs.(d))]
    end
    duration = (t1 - t0) * 1.0e3
    step_ref, step_run = mean_step(ref, t0, t1), mean_step(run, t0, t1)
    dT_mean = largest(:T_mean)
    rate = abs(dT_mean) / duration
    return (;
        duration_kyr=duration,
        step_ref_yr=step_ref,
        step_run_yr=step_run,
        dT_mean_K=dT_mean,
        dT_peak_K=largest(:T_peak),
        dphi_mean=largest(:phi_mean),
        rate,
        rate_per_step=rate / (step_ref - step_run) * 1.0e3,
    )
end

end

if abspath(PROGRAM_FILE) == @__FILE__
    2 <= length(ARGS) <= 3 || error(
        "usage: compare_time_steps.jl <reference run>.csv <other run>.csv [end time in Ma]",
    )
    runs = TimeStepComparison.read_run.(ARGS[1:2])
    t_end = length(ARGS) == 3 ? parse(Float64, ARGS[3]) : Inf
    for (name, value) in pairs(TimeStepComparison.compare_runs(runs...; t_end))
        println(rpad(name, 14), " = ", value)
    end
end
