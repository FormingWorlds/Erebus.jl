"""
    pore_heat_record_errors(data)

# Arguments
- `data`: Sphere record after the common schema checks, with ages in Myr.

# Returns
A list of departures from the grid sequence, time interval and comparison rules.

# Throws
An input error if the model or base configuration cannot be read.
"""
function pore_heat_record_errors(data)
    meta, metrics = data["metadata"], data["metrics"]
    errors = String[]
    root = joinpath(@__DIR__, "..")
    base = read(joinpath(root, "configs", "hydrothermal_reaction_on_32.toml"))
    model = read(joinpath(root, "benchmarks", "validation_pore_heat.jl"))
    meta["config_sha256"] == bytes2hex(sha256([base; model])) ||
        push!(errors, "The base configuration or the reacting sphere model differs")
    get(meta, "page", "") == "validation/pore_heat.md" ||
        push!(errors, "Expected the pore heat page")

    # The archive pairs every measurement with one grid, age and command.
    # Check the data before export, when the page need not match yet.
    archive = sprint(io -> TOML.print(io, data; sorted=true))
    expected = "799dfe1622e5f2b04f2c2c640b9db41ab6b2f2702816ed41ea730f58d9264dbf"
    bytes2hex(sha256(archive)) == expected ||
        push!(errors, "The sphere record differs from the archived measurements")

    ids = ["shells_1920", "nodes_33", "nodes_65", "nodes_129"]
    [m["id"] for m in metrics] == ids || return [errors; "Expected the four sphere grids"]
    # nx = 0 denotes the shell model. A 2-D run can exceed the end time by one step.
    for (m, n) in zip(metrics, (0, 33, 65, 129))
        age = get(m, "age_Myr", nothing)
        limit, latest = iszero(n) ? (0.002, 4.5) : (0.02, 4.505)
        if m["case"] != "reacting_sphere" ||
            m["nx"] != n ||
            m["units"] != "dimensionless" ||
            m["comparison"] != "isapprox" ||
            !isequal(m["reference"], 0.713) ||
            !isequal(m["atol"], limit) ||
            !iszero(m["rtol"]) ||
            !(age isa Real && 4.5 <= age <= latest)
            push!(errors, "Invalid grid, age or comparison for $(m["id"])")
        end
    end
    return errors
end

"""
    render_pore_heat_record(data)

# Arguments
- `data`: Validated sphere record with dimensionless fractions and ages in Myr.

# Returns
The Markdown tables of shell, marker and external measurements.

# Throws
`KeyError` for a missing field.
"""
function render_pore_heat_record(data)
    meta, cfg, metrics = data["metadata"], data["config"], data["metrics"]
    lines = [
        "```@raw html",
        "<!-- VALIDATION_RECORD_START: pore_heat -->",
        "```",
        "",
        "**1-D model and Erebus** in `benchmarks/records/pore_heat.toml`.",
        "The runs use Julia $(meta["julia_version"]) and source `$(meta["src_commit"])`.",
        "The last run ends at `$(meta["timestamp_utc"])`.",
        "The base configuration followed by the Julia benchmark file has SHA-256 `$(meta["config_sha256"])`.",
        "The archive scripts run outside the repository.",
        "",
        "```sh",
        cfg["commands"]...,
        "```",
        "",
        "**1-D model** with equal radial steps.",
        "",
        "| Shells | Width (km) | Shell volume fraction | Hydrated fraction at 4.5 Myr | Hydrated fraction at 9 Myr |",
        "| ---: | ---: | ---: | ---: | ---: |",
    ]
    radius_km, front_km, width_km = 50, 44.66, 140
    r = front_km / radius_km
    shares = [cfg["coarser_shares"]; first(metrics)["value"]]
    for (n, x, late) in zip(cfg["shells"], shares, cfg["late_shares"])
        volume = r^3 - (r - 1/n)^3
        push!(
            lines,
            @sprintf("| %d | %.5f | %.6f | %.5f | %.5f |", n, radius_km/n, volume, x, late)
        )
    end
    append!(
        lines,
        [
            "",
            "**Erebus** with the spherical volume and flow options.",
            "",
            "| Nodes per side | Spacing (km) | Age (Myr) | Hydrated fraction | Deficit | Result |",
            "| ---: | ---: | ---: | ---: | ---: | :--- |",
        ],
    )
    for m in metrics[2:end]
        n, x = m["nx"], m["value"]
        push!(
            lines,
            @sprintf(
                "| %d | %.5f | %s | %.5f | %.5f | %s |",
                n,
                width_km/(n-1),
                string(m["age_Myr"]),
                x,
                m["reference"]-x,
                m["status"]
            )
        )
    end
    append!(
        lines,
        [
            "",
            "**C implementation** in the external archive `$(cfg["archive"])`.",
            "The archived source `$(cfg["c_source"])` has SHA-256 `$(cfg["c_sha256"])`.",
            "The runs at 4.1 Myr use `jobs.txt` and `jobs3.txt` with output in `results.txt`.",
            "The 4.5 Myr and 9 Myr results come from `mine_1920_orig.txt` and `sens.txt`.",
            "",
            "| Program | Shells | Age (Myr) | Time step factor | Reaction substep factor | Front (km) | Hydrated fraction |",
            "| :--- | ---: | ---: | ---: | ---: | ---: | ---: |",
        ],
    )
    for row in cfg["external"]
        shells, _, _, duration, _, substep, step, _, _, start, _ = split(row["args"])
        age = parse(Float64, start) + parse(Float64, duration)
        push!(
            lines,
            @sprintf(
                "| %s | %s | %.1f | %s | %s | %.2f | %.4f |",
                row["program"],
                shells,
                age,
                step,
                substep,
                row["front_km"],
                row["share"]
            )
        )
    end
    append!(lines, ["", "```@raw html", "<!-- VALIDATION_RECORD_END: pore_heat -->", "```"])
    return join(lines, "\n")
end
