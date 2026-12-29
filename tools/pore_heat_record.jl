"""
    pore_heat_record_errors(data)

# Arguments
- `data`: Sphere record after the common schema checks, with ages in Myr.

# Returns
A list of departures from the grid sequence, time interval and comparison rules.

# Throws
An input error if the base configuration cannot be read.
"""
function pore_heat_record_errors(data)
    meta, cfg, metrics = data["metadata"], data["config"], data["metrics"]
    errors = String[]
    file = joinpath(@__DIR__, "..", "configs", "hydrothermal_reaction_on_32.toml")
    meta["config_sha256"] == bytes2hex(sha256(read(file))) ||
        push!(errors, "The base configuration of the reacting sphere differs")
    get(meta, "page", "") == "validation/pore_heat.md" ||
        push!(errors, "Expected the pore heat page")
    if cfg["shells"] != [60, 120, 240, 480, 960, 1920] ||
        cfg["nodes"] != [33, 65, 129] ||
        cfg["pore_properties"] != "temperature" ||
        !isequal(cfg["start_Myr"], 2.5) ||
        !isequal(cfg["duration_Myr"], 2.0)
        push!(errors, "Expected the reacting sphere grids from 2.5 to 4.5 Myr")
    end
    shares = cfg["coarser_shares"]
    if !(
        shares isa Vector &&
        length(shares) == 5 &&
        all(x -> x isa Real && 0.0 < x < 0.711, shares)
    )
        push!(errors, "Expected a deficit on the five coarser shell grids")
    end
    if !(
        cfg["commands"] isa Vector &&
        length(cfg["commands"]) == 3 &&
        all(x -> x isa String && !isempty(strip(x)), cfg["commands"])
    )
        push!(errors, "Expected the three archive commands")
    end
    if cfg["c_source"] != "front_N8000.c" ||
        !occursin(r"^[0-9a-f]{64}$", string(cfg["c_sha256"]))
        push!(errors, "Expected the C source name and SHA-256 digest")
    end
    external = cfg["external"]
    if !(external isa Vector && length(external) == 14)
        push!(errors, "Expected the 14 external measurements at 4.1 Myr")
    else
        for row in external
            if !(
                row isa AbstractDict &&
                get(row, "args", nothing) isa String &&
                length(split(row["args"])) == 11 &&
                get(row, "share", nothing) isa Real &&
                0.0 < row["share"] < 1.0 &&
                get(row, "front_km", nothing) isa Real &&
                0.0 < row["front_km"] < 50.0
            )
                push!(errors, "Invalid external measurement")
            end
        end
    end
    ids = ["shells_1920", "nodes_33", "nodes_65", "nodes_129"]
    [m["id"] for m in metrics] == ids || return [errors; "Expected the four sphere grids"]
    for (m, n) in zip(metrics, (0, 33, 65, 129))
        age = get(m, "age_Myr", nothing)
        limit = iszero(n) ? 0.002 : 0.02
        if m["case"] != "reacting_sphere" ||
            m["nx"] != n ||
            m["units"] != "dimensionless" ||
            m["comparison"] != "isapprox" ||
            !isequal(m["reference"], 0.713) ||
            !isequal(m["atol"], limit) ||
            !iszero(m["rtol"]) ||
            !(age isa Real && 4.5 <= age <= (iszero(n) ? 4.5 : 4.505))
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
        "**Erebus measurements** from `benchmarks/records/pore_heat.toml`.",
        "The runs use Julia $(meta["julia_version"]) and source `$(meta["src_commit"])`.",
        "The last run ends at `$(meta["timestamp_utc"])`.",
        "The base configuration has SHA-256 `$(meta["config_sha256"])`.",
        "The archive uses the following commands outside the repository.",
        "",
        "```sh",
        cfg["commands"]...,
        "```",
        "",
        "| Shells | Width (km) | Fraction in one shell | Age (Myr) | Hydrated fraction |",
        "| ---: | ---: | ---: | ---: | ---: |",
    ]
    fine = first(metrics)
    for (n, x) in zip(cfg["shells"], [cfg["coarser_shares"]; fine["value"]])
        r = 44.66 / 50
        volume = r^3 - (r - 1/n)^3
        push!(
            lines,
            @sprintf(
                "| %d | %.5f | %.6f | %.1f | %.5f |", n, 50/n, volume, fine["age_Myr"], x
            )
        )
    end
    append!(
        lines,
        [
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
                140/(n-1),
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
            "**External measurements** at 4.1 Myr with `$(cfg["c_source"])`, SHA-256 `$(cfg["c_sha256"])`.",
            "The last argument gives the output interval in Myr.",
            "",
            "| Shells | Time step factor | Reaction substep factor | Front (km) | Hydrated fraction | Output interval (Myr) |",
            "| ---: | ---: | ---: | ---: | ---: | ---: |",
        ],
    )
    for row in cfg["external"]
        args = split(row["args"])
        push!(
            lines,
            @sprintf(
                "| %s | %s | %s | %.2f | %.4f | %s |",
                args[1],
                args[7],
                args[6],
                row["front_km"],
                row["share"],
                args[11]
            )
        )
    end
    append!(lines, ["", "```@raw html", "<!-- VALIDATION_RECORD_END: pore_heat -->", "```"])
    return join(lines, "\n")
end
