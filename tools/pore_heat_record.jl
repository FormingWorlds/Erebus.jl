"""
    sphere_input_digest(root)

# Arguments
- `root`: Repository directory with the base configuration and benchmark sources.

# Returns
SHA-256 of the parsed configuration, thermal constants and reacting sphere routines.

# Throws
An input or parse error for missing files or invalid TOML.
`ArgumentError` for missing, repeated or invalid sphere definitions.
"""
function sphere_input_digest(root)
    base = TOML.parsefile(joinpath(root, "configs", "hydrothermal_reaction_on_32.toml"))
    ice = read(joinpath(root, "benchmarks", "validation_ice_melting.jl"), String)
    model = read(joinpath(root, "benchmarks", "validation_pore_heat.jl"), String)
    # Julia attaches a docstring to its definition with a Core.@doc macro call.
    without_doc(x) =
        if Meta.isexpr(x, :macrocall) && x.args[1] == GlobalRef(Core, Symbol("@doc"))
            x.args[end]
        else
            x
        end
    # Macro calls keep a source location even after remove_linenums!.
    function strip_locations!(expr)
        if expr.head == :macrocall
            expr.args[2] = LineNumberNode(0, :none)
        end
        for arg in expr.args
            arg isa Expr && strip_locations!(arg)
        end
        return expr
    end

    inputs = String[]
    for (text, names) in (
        (ice, ("YEAR_S", "ICE_HEAT")),
        (
            model,
            (
                "ROCK_HEAT_CAPACITY",
                "REACTION_METAL",
                "REACTION_HEAT",
                "decay_heat",
                "_melting_range",
                "reacting_porosity",
                "reacting_sphere_1d",
                "reacting_sphere_config",
                "reacting_sphere_2d",
            ),
        ),
    )
        tree = Meta.parseall(text)
        tree = [without_doc(x) for x in tree.args if x isa Expr]
        length(tree) == 1 && Meta.isexpr(only(tree), :module) ||
            throw(ArgumentError("Expected one benchmark module"))
        definitions = Dict{Symbol,Vector{Expr}}()
        for item in only(tree).args[end].args
            expr = without_doc(item)
            expr isa Expr || continue
            # Inspect the signature but hash the full definition, including macros.
            body = expr
            while Meta.isexpr(body, :macrocall) && length(body.args) >= 3
                body = body.args[end]
            end
            body = Meta.isexpr(body, :const) ? body.args[1] : body
            body isa Expr && body.head in (:function, :(=)) || continue
            lhs = body.args[1]
            while Meta.isexpr(lhs, :where) || Meta.isexpr(lhs, :(::))
                lhs = lhs.args[1]
            end
            name = Meta.isexpr(lhs, :call) ? lhs.args[1] : lhs
            name isa Symbol || continue
            push!(get!(definitions, name, Expr[]), expr)
        end
        for name in names
            matches = get(definitions, Symbol(name), Expr[])
            length(matches) == (name == "_melting_range" ? 2 : 1) ||
                throw(ArgumentError("Unexpected number of definitions for $name"))
            for expr in matches
                # Julia can print the last index as either end or var"end".
                printed = string(strip_locations!(Base.remove_linenums!(expr)))
                push!(inputs, replace(printed, "var\"end\"" => "end"))
            end
        end
    end
    return bytes2hex(sha256(_canonical_field_repr((base, inputs))))
end

"""
    sphere_archive_digest(data)

# Arguments
- `data`: Sphere record with grid measurements and run identifiers.

# Returns
SHA-256 of the run inputs, provenance and measured values, independent of the page text.

# Throws
`KeyError` for missing run or measurement fields.
"""
function sphere_archive_digest(data)
    meta = data["metadata"]
    source = (
        meta["src_commit"],
        meta["timestamp_utc"],
        meta["julia_version"],
        meta["config_sha256"],
    )
    rows = [(m["id"], m["nx"], m["age_Myr"], m["value"]) for m in data["metrics"]]
    return bytes2hex(sha256(_canonical_field_repr((source, data["config"], rows))))
end

"""
    valid_sphere_row(row, programs)

# Arguments
- `row`: External calculation with the front radius in km and a dimensionless fraction.
- `programs`: Names of the archived executables.

# Returns
Whether the row gives a known executable, 11 finite arguments and physical results.

# Throws
No exception for malformed TOML values.
"""
function valid_sphere_row(row, programs)
    row isa AbstractDict && get(row, "program", "") in programs || return false
    args = get(row, "args", nothing)
    args isa String || return false
    fields = split(args)
    length(fields) == 11 || return false
    for field in fields
        x = tryparse(Float64, field)
        isnothing(x) && return false
        isfinite(x) || return false
    end
    for (key, upper) in (("front_km", 50), ("share", 1))
        x = get(row, key, nothing)
        x isa Real && !(x isa Bool) && 0 <= x <= upper || return false
    end
    return true
end

"""
    pore_heat_record_errors(data; root)

# Arguments
- `data`: Sphere record after the common schema checks, with ages in Myr.
- `root`: Repository directory with the benchmark inputs.

# Returns
A list of departures from the archived measurements, inputs and comparison rules.

# Throws
An input or parse error for missing model files or invalid configuration data.
"""
function pore_heat_record_errors(data; root=joinpath(@__DIR__, ".."))
    meta, cfg, metrics = data["metadata"], data["config"], data["metrics"]
    errors = String[]
    input_digest = try
        sphere_input_digest(root)
    catch err
        err isa ArgumentError || rethrow()
        return [sprint(showerror, err)]
    end
    meta["config_sha256"] == input_digest ||
        push!(errors, "The sphere inputs differ from the record")
    get(meta, "page", "") == "validation/pore_heat.md" ||
        push!(errors, "Expected the pore heat page")

    fractions(v, n) =
        v isa Vector &&
        length(v) == n &&
        all(x -> x isa Real && !(x isa Bool) && 0 <= x <= 1, v)
    if cfg["shells"] != [60, 120, 240, 480, 960, 1920] ||
        cfg["nodes"] != [33, 65, 129] ||
        !isequal(cfg["start_Myr"], 2.5) ||
        !isequal(cfg["duration_Myr"], 2.0) ||
        !isequal(cfg["late_Myr"], 9.0) ||
        !fractions(cfg["late_shares"], 6)
        push!(errors, "Invalid sphere grids, ages or fractions")
    end
    fractions(cfg["coarser_shares"], 5) ||
        push!(errors, "Invalid sphere field coarser_shares")
    cfg["pore_properties"] == "temperature" ||
        push!(errors, "Invalid sphere field pore_properties")
    for key in ("archive", "c_source")
        name = cfg[key]
        name isa String && !isempty(strip(name)) ||
            push!(errors, "Invalid sphere field $key")
    end
    commands = cfg["commands"]
    commands isa Vector && length(commands) == 3 && all(x -> x isa String, commands) ||
        push!(errors, "Expected three sphere commands")
    digest(x) = x isa String && occursin(r"\A[0-9a-f]{64}\z", x)
    digest(cfg["c_sha256"]) || push!(errors, "Invalid C source digest")
    programs = ("f2000", "f8000", "f8000t")
    for (key, kind, names) in (
        ("driver_sha256", "driver", ("n1d/n1d.jl", "n129/n129.jl")),
        ("binaries", "binary", programs),
    )
        hashes = cfg[key]
        if !(
            hashes isa AbstractDict &&
            length(hashes) == length(names) &&
            all(name -> digest(get(hashes, name, nothing)), names)
        )
            push!(errors, "Invalid $kind digest")
        end
    end
    rows = cfg["external"]
    rows isa Vector &&
    length(rows) == 16 &&
    all(r -> valid_sphere_row(r, programs), rows) ||
        push!(errors, "Invalid external measurements or arguments")

    ids = ["shells_1920", "nodes_33", "nodes_65", "nodes_129"]
    [m["id"] for m in metrics] == ids || return [errors; "Expected the four sphere grids"]
    for (m, n) in zip(metrics, (0, 33, 65, 129))
        age = get(m, "age_Myr", nothing)
        age_ok = age isa Real && (iszero(n) ? isequal(age, 4.5) : 4.5 < age <= 4.505)
        limit = iszero(n) ? 0.002 : 0.02
        if m["case"] != "reacting_sphere" ||
            m["nx"] != n ||
            m["units"] != "dimensionless" ||
            m["comparison"] != "isapprox" ||
            !isequal(m["reference"], 0.713) ||
            !isequal(m["atol"], limit) ||
            m["rtol"] isa Bool ||
            !iszero(m["rtol"]) ||
            !age_ok
            push!(errors, "Invalid grid, age or comparison for $(m["id"])")
        end
    end
    # Compare sphere_archive_digest with the measurements and inputs of the same run.
    expected = "e04f45dc815f4364c908fb3018939929d49ddc4ba2baeac0e9feceb9ea72e449"
    if isempty(errors) && sphere_archive_digest(data) != expected
        push!(errors, "The sphere record differs from the archived measurements")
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
        "The base configuration, heat inputs and sphere routines have SHA-256 `$(meta["config_sha256"])`.",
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
            "The commands for 4.1 Myr appear in `jobs.txt` and `jobs3.txt`.",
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
