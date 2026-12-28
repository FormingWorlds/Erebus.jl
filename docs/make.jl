using Pkg
Pkg.develop(PackageSpec(; path=joinpath(@__DIR__, "..")))

using Documenter
using Erebus

DocMeta.setdocmeta!(Erebus, :DocTestSetup, :(using Erebus); recursive=true)

makedocs(;
    modules=[Erebus],
    authors="Tim Lichtenberg and Forming Worlds Lab contributors",
    sitename="Erebus.jl",
    format=Documenter.HTML(;
        prettyurls=get(ENV, "CI", nothing) == "true",
        canonical="https://erebus-code.org/stable/",
        edit_link="main",
        size_threshold_warn=800 * 1024,
        size_threshold=1400 * 1024,
        search_size_threshold_warn=1800 * 1024,
        assets=["assets/favicon.ico", "assets/fwl.css", "assets/validation_theme.css"],
    ),
    pages=[
        "Home" => "index.md",
        "Tutorials" => [
            "Quickstart" => "tutorials/quickstart.md",
            "2D Hydrothermal Circulation" => "tutorials/hydrothermal_circulation.md",
            "Planetesimal Differentiation" => "tutorials/planetesimal_differentiation.md",
            "Iron, FeS and the First Core" => "tutorials/core_and_iron_content.md",
            "Growth to Lunar Mass" => "tutorials/growth_to_lunar_mass.md",
        ],
        "How-To Guides" => [
            "Installation" => "howto/installation.md",
            "Configuration (.toml)" => "howto/configuration.md",
            "Running Simulations" => "howto/running.md",
            "High-Resolution Cluster Runs" => "howto/high_resolution_cluster_runs.md",
            "Distributed Simulations (MPI)" => "howto/distributed_simulations.md",
            "Parameter Exploration" => "howto/parameter_exploration.md",
            "Outputs & Checkpoints" => "howto/outputs.md",
        ],
        "Explanations" => [
            "Foundations & Numerics" => [
                "Model Overview" => "explanations/model_overview.md",
                "Governing Equations" => "explanations/governing_equations.md",
                "Discretization & Numerics" => "explanations/discretization_numerics.md",
                "Linear System Solvers" => "explanations/linear_solvers.md",
                "Nonlinear Iterations & Timesteps" => "explanations/nonlinear_iterations.md",
                "Boundary Conditions & Limits" => "explanations/boundary_conditions_and_limits.md",
            ],
            "Interior Mechanics & Melting" => [
                "Porosity: Cold Pressing & Hot Sintering" => "explanations/porosity_sintering.md",
                "Ice, Hydration & Hydrothermal Flow" => "explanations/hydration_and_hydrothermal.md",
                "Boiling of Pore Water" => "explanations/pore_water_boiling.md",
                "Silicate Melting & Soft Turbulence" => "explanations/rock_melting.md",
                "Magma Ascent & Matrix Compaction" => "explanations/magma_compaction.md",
                "Iron Core Formation & Metal Segregation" => "explanations/core_formation.md",
            ],
            "Volatiles & Atmosphere" => [
                "Redox, Partitioning & Mineralogy" => "explanations/redox_partitioning_mineralogy.md",
                "Volatile Solubility & Cold Venting" => "explanations/degassing_and_venting.md",
                "Atmospheres, Degassing & Escape" => "explanations/atmospheric_coupling_and_escape.md",
                "Protoplanetary Disk Evolution" => "explanations/disk_temperature_evolution.md",
            ],
            "Accretion & Domain Growth" => [
                "Planetesimal Accretion Mechanics" => "explanations/accretion_mechanics.md",
                "Telescoping Domain Dynamics" => "explanations/telescoping_domain.md",
            ],
        ],
        "Validation" => [
            "Overview" => "validation/index.md",
            "Continuum & Spherical Operators" => [
                "Spherical Heat Conduction" => "validation/thermal_conduction.md",
                "Spherical Darcy Flow" => "validation/spherical_darcy_flow.md",
                "Spherical Compaction" => "validation/spherical_compaction.md",
                "Spherical Pressure Diffusion" => "validation/spherical_pressure_diffusion.md",
                "Vents of a Drained Sphere" => "validation/drained_sphere.md",
                "Spherical Momentum" => "validation/spherical_momentum.md",
                "Yielding and Fracture Solve" => "validation/yield_fracture_solve.md",
            ],
            "Coupled Planetesimal Physics" => [
                "Porous Shell" => "validation/porous_shell.md",
                "Melting Shell" => "validation/melting_shell.md",
                "Magma Ocean Conductivity" => "validation/magma_ocean_conductivity.md",
                "Rock With Metal" => "validation/rock_with_metal.md",
                "Iron and FeS in the Rock" => "validation/rock_mix.md",
                "Core Formation" => "validation/core_formation.md",
                "Ice and Water in the Pores" => "validation/pore_heat.md",
                "Ice, Hydration & Dehydration" => "validation/ice_hydration.md",
                "Hydrothermal Convection & Spherical Cell Flow" => "validation/hydrothermal_flow.md",
                "Volatile Transport, Partitioning & Escape" => "validation/volatile_transport.md",
                "Progressive Accretion & Domain Telescoping" => "validation/accretion_telescoping.md",
                "Aqueous Geochemistry & Stable Isotopes" => "validation/aqueous_isotopes.md",
            ],
            "Cross-Code & Literature Suites" => [
                "Cross-Code Verification (i2elvis_planet)" => "validation/i2elvis_crosscode.md",
                "3-D Spherical Geometry & Porous Melting Regimes" => "validation/sphere_l16_3d.md",
            ],
        ],
        "Reference" => [
            "Configuration Schema" => "reference/config_schema.md",
            "Symbols & Abbreviations" => "reference/symbols.md",
            "API Reference" => [
                "Overview & Index" => "reference/api.md",
                "Configuration & State" => "reference/api_config_state.md",
                "Simulation Loop & Steps" => "reference/api_simulation.md",
                "Physics & Chemistry" => "reference/api_physics.md",
                "Numerics & Solvers" => "reference/api_numerics.md",
            ],
            "Bibliography" => "reference/bibliography.md",
        ],
        "Community" => [
            "Contributing" => "community/contributing.md",
            "Acknowledgements" => "community/acknowledgements.md",
        ],
    ],
)

if get(ENV, "CI", nothing) == "true"
    deploydocs(;
        repo="github.com/FormingWorlds/Erebus.jl.git",
        cname="erebus-code.org",
        devbranch="main",
        push_preview=false,
        versions=["stable" => "dev", "dev" => "dev"],
    )
end
