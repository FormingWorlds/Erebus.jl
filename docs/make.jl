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
        canonical="https://formingworlds.github.io/Erebus.jl/stable/",
        edit_link="main",
        size_threshold_warn=800 * 1024,
        size_threshold=1400 * 1024,
        search_size_threshold_warn=1600 * 1024,
        assets=["assets/fwl.css", "assets/validation_theme.css"],
    ),
    pages=[
        "Home" => "index.md",
        "Tutorials" => [
            "Quickstart" => "tutorials/quickstart.md",
            "2D Hydrothermal Circulation" => "tutorials/hydrothermal_circulation.md",
            "Planetesimal Differentiation" => "tutorials/planetesimal_differentiation.md",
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
                "Spherical Momentum" => "validation/spherical_momentum.md",
            ],
            "Coupled Planetesimal Physics" => [
                "Porous Shell" => "validation/porous_shell.md",
                "Melting Shell" => "validation/melting_shell.md",
                "Magma Ocean Conductivity" => "validation/magma_ocean_conductivity.md",
                "Core Formation" => "validation/core_formation.md",
                "Ice, Hydration & Dehydration" => "validation/ice_hydration.md",
                "Hydrothermal Convection & Spherical Cell Flow" => "validation/hydrothermal_flow.md",
                "Volatile Transport, Partitioning & Escape" => "validation/volatile_transport.md",
                "Progressive Accretion & Domain Telescoping" => "validation/accretion_telescoping.md",
            ],
            "Cross-Code & Literature Suites" => [
                "Cross-Code Verification (i2elvis_planet)" => "validation/i2elvis_crosscode.md",
                "3-D Spherical Geometry & Porous Melting Regimes" => "validation/sphere_l16_3d.md",
            ],
        ],
        "Reference" => [
            "Configuration Schema" => "reference/config_schema.md",
            "API Reference" => "reference/api.md",
            "Symbols & Abbreviations" => "reference/symbols.md",
            "Physics Function Reference" => [
                "Overview" => "reference/benchmarks/index.md",
                "1D Terzaghi Consolidation" => "reference/benchmarks/terzaghi_consolidation.md",
                "Thermal Conduction & Geometry" => "reference/benchmarks/thermal_conduction.md",
                "Permeability & Hydrofracture" => "reference/benchmarks/permeability.md",
                "Radionuclide Decay" => "reference/benchmarks/radionuclides.md",
                "Fluid Viscosity & Phase Changes" => "reference/benchmarks/fluid_viscosity.md",
                "Surface Radiation & Disk Evolution" => "reference/benchmarks/disk_radiation.md",
                "Hydrothermal Reactions" => "reference/benchmarks/hydrothermal_reactions.md",
                "Silicate Rock Melting" => "reference/benchmarks/rock_melting.md",
                "Cold Surface Venting" => "reference/benchmarks/cold_surface_venting.md",
                "Cold Lid Hydrofracture & Ice Sealing" => "reference/benchmarks/hydrofracture_venting.md",
                "Dehydration-Darcy Coupling & Venting" => "reference/benchmarks/dehydration_darcy_coupling.md",
                "H-C-N-S Volatile Solubility & Speciation" => "reference/benchmarks/hcns_solubility.md",
                "Volatile Retention Floors & Vent Drainage" => "reference/benchmarks/volatile_retention.md",
                "Redox Buffers & Electron Accounting" => "reference/benchmarks/redox_buffers.md",
                "Jeans Kinetic Atmospheric Escape" => "reference/benchmarks/jeans_escape.md",
                "Iron Core Formation" => "reference/benchmarks/core_formation.md",
                "Core Geochemistry & Volatiles" => "reference/benchmarks/core_geochemistry.md",
                "Normative Accessory Minerals" => "reference/benchmarks/mineral_assemblages.md",
                "Hydrothermal Subgrid Convection" => "reference/benchmarks/hydrothermal_convection.md",
                "Planetesimal Accretion & Impact Heating" => "reference/benchmarks/planetesimal_accretion.md",
                "Telescoping Computational Domain" => "reference/benchmarks/telescoping_domain.md",
                "Volatile & Refractory Mixtures" => "reference/benchmarks/volatile_mixtures.md",
                "Multi-Stage Accretion Sequence" => "reference/benchmarks/multistage_accretion.md",
                "Coupled Atmosphere & Gas Envelopes" => "reference/benchmarks/coupled_atmosphere.md",
                "Magma Compaction & Decompression Exsolution" => "reference/benchmarks/magma_compaction.md",
                "Crustal Sill Cooling & Magma-Hydrothermal Coupling" => "reference/benchmarks/sill_cooling.md",
            ],
            "Bibliography" => "reference/bibliography.md",
        ],
        "Community" => [
            "Contributing" => "community/contributing.md",
            "Acknowledgements" => "community/acknowledgements.md",
        ],
    ],
    warnonly=[:cross_references],
)

if get(ENV, "CI", nothing) == "true"
    deploydocs(;
        repo="github.com/FormingWorlds/Erebus.jl.git",
        devbranch="main",
        push_preview=true,
        versions=["stable" => "dev", "dev" => "dev"],
    )
end
