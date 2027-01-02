#!/usr/bin/env julia
# Measure metal flow into full cells and metal that forms above the packing limit, as CSV.
# Usage: julia --project=. scripts/export_validation_core_packing_data.jl <out_dir>

using Erebus
using Printf

"""
    metal_gain(share) -> Float64

Metal volume fraction that a cell gains when drops sink into it from a cell above.

# Arguments
- `share`: Metal volume fraction of the lower cell at the start [-]. The upper cell holds 0.67.

# Returns
- Gain of the lower cell after 1.0e5 s [-].
"""
function metal_gain(share::Float64)::Float64
    co = GridCoordinates(GridConfig(; Nx=5, Ny=9, xsize=25000.0, ysize=45000.0))
    bulk = [0.67, share]
    apply_metal_segregation!(
        fill(2.5 * co.dx, 2),
        [3.5, 4.5] .* co.dy,
        ones(Int, 2),
        fill(1650.0, 2),
        fill(0.05, 2),
        bulk,
        copy(bulk),
        2,
        1.0e5,
        CoreFormationConfig(; percolation_active=true, settling_active=true);
        coords=co,
        xcenter=co.xsize / 2,
        ycenter=co.ysize,
        rplanet=1.0e6,
        gx=zeros(co.Ny1, co.Nx1),
        gy=fill(0.1, co.Ny1, co.Nx1),
        Fm=fill(0.6, 2),
        spherical_metric=false,
        sensible_heat_exchange=false,
        dissipation_heating=false,
    )
    return bulk[2] - share
end

"""
    largest_metal_share(carbon) -> NTuple{3,Float64}

Largest metal volume fraction in a sphere of 7 km radius while a core forms.

The organic matter breaks down at 1000 K, metal flows at 1350 K, the rock melts at 1800 K and
exchanges iron with the metal, and metal flows again.

# Arguments
- `carbon`: Mass fraction of organic carbon in the dry rock at the start [-].

# Returns
- Largest metal volume fraction after the first flow, the exchange and the second flow [-].
"""
function largest_metal_share(carbon::Float64)::NTuple{3,Float64}
    cfg = SimulationConfig(;
        grid=GridConfig(; Nx=11, Ny=11, xsize=20000.0, ysize=20000.0),
        geometry=GeometryConfig(;
            spherical_metric=true,
            spherical_flow=true,
            rplanet=7000.0,
            rcrust=7000.0,
            xcenter=10000.0,
            ycenter=10000.0,
        ),
        solver=SolverConfig(; randomize_composition=false, seed=42),
        reaction=ReactionConfig(; active=false),
        materials=MaterialConfig(; tkm0=fill(1000.0, 3), XWsolidm_init=zeros(3)),
        thermodynamics=ThermalConfig(; hr_al=true, hr_fe=false, phim0=0.05),
        coreformation=CoreFormationConfig(;
            percolation_active=true, settling_active=true, Xfe_bulk=0.20
        ),
        redox=RedoxConfig(; active=true, serpentinization_redox=false),
        refractory=RefractoryConfig(; active=true, kinetics_active=true, f_refr_C=carbon),
        melting=MeltingConfig(; active=true),
    )
    return mktempdir() do dir
        st, co, _, io, _ = Erebus.init_simulation(cfg; output_path=dir)
        io === nothing || close(io)
        st.dt = 1000.0 * 31557600.0
        a = st.markers
        rock = findall(<(3), a.tm)
        largest() = maximum(a.Xfe_bulk[rock])
        function flow!()
            return apply_metal_segregation!(
                a.xm,
                a.ym,
                a.tm,
                a.tkm,
                a.phim,
                a.Xfe_bulk,
                a.Xfem,
                length(a.tm),
                5.0e9,
                cfg.coreformation;
                coords=co,
                xcenter=co.xcenter,
                ycenter=co.ycenter,
                rplanet=cfg.geometry.rplanet,
                Fm=a.Fm,
            )
        end
        Erebus.interpolate_markers_to_grid!(st, co, cfg)
        Erebus.update_pyrolysis!(st, co, cfg)
        a.tkm[rock] .= 1350.0
        a.Xfem[rock] .= a.Xfe_bulk[rock]
        flow!()
        first_flow = largest()
        a.tkm[rock] .= 1800.0
        Erebus.interpolate_markers_to_grid!(st, co, cfg)
        exchange = largest()
        flow!()
        return (first_flow, exchange, largest())
    end
end

"""
    main(args) -> Nothing

Write `packing_gain.csv` and `packing_share.csv` to the directory of the command line.

# Arguments
- `args`: Command line, which holds the output directory only.

# Raises
- `ErrorException`: If the command line does not hold exactly 1 directory.
"""
function main(args)::Nothing
    length(args) == 1 || error("usage: <out_dir>")
    mkpath(args[1])
    open(joinpath(args[1], "packing_gain.csv"), "w") do io
        println(io, "share,gain")
        for share in vcat(0.0:0.05:0.65, 0.66, 0.68, 0.70)
            @printf(io, "%.2f,%.8e\n", share, metal_gain(share))
        end
    end
    open(joinpath(args[1], "packing_share.csv"), "w") do io
        println(io, "carbon,first_flow,exchange,second_flow")
        for carbon in (0.0, 0.01)
            @printf(io, "%.2f,%.12f,%.12f,%.12f\n", carbon, largest_metal_share(carbon)...)
        end
    end
    return nothing
end

abspath(PROGRAM_FILE) == @__FILE__() && main(ARGS)
