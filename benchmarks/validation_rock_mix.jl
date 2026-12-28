"""
    RockMixValidation

Rock with free iron, FeS and FeO: the shares, weights and melt of 4 rocks by hand, and bodies that
hold them.
"""
module RockMixValidation

using Erebus

if isdefined(parentmodule(@__MODULE__), :RockWithMetalValidation)
    const RMV = getfield(parentmodule(@__MODULE__), :RockWithMetalValidation)
else
    include("validation_rock_with_metal.jl")
    const RMV = RockWithMetalValidation
end

# Molar masses [g/mol], and densities of iron, troilite and dry silicate [kg/m^3]
const MIX_FE, MIX_S, MIX_FEO = 55.845, 32.06, 71.844
const MIX_RHO_FE, MIX_RHO_FES, MIX_RHO_SIL = 7874.0, 4830.0, 3300.0

"""
4 start rocks: free iron, FeS and FeO in wt% of the dry rock.

`all_iron` [wt%] and `free_iron` [mol/kg] are the sums over iron, FeS and FeO by hand, `melt` the
molten metal at 1313, 1400 and 1600 K [wt%] from Buono & Walker (2011), Eq. 1 and the lever rule.
"""
const ROCK_MIXES = (
    (; iron=0.0, sulfide=16.0, FeO=13.0, all_iron=20.27, free_iron=0.0, melt=nothing),
    (;
        iron=6.0,
        sulfide=12.0,
        FeO=10.0,
        all_iron=21.397,
        free_iron=1.0744,
        melt=(13.60, 14.38, 18.0),
    ),
    (;
        iron=12.0,
        sulfide=8.0,
        FeO=7.0,
        all_iron=22.523,
        free_iron=2.1488,
        melt=(9.07, 9.59, 12.61),
    ),
    (;
        iron=18.0,
        sulfide=3.0,
        FeO=4.0,
        all_iron=23.015,
        free_iron=3.2232,
        melt=(3.40, 3.59, 4.73),
    ),
)

"""
Body at rest whose rock holds the mix `mix`, with metal, redox state and decay heat of 60Fe.
"""
function mix_body_config(mix; X0=0.0, phi0=0.2, T0=300.0, flow=false, kwargs...)
    cfg = RMV.small_body_config(; X0, phi0, T0, reaction=false)
    return RMV.with_fields(
        cfg;
        thermodynamics=RMV.with_fields(cfg.thermodynamics; hr_fe=true),
        coreformation=CoreFormationConfig(; percolation_active=flow),
        rock_mix=RockMixConfig(;
            w_metal_iron=mix.iron, w_metal_sulfide=mix.sulfide, w_silicate_FeO=mix.FeO
        ),
        redox=RedoxConfig(; active=true),
        kwargs...,
    )
end

"""
Mass of the parts of the marker `m` per kg of its dry rock, from its metal share and sulfur.
"""
function mix_of_marker(markers, m)
    metal = markers.groups.metal
    w_S = metal.Xfe_S_m[m] * 1.0e-6
    sulfide = w_S * (MIX_FE + MIX_S) / MIX_S
    v = metal.Xfe_bulk[m]
    rho = 1.0 / ((1.0 - sulfide) / MIX_RHO_FE + sulfide / MIX_RHO_FES)
    metal_mass, silicate_mass = v * rho, (1.0 - v) * MIX_RHO_SIL
    w = metal_mass / (metal_mass + silicate_mass)
    redox = markers.groups.redox
    oxide = (redox.nFe2_m[m] + redox.nFe3_m[m]) * MIX_FEO * 1.0e-3
    iron_atoms = w * (1.0 - w_S) + (redox.nFe2_m[m] + redox.nFe3_m[m]) * MIX_FE * 1.0e-3
    return (;
        iron=100.0 * w * (1.0 - sulfide),
        sulfide=100.0 * w * sulfide,
        FeO=100.0 * oxide,
        all_iron=100.0 * iron_atoms,
        free_iron=redox.nFe0_m[m],
    )
end

"""
Properties of the marker `m` with porosity `phi` at `T` [K]; the metal keeps its share and sulfur.
"""
function mix_marker_properties(markers, m, phi, T; kwargs...)
    metal = markers.groups.metal
    return RMV.marker_properties(
        metal.Xfe_bulk[m],
        0.0,
        phi,
        T;
        rock_mix_active=true,
        Xfe_S_m=[metal.Xfe_S_m[m]],
        metal_density_mode_val=:sanloup2000,
        kwargs...,
    )
end

"""
Share of the metal in the dry solid by volume, and density of the solid [kg/m^3], by hand.
"""
function mix_solid_by_hand(mix)
    v = (mix.iron / MIX_RHO_FE, mix.sulfide / MIX_RHO_FES)
    v_all = sum(v) + (100.0 - mix.iron - mix.sulfide) / MIX_RHO_SIL
    return (; share=sum(v) / v_all, rho=100.0 / v_all)
end

"""
Volume of FeS and of iron in each marker, and mass of the metal, for the metal volumes `v`.
"""
function mix_metal_parts(metal, v)
    w_S = metal.Xfe_S_m .* 1.0e-6
    fes = w_S .* (MIX_FE + MIX_S) ./ MIX_S
    mass = v ./ ((1.0 .- fes) ./ MIX_RHO_FE .+ fes ./ MIX_RHO_FES)
    sulfide = mass .* fes ./ MIX_RHO_FES
    return (; sulfide, iron=v .- sulfide, mass)
end

"""
Let the metal of the body `s` flow for `dt` [s] and sum its parts per grid cell.

The weight of a marker is the length of its ring.
"""
function mix_flow!(s, dt; workspace=nothing)
    core, metal = s.state.markers.core, s.state.markers.groups.metal
    geo, co = s.cfg.geometry, s.coords
    r = hypot.(core.xm .- geo.xcenter, core.ym .- geo.ycenter)
    body = (core.tm .< 3) .& (r .<= geo.rplanet)
    j = clamp.(floor.(Int, core.xm ./ co.dx) .+ 1, 1, co.Nx)
    i = clamp.(floor.(Int, core.ym ./ co.dy) .+ 1, 1, co.Ny)
    function cells()
        v = ifelse.(body, metal.Xfe_bulk .* 2.0 .* r, 0.0)
        held = mix_metal_parts(metal, v)
        parts = (;
            metal=v,
            held.sulfide,
            held.iron,
            H=held.mass .* metal.Xfe_H_m,
            C=held.mass .* metal.Xfe_C_m,
            N=held.mass .* metal.Xfe_N_m,
        )
        return map(parts) do values
            grid = zeros(co.Ny, co.Nx)
            foreach(m -> (grid[i[m], j[m]] += values[m]), eachindex(values))
            return grid
        end
    end
    before = cells()
    result = Erebus.apply_metal_segregation!(
        core.xm,
        core.ym,
        core.tm,
        core.tkm,
        core.phim,
        metal.Xfe_bulk,
        metal.Xfem,
        length(core.tm),
        dt,
        s.cfg.coreformation;
        coords=co,
        geo.xcenter,
        geo.ycenter,
        geo.rplanet,
        rho_silicate=MIX_RHO_SIL,
        rock_mix_active=true,
        metal.Xfe_H_m,
        metal.Xfe_C_m,
        metal.Xfe_N_m,
        metal.Xfe_S_m,
        workspace,
    )
    return (; before, after=cells(), result, r, body)
end

end # module
