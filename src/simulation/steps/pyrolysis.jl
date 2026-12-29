# Refractory organic devolatilization and pyrolysis step

"""
Evaluate refractory organic devolatilization and compute pyrolysis enthalpy sink.

$(SIGNATURES)
"""
function update_pyrolysis!(
    state::SimulationState, coords::GridCoordinates, cfg::SimulationConfig
)::Union{Nothing,Matrix{Float64}}
    (; core, groups) = state.markers
    hcnspo_props = get(groups, :hcnspo, nothing)
    if !cfg.refractory.active || !cfg.refractory.kinetics_active || hcnspo_props === nothing
        return nothing
    end
    metal, redox_props, vols = get.(Ref(groups), (:metal, :redox, :volatiles), nothing)
    marker_array(group, field) = group === nothing ? nothing : getfield(group, field)
    dhp_p = zeros(Float64, coords.Ny1, coords.Nx1)
    phim_target = cfg.reaction.active ? core.phinewm : core.phim
    water, gas_m = rock_water_mass(core, core.XWsolidm0, core.phim), zeros(length(core.tm))
    cf = cfg.coreformation
    update_marker_pyrolysis!(
        core.tkm,
        state.dt,
        phim_target,
        hcnspo_props.X_refr_C_m,
        hcnspo_props.X_refr_N_m,
        hcnspo_props.X_refr_H_m,
        cfg.refractory;
        tm=core.tm,
        rhosolidm=cfg.materials.rhosolidm,
        phimax=cfg.poroelasticity.phimax,
        xm=core.xm,
        ym=core.ym,
        coords=coords,
        DHP=dhp_p,
        redox_props=redox_props,
        redox_cfg=cfg.redox,
        Xfem=marker_array(metal, :Xfem),
        Xfe_bulk=marker_array(metal, :Xfe_bulk),
        al26_ratio_m=marker_array(metal, :al26_ratio_m),
        rho_metal=cf.rho_metal,
        metal_melt=(; cf.T_eutectic, cf.dT_metal),
        XH2Om=marker_array(vols, :XH2Om),
        XCm=marker_array(vols, :XCm),
        XNm=marker_array(vols, :XNm),
        XSm=marker_array(vols, :XSm),
        X_graphite_m=marker_array(vols, :X_graphite_m),
        gas_m=gas_m,
    )
    copyto!(cfg.reaction.active ? core.phim : core.phinewm, phim_target)
    gas = gas_water_mass(core, core.XWsolidm0, gas_m)
    _count_new_water!(state.accumulators, core, water, gas, "gas from organic matter")
    state.grids.DHP .+= dhp_p
    return dhp_p
end
