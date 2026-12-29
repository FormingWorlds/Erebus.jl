# Radiogenic heating step: radioactive isotope decay power computation and marker heating

"""
Compute volumetric radiogenic heating on rock markers (`tm < 3`) and zero sticky-air markers.

$(SIGNATURES)

# Arguments
- `hrtotalm`: Output marker volumetric radiogenic heating vector [W/m^3].
- `tm`: Marker material index vector [-].
- `phim`: Marker pore-fluid porosity vector [-].
- `XWsolidm0`: Marker wet silicate molar fraction vector [-].
- `hrsolidm`, `hrfluidm`, `hrmetalm`: Phase volumetric radiogenic heating vectors [W/m^3].
- `Xfe_bulk`: Optional marker bulk metallic iron volume fraction vector [-], or `nothing`.
- `al26_ratio_m`: Relative 26Al abundance [-], or `nothing` without metal markers.
- `hrsolid_al26`: Silicate heating by 26Al at unit abundance [W/m^3].
- `hrsolid_fe60`: Silicate heating by 60Fe [W/m^3].
- `has_dry`: Whether dry sintered porosity (`porosity.model = :henke2012`) is active (`Bool`).
- `phi_dry`: Marker dry porosity vector used when `has_dry` is `true` [-].
- `rhosolidm`: Solid silicate reference density per material type [kg/m^3].
- `rho_metal`: Metallic iron reference density [kg/m^3].
- `reaction_active`: Whether hydrothermal mineral reactions are active (`Bool`).

# Returns
- `nothing`

# Throws
- `DomainError`: If `has_dry == true` and an active `Xfe_bulk[m]` is non-finite or outside `[0, 1]`.
"""
function _populate_marker_radiogenic_heating!(
    hrtotalm::AbstractVector{Float64},
    tm::AbstractVector{<:Integer},
    phim::AbstractVector{Float64},
    XWsolidm0::AbstractVector{Float64},
    hrsolidm::SVector{3,Float64},
    hrfluidm::SVector{3,Float64},
    hrmetalm::SVector{3,Float64};
    Xfe_bulk=nothing,
    al26_ratio_m,
    hrsolid_al26::SVector{3,Float64},
    hrsolid_fe60::SVector{3,Float64},
    has_dry::Bool=false,
    phi_dry=phim,
    rhosolidm::SVector{3,Float64},
    rho_metal::Float64,
    reaction_active::Bool=false,
)::Nothing
    _check_al26_arrays(Xfe_bulk, al26_ratio_m, tm)
    @inbounds for m in eachindex(tm)
        t_m = tm[m]
        if t_m < 3
            if Xfe_bulk !== nothing
                if has_dry
                    (isfinite(Xfe_bulk[m]) && 0.0 <= Xfe_bulk[m] <= 1.0) || throw(
                        DomainError(
                            Xfe_bulk[m],
                            "Marker bulk metal fraction Xfe_bulk must be finite and in [0, 1]",
                        ),
                    )
                end
                phi_fe = clamp(Xfe_bulk[m], 0.0, 1.0)
            else
                phi_fe = chondritic_phi_fe(rhosolidm[t_m], rho_metal)
            end
            f_D = if reaction_active && !has_dry
                anhydrous_silicate_volume_fraction(clamp(XWsolidm0[m], 0.0, 1.0))
            else
                1.0
            end
            r = al26_ratio_m === nothing ? 1.0 : _check_al26_ratio(al26_ratio_m[m])
            # Sum before density conversion at unit abundance. Subtraction loses dilute 26Al.
            heat = isone(r) ? hrsolidm[t_m] : r * hrsolid_al26[t_m] + hrsolid_fe60[t_m]
            hr_solid_rock = ((1.0 - phi_fe) * heat + phi_fe * hrmetalm[t_m]) * f_D
            hrtotalm[m] = if has_dry
                (1.0 - phi_dry[m]) * hr_solid_rock
            else
                (1.0 - phim[m]) * hr_solid_rock + phim[m] * hrfluidm[t_m]
            end
        else
            hrtotalm[m] = 0.0
        end
    end
    return nothing
end

"""
    radiogenic_heating!(state::SimulationState, coords::GridCoordinates, cfg::SimulationConfig)::Nothing

Compute short-lived radionuclide (26Al and 60Fe) decay power and update marker radiogenic heating.
With `porosity.model = :henke2012` a rock marker heats as (1 - phi_d) solid rock with no pore fluid.

# Mutates:
- `state.markers.core.hrtotalm`
"""
function radiogenic_heating!(
    state::SimulationState, coords::GridCoordinates, cfg::SimulationConfig
)::Nothing
    length(state.markers) == 0 && return nothing

    timesum = state.timesum
    (!isfinite(timesum) || timesum < 0.0) &&
        throw(DomainError(timesum, "Decay time must be non-negative, got $timesum"))
    dt = state.dt
    (!isfinite(dt) || dt < 0.0) &&
        throw(DomainError(dt, "Timestep dt must be finite and non-negative, got $dt"))

    tau_al = cfg.thermodynamics.t_half_al / log(2.0)
    tau_fe = cfg.thermodynamics.t_half_fe / log(2.0)
    has_metal = haskey(state.markers.groups, :metal)
    w_metal_ref = if has_metal
        metal_volume_to_mass_fraction(
            cfg.coreformation.Xfe_bulk,
            cfg.coreformation.rho_metal,
            cfg.materials.rhosolidm[1],
        )
    else
        X_FE_REF_CHONDRITE
    end

    hrsolidm, hrfluidm, hrmetalm, hrsolid_al26, hrsolid_fe60 = calculate_radioactive_heating(
        cfg.thermodynamics.hr_al,
        cfg.thermodynamics.hr_fe,
        timesum;
        dt=dt,
        ratio_al=cfg.thermodynamics.ratio_al,
        E_al=cfg.thermodynamics.E_al,
        f_al=cfg.thermodynamics.f_al,
        tau_al=tau_al,
        ratio_fe=cfg.thermodynamics.ratio_fe,
        E_fe=cfg.thermodynamics.E_fe,
        f_fe=cfg.thermodynamics.f_fe,
        tau_fe=tau_fe,
        rho_metal=cfg.coreformation.rho_metal,
        rhosolidm=cfg.materials.rhosolidm,
        rhofluidm=cfg.materials.rhofluidm,
        w_metal_ref=w_metal_ref,
    )

    core = state.markers.core
    has_dry = haskey(state.markers.groups, :porosity)
    _populate_marker_radiogenic_heating!(
        core.hrtotalm,
        core.tm,
        core.phim,
        core.XWsolidm0,
        hrsolidm,
        hrfluidm,
        hrmetalm;
        Xfe_bulk=has_metal ? state.markers.groups.metal.Xfe_bulk : nothing,
        al26_ratio_m=has_metal ? state.markers.groups.metal.al26_ratio_m : nothing,
        hrsolid_al26=hrsolid_al26,
        hrsolid_fe60=hrsolid_fe60,
        has_dry=has_dry,
        phi_dry=has_dry ? state.markers.groups.porosity.phi_d : core.phim,
        rhosolidm=cfg.materials.rhosolidm,
        rho_metal=cfg.coreformation.rho_metal,
        reaction_active=cfg.reaction.active,
    )
    return nothing
end

"""
Store porosity, metal fraction and aluminium abundance before pyrolysis for a shorter step.

$(SIGNATURES)

Parameters
----------
ws : SimulationWorkspaces
    Preallocated solver workspaces and step-start buffers.
state : SimulationState
    Mutable simulation state container.
cfg : SimulationConfig
    Master simulation configuration.

Returns
-------
Nothing
    Copies the current porosity and composition into the heat buffers.
"""
function snapshot_radiogenic_step_start!(
    ws::SimulationWorkspaces, state::SimulationState, cfg::SimulationConfig
)::Nothing
    (cfg.thermodynamics.hr_al || cfg.thermodynamics.hr_fe) || return nothing
    _sync_step_start_vec!(ws.phim_hr_step_start, state.markers.core.phim)
    if haskey(state.markers.groups, :metal)
        _sync_step_start_vec!(
            ws.Xfe_bulk_hr_step_start, state.markers.groups.metal.Xfe_bulk
        )
        _sync_step_start_vec!(
            ws.al26_ratio_hr_step_start, state.markers.groups.metal.al26_ratio_m
        )
    end
    ws.hr_step_start_timestep = state.timestep
    return nothing
end
