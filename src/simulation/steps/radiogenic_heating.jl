# Radiogenic heating step: radioactive isotope decay power computation and marker heating

"""
Compute volumetric radiogenic heating on rock markers (`tm < 3`) and zero sticky-air markers.

$(SIGNATURES)

# Arguments
- `hrtotalm`: Output marker volumetric radiogenic heating vector [W/m^3].
- `tm`: Marker material index vector [-].
- `phim`: Marker pore-fluid porosity vector [-].
- `XWsolidm0`: Marker wet silicate molar fraction vector [-].
- `hrsolidm`, `hrfluidm`, `hrmetalm`: Phase volumetric radiogenic heating vectors [W/m^3], with
  `Xfe_S_m` the metal vector per kilogram of iron [W/kg].
- `Xfe_bulk`: Optional marker bulk metallic iron volume fraction vector [-], or `nothing`.
- `has_dry`: Whether dry sintered porosity (`porosity.model = :henke2012`) is active (`Bool`).
- `phi_dry`: Marker dry porosity vector used when `has_dry` is `true` [-].
- `rhosolidm`: Solid silicate reference density per material type [kg/m^3].
- `rho_metal`: Metallic iron reference density [kg/m^3].
- `Xfe_S_m`: Sulfur of the metal of a rock mix ([`mix_sulfur`](@ref)) [ppm], or `nothing`.
- `reaction_active`: Whether hydrothermal mineral reactions are active (`Bool`).

# Returns
- `nothing`

# Throws
- `DomainError`: If the `Xfe_bulk[m]` of a rock marker is non-finite or outside `[0, 1]`.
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
    has_dry::Bool=false,
    phi_dry=phim,
    rhosolidm::SVector{3,Float64},
    rho_metal::Float64,
    Xfe_S_m=nothing,
    reaction_active::Bool=false,
)::Nothing
    @inbounds for m in eachindex(tm)
        t_m = tm[m]
        if t_m < 3
            # In a run with metal hydrated silicate counts its volume also without reactions
            hydrated = reaction_active || Xfe_bulk !== nothing
            f_D = if hydrated && !has_dry
                anhydrous_silicate_volume_fraction(clamp(XWsolidm0[m], 0.0, 1.0))
            else
                1.0
            end
            hr_solid_rock = if Xfe_bulk !== nothing
                # Water grows the silicate and dilutes its 26Al, and not the 60Fe of the metal
                share = present_metal_share(Xfe_bulk[m], XWsolidm0[m])
                hr_metal = if Xfe_S_m === nothing
                    hrmetalm[t_m]
                else
                    w_S = Xfe_S_m[m] * 1.0e-6
                    hrmetalm[t_m] * (1.0 - w_S) * metal_phase_density(w_S)
                end
                (1.0 - share) * (hrsolidm[t_m] * f_D) + share * hr_metal
            else
                phi_fe = chondritic_phi_fe(rhosolidm[t_m], rho_metal)
                ((1.0 - phi_fe) * hrsolidm[t_m] + phi_fe * hrmetalm[t_m]) * f_D
            end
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
    rock, Xfe_S_m = start_rock(cfg), mix_sulfur(state.markers, cfg)

    hrsolidm, hrfluidm, hrmetalm = calculate_radioactive_heating(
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
        rho_metal=Xfe_S_m === nothing ? cfg.coreformation.rho_metal : 1.0,
        rhosolidm=cfg.materials.rhosolidm,
        rhofluidm=cfg.materials.rhofluidm,
        w_metal_ref=has_metal ? rock.w_metal : X_FE_REF_CHONDRITE,
        w_iron_silicate=if Xfe_S_m === nothing
            nothing
        else
            rock.w_FeO_silicate * M_Fe / M_FeO
        end,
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
        has_dry=has_dry,
        phi_dry=has_dry ? state.markers.groups.porosity.phi_d : core.phim,
        rhosolidm=cfg.materials.rhosolidm,
        rho_metal=cfg.coreformation.rho_metal,
        Xfe_S_m=Xfe_S_m,
        reaction_active=cfg.reaction.active,
    )
    return nothing
end

"""
Snapshot pre-pyrolysis marker porosity, bulk iron fraction and hydrated fraction for mid-step radiogenic heating refresh.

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
    Copies `state.markers.core.phim` into `ws.phim_hr_step_start` and, with metal,
    `Xfe_bulk` into `ws.Xfe_bulk_hr_step_start`, `Xfe_S_m` into `ws.Xfe_S_m_hr_step_start` and
    `XWsolidm0` into `ws.XWsolidm0_hr_step_start`.
"""
function snapshot_radiogenic_step_start!(
    ws::SimulationWorkspaces, state::SimulationState, cfg::SimulationConfig
)::Nothing
    (cfg.thermodynamics.hr_al || cfg.thermodynamics.hr_fe) || return nothing
    _sync_step_start_vec!(ws.phim_hr_step_start, state.markers.core.phim)
    if haskey(state.markers.groups, :metal)
        metal = state.markers.groups.metal
        _sync_step_start_vec!(ws.Xfe_bulk_hr_step_start, metal.Xfe_bulk)
        _sync_step_start_vec!(ws.Xfe_S_m_hr_step_start, metal.Xfe_S_m)
        _sync_step_start_vec!(ws.XWsolidm0_hr_step_start, state.markers.core.XWsolidm0)
    end
    ws.hr_step_start_timestep = state.timestep
    return nothing
end
