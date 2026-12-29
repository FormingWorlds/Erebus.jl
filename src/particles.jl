
"""
Set up marker metal property arrays for iron core formation tracking.

$(SIGNATURES)

# Arguments
- `marknum`: Number of markers

# Keyword Arguments
- `randomized`: Boolean flag for interface consistency

# Returns
- `Xfem`: Molten metal volume fraction array [0, 1]
- `Xfem0`: Molten metal volume fraction array at previous timestep [0, 1]
- `Xfe_bulk`: Bulk total metal volume fraction array [0, 1]
"""
function setup_marker_magma_properties(marknum::Int)
    F_extract_m = zeros(Float64, marknum)
    return (F_extract_m,)
end

function setup_marker_metal_properties(marknum::Int; randomized::Bool=false)
    Xfem = zeros(Float64, marknum)
    Xfem0 = zeros(Float64, marknum)
    Xfe_bulk = zeros(Float64, marknum)
    return (Xfem, Xfem0, Xfe_bulk)
end

"""
Set up marker volatile inventories for dissolved H2O, C, N, and S in silicate.

$(SIGNATURES)

# Arguments
- `marknum::Int`: Total marker count

# Keyword Arguments
- `initial_water_wtpct::Real`: Initial water concentration [wt%] (default: 1.0)
- `initial_carbon_ppm::Real`: Initial carbon concentration [ppmw] (default: 500.0)
- `initial_nitrogen_ppm::Real`: Initial nitrogen concentration [ppmw] (default: 50.0)
- `initial_sulfur_ppm::Real`: Initial sulfur concentration [ppmw] (default: 1000.0)

# Returns
- `(XH2Om, XCm, XNm, XSm)`: Dissolved volatile concentrations on markers
"""
function setup_marker_volatile_properties(
    marknum::Int;
    initial_water_wtpct::Real=1.0,
    initial_carbon_ppm::Real=500.0,
    initial_nitrogen_ppm::Real=50.0,
    initial_sulfur_ppm::Real=1000.0,
)
    XH2Om = fill(Float64(initial_water_wtpct), marknum)
    XCm = fill(Float64(initial_carbon_ppm), marknum)
    XNm = fill(Float64(initial_nitrogen_ppm), marknum)
    XSm = fill(Float64(initial_sulfur_ppm), marknum)
    return (XH2Om, XCm, XNm, XSm)
end

"""
Set up marker metal-hosted volatile inventories for H, C, N, and S in metallic iron alloy.

$(SIGNATURES)

# Arguments
- `marknum::Int`: Total marker count

# Keyword Arguments
- `initial_h_ppm::Real`: Initial hydrogen in metal [ppmw] (default: 0.0)
- `initial_c_ppm::Real`: Initial carbon in metal [ppmw] (default: 0.0)
- `initial_n_ppm::Real`: Initial nitrogen in metal [ppmw] (default: 0.0)
- `initial_s_ppm::Real`: Initial sulfur in metal [ppmw] (default: 0.0)

# Returns
- `(Xfe_H_m, Xfe_C_m, Xfe_N_m, Xfe_S_m)`: Metal volatile concentration arrays on markers [ppmw]
"""
function setup_marker_metal_volatile_properties(
    marknum::Int;
    initial_h_ppm::Real=0.0,
    initial_c_ppm::Real=0.0,
    initial_n_ppm::Real=0.0,
    initial_s_ppm::Real=0.0,
)
    Xfe_H_m = fill(Float64(initial_h_ppm), marknum)
    Xfe_C_m = fill(Float64(initial_c_ppm), marknum)
    Xfe_N_m = fill(Float64(initial_n_ppm), marknum)
    Xfe_S_m = fill(Float64(initial_s_ppm), marknum)
    return (Xfe_H_m, Xfe_C_m, Xfe_N_m, Xfe_S_m)
end

"""
Setup normative accessory mineral phase tracking arrays on markers.

$(SIGNATURES)

# Arguments
- `marknum::Integer`: Number of markers.
- `cfg::PhaseTrackingConfig`: Phase tracking configuration.

# Returns
- Named tuple with fields `(Xmin_troilite_m, Xmin_schreibersite_m, Xmin_cohenite_m, Xmin_graphite_m, Xmin_nitride_m, Xmin_metal_matrix_m)`.
  If `cfg.active` is `false`, all fields are `nothing`.
"""
function setup_marker_phase_tracking_properties(marknum::Integer, cfg::PhaseTrackingConfig)
    if !cfg.active
        return (;
            Xmin_troilite_m=nothing,
            Xmin_schreibersite_m=nothing,
            Xmin_cohenite_m=nothing,
            Xmin_graphite_m=nothing,
            Xmin_nitride_m=nothing,
            Xmin_metal_matrix_m=nothing,
        )
    end
    return (;
        Xmin_troilite_m=zeros(Float64, marknum),
        Xmin_schreibersite_m=zeros(Float64, marknum),
        Xmin_cohenite_m=zeros(Float64, marknum),
        Xmin_graphite_m=zeros(Float64, marknum),
        Xmin_nitride_m=zeros(Float64, marknum),
        Xmin_metal_matrix_m=zeros(Float64, marknum),
    )
end

"""
Set up marker multi-component volatile ice and refractory fraction arrays.

$(SIGNATURES)

# Parameters
- `marknum`: Total count of markers.
- `mix_cfg`: Volatile mixture configuration struct.
- `refr_cfg`: Refractory phase configuration struct.

# Returns
- Named tuple containing marker arrays for each volatile ice and refractory element fraction.

# Raises
- `DomainError`: If `marknum` is negative.
"""
function setup_marker_hcnspo_properties(
    marknum::Integer,
    mix_cfg::VolatileMixtureConfig=VolatileMixtureConfig(),
    refr_cfg::RefractoryConfig=RefractoryConfig(),
)
    marknum >= 0 || throw(DomainError(marknum, "marknum must be non-negative"))
    return (;
        X_ice_H2O_m=zeros(Float64, marknum),
        X_ice_NH3_m=zeros(Float64, marknum),
        X_ice_CO2_m=zeros(Float64, marknum),
        X_ice_CO_m=zeros(Float64, marknum),
        X_ice_CH4_m=zeros(Float64, marknum),
        X_ice_N2_m=zeros(Float64, marknum),
        X_ice_H2S_m=zeros(Float64, marknum),
        X_ice_PH3_m=zeros(Float64, marknum),
        X_refr_C_m=zeros(Float64, marknum),
        X_refr_S_m=zeros(Float64, marknum),
        X_refr_N_m=zeros(Float64, marknum),
        X_refr_P_m=zeros(Float64, marknum),
        X_refr_H_m=zeros(Float64, marknum),
    )
end

"""
Evaluate marker silicate matrix density from phase or fallback parameters.

# Parameters
- `m`: Marker index.
- `tm`: Optional marker material phase array.
- `rhosolidm`: Optional material solid density array.
- `rhosolid_fallback`: Fallback silicate density [kg/m^3].

# Returns
- Silicate density clamped to minimum 100.0 kg/m^3.
"""
@inline function _marker_silicate_density(
    m::Integer,
    tm::Union{Nothing,AbstractVector{<:Integer}},
    rhosolidm::Union{Nothing,AbstractVector{Float64}},
    rhosolid_fallback::Real,
)
    if tm !== nothing &&
        rhosolidm !== nothing &&
        m <= length(tm) &&
        tm[m] in 1:length(rhosolidm)
        return max(Float64(rhosolidm[tm[m]]), 100.0)
    elseif rhosolidm !== nothing && !isempty(rhosolidm)
        return max(Float64(rhosolidm[1]), 100.0)
    else
        return max(Float64(rhosolid_fallback), 100.0)
    end
end

"""
Calculate the oxidised iron in a kilogram of dry rock.

$(SIGNATURES)

# Arguments
- `silicate`: silicate mass fraction of the dry rock [-]
- `feo`: FeO mass fraction of the silicate [-]
- `mix`: true for a mixture of iron and FeS. For a metal share by volume, the FeO
  molar mass has the precision of the elemental masses. The last bit can affect the
  oxygen fugacity when reduction consumes nearly all the FeO.

# Returns
- Amount of iron in FeO [mol/kg of dry rock].
"""
@inline function _silicate_iron_moles(silicate, feo, mix::Bool)
    molar_mass = mix ? M_FeO : round(M_FeO; digits=6)
    return silicate * feo / molar_mass
end

"""
Set up marker redox state and iron speciation tracking arrays.

$(SIGNATURES)

# Arguments
- `marknum::Integer`: Number of markers.
- `cfg::RedoxConfig`: Planetesimal redox configuration.

# Keyword Arguments
- `initial_xfe_bulk`: Bulk metal volume fraction array (or nothing)
- `tkm`: Marker temperature array [K] (or nothing)
- `pfm`: Marker pressure array [Pa] (or nothing)
- `tm`: Optional marker material phase array.
- `rhosolidm`: Optional material solid density array.
- `rhosolid`: Silicate density [kg/m^3] (default: 3000.0)
- `rho_metal`: Metallic iron density [kg/m^3] (default: 7000.0)
- `w_FeO_silicate`: FeO over the mass of the silicate [-] (default: 0.15)
- `w_Fe_silicate_m`: saved mass of iron per mass of dry silicate on each marker [-].
  When present, it takes the place of the uniform FeO input.
- `Xfe_S_m`: Sulfur of a metal of iron and FeS [ppm], which sets the density of the metal and
  leaves its free iron as Fe(0); `nothing` counts all metal as iron

# Returns
- Named tuple `(; nFe0_m, nFe2_m, nFe3_m, deltaIW_m, nC_graphite_m, nCO_m, nCO2_m, nCH4_m)`
"""
function setup_marker_redox_properties(
    marknum::Integer,
    cfg::RedoxConfig;
    initial_xfe_bulk::Union{Nothing,AbstractVector{Float64}}=nothing,
    tkm::Union{Nothing,AbstractVector{Float64}}=nothing,
    pfm::Union{Nothing,AbstractVector{Float64}}=nothing,
    tm::Union{Nothing,AbstractVector{<:Integer}}=nothing,
    rhosolidm::Union{Nothing,AbstractVector{Float64}}=nothing,
    rhosolid::Real=3000.0,
    rho_metal::Real=7000.0,
    w_FeO_silicate::Real=W_FEO_SILICATE_OF_SHARE,
    w_Fe_silicate_m::Union{Nothing,AbstractVector{Float64}}=nothing,
    Xfe_S_m::Union{Nothing,AbstractVector{Float64}}=nothing,
)
    if !cfg.active
        return (;
            nFe0_m=nothing,
            nFe2_m=nothing,
            nFe3_m=nothing,
            deltaIW_m=nothing,
            nC_graphite_m=nothing,
            nCO_m=nothing,
            nCO2_m=nothing,
            nCH4_m=nothing,
        )
    end
    marknum >= 0 || throw(DomainError(marknum, "marknum must be non-negative"))

    nFe0_m = zeros(Float64, marknum)
    nFe2_m = zeros(Float64, marknum)
    nFe3_m = zeros(Float64, marknum)
    deltaIW_m = zeros(Float64, marknum)
    nC_graphite_m = zeros(Float64, marknum)
    nCO_m = zeros(Float64, marknum)
    nCO2_m = zeros(Float64, marknum)
    nCH4_m = zeros(Float64, marknum)

    x_ferric = clamp(cfg.initial_x_ferric, 0.0, 1.0)

    for m in 1:marknum
        rho_s = _marker_silicate_density(m, tm, rhosolidm, rhosolid)
        xfe = initial_xfe_bulk !== nothing ? initial_xfe_bulk[m] : 0.0
        rho_m, iron = _metal_of_marker(rho_metal, Xfe_S_m, m)
        w_fe = metal_volume_to_mass_fraction(xfe, rho_m, rho_s)
        n_fe0 = w_fe * iron / M_Fe
        w_sil = max(0.0, 1.0 - w_fe)
        n_fe_sil = if w_Fe_silicate_m === nothing
            _silicate_iron_moles(w_sil, w_FeO_silicate, Xfe_S_m !== nothing)
        else
            w_sil * w_Fe_silicate_m[m] / M_Fe
        end

        n_fe3 = n_fe_sil * x_ferric
        n_fe2 = n_fe_sil * (1.0 - x_ferric)

        nFe0_m[m] = n_fe0
        nFe2_m[m] = n_fe2
        nFe3_m[m] = n_fe3

        T_val = tkm !== nothing ? max(100.0, tkm[m]) : 1500.0
        P_val = pfm !== nothing ? max(0.0, pfm[m]) : 1.0e7

        c = marker_redox_components(
            n_fe0,
            n_fe2,
            n_fe3;
            n_C_graphite=nC_graphite_m[m],
            n_CO=nCO_m[m],
            n_CO2=nCO2_m[m],
            n_CH4=nCH4_m[m],
        )
        deltaIW_m[m] = local_delta_iw(
            c,
            T_val,
            P_val;
            deltaIW_min=cfg.deltaIW_min,
            deltaIW_max=cfg.deltaIW_max,
            initial_x_ferric=cfg.initial_x_ferric,
            graphite_buffer_active=cfg.graphite_buffer_active,
            w_graphite_threshold=cfg.w_graphite_threshold,
        )
    end

    return (;
        nFe0_m=nFe0_m,
        nFe2_m=nFe2_m,
        nFe3_m=nFe3_m,
        deltaIW_m=deltaIW_m,
        nC_graphite_m=nC_graphite_m,
        nCO_m=nCO_m,
        nCO2_m=nCO2_m,
        nCH4_m=nCH4_m,
    )
end

"""
Give the `dn_fe0` mol of iron per kg of rock that the melt of marker `m` reduced to its metal, or
take them out of it when negative, for a rock mix ([`_add_iron_to_metal!`](@ref)).

Iron and silicate have different densities, so the mass of the rock changes, and with it the
amounts per kg of rock in `redox_props` and per mass of `silicate`, whose density is `rho_s`.
"""
function _move_melt_iron!(
    redox_props, mix_metal, silicate, m::Integer, dn_fe0::Float64, rho_s::Real
)::Nothing
    share = mix_metal.Xfe_bulk[m]
    per_kg = _add_iron_to_metal!(mix_metal, m, dn_fe0 * M_Fe, rho_s, silicate)
    silicate === nothing ||
        _rescale_silicate_amounts!(values(silicate), m, share, mix_metal.Xfe_bulk[m])
    for iron in (redox_props.nFe0_m, redox_props.nFe2_m, redox_props.nFe3_m)
        iron[m] *= per_kg
    end
    return nothing
end

"""
Dynamically update marker redox inventories and local oxygen fugacity (Evans 2012).

$(SIGNATURES)

# Arguments
- `redox_props`: NamedTuple with redox marker arrays.
- `tkm`: Marker temperature array [K].
- `pfm`: Marker pressure array [Pa].
- `cfg`: `RedoxConfig`.

# Keyword Arguments
- `Xfe_bulk`: Optional marker bulk metal volume share array (for core segregation coupling).
- `Xfem`: Optional marker molten metal volume share array.
- `XWsolidm`: Optional marker wet solid fraction array (for serpentinization coupling).
- `Fm`: Optional marker silicate melt fraction array (for melt redox equilibration).
- `tm`: Optional marker material phase array.
- `rhosolidm`: Optional material solid density array.
- `rhosolid`: Silicate density [kg/m^3] (default: 3000.0).
- `rho_metal`: Metallic iron density [kg/m^3] (default: 7000.0).
- `mix_metal`: Metal arrays of a rock mix ([`mix_metal`](@ref)), whose free iron is the Fe(0) and
  whose FeS stays when the melt oxidises or reduces iron. Its share counts in place of `Xfe_bulk`.
  `nothing` counts all metal as iron and gives 15 wt% FeO to silicate without iron.
- `silicate`: amounts per mass of silicate ([`silicate_amounts`](@ref)) that keep their mass when
  iron joins or leaves the metal of a rock mix, or `nothing`.

# Returns
- `nothing`
"""
function update_marker_redox!(
    redox_props,
    tkm::AbstractVector{Float64},
    pfm::AbstractVector{Float64},
    cfg::RedoxConfig;
    Xfe_bulk::Union{Nothing,AbstractVector{Float64}}=nothing,
    Xfem::Union{Nothing,AbstractVector{Float64}}=nothing,
    XWsolidm::Union{Nothing,AbstractVector{Float64}}=nothing,
    Fm::Union{Nothing,AbstractVector{Float64}}=nothing,
    tm::Union{Nothing,AbstractVector{<:Integer}}=nothing,
    rhosolidm::Union{Nothing,AbstractVector{Float64}}=nothing,
    rhosolid::Real=3000.0,
    rho_metal::Real=7000.0,
    mix_metal=nothing,
    silicate=nothing,
)
    if !cfg.active || redox_props === nothing || redox_props.deltaIW_m === nothing
        return nothing
    end

    nFe0_m = redox_props.nFe0_m
    nFe2_m = redox_props.nFe2_m
    nFe3_m = redox_props.nFe3_m
    deltaIW_m = redox_props.deltaIW_m
    nC_graphite_m =
        hasproperty(redox_props, :nC_graphite_m) ? redox_props.nC_graphite_m : nothing
    nCO_m = hasproperty(redox_props, :nCO_m) ? redox_props.nCO_m : nothing
    nCO2_m = hasproperty(redox_props, :nCO2_m) ? redox_props.nCO2_m : nothing
    nCH4_m = hasproperty(redox_props, :nCH4_m) ? redox_props.nCH4_m : nothing

    (nFe0_m === nothing || nFe2_m === nothing || nFe3_m === nothing) && return nothing

    marknum = length(tkm)
    w_FeO_silicate = W_FEO_SILICATE_OF_SHARE
    mix_S_m = nothing
    if mix_metal !== nothing
        Xfe_bulk, mix_S_m = mix_metal.Xfe_bulk, mix_metal.Xfe_S_m
    end
    x_fe_init = clamp(cfg.initial_x_ferric, 0.0, 1.0)

    for m in 1:marknum
        rho_s = _marker_silicate_density(m, tm, rhosolidm, rhosolid)
        amount(x) = x === nothing ? 0.0 : x[m]
        has_pyrolyzed =
            cfg.pyrolysis_redox &&
            any(x -> amount(x) > 1.0e-12, (nC_graphite_m, nCO_m, nCO2_m, nCH4_m))

        xfe = if Xfe_bulk !== nothing
            max(0.0, Float64(Xfe_bulk[m]))
        elseif Xfem !== nothing
            max(0.0, Float64(Xfem[m]))
        else
            nothing
        end
        rho_m, iron = _metal_of_marker(rho_metal, mix_S_m, m)
        w_fe = xfe !== nothing ? metal_volume_to_mass_fraction(xfe, rho_m, rho_s) : nothing

        n_fe0 = nFe0_m[m]
        n_fe2 = nFe2_m[m]
        n_fe3 = nFe3_m[m]

        # Initialize silicate iron inventory only if uninitialized on non-pyrolyzed markers.
        # The silicate of a mix has its FeO from the start, and can hold none.
        if mix_metal === nothing && !has_pyrolyzed && (n_fe2 + n_fe3 <= 0.0)
            w_sil = w_fe !== nothing ? max(0.0, 1.0 - w_fe) : 1.0
            n_fe_sil = _silicate_iron_moles(w_sil, w_FeO_silicate, false)
            n_fe3 = n_fe_sil * x_fe_init
            n_fe2 = n_fe_sil * (1.0 - x_fe_init)
        end

        # Metal segregation coupling: sync metallic Fe(0) with current metal mass fraction
        if cfg.segregation_redox && w_fe !== nothing
            n_metal = w_fe * iron / M_Fe
            n_fe0 = has_pyrolyzed ? min(n_fe0, n_metal) : n_metal
        elseif mix_metal !== nothing
            n_fe0 = min(n_fe0, w_fe * iron / M_Fe)
        end

        # Serpentinization oxidation: hydration irreversibly oxidizes Fe2+ to magnetite (Fe3+)
        if cfg.serpentinization_redox && XWsolidm !== nothing && XWsolidm[m] > 0.0
            x_ferric_target = clamp(x_fe_init + 0.5 * XWsolidm[m], 0.0, 1.0)
            tot_sil_fe = n_fe2 + n_fe3
            if tot_sil_fe > 1.0e-12
                curr_x_fe3 = n_fe3 / tot_sil_fe
                if x_ferric_target > curr_x_fe3
                    d_fe3 = (x_ferric_target - curr_x_fe3) * tot_sil_fe
                    n_fe3 += d_fe3
                    n_fe2 -= d_fe3
                end
            end
        end

        nFe0_m[m] = n_fe0
        nFe2_m[m] = n_fe2
        nFe3_m[m] = n_fe3

        T_val = max(100.0, tkm[m])
        P_val = max(0.0, pfm[m])

        if Fm !== nothing && Fm[m] > 0.0
            dn_fe0 = equilibrate_melt_redox_fe!(
                redox_props,
                m,
                T_val,
                P_val,
                clamp(Fm[m], 0.0, 1.0);
                initial_x_ferric=cfg.initial_x_ferric,
            )
            if abs(dn_fe0) > 0.0 && Xfe_bulk !== nothing && w_fe !== nothing
                if mix_metal === nothing
                    w_new = clamp(w_fe + dn_fe0 * M_Fe, 0.0, 1.0)
                    Xfe_bulk[m] = metal_mass_to_volume_fraction(w_new, rho_m, rho_s)
                else
                    _move_melt_iron!(redox_props, mix_metal, silicate, m, dn_fe0, rho_s)
                end
            end
            n_fe0, n_fe2, n_fe3 = nFe0_m[m], nFe2_m[m], nFe3_m[m]
        end

        c = marker_redox_components(
            n_fe0,
            n_fe2,
            n_fe3;
            n_C_graphite=amount(nC_graphite_m),
            n_CO=amount(nCO_m),
            n_CO2=amount(nCO2_m),
            n_CH4=amount(nCH4_m),
        )
        deltaIW_m[m] = local_delta_iw(
            c,
            T_val,
            P_val;
            deltaIW_min=cfg.deltaIW_min,
            deltaIW_max=cfg.deltaIW_max,
            initial_x_ferric=cfg.initial_x_ferric,
            graphite_buffer_active=cfg.graphite_buffer_active,
            w_graphite_threshold=cfg.w_graphite_threshold,
        )
    end

    return nothing
end

"""
Set up marker accretion epoch timestamp tracking array.

$(SIGNATURES)

# Arguments
- `marknum::Integer`: Number of markers.
- `cfg::AccretionConfig`: Accretion configuration.

# Keyword Arguments
- `initial_time::Real`: Initial timestamp assigned to primordial markers [s] (default: 0.0).

# Returns
- `Vector{Float64}` holding accretion epoch timestamps if tracking is active, or `nothing`.
"""
function setup_marker_accretion_properties(
    marknum::Integer, cfg::AccretionConfig; initial_time::Real=0.0
)::Union{Nothing,Vector{Float64}}
    if !cfg.active || !cfg.track_accretion_time
        return nothing
    end
    return fill(Float64(initial_time), marknum)
end

"""
Porosity of a marker that takes up gas.

$(SIGNATURES)

The solid of the marker stays the same, so the gas adds to the void ratio `phi / (1 - phi)`.

# Arguments
- `phi`: porosity before [-]
- `gas`: volume of the gas per volume of the solid [-]

# Returns
- `Float64`: porosity after [-]
"""
@inline function porosity_with_gas(phi::Float64, gas::Float64)::Float64
    pores = phi + gas * (1.0 - phi)
    return pores / (1.0 - phi + pores)
end

"""
Volume of gas per volume of the solid that brings a marker from the porosity `phi` to `phimax`.

$(SIGNATURES)

# Arguments
- `phi`: porosity of the marker [-]
- `phimax`: largest porosity, below 1 [-]

# Returns
- `Float64`: gas volume per volume of the solid [-], 0 from `phimax` on
"""
@inline function gas_capacity(phi::Float64, phimax::Float64)::Float64
    phi < phimax || return 0.0
    return phimax / (1.0 - phimax) - phi / (1.0 - phi)
end

"""
Update volatile concentrations and exsolution porosity for a single marker.

$(SIGNATURES)

# Arguments
- `m::Integer`: Marker index
- `F_melt::Real`: Marker silicate melt fraction [-]
- `P_val::Real`: Marker pressure [Pa]
- `T_val::Real`: Marker temperature [K]
- `XH2Om::AbstractVector{Float64}`: Marker dissolved water concentration array [wt%]
- `XCm`: Marker dissolved carbon concentration array [ppmw] (or nothing)
- `XNm`: Marker dissolved nitrogen concentration array [ppmw] (or nothing)
- `XSm`: Marker dissolved sulfur concentration array [ppmw] (or nothing)
- `phim::AbstractVector{Float64}`: Marker porosity array [-]
- `cfg::VolatilesConfig`: Volatiles configuration

# Keyword Arguments
- `rhosolid::Real`: Solid silicate density [kg/m^3] (default: 3000.0)
- `rhofluid::Real`: Pore fluid density [kg/m^3] (default: 1000.0)
- `phimax::Real`: Maximum porosity cap (default: 0.9999)

# Returns
- `dw_step::Float64`: Exsolved volatile mass fraction [-]
"""
function update_single_marker_volatile_exsolution!(
    m::Integer,
    F_melt::Real,
    P_val::Real,
    T_val::Real,
    XH2Om::AbstractVector{Float64},
    XCm::Union{AbstractVector{Float64},Nothing},
    XNm::Union{AbstractVector{Float64},Nothing},
    XSm::Union{AbstractVector{Float64},Nothing},
    phim::AbstractVector{Float64},
    cfg::VolatilesConfig;
    rhosolid::Real=3000.0,
    rhofluid::Real=1000.0,
    phimax::Real=0.9999,
    retention_cfg::Union{Nothing,RetentionConfig}=nothing,
    delta_IW::Union{Nothing,Real}=nothing,
)::Float64
    F_m = Float64(F_melt)
    T_m = Float64(T_val)
    if F_m <= 0.0 || T_m <= 0.0
        return 0.0
    end
    P_m = max(Float64(P_val), 0.0)
    w_H2O_in = XH2Om[m] * 0.01
    C_C_in = XCm !== nothing ? XCm[m] : 0.0
    C_N_in = XNm !== nothing ? XNm[m] : 0.0
    C_S_in = XSm !== nothing ? XSm[m] : 0.0

    d_iw = delta_IW !== nothing ? Float64(delta_IW) : cfg.fO2_delta_IW

    ret_act = retention_cfg !== nothing && retention_cfg.active
    ex = compute_volatile_exsolution(
        F_m,
        P_m,
        T_m,
        w_H2O_in,
        C_C_in,
        C_N_in,
        C_S_in,
        d_iw;
        water_law=cfg.water_law,
        water_As=cfg.water_solubility_coeff,
        carbon_active=cfg.carbon_active,
        co_law=cfg.co_law,
        ch4_law=cfg.ch4_law,
        co2_law=cfg.co2_law,
        nitrogen_law=cfg.nitrogen_law,
        nitrogen_henry=cfg.nitrogen_henry_coeff,
        nitrogen_nitride=cfg.nitrogen_nitride_capacity,
        sulfur_active=cfg.sulfur_active,
        sulfide_law=cfg.sulfide_law,
        graphite_saturation=cfg.graphite_saturation,
        retention_active=ret_act,
        retention_cfg=retention_cfg,
    )

    dw_step = ex.w_total_ex
    if dw_step > 0.0
        rho_s = Float64(rhosolid)
        rho_f = max(Float64(rhofluid), 100.0)
        gas = dw_step * (rho_s / rho_f)
        room = gas_capacity(phim[m], Float64(phimax))
        if gas <= room
            XH2Om[m] = ex.w_H2O_diss * 100.0
            XCm !== nothing && (XCm[m] = ex.C_C_diss_ppm)
            XNm !== nothing && (XNm[m] = ex.C_N_diss_ppm)
            XSm !== nothing && (XSm[m] = ex.C_S_diss_ppm)
            phim[m] = min(Float64(phimax), porosity_with_gas(phim[m], gas))
            return dw_step
        elseif room > 0.0
            f_accom = clamp(room / gas, 0.0, 1.0)
            XH2Om[m] = (w_H2O_in - ex.w_H2O_ex * f_accom) * 100.0
            XCm !== nothing && (XCm[m] = C_C_in - ex.w_C_ex * 1.0e6 * f_accom)
            XNm !== nothing && (XNm[m] = C_N_in - ex.w_N_ex * 1.0e6 * f_accom)
            XSm !== nothing && (XSm[m] = C_S_in - ex.w_S_ex * 1.0e6 * f_accom)
            phim[m] = Float64(phimax)
            return dw_step * f_accom
        end
    end
    return 0.0
end

"""
Update volatile concentrations and exsolution porosity for all markers.

$(SIGNATURES)

# Arguments
- `Fm`: Silicate melt fraction array [-]
- `pfm0`: Fluid pressure array [Pa]
- `tkm`: Temperature array [K]
- `phim`: Marker porosity array [-]
- `XH2Om`: Marker dissolved water concentration array [wt%]
- `XCm`: Marker dissolved carbon concentration array [ppmw]
- `XNm`: Marker dissolved nitrogen concentration array [ppmw]
- `XSm`: Marker dissolved sulfur concentration array [ppmw]

# Keyword Arguments
- `cfg::VolatilesConfig`: Volatiles configuration
- `rhosolid::Real`: Solid silicate density [kg/m^3] (default: 3000.0)
- `rhofluid::Real`: Pore fluid density [kg/m^3] (default: 1000.0)
- `phimax::Real`: Maximum porosity cap (default: 0.9999)

# Returns
- `total_dw`: Total exsolved mass fraction across all markers
"""
function update_marker_volatile_exsolution!(
    Fm::AbstractVector{Float64},
    pfm0::AbstractVector{Float64},
    tkm::AbstractVector{Float64},
    phim::AbstractVector{Float64},
    XH2Om::AbstractVector{Float64},
    XCm::AbstractVector{Float64},
    XNm::AbstractVector{Float64},
    XSm::AbstractVector{Float64};
    cfg::VolatilesConfig=VolatilesConfig(),
    rhosolid::Real=3000.0,
    rhofluid::Real=1000.0,
    phimax::Real=0.9999,
    retention_cfg::Union{Nothing,RetentionConfig}=nothing,
)
    total_dw = 0.0
    @inbounds for m in eachindex(Fm)
        total_dw += update_single_marker_volatile_exsolution!(
            m,
            Fm[m],
            pfm0[m],
            tkm[m],
            XH2Om,
            XCm,
            XNm,
            XSm,
            phim,
            cfg;
            rhosolid=rhosolid,
            rhofluid=rhofluid,
            phimax=phimax,
            retention_cfg=retention_cfg,
        )
    end
    return total_dw
end

"""
Set up geodesic and physical properties of the set of markers.

$(SIGNATURES)

# Details

    - randomized: fill in random values for grid properties instead of zeros

# Returns

    - xm : horizontal marker coordinate [m]
    - ym : vertical marker coordinate [m]
    - tm : marker material type
    - tkm : marker temperature [K]
    - sxxm : marker σ′xx [Pa]
    - sxym : marker σxy [Pa]
    - etavpm : marker viscoplastic viscosity [Pa]
    - phim : marker porosity
"""
function setup_marker_properties(
    marknum;
    randomized=false,
    coords::GridCoordinates=default_grid_coordinates(),
    include_metal::Bool=false,
    rng::AbstractRNG=Random.default_rng(),
)
    @unpack_coords coords dx dy xsize ysize
    # horizontal marker coordinate [m]
    xm = if randomized
        rand(rng, (-dx_val):0.1:(xsize_val + dx_val), marknum)
    else
        zeros(marknum)
    end
    # vertical marker coordinate [m]
    ym = if randomized
        rand(rng, (-dy_val):0.1:(ysize_val + dy_val), marknum)
    else
        zeros(marknum)
    end
    # marker material type
    tm = randomized ? rand(rng, 1:3, marknum) : zeros(Int, marknum)
    # marker temperature [K]
    tkm = randomized ? rand(rng, 273:300, marknum) : zeros(marknum)
    # marker σ′xx [Pa]
    sxxm = randomized ? rand(rng, marknum) : zeros(marknum)
    # marker σxy [Pa]
    sxym = randomized ? rand(rng, marknum) : zeros(marknum)
    # marker viscoplastic viscosity [Pa]
    etavpm = randomized ? rand(rng, marknum) : zeros(marknum)
    # marker porosity
    phim = randomized ? rand(rng, marknum) : zeros(marknum)
    # reacted marker porosity
    phinewm = randomized ? rand(rng, marknum) : zeros(marknum)
    # previous marker fluid pressure
    pfm0 = randomized ? rand(rng, marknum) : zeros(marknum)
    # marker melt molar fraction
    XWsolidm = randomized ? rand(rng, marknum) : zeros(marknum)
    # previous marker melt molar fraction
    XWsolidm0 = randomized ? rand(rng, marknum) : zeros(marknum)
    # marker silicate melt fraction Fm [-]
    Fm = zeros(marknum)
    if include_metal
        Xfem, Xfem0, Xfe_bulk = setup_marker_metal_properties(
            marknum; randomized=randomized
        )
        return (
            xm,
            ym,
            tm,
            tkm,
            sxxm,
            sxym,
            etavpm,
            phim,
            phinewm,
            pfm0,
            XWsolidm,
            XWsolidm0,
            Fm,
            Xfem,
            Xfem0,
            Xfe_bulk,
        )
    else
        return (
            xm,
            ym,
            tm,
            tkm,
            sxxm,
            sxym,
            etavpm,
            phim,
            phinewm,
            pfm0,
            XWsolidm,
            XWsolidm0,
            Fm,
        )
    end
end # function setup_marker_properties()

function setup_marker_properties(
    marknum,
    coords::GridCoordinates;
    randomized=false,
    include_metal::Bool=false,
    rng::AbstractRNG=Random.default_rng(),
)
    return setup_marker_properties(
        marknum; randomized=randomized, coords=coords, include_metal=include_metal, rng=rng
    )
end

"""
Set up additional helper marker properties to facility comptuations.

$(SIGNATURES)

# Details

    - randomized: fill in random values for grid properties instead of zeros

# Returns

    - rhototalm: total density of markers
    - rhocptotalm : total volumetric heat capacity of markers
    - etatotalm: total viscosity of markers
    - hrtotalm: total radiogenic heat production of markers
    - ktotalm: total thermal conductivity of markers
    - tkm_rhocptotalm: total thermal energy of markers
    - etafluidcur_inv_kphim: fluid viscosity over permeability of markers
    - inv_gggtotalm: inverse of total shear modulus of markers
    - fricttotalm: total friction coefficient of markers
    - cohestotalm: total compressive strength of markers
    - tenstotalm: total tensile strength of markers
    - rhofluidcur: fluid density of markers
    - alphasolidcur: solid thermal expansion coefficient of markers
    - alphafluidcur: fluid thermal expansion coefficient of markers
"""
function setup_marker_properties_helpers(
    marknum; randomized=false, rng::AbstractRNG=Random.default_rng()
)
    # marker total density
    rhototalm = randomized ? rand(rng, marknum) : zeros(marknum)
    # marker total volumetric heat capacity
    rhocptotalm = randomized ? rand(rng, marknum) : zeros(marknum)
    # marker total viscosity
    etatotalm = randomized ? rand(rng, marknum) : zeros(marknum)
    # marker total radiogenic heat production
    hrtotalm = randomized ? rand(rng, marknum) : zeros(marknum)
    # marker total thermal conductivity
    ktotalm = randomized ? rand(rng, marknum) : zeros(marknum)
    # marker total thermal energy
    tkm_rhocptotalm = randomized ? rand(rng, marknum) : zeros(marknum)
    # marker fluid viscosity over permeability
    etafluidcur_inv_kphim = randomized ? rand(rng, marknum) : zeros(marknum)
    # marker inverse of total shear modulus
    inv_gggtotalm = randomized ? rand(rng, marknum) : zeros(marknum)
    # marker total friction coefficient
    fricttotalm = randomized ? rand(rng, marknum) : zeros(marknum)
    # marker total compressive strength
    cohestotalm = randomized ? rand(rng, marknum) : zeros(marknum)
    # marker total tensile strength
    tenstotalm = randomized ? rand(rng, marknum) : zeros(marknum)
    # marker fluid density
    rhofluidcur = randomized ? rand(rng, marknum) : zeros(marknum)
    # marker solid thermal expansion coefficient
    alphasolidcur = randomized ? rand(rng, marknum) : zeros(marknum)
    # marker fluid thermal expansion coefficient
    alphafluidcur = randomized ? rand(rng, marknum) : zeros(marknum)
    return (
        rhototalm,
        rhocptotalm,
        etatotalm,
        hrtotalm,
        ktotalm,
        tkm_rhocptotalm,
        etafluidcur_inv_kphim,
        inv_gggtotalm,
        fricttotalm,
        cohestotalm,
        tenstotalm,
        rhofluidcur,
        alphasolidcur,
        alphafluidcur,
    )
end # function setup_marker_properties_helpers()

"""
Set up additional marker geometry helpers to facilitate marker handling.

$(SIGNATURES)

# Details

    - nothing

# Returns

    - mdis: minimum distance of marker launch anchor points to nearest marker
    - mnum: number of marker nearest to marker launch anchor positions
"""
function setup_marker_geometry_helpers(coords::GridCoordinates=default_grid_coordinates())
    return setup_marker_geometry_helpers(coords.Nxm, coords.Nym)
end
function setup_marker_geometry_helpers(Nxm::Int, Nym::Int)
    mdis = fill(mdis_init, Nym, Nxm)
    mnum = zeros(Int, Nym, Nxm)
    return mdis, mnum
end

"""
Define initial set of markers according to model parameters

$(SIGNATURES)

# Details

    - xm: x coordinates of markers
    - ym: y coordinates of markers
    - tm: material type of markers
    - phim: porosity of markers
    - etavpm: matrix viscosity of markers
    - rhototalm: total density of markers
    - rhocptotalm: total volumetric heat capacity of markers
    - etatotalm: total viscosity of markers
    - hrtotalm: total radiogenic heat production of markers
    - ktotalm: total thermal conductivity of markers
    - tkm: temperature of markers 
    - inv_gggtotalm: inverse of total shear modulus of markers
    - fricttotalm: total friction coefficient of markers
    - cohestotalm: total compressive strength of markers
    - tenstotalm: total tensile strength of markers
    - rhofluidcur: fluid density of markers
    - alphasolidcur: solid thermal expansion coefficient of markers
    - alphafluidcur: fluid thermal expansion coefficient of markers
    - XWsolidm0: previous wet solid molar fraction of markers
    - randomized: uniformly random-distribute marker x/y positions within cells
                  and randomly set initial marker porosity 

# Returns

    - nothing
"""
function define_markers!(
    xm,
    ym,
    tm,
    phim,
    etavpm,
    rhototalm,
    rhocptotalm,
    etatotalm,
    hrtotalm,
    ktotalm,
    tkm,
    inv_gggtotalm,
    fricttotalm,
    cohestotalm,
    tenstotalm,
    rhofluidcur,
    alphasolidcur,
    alphafluidcur,
    XWsolidm0;
    randomized=random_markers,
    coords=default_grid_coordinates(),
    xcenter_val=coords.xcenter,
    ycenter_val=coords.ycenter,
    rplanet_val=rplanet,
    rcrust_val=rcrust,
    XWsolidm_init_val=SVector{3,Float64}([0.5, 0.5, NaN]),
    phim0_val=phim0,
    Xfe_bulk=nothing,
    Xfem=nothing,
    Xfem0=nothing,
    Xfe_bulk_val::Real=0.0,
    T_eutectic_val::Real=1213.0,
    dT_metal_val::Real=50.0,
    tkm0_val=tkm0,
    gggsolidm_val=gggsolidm,
    frictsolidm_val=frictsolidm,
    cohessolidm_val=cohessolidm,
    tenssolidm_val=tenssolidm,
    rhosolidm_val=rhosolidm,
    rhofluidm_val=rhofluidm,
    etasolidm_val=etasolidm,
    rhocpsolidm_val=rhocpsolidm,
    alphasolidm_val=alphasolidm,
    alphafluidm_val=alphafluidm,
    ksolidm_val=ksolidm,
    start_hrsolidm_val=start_hrsolidm,
    phimin_val::Real=phimin,
    phimax_val::Real=phimax,
    randomize_composition::Bool=true,
    rng::AbstractRNG=Random.default_rng(),
)
    @unpack_coords coords Nxm Nym dxm dym
    for jm in 1:1:Nxm_val, im in 1:1:Nym_val
        # calculate marker counter
        m = (jm-1) * Nym_val + im
        # define marker coordinates
        xm[m] = dxm_val/2 + (jm-1) * dxm_val
        ym[m] = dym_val/2 + (im-1) * dym_val
        # random marker position within cell
        if randomized
            xm[m] += (rand(rng)-0.5) * dxm_val
            ym[m] += (rand(rng)-0.5) * dym_val
        end
        # primary marker properties 
        rmark = distance(xm[m], ym[m], xcenter_val, ycenter_val)
        if rmark < rplanet_val
            # planet
            tm[m] = ifelse(rmark>rcrust_val, 2, 1)
            # porosity
            phim[m] = phim0_val
            if randomized && randomize_composition
                phim[m] += phim0_val * (rand(rng)-0.5)
            end
            phim[m] = clamp(phim[m], Float64(phimin_val), Float64(phimax_val))
            # matrix viscosity
            etavpm[m] = etasolidm_val[tm[m]] # * exp(-αη*phim[m]) # ∇! CHANGE!!!
            # wet solid molar fraction
            XWsolidm0[m] = XWsolidm_init_val[tm[m]]
            if randomized && randomize_composition
                XWsolidm0[m] += XWsolidm_init_val[tm[m]] * (rand(rng)-0.5)
            end
            XWsolidm0[m] = clamp(XWsolidm0[m], 0.0, 1.0)
            if Xfe_bulk !== nothing
                Xfe_bulk[m] = Xfe_bulk_val
            end
        else
            # sticky space ("air") [to have internal free surface]
            tm[m] = 3
            # porosity
            phim[m] = phimin_val
            # matrix viscosity
            etavpm[m] = etasolidm_val[tm[m]]
            # static properties for air markers
            rhototalm[m] = rhosolidm_val[tm[m]]
            rhocptotalm[m] = rhocpsolidm_val[tm[m]]
            etatotalm[m] = etasolidm_val[tm[m]]
            hrtotalm[m] = start_hrsolidm_val[tm[m]]
            ktotalm[m] = ksolidm_val[tm[m]]
            if Xfe_bulk !== nothing
                Xfe_bulk[m] = 0.0
            end
        end
        # common initialisations for all marker types
        tkm[m] = tkm0_val[tm[m]]
        inv_gggtotalm[m] = inv(gggsolidm_val[tm[m]])
        fricttotalm[m] = frictsolidm_val[tm[m]]
        cohestotalm[m] = cohessolidm_val[tm[m]]
        tenstotalm[m] = tenssolidm_val[tm[m]]
        rhofluidcur[m] = rhofluidm_val[tm[m]]
        alphasolidcur[m] = alphasolidm_val[tm[m]]
        alphafluidcur[m] = alphafluidm_val[tm[m]]
        if Xfem !== nothing
            F_fe = compute_metal_melt_fraction(
                tkm[m]; T_eutectic=T_eutectic_val, dT_metal=dT_metal_val
            )
            fe_bulk_curr = Xfe_bulk !== nothing ? Xfe_bulk[m] : 0.0
            Xfem[m] = fe_bulk_curr * F_fe
        end
        if Xfem0 !== nothing
            Xfem0[m] = Xfem !== nothing ? Xfem[m] : 0.0
        end
    end
    return nothing
end

"""
    _init_fresh_hcnspo_markers!(hcnspo_props, tm::AbstractVector{<:Integer}, marknum::Int, cfg::SimulationConfig)

Populate volatile ice (`X_ice_*_m`) and refractory (`X_refr_*_m`) arrays across all planet rock markers (`tm < 3`).
Sticky air markers (`tm == 3`) remain 0.0.
"""
function _init_fresh_hcnspo_markers!(
    hcnspo_props, tm::AbstractVector{<:Integer}, marknum::Int, cfg::SimulationConfig
)
    hcnspo_props === nothing && return nothing
    for m in 1:marknum
        if tm[m] == 1 || tm[m] == 2
            if cfg.volatile_mixture.active
                hcnspo_props.X_ice_H2O_m[m] = cfg.volatile_mixture.X_ice_H2O
                hcnspo_props.X_ice_NH3_m[m] = cfg.volatile_mixture.X_ice_NH3
                hcnspo_props.X_ice_CO2_m[m] = cfg.volatile_mixture.X_ice_CO2
                hcnspo_props.X_ice_CO_m[m] = cfg.volatile_mixture.X_ice_CO
                hcnspo_props.X_ice_CH4_m[m] = cfg.volatile_mixture.X_ice_CH4
                hcnspo_props.X_ice_N2_m[m] = cfg.volatile_mixture.X_ice_N2
                hcnspo_props.X_ice_H2S_m[m] = cfg.volatile_mixture.X_ice_H2S
                hcnspo_props.X_ice_PH3_m[m] = cfg.volatile_mixture.X_ice_PH3
            end
            if cfg.refractory.active
                hcnspo_props.X_refr_C_m[m] = cfg.refractory.f_refr_C
                hcnspo_props.X_refr_S_m[m] = cfg.refractory.f_refr_S
                hcnspo_props.X_refr_N_m[m] = cfg.refractory.f_refr_N
                hcnspo_props.X_refr_P_m[m] = cfg.refractory.f_refr_P
                hcnspo_props.X_refr_H_m[m] = cfg.refractory.f_refr_H
            end
        end
    end
    return nothing
end

"""
    define_markers!(markers::MarkerArrays; kwargs...)

Initialize properties on a `MarkerArrays` container across core and active groups.
"""
function define_markers!(
    markers::MarkerArrays;
    cfg::Union{Nothing,SimulationConfig}=nothing,
    randomized::Bool=random_markers,
    coords::GridCoordinates=default_grid_coordinates(),
    xcenter_val::Real=coords.xcenter,
    ycenter_val::Real=coords.ycenter,
    rplanet_val::Real=rplanet,
    rcrust_val::Real=rcrust,
    XWsolidm_init_val=SVector{3,Float64}([0.5, 0.5, NaN]),
    phim0_val::Real=phim0,
    Xfe_bulk_val::Real=0.0,
    T_eutectic_val::Real=1213.0,
    dT_metal_val::Real=50.0,
    tkm0_val=tkm0,
    gggsolidm_val=gggsolidm,
    frictsolidm_val=frictsolidm,
    cohessolidm_val=cohessolidm,
    tenssolidm_val=tenssolidm,
    rhosolidm_val=rhosolidm,
    rhofluidm_val=rhofluidm,
    etasolidm_val=etasolidm,
    rhocpsolidm_val=rhocpsolidm,
    alphasolidm_val=alphasolidm,
    alphafluidm_val=alphafluidm,
    ksolidm_val=ksolidm,
    start_hrsolidm_val=start_hrsolidm,
    phimin_val::Real=phimin,
    phimax_val::Real=phimax,
    randomize_composition::Bool=true,
    rng::AbstractRNG=Random.default_rng(),
)
    Xfe_bulk = haskey(markers.groups, :metal) ? markers.groups.metal.Xfe_bulk : nothing
    Xfem = haskey(markers.groups, :metal) ? markers.groups.metal.Xfem : nothing
    Xfem0 = haskey(markers.groups, :metal) ? markers.groups.metal.Xfem0 : nothing

    define_markers!(
        markers.xm,
        markers.ym,
        markers.tm,
        markers.phim,
        markers.etavpm,
        markers.rhototalm,
        markers.rhocptotalm,
        markers.etatotalm,
        markers.hrtotalm,
        markers.ktotalm,
        markers.tkm,
        markers.inv_gggtotalm,
        markers.fricttotalm,
        markers.cohestotalm,
        markers.tenstotalm,
        markers.rhofluidcur,
        markers.alphasolidcur,
        markers.alphafluidcur,
        markers.XWsolidm0;
        randomized=randomized,
        coords=coords,
        xcenter_val=xcenter_val,
        ycenter_val=ycenter_val,
        rplanet_val=rplanet_val,
        rcrust_val=rcrust_val,
        XWsolidm_init_val=XWsolidm_init_val,
        phim0_val=phim0_val,
        Xfe_bulk=Xfe_bulk,
        Xfem=Xfem,
        Xfem0=Xfem0,
        Xfe_bulk_val=Xfe_bulk_val,
        T_eutectic_val=T_eutectic_val,
        dT_metal_val=dT_metal_val,
        tkm0_val=tkm0_val,
        gggsolidm_val=gggsolidm_val,
        frictsolidm_val=frictsolidm_val,
        cohessolidm_val=cohessolidm_val,
        tenssolidm_val=tenssolidm_val,
        rhosolidm_val=rhosolidm_val,
        rhofluidm_val=rhofluidm_val,
        etasolidm_val=etasolidm_val,
        rhocpsolidm_val=rhocpsolidm_val,
        alphasolidm_val=alphasolidm_val,
        alphafluidm_val=alphafluidm_val,
        ksolidm_val=ksolidm_val,
        start_hrsolidm_val=start_hrsolidm_val,
        phimin_val=phimin_val,
        phimax_val=phimax_val,
        randomize_composition=randomize_composition,
        rng=rng,
    )

    for m in 1:length(markers)
        markers.w3d_m[m] = marker_out_of_plane_length(
            markers.xm[m], markers.ym[m], xcenter_val, ycenter_val
        )
    end

    if cfg !== nothing && haskey(markers.groups, :hcnspo)
        _init_fresh_hcnspo_markers!(markers.groups.hcnspo, markers.tm, length(markers), cfg)
    end
    if haskey(markers.groups, :water_rock)
        fill!(markers.groups.water_rock.WR_flux_m, 0.0)
    end
    if haskey(markers.groups, :hydration_history)
        for m in eachindex(markers.core.tm)
            _start_hydration_history!(markers.groups.hydration_history, markers.core, m)
        end
    end

    return nothing
end

"""
Compute chondritic metallic iron volume fraction from phase densities and metal mass fraction.

$(SIGNATURES)

Parameters
----------
rho_sol : Real
    Silicate solid density [kg/m^3].
rho_met : Real
    Metallic phase density [kg/m^3].
w_fe : Real, optional
    Bulk metallic iron mass fraction [-] (default: `X_FE_REF_CHONDRITE`).

Returns
-------
Float64
    Metallic iron volume fraction in `[0, 1]`.
"""
@inline function chondritic_phi_fe(
    rho_sol::Real, rho_met::Real; w_fe::Real=X_FE_REF_CHONDRITE
)
    rho_sol <= 0.0 && return 0.0
    w_clamped = clamp(Float64(w_fe), 0.0, 1.0)
    v_fe = w_clamped / (rho_met > 0.0 ? Float64(rho_met) : 5450.0)
    return clamp(v_fe / (v_fe + (1.0 - w_clamped) / Float64(rho_sol)), 0.0, 1.0)
end

"""
Compute marker silicate volume/mass fraction accounting for bulk metal fraction.

$(SIGNATURES)

Parameters
----------
Xfe_bulk : Union{Nothing,AbstractVector{<:Real}}
    Marker bulk metal fraction array or `nothing`.
m : Int
    Marker index.

Returns
-------
Float64
    Silicate fraction in `[0.0, 1.0]`.
"""
@inline function _marker_silicate_fraction(Xfe_bulk, m::Int)
    return if Xfe_bulk === nothing
        1.0
    else
        max(0.0, 1.0 - clamp(Float64(Xfe_bulk[m]), 0.0, 1.0))
    end
end

"""
Properties of the solid of a rock marker, which holds silicate and metal.

$(SIGNATURES)

The metal takes the share `present_metal_share(x, X)` of the solid. Density and heat capacity of
the parts add up, and the conductivity follows from [`metal_blended_conductivity`](@ref). The
metal holds its heat of fusion as extra heat capacity across its melting range. Rock without
metal gives back `silicate` to the last bit.

Under `phi_dry !== nothing`, markers with dry porosity `phi_dry[m] >= PHI_DRY_METAL_MOBILE` keep
`Xfem[m] = 0.0` so segregation acts only below that porosity limit (Neumann et al. 2012, Sect. 2.2).

# Arguments
- `m`: Marker index (`Integer`).
- `tm_m`: Rock material index (`1` or `2`, `Integer`).
- `T_m`: Marker temperature [K].
- `X_m`: Molar fraction of hydrated silicate [-].
- `F_melt`: Silicate melt fraction [-].
- `silicate`: Density `rho` [kg/m^3], volumetric heat capacity `rhocp` [J/(m^3 K)] and thermal
  conductivity `k` [W/(m K)] of the silicate, and the metal share `share` = 0 (`NamedTuple`).

# Keyword Arguments
- `phi_dry`, `pm`: Optional dry porosity [-] and pressure [Pa].
- `Xfe_bulk`, `Xfem`: Optional share of the metal, and of its molten part, in the dry solid [-].
- `coreformation_active`, `metal_partition_cfg`, `volatiles_active`, `volatiles_cfg`,
  `deltaIW_m`, `XH2Om`, `XCm`, `XNm`, `XSm`, `Xfe_H_m`, `Xfe_C_m`, `Xfe_N_m`, `Xfe_S_m`:
  Core-formation and volatile-partitioning switches and marker volatile inventories.
- `sulfur_fraction_val`, `metal_density_mode_val`, `T_eutectic_val`, `dT_metal_val`,
  `rho_metal_val`, `rho_metal_solid_val`, `L_metal_val`, `k_metal_val`, `rhocp_metal_val`,
  `rhosolidm_val`: Metallic alloy EOS, melting interval [K], densities [kg/m^3], latent heat
  [J/kg], conductivity [W/(m K)], and volumetric heat capacity [J/(m^3 K)].
- `rock_mix_active`: `true` takes melt share, melt composition and solid density of the metal from
  its iron and FeS ([`iron_sulfide_melt`](@ref)), with its sulfur in `Xfe_S_m` [ppm].

# Mutates
- `Xfem[m]`, 0 without core formation and metal partitioning, and the volatile partitioning
  arrays with metal partitioning.

# Returns
- `NamedTuple`: `rho`, `rhocp`, `k` of the solid and the `share` of the metal in it [-]

# Throws
- `DomainError`: If `Xfe_bulk[m]` is outside `[0, 1]` or non-finite, or if blending helper
  arguments violate physical bounds.
"""
function _marker_solid_with_metal!(
    m::Integer,
    tm_m::Integer,
    T_m::Real,
    X_m::Real,
    F_melt::Real,
    silicate::NamedTuple;
    phi_dry,
    pm,
    Xfe_bulk,
    Xfem,
    coreformation_active::Bool,
    metal_partition_cfg::Union{Nothing,MetalPartitionConfig},
    volatiles_active::Bool,
    volatiles_cfg::Union{Nothing,VolatilesConfig},
    deltaIW_m,
    XH2Om,
    XCm,
    XNm,
    XSm,
    Xfe_H_m,
    Xfe_C_m,
    Xfe_N_m,
    Xfe_S_m,
    sulfur_fraction_val::Real,
    metal_density_mode_val::Symbol,
    T_eutectic_val::Real,
    dT_metal_val::Real,
    rho_metal_val::Real,
    rho_metal_solid_val::Real,
    L_metal_val::Real,
    k_metal_val::Real,
    rhocp_metal_val::Real,
    rhosolidm_val,
    rock_mix_active::Bool,
)
    Xfem === nothing || (Xfem[m] = 0.0)
    Xfe_bulk === nothing && return silicate
    share = present_metal_share(Xfe_bulk[m], X_m)
    iszero(share) && return silicate
    metal_partition_active = metal_partition_cfg !== nothing && metal_partition_cfg.active
    # The interval of 1 melting reaction, or the phase diagram of iron with the FeS of the marker
    melt = if rock_mix_active
        iron_sulfide_melt(T_m, Xfe_S_m[m] * 1.0e-6; dT_metal=dT_metal_val)
    else
        F = compute_metal_melt_fraction(T_m; T_eutectic=T_eutectic_val, dT_metal=dT_metal_val)
        melting = T_eutectic_val <= T_m <= T_eutectic_val + dT_metal_val
        (; F, w_S=sulfur_fraction_val, dF_dT=melting ? 1.0 / dT_metal_val : 0.0)
    end
    F_fe = melt.F
    if Xfem !== nothing &&
        (coreformation_active || metal_partition_active) &&
        _metal_mobile_marker(tm_m, phi_dry, m)
        molten = if rock_mix_active
            molten_metal_share(Xfe_S_m[m] * 1.0e-6, melt)
        else
            F_fe
        end
        Xfem[m] = Xfe_bulk[m] * molten
    end

    if metal_partition_active &&
        volatiles_active &&
        tm_m <= 2 &&
        F_fe > 0.0 &&
        XH2Om !== nothing &&
        Xfe_H_m !== nothing &&
        Xfe_C_m !== nothing &&
        Xfe_N_m !== nothing &&
        Xfe_S_m !== nothing
        P_val_equil = pm === nothing ? 0.0 : max(0.0, pm[m])
        fO2_val = if deltaIW_m !== nothing
            deltaIW_m[m]
        elseif volatiles_cfg !== nothing
            volatiles_cfg.fO2_delta_IW
        else
            -1.0
        end
        equilibrate_metal_silicate_volatiles!(
            m,
            F_fe,
            F_melt,
            T_m,
            P_val_equil,
            fO2_val,
            Xfe_bulk,
            Xfem !== nothing ? Xfem : zeros(Float64, length(Xfe_bulk)),
            XH2Om,
            XCm,
            XNm,
            # The sulfur of a mix is that of its FeS, which gives none to the silicate melt
            rock_mix_active ? nothing : XSm,
            Xfe_H_m,
            Xfe_C_m,
            Xfe_N_m,
            Xfe_S_m,
            metal_partition_cfg;
            rho_silicate=rhosolidm_val[1],
            rho_metal=if rock_mix_active
                metal_phase_density(Xfe_S_m[m] * 1.0e-6)
            else
                rho_metal_val
            end,
            S_melt_ppm=rock_mix_active ? 1.0e6 * melt.w_S : nothing,
            equilibration_fraction=metal_partition_cfg.equilibration_rate,
        )
    end

    rho_liq = if metal_density_mode_val !== :constant
        P_val = pm === nothing ? 0.0 : max(0.0, pm[m])
        w_S_eff =
            if !rock_mix_active &&
                metal_partition_active &&
                metal_partition_cfg.dynamic_sulfur_density &&
                Xfe_S_m !== nothing
                clamp(Xfe_S_m[m] * 1.0e-6, 0.0, 0.40)
            else
                melt.w_S
            end
        compute_liquid_metal_density(w_S_eff; T=T_m, P=P_val, law=metal_density_mode_val)
    else
        rho_metal_val
    end
    rho_metal_solid, rho = if rock_mix_active
        # The share counts the metal as solid; its melt takes more volume with the same mass
        rho_solid = metal_phase_density(Xfe_S_m[m] * 1.0e-6)
        growth =
            rho_solid * F_fe * (1.0 / rho_liq - 1.0 / metal_phase_density(melt.w_S))
        rho_solid,
        metal_blended_density(silicate.rho, rho_solid, share) / (1.0 + share * growth)
    else
        rho_metal_local = (1.0 - F_fe) * rho_metal_solid_val + F_fe * rho_liq
        rho_metal_solid_val, metal_blended_density(silicate.rho, rho_metal_local, share)
    end
    rhocp_eff_metal = rhocp_metal_val + rho_metal_solid * L_metal_val * melt.dF_dT
    return (;
        rho,
        rhocp=metal_blended_heat_capacity(silicate.rhocp, rhocp_eff_metal, share),
        k=metal_blended_conductivity(silicate.k, k_metal_val, share),
        share,
    )
end

"""
Update normative accessory mineral mass fractions on a rock marker.

# Arguments
- `m`: Marker index (`Integer`).
- `T_m`: Marker temperature [K].
- `Xfe_bulk`: Optional marker bulk metal volume fraction vector [-].
- `Xfe_S_m`: Optional metallic sulfur abundance vector [ppm].
- `Xfe_C_m`: Optional metallic carbon abundance vector [ppm].
- `Xfe_N_m`: Optional metallic nitrogen abundance vector [ppm].
- `phase_tracking_cfg`: Accessory mineral phase-tracking configuration.

# Keyword Arguments
- `Xmin_troilite_m`, `Xmin_schreibersite_m`, `Xmin_cohenite_m`, `Xmin_graphite_m`,
  `Xmin_nitride_m`, `Xmin_metal_matrix_m`: Marker normative mineral mass fraction vectors [-].
- `rock_mix_active`: `true` melts the metal by the phase diagram of iron and FeS
  ([`iron_sulfide_melt`](@ref)), over the interval `dT_metal` [K] of 1 reaction.

# Mutates
- Normative mineral mass fraction vectors at index `m`.

# Returns
- `nothing`

# Throws
- `DomainError`: If underlying `compute_normative_mineral_assemblage` inputs are invalid.
"""
function _update_marker_normative_phases!(
    m::Integer,
    T_m::Real,
    Xfe_bulk,
    Xfe_S_m,
    Xfe_C_m,
    Xfe_N_m,
    phase_tracking_cfg::PhaseTrackingConfig;
    Xmin_troilite_m,
    Xmin_schreibersite_m,
    Xmin_cohenite_m,
    Xmin_graphite_m,
    Xmin_nitride_m,
    Xmin_metal_matrix_m,
    rock_mix_active::Bool=false,
    dT_metal::Real=50.0,
)
    fe_frac = Xfe_bulk !== nothing ? Xfe_bulk[m] : 0.0
    if fe_frac > 0.0
        T_safe = max(0.0, T_m)
        w_S = Xfe_S_m !== nothing ? max(0.0, Xfe_S_m[m] * 1.0e-6) : 0.0
        w_C = Xfe_C_m !== nothing ? max(0.0, Xfe_C_m[m] * 1.0e-6) : 0.0
        w_N = Xfe_N_m !== nothing ? max(0.0, Xfe_N_m[m] * 1.0e-6) : 0.0
        w_P = max(0.0, phase_tracking_cfg.bulk_P_ppm * 1.0e-6)
        res_min = compute_normative_mineral_assemblage(
            T_safe,
            w_S,
            w_C,
            w_N,
            w_P,
            phase_tracking_cfg;
            mix_melt=rock_mix_active ? iron_sulfide_melt(T_safe, w_S; dT_metal) : nothing,
        )
        Xmin_troilite_m[m] = res_min.w_troilite
        Xmin_schreibersite_m[m] = res_min.w_schreibersite
        Xmin_cohenite_m[m] = res_min.w_cohenite
        Xmin_graphite_m[m] = res_min.w_graphite
        Xmin_nitride_m[m] = res_min.w_nitride
        Xmin_metal_matrix_m[m] = res_min.w_metal_matrix
    else
        Xmin_troilite_m[m] = 0.0
        Xmin_schreibersite_m[m] = 0.0
        Xmin_cohenite_m[m] = 0.0
        Xmin_graphite_m[m] = 0.0
        Xmin_nitride_m[m] = 0.0
        Xmin_metal_matrix_m[m] = 0.0
    end
    return nothing
end

"""
    _cell_center_darcy_flux(qxD, qyD, i_c, j_c) -> Tuple{Float64,Float64}

Evaluate the cell-centered Darcy flux `(q_x, q_y)` [m s^-1] for grid cell `(i_c, j_c)`
surrounding P-node `(i_c + 1, j_c + 1)` by averaging its bounding staggered Vx and Vy faces.

# Arguments
- `qxD`: Staggered x-face Darcy flux array [m s^-1].
- `qyD`: Staggered y-face Darcy flux array [m s^-1].
- `i_c`: Row cell index (`Int`, `1 <= i_c <= Ny - 1`).
- `j_c`: Column cell index (`Int`, `1 <= j_c <= Nx - 1`).

# Returns
- `Tuple{Float64,Float64}`: Cell-centered Darcy flux components `(q_x, q_y)` [m s^-1].
"""
@inline function _cell_center_darcy_flux(
    qxD::AbstractMatrix{<:Real}, qyD::AbstractMatrix{<:Real}, i_c::Int, j_c::Int
)
    i_x = clamp(i_c + 1, 1, size(qxD, 1))
    j_x1 = clamp(j_c, 1, size(qxD, 2))
    j_x2 = clamp(j_c + 1, 1, size(qxD, 2))
    q_x = 0.5 * (Float64(qxD[i_x, j_x1]) + Float64(qxD[i_x, j_x2]))

    i_y1 = clamp(i_c, 1, size(qyD, 1))
    i_y2 = clamp(i_c + 1, 1, size(qyD, 1))
    j_y = clamp(j_c + 1, 1, size(qyD, 2))
    q_y = 0.5 * (Float64(qyD[i_y1, j_y]) + Float64(qyD[i_y2, j_y]))
    return q_x, q_y
end

"""
Apply subgrid hydrothermal convection conductivity closure to rock marker `m`.

$(SIGNATURES)

# Arguments
- `m`: Marker index (`Integer`).
- `tm_m`: Marker material phase index (`Integer`).
- `T_m`: Marker temperature [K].
- `phi_m`: Marker porosity [-].
- `k_lattice`: Conductive matrix-fluid baseline thermal conductivity [W/(m K)].
- `ktotalm`: Marker effective thermal conductivity array, updated in place [W/(m K)].
- `k_hydro_m`: Optional dedicated per-marker previous hydrothermal enhancement ratio `k_eff / k_cond` [-].
- `hydrothermal_cfg`: Subgrid hydrothermal closure configuration (`HydrothermalConfig`).
- `tmfluidphase_val`: Pore-ice melting onset temperature [K].
- `phim0_val`: Reference Kozeny-Carman porosity [-].
- `xm`, `ym`: Optional marker coordinate arrays [m].
- `coords`: Staggered grid coordinates (`GridCoordinates`).
- `rplanet_val`, `M_planet_val`, `rcore_val`: Optional planet radius [m], mass [kg], and core radius [m].
- `qxD_val`, `qyD_val`: Optional staggered Vx and Vy Darcy flux arrays [m/s].
- `xcenter_val`, `ycenter_val`: Optional planetesimal centre coordinates [m].
- `use_max_with_current`: Keep `max(ktotalm[m], k_hydro)` when soft turbulence is active (`Bool`).

# Returns
- `nothing`

# Throws
- `DomainError`: If temperature, porosity, conductivity, or closure parameters violate physical bounds.
"""
function _apply_marker_hydrothermal!(
    m,
    tm_m,
    T_m,
    phi_m,
    k_lattice,
    ktotalm;
    k_hydro_m=nothing,
    hydrothermal_cfg::HydrothermalConfig,
    tmfluidphase_val::Real=tmfluidphase,
    phim0_val::Real=phim0,
    xm=nothing,
    ym=nothing,
    coords::GridCoordinates=default_grid_coordinates(),
    rplanet_val=nothing,
    M_planet_val=nothing,
    rcore_val=nothing,
    qxD_val=nothing,
    qyD_val=nothing,
    xcenter_val=nothing,
    ycenter_val=nothing,
    use_max_with_current::Bool=false,
)
    g_hydro = nothing
    H_eff_hydro = hydrothermal_cfg.H_layer
    Pe_cell_hydro = 0.0
    hydro_marker_active = true

    if xm !== nothing && ym !== nothing && rplanet_val !== nothing
        xc = xcenter_val !== nothing ? Float64(xcenter_val) : coords.xcenter
        yc = ycenter_val !== nothing ? Float64(ycenter_val) : coords.ycenter
        r_m = hypot(xm[m] - xc, ym[m] - yc)
        R_pl = Float64(rplanet_val)

        if hydrothermal_cfg.dynamic_gravity && R_pl > 0.0
            g_surf = if M_planet_val !== nothing && M_planet_val > 0.0
                G * Float64(M_planet_val) / (R_pl^2)
            else
                hydrothermal_cfg.gravity
            end
            g_hydro = compute_local_radial_gravity(r_m, R_pl, g_surf)
        end

        if hydrothermal_cfg.dynamic_layer_depth && R_pl > 0.0
            R_base_val = rcore_val !== nothing ? Float64(rcore_val) : 0.0
            H_eff_hydro = compute_hydrothermal_layer_thickness(
                r_m,
                R_pl;
                R_base=R_base_val,
                H_max=hydrothermal_cfg.H_layer,
                H_min=hydrothermal_cfg.H_layer_min,
            )
        end

        is_in_core =
            rcore_val !== nothing && Float64(rcore_val) > 0.0 && r_m <= Float64(rcore_val)
        hydro_marker_active = !is_in_core

        if hydrothermal_cfg.dynamic_peclet &&
            qxD_val !== nothing &&
            qyD_val !== nothing &&
            coords.dx > 0.0 &&
            coords.dy > 0.0
            dl_min = min(coords.dx, coords.dy)
            j_c = clamp(floor(Int, xm[m] / coords.dx) + 1, 1, max(1, coords.Nx - 1))
            i_c = clamp(floor(Int, ym[m] / coords.dy) + 1, 1, max(1, coords.Ny - 1))
            q_x, q_y = _cell_center_darcy_flux(qxD_val, qyD_val, i_c, j_c)
            v_darcy = hypot(q_x, q_y)
            rho_f_val = compute_rhofluid(
                T_m,
                hydrothermal_cfg.rho_fluid_ref,
                hydrothermal_cfg.alpha_fluid,
                hydrothermal_cfg.T_surface_ref,
            )
            Pe_cell_hydro = compute_cell_peclet_number(
                v_darcy, dl_min, k_lattice, rho_f_val, hydrothermal_cfg.cp_fluid
            )
        end
    end

    g_eff = g_hydro !== nothing ? Float64(g_hydro) : hydrothermal_cfg.gravity
    can_convect =
        hydro_marker_active &&
        hydrothermal_cfg.active &&
        tm_m < 3 &&
        T_m > tmfluidphase_val &&
        T_m > hydrothermal_cfg.T_surface_ref &&
        phi_m > 0.0 &&
        g_eff > 0.0 &&
        k_lattice > 0.0
    k_prev_arg =
        if can_convect &&
            k_hydro_m !== nothing &&
            isfinite(k_hydro_m[m]) &&
            k_hydro_m[m] > 0.0
            k_hydro_m[m] * k_lattice
        else
            nothing
        end

    k_hydro = apply_hydrothermal_convection_closure(
        k_lattice,
        T_m,
        phi_m,
        tm_m;
        cfg=hydrothermal_cfg,
        tmfluidphase_val=tmfluidphase_val,
        gravity=g_hydro,
        H_eff=H_eff_hydro,
        Pe_cell=Pe_cell_hydro,
        k_prev=k_prev_arg,
        active=hydro_marker_active,
        phim0=phim0_val,
    )
    if k_hydro_m !== nothing
        k_hydro_m[m] = can_convect ? (k_hydro / k_lattice) : 0.0
    end
    ktotalm[m] = use_max_with_current ? max(ktotalm[m], k_hydro) : k_hydro
    return nothing
end

"""
Compute properties of given marker and save them to corresponding arrays.

$(SIGNATURES)

# Details

    - m: marker number
    - tm: type of markers
    - tkm: temperature of markers
    - rhototalm: total density of markers
    - rhocptotalm: total volumetric heat capacity of markers
    - etatotalm: total viscosity of markers
    - hrtotalm: total radiogenic heat production of markers
    - ktotalm: total thermal conductivity of markers
    - tkm_rhocptotalm: total thermal energy of markers
    - etafluidcur_inv_kphim: (fluid viscosity)/permeability of markers
    - hrsolidm: vector of radiogenic heat production of solid materials
    - hrfluidm: vector of radiogenic heat production of fluid materials
    - phim: porosity of markers
    - XWˢm₀: previous wet solid molar fraction of markers
    - mode: marker property computation mode
        - 1: dynamic, based on (Touloukian, 1970; Hobbs, 1974;
             Travis and Schubert, 2005)
        - 2: constant parameter rhocpfluidm

# Returns

    - nothing

# Throws
- `ArgumentError`: if `rock_mix_active` is true and `Xfe_S_m` is absent.
"""
function compute_marker_properties!(
    m,
    tm,
    tkm,
    rhototalm,
    rhocptotalm,
    etatotalm,
    hrtotalm,
    ktotalm,
    tkm_rhocptotalm,
    etafluidcur_inv_kphim,
    hrsolidm,
    hrfluidm,
    phim,
    XWˢm₀,
    mode,
    rhofluidcur=nothing;
    thermal_buoyancy::Bool=true,
    alphafluid=nothing,
    tmfluidphase_val::Real=tmfluidphase,
    rho_ice_val::Real=ρH₂Oᶠ,
    reaction_active::Bool=false,
    fluid_viscosity_mode::Symbol=:arrhenius,
    fluid_viscosity_Ea::Real=15.0e3,
    fluid_viscosity_T0::Real=293.15,
    fluid_viscosity_eta0::Real=1.0e-3,
    pm=nothing,
    Fm=nothing,
    melting_active::Bool=false,
    T_solidus_val=nothing,
    T_liquidus_val=nothing,
    L_melt_val::Real=4.0e5,
    rho_melt_val::Real=2800.0,
    alpha_eta_val::Real=28.0,
    phi_crit_val::Real=0.4,
    eta_melt_val::Real=10.0,
    etamin::Real=1.0e12,
    etamax::Real=1.0e23,
    dpdt_clapeyron_val::Real=0.0,
    soft_turbulence::Bool=false,
    turb_exponent_val::Real=1.0 / 3.0,
    eta_fluid_silicate_val::Real=100.0,
    F_turb_start_val::Real=0.30,
    F_turb_end_val::Real=0.50,
    dT_turb_min_val::Real=10.0,
    T_surface_ref_val::Real=300.0,
    k_turb_cutoff_val::Real=1.0e6,
    k_turb_floor_val::Real=1.0e-3,
    tmsolidphase_val::Real=1400.0,
    Xfe_bulk=nothing,
    Xfem=nothing,
    coreformation_active::Bool=false,
    hrmetalm=nothing,
    sulfur_fraction_val::Real=0.31,
    metal_density_mode_val::Symbol=:sanloup2000,
    T_eutectic_val::Real=1213.0,
    dT_metal_val::Real=50.0,
    rho_metal_val::Real=5450.0,
    rho_metal_solid_val::Real=5700.0,
    L_metal_val::Real=2.7e5,
    k_metal_val::Real=30.0,
    rhocp_metal_val::Real=4.0e6,
    rock_mix_active::Bool=false,
    volatiles_active::Bool=false,
    volatiles_cfg::Union{Nothing,VolatilesConfig}=nothing,
    retention_cfg::Union{Nothing,RetentionConfig}=nothing,
    XH2Om=nothing,
    XCm=nothing,
    XNm=nothing,
    XSm=nothing,
    metal_partition_cfg::Union{Nothing,MetalPartitionConfig}=nothing,
    Xfe_H_m=nothing,
    Xfe_C_m=nothing,
    Xfe_N_m=nothing,
    Xfe_S_m=nothing,
    phase_tracking_cfg::Union{Nothing,PhaseTrackingConfig}=nothing,
    Xmin_troilite_m=nothing,
    Xmin_schreibersite_m=nothing,
    Xmin_cohenite_m=nothing,
    Xmin_graphite_m=nothing,
    Xmin_nitride_m=nothing,
    Xmin_metal_matrix_m=nothing,
    hydrothermal_active::Bool=false,
    hydrothermal_cfg::Union{Nothing,HydrothermalConfig}=nothing,
    k_hydro_m=nothing,
    magma_transport_active::Bool=false,
    magma_degassing_active::Bool=false,
    track_depletion::Bool=false,
    F_extract_m=nothing,
    deltaIW_m=nothing,
    gas_m::Union{Nothing,AbstractVector{Float64}}=nothing,
    xm=nothing,
    ym=nothing,
    coords::GridCoordinates=default_grid_coordinates(),
    rplanet_val=nothing,
    M_planet_val=nothing,
    rcore_val=nothing,
    qxD_val=nothing,
    qyD_val=nothing,
    xcenter_val=nothing,
    ycenter_val=nothing,
    kphim0_val=kphim0,
    phim0_val::Real=phim0,
    etafluidm_val=etafluidm,
    rhofluidm_val=rhofluidm,
    etasolidm_val=etasolidm,
    etasolidmm_val=etasolidmm,
    rhocpsolidm_val=rhocpsolidm,
    rhocpfluidm_val=rhocpfluidm,
    rhosolidm_val=rhosolidm,
    alphafluidm_val=alphafluidm,
    ksolidm_val=ksolidm,
    kfluidm_val=kfluidm,
    compute_hr::Bool=true,
    phimax_val::Real=phimax,
    phi_dry=nothing,
)
    rock_mix_active &&
        Xfe_S_m === nothing &&
        throw(
            ArgumentError("A mix of iron and FeS needs the sulfur of the metal (Xfe_S_m)")
        )
    if tm[m] < 3
        # rocks
        XDˢm₀ = 1.0 - XWˢm₀[m]
        rhosolidm0 = (MD + MH₂O*XWˢm₀[m]) / (VDˢ*XDˢm₀ + VWˢ*XWˢm₀[m]) # (16.161)
        alpha_val = if alphafluid === nothing
            alphafluidm_val[tm[m]]
        else
            (alphafluid isa Real ? alphafluid : alphafluid[tm[m]])
        end
        rhofluidm0 = ifelse(
            tkm[m] > tmfluidphase_val,
            compute_rhofluid(
                tkm[m],
                rhofluidm_val[tm[m]],
                alpha_val,
                tmfluidphase_val;
                thermal_buoyancy=thermal_buoyancy,
            ),
            Float64(rho_ice_val),
        ) # (16.162)
        if rhofluidcur !== nothing
            rhofluidcur[m] = rhofluidm0
        end

        rhosolid_eff = rhosolidm0
        rhocpsolid_eff = rhocpsolidm_val[tm[m]]
        etasolidcur_raw = ifelse(
            tkm[m] > tmsolidphase_val, etasolidmm_val[tm[m]], etasolidm_val[tm[m]]
        )
        etasolidcur = etasolidcur_raw
        F_melt = 0.0

        if melting_active
            T_sol = T_solidus_val === nothing ? 1400.0 : T_solidus_val[tm[m]]
            T_liq = T_liquidus_val === nothing ? 1800.0 : T_liquidus_val[tm[m]]
            P_val = pm === nothing ? 0.0 : max(0.0, pm[m])
            F_melt = compute_melt_fraction(
                tkm[m], P_val, tm[m]; T_sol=T_sol, T_liq=T_liq, dpdt=dpdt_clapeyron_val
            )
            if magma_transport_active && track_depletion && F_extract_m !== nothing
                F_melt = clamp(F_melt - F_extract_m[m], 0.0, 1.0)
            end
            if Fm !== nothing
                Fm[m] = F_melt
            end
            rhosolid_eff = (1.0 - F_melt) * rhosolidm0 + F_melt * rho_melt_val
            rhocpsolid_eff = rhocp_apparent_silicate(
                tkm[m],
                P_val,
                rhocpsolidm_val[tm[m]],
                rhosolidm0,
                tm[m];
                T_sol=T_sol,
                T_liq=T_liq,
                L_melt=L_melt_val,
                active=true,
                dpdt=dpdt_clapeyron_val,
            )
            etasolidcur = compute_melt_weakened_viscosity(
                etasolidcur,
                F_melt,
                tm[m];
                alpha_eta=alpha_eta_val,
                phi_crit=phi_crit_val,
                eta_melt=eta_melt_val,
                etamin=etamin,
                etamax=etamax,
            )

            if volatiles_active &&
                !magma_degassing_active &&
                F_melt > 0.0 &&
                XH2Om !== nothing &&
                volatiles_cfg !== nothing
                rho_sil_ex = rhosolidm_val[1] * _marker_silicate_fraction(Xfe_bulk, m)
                dw = update_single_marker_volatile_exsolution!(
                    m,
                    F_melt,
                    P_val,
                    tkm[m],
                    XH2Om,
                    nothing,
                    nothing,
                    nothing,
                    phim,
                    volatiles_cfg;
                    rhosolid=rho_sil_ex,
                    rhofluid=rhofluidm_val[tm[m]],
                    phimax=phimax_val,
                    retention_cfg=retention_cfg,
                    delta_IW=deltaIW_m !== nothing ? deltaIW_m[m] : nothing,
                )
                if gas_m !== nothing
                    gas_m[m] = dw * rho_sil_ex / max(rhofluidm_val[tm[m]], 100.0)
                end
            end
        elseif Fm !== nothing
            Fm[m] = 0.0
        end

        k_silicate = compute_ksolidm(tkm[m], mode; ksolidm=ksolidm_val)
        silicate = (; rho=rhosolid_eff, rhocp=rhocpsolid_eff, k=k_silicate, share=0.0)
        solid = _marker_solid_with_metal!(
            m,
            tm[m],
            tkm[m],
            XWˢm₀[m],
            F_melt,
            silicate;
            phi_dry=phi_dry,
            pm=pm,
            Xfe_bulk=Xfe_bulk,
            Xfem=Xfem,
            coreformation_active=coreformation_active,
            metal_partition_cfg=metal_partition_cfg,
            volatiles_active=volatiles_active,
            volatiles_cfg=volatiles_cfg,
            deltaIW_m=deltaIW_m,
            XH2Om=XH2Om,
            XCm=XCm,
            XNm=XNm,
            XSm=XSm,
            Xfe_H_m=Xfe_H_m,
            Xfe_C_m=Xfe_C_m,
            Xfe_N_m=Xfe_N_m,
            Xfe_S_m=Xfe_S_m,
            sulfur_fraction_val=sulfur_fraction_val,
            metal_density_mode_val=metal_density_mode_val,
            T_eutectic_val=T_eutectic_val,
            dT_metal_val=dT_metal_val,
            rho_metal_val=rho_metal_val,
            rho_metal_solid_val=rho_metal_solid_val,
            L_metal_val=L_metal_val,
            k_metal_val=k_metal_val,
            rhocp_metal_val=rhocp_metal_val,
            rhosolidm_val=rhosolidm_val,
            rock_mix_active=rock_mix_active,
        )
        rhototalm[m] = total(solid.rho, rhofluidm0, phim[m])
        rhocptotalm[m] = total(
            solid.rhocp,
            compute_rhocpfluidm(
                tkm[m],
                mode;
                rhocpfluidm=rhocpfluidm_val,
                tmfluidphase=tmfluidphase_val,
                rho_ice=rho_ice_val,
            ),
            phim[m],
        )
        etafluidcur = compute_fluid_viscosity(
            tkm[m],
            tm[m];
            mode=fluid_viscosity_mode,
            eta0=fluid_viscosity_eta0,
            eta_ice=etafluidm_val[tm[m]],
            eta_air=etafluidm_val[tm[m]],
            Ea=fluid_viscosity_Ea,
            T0=fluid_viscosity_T0,
            tmfluidphase=tmfluidphase_val,
        )
        etatotalm[m] = max(etamin, etasolidcur, etafluidcur)
        # In a run with metal hydrated silicate counts its volume also without reactions
        hydrated = reaction_active || Xfe_bulk !== nothing
        f_D = if compute_hr && hydrated && phi_dry === nothing
            anhydrous_silicate_volume_fraction(clamp(XWˢm₀[m], 0.0, 1.0))
        else
            1.0
        end
        if compute_hr
            hr_silicate = hrsolidm[tm[m]] * f_D
            hr_solid = if hrmetalm === nothing
                (1.0 - solid.share) * hr_silicate
            elseif Xfe_bulk === nothing && !coreformation_active
                # Chondritic share of iron for rock without a metal array
                phi_fe = chondritic_phi_fe(rhosolidm_val[tm[m]], rho_metal_val)
                ((1.0 - phi_fe) * hrsolidm[tm[m]] + phi_fe * hrmetalm[tm[m]]) * f_D
            else
                (1.0 - solid.share) * hr_silicate + solid.share * hrmetalm[tm[m]]
            end
            hrtotalm[m] = if phi_dry === nothing
                total(hr_solid, hrfluidm[tm[m]], phim[m])
            else
                hr_solid * (1.0 - phi_dry[m])
            end
        end
        k_lattice = if phi_dry === nothing
            ktotal(
                solid.k,
                compute_kfluidm(
                    tkm[m], mode; kfluidm=kfluidm_val, tmfluidphase=tmfluidphase_val
                ),
                phim[m],
            )
        else
            # Dry porous rock (Henke et al. 2012): no pore-fluid term
            k_porous(solid.k, phi_dry[m])
        end
        ktotalm[m] = k_lattice
        if phi_dry !== nothing
            rhototalm[m] = solid.rho * (1.0 - phi_dry[m])
            rhocptotalm[m] = solid.rhocp * (1.0 - phi_dry[m])
        end
        if melting_active && soft_turbulence
            eta_fluid = if F_melt <= F_turb_start_val
                etasolidcur
            else
                xi_mush = clamp(
                    (F_melt - F_turb_start_val) / (F_turb_end_val - F_turb_start_val),
                    0.0,
                    1.0,
                )
                log_eta =
                    (1.0 - xi_mush) * log(etasolidcur) +
                    xi_mush * log(eta_fluid_silicate_val)
                exp(log_eta)
            end
            ktotalm[m] = regularized_soft_turbulence_conductivity(
                k_lattice,
                etatotalm[m],
                eta_fluid,
                F_melt,
                tkm[m],
                T_surface_ref_val;
                turb_exponent=turb_exponent_val,
                F_start=F_turb_start_val,
                F_end=F_turb_end_val,
                dT_min=dT_turb_min_val,
                k_floor=k_turb_floor_val,
                k_cutoff=k_turb_cutoff_val,
            )
        end
        if hydrothermal_active && hydrothermal_cfg !== nothing && hydrothermal_cfg.active
            _apply_marker_hydrothermal!(
                m,
                tm[m],
                tkm[m],
                phim[m],
                k_lattice,
                ktotalm;
                k_hydro_m=k_hydro_m,
                hydrothermal_cfg=hydrothermal_cfg,
                tmfluidphase_val=tmfluidphase_val,
                phim0_val=phim0_val,
                xm=xm,
                ym=ym,
                coords=coords,
                rplanet_val=rplanet_val,
                M_planet_val=M_planet_val,
                rcore_val=rcore_val,
                qxD_val=qxD_val,
                qyD_val=qyD_val,
                xcenter_val=xcenter_val,
                ycenter_val=ycenter_val,
                use_max_with_current=(melting_active && soft_turbulence),
            )
        end
        if phase_tracking_cfg !== nothing &&
            phase_tracking_cfg.active &&
            Xmin_troilite_m !== nothing
            _update_marker_normative_phases!(
                m,
                tkm[m],
                Xfe_bulk,
                Xfe_S_m,
                Xfe_C_m,
                Xfe_N_m,
                phase_tracking_cfg;
                Xmin_troilite_m=Xmin_troilite_m,
                Xmin_schreibersite_m=Xmin_schreibersite_m,
                Xmin_cohenite_m=Xmin_cohenite_m,
                Xmin_graphite_m=Xmin_graphite_m,
                Xmin_nitride_m=Xmin_nitride_m,
                Xmin_metal_matrix_m=Xmin_metal_matrix_m,
                rock_mix_active,
                dT_metal=dT_metal_val,
            )
        end
    else
        # sticky air
        if Fm !== nothing
            Fm[m] = 0.0
        end
        if Xfem !== nothing
            Xfem[m] = 0.0
        end
        if Xmin_troilite_m !== nothing
            Xmin_troilite_m[m] = 0.0
            Xmin_schreibersite_m[m] = 0.0
            Xmin_cohenite_m[m] = 0.0
            Xmin_graphite_m[m] = 0.0
            Xmin_nitride_m[m] = 0.0
            Xmin_metal_matrix_m[m] = 0.0
        end
        etafluidcur = etafluidm_val[tm[m]]
        if rhofluidcur !== nothing
            rhofluidcur[m] = rhofluidm_val[tm[m]]
        end
    end
    # common for rocks and air
    tkm_rhocptotalm[m] = tkm[m] * rhocptotalm[m]
    # kphim[m] = kphi(kphim0[tm[m]], phim[m])
    # etafluidcur_inv_kphim[m] = etafluidcur[m] * inv(kphim[m])
    etafluidcur_inv_kphim[m] = ηᶠcur_inv_kᵠ(
        kphim0_val[tm[m]], phim[m], etafluidcur; phim0=phim0_val
    )
    return nothing
end # function compute_marker_properties!

"""
Update marker viscoplastic viscosity based on basic node yielding status and
marker temperature- and material-based viscosity.

$(SIGNATURES)

# Details

    - m: marker number
    - xm: x-coordinates of markers
    - ym: y-coordinates of markers
    - tm: type of markers
    - tkm: temperature of markers
    - etatotalm: total viscosity of markers
    - etavpm: matrix viscosity of markers
    - YNY: plastic yielding node property at basic nodes
    - YNY_inv_ETA: inverse viscoplastic viscosity at yielding basic nodes

# Returns

    -nothing
"""
function update_marker_viscosity!(
    m,
    xm,
    ym,
    tm,
    tkm,
    etatotalm,
    etavpm,
    YNY,
    YNY_inv_ETA;
    coords::GridCoordinates=default_grid_coordinates(),
    Fm=nothing,
    melting_active::Bool=false,
    alpha_eta_val::Real=28.0,
    phi_crit_val::Real=0.4,
    eta_melt_val::Real=10.0,
    etamin::Real=1.0e12,
    etamax::Real=1.0e23,
    tmsolidphase::Real=1400.0,
    tmfluidphase::Real=273.0,
    etasolidm=etasolidm,
    etasolidmm=etasolidmm,
    etafluidm=etafluidm,
    etafluidmm=etafluidmm,
)
    @unpack_coords coords x y dx dy jmin_basic jmax_basic imin_basic imax_basic
    @inbounds i, j, weights = fix_weights(
        xm[m],
        ym[m],
        x_val,
        y_val,
        dx_val,
        dy_val,
        jmin_basic_val,
        jmax_basic_val,
        imin_basic_val,
        imax_basic_val,
    )
    @inbounds if tm[m] < 3
        # rocks: update etatotalm[m] based on current marker temperature
        eta_rock = etatotal_rocks(
            tkm[m],
            tm[m];
            etamin=etamin,
            tmsolidphase=tmsolidphase,
            tmfluidphase=tmfluidphase,
            etasolidm=etasolidm,
            etasolidmm=etasolidmm,
            etafluidm=etafluidm,
            etafluidmm=etafluidmm,
            melting_active=melting_active,
        )
        if melting_active && Fm !== nothing
            eta_rock = compute_melt_weakened_viscosity(
                eta_rock,
                Fm[m],
                tm[m];
                alpha_eta=alpha_eta_val,
                phi_crit=phi_crit_val,
                eta_melt=eta_melt_val,
                etamin=etamin,
                etamax=etamax,
            )
        end
        etatotalm[m] = eta_rock
        # else
        # air: constant etatotalm[m]=etasolidm[tm[m]] as initialized
        # pass
    end
    if any(!iszero, grid_vector(i, j, YNY))
        interpolate_to_marker!(m, i, j, weights, etavpm, YNY_inv_ETA)
        @inbounds etavpm[m] = inv(etavpm[m])
        @inbounds etavpm[m] = ifelse(etavpm[m]>etatotalm[m], etatotalm[m], etavpm[m])
    else
        @inbounds etavpm[m] = etatotalm[m]
    end
    return nothing
end

"""
Set up properties to be interpolated from markers to staggered grid.

$(SIGNATURES)

# Details

    - nothing

# Returns

    - ETA0SUM: interpolation of ETA0 at basic nodes
    - ETASUM: interpolation of ETA at basic nodes
    - GGGSUM: interpolation of GGG at basic nodes
    - SXYSUM: interpolation of SXY at basic nodes
    - COHSUM: interpolation of COH at basic nodes
    - TENSUM: interpolation of TEN at basic nodes
    - FRISUM: interpolation of FRI at basic nodes
    - WTSUM: interpolation weights at basic nodes
    - RHOXSUM: interpolation of RHOX at Vx nodes
    - RHOFXSUM: interpolation of RHOFX at Vx nodes
    - KXSUM: interpolation of KX at Vx nodes
    - PHIXSUM: interpolation of PHIX at Vx nodes
    - RXSUM: interpolation of RX at Vx nodes
    - WTXSUM: interpolation weights at Vx nodes
    - RHOYSUM: interpolation of RHOY at Vy nodes
    - RHOFYSUM: interpolation of RHOFY at Vy nodes
    - KYSUM: interpolation of KY at Vy nodes
    - PHIYSUM: interpolation of PHIX at Vy nodes
    - RYSUM: interpolation of RY at Vy nodes
    - WTYSUM: interpolation weights at Vy nodes
    - RHOSUM: interpolation of RHO at P nodes
    - RHOCPSUM: interpolation of RHOCP at P nodes
    - ALPHASUM: interpolation of ALPHA at P nodes
    - ALPHAFSUM: interpolation of ALPHAF at P nodes
    - HRSUM: interpolation of HR at P nodes
    - GGGPSUM: interpolation of GGGP at P nodes
    - SXXSUM: interpolation of SXX at P nodes
    - TKSUM: interpolation of TK at P nodes
    - PHISUM: interpolation of PHI at P nodes
    - DMPSUM: interpolation of DMP at P nodes
    - DHPSUM: interpolation of DHP at P nodes
    - XWSSUM: interpolation of XWS at P nodes
    - WTPSUM: interpolation weights at P nodes
    - S33SUM: interpolation of S33 at P nodes (last element)
"""
function setup_interpolated_properties(Nx::Int, Ny::Int)
    Nx1 = Nx + 1
    Ny1 = Ny + 1
    # basic nodes
    ETA0SUM = zeros(Ny, Nx)
    ETASUM = zeros(Ny, Nx)
    GGGSUM = zeros(Ny, Nx)
    SXYSUM = zeros(Ny, Nx)
    COHSUM = zeros(Ny, Nx)
    TENSUM = zeros(Ny, Nx)
    FRISUM = zeros(Ny, Nx)
    WTSUM = zeros(Ny, Nx)
    # Vx nodes
    RHOXSUM = zeros(Ny1, Nx1)
    RHOFXSUM = zeros(Ny1, Nx1)
    KXSUM = zeros(Ny1, Nx1)
    PHIXSUM = zeros(Ny1, Nx1)
    RXSUM = zeros(Ny1, Nx1)
    WTXSUM = zeros(Ny1, Nx1)
    # Vy nodes
    RHOYSUM = zeros(Ny1, Nx1)
    RHOFYSUM = zeros(Ny1, Nx1)
    KYSUM = zeros(Ny1, Nx1)
    PHIYSUM = zeros(Ny1, Nx1)
    RYSUM = zeros(Ny1, Nx1)
    WTYSUM = zeros(Ny1, Nx1)
    # P Nodes
    RHOSUM = zeros(Ny1, Nx1)
    RHOCPSUM = zeros(Ny1, Nx1)
    ALPHASUM = zeros(Ny1, Nx1)
    ALPHAFSUM = zeros(Ny1, Nx1)
    HRSUM = zeros(Ny1, Nx1)
    GGGPSUM = zeros(Ny1, Nx1)
    SXXSUM = zeros(Ny1, Nx1)
    TKSUM = zeros(Ny1, Nx1)
    PHISUM = zeros(Ny1, Nx1)
    DMPSUM = zeros(Ny1, Nx1)
    DHPSUM = zeros(Ny1, Nx1)
    XWSSUM = zeros(Ny1, Nx1)
    WTPSUM = zeros(Ny1, Nx1)
    S33SUM = zeros(Ny1, Nx1)
    return (
        ETA0SUM,
        ETASUM,
        GGGSUM,
        SXYSUM,
        COHSUM,
        TENSUM,
        FRISUM,
        WTSUM,
        RHOXSUM,
        RHOFXSUM,
        KXSUM,
        PHIXSUM,
        RXSUM,
        WTXSUM,
        RHOYSUM,
        RHOFYSUM,
        KYSUM,
        PHIYSUM,
        RYSUM,
        WTYSUM,
        RHOSUM,
        RHOCPSUM,
        ALPHASUM,
        ALPHAFSUM,
        HRSUM,
        GGGPSUM,
        SXXSUM,
        TKSUM,
        PHISUM,
        DMPSUM,
        DHPSUM,
        XWSSUM,
        WTPSUM,
        S33SUM,
    )
end
function setup_interpolated_properties(coords::GridCoordinates)
    return setup_interpolated_properties(coords.Nx, coords.Ny)
end

"""
Per-thread buffers for thread-safe parallel marker interpolation.
"""
struct ThreadInterpolationBuffers
    ETA0SUM::Matrix{Float64}
    ETASUM::Matrix{Float64}
    GGGSUM::Matrix{Float64}
    SXYSUM::Matrix{Float64}
    COHSUM::Matrix{Float64}
    TENSUM::Matrix{Float64}
    FRISUM::Matrix{Float64}
    WTSUM::Matrix{Float64}
    RHOXSUM::Matrix{Float64}
    RHOFXSUM::Matrix{Float64}
    KXSUM::Matrix{Float64}
    PHIXSUM::Matrix{Float64}
    RXSUM::Matrix{Float64}
    WTXSUM::Matrix{Float64}
    RHOYSUM::Matrix{Float64}
    RHOFYSUM::Matrix{Float64}
    KYSUM::Matrix{Float64}
    PHIYSUM::Matrix{Float64}
    RYSUM::Matrix{Float64}
    WTYSUM::Matrix{Float64}
    RHOSUM::Matrix{Float64}
    RHOCPSUM::Matrix{Float64}
    ALPHASUM::Matrix{Float64}
    ALPHAFSUM::Matrix{Float64}
    HRSUM::Matrix{Float64}
    GGGPSUM::Matrix{Float64}
    SXXSUM::Matrix{Float64}
    TKSUM::Matrix{Float64}
    PHISUM::Matrix{Float64}
    WTPSUM::Matrix{Float64}
    S33SUM::Matrix{Float64}
end

"""
Allocate a vector of per-thread interpolation buffers.
"""
function allocate_thread_interpolation_buffers(nthreads::Int, Nx::Int, Ny::Int)
    Nx1 = Nx + 1
    Ny1 = Ny + 1
    return [
        ThreadInterpolationBuffers(
            zeros(Ny, Nx),
            zeros(Ny, Nx),
            zeros(Ny, Nx),
            zeros(Ny, Nx),
            zeros(Ny, Nx),
            zeros(Ny, Nx),
            zeros(Ny, Nx),
            zeros(Ny, Nx),
            zeros(Ny1, Nx1),
            zeros(Ny1, Nx1),
            zeros(Ny1, Nx1),
            zeros(Ny1, Nx1),
            zeros(Ny1, Nx1),
            zeros(Ny1, Nx1),
            zeros(Ny1, Nx1),
            zeros(Ny1, Nx1),
            zeros(Ny1, Nx1),
            zeros(Ny1, Nx1),
            zeros(Ny1, Nx1),
            zeros(Ny1, Nx1),
            zeros(Ny1, Nx1),
            zeros(Ny1, Nx1),
            zeros(Ny1, Nx1),
            zeros(Ny1, Nx1),
            zeros(Ny1, Nx1),
            zeros(Ny1, Nx1),
            zeros(Ny1, Nx1),
            zeros(Ny1, Nx1),
            zeros(Ny1, Nx1),
            zeros(Ny1, Nx1),
            zeros(Ny1, Nx1),
        ) for _ in 1:nthreads
    ]
end
function allocate_thread_interpolation_buffers(nthreads::Int, coords::GridCoordinates)
    return allocate_thread_interpolation_buffers(nthreads, coords.Nx, coords.Ny)
end
function allocate_thread_interpolation_buffers(coords::GridCoordinates)
    return allocate_thread_interpolation_buffers(16, coords.Nx, coords.Ny)
end

"""
Reset all per-thread interpolation buffers to zero.
"""
function reset_thread_buffers!(buffers::Vector{ThreadInterpolationBuffers})
    Threads.@threads for b in buffers
        b.ETA0SUM .= 0.0
        b.ETASUM .= 0.0
        b.GGGSUM .= 0.0
        b.SXYSUM .= 0.0
        b.COHSUM .= 0.0
        b.TENSUM .= 0.0
        b.FRISUM .= 0.0
        b.WTSUM .= 0.0
        b.RHOXSUM .= 0.0
        b.RHOFXSUM .= 0.0
        b.KXSUM .= 0.0
        b.PHIXSUM .= 0.0
        b.RXSUM .= 0.0
        b.WTXSUM .= 0.0
        b.RHOYSUM .= 0.0
        b.RHOFYSUM .= 0.0
        b.KYSUM .= 0.0
        b.PHIYSUM .= 0.0
        b.RYSUM .= 0.0
        b.WTYSUM .= 0.0
        b.RHOSUM .= 0.0
        b.RHOCPSUM .= 0.0
        b.ALPHASUM .= 0.0
        b.ALPHAFSUM .= 0.0
        b.HRSUM .= 0.0
        b.GGGPSUM .= 0.0
        b.SXXSUM .= 0.0
        b.TKSUM .= 0.0
        b.PHISUM .= 0.0
        b.WTPSUM .= 0.0
        b.S33SUM .= 0.0
    end
    return nothing
end

"""
Reduce (accumulate) per-thread interpolation buffers into the master grid arrays.

# Arguments

    - the positional master arrays and `buffers`: per-thread buffers to accumulate
    - S33SUM: keyword, master array for the τ33 sum [Pa], skipped when `nothing`

# Returns

    - nothing

# Throws

    - `DimensionMismatch` if a master array and its buffer differ in size
"""
function reduce_thread_buffers!(
    ETA0SUM,
    ETASUM,
    GGGSUM,
    SXYSUM,
    COHSUM,
    TENSUM,
    FRISUM,
    WTSUM,
    RHOXSUM,
    RHOFXSUM,
    KXSUM,
    PHIXSUM,
    RXSUM,
    WTXSUM,
    RHOYSUM,
    RHOFYSUM,
    KYSUM,
    PHIYSUM,
    RYSUM,
    WTYSUM,
    RHOSUM,
    RHOCPSUM,
    ALPHASUM,
    ALPHAFSUM,
    HRSUM,
    GGGPSUM,
    SXXSUM,
    TKSUM,
    PHISUM,
    WTPSUM,
    buffers::Vector{ThreadInterpolationBuffers};
    S33SUM=nothing,
)
    for b in buffers
        ETA0SUM .+= b.ETA0SUM
        ETASUM .+= b.ETASUM
        GGGSUM .+= b.GGGSUM
        SXYSUM .+= b.SXYSUM
        COHSUM .+= b.COHSUM
        TENSUM .+= b.TENSUM
        FRISUM .+= b.FRISUM
        WTSUM .+= b.WTSUM
        RHOXSUM .+= b.RHOXSUM
        RHOFXSUM .+= b.RHOFXSUM
        KXSUM .+= b.KXSUM
        PHIXSUM .+= b.PHIXSUM
        RXSUM .+= b.RXSUM
        WTXSUM .+= b.WTXSUM
        RHOYSUM .+= b.RHOYSUM
        RHOFYSUM .+= b.RHOFYSUM
        KYSUM .+= b.KYSUM
        PHIYSUM .+= b.PHIYSUM
        RYSUM .+= b.RYSUM
        WTYSUM .+= b.WTYSUM
        RHOSUM .+= b.RHOSUM
        RHOCPSUM .+= b.RHOCPSUM
        ALPHASUM .+= b.ALPHASUM
        ALPHAFSUM .+= b.ALPHAFSUM
        HRSUM .+= b.HRSUM
        GGGPSUM .+= b.GGGPSUM
        SXXSUM .+= b.SXXSUM
        TKSUM .+= b.TKSUM
        PHISUM .+= b.PHISUM
        WTPSUM .+= b.WTPSUM
        if S33SUM !== nothing
            S33SUM .+= b.S33SUM
        end
    end
    return nothing
end

"""
Reset properties to be interpolated from markers to staggered grid.

$(SIGNATURES)

# Details   

    - ETA0SUM: interpolation of ETA0 at basic nodes
    - ETASUM: interpolation of ETA at basic nodes
    - GGGSUM: interpolation of GGG at basic nodes
    - SXYSUM: interpolation of SXY at basic nodes
    - COHSUM: interpolation of COH at basic nodes
    - TENSUM: interpolation of TEN at basic nodes
    - FRISUM: interpolation of FRI at basic nodes
    - WTSUM: interpolation weights at basic nodes
    - RHOXSUM: interpolation of RHOX at Vx nodes
    - RHOFXSUM: interpolation of RHOFX at Vx nodes
    - KXSUM: interpolation of KX at Vx nodes
    - PHIXSUM: interpolation of PHIX at Vx nodes
    - RXSUM: interpolation of RX at Vx nodes
    - WTXSUM: interpolation weights at Vx nodes
    - RHOYSUM: interpolation of RHOY at Vy nodes
    - RHOFYSUM: interpolation of RHOFY at Vy nodes
    - KYSUM: interpolation of KY at Vy nodes
    - PHIYSUM: interpolation of PHIX at Vy nodes
    - RYSUM: interpolation of RY at Vy nodes
    - WTYSUM: interpolation weights at Vy nodes
    - RHOSUM: interpolation of RHO at P nodes
    - RHOCPSUM: interpolation of RHOCP at P nodes
    - ALPHASUM: interpolation of ALPHA at P nodes
    - ALPHAFSUM: interpolation of ALPHAF at P nodes
    - HRSUM: interpolation of HR at P nodes
    - GGGPSUM: interpolation of GGGP at P nodes
    - SXXSUM: interpolation of SXX at P nodes
    - TKSUM: interpolation of TK at P nodes
    - PHISUM: interpolation of PHI at P nodes
    - WTPSUM: interpolation weights at P nodes
    - S33SUM: keyword, interpolation of S33 at P nodes, skipped when `nothing`

# Returns

    - nothing
"""
function reset_interpolated_properties!(
    ETA0SUM,
    ETASUM,
    GGGSUM,
    SXYSUM,
    COHSUM,
    TENSUM,
    FRISUM,
    WTSUM,
    RHOXSUM,
    RHOFXSUM,
    KXSUM,
    PHIXSUM,
    RXSUM,
    WTXSUM,
    RHOYSUM,
    RHOFYSUM,
    KYSUM,
    PHIYSUM,
    RYSUM,
    WTYSUM,
    RHOSUM,
    RHOCPSUM,
    ALPHASUM,
    ALPHAFSUM,
    HRSUM,
    GGGPSUM,
    SXXSUM,
    TKSUM,
    PHISUM,
    WTPSUM;
    S33SUM=nothing,
)
    # basic nodes
    ETA0SUM .= zero(0.0)
    ETASUM .= zero(0.0)
    GGGSUM .= zero(0.0)
    SXYSUM .= zero(0.0)
    COHSUM .= zero(0.0)
    TENSUM .= zero(0.0)
    FRISUM .= zero(0.0)
    WTSUM .= zero(0.0)
    # Vx nodes
    RHOXSUM .= zero(0.0)
    RHOFXSUM .= zero(0.0)
    KXSUM .= zero(0.0)
    PHIXSUM .= zero(0.0)
    RXSUM .= zero(0.0)
    WTXSUM .= zero(0.0)
    # Vy nodes
    RHOYSUM .= zero(0.0)
    RHOFYSUM .= zero(0.0)
    KYSUM .= zero(0.0)
    PHIYSUM .= zero(0.0)
    RYSUM .= zero(0.0)
    WTYSUM .= zero(0.0)
    # P Nodes
    RHOSUM .= zero(0.0)
    RHOCPSUM .= zero(0.0)
    ALPHASUM .= zero(0.0)
    ALPHAFSUM .= zero(0.0)
    HRSUM .= zero(0.0)
    GGGPSUM .= zero(0.0)
    SXXSUM .= zero(0.0)
    TKSUM .= zero(0.0)
    PHISUM .= zero(0.0)
    WTPSUM .= zero(0.0)
    if S33SUM !== nothing
        S33SUM .= zero(0.0)
    end
    return nothing
end

"""
Reset thermochemical properties to be interpolated to staggered grid.

$(SIGNATURES)

# Details   

    - DMPSUM: interpolation of DMP at P nodes
    - DHPSUM: interpolation of DHP at P nodes
    - WTPSUM: interpolation weights at P nodes
    
# Returns

    - nothing
"""
function reset_thermochemical_properties!(DMPSUM, DHPSUM, WTPSUM, DQPFSUM=nothing)
    # P Nodes
    DMPSUM .= zero(0.0)
    DHPSUM .= zero(0.0)
    WTPSUM .= zero(0.0)
    if DQPFSUM !== nothing
        DQPFSUM .= zero(0.0)
    end
    return nothing
end

"""
Compute top and left grid nodes indices and bilinear interpolation weigths to
nearest four grid nodes for given (x, y) position and grid axes.

$(SIGNATURES)

# Details

    - x: x-position [m]
    - y: y-position [m]
    - x_axis: x-grid reference axis array [m]
    - y_axis: y-grid reference axis array [m]
    - dx: x-grid axis mesh width [m]
    - dy: y-grid axis mesh width [m]
    - jmin: minimum assignable index on x-grid axis (basic/Vx/Vy/P)
    - jmax: maximum assignable index on x-grid axis (basic/Vx/Vy/P)
    - imin: minimum assignable index on y-grid axis (basic/Vx/Vy/P)
    - imax: maximum assignable index on y-grid axis (basic/Vx/Vy/P)

# Returns
    - i: top (with reference to y) node index on y-grid axis
    - j: left (with reference to x) node index on x-grid axis
    - bilinear_weights: vector of 4 bilinear interpolation weights to
      nearest four grid nodes:
        [wtmij  : i  , j   node,
        wtmi1j : i+1, j   node,
        wtmij1 : i  , j+1 node,
        wtmi1j1: i+1, j+1 node]
"""
function fix_weights(x, y, x_axis, y_axis, dx, dy, jmin, jmax, imin, imax)
    i, j, dxmj, dymi = fix_distances(x, y, x_axis, y_axis, dx, dy, jmin, jmax, imin, imax)
    return i,
    j,
    SVector(
        (1.0-dymi/dy) * (1.0-dxmj/dx),
        (dymi/dy) * (1.0-dxmj/dx),
        (1.0-dymi/dy) * (dxmj/dx),
        (dymi/dy) * (dxmj/dx),
    )
end # function fix_weights

"""
Compute the first P node of the cell around a marker and its bilinear weights.

$(SIGNATURES)

# Arguments
- `core`: core marker arrays with the positions `xm` and `ym` [m]
- `m`: marker number
- `coords`: grid coordinates

# Returns
- `(i, j, weights)`, as [`fix_weights`](@ref)

# Throws
- `DomainError`: if the position of the marker is not finite
"""
@inline function p_node_weights(core, m::Int, coords::GridCoordinates)
    return fix_weights(
        core.xm[m],
        core.ym[m],
        coords.xp,
        coords.yp,
        coords.dx,
        coords.dy,
        coords.jmin_p,
        coords.jmax_p,
        coords.imin_p,
        coords.imax_p,
    )
end

"""
Compute top and left grid nodes indices (i, j) and x- and y-distances to that 
grid node (i, j) for given (x, y) position and grid axes.

$(SIGNATURES)

# Details

    - x: x-position [m]
    - y: y-position [m]
    - x_axis: x-grid reference axis array [m]
    - y_axis: y-grid reference axis array [m]
    - dx: x-grid axis mesh width [m]
    - dy: y-grid axis mesh width [m]
    - jmin: minimum assignable index on x-grid axis (basic/Vx/Vy/P)
    - jmax: maximum assignable index on x-grid axis (basic/Vx/Vy/P)
    - imin: minimum assignable index on y-grid axis (basic/Vx/Vy/P)
    - imax: maximum assignable index on y-grid axis (basic/Vx/Vy/P)

# Returns
    - i: top (with reference to y) node index on y-grid axis
    - j: left (with reference to x) node index on x-grid axis
    - dxmj: x-distance from (x, y) point to (i, j) node
    - dymi: y-distance from (x, y) point to (i, j) node
"""
function fix_distances(x, y, x_axis, y_axis, dx, dy, jmin, jmax, imin, imax)
    @inbounds begin
        i, j = fix(x, y, x_axis, y_axis, dx, dy, jmin, jmax, imin, imax)
        dxmj = x - x_axis[j]
        dymi = y - y_axis[i]
    end # @inbounds
    return i, j, dxmj, dymi
end # function fix_distances

"""
Compute top and left grid nodes indices (i, j) and x- and y-distances to that 
grid node (i, j) for given (x, y) position and grid axes.

$(SIGNATURES)

# Details

    - x: x-position [m]
    - y: y-position [m]
    - x_axis: x-grid reference axis array [m]
    - y_axis: y-grid reference axis array [m]
    - dx: x-grid axis mesh width [m]
    - dy: y-grid axis mesh width [m]
    - jmin: minimum assignable index on x-grid axis (basic/Vx/Vy/P)
    - jmax: maximum assignable index on x-grid axis (basic/Vx/Vy/P)
    - imin: minimum assignable index on y-grid axis (basic/Vx/Vy/P)
    - imax: maximum assignable index on y-grid axis (basic/Vx/Vy/P)

# Returns
    - i: top (with reference to y) node index on y-grid axis
    - j: left (with reference to x) node index on x-grid axis
"""
function fix(x, y, x_axis, y_axis, dx, dy, jmin, jmax, imin, imax, m=nothing)
    if !(isfinite(x) && isfinite(y))
        msg = if m === nothing
            "marker position ($x, $y) is not finite"
        else
            "marker $m position ($x, $y) is not finite"
        end
        throw(DomainError((x, y), msg))
    end
    @inbounds j = unsafe_trunc(Int, (x - x_axis[1]) * inv(dx)) + 1
    @inbounds i = unsafe_trunc(Int, (y - y_axis[1]) * inv(dy)) + 1
    if j < jmin
        j = jmin
    elseif j > jmax
        j = jmax
    end
    if i < imin
        i = imin
    elseif i > imax
        i = imax
    end
    return i, j
end # function fix

"""
Reduce a 3D (i, j, k) array along its third (k) axis by addition and write the result
into (i, j, 1) without reallocating the array's memory.

$(SIGNATURES)

# Details

    - A: 3D array [i, j, k]

# Returns

    - nothing
"""
function reduce_add_3darray!(A)
    ii = axes(A, 1)
    ij = axes(A, 2)
    ik = axes(A, 3)
    for k in ik[(begin + 1):end], j in ij, i in ii
        @inbounds A[i, j, 1] += A[i, j, k]
    end
    return nothing
end

"""
Interpolate a property to neareast four nodes on a given grid location
using given bilinear interpolation weights.

# Details

    - i: top (with reference to y) node index on vertical y-grid axis
    - j: left (with reference to x) node index on horizontal x-grid axis
    - weights: vector of 4 bilinear interpolation weights to
      nearest four grid nodes:
        [wtmij  : i  , j   node,
        wtmi1j : i+1, j   node,
        wtmij1 : i  , j+1 node,
        wtmi1j1: i+1, j+1 node]
    - property: property to be interpolated to grid using weights
    - grid: threaded grid array on which to interpolate property

# Returns

    - nothing
"""
function interpolate_add_to_grid!(i, j, weights, property, grid)
    @inbounds grid[i, j] += property * weights[1]
    @inbounds grid[i + 1, j] += property * weights[2]
    @inbounds grid[i, j + 1] += property * weights[3]
    @inbounds grid[i + 1, j + 1] += property * weights[4]
    return nothing
end # function interpolate_add_to_grid!

"""
Interpolate a property from nearest the four nodes on a given grid to a marker.

# Details

    - m: number of marker to interpolate to
    - i: top (with reference to y) node index on vertical y-grid axis
    - j: left (with reference to x) node index on horizontal x-grid axis
    - weights: vector of 4 bilinear interpolation weights to
    nearest four grid nodes:
        [wtmij  : i  , j   node,
        wtmi1j : i+1, j   node,
        wtmij1 : i  , j+1 node,
        wtmi1j1: i+1, j+1 node]
    - marker_property: marker property array into which to interpolate
    - property_grid: grid whose property is to be interpolated to marker
    - m: marker 
"""
function interpolate_to_marker!(m, i, j, weights, marker_property, grid)
    @inbounds marker_property[m] = dot4(grid_vector(i, j, grid), weights)
    return nothing
end # function interpolate_to_marker

"""
Interpolate a property from nearest the four nodes on a given grid to a marker
and add it to the markers property.

# Details

    - m: number of marker to interpolate to
    - i: top (with reference to y) node index on vertical y-grid axis
    - j: left (with reference to x) node index on horizontal x-grid axis
    - weights: vector of 4 bilinear interpolation weights to
    nearest four grid nodes:
        [wtmij  : i  , j   node,
        wtmi1j : i+1, j   node,
        wtmij1 : i  , j+1 node,
        wtmi1j1: i+1, j+1 node]
    - marker_property: marker property array into which to interpolate and add
    - property_grid: grid whose property is to be interpolated to marker
    - m: marker 
"""
function interpolate_add_to_marker!(m, i, j, weights, marker_property, grid)
    @inbounds marker_property[m] += dot4(grid_vector(i, j, grid), weights)
    return nothing
end # function interpolate_add_to_marker

"""
Interpolate selected marker properties to basic nodes.

$(SIGNATURES)

# Details

    - m: marker number
    - xmm: marker's x-position [m]
    - ymm: marker's y-position [m]
    - etatotalm: total viscosity of markers
    - etavpm: matrix viscosity of markers
    - inv_gggtotalm: inverse of total shear modulus of markers
    - sxym: marker σxy [Pa]
    - cohestotalm: total compressive strength of markers
    - tenstotalm: total tensile strength of markers 
    - fricttotalm: total friction coefficient of markers
    - ETA0SUM: viscous viscosity interpolated to basic nodes
    - ETASUM: viscoplastic viscosity interpolated to basic nodes
    - GGGSUM: shear modulus interpolated to basic nodes
    - SXYSUM: σxy shear stress interpolated to basic nodes 
    - COHSUM: compressive strength interpolated to basic nodes
    - TENSUM: tensile strength interpolated to basic nodes
    - FRISUM: friction interpolated to basic nodes 
    - WTSUM: weight array for bilinear interpolation to basic nodes

# Returns

    - nothing
"""
function marker_to_basic_nodes!(
    m,
    xmm,
    ymm,
    etatotalm,
    etavpm,
    inv_gggtotalm,
    sxym,
    cohestotalm,
    tenstotalm,
    fricttotalm,
    ETA0SUM,
    ETASUM,
    GGGSUM,
    SXYSUM,
    COHSUM,
    TENSUM,
    FRISUM,
    WTSUM;
    coords::GridCoordinates=default_grid_coordinates(),
)
    @unpack_coords coords x y dx dy jmin_basic jmax_basic imin_basic imax_basic
    i, j, weights = fix_weights(
        xmm,
        ymm,
        x_val,
        y_val,
        dx_val,
        dy_val,
        jmin_basic_val,
        jmax_basic_val,
        imin_basic_val,
        imax_basic_val,
    )
    @inbounds begin
        interpolate_add_to_grid!(i, j, weights, etatotalm[m], ETA0SUM)
        interpolate_add_to_grid!(i, j, weights, etavpm[m], ETASUM)
        interpolate_add_to_grid!(i, j, weights, inv_gggtotalm[m], GGGSUM)
        interpolate_add_to_grid!(i, j, weights, sxym[m], SXYSUM)
        interpolate_add_to_grid!(i, j, weights, cohestotalm[m], COHSUM)
        interpolate_add_to_grid!(i, j, weights, tenstotalm[m], TENSUM)
        interpolate_add_to_grid!(i, j, weights, fricttotalm[m], FRISUM)
        interpolate_add_to_grid!(i, j, weights, one(1.0), WTSUM)
    end # @inbounds
    return nothing
end

"""
Interpolate selected marker properties to Vx nodes.

$(SIGNATURES)

# Details

    - m: marker number
    - xmm: marker's x-position [m]
    - ymm: marker's y-position [m]
    - rhototalm: total density of markers
    - rhofluidcur: fluid density of markers
    - ktotalm: total thermal conductivity of markers
    - phim: porosity of markers
    - etafluidcur_inv_kphim: fluid viscosity over permeability of markers
    - RHOXSUM: density interpolated to Vx nodes
    - RHOFXSUM: fluid density interpolated to Vx nodes
    - KXSUM: thermal conductivity interpolated to Vx nodes
    - PHIXSUM: porosity interpolated to Vx nodes
    - RXSUM: ηfluid/kϕ interpolated to Vx nodes
    - WTXSUM: weight for bilinear interpolation to Vx nodes

# Returns

    - nothing
"""
function marker_to_vx_nodes!(
    m,
    xmm,
    ymm,
    rhototalm,
    rhofluidcur,
    ktotalm,
    phim,
    etafluidcur_inv_kphim,
    RHOXSUM,
    RHOFXSUM,
    KXSUM,
    PHIXSUM,
    RXSUM,
    WTXSUM;
    coords::GridCoordinates=default_grid_coordinates(),
)
    @unpack_coords coords xvx yvx dx dy jmin_vx jmax_vx imin_vx imax_vx
    i, j, weights = fix_weights(
        xmm,
        ymm,
        xvx_val,
        yvx_val,
        dx_val,
        dy_val,
        jmin_vx_val,
        jmax_vx_val,
        imin_vx_val,
        imax_vx_val,
    )
    @inbounds begin
        interpolate_add_to_grid!(i, j, weights, rhototalm[m], RHOXSUM)
        interpolate_add_to_grid!(i, j, weights, rhofluidcur[m], RHOFXSUM)
        interpolate_add_to_grid!(i, j, weights, ktotalm[m], KXSUM)
        interpolate_add_to_grid!(i, j, weights, phim[m], PHIXSUM)
        interpolate_add_to_grid!(i, j, weights, etafluidcur_inv_kphim[m], RXSUM)
        interpolate_add_to_grid!(i, j, weights, one(1.0), WTXSUM)
    end # @inbounds
    return nothing
end

"""
Interpolate selected marker properties to Vy nodes.

$(SIGNATURES)

# Details

    - m: marker number
    - xmm: marker's x-position [m]
    - ymm: marker's y-position [m]
    - rhototalm: total density of markers
    - rhofluidcur: fluid density of markers
    - ktotalm: total thermal conductivity of markers
    - phim: porosity of markers
    - etafluidcur_inv_kphim: fluid viscosity over permeability of markers
    - RHOYSUM: density interpolated to Vy nodes
    - RHOFYSUM: fluid density interpolated to Vy nodes
    - KYSUM: thermal conductivity interpolated to Vy nodes
    - PHIYSUM: porosity interpolated to Vy nodes
    - RYSUM: ηfluid/kϕ interpolated to Vy nodes
    - WTYSUM: weight for bilinear interpolation to Vy nodes

# Returns

    - nothing
"""
function marker_to_vy_nodes!(
    m,
    xmm,
    ymm,
    rhototalm,
    rhofluidcur,
    ktotalm,
    phim,
    etafluidcur_inv_kphim,
    RHOYSUM,
    RHOFYSUM,
    KYSUM,
    PHIYSUM,
    RYSUM,
    WTYSUM;
    coords::GridCoordinates=default_grid_coordinates(),
)
    @unpack_coords coords xvy yvy dx dy jmin_vy jmax_vy imin_vy imax_vy
    i, j, weights = fix_weights(
        xmm,
        ymm,
        xvy_val,
        yvy_val,
        dx_val,
        dy_val,
        jmin_vy_val,
        jmax_vy_val,
        imin_vy_val,
        imax_vy_val,
    )
    @inbounds begin
        interpolate_add_to_grid!(i, j, weights, rhototalm[m], RHOYSUM)
        interpolate_add_to_grid!(i, j, weights, rhofluidcur[m], RHOFYSUM)
        interpolate_add_to_grid!(i, j, weights, ktotalm[m], KYSUM)
        interpolate_add_to_grid!(i, j, weights, phim[m], PHIYSUM)
        interpolate_add_to_grid!(i, j, weights, etafluidcur_inv_kphim[m], RYSUM)
        interpolate_add_to_grid!(i, j, weights, one(1.0), WTYSUM)
    end # @inbounds
    return nothing
end

"""
Interpolate selected marker properties to P nodes.

$(SIGNATURES)

# Details

    - m: marker number
    - xmm: marker x-position [m]
    - ymm: marker y-position [m]
	- inv_gggtotalm: inverse of total shear modulus of markers
	- sxxm: marker σ′xx [Pa]
	- rhototalm: total density of markers
	- rhocptotalm: total volumetric heat capacity of markers 
	- alphasolidcur: solid thermal expansion coefficient of markers 
	- alphafluidcur: fluid thermal expansion coefficient of markers
	- hrtotalm: total radiogenic heat production of markers
	- phim:  marker porosity
	- tkm_rhocptotalm: total thermal energy of markers
    - GGGPSUM: shear modulus interpolated to P nodes
    - SXXSUM: σ'xx interpolated to P nodes
    - RHOSUM: density interpolated to P nodes
    - RHOCPSUM: volumetric heat capacity interpolated to P nodes
    - ALPHASUM: thermal expansion interpolated to P nodes
    - ALPHAFSUM: fluid thermal expansion interpolated to P nodes
    - HRSUM: radioactive heating interpolated to P nodes
    - PHISUM: porosity interpolated to P nodes
    - TKSUM: heat capacity interpolated to P nodes
    - WTPSUM: weight for bilinear interpolation to P nodes
    - s33m: keyword, marker τ33 [Pa]; used with `S33SUM`, skipped when either is `nothing`
    - S33SUM: keyword, τ33 interpolated to P nodes

# Returns

    - nothing
"""
function marker_to_p_nodes!(
    m,
    xmm,
    ymm,
    inv_gggtotalm,
    sxxm,
    rhototalm,
    rhocptotalm,
    alphasolidcur,
    alphafluidcur,
    hrtotalm,
    phim,
    tkm_rhocptotalm,
    GGGPSUM,
    SXXSUM,
    RHOSUM,
    RHOCPSUM,
    ALPHASUM,
    ALPHAFSUM,
    HRSUM,
    PHISUM,
    TKSUM,
    WTPSUM;
    coords::GridCoordinates=default_grid_coordinates(),
    s33m=nothing,
    S33SUM=nothing,
)
    @unpack_coords coords xp yp dx dy jmin_p jmax_p imin_p imax_p
    i, j, weights = fix_weights(
        xmm,
        ymm,
        xp_val,
        yp_val,
        dx_val,
        dy_val,
        jmin_p_val,
        jmax_p_val,
        imin_p_val,
        imax_p_val,
    )
    @inbounds begin
        interpolate_add_to_grid!(i, j, weights, inv_gggtotalm[m], GGGPSUM)
        interpolate_add_to_grid!(i, j, weights, sxxm[m], SXXSUM)
        interpolate_add_to_grid!(i, j, weights, rhototalm[m], RHOSUM)
        interpolate_add_to_grid!(i, j, weights, rhocptotalm[m], RHOCPSUM)
        interpolate_add_to_grid!(i, j, weights, alphasolidcur[m], ALPHASUM)
        interpolate_add_to_grid!(i, j, weights, alphafluidcur[m], ALPHAFSUM)
        interpolate_add_to_grid!(i, j, weights, hrtotalm[m], HRSUM)
        interpolate_add_to_grid!(i, j, weights, phim[m], PHISUM)
        interpolate_add_to_grid!(i, j, weights, tkm_rhocptotalm[m], TKSUM)
        interpolate_add_to_grid!(i, j, weights, one(1.0), WTPSUM)
        if s33m !== nothing && S33SUM !== nothing
            interpolate_add_to_grid!(i, j, weights, s33m[m], S33SUM)
        end
    end # @inbounds
    return nothing
end

"""
Interpolate marker wet silicate (solid) fraction to P nodes.

$(SIGNATURES)

# Details

    - m: marker number
    - xmm: marker x-position [m]
    - ymm: marker y-position [m]
    - XWsolidm0: previous marker wet silicate (solid) molar fraction
    - XWSSUM: wet silicate (solid) molar fraction interpolated to P nodes
    - WTPSUM: weight for bilinear interpolation to P nodes

# Returns

    - nothing
"""
function molarfraction_marker_to_p_nodes!(
    m,
    xmm,
    ymm,
    XWsolidm0,
    XWSSUM,
    WTPSUM;
    coords::GridCoordinates=default_grid_coordinates(),
)
    @unpack_coords coords xp yp dx dy jmin_p jmax_p imin_p imax_p
    i, j, weights = fix_weights(
        xmm,
        ymm,
        xp_val,
        yp_val,
        dx_val,
        dy_val,
        jmin_p_val,
        jmax_p_val,
        imin_p_val,
        imax_p_val,
    )
    @inbounds begin
        interpolate_add_to_grid!(i, j, weights, XWsolidm0[m], XWSSUM)
        interpolate_add_to_grid!(i, j, weights, one(1.0), WTPSUM)
    end # @inbounds
    return nothing
end

"""
Compute P nodes wet silicate (solid) fraction from markers.

$(SIGNATURES)

# Details

    - xm: x-coordinate of markers
    - ym: y-coordinate of markers
    - XWsolidm0: previous marker wet silicate (solid) molar fraction
    - XWS: wet silicate (solid) molar fraction at P nodes
    - XWSSUM: wet silicate (solid) molar fraction interpolated to P nodes
    - WTPSUM: weight for bilinear interpolation to P nodes
    - marknum: current total number of markers in use

# Returns

    - nothing
"""
function update_p_nodes_melt_composition!(
    xm,
    ym,
    XWsolidm0,
    XWS,
    XWSSUM,
    WTPSUM,
    marknum;
    coords::GridCoordinates=default_grid_coordinates(),
)
    XWSSUM .= zero(0.0)
    WTPSUM .= zero(0.0)
    for m in 1:1:marknum
        molarfraction_marker_to_p_nodes!(
            m, xm[m], ym[m], XWsolidm0, XWSSUM, WTPSUM; coords=coords
        )
    end
    compute_molarfraction!(XWSSUM, WTPSUM, XWS)
    return nothing
end

"""
    fill_zero_weight_nodes!(A::AbstractMatrix{<:Real}, WT::AbstractMatrix{<:Real}; background_val::Real)

Fill grid nodes with zero marker weight (WT <= 0.0) by averaging non-empty orthogonal
neighbours, or assigning background_val if no non-empty neighbours exist.
"""
function fill_zero_weight_nodes!(
    A::AbstractMatrix{T}, WT::AbstractMatrix{<:Real}; background_val::Real
) where {T<:Real}
    Ny, Nx = size(WT)
    @inbounds for j in 1:Nx, i in 1:Ny
        if WT[i, j] <= 0.0
            sum_val = 0.0
            count = 0
            if i > 1 && WT[i - 1, j] > 0.0
                sum_val += A[i - 1, j]
                count += 1
            end
            if i < Ny && WT[i + 1, j] > 0.0
                sum_val += A[i + 1, j]
                count += 1
            end
            if j > 1 && WT[i, j - 1] > 0.0
                sum_val += A[i, j - 1]
                count += 1
            end
            if j < Nx && WT[i, j + 1] > 0.0
                sum_val += A[i, j + 1]
                count += 1
            end
            A[i, j] = count > 0 ? T(sum_val / count) : T(background_val)
        end
    end
    return nothing
end

"""
Compute properties of basic nodes based on interpolation arrays.

$(SIGNATURES)

# Details

    - ETA0SUM: ETA0 interpolation array
    - ETASUM: ETA interpolation array
    - GGGSUM: GGG interpolation array
    - SXYSUM: SXY interpolation array
    - COHSUM: COH interpolation array
    - TENSUM: TEN interpolation array
    - FRISUM: FRI interpolation array
    - WTSUM: WT basic node interpolation array
    - ETA0: ETA0 basic node array
    - ETA: ETA basic node array
    - GGG: GGG basic node array
    - SXY0: SXY0 basic node array
    - COH: COH basic node array
    - TEN: TEN basic node array
    - FRI: FRI basic node array
    - YNY: YNY basic node array

# Returns

    - nothing

"""
function compute_basic_node_properties!(
    ETA0SUM,
    ETASUM,
    GGGSUM,
    SXYSUM,
    COHSUM,
    TENSUM,
    FRISUM,
    WTSUM,
    ETA0,
    ETA,
    GGG,
    SXY0,
    COH,
    TEN,
    FRI,
    YNY,
)
    Ny, Nx = size(WTSUM)
    @inbounds begin
        for j in 1:1:Nx, i in 1:1:Ny
            if WTSUM[i, j] > 0.0
                ETA0[i, j] = ETA0SUM[i, j] * inv(WTSUM[i, j])
                ETA[i, j] = ETASUM[i, j] * inv(WTSUM[i, j])
                if ETA[i, j] < ETA0[i, j]
                    YNY[i, j] = true
                end
                GGG[i, j] = inv(GGGSUM[i, j]) * WTSUM[i, j]
                SXY0[i, j] = SXYSUM[i, j] * inv(WTSUM[i, j])
                COH[i, j] = COHSUM[i, j] * inv(WTSUM[i, j])
                TEN[i, j] = TENSUM[i, j] * inv(WTSUM[i, j])
                FRI[i, j] = FRISUM[i, j] * inv(WTSUM[i, j])
            end
        end
    end # @inbounds
    fill_zero_weight_nodes!(ETA0, WTSUM; background_val=1.0e18)
    fill_zero_weight_nodes!(ETA, WTSUM; background_val=1.0e18)
    fill_zero_weight_nodes!(GGG, WTSUM; background_val=1.0e9)
    fill_zero_weight_nodes!(SXY0, WTSUM; background_val=0.0)
    fill_zero_weight_nodes!(COH, WTSUM; background_val=1.0e8)
    fill_zero_weight_nodes!(TEN, WTSUM; background_val=1.0e7)
    fill_zero_weight_nodes!(FRI, WTSUM; background_val=0.0)
    @inbounds for j in 1:Nx, i in 1:Ny
        if WTSUM[i, j] <= 0.0
            YNY[i, j] = false
        end
    end
    return nothing
end # function compute_basic_node_properties!

"""
Compute properties of Vx nodes based on interpolation arrays.

$(SIGNATURES)

# Details

    - RHOXSUM: RHOX interpolation array
    - RHOFXSUM: RHOFX interpolation array
    - KXSUM: KX interpolation array
    - PHIXSUM: PHIX interpolation array
    - RXSUM: RX interpolation array
    - WTXSUM: WTX interpolation array
    - RHOX: RHOX Vx node array
    - RHOFX: RHOFX Vx node array
    - KX: KX Vx node array
    - PHIX: PHIX Vx node array
    - RX: RX Vx node array

# Returns

    - nothing

"""
function compute_vx_node_properties!(
    RHOXSUM, RHOFXSUM, KXSUM, PHIXSUM, RXSUM, WTXSUM, RHOX, RHOFX, KX, PHIX, RX
)
    Ny1, Nx1 = size(WTXSUM)
    @inbounds begin
        for j in 1:1:Nx1, i in 1:1:Ny1
            if WTXSUM[i, j] > 0.0
                RHOX[i, j] = RHOXSUM[i, j] * inv(WTXSUM[i, j])
                RHOFX[i, j] = RHOFXSUM[i, j] * inv(WTXSUM[i, j])
                KX[i, j] = KXSUM[i, j] * inv(WTXSUM[i, j])
                PHIX[i, j] = PHIXSUM[i, j] * inv(WTXSUM[i, j])
                RX[i, j] = RXSUM[i, j] * inv(WTXSUM[i, j])
            end
        end
    end # @inbounds
    fill_zero_weight_nodes!(RHOX, WTXSUM; background_val=1.0)
    fill_zero_weight_nodes!(RHOFX, WTXSUM; background_val=1.0)
    fill_zero_weight_nodes!(KX, WTXSUM; background_val=2.5)
    fill_zero_weight_nodes!(PHIX, WTXSUM; background_val=0.0)
    fill_zero_weight_nodes!(RX, WTXSUM; background_val=1.0e14)
    return nothing
end # function compute_vx_node_properties!

"""
Compute properties of Vy nodes based on interpolation arrays.

$(SIGNATURES)

# Details

    - RHOYSUM: RHOY interpolation array
    - RHOFYSUM: RHOFY interpolation array
    - KYSUM: KY interpolation array
    - PHIYSUM: PHIY interpolation array
    - RYSUM: RY interpolation array
    - WTYSUM: WTY interpolation array
    - RHOY: RHOY Vy node array
    - RHOFY: RHOFY Vy node array
    - KY: KY Vy node array
    - PHIY: PHIY Vy node array
    - RY: RY Vy node array

# Returns

    - nothing

"""
function compute_vy_node_properties!(
    RHOYSUM, RHOFYSUM, KYSUM, PHIYSUM, RYSUM, WTYSUM, RHOY, RHOFY, KY, PHIY, RY
)
    Ny1, Nx1 = size(WTYSUM)
    @inbounds begin
        for j in 1:1:Nx1, i in 1:1:Ny1
            if WTYSUM[i, j] > 0.0
                RHOY[i, j] = RHOYSUM[i, j] * inv(WTYSUM[i, j])
                RHOFY[i, j] = RHOFYSUM[i, j] * inv(WTYSUM[i, j])
                KY[i, j] = KYSUM[i, j] * inv(WTYSUM[i, j])
                PHIY[i, j] = PHIYSUM[i, j] * inv(WTYSUM[i, j])
                RY[i, j] = RYSUM[i, j] * inv(WTYSUM[i, j])
            end
        end
    end # @inbounds
    fill_zero_weight_nodes!(RHOY, WTYSUM; background_val=1.0)
    fill_zero_weight_nodes!(RHOFY, WTYSUM; background_val=1.0)
    fill_zero_weight_nodes!(KY, WTYSUM; background_val=2.5)
    fill_zero_weight_nodes!(PHIY, WTYSUM; background_val=0.0)
    fill_zero_weight_nodes!(RY, WTYSUM; background_val=1.0e14)
    return nothing
end # function compute_vy_node_properties!

"""
Compute properties of P nodes based on interpolation arrays.

$(SIGNATURES)

# Details

    - GGGPSUM: GGGP interpolation array
    - SXX0SUM: SXX0 interpolation array
    - RHOSUM: RHO interpolation array
    - RHOCPSUM: RHOCP interpolation array
    - ALPHASUM: ALPHA interpolation array
    - ALPHAFSUM: ALPHAF interpolation array
    - HRSUM: HR interpolation array
    - PHISUM: PHI interpolation array
    - TKSUM: TK interpolation array
    - WTPSUM: WTP interpolation array
    - GGGP: GGGP P node array
    - SXX0: SXX0 P node array
    - RHO: RHO P node array
    - RHOCP: RHOCP P node array
    - ALPHA: ALPHA P node array
    - ALPHAF: ALPHAF P node array
    - HR: HR P node array
    - PHI: PHI P node array
    - BETAPHI: BETAPHI P node array
    - tk1: tk1 P node array
    - S33SUM: keyword, S33 interpolation array
    - S330: keyword, S330 P node array; both are skipped when either is `nothing`

# Returns

    - nothing

"""
function compute_p_node_properties!(
    RHOSUM,
    RHOCPSUM,
    ALPHASUM,
    ALPHAFSUM,
    HRSUM,
    GGGPSUM,
    SXXSUM,
    TKSUM,
    PHISUM,
    WTPSUM,
    RHO,
    RHOCP,
    ALPHA,
    ALPHAF,
    HR,
    GGGP,
    SXX0,
    tk1,
    PHI,
    BETAPHI;
    S33SUM=nothing,
    S330=nothing,
)
    Ny1, Nx1 = size(WTPSUM)
    @inbounds begin
        for j in 1:1:Nx1, i in 1:1:Ny1
            if WTPSUM[i, j] > 0.0
                RHO[i, j] = RHOSUM[i, j] * inv(WTPSUM[i, j])
                RHOCP[i, j] = RHOCPSUM[i, j] * inv(WTPSUM[i, j])
                ALPHA[i, j] = ALPHASUM[i, j] * inv(WTPSUM[i, j])
                ALPHAF[i, j] = ALPHAFSUM[i, j] * inv(WTPSUM[i, j])
                HR[i, j] = HRSUM[i, j] * inv(WTPSUM[i, j])
                GGGP[i, j] = inv(GGGPSUM[i, j]) * WTPSUM[i, j]
                SXX0[i, j] = SXXSUM[i, j] * inv(WTPSUM[i, j])
                tk1[i, j] = TKSUM[i, j] * inv(RHOCPSUM[i, j])
                PHI[i, j] = PHISUM[i, j] * inv(WTPSUM[i, j])
                BETAPHI[i, j] = inv(GGGP[i, j]) * PHI[i, j]
            end
        end
    end # @inbounds
    if S33SUM !== nothing && S330 !== nothing
        scale_p_node_sum!(S330, S33SUM, WTPSUM)
    end
    fill_zero_weight_nodes!(RHO, WTPSUM; background_val=1.0)
    fill_zero_weight_nodes!(RHOCP, WTPSUM; background_val=3.3e6)
    fill_zero_weight_nodes!(ALPHA, WTPSUM; background_val=3.0e-5)
    fill_zero_weight_nodes!(ALPHAF, WTPSUM; background_val=1.0e-4)
    fill_zero_weight_nodes!(HR, WTPSUM; background_val=0.0)
    fill_zero_weight_nodes!(GGGP, WTPSUM; background_val=1.0e9)
    fill_zero_weight_nodes!(SXX0, WTPSUM; background_val=0.0)
    fill_zero_weight_nodes!(tk1, WTPSUM; background_val=300.0)
    fill_zero_weight_nodes!(PHI, WTPSUM; background_val=0.0)
    fill_zero_weight_nodes!(BETAPHI, WTPSUM; background_val=0.0)
    if S330 !== nothing
        fill_zero_weight_nodes!(S330, WTPSUM; background_val=0.0)
    end
    return nothing
end # function compute_p_node_properties!

"""
Divide an interpolation sum by the interpolation weights at nodes with non-zero weight.

$(SIGNATURES)

# Arguments

    - dst: P node array receiving `sum / weight`
    - sum_arr: interpolation sum at P nodes
    - weights: interpolation weights at P nodes [-]

# Returns

    - nothing

# Throws

    - `DimensionMismatch` if the three arrays differ in size
"""
function scale_p_node_sum!(dst, sum_arr, weights)
    size(dst) == size(sum_arr) == size(weights) ||
        throw(DimensionMismatch("dst, sum_arr and weights must have the same size"))
    @inbounds for k in eachindex(weights)
        if weights[k] > 0.0
            dst[k] = sum_arr[k] * inv(weights[k])
        end
    end
    return nothing
end

"""
Compute wet solid molar fraction at P nodes based on interpolation arrays.

$(SIGNATURES)

# Details

    - XWSSUM: XWX interpolation array
    - WTPSUM: WTP interpolation array
    - XWS: wet solid molar fraction at P nodes

# Returns

    - nothing
"""
function compute_molarfraction!(XWSSUM, WTPSUM, XWS)
    Ny1, Nx1 = size(WTPSUM)
    @inbounds begin
        for j in 1:1:Nx1, i in 1:1:Ny1
            if WTPSUM[i, j] > 0.0
                XWS[i, j] = XWSSUM[i, j] * inv(WTPSUM[i, j])
            else
                XWS[i, j] = zero(0.0)
            end
        end
    end # @inbounds
    return nothing
end # function compute_molarfraction!

"""
Add a RK4 stage velocity to the RK4 velocity vector.

$(SIGNATURES)

# Details:

    - vrk4: current RK4 velocity vector
    - v: RK4 velocity of stage `rk` to be added to velocity vector
    - rk: RK4 stage number

# Returns

    - vrk4: updated RK4 velocity vector
"""
function add_vrk4(vrk4, v, rk)
    if rk == 1
        return vrk4 + @SVector [v, 0.0, 0.0, 0.0]
    elseif rk == 2
        return vrk4 + @SVector [0.0, v, 0.0, 0.0]
    elseif rk == 3
        return vrk4 + @SVector [0.0, 0.0, v, 0.0]
    elseif rk == 4
        return vrk4 + @SVector [0.0, 0.0, 0.0, v]
    else
        return vrk4
    end
end

""" 
Compute solid velocities, fluid velocities at P nodes.

$(SIGNATURES)

# Details

    - vx: solid vx-velocity at Vx nodes
    - vy: solid vy-velocity at Vy nodes
    - vxf: fluid vx-velocity at Vx nodes
    - vyf: fluid vy-velocity at Vy nodes
    - vxp: solid vx-velocity at P nodes
    - vyp: solid vy-velocity at P nodes
    - vxpf: fluid vx-velocity at P nodes
    - vypf: fluid vy-velocity at P nodes

# Returns

    - nothing
"""
function compute_velocities!(
    vx,
    vy,
    vxf,
    vyf,
    vxp,
    vyp,
    vxpf,
    vypf;
    coords::GridCoordinates=default_grid_coordinates(),
)
    Ny1, Nx1 = size(vxp)
    Nx = Nx1 - 1
    Ny = Ny1 - 1
    vxleft_val = strainrate * coords.xsize / 2.0
    vxright_val = -strainrate * coords.xsize / 2.0
    vytop_val = -strainrate * coords.ysize / 2.0
    vybottom_val = strainrate * coords.ysize / 2.0
    @inbounds begin
        # compute solid velocities at P nodes
        for j in 2:1:Nx, i in 2:1:Ny
            vxp[i, j] = 0.5 * (vx[i, j] + vx[i, j - 1])
            vyp[i, j] = 0.5 * (vy[i, j] + vy[i - 1, j])
            vxpf[i, j] = 0.5 * (vxf[i, j] + vxf[i, j - 1])
            vypf[i, j] = 0.5 * (vyf[i, j] + vyf[i - 1, j])
        end
        # apply boundary conditions
        # vxp
        # top: free slip
        @views @. vxp[1, 2:(Nx - 1)] = - bctop * vxp[2, 2:(Nx - 1)]
        # bottom: free slip
        @views @. vxp[Ny1, 2:(Nx - 1)] = - bcbottom * vxp[Ny, 2:(Nx - 1)]
        # left
        @views @. vxp[:, 1] = 2.0*vxleft_val - vxp[:, 2]
        # right
        @views @. vxp[:, Nx1] = 2.0*vxright_val - vxp[:, Nx]
        # vyp
        # left: free slip
        @views @. vyp[2:(Ny - 1), 1] = - bcleft * vyp[2:(Ny - 1), 2]
        # right: free slip
        @views @. vyp[2:(Ny - 1), Nx1] = - bcright * vyp[2:(Ny - 1), Nx]
        # top
        @views @. vyp[1, :] = 2.0*vytop_val - vyp[2, :]
        # bottom
        @views @. vyp[Ny1, :] = 2.0*vybottom_val - vyp[Ny, :]
        # vxpf
        # top: free slip
        @views @. vxpf[1, 2:(Nx - 1)] = - bcftop * vxpf[2, 2:(Nx - 1)]
        # bottom: free slip
        @views @. vxpf[Ny1, 2:(Nx - 1)] = - bcfbottom * vxpf[Ny, 2:(Nx - 1)]
        # left
        @views @. vxpf[:, 1] = 2.0*vxleft_val - vxpf[:, 2]
        # right
        @views @. vxpf[:, Nx1] = 2.0*vxright_val - vxpf[:, Nx]
        # vypf
        # left: free slip
        @views @. vypf[2:(Ny - 1), 1] = - bcfleft * vypf[2:(Ny - 1), 2]
        # right: free slip
        @views @. vypf[2:(Ny - 1), Nx1] = - bcfright * vypf[2:(Ny - 1), Nx]
        # top
        @views @. vypf[1, :] = 2.0*vytop_val - vypf[2, :]
        # bottom
        @views @. vypf[Ny1, :] = 2.0*vybottom_val - vypf[Ny, :]
    end # @inbounds
    return nothing
end # function compute_velocities!

"""
Compute rotatation rate in basic nodes based on velocity derivatives
at Vx and Vy nodes.

$(SIGNATURES)

# Details

    - vx: solid vx-velocity at Vx nodes
    - vy: solid vy-velocity at Vy nodes
    - wyx: rotation rate at basic nodes
  
# Returns

    - nothing
"""
function compute_rotation_rate!(
    vx, vy, wyx; coords::GridCoordinates=default_grid_coordinates()
)
    Ny, Nx = size(wyx)
    @unpack_coords coords dx dy
    for j in 1:1:Nx, i in 1:1:Ny
        @inbounds wyx[i, j] =
            0.5 *
            ((vy[i, j + 1]-vy[i, j])*inv(dx_val) - (vx[i + 1, j]-vx[i, j])*inv(dy_val))
    end
    return nothing
end # function compute_rotation_rate!

"""
Move markers with the solid velocity using classic Runge-Kutta integration (RK4).

$(SIGNATURES)

# Details

    - xm: x-coordinate of markers
    - ym: y-coordinate of markers
    - sxym: marker σxy
    - sxxm: marker σ′xx
    - vx: solid vx-velocity at Vx nodes
    - vy: solid vy-velocity at Vy nodes
    - wyx: rotation rate at basic nodes
    - marknum: number of markers in use
    - dt: computational time step

# Returns

    - nothing
"""
function move_markers_rk4!(
    xm,
    ym,
    sxym,
    sxxm,
    vx,
    vy,
    wyx,
    marknum,
    dt;
    coords::GridCoordinates=default_grid_coordinates(),
)
    @unpack_coords coords x y xvx yvx xvy yvy dx dy
    @unpack_coords coords jmin_basic jmax_basic imin_basic imax_basic
    @unpack_coords coords jmin_vx jmax_vx imin_vx imax_vx jmin_vy jmax_vy imin_vy imax_vy Nx Ny
    @inbounds begin
        Threads.@threads :dynamic for m in 1:1:marknum
            xmm = xmrk4 = xm[m]
            ymm = ymrk4 = ym[m]
            i, j, weights = fix_weights(
                xmrk4,
                ymrk4,
                x_val,
                y_val,
                dx_val,
                dy_val,
                jmin_basic_val,
                jmax_basic_val,
                imin_basic_val,
                imax_basic_val,
            )
            # interpolate local rotation rate from basic grid
            ωm = dot4(grid_vector(i, j, wyx), weights)
            # incremental rotation angle
            θ = dt * ωm
            # compute analytic stress rotation using σ′′xx = -σ′′yy
            sxxm₁ = sxxm[m]*cos(θ)^2 - sxxm[m]*sin(θ)^2-sxym[m]*sin(2.0*θ)
            sxym₁ = sxxm[m]*sin(2.0*θ) + sxym[m]*cos(2.0*θ)
            # update stresses
            sxxm[m] = sxxm₁
            sxym[m] = sxym₁
            # setup RK4 scheme 
            # RK4 coordinate positions A, B, C, D
            # RK4 velocities va, vb, vc, vd
            vxrk4 = @SVector zeros(4)
            vyrk4 = @SVector zeros(4)
            # advance marker using RK4 scheme on solid velocity
            for rk in 1:1:4
                # interpolate vx
                i, j, dxmj, dymi = fix_distances(
                    xmrk4,
                    ymrk4,
                    xvx_val,
                    yvx_val,
                    dx_val,
                    dy_val,
                    jmin_vx_val,
                    jmax_vx_val,
                    imin_vx_val,
                    imax_vx_val,
                )
                # compute vx velocity for left and right of current cell
                vxm₁₃ = vx[i, j]*(1.0-dxmj/dx_val) + vx[i, j + 1]*dxmj/dx_val
                vxm₂₄ = vx[i + 1, j]*(1.0-dxmj/dx_val) + vx[i + 1, j + 1]*dxmj/dx_val
                # compute second order vx velocity corrections
                if dxmj/dx_val >= 0.5
                    # in right half of cell but not at right edge of grid
                    if j < Nx_val-1
                        vxm₁₃ +=
                            0.5 *
                            ((dxmj/dx_val-0.5)^2) *
                            (vx[i, j] - 2.0*vx[i, j + 1] + vx[i, j + 2])
                        vxm₂₄ +=
                            0.5 *
                            ((dxmj/dx_val-0.5)^2) *
                            (vx[i + 1, j] - 2.0*vx[i + 1, j + 1] + vx[i + 1, j + 2])
                    end
                else
                    # in left half of cell but not at left edge of grid
                    if j > 1
                        vxm₁₃ +=
                            0.5 *
                            ((dxmj/dx_val-0.5)^2) *
                            (vx[i, j - 1] - 2.0*vx[i, j] + vx[i, j + 1])
                        vxm₂₄ +=
                            0.5 *
                            ((dxmj/dx_val-0.5)^2) *
                            (vx[i + 1, j - 1] - 2.0*vx[i + 1, j] + vx[i + 1, j + 1])
                    end
                end
                # compute current RK step vx
                vxrk4 = add_vrk4(vxrk4, vxm₁₃*(1.0-dymi/dy_val) + vxm₂₄*dymi/dy_val, rk)
                # interpolate vy
                i, j, dxmj, dymi = fix_distances(
                    xmrk4,
                    ymrk4,
                    xvy_val,
                    yvy_val,
                    dx_val,
                    dy_val,
                    jmin_vy_val,
                    jmax_vy_val,
                    imin_vy_val,
                    imax_vy_val,
                )
                # compute vy velocity for top and bottom of current cell
                vym₁₂ = vy[i, j]*(1.0-dymi/dy_val) + vy[i + 1, j]*dymi/dy_val
                vym₃₄ = vy[i, j + 1]*(1.0-dymi/dy_val) + vy[i + 1, j + 1]*dymi/dy_val
                # compute second order vy velocity corrections
                if dymi/dy_val >= 0.5
                    # in bottom half of cell but not at bottom edge of grid
                    if i < Ny_val-1
                        vym₁₂ +=
                            0.5 *
                            ((dymi/dy_val-0.5)^2) *
                            (vy[i, j] - 2.0*vy[i + 1, j] + vy[i + 2, j])
                        vym₃₄ +=
                            0.5 *
                            ((dymi/dy_val-0.5)^2) *
                            (vy[i, j + 1] - 2.0*vy[i + 1, j + 1] + vy[i + 2, j + 1])
                    end
                else
                    # in top half of cell but not at top edge of grid
                    if i > 1
                        vym₁₂ +=
                            0.5 *
                            ((dymi/dy_val-0.5)^2) *
                            (vy[i - 1, j] - 2.0*vy[i, j] + vy[i + 1, j])
                        vym₃₄ +=
                            0.5 *
                            ((dymi/dy_val-0.5)^2) *
                            (vy[i - 1, j + 1] - 2.0*vy[i, j + 1] + vy[i + 1, j + 1])
                    end
                end
                # compute current RK step vy
                vyrk4 = add_vrk4(vyrk4, vym₁₂*(1.0-dxmj/dx_val) + vym₃₄*dxmj/dx_val, rk)
                # calculate next RK step x and y positions if not at final step
                if rk < 4
                    xmrk4 = xmm + dt*crk4[rk]*vxrk4[rk]
                    ymrk4 = ymm + dt*crk4[rk]*vyrk4[rk]
                end
            end # RK4 solid velocity loop
            # advance marker using RK4 solid velocity
            xm[m] += dt * dot4(brk4, vxrk4)
            ym[m] += dt * dot4(brk4, vyrk4)
        end # marker loop
    end # @inbounds   
    return nothing
end # function move_markers_rk4!

"""
Backtrack pressure nodes using classic Runge-Kutta integration (RK4) 
to update total, solid, and fluid pressure under consideration of 
two-phase flow velocities.

$(SIGNATURES)

# Details

    - pr: total pressure at P nodes
    - pr0: previous time step total pressure at P nodes
    - ps: solid pressure at P nodes
    - ps0: previous time step solid pressure at P nodes
    - pf: fluid pressure at P nodes
    - pf0: previous time step fluid pressure at P nodes
    - vx: solid vx-velocity at Vx nodes
    - vy: solid vy-velocity at Vy nodes 
    - vxf: fluid vx-velocity at Vx nodes 
    - vyf: fluid vy-velocity at Vy nodes
    - dt: computational time step

# Returns

    - nothing
"""
function backtrace_pressures_rk4!(
    pr,
    pr0,
    ps,
    ps0,
    pf,
    pf0,
    vx,
    vy,
    vxf,
    vyf,
    dt;
    coords::GridCoordinates=default_grid_coordinates(),
)
    @unpack_coords coords xp yp xvx yvx xvy yvy dx dy
    @unpack_coords coords jmin_p jmax_p imin_p imax_p jmin_vx jmax_vx imin_vx imax_vx
    @unpack_coords coords jmin_vy jmax_vy imin_vy imax_vy Nx Ny

    @inbounds begin
        # setup RK4 scheme
        vxm = zeros(4)
        vym = zeros(4)
        # advance pressure generation
        pr0 .= pr
        ps0 .= ps
        # backtrace P nodes: total and solid pressure
        for jj in 2:1:Nx_val, ii in 2:1:Ny_val
            xA = xcur = xp_val[jj]
            yA = ycur = yp_val[ii]
            for rk in 1:1:4
                # interpolate vx
                i, j, dxmj, dymi = fix_distances(
                    xcur,
                    ycur,
                    xvx_val,
                    yvx_val,
                    dx_val,
                    dy_val,
                    jmin_vx_val,
                    jmax_vx_val,
                    imin_vx_val,
                    imax_vx_val,
                )
                # compute vx velocity for left and right of current cell
                vxm₁₃ = vx[i, j]*(1.0-dxmj/dx_val) + vx[i, j + 1]*dxmj/dx_val
                vxm₂₄ = vx[i + 1, j]*(1.0-dxmj/dx_val) + vx[i + 1, j + 1]*dxmj/dx_val
                # compute second order vx velocity corrections
                if dxmj/dx_val >= 0.5
                    if j < Nx_val-1
                        vxm₁₃ +=
                            0.5 *
                            ((dxmj/dx_val-0.5)^2) *
                            (vx[i, j] - 2.0*vx[i, j + 1] + vx[i, j + 2])
                        vxm₂₄ +=
                            0.5 *
                            ((dxmj/dx_val-0.5)^2) *
                            (vx[i + 1, j] - 2.0*vx[i + 1, j + 1] + vx[i + 1, j + 2])
                    end
                else
                    if j > 1
                        vxm₁₃ +=
                            0.5 *
                            ((dxmj/dx_val-0.5)^2) *
                            (vx[i, j - 1] - 2.0*vx[i, j] + vx[i, j + 1])
                        vxm₂₄ +=
                            0.5 *
                            ((dxmj/dx_val-0.5)^2) *
                            (vx[i + 1, j - 1] - 2.0*vx[i + 1, j] + vx[i + 1, j + 1])
                    end
                end
                # compute current RK step vx
                vxm[rk] = (1.0-dymi/dy_val)*vxm₁₃ + (dymi/dy_val)*vxm₂₄
                # interpolate vy
                i, j, dxmj, dymi = fix_distances(
                    xcur,
                    ycur,
                    xvy_val,
                    yvy_val,
                    dx_val,
                    dy_val,
                    jmin_vy_val,
                    jmax_vy_val,
                    imin_vy_val,
                    imax_vy_val,
                )
                # compute vy velocity for left and right of current cell
                vym₁₂ = vy[i, j]*(1.0-dymi/dy_val) + vy[i + 1, j]*dymi/dy_val
                vym₃₄ = vy[i, j + 1]*(1.0-dymi/dy_val) + vy[i + 1, j + 1]*dymi/dy_val
                # compute second order vy velocity corrections
                if dymi/dy_val >= 0.5
                    if i < Ny_val-1
                        vym₁₂ +=
                            0.5 *
                            ((dymi/dy_val-0.5)^2) *
                            (vy[i, j] - 2.0*vy[i + 1, j] + vy[i + 2, j])
                        vym₃₄ +=
                            0.5 *
                            ((dymi/dy_val-0.5)^2) *
                            (vy[i, j + 1] - 2.0*vy[i + 1, j + 1] + vy[i + 2, j + 1])
                    end
                else
                    if i > 1
                        vym₁₂=vym₁₂+1/2*((dymi/dy_val-0.5)^2)*(
                            vy[i - 1, j]-2*vy[i, j]+vy[i + 1, j]
                        )
                        vym₃₄=vym₃₄+1/2*((dymi/dy_val-0.5)^2)*(
                            vy[i - 1, j + 1]-2*vy[i, j + 1]+vy[i + 1, j + 1]
                        )
                    end
                end
                # compute current RK step vy
                vym[rk] = (1.0-dxmj/dx_val)*vym₁₂ + (dxmj/dx_val)*vym₃₄
                # calculate next RK step x and y positions if not at final 
                if rk==1 || rk==2
                    xcur=xA - 0.5*dt*vxm[rk]
                    ycur=yA - 0.5*dt*vym[rk]
                elseif rk==3
                    xcur = xA - dt*vxm[rk]
                    ycur = yA - dt*vym[rk]
                end
            end
            # compute effective velocity using RK4
            xcur = xA - dt*1//6*(vxm[1]+2*vxm[2]+2*vxm[3]+vxm[4])
            ycur = yA - dt*1//6*(vym[1]+2*vym[2]+2*vym[3]+vym[4])
            i, j, weights = fix_weights(
                xcur,
                ycur,
                xp_val,
                yp_val,
                dx_val,
                dy_val,
                jmin_p_val,
                jmax_p_val,
                imin_p_val,
                imax_p_val,
            )
            pr0[ii, jj] = dot4(grid_vector(i, j, pr), weights)
            ps0[ii, jj] = dot4(grid_vector(i, j, ps), weights)
        end # jj, ii total and solid pressure loop
        # backtrace P nodes: fluid pressure
        pf0 .= pf
        for jj in 2:1:Nx_val, ii in 2:1:Ny_val
            # Save initial nodal coordinates
            xA = xcur = xp_val[jj]
            yA = ycur = yp_val[ii]
            for rk in 1:1:4
                # interpolate vx
                i, j, dxmj, dymi = fix_distances(
                    xcur,
                    ycur,
                    xvx_val,
                    yvx_val,
                    dx_val,
                    dy_val,
                    jmin_vx_val,
                    jmax_vx_val,
                    imin_vx_val,
                    imax_vx_val,
                )
                # compute vx velocity for left and right of current cell
                vxm₁₃ = vxf[i, j]*(1.0-dxmj/dx_val) + vxf[i, j + 1]*dxmj/dx_val
                vxm₂₄ = vxf[i + 1, j]*(1.0-dxmj/dx_val) + vxf[i + 1, j + 1]*dxmj/dx_val
                # compute second order vx velocity corrections
                if dxmj/dx_val>=0.5
                    if j < Nx_val-1
                        vxm₁₃ +=
                            0.5 *
                            ((dxmj/dx_val-0.5)^2) *
                            (vxf[i, j] - 2.0*vxf[i, j + 1] + vxf[i, j + 2])
                        vxm₂₄ +=
                            0.5 *
                            ((dxmj/dx_val-0.5)^2) *
                            (vxf[i + 1, j] - 2.0*vxf[i + 1, j + 1] + vxf[i + 1, j + 2])
                    end
                else
                    if j > 1
                        vxm₁₃ +=
                            0.5 *
                            ((dxmj/dx_val-0.5)^2) *
                            (vxf[i, j - 1] - 2.0*vxf[i, j] + vxf[i, j + 1])
                        vxm₂₄ +=
                            0.5 *
                            ((dxmj/dx_val-0.5)^2) *
                            (vxf[i + 1, j - 1] - 2.0*vxf[i + 1, j] + vxf[i + 1, j + 1])
                    end
                end
                # compute current RK step vx
                vxm[rk] = (1.0-dymi/dy_val)*vxm₁₃ + (dymi/dy_val)*vxm₂₄
                # interpolate vy
                i, j, dxmj, dymi = fix_distances(
                    xcur,
                    ycur,
                    xvy_val,
                    yvy_val,
                    dx_val,
                    dy_val,
                    jmin_vy_val,
                    jmax_vy_val,
                    imin_vy_val,
                    imax_vy_val,
                )
                # compute vy velocity for top and bottom of current cell
                vym₁₂ = vyf[i, j]*(1.0-dymi/dy_val) + vyf[i + 1, j]*dymi/dy_val
                vym₃₄ = vyf[i, j + 1]*(1.0-dymi/dy_val) + vyf[i + 1, j + 1]*dymi/dy_val
                # compute second order vy velocity corrections
                if dymi/dy_val >= 0.5
                    if i < Ny_val-1
                        vym₁₂ +=
                            0.5 *
                            ((dymi/dy_val-0.5)^2) *
                            (vyf[i, j] - 2.0*vyf[i + 1, j] + vyf[i + 2, j])
                        vym₃₄ +=
                            0.5 *
                            ((dymi/dy_val-0.5)^2) *
                            (vyf[i, j + 1] - 2.0*vyf[i + 1, j + 1] + vyf[i + 2, j + 1])
                    end
                else
                    if i > 1
                        vym₁₂ +=
                            0.5 *
                            ((dymi/dy_val-0.5)^2) *
                            (vyf[i - 1, j] - 2.0*vyf[i, j] + vyf[i + 1, j])
                        vym₃₄ +=
                            0.5 *
                            ((dymi/dy_val-0.5)^2) *
                            (vyf[i - 1, j + 1] - 2.0*vyf[i, j + 1] + vyf[i + 1, j + 1])
                    end
                end
                # compute current RK step vy
                vym[rk] = (1.0-dxmj/dx_val)*vym₁₂ + (dxmj/dx_val)*vym₃₄
                # calculate next RK step x and y positions if not at final 
                if rk==1 || rk==2
                    xcur = xA - 0.5*dt*vxm[rk]
                    ycur = yA - 0.5*dt*vym[rk]
                elseif rk==3
                    xcur = xA - dt*vxm[rk]
                    ycur = yA - dt*vym[rk]
                end
            end
            # compute effective velocity using RK4
            xcur = xA - dt*1//6*(vxm[1]+2*vxm[2]+2*vxm[3]+vxm[4])
            ycur = yA - dt*1//6*(vym[1]+2*vym[2]+2*vym[3]+vym[4])
            i, j, weights = fix_weights(
                xcur,
                ycur,
                xp_val,
                yp_val,
                dx_val,
                dy_val,
                jmin_p_val,
                jmax_p_val,
                imin_p_val,
                imax_p_val,
            )
            pf0[ii, jj] = dot4(grid_vector(i, j, pf), weights)
        end
    end # inbounds
    return nothing
end # function backtrace_pressures_rk4!

"""
Update marker population geometry status given a marker number and 
nearest top/left marker grid point.

$(SIGNATURES)

# Details

    - m: marker number
    - i: vertical index of top/left marker grid point
    - j: horizontal index of top/left marker grid point
    - xm: horizontal x-position of markers
	- ym: vertical y-position of markers
    - mdis: minimum distance of marker launch anchor points to nearest marker
    - mnum: number of marker nearest to marker launch anchor positions

# Returns

    - nothing
"""
function update_marker_population_geometry!(
    m, i, j, xm, ym, mdis, mnum, xxm_axis=xxm, yym_axis=yym
)
    @inbounds begin
        dismij = distance(xm[m], ym[m], xxm_axis[j], yym_axis[i])
        dismi1j = distance(xm[m], ym[m], xxm_axis[j], yym_axis[i + 1])
        dismij1 = distance(xm[m], ym[m], xxm_axis[j + 1], yym_axis[i])
        dismi1j1 = distance(xm[m], ym[m], xxm_axis[j + 1], yym_axis[i + 1])
        if dismij < mdis[i, j]
            mdis[i, j] = dismij
            mnum[i, j] = m
        end
        if dismi1j < mdis[i + 1, j]
            mdis[i + 1, j] = dismi1j
            mnum[i + 1, j] = m
        end
        if dismij1 < mdis[i, j + 1]
            mdis[i, j + 1] = dismij1
            mnum[i, j + 1] = m
        end
        if dismi1j1 < mdis[i + 1, j + 1]
            mdis[i + 1, j + 1] = dismi1j1
            mnum[i + 1, j + 1] = m
        end
    end # @inbounds
    return nothing
end

"""
Add markers to populate currently sparsely filled grid areas.

$(SIGNATURES)

# Details

    - xm: horizontal x-position of markers
	- ym: vertical y-position of markers
	- tm: type of markers
	- tkm: temperature of markers 
	- phim: porosity of markers 
	- sxxm: marker σ′xx of markers
	- sxym: σxy of markers
	- etavpm: viscoplastic viscosity of markers
    - phinewm: reacted porosity of markers
    - pfm0: previous fluid pressure of markers
    - XWsolidm: melt molar fraction of markers
    - XWsolidm0: previous melt molar fraction of markers
    - rhototalm: total density of markers
    - rhocptotalm : total volumetric heat capacity of markers
    - etatotalm: total viscosity of markers
    - hrtotalm: total radiogenic heat production of markers
    - ktotalm: total thermal conductivity of markers
    - inv_gggtotalm: inverse of total shear modulus of markers
    - fricttotalm: total friction coefficient of markers
    - cohestotalm: total compressive strength of markers
    - tenstotalm: total tensile strength of markers
    - rhofluidcur: fluid density of markers
    - alphasolidcur: solid thermal expansion coefficient of markers
    - alphafluidcur: fluid thermal expansion coefficient of markers
    - tkm_rhocptotalm: total thermal energy of markers
    - etafluidcur_inv_kphim: fluid viscosity over permeability of markers
	- mdis: minimum distance of marker launch anchor points to nearest marker 
	- mnum: number of marker nearest to marker launch anchor positions
    - s33m: keyword, marker out-of-plane deviatoric stress τ33 [Pa], copied from the source marker when given (default `nothing`)
    - n_rock_m, v_metal_m: keywords, amount of rock and volume of metal of the markers, shared in equal parts between the source marker and the new one when given (default `nothing`)

# Returns

    - marknum: updated number of markers in use
"""
function replenish_markers!(
    xm,
    ym,
    tm,
    tkm,
    phim,
    sxxm,
    sxym,
    etavpm,
    phinewm,
    pfm0,
    XWsolidm,
    XWsolidm0,
    rhototalm,
    rhocptotalm,
    etatotalm,
    hrtotalm,
    ktotalm,
    inv_gggtotalm,
    fricttotalm,
    cohestotalm,
    tenstotalm,
    rhofluidcur,
    alphasolidcur,
    alphafluidcur,
    tkm_rhocptotalm,
    etafluidcur_inv_kphim,
    mdis,
    mnum;
    Fm=nothing,
    randomized=random_markers,
    coords::GridCoordinates=default_grid_coordinates(),
    Xfem=nothing,
    Xfem0=nothing,
    Xfe_bulk=nothing,
    w_Fe_silicate0_m=nothing,
    XH2Om=nothing,
    XCm=nothing,
    XNm=nothing,
    XSm=nothing,
    Xfe_H_m=nothing,
    Xfe_C_m=nothing,
    Xfe_N_m=nothing,
    Xfe_S_m=nothing,
    Xmin_troilite_m=nothing,
    Xmin_schreibersite_m=nothing,
    Xmin_cohenite_m=nothing,
    Xmin_graphite_m=nothing,
    Xmin_nitride_m=nothing,
    Xmin_metal_matrix_m=nothing,
    t_accreted=nothing,
    hcnspo_props=nothing,
    F_extract_m=nothing,
    X_graphite_m=nothing,
    redox_props=nothing,
    rng::AbstractRNG=Random.default_rng(),
    s33m=nothing,
    porosity_props=nothing,
    hydrothermal_props=nothing,
    water_rock_props=nothing,
    hydration_props=nothing,
    n_rock_m=nothing,
    v_metal_m=nothing,
)
    Nym_val, Nxm_val = size(mnum)
    @unpack_coords coords xxm yym dxm dym jmin_m jmax_m imin_m imax_m Nxmc Nymc
    # reset marker population geometry tracker
    mdis .= mdis_init
    mnum .= 0
    # establish marker distribution
    @inbounds begin
        for m in 1:1:length(xm)
            i, j = fix(
                xm[m],
                ym[m],
                xxm_val,
                yym_val,
                dxm_val,
                dym_val,
                jmin_m_val,
                jmax_m_val,
                imin_m_val,
                imax_m_val,
            )
            update_marker_population_geometry!(
                m, i, j, xm, ym, mdis, mnum, xxm_val, yym_val
            )
        end
        dii = 5 * Nymc_val
        djj = 5 * Nxmc_val
        for j in 1:1:Nxm_val, i in 1:1:Nym_val
            if mnum[i, j] == 0
                for jj in max(j - djj, 1):1:min(j + djj, Nxm_val)
                    for ii in max(i - dii, 1):1:min(i + dii, Nym_val)
                        if mnum[ii, jj] > 0
                            m = mnum[ii, jj]
                            dismij = distance(xm[m], ym[m], xxm_val[j], yym_val[i])
                            if dismij < mdis[i, j]
                                mdis[i, j] = dismij
                                mnum[i, j] = -m
                            end
                        end
                    end
                end
                # add new marker            
                if mnum[i, j] < 0
                    # add marker
                    if randomized
                        # production runs
                        push!(xm, xxm_val[j] + (rand(rng)-0.5)*dxm_val)
                        push!(ym, yym_val[i] + (rand(rng)-0.5)*dym_val)
                    else
                        # for testing
                        push!(xm, xxm_val[j])
                        push!(ym, yym_val[i])
                    end
                    # copy marker properties
                    m = -mnum[i, j]
                    push!(tm, tm[m])
                    push!(tkm, tkm[m])
                    push!(phim, phim[m])
                    push!(sxxm, sxxm[m])
                    push!(sxym, sxym[m])
                    if s33m !== nothing
                        push!(s33m, s33m[m])
                    end
                    for amount in (n_rock_m, v_metal_m)
                        amount === nothing && continue
                        amount[m] /= 2
                        push!(amount, amount[m])
                    end
                    push!(etavpm, etavpm[m])
                    push!(phinewm, phinewm[m])
                    push!(pfm0, pfm0[m])
                    push!(XWsolidm, XWsolidm[m])
                    push!(XWsolidm0, XWsolidm0[m])
                    if Fm !== nothing
                        push!(Fm, Fm[m])
                    end
                    push!(rhototalm, rhototalm[m])
                    push!(rhocptotalm, rhocptotalm[m])
                    push!(etatotalm, etatotalm[m])
                    push!(hrtotalm, hrtotalm[m])
                    push!(ktotalm, ktotalm[m])
                    push!(inv_gggtotalm, inv_gggtotalm[m])
                    push!(fricttotalm, fricttotalm[m])
                    push!(cohestotalm, cohestotalm[m])
                    push!(tenstotalm, tenstotalm[m])
                    push!(rhofluidcur, rhofluidcur[m])
                    push!(alphasolidcur, alphasolidcur[m])
                    push!(alphafluidcur, alphafluidcur[m])
                    push!(tkm_rhocptotalm, tkm_rhocptotalm[m])
                    push!(etafluidcur_inv_kphim, etafluidcur_inv_kphim[m])
                    for opt_vec in (
                        Xfem,
                        Xfem0,
                        Xfe_bulk,
                        w_Fe_silicate0_m,
                        XH2Om,
                        XCm,
                        XNm,
                        XSm,
                        Xfe_H_m,
                        Xfe_C_m,
                        Xfe_N_m,
                        Xfe_S_m,
                        Xmin_troilite_m,
                        Xmin_schreibersite_m,
                        Xmin_cohenite_m,
                        Xmin_graphite_m,
                        Xmin_nitride_m,
                        Xmin_metal_matrix_m,
                        t_accreted,
                        F_extract_m,
                        X_graphite_m,
                    )
                        opt_vec !== nothing && push!(opt_vec, opt_vec[m])
                    end
                    for grp_props in (
                        hcnspo_props,
                        redox_props,
                        porosity_props,
                        hydrothermal_props,
                        water_rock_props,
                        hydration_props,
                    )
                        grp_props === nothing && continue
                        for prop in values(grp_props)
                            push!(prop, prop[m])
                        end
                    end
                end
            end
        end
    end # @inbounds  
    return length(xm)
end # function replenish_markers!

"""
    replenish_markers!(markers::MarkerArrays, mdis, mnum; kwargs...)

Replenish markers in underpopulated cells across core and all active groups in `markers.groups`.
"""
function replenish_markers!(
    markers::MarkerArrays,
    mdis::AbstractMatrix{<:Real},
    mnum::AbstractMatrix{<:Integer};
    randomized::Bool=random_markers,
    coords::GridCoordinates=default_grid_coordinates(),
    cfg::Union{Nothing,SimulationConfig}=nothing,
    rng::AbstractRNG=Random.default_rng(),
)
    Fm = markers.Fm
    Xfem = haskey(markers.groups, :metal) ? markers.groups.metal.Xfem : nothing
    Xfem0 = haskey(markers.groups, :metal) ? markers.groups.metal.Xfem0 : nothing
    Xfe_bulk = haskey(markers.groups, :metal) ? markers.groups.metal.Xfe_bulk : nothing
    Xfe_H_m = haskey(markers.groups, :metal) ? markers.groups.metal.Xfe_H_m : nothing
    Xfe_C_m = haskey(markers.groups, :metal) ? markers.groups.metal.Xfe_C_m : nothing
    Xfe_N_m = haskey(markers.groups, :metal) ? markers.groups.metal.Xfe_N_m : nothing
    Xfe_S_m = haskey(markers.groups, :metal) ? markers.groups.metal.Xfe_S_m : nothing
    w_Fe_silicate0_m =
        haskey(markers.groups, :metal) ? markers.groups.metal.w_Fe_silicate0_m : nothing

    XH2Om = haskey(markers.groups, :volatiles) ? markers.groups.volatiles.XH2Om : nothing
    XCm = haskey(markers.groups, :volatiles) ? markers.groups.volatiles.XCm : nothing
    XNm = haskey(markers.groups, :volatiles) ? markers.groups.volatiles.XNm : nothing
    XSm = haskey(markers.groups, :volatiles) ? markers.groups.volatiles.XSm : nothing
    X_graphite_m =
        haskey(markers.groups, :volatiles) ? markers.groups.volatiles.X_graphite_m : nothing
    F_extract_m =
        haskey(markers.groups, :volatiles) ? markers.groups.volatiles.F_extract_m : nothing

    Xmin_troilite_m =
        haskey(markers.groups, :phase) ? markers.groups.phase.Xmin_troilite_m : nothing
    Xmin_schreibersite_m =
        haskey(markers.groups, :phase) ? markers.groups.phase.Xmin_schreibersite_m : nothing
    Xmin_cohenite_m =
        haskey(markers.groups, :phase) ? markers.groups.phase.Xmin_cohenite_m : nothing
    Xmin_graphite_m =
        haskey(markers.groups, :phase) ? markers.groups.phase.Xmin_graphite_m : nothing
    Xmin_nitride_m =
        haskey(markers.groups, :phase) ? markers.groups.phase.Xmin_nitride_m : nothing
    Xmin_metal_matrix_m =
        haskey(markers.groups, :phase) ? markers.groups.phase.Xmin_metal_matrix_m : nothing

    t_accreted =
        haskey(markers.groups, :accretion) ? markers.groups.accretion.t_accreted : nothing
    hcnspo_props = haskey(markers.groups, :hcnspo) ? markers.groups.hcnspo : nothing
    redox_props = haskey(markers.groups, :redox) ? markers.groups.redox : nothing
    porosity_props = haskey(markers.groups, :porosity) ? markers.groups.porosity : nothing
    hydrothermal_props =
        haskey(markers.groups, :hydrothermal) ? markers.groups.hydrothermal : nothing
    water_rock_props =
        haskey(markers.groups, :water_rock) ? markers.groups.water_rock : nothing
    hydration_props = get(markers.groups, :hydration_history, nothing)

    old_len = length(markers)
    marknum_new = replenish_markers!(
        markers.xm,
        markers.ym,
        markers.tm,
        markers.tkm,
        markers.phim,
        markers.sxxm,
        markers.sxym,
        markers.etavpm,
        markers.phinewm,
        markers.pfm0,
        markers.XWsolidm,
        markers.XWsolidm0,
        markers.rhototalm,
        markers.rhocptotalm,
        markers.etatotalm,
        markers.hrtotalm,
        markers.ktotalm,
        markers.inv_gggtotalm,
        markers.fricttotalm,
        markers.cohestotalm,
        markers.tenstotalm,
        markers.rhofluidcur,
        markers.alphasolidcur,
        markers.alphafluidcur,
        markers.tkm_rhocptotalm,
        markers.etafluidcur_inv_kphim,
        mdis,
        mnum;
        Fm=Fm,
        randomized=randomized,
        coords=coords,
        Xfem=Xfem,
        Xfem0=Xfem0,
        Xfe_bulk=Xfe_bulk,
        XH2Om=XH2Om,
        XCm=XCm,
        XNm=XNm,
        XSm=XSm,
        Xfe_H_m=Xfe_H_m,
        Xfe_C_m=Xfe_C_m,
        n_rock_m=markers.n_rock_m,
        v_metal_m=markers.v_metal_m,
        Xfe_N_m=Xfe_N_m,
        Xfe_S_m=Xfe_S_m,
        w_Fe_silicate0_m=w_Fe_silicate0_m,
        Xmin_troilite_m=Xmin_troilite_m,
        Xmin_schreibersite_m=Xmin_schreibersite_m,
        Xmin_cohenite_m=Xmin_cohenite_m,
        Xmin_graphite_m=Xmin_graphite_m,
        Xmin_nitride_m=Xmin_nitride_m,
        Xmin_metal_matrix_m=Xmin_metal_matrix_m,
        t_accreted=t_accreted,
        hcnspo_props=hcnspo_props,
        F_extract_m=F_extract_m,
        X_graphite_m=X_graphite_m,
        redox_props=redox_props,
        rng=rng,
        s33m=markers.s33m,
        porosity_props=porosity_props,
        hydrothermal_props=hydrothermal_props,
        water_rock_props=water_rock_props,
        hydration_props=hydration_props,
    )

    if marknum_new > old_len
        resize!(markers.w3d_m, marknum_new)
        for m in (old_len + 1):marknum_new
            markers.w3d_m[m] = marker_out_of_plane_length(
                markers.xm[m], markers.ym[m], coords.xcenter, coords.ycenter
            )
        end
    end

    return marknum_new
end

"""
Apply xy (basic grid) and xx (P grid) subgrid stress diffusion to markers.

$(SIGNATURES)

# Details

    - xm: marker x-coordinates
    - ym: marker y-coordinates
    - tm: marker type
    - inv_gggtotalm: inverse of total shear modulus of markers
    - sxxm: marker σ′xx [Pa]
    - sxym: marker σxy [Pa]
    - SXX0: σ₀′xx at P nodes [1/s]
    - SXY0: σ₀xy at basic nodes [1/s]
    - DSXX: stress change Δσ′xx at P nodes
    - DSXY: stress change Δσxy at basic nodes
    - SXXSUM: interpolation of SXX at P nodes
    - SXYSUM: interpolation of SXY at basic nodes
    - WTPSUM: interpolation weights at P nodes
    - WTSUM: interpolation weights at basic nodes
    - dt: computational time step
    - marknum: total number of markers in use
    - coords: staggered grid coordinates
    - dsubgrids: subgrid stress diffusion damping coefficient
    - etavpm: optional marker viscoelastic viscosity vector [Pa s]
    - etasolidm: phase solid viscosity vector [Pa s]
    - s33m: keyword, marker τ33 [Pa]; relaxed like `sxxm` when `s33m`, `S330`, `DS33` and `S33SUM` are all given
    - S330: keyword, τ33 at P nodes [Pa]
    - DS33: keyword, τ33 change at P nodes [Pa], corrected like `DSXX`
    - S33SUM: keyword, interpolation of the τ33 correction at P nodes

# Returns
    
    - nothing
"""
function apply_subgrid_stress_diffusion!(
    xm,
    ym,
    tm,
    inv_gggtotalm,
    sxxm,
    sxym,
    SXX0,
    SXY0,
    DSXX,
    DSXY,
    SXXSUM,
    SXYSUM,
    WTPSUM,
    WTSUM,
    dt,
    marknum;
    coords::GridCoordinates=default_grid_coordinates(),
    dsubgrids::Real=dsubgrids,
    etavpm=nothing,
    etasolidm=etasolidm,
    s33m=nothing,
    S330=nothing,
    DS33=nothing,
    S33SUM=nothing,
)
    # only perform subgrid stress diffusion if enabled by dsubgrids > 0
    if dsubgrids == 0.0
        return nothing
    end
    do_s33 = s33m !== nothing && S330 !== nothing && DS33 !== nothing && S33SUM !== nothing
    do_s33 && (S33SUM .= 0.0)
    Ny, Nx = size(SXYSUM)
    @unpack_coords coords xp yp x y dx dy jmin_p jmax_p imin_p imax_p jmin_basic jmax_basic imin_basic imax_basic
    # reset interpolation arrays
    SXXSUM .= 0.0
    WTPSUM .= 0.0
    SXYSUM .= 0.0
    WTSUM .= 0.0
    # iterate over markers
    for m in 1:1:marknum
        @inbounds i_p, j_p, weights_p = fix_weights(
            xm[m],
            ym[m],
            xp_val,
            yp_val,
            dx_val,
            dy_val,
            jmin_p_val,
            jmax_p_val,
            imin_p_val,
            imax_p_val,
        )
        @inbounds i_basic, j_basic, weights_basic = fix_weights(
            xm[m],
            ym[m],
            x_val,
            y_val,
            dx_val,
            dy_val,
            jmin_basic_val,
            jmax_basic_val,
            imin_basic_val,
            imax_basic_val,
        )
        @inbounds eta_m =
            (etavpm !== nothing && etavpm[m] > 0.0) ? etavpm[m] : etasolidm[tm[m]]
        @inbounds denom_m = eta_m * inv_gggtotalm[m]
        @inbounds relax_factor =
            denom_m > 0.0 ? (exp(-dsubgrids * dt / denom_m) - 1.0) : 0.0
        # σ₀′xx at P nodes
        # compute marker-node σ′xx difference
        @inbounds δσxxm₀ = sxxm[m] - dot4(grid_vector(i_p, j_p, SXX0), weights_p)
        # time-relax σ′xx difference
        @inbounds δσxxm₀ *= relax_factor
        # correct marker stress
        @inbounds sxxm[m] += δσxxm₀
        # update subgrid diffusion on P nodes
        interpolate_add_to_grid!(i_p, j_p, weights_p, δσxxm₀, SXXSUM)
        interpolate_add_to_grid!(i_p, j_p, weights_p, 1.0, WTPSUM)
        do_s33 &&
            relax_marker_s33!(m, i_p, j_p, weights_p, relax_factor, s33m, S330, S33SUM)
        # σ₀xy at basic nodes
        # compute marker-node σxy difference
        @inbounds δσxy₀ = sxym[m] - dot4(grid_vector(i_basic, j_basic, SXY0), weights_basic)
        # time-relax σxy difference
        @inbounds δσxy₀ *= relax_factor
        # correct marker stress
        @inbounds sxym[m] += δσxy₀
        # update subgrid diffusion on basic nodes
        interpolate_add_to_grid!(i_basic, j_basic, weights_basic, δσxy₀, SXYSUM)
        interpolate_add_to_grid!(i_basic, j_basic, weights_basic, 1.0, WTSUM)
    end
    # compute DSXXsubgrid and update DSXX at inner P nodes
    @views @. DSXX[2:Ny, 2:Nx][WTPSUM[2:Ny, 2:Nx] > 0.0] -= (
        SXXSUM[2:Ny, 2:Nx][WTPSUM[2:Ny, 2:Nx] > 0.0] /
        WTPSUM[2:Ny, 2:Nx][WTPSUM[2:Ny, 2:Nx] > 0.0]
    )
    # compute DSXYsubgrid and update DSXY at all basic nodes
    @views @. DSXY[WTSUM[:, :] > 0.0] -=
        SXYSUM[:, :][WTSUM[:, :] > 0.0] / WTSUM[:, :][WTSUM[:, :] > 0.0]
    if do_s33
        @views @. DS33[2:Ny, 2:Nx][WTPSUM[2:Ny, 2:Nx] > 0.0] -= (
            S33SUM[2:Ny, 2:Nx][WTPSUM[2:Ny, 2:Nx] > 0.0] /
            WTPSUM[2:Ny, 2:Nx][WTPSUM[2:Ny, 2:Nx] > 0.0]
        )
    end
    return nothing
end # function apply_subgrid_stress_diffusion!

"""
Relax the out-of-plane stress of one marker toward the P-node value and scatter the correction.

$(SIGNATURES)

# Arguments

    - m: marker index
    - i_p: top P-node row index of the marker cell
    - j_p: left P-node column index of the marker cell
    - weights_p: bilinear weights of the four surrounding P nodes [-]
    - relax_factor: `exp(-dsubgrids * dt / (eta / G)) - 1` [-]
    - s33m: marker τ33 [Pa], corrected in place
    - S330: τ33 at P nodes [Pa]
    - S33SUM: accumulator receiving the weighted correction at P nodes [Pa]

# Returns

    - nothing

# Throws

    - `BoundsError` if the indices lie outside the arrays
"""
function relax_marker_s33!(m, i_p, j_p, weights_p, relax_factor, s33m, S330, S33SUM)
    @inbounds δσ33₀ = s33m[m] - dot4(grid_vector(i_p, j_p, S330), weights_p)
    @inbounds δσ33₀ *= relax_factor
    @inbounds s33m[m] += δσ33₀
    interpolate_add_to_grid!(i_p, j_p, weights_p, δσ33₀, S33SUM)
    return nothing
end

"""
Update marker stress based on xy (basic grid) and xx (P grid) stress changes.

$(SIGNATURES)

# Details

    - xm: x-coordinates of markers
    - ym: y-coordinates of markers
    - sxxm: marker σ′xx [Pa]
    - sxym: marker σxy [Pa]
    - DSXX: stress change Δσ′xx at P nodes
    - DSXY: stress change Δσxy at basic nodes
    - marknum: total number of markers in use
    - s33m: keyword, marker τ33 [Pa]; updated with `DS33` when both are given
    - DS33: keyword, τ33 change at P nodes [Pa]

# Returns

    - nothing
"""
function update_marker_stress!(
    xm,
    ym,
    sxxm,
    sxym,
    DSXX,
    DSXY,
    marknum;
    coords::GridCoordinates=default_grid_coordinates(),
    s33m=nothing,
    DS33=nothing,
)
    Ny, Nx = size(DSXY)
    @unpack_coords coords xp yp x y dx dy
    do_s33 = s33m !== nothing && DS33 !== nothing
    @threads :dynamic for m in 1:1:marknum
        @inbounds i_p, j_p, weights_p = fix_weights(
            xm[m], ym[m], xp_val, yp_val, dx_val, dy_val, 2, Nx-1, 2, Ny-1
        )
        @inbounds i_basic, j_basic, weights_basic = fix_weights(
            xm[m], ym[m], x_val, y_val, dx_val, dy_val, 1, Nx-1, 1, Ny-1
        )
        # interpolate updated DSXX, DSXY back to markers
        interpolate_add_to_marker!(m, i_p, j_p, weights_p, sxxm, DSXX)
        interpolate_add_to_marker!(m, i_basic, j_basic, weights_basic, sxym, DSXY)
        do_s33 && interpolate_add_to_marker!(m, i_p, j_p, weights_p, s33m, DS33)
    end
    return nothing
end # function update_marker_stress!

"""
Heat capacity [J/(m^3 K)] and conductivity [W/(m K)] of marker `m` for the relaxation of its
temperature.

$(SIGNATURES)

# Arguments
- `m`: marker index
- `tm`, `tkm`, `phim`: type, temperature [K] and porosity of the markers
- `mode`: marker property computation mode

# Keywords
- `phi_dry`, `rhocptotalm`, `ktotalm`, `rho_ice_val`, `tmfluidphase`, `filling`: as in
  [`apply_subgrid_temperature_diffusion!`](@ref)

# Returns
- `(rhocp, k)`: the values of the step where they are positive, else the constitutive values
"""
@inline function _relaxation_properties(
    m,
    tm,
    tkm,
    phim,
    mode;
    phi_dry,
    rhocptotalm,
    ktotalm,
    rho_ice_val,
    tmfluidphase,
    filling,
)
    @inbounds rhocp_m = if rhocptotalm !== nothing && rhocptotalm[m] > 0.0
        rhocptotalm[m]
    elseif phi_dry !== nothing
        rhocpsolidm[tm[m]] * (1.0 - phi_dry[m])
    elseif filling !== nothing
        total(rhocpsolidm[tm[m]], filling(tkm[m]), phim[m])
    else
        total(
            rhocpsolidm[tm[m]],
            compute_rhocpfluidm(
                tkm[m], mode; tmfluidphase=tmfluidphase, rho_ice=rho_ice_val
            ),
            phim[m],
        )
    end
    @inbounds k_m = if ktotalm !== nothing && ktotalm[m] > 0.0
        ktotalm[m]
    elseif phi_dry !== nothing
        k_porous(compute_ksolidm(tkm[m], mode), phi_dry[m])
    else
        k_pores = if filling !== nothing
            pore_conductivity(filling, tkm[m])
        else
            compute_kfluidm(tkm[m], mode; tmfluidphase=tmfluidphase)
        end
        ktotal(compute_ksolidm(tkm[m], mode), k_pores, phim[m])
    end
    return rhocp_m, k_m
end

"""
Apply subgrid temperature diffusion to markers.

$(SIGNATURES)

# Details

A rock marker takes only the grid increment from step 2 on, so the difference between
its temperature and the grid temperature at its position adds up over the steps. This
step relaxes that difference by the factor
`exp(-dsubgridt * k * dt / rhocp * 2 (1/dx^2 + 1/dy^2)) - 1` and subtracts the
heat-capacity-weighted node mean of the corrections from `DT`, so the rock heat of the
step is unchanged. Sticky-air markers take no part: the next step resets them to the
ambient temperature, so heat given to them would be lost. The weights are the 2-D
bilinear weights, also under the spherical metric.

    - xm: marker x-coordinates
    - ym: marker y-coordinates
    - tm: marker type
    - tkm: marker temperature
    - phim: marker porosity
    - tk1: current temperature at P nodes
    - DT: temperature change at P nodes
    - TKSUM: interpolation of TK at P nodes
    - RHOCPSUM: interpolation of RHOCP at P nodes
    - dt: computational time step [s]
    - marknum: total number of markers in use
    - mode: marker property computation mode
        - 1: dynamic, based on (Touloukian, 1970; Hobbs, 1974;
             Travis and Schubert, 2005)
        - 2: constant parameter rhocpfluidm
    - dsubgridt: relaxation factor, 0 switches the step off
    - phi_dry: dry porosity of the markers (Henke et al. 2012), or `nothing`
    - rhocptotalm, ktotalm: marker volumetric heat capacity and conductivity of the step;
      an entry that is not positive, or `nothing`, uses the constitutive value
    - fixed: Bool mask of the P nodes with a fixed temperature, or `nothing`; `DT` does
      not change there, so the relaxation heat of those nodes is boundary heat
    - rho_ice_val: frozen pore-ice density below `tmfluidphase` [kg/m³]
    - tmfluidphase: effective pore-fluid liquidus (melting threshold) temperature [K]
    - filling: ice and water with a heat capacity that depends on temperature, or `nothing`; the
      nodes then take back the integral of the heat capacity, and `rhocptotalm` counts at `tkm`

# Returns

    - nothing

# Throws

    - `DomainError`: if `dsubgridt` or `dt` is negative or not finite
    - `ArgumentError`: if `dsubgridt` and `dt` are positive and `tk1`, `DT`, `TKSUM` or
      `RHOCPSUM` does not have the size of the P grid
    - `DomainError`: if the position of a rock marker is not finite
"""
function apply_subgrid_temperature_diffusion!(
    xm,
    ym,
    tm,
    tkm,
    phim,
    tk1,
    DT,
    TKSUM,
    RHOCPSUM,
    dt,
    marknum,
    mode;
    coords::GridCoordinates=default_grid_coordinates(),
    dsubgridt::Real=1.0,
    phi_dry=nothing,
    rhocptotalm=nothing,
    ktotalm=nothing,
    fixed=nothing,
    rho_ice_val::Real=ρH₂Oᶠ,
    tmfluidphase::Real=tmfluidphase,
    filling::Union{Nothing,PoreFilling}=nothing,
)
    (isfinite(dsubgridt) && dsubgridt >= 0.0) ||
        throw(DomainError(dsubgridt, "dsubgridt must be finite and non-negative"))
    (isfinite(dt) && dt >= 0.0) ||
        throw(DomainError(dt, "dt must be finite and non-negative"))
    # nothing relaxes in a zero step (and 0 / 0 at zero heat capacity is avoided)
    if dsubgridt == 0.0 || dt == 0.0
        return nothing
    end
    p_size = (coords.Ny1, coords.Nx1)
    all(a -> size(a) == p_size, (tk1, DT, TKSUM, RHOCPSUM)) ||
        throw(ArgumentError("tk1, DT, TKSUM and RHOCPSUM must have the size of the P grid"))
    Ny1, Nx1 = p_size
    @unpack_coords coords xp yp dx dy jmin_p jmax_p imin_p imax_p
    # reset interpolation arrays
    TKSUM .= 0.0
    RHOCPSUM .= 0.0
    # iterate over markers
    for m in 1:1:marknum
        # sticky air is reset each step, so it neither relaxes nor takes heat
        @inbounds tm[m] < 3 || continue
        @inbounds i, j, weights = fix_weights(
            xm[m],
            ym[m],
            xp_val,
            yp_val,
            dx_val,
            dy_val,
            jmin_p_val,
            jmax_p_val,
            imin_p_val,
            imax_p_val,
        )
        # compute marker-node temperature difference
        @inbounds δtkm = tkm[m] - dot4(grid_vector(i, j, tk1), weights)
        # the marker values of the step (latent heat, k_eff) when given, else constitutive
        rhocp_m, k_m = _relaxation_properties(
            m,
            tm,
            tkm,
            phim,
            mode;
            phi_dry,
            rhocptotalm,
            ktotalm,
            rho_ice_val,
            tmfluidphase,
            filling,
        )
        # time-relax δtkm difference
        δtkm *= (
            exp(-dsubgridt * k_m * dt / rhocp_m * (2.0 * (inv(dx_val^2) + inv(dy_val^2)))) -
            1.0
        )
        @inbounds heat =
            δtkm * rhocp_m + phim[m] * excess_pore_heat(filling, tkm[m], tkm[m] + δtkm)
        # correct marker temperature
        @inbounds tkm[m] += δtkm
        # update subgrid diffusion on P nodes
        interpolate_add_to_grid!(i, j, weights, heat, TKSUM)
        interpolate_add_to_grid!(i, j, weights, rhocp_m, RHOCPSUM)
    end
    # compute DTsubgrid=TKSUM/RHOCPSUM and update temperature field at P nodes
    for j in 1:1:Nx1, i in 1:1:Ny1
        fixed !== nothing && fixed[i, j] && continue
        if RHOCPSUM[i, j] > 0.0
            DT[i, j] -= TKSUM[i, j] / RHOCPSUM[i, j]
        end
    end
    return nothing
end # function apply_subgrid_temperature_diffusion! 

"""
Stop a rock marker that is colder than its nodes from cooling further with the increment.

$(SIGNATURES)

# Details

A marker takes the temperature change of the four nodes around it. A rock marker must not
fall below `min(T_m, min(T_nodes))`, because conduction creates no local minimum and the
pore fluid source lowers a node only toward an upstream node while its inflow sum stays at or
below 1. The
rejected cooling goes to the other rock markers at the same nodes, weighted by their heat
capacity and out-of-plane length, so the heat of the step is unchanged. Heating has no such bound, because a heat
source can raise a marker above its nodes. Sticky-air markers take the plain increment and
take no share, because the next step resets them to the ambient temperature. This function
writes the correction into `tkm`, and the marker update then adds the grid increment.

    - xm: x-coordinates of markers
    - ym: y-coordinates of markers
    - tm: marker type
    - tkm: marker temperature before the grid increment
    - rhocptotalm: marker volumetric heat capacity
    - DT: temperature change at P nodes
    - tk2: next temperature at P nodes
    - DEFICIT: scratch array at P nodes for the rejected heat
    - CAPACITY: scratch array at P nodes for the heat capacity of the receiving markers
    - marknum: total number of markers in use
    - coords: grid coordinates
    - max_passes: number of passes that hand rejected heat on to receiving markers
    - DT_conduction: the part of `DT` from the solve; the bound starts from the marker
      temperature plus the rest of `DT`, the part of subgrid diffusion
    - w3d: marker out-of-plane length under the spherical metric [m], or `nothing` for
      equal weights
    - tkm_floor, tk_floor: marker temperatures before subgrid diffusion and the node
      temperatures of the step start; when given, the bound is the floor
      `min(tkm_floor[m], min(tk_floor nodes))` alone, and `DT` must hold only the part of
      subgrid diffusion (see `limit_relaxed_marker_temperatures!`)
    - fixed: Bool mask of the P nodes with a fixed temperature, or `nothing`; these nodes
      give no capacity, so the heat rejected there counts in `heat_lost`

# Returns

    - named tuple: `n_limited`, the number of markers limited, and `heat_rejected` and
      `heat_lost`, the sums of absolute rejected and undelivered heat per unit volume and
      weight [J/m^3], times `w3d` when one is given

# Throws

    - `DomainError`: if `marknum` is negative or `max_passes` is below 1
    - `ArgumentError`: if an array is too short or a grid array has the wrong size, if only
      one of `tkm_floor` and `tk_floor` is given, or if the floor is given with a
      `DT_conduction` other than `DT`
"""
function limit_marker_temperature_increment!(
    xm,
    ym,
    tm,
    tkm,
    rhocptotalm,
    DT,
    tk2,
    DEFICIT,
    CAPACITY,
    marknum;
    coords::GridCoordinates=default_grid_coordinates(),
    max_passes::Int=4,
    DT_conduction=DT,
    w3d=nothing,
    tkm_floor=nothing,
    tk_floor=nothing,
    fixed=nothing,
)
    marknum >= 0 || throw(DomainError(marknum, "marknum must be non-negative"))
    (fixed === nothing || size(fixed) == size(DT)) ||
        throw(ArgumentError("fixed must have the size of the P grid"))
    (tkm_floor === nothing) == (tk_floor === nothing) ||
        throw(ArgumentError("tkm_floor and tk_floor must be given together"))
    (tkm_floor === nothing || length(tkm_floor) >= marknum) ||
        throw(ArgumentError("tkm_floor must hold at least marknum entries"))
    (tk_floor === nothing || size(tk_floor) == size(DT)) ||
        throw(ArgumentError("tk_floor must have the size of the P grid"))
    (tkm_floor === nothing || DT_conduction === DT) ||
        throw(ArgumentError("the floor bound takes no DT_conduction"))
    max_passes >= 1 || throw(DomainError(max_passes, "max_passes must be at least 1"))
    marker_arrays = (xm, ym, tm, tkm, rhocptotalm)
    all(a -> length(a) >= marknum, marker_arrays) ||
        throw(ArgumentError("marker arrays must hold at least marknum entries"))
    (w3d === nothing || length(w3d) >= marknum) ||
        throw(ArgumentError("w3d must hold at least marknum entries"))
    size(DT) == size(DT_conduction) == size(tk2) == size(DEFICIT) == size(CAPACITY) ||
        throw(ArgumentError("the grid arrays must have the same size"))
    @unpack_coords coords xp yp dx dy jmin_p jmax_p imin_p imax_p
    size(DT) == (coords.Ny1, coords.Nx1) ||
        throw(ArgumentError("DT must have the size of the P grid"))
    limited = falses(marknum)
    correction = zeros(marknum)
    n_limited = 0
    heat_rejected = 0.0
    heat_lost = 0.0
    @inline marker_weights(m) = fix_weights(
        xm[m],
        ym[m],
        xp_val,
        yp_val,
        dx_val,
        dy_val,
        jmin_p_val,
        jmax_p_val,
        imin_p_val,
        imax_p_val,
    )
    @inline marker_heat(m) = rhocptotalm[m] * (w3d === nothing ? 1.0 : w3d[m])
    @inline skip_marker(m) = limited[m] || tm[m] >= 3 || isnan(tkm[m])
    @inline function marker_range(m, i, j, weights)
        increment = dot4(grid_vector(i, j, DT), weights)
        T_new = tkm[m] + correction[m] + increment
        if tkm_floor !== nothing
            return T_new, min(tkm_floor[m], minimum(grid_vector(i, j, tk_floor)))
        end
        dTc = if DT_conduction === DT
            increment
        else
            dot4(grid_vector(i, j, DT_conduction), weights)
        end
        T_base = tkm[m] + (increment - dTc)
        return T_new, min(T_base, minimum(grid_vector(i, j, tk2)))
    end

    for pass in 1:max_passes
        DEFICIT .= 0.0
        CAPACITY .= 0.0
        any_limited = false
        @inbounds for m in 1:marknum
            skip_marker(m) && continue
            i, j, weights = marker_weights(m)
            T_new, T_bound = marker_range(m, i, j, weights)
            if T_new < T_bound
                excess = T_new - T_bound
                rejected = excess * marker_heat(m)
                interpolate_add_to_grid!(i, j, weights, rejected, DEFICIT)
                correction[m] -= excess
                limited[m] = true
                n_limited += 1
                # Later passes only move on the heat that the first pass rejected.
                pass == 1 && (heat_rejected += abs(rejected))
                any_limited = true
            else
                interpolate_add_to_grid!(i, j, weights, marker_heat(m), CAPACITY)
            end
        end
        if fixed !== nothing
            @inbounds for k in eachindex(fixed)
                fixed[k] && (CAPACITY[k] = 0.0)
            end
        end
        n_limited == 0 && return (; n_limited, heat_rejected, heat_lost)
        any_limited || break
        @inbounds for j in axes(DEFICIT, 2), i in axes(DEFICIT, 1)
            if CAPACITY[i, j] > 0.0
                DEFICIT[i, j] /= CAPACITY[i, j]
            else
                heat_lost += abs(DEFICIT[i, j])
                DEFICIT[i, j] = 0.0
            end
        end
        @inbounds for m in 1:marknum
            skip_marker(m) && continue
            i, j, weights = marker_weights(m)
            correction[m] += dot4(grid_vector(i, j, DEFICIT), weights)
        end
    end
    # A marker that the last pass moved out of range stays at its bound.
    @inbounds for m in 1:marknum
        skip_marker(m) && continue
        i, j, weights = marker_weights(m)
        T_new, T_bound = marker_range(m, i, j, weights)
        if T_new < T_bound
            excess = T_new - T_bound
            correction[m] -= excess
            n_limited += 1
            heat_lost += abs(excess * marker_heat(m))
        end
    end
    @inbounds for m in 1:marknum
        tkm[m] += correction[m]
    end
    return (; n_limited, heat_rejected, heat_lost)
end # function limit_marker_temperature_increment!

"""
Limit the increment of rock markers after subgrid diffusion in two stages.

$(SIGNATURES)

# Details

The subgrid part `DT - DT_conduction` of the grid increment first stops at the cold floor
`min(tkm_floor[m], min(tk1 nodes))`; the rejected cooling goes to the other rock markers at
the same nodes. The solve part `DT_conduction` then takes the usual cooling bound, from the
temperature after the first stage. Each stage keeps the heat where a receiving marker exists.

    - xm, ym: marker coordinates [m]
    - tm: marker type
    - tkm: marker temperature after subgrid diffusion [K]; the corrections of both stages
      are written into it
    - rhocptotalm: marker volumetric heat capacity [J/(m^3 K)]
    - DT: temperature change at P nodes, the solve part plus the subgrid part [K]
    - DT_conduction: the solve part of `DT` [K]
    - tk1, tk2: start and next temperatures at P nodes [K]
    - DEFICIT, CAPACITY: scratch arrays at P nodes
    - marknum: total number of markers in use
    - coords: grid coordinates
    - tkm_floor: marker temperatures before subgrid diffusion [K]
    - w3d: marker out-of-plane length under the spherical metric [m], or `nothing`
    - fixed: Bool mask of the fixed-temperature P nodes, or `nothing`; passed to both
      stages

# Returns

    - named tuple: `n_limited`, the number of limits (a marker limited in both stages
      counts twice), and `heat_rejected` and `heat_lost` [J/m^3, times `w3d` when one is
      given], summed over both stages

# Throws

    - `ArgumentError`: if `DT_conduction` or `tk1` does not have the size of `DT`, if an
      array is too short, or if a grid array does not have the size of the P grid
    - `DomainError`: if `marknum` is negative or the position of a rock marker is not finite
    - `MethodError`: if `tk1` is not a matrix
    - `TypeError`: if `tkm_floor` is not a vector
"""
function limit_relaxed_marker_temperatures!(
    xm,
    ym,
    tm,
    tkm,
    rhocptotalm,
    DT,
    DT_conduction,
    tk1::AbstractMatrix,
    tk2,
    DEFICIT,
    CAPACITY,
    marknum;
    coords::GridCoordinates=default_grid_coordinates(),
    tkm_floor::AbstractVector,
    w3d=nothing,
    fixed=nothing,
)
    size(DT) == size(DT_conduction) ||
        throw(ArgumentError("DT_conduction must have the size of DT"))
    size(tk1) == size(DT) || throw(ArgumentError("tk1 must have the size of DT"))
    floor_stats = limit_marker_temperature_increment!(
        xm,
        ym,
        tm,
        tkm,
        rhocptotalm,
        DT .- DT_conduction,
        tk2,
        DEFICIT,
        CAPACITY,
        marknum;
        coords=coords,
        w3d=w3d,
        tkm_floor=tkm_floor,
        tk_floor=tk1,
        fixed=fixed,
    )
    limit_stats = limit_marker_temperature_increment!(
        xm,
        ym,
        tm,
        tkm,
        rhocptotalm,
        DT,
        tk2,
        DEFICIT,
        CAPACITY,
        marknum;
        coords=coords,
        DT_conduction=DT_conduction,
        w3d=w3d,
        fixed=fixed,
    )
    return (;
        n_limited=floor_stats.n_limited + limit_stats.n_limited,
        heat_rejected=floor_stats.heat_rejected + limit_stats.heat_rejected,
        heat_lost=floor_stats.heat_lost + limit_stats.heat_lost,
    )
end

"""
Update marker temperature based on P grid temperature changes.

$(SIGNATURES)

# Details

    - xm: x-coordinates of markers
    - ym: y-coordinates of markers
    - tkm: marker temperature
    - DT: temperature change at P nodes
    - tk2: next temperature at P nodes
    - timestep: current time step
    - marknum: total number of markers in use

# Returns

    - nothing
# """
function update_marker_temperature!(
    xm,
    ym,
    tkm,
    DT,
    tk2,
    timestep,
    marknum;
    coords::GridCoordinates=default_grid_coordinates(),
)
    @unpack_coords coords xp yp dx dy jmin_p jmax_p imin_p imax_p
    if timestep == 1
        # interpolate tk2 to markers instead of DT for first time step        
        @threads :dynamic for m in 1:1:marknum
            @inbounds i, j, weights = fix_weights(
                xm[m],
                ym[m],
                xp_val,
                yp_val,
                dx_val,
                dy_val,
                jmin_p_val,
                jmax_p_val,
                imin_p_val,
                imax_p_val,
            )
            interpolate_to_marker!(m, i, j, weights, tkm, tk2)
        end
    else
        # interpolate and apply DT to markers for subsequent time steps
        @threads :dynamic for m in 1:1:marknum
            @inbounds i, j, weights = fix_weights(
                xm[m],
                ym[m],
                xp_val,
                yp_val,
                dx_val,
                dy_val,
                jmin_p_val,
                jmax_p_val,
                imin_p_val,
                imax_p_val,
            )
            interpolate_add_to_marker!(m, i, j, weights, tkm, DT)
        end
    end
    return nothing
end # function update_marker_temperature!

"""
Pore volume of a marker.

$(SIGNATURES)

# Arguments
- `n_rock`: amount of rock of the marker [mol of silicate], or per metre of depth [mol/m]
- `XWsolid`: molar fraction of hydrated silicate [-]
- `phi`: porosity [-]
- `v_metal`: volume of the metal of the marker [m^3], or per metre of depth [m^2]

# Returns
- `Float64`: pore volume [m^3], or per metre of depth [m^2]

# Throws
- `DomainError`: if `phi` is not in [0, 1)
"""
@inline function marker_pore_volume(
    n_rock::Float64, XWsolid::Float64, phi::Float64, v_metal::Float64=0.0
)
    0.0 <= phi < 1.0 || throw(DomainError(phi, "The porosity must be in [0, 1)"))
    return solid_rock_volume(n_rock, XWsolid, v_metal) * phi / (1.0 - phi)
end

"""
Give each rock marker without an amount of rock the amount that its present volume holds.

$(SIGNATURES)

The volume is the marker area times the ring length `2r` with spherical flow, or times 1 m of
depth with planar flow. A marker that has an amount keeps it. A marker at the centre of a sphere
gets 0, because its ring has no length. The solid is silicate and metal, and the metal share
sets the metal volume of the same markers.

# Arguments
- `core`: core marker arrays; `n_rock_m` and `v_metal_m` are updated in place
- `coords`: grid coordinates
- `spherical_flow`: `geometry.spherical_flow`
- `xcenter`, `ycenter`: centre of the body [m]
- `markers`: indices of the markers to fill, all markers by default
- `Xfe_bulk`: volume of metal over the volume of metal and dry silicate of the markers [-], or
  `nothing` for rock without metal

# Returns
- `nothing`

# Throws
- `DomainError`: if the metal share of a marker is not in [0, 1]
"""
function fill_rock_amounts!(
    core::CoreGroup,
    coords::GridCoordinates;
    spherical_flow::Bool,
    xcenter::Real,
    ycenter::Real,
    markers=eachindex(core.tm),
    Xfe_bulk::Union{Nothing,AbstractVector{Float64}}=nothing,
)
    area = marker_area(coords)
    @inbounds for m in markers
        (core.tm[m] < 3 && iszero(core.n_rock_m[m])) || continue
        depth = if spherical_flow
            marker_out_of_plane_length(core.xm[m], core.ym[m], xcenter, ycenter)
        else
            1.0
        end
        a_metal = Xfe_bulk === nothing ? 0.0 : metal_molar_volume(Xfe_bulk[m])
        n = (1.0 - core.phim[m]) * area * depth
        n /= solid_rock_volume(1.0, core.XWsolidm[m], a_metal)
        core.n_rock_m[m], core.v_metal_m[m] = n, n * a_metal
    end
    return nothing
end

"""
Volume of the dry solid of each rock marker over the area of a marker.

$(SIGNATURES)

It weights the metal that moves: silicate and metal fill the solid, and the pores hold neither.
With `spherical_metric` it counts the ring of the marker, also where the water flows in the plane.
Metal moves only in rock without dry pores, so `porosity.model = :henke2012` does not change it.

# Arguments
- `core`: core marker arrays
- `coords`: grid coordinates
- `spherical_metric`, `spherical_flow`: options of the geometry section

# Returns
- `Vector{Float64}`: depth [m], or a share of 1 m of depth with a planar metric; 0 for air

# Throws
- `ArgumentError`: if `spherical_flow` stands without `spherical_metric`
"""
function dry_solid_depths(
    core::CoreGroup, coords::GridCoordinates; spherical_metric::Bool, spherical_flow::Bool
)::Vector{Float64}
    ring = _amounts_without_ring(spherical_metric, spherical_flow)
    area = marker_area(coords)
    return map(eachindex(core.tm)) do m
        core.tm[m] < 3 || return 0.0
        solid = core.n_rock_m[m] * VDˢ + core.v_metal_m[m]
        return solid / area * (ring ? core.w3d_m[m] : 1.0)
    end
end

"""
Volume of the rock of each marker, with its bound water and pores, over the area of a marker.

$(SIGNATURES)

It gives the volume of the rock in which falling metal sets heat free. Markers that share their
rock count with their part.

# Arguments
- `core`: core marker arrays after the reaction of the step (`XWsolidm`, `phinewm`)
- `coords`: grid coordinates
- `spherical_metric`, `spherical_flow`: options of the geometry section

# Returns
- `Vector{Float64}`: depth [m], or a share of 1 m of depth with a planar metric; 0 for air

# Throws
- `ArgumentError`: if `spherical_flow` stands without `spherical_metric`
"""
function rock_depths(
    core::CoreGroup, coords::GridCoordinates; spherical_metric::Bool, spherical_flow::Bool
)::Vector{Float64}
    ring = _amounts_without_ring(spherical_metric, spherical_flow)
    area = marker_area(coords)
    return map(eachindex(core.tm)) do m
        core.tm[m] < 3 || return 0.0
        solid = solid_rock_volume(core.n_rock_m[m], core.XWsolidm[m], core.v_metal_m[m])
        return solid / (1.0 - core.phinewm[m]) / area * (ring ? core.w3d_m[m] : 1.0)
    end
end

"""
Share of the volume of each marker that its rock fills, with bound water and pores.

$(SIGNATURES)

It is 1 for a whole marker and less for markers that share their rock (see [`rock_depths`](@ref)).

# Arguments
- `core`: core marker arrays after the reaction of the step (`XWsolidm`, `phinewm`)
- `coords`: grid coordinates
- `spherical_metric`, `spherical_flow`: options of the geometry section

# Returns
- `Vector{Float64}`: share [-], 0 for air and for a marker without depth

# Throws
- `ArgumentError`: if `spherical_flow` stands without `spherical_metric`
"""
function rock_shares(
    core::CoreGroup, coords::GridCoordinates; spherical_metric::Bool, spherical_flow::Bool
)::Vector{Float64}
    share = rock_depths(core, coords; spherical_metric, spherical_flow)
    spherical_metric || return share
    return map((s, w) -> w > 0.0 ? s / w : 0.0, share, core.w3d_m)
end

"""
Whether the stored amounts of rock stand per metre of depth while the metal counts rings.

$(SIGNATURES)

# Arguments
- `spherical_metric`, `spherical_flow`: options of the geometry section

# Returns
- `Bool`

# Throws
- `ArgumentError`: if `spherical_flow` stands without `spherical_metric`
"""
@inline function _amounts_without_ring(spherical_metric::Bool, spherical_flow::Bool)::Bool
    spherical_flow &&
        !spherical_metric &&
        throw(ArgumentError("spherical_flow = true requires spherical_metric = true"))
    return spherical_metric && !spherical_flow
end

"""
Share of the dry solid in the volume of each marker, for the masses of silicate and metal.

$(SIGNATURES)

The share times the marker volume is the volume of silicate before hydration and metal that the
marker holds. It stays right when metal moves between markers of different porosity.
With `porosity.model = :henke2012` the amounts are those of the rock without dry pores, and the
share follows the dry porosity: the rock of that model gains mass when its pores close.

# Arguments
- `markers`: marker arrays
- `coords`: grid coordinates
- `spherical_flow`: option of the geometry section, which sets the depth of the amounts

# Returns
- `Vector{Float64}`: share of each marker [-], 0 for air
"""
function dry_solid_shares(
    markers::MarkerArrays, coords::GridCoordinates; spherical_flow::Bool
)::Vector{Float64}
    core = markers.core
    area = marker_area(coords)
    phi_dry = dry_porosity(markers)
    return map(eachindex(core.tm)) do m
        core.tm[m] < 3 || return 0.0
        depth = spherical_flow ? core.w3d_m[m] : 1.0
        depth > 0.0 || return 0.0
        share = (core.n_rock_m[m] * VDˢ + core.v_metal_m[m]) / (area * depth)
        return if phi_dry === nothing
            share
        else
            share * (1.0 - phi_dry[m]) / (1.0 - core.phim[m])
        end
    end
end

"""
Volume of the marker that holds dry solid, per volume of the marker.

$(SIGNATURES)

# Arguments
- `solid_share_m`: result of [`dry_solid_shares`](@ref)
- `m`: marker index

# Returns
- `Float64`: share [-], 1 with `nothing`
"""
@inline function _solid_share(solid_share_m, m::Int)::Float64
    return solid_share_m === nothing ? 1.0 : solid_share_m[m]
end

"""
Whether a marker must trade silicate for metal, or bound water with other markers.

$(SIGNATURES)

# Arguments
- `core`: core marker arrays
- `m`: marker index
- `x`: new volume of metal over the volume of metal and dry silicate [-]
- `XWsolidm_new`: new hydrated fraction of the markers [-], or `nothing`

# Returns
- `Bool`: `false` for air, and for rock whose amounts agree with `x` up to rounding
"""
@inline function _trades_rock(core::CoreGroup, m::Int, x::Float64, XWsolidm_new)::Bool
    core.tm[m] < 3 || return false
    dry = core.n_rock_m[m] * VDˢ + core.v_metal_m[m]
    abs(min(x, METAL_SHARE_MAX) * dry - core.v_metal_m[m]) > 1.0e-14 * dry && return true
    return XWsolidm_new !== nothing && !isequal(XWsolidm_new[m], core.XWsolidm[m])
end

"""
Give the markers the amounts of silicate and metal that belong to their new metal share.

$(SIGNATURES)

Metal takes the place of the same volume of dry silicate, so the volume of the dry solid stays.
The pore water and the bound water stay too. Where the metal formed in the marker, the silicate
that stays binds the water of the silicate that left, up to its limit, and the rest goes to the
pores. Where metal and silicate moved between markers, the bound water moved with the silicate
and `XWsolidm_new` holds it.

# Arguments
- `core`: core marker arrays; `n_rock_m`, `v_metal_m`, `XWsolidm`, `XWsolidm0`, `phim` and
  `phinewm` change in place. Metal that moved starts from the rock after the reaction (`XWsolidm`,
  `phinewm`), metal that formed from the rock at the start of the step (`XWsolidm0`, `phim`)
- `Xfe_bulk`: new volume of metal over the volume of metal and dry silicate [-]
- `XWsolidm_new`: hydrated fraction after metal and silicate moved between markers [-], or
  `nothing` where the metal formed in place

# Returns
- `nothing`

# Throws
- `DomainError`: if a metal share is not in [0, 1] or a porosity is not in [0, 1)
"""
function trade_silicate_for_metal!(
    core::CoreGroup,
    Xfe_bulk::AbstractVector{Float64},
    XWsolidm_new::Union{Nothing,AbstractVector{Float64}}=nothing,
)::Nothing
    moved = XWsolidm_new !== nothing
    @inbounds for m in eachindex(core.tm)
        x = Xfe_bulk[m]
        core.tm[m] >= 3 ||
            0.0 <= x <= 1.0 ||
            throw(DomainError(x, "The metal share must be in [0, 1]"))
        _trades_rock(core, m, x, XWsolidm_new) || continue
        n, v = core.n_rock_m[m], core.v_metal_m[m]
        dry = n * VDˢ + v
        if iszero(dry)
            # A marker in the centre of a sphere holds no rock
            moved && (core.XWsolidm0[m] = core.XWsolidm[m] = min(XWsolidm_new[m], 1.0))
            continue
        end
        v_new = min(x, METAL_SHARE_MAX) * dry
        n_new = (dry - v_new) / VDˢ
        X, phi = if moved
            (core.XWsolidm[m], core.phinewm[m])
        else
            (core.XWsolidm0[m], core.phim[m])
        end
        pores = marker_pore_volume(n, X, phi, v)
        if moved
            # Rounding of the weights can lift the hydrated fraction above 1
            X_new = min(XWsolidm_new[m], 1.0)
        else
            bound = X * n / n_new
            X_new = min(bound, 1.0)
            pores += (bound - X_new) * n_new * VH₂Oᶠ
        end
        phi_new = pores / (pores + solid_rock_volume(n_new, X_new, v_new))
        core.n_rock_m[m], core.v_metal_m[m] = n_new, v_new
        core.XWsolidm0[m] = core.XWsolidm[m] = X_new
        core.phim[m] = core.phinewm[m] = phi_new
    end
    return nothing
end

"""
Mass of the bound water and the pore water of an amount of rock.

$(SIGNATURES)

# Arguments
- `n_rock`: amount of rock [mol of silicate], or per metre of depth [mol/m]
- `XWsolid`: molar fraction of hydrated silicate [-]
- `phi`: porosity [-]
- `v_metal`: volume of the metal in the rock [m^3], or per metre of depth [m^2]

# Returns
- `Float64`: water mass [kg], or per metre of depth [kg/m]

# Throws
- `DomainError`: if `phi` is not in [0, 1)
"""
function marker_water_mass(
    n_rock::Float64, XWsolid::Float64, phi::Float64, v_metal::Float64=0.0
)::Float64
    pores = marker_pore_volume(n_rock, XWsolid, phi, v_metal) / VH₂Oᶠ
    return (n_rock * XWsolid + pores) * MH₂O
end

"""
Mass of the bound water and the pore water of all rock markers.

$(SIGNATURES)

The sum is compensated. A plain sum drifts with the number of markers, and the change of the
water in 1 step is compared with 1e-10 of this sum.

# Arguments
- `core`: core marker arrays
- `XWsolidm`: molar fraction of hydrated silicate of the markers [-]
- `phim`: porosity of the markers [-]
- `markers`: indices of the markers of the sum, all markers by default

# Returns
- `Float64`: water mass [kg], or per metre of depth [kg/m] with planar flow
"""
function rock_water_mass(
    core::CoreGroup,
    XWsolidm::AbstractVector{Float64},
    phim::AbstractVector{Float64};
    markers=eachindex(core.tm),
)
    moles = rest = 0.0
    @inbounds for m in markers
        core.tm[m] < 3 || continue
        n = core.n_rock_m[m]
        pores = marker_pore_volume(n, XWsolidm[m], phim[m], core.v_metal_m[m])
        water = n * XWsolidm[m] + pores / VH₂Oᶠ
        # Kahan sum: `rest` is the rounding error of the last addition
        water -= rest
        total = moles + water
        rest = (total - moles) - water
        moles = total
    end
    return moles * MH₂O
end

"""
Mass of the water that fills the volume of the gas that the markers took up.

$(SIGNATURES)

The pores hold 1 fluid with the density of water, so gas from melt or from organic matter
counts with its pore volume.

# Arguments
- `core`: core marker arrays
- `XWsolidm`: molar fraction of hydrated silicate of the markers [-]
- `gas_m`: volume of the gas per volume of the solid of each marker [-]

# Returns
- `Float64`: water mass [kg], or per metre of depth [kg/m] with planar flow
"""
function gas_water_mass(
    core::CoreGroup, XWsolidm::AbstractVector{Float64}, gas_m::AbstractVector{Float64}
)
    volume = 0.0
    @inbounds for m in eachindex(core.tm)
        core.tm[m] < 3 && !iszero(gas_m[m]) || continue
        solid = solid_rock_volume(core.n_rock_m[m], XWsolidm[m], core.v_metal_m[m])
        volume += solid * gas_m[m]
    end
    return volume * MH₂O / VH₂Oᶠ
end

"""
Pore volume of a marker that a vent can drain: its liquid water above the porosity `phimin`.

$(SIGNATURES)

The ice stays in the pores and counts for the smallest porosity.

# Arguments
- `n_rock`: amount of rock of the marker [mol of silicate], or per metre of depth [mol/m]
- `XWsolid`: molar fraction of hydrated silicate [-]
- `phi`: porosity [-]
- `phimin`: smallest porosity [-]
- `liquid`: melted fraction of the pore water [-], 1 by default
- `v_metal`: volume of the metal of the marker [m^3], or per metre of depth [m^2]

# Returns
- `Float64`: pore volume [m^3], or per metre of depth [m^2]

# Throws
- `DomainError`: if a porosity is not in [0, 1) or `liquid` is not in [0, 1]
"""
@inline function drainable_pore_volume(
    n_rock::Float64,
    XWsolid::Float64,
    phi::Float64,
    phimin::Float64,
    liquid::Float64=1.0,
    v_metal::Float64=0.0,
)
    0.0 <= liquid <= 1.0 ||
        throw(DomainError(liquid, "The melted fraction must be in [0, 1]"))
    V_pore = marker_pore_volume(n_rock, XWsolid, phi, v_metal)
    V_least = marker_pore_volume(n_rock, XWsolid, phimin, v_metal)
    return clamp(V_pore - V_least, 0.0, liquid * V_pore)
end

"""
Melted fraction of the pore water of each marker at its present temperature.

$(SIGNATURES)

With the heat of fusion the fraction grows across the melting range of the thermal solve
([`compute_ice_liquid_fraction`](@ref)). Without it the ice melts at 1 temperature.

# Arguments
- `liquid`: output [-], resized to the number of markers; 1 for markers of air
- `markers`: marker arrays
- `cfg`: simulation configuration

# Returns
- `Vector{Float64}`: `liquid`

# Throws
- `DomainError`: if the temperature of a rock marker is not positive and finite
"""
function pore_liquid_fractions!(
    liquid::Vector{Float64}, markers, cfg::SimulationConfig
)::Vector{Float64}
    core = markers.core
    ice = pore_ice_melting(markers, cfg)
    T_melt = effective_fluid_melting_temperature(cfg.thermodynamics)
    resize!(liquid, length(core.tm))
    @inbounds for m in eachindex(liquid)
        T = core.tkm[m]
        core.tm[m] >= 3 ||
            (isfinite(T) && T > 0.0) ||
            throw(DomainError(T, "The temperature of a rock marker must be positive"))
        liquid[m] = if core.tm[m] >= 3
            1.0
        elseif ice === nothing
            Float64(T > T_melt)
        else
            compute_ice_liquid_fraction(T; ice.range...)
        end
    end
    return liquid
end

"""
Pore volume that the vents can drain at each P node, per volume of the cell.

$(SIGNATURES)

The markers give the liquid pore volume above `phimin` that they hold after the reaction to
the 4 nodes around them. A cell with little rock has little water, whatever its porosity is.

# Arguments
- `vent_pores`: output at the P nodes [-]
- `core`: core marker arrays

# Keywords
- `coords`: grid coordinates
- `phimin`: smallest porosity [-]
- `spherical_flow`: `geometry.spherical_flow`
- `xcenter`, `ycenter`: centre of the body [m]
- `liquid_m`: melted fraction of the pore water of the markers [-], or `nothing` for 1

# Returns
- `nothing`
"""
function drainable_pore_fraction!(
    vent_pores::AbstractMatrix{Float64},
    core::CoreGroup;
    coords::GridCoordinates,
    phimin::Float64,
    spherical_flow::Bool,
    xcenter::Real,
    ycenter::Real,
    liquid_m::Union{Nothing,Vector{Float64}}=nothing,
)
    volume(m) = drainable_pore_volume(
        core.n_rock_m[m],
        core.XWsolidm[m],
        core.phinewm[m],
        phimin,
        liquid_m === nothing ? 1.0 : liquid_m[m],
        core.v_metal_m[m],
    )
    fill!(vent_pores, 0.0)
    _add_rock_volume_to_nodes!(vent_pores, core, volume, coords)
    @inbounds for j in 2:coords.Nx, i in 2:coords.Ny
        vent_pores[i, j] /= _flow_cell_volume(
            i, j, coords; spherical_flow, xcenter, ycenter
        )
    end
    return nothing
end

"""
Share of rock in the cells of the P nodes, and the cells of the body.

$(SIGNATURES)

# Arguments
- `core`: core marker arrays
- `coords`: grid coordinates

# Returns
- `Tuple{Matrix{Float64},BitMatrix}`: result of [`rock_cells!`](@ref), and `true` for the cells of
  the body
"""
function rock_cells(core::CoreGroup, coords::GridCoordinates)
    rock = zeros(coords.Ny1, coords.Nx1)
    rock_cells!(rock, zero(rock), core, coords)
    return rock, rock .>= 0.5
end

"""
Set the share of rock in the cells of the P nodes.

$(SIGNATURES)

A cell belongs to the body if at least half of its markers are rock. So does a cell with air that
the cells of the body enclose: its water has no way to the surface.

# Arguments
- `rock`: share of the markers of a cell that are rock [-], 0 without markers and 1 in an enclosed
  cell; at least 0.5 in the cells of the body
- `air`: work array of the same size
- `core`: core marker arrays
- `coords`: grid coordinates

# Returns
- `nothing`
"""
function rock_cells!(
    rock::Matrix{Float64}, air::Matrix{Float64}, core::CoreGroup, coords::GridCoordinates
)::Nothing
    (; xp, yp, dx, dy, Ny1, Nx1) = coords
    fill!(rock, 0.0)
    markers = fill!(air, 0.0)
    @inbounds for m in eachindex(core.tm)
        j = clamp(floor(Int, (core.xm[m] - xp[1]) / dx + 0.5) + 1, 1, Nx1)
        i = clamp(floor(Int, (core.ym[m] - yp[1]) / dy + 0.5) + 1, 1, Ny1)
        markers[i, j] += 1.0
        core.tm[m] < 3 && (rock[i, j] += 1.0)
    end
    rock ./= max.(markers, 1.0)
    fill!(air, 0.0)
    while _spread_air!(air, rock)
    end
    @inbounds for k in eachindex(rock)
        iszero(air[k]) && rock[k] < 0.5 && (rock[k] = 1.0)
    end
    return nothing
end

"""
Mark the cells without enough rock that air reaches from the edge of the domain or from a cell with
the mark, in 1 pass forwards and 1 backwards; `true` if it marked a cell.
"""
function _spread_air!(air::Matrix{Float64}, rock::Matrix{Float64})::Bool
    Ny1, Nx1 = size(rock)
    found = false
    @inbounds for back in (false, true), b in 1:Nx1, a in 1:Ny1
        i, j = back ? (Ny1 + 1 - a, Nx1 + 1 - b) : (a, b)
        rock[i, j] < 0.5 && iszero(air[i, j]) || continue
        if i in (1, Ny1) ||
            j in (1, Nx1) ||
            air[i - 1, j] + air[i + 1, j] + air[i, j - 1] + air[i, j + 1] > 0.0
            air[i, j] = 1.0
            found = true
        end
    end
    return found
end

"""
Share of the pore water of the rock around each P node that is liquid, or that is ice.

$(SIGNATURES)

The pore volumes before the flow and the vents of the step (`phinewm`) weight the markers.

# Arguments
- `share`: output at the P nodes [-], 0 where no pore volume is near
- `core`: core marker arrays
- `share_m`: share of the pore water of each marker [-]
- `coords`: grid coordinates

# Returns
- `nothing`
"""
function pore_water_share!(
    share::AbstractMatrix{Float64},
    core::CoreGroup,
    share_m::Vector{Float64},
    coords::GridCoordinates,
)
    volume(m) = marker_pore_volume(
        core.n_rock_m[m], core.XWsolidm[m], core.phinewm[m], core.v_metal_m[m]
    )
    pores = zero(share)
    fill!(share, 0.0)
    _add_rock_volume_to_nodes!(pores, core, volume, coords)
    _add_rock_volume_to_nodes!(share, core, m -> share_m[m] * volume(m), coords)
    @inbounds for k in eachindex(share, pores)
        pores[k] > 0.0 && (share[k] /= pores[k])
    end
    return nothing
end

"""
Volume of the cell of a P node in the continuity row.

$(SIGNATURES)

# Arguments
- `i`, `j`: P node
- `coords`: grid coordinates

# Keywords
- `spherical_flow`: `geometry.spherical_flow`
- `xcenter`, `ycenter`: centre of the body [m]

# Returns
- `Float64`: volume [m^3], or per metre of depth [m^2] with planar flow
"""
@inline function _flow_cell_volume(
    i::Int,
    j::Int,
    coords::GridCoordinates;
    spherical_flow::Bool,
    xcenter::Real,
    ycenter::Real,
)::Float64
    area = coords.dx * coords.dy
    spherical_flow || return area
    return 2.0 * area * flow_metric_face_weights(i, j, coords; xcenter, ycenter)[5]
end

"""
Add the volume `volume(m)` of each rock marker `m` to the 4 P nodes around it.

$(SIGNATURES)

# Arguments
- `nodes`: sums at the P nodes, updated in place
- `core`: core marker arrays
- `volume`: function that gives the volume of a marker index
- `coords`: grid coordinates

# Returns
- `nothing`
"""
function _add_rock_volume_to_nodes!(
    nodes::AbstractMatrix{Float64}, core::CoreGroup, volume::F, coords::GridCoordinates
) where {F}
    @inbounds for m in eachindex(core.tm)
        core.tm[m] < 3 || continue
        i, j, weights = fix_weights(
            core.xm[m],
            core.ym[m],
            coords.xp,
            coords.yp,
            coords.dx,
            coords.dy,
            coords.jmin_p,
            coords.jmax_p,
            coords.imin_p,
            coords.imax_p,
        )
        interpolate_add_to_grid!(i, j, weights, volume(m), nodes)
    end
    return nothing
end

"""
Shares of the pore water at the P nodes that flow away and that the vents take in 1 step.

$(SIGNATURES)

Each rock marker contributes the same pore volume and drainable volume to its 4 nodes,
weighted by position. Both volumes use the porosity after reaction and before drainage.
Inactive boundary nodes take nothing. Their weights do not transfer to the interior.

At a node with liquid water only, the net loss includes both Darcy flow and venting.
Each marker supplies its share of the drainable volume until the node exhausts that volume.
Gains and any excess loss follow total pore volume. The vent takes the inflow first.
Only the rest counts towards the loss of local water.

Where a donor holds ice or the liquid fraction is unknown, Darcy flow follows pore volume.
The vent takes drainable water first and distributes any excess by pore volume.
A node without pore volume of rock loses nothing.

# Arguments
- `core`: core marker arrays
- `qxD`, `qyD`: Darcy flux on the vx and vy faces [m/s]
- `S_vent`: rate of the vents at the P nodes [1/s]
- `dt`: time step [s]

# Keywords
- `coords`: grid coordinates
- `phimin`: smallest porosity [-]
- `spherical_flow`: `geometry.spherical_flow`
- `xcenter`, `ycenter`: centre of the body [m]
- `liquid_m`: melted fraction of each marker [-], or `nothing` for unknown phase

# Returns
- `NamedTuple`: `flow` is the loss per pore volume, negative for a gain.
  At liquid nodes `drain` is the rest of the net loss per drainable volume.
  Here `vent_open`, `vent_pore` and `through` describe the vent alone, as shares of drainable
  volume, pore volume and pore volume, respectively.
  At other nodes `inflow` and `passed` are the inflow and excess vent loss per pore volume.
  The vent takes a fraction `vent` of the drainable volume there.
  All shares are dimensionless.
  The totals `vented` and `to_air` give the volumes lost to vents and to nodes without rock
  [m^3], or [m^2] with planar flow. The result also contains `liquid_m`.

# Throws
- `DimensionMismatch`: if `liquid_m` does not have 1 value per marker
"""
function pore_water_loss(
    core::CoreGroup,
    qxD::AbstractMatrix{Float64},
    qyD::AbstractMatrix{Float64},
    S_vent::AbstractMatrix{Float64},
    dt::Real;
    coords::GridCoordinates,
    phimin::Float64,
    spherical_flow::Bool,
    xcenter::Real,
    ycenter::Real,
    liquid_m::Union{Nothing,Vector{Float64}}=nothing,
)
    liquid_m === nothing ||
        length(liquid_m) == length(core.tm) ||
        throw(DimensionMismatch("liquid_m needs 1 value per marker"))
    n, X, phi, metal = core.n_rock_m, core.XWsolidm, core.phim, core.v_metal_m
    pore = zeros(coords.Ny1, coords.Nx1)
    open, ice = zero(pore), zero(pore)
    @inbounds for m in eachindex(core.tm)
        core.tm[m] < 3 || continue
        i, j, weights = p_node_weights(core, m, coords)
        liquid = liquid_m === nothing ? 1.0 : liquid_m[m]
        p = marker_pore_volume(n[m], X[m], phi[m], metal[m])
        d = drainable_pore_volume(n[m], X[m], phi[m], phimin, liquid, metal[m])
        interpolate_add_to_grid!(i, j, weights, p, pore)
        interpolate_add_to_grid!(i, j, weights, d, open)
        if liquid < 1.0 && p > 0.0
            interpolate_add_to_grid!(i, j, weights, 1.0, ice)
        end
    end
    drain, vent_open, vent_pore, through = zero(pore), zero(pore), zero(pore), zero(pore)
    flow, inflow, vent, passed = zero(pore), zero(pore), zero(pore), zero(pore)
    vented = to_air = 0.0
    @inbounds for j in 2:coords.Nx, i in 2:coords.Ny
        pore[i, j] > 0.0 || continue
        V = _flow_cell_volume(i, j, coords; spherical_flow, xcenter, ycenter)
        divq = _darcy_divergence(qxD, qyD, i, j, coords, spherical_flow, xcenter, ycenter)
        faces = _face_inflows(qxD, qyD, i, j, coords, spherical_flow, xcenter, ycenter)
        incoming = sum(faces) * V * dt
        outgoing = divq * V * dt
        to_air += outgoing
        taken = S_vent[i, j] * V * dt
        P, D = pore[i, j], open[i, j]
        if liquid_m !== nothing && iszero(ice[i, j])
            net = outgoing + taken
            supplied = clamp(net, 0.0, D)
            flow[i, j] = (net - supplied) / P
            D > 0.0 && (drain[i, j] = supplied / D)
            # Partition the vent at this node before interpolation to the markers.
            sent = min(taken, incoming)
            source = taken - sent
            through[i, j] = sent / P
            D > 0.0 && (vent_open[i, j] = min(source, D) / D)
            vent_pore[i, j] = max(source - D, 0.0) / P
        else
            flow[i, j] = outgoing / P
            inflow[i, j] = incoming / P
            own = min(taken, D)
            own > 0.0 && (vent[i, j] = own / D)
            passed[i, j] = (taken - own) / P
        end
        vented += taken
    end
    return (;
        flow,
        inflow,
        vent,
        passed,
        drain,
        vent_open,
        vent_pore,
        through,
        vented,
        to_air,
        liquid_m,
    )
end

"""
Water that the Darcy flow brings into the cell of a P node through each of its 4 faces.

$(SIGNATURES)

# Arguments
- `qxD`, `qyD`: Darcy flux on the vx and vy faces [m/s]
- `i`, `j`: P node inside the domain boundary
- `coords`: grid coordinates
- `spherical_flow`: `geometry.spherical_flow`
- `xc`, `yc`: centre of the body [m]

# Returns
- `NTuple{4,Float64}`: volume per volume of the cell and time [1/s] through the faces to the nodes
  `(i, j - 1)`, `(i, j + 1)`, `(i - 1, j)` and `(i + 1, j)`, 0 for a face with outflow
"""
@inline function _face_inflows(
    qxD, qyD, i, j, coords, spherical_flow::Bool, xc, yc
)::NTuple{4,Float64}
    mW, mE, mN, mS = _continuity_face_weights(i, j, coords, spherical_flow, xc, yc)
    return (
        max(mW * qxD[i, j - 1], 0.0) / coords.dx,
        max(-mE * qxD[i, j], 0.0) / coords.dx,
        max(mN * qyD[i - 1, j], 0.0) / coords.dy,
        max(-mS * qyD[i, j], 0.0) / coords.dy,
    )
end

"""
Drain mobile dissolved volatiles from rock markers in surface cells where hydrothermal venting is active.

$(SIGNATURES)

Volatile concentrations are depleted according to:
```math
\\frac{dC_{\\text{mob}}}{dt} = -S_{\\text{vent}} \\cdot C_{\\text{mob}} \\cdot \\chi_{\\text{vent}}
```
The thermodynamic retention floor `C_ret(T)` is preserved, ensuring volatiles locked in nominally
anhydrous minerals and refractory matrices are not extracted.

# Arguments
- `xm`: Marker x-coordinates [m]
- `ym`: Marker y-coordinates [m]
- `tm`: Marker material phase type
- `tkm`: Marker temperature array [K]
- `XH2Om`: Marker dissolved water array [wt%]
- `XCm`: Marker dissolved carbon array [ppmw] (or nothing)
- `XNm`: Marker dissolved nitrogen array [ppmw] (or nothing)
- `XSm`: Marker dissolved sulfur array [ppmw] (or nothing)
- `S_vent_grid`: Surface venting loss rate grid [s⁻¹]
- `dt`: Time step length [s]
- `marknum`: Total number of active markers
- `ret_cfg`: RetentionConfig struct

# Keyword Arguments
- `coords`: GridCoordinates struct
- `rhosolid`: Reference solid rock density [kg/m³] (default: 3000.0)

# Returns
- Named tuple with mass of each volatile species drained during the time step [kg]
"""
function drain_vented_marker_volatiles!(
    xm::AbstractVector{Float64},
    ym::AbstractVector{Float64},
    tm::AbstractVector{Int64},
    tkm::AbstractVector{Float64},
    XH2Om::AbstractVector{Float64},
    XCm::Union{Nothing,AbstractVector{Float64}},
    XNm::Union{Nothing,AbstractVector{Float64}},
    XSm::Union{Nothing,AbstractVector{Float64}},
    S_vent_grid::AbstractMatrix{Float64},
    dt::Real,
    marknum::Integer,
    ret_cfg::RetentionConfig;
    coords::GridCoordinates,
    rhosolid::Union{Real,AbstractVector{<:Real}}=3000.0,
    phim::Union{Nothing,AbstractVector{Float64}}=nothing,
    Fm::Union{Nothing,AbstractVector{Float64}}=nothing,
    redox_props=nothing,
)::@NamedTuple{
    M_vent_H2O::Float64,
    M_vent_C::Float64,
    M_vent_N::Float64,
    M_vent_S::Float64,
    M_vent_volatiles_total::Float64,
}
    if !ret_cfg.active ||
        !ret_cfg.venting_drainage_active ||
        ret_cfg.chi_vent <= 0.0 ||
        dt <= 0.0 ||
        marknum <= 0
        return (
            M_vent_H2O=0.0,
            M_vent_C=0.0,
            M_vent_N=0.0,
            M_vent_S=0.0,
            M_vent_volatiles_total=0.0,
        )
    end

    xp_val = coords.xp
    yp_val = coords.yp
    dx_val = coords.dx
    dy_val = coords.dy
    jmin_p_val = coords.jmin_p
    jmax_p_val = coords.jmax_p
    imin_p_val = coords.imin_p
    imax_p_val = coords.imax_p

    V_marker = marker_area(coords)
    chi = ret_cfg.chi_vent
    dt_val = Float64(dt)

    nthreads = max(Threads.nthreads(), Threads.maxthreadid())
    th_H2O = zeros(Float64, nthreads)
    th_C = zeros(Float64, nthreads)
    th_N = zeros(Float64, nthreads)
    th_S = zeros(Float64, nthreads)

    @inbounds begin
        @threads :dynamic for m in 1:marknum
            if tm[m] < 3
                rho_m = if rhosolid isa Real
                    Float64(rhosolid)
                else
                    Float64(rhosolid[tm[m]])
                end
                M_marker_rock = if phim !== nothing
                    rho_m * V_marker * (1.0 - clamp(phim[m], 0.0, 1.0))
                else
                    rho_m * V_marker
                end
                F_m = Fm === nothing ? 0.0 : clamp(Fm[m], 0.0, 1.0)
                i, j, weights = fix_weights(
                    xm[m],
                    ym[m],
                    xp_val,
                    yp_val,
                    dx_val,
                    dy_val,
                    jmin_p_val,
                    jmax_p_val,
                    imin_p_val,
                    imax_p_val,
                )
                s_vent_m = dot4(grid_vector(i, j, S_vent_grid), weights)
                if s_vent_m > 0.0
                    decay_arg = -s_vent_m * chi * dt_val
                    decay_factor = exp(clamp(decay_arg, -50.0, 0.0))
                    drain_fraction = 1.0 - decay_factor
                    T_m = tkm[m]
                    tid = Threads.threadid()

                    # 1. Water drainage (wt% units, 1 wt% = 10,000 ppm)
                    C_ret_H2O_ppm = compute_h2o_retention_floor(T_m, ret_cfg; F_melt=F_m)
                    w_ret_H2O = C_ret_H2O_ppm * 1.0e-4
                    w_cur = XH2Om[m]
                    if w_cur > w_ret_H2O
                        w_mob = w_cur - w_ret_H2O
                        dw = w_mob * drain_fraction
                        XH2Om[m] = w_cur - dw
                        th_H2O[tid] += (dw * 0.01) * M_marker_rock
                    end

                    # 2. Carbon drainage (ppmw units)
                    if XCm !== nothing
                        C_ret_C = compute_carbon_retention_floor(T_m, ret_cfg; F_melt=F_m)
                        C_cur = XCm[m]
                        if C_cur > C_ret_C
                            C_mob = C_cur - C_ret_C
                            dC = C_mob * drain_fraction
                            XCm[m] = C_cur - dC
                            th_C[tid] += (dC * 1.0e-6) * M_marker_rock
                        end
                    end

                    # 3. Nitrogen drainage (ppmw units)
                    if XNm !== nothing
                        C_ret_N = compute_nitrogen_retention_floor(T_m, ret_cfg; F_melt=F_m)
                        C_cur = XNm[m]
                        if C_cur > C_ret_N
                            C_mob = C_cur - C_ret_N
                            dC = C_mob * drain_fraction
                            XNm[m] = C_cur - dC
                            th_N[tid] += (dC * 1.0e-6) * M_marker_rock
                        end
                    end

                    # 4. Sulfur drainage (ppmw units)
                    if XSm !== nothing
                        C_ret_S = compute_sulfur_retention_floor(T_m, ret_cfg; F_melt=F_m)
                        C_cur = XSm[m]
                        if C_cur > C_ret_S
                            C_mob = C_cur - C_ret_S
                            dC = C_mob * drain_fraction
                            XSm[m] = C_cur - dC
                            th_S[tid] += (dC * 1.0e-6) * M_marker_rock
                        end
                    end

                    # 5. Gaseous carbon species drainage from redox inventory (CO, CO2, CH4)
                    dn_c_rdx, dn_ch4_rdx = _drain_marker_redox_gases!(
                        redox_props, m, drain_fraction
                    )
                    if dn_c_rdx > 0.0
                        th_C[tid] += (dn_c_rdx * M_C) * M_marker_rock
                    end
                    if dn_ch4_rdx > 0.0
                        th_H2O[tid] += (2.0 * dn_ch4_rdx * M_H2O) * M_marker_rock
                    end
                end
            end
        end
    end

    m_H2O = sum(th_H2O)
    m_C = sum(th_C)
    m_N = sum(th_N)
    m_S = sum(th_S)
    m_tot = m_H2O + m_C + m_N + m_S

    return (
        M_vent_H2O=m_H2O,
        M_vent_C=m_C,
        M_vent_N=m_N,
        M_vent_S=m_S,
        M_vent_volatiles_total=m_tot,
    )
end

"""
Drain gaseous carbon species (`CO`, `CO2`, `CH4`) from marker redox inventory by `drain_fraction`.

$(SIGNATURES)

# Arguments
- `redox_props`: Marker redox inventory container or `nothing`
- `m`: Marker index
- `drain_fraction`: Fraction of gaseous inventory drained in `[0, 1]`

# Returns
- `Tuple{Float64,Float64}`: `(dn_c_total, dn_ch4)` in `[mol/kg]`
"""
@inline function _drain_marker_redox_gases!(
    redox_props, m::Int, drain_fraction::Float64
)::Tuple{Float64,Float64}
    redox_props === nothing && return (0.0, 0.0)
    dn_c = 0.0
    dn_ch4 = 0.0
    if hasproperty(redox_props, :nCO_m) && redox_props.nCO_m !== nothing
        n_cur = redox_props.nCO_m[m]
        if n_cur > 0.0
            dn = n_cur * drain_fraction
            redox_props.nCO_m[m] = n_cur - dn
            dn_c += dn
        end
    end
    if hasproperty(redox_props, :nCO2_m) && redox_props.nCO2_m !== nothing
        n_cur = redox_props.nCO2_m[m]
        if n_cur > 0.0
            dn = n_cur * drain_fraction
            redox_props.nCO2_m[m] = n_cur - dn
            dn_c += dn
        end
    end
    if hasproperty(redox_props, :nCH4_m) && redox_props.nCH4_m !== nothing
        n_cur = redox_props.nCH4_m[m]
        if n_cur > 0.0
            dn = n_cur * drain_fraction
            redox_props.nCH4_m[m] = n_cur - dn
            dn_c += dn
            dn_ch4 += dn
        end
    end
    return (dn_c, dn_ch4)
end

"""
Porosity of a marker after the flow and the vents took their water in 1 step.

$(SIGNATURES)

# Arguments
- `n_rock`: amount of rock of the marker [mol of silicate], or per metre of depth [mol/m]
- `XWsolid`: molar fraction of hydrated silicate [-]
- `phi`: porosity before the loss [-]
- `flow`: share of the pore volume that the flow takes [-], negative for a gain
- `vent`: share of the pore volume that a vent can drain, which the vents take [-]
- `liquid`: melted fraction of the pore water [-]
- `phimin`, `phimax`: limits of the porosity [-]
- `v_metal`: volume of the metal of the marker [m^3], or per metre of depth [m^2]
- `passed`: excess vent loss as a share of the pore volume [-]
- `drain`: fraction of drainable water lost at liquid nodes, including vent losses [-]

# Returns
- `NTuple{3,Float64}`: porosity [-], pore volume that the vents took and pore volume that the
  limits added [m^3], or per metre of depth [m^2]

# Throws
- `DomainError`: if a porosity is not in [0, 1) or `liquid` is not in [0, 1]
"""
@inline function _drained_porosity(
    n_rock::Float64,
    XWsolid::Float64,
    phi::Float64,
    flow::Float64,
    vent::Float64,
    liquid::Float64;
    phimin::Float64,
    phimax::Float64,
    v_metal::Float64=0.0,
    passed::Float64=0.0,
    drain::Float64=0.0,
)
    V_pore = marker_pore_volume(n_rock, XWsolid, phi, v_metal)
    V_open = drainable_pore_volume(n_rock, XWsolid, phi, phimin, liquid, v_metal)
    V_vent = vent * V_open
    V_vent += passed * V_pore
    kept = 1.0 - flow
    drain > 0.0 && V_open > 0.0 && (kept -= drain * V_open / V_pore)
    V_vent > 0.0 && (kept -= V_vent / V_pore)
    phi_new = kept > 0.0 ? phi * kept / (1.0 - phi + phi * kept) : 0.0
    phi_end = clamp(phi_new, phimin, phimax)
    phimin <= phi_new <= phimax && return phi_end, V_vent, 0.0
    V_cutoff = marker_pore_volume(n_rock, XWsolid, phi_end, v_metal) - V_pore * kept
    return phi_end, V_vent, V_cutoff
end

"""
Volumes of vented water per marker, 0 before the marker update.

$(SIGNATURES)

# Arguments
- `pore_loss`: result of [`pore_water_loss`](@ref), or `nothing` without pore water
- `marknum`: number of markers

# Returns
- `NamedTuple`: `vented_flow_m`, the vented water of a marker that the flow brought in the same
  step, and `vented_own_m`, the rest of its vented water [m^3], or [m^2] with planar flow.
  For liquid nodes `vented_node_m` gives their part of `vented_flow_m` in the same units
  and `through` gives the corresponding share of pore volume at each node [-].

# Throws
- `DimensionMismatch`: if `pore_loss` has a melted fraction for fewer than `marknum` markers
"""
function _marker_vent_water(pore_loss::Union{Nothing,NamedTuple}, marknum::Int)
    liquid_m = pore_loss === nothing ? nothing : get(pore_loss, :liquid_m, nothing)
    liquid_m === nothing ||
        length(liquid_m) >= marknum ||
        throw(DimensionMismatch("pore_loss.liquid_m needs 1 value per marker"))
    water = (vented_own_m=zeros(Float64, marknum), vented_flow_m=zeros(Float64, marknum))
    liquid_m === nothing && return water
    return (; water..., vented_node_m=zeros(marknum), through=pore_loss.through)
end

"""
Take the water of the flow and of the vents from the pores of rock marker `m`.

$(SIGNATURES)

The vents take the water that flows in first, and then the water of the pores.

# Arguments
- `water`: result of [`_marker_vent_water`](@ref); the values of `m` change
- `phim`: porosity of the markers [-]; the value of `m` changes
- `m`: marker index
- `n_rock`: amount of rock of the marker [mol of silicate], or per metre of depth [mol/m]
- `XWsolid`: molar fraction of hydrated silicate [-]
- `loss`: result of [`pore_water_loss`](@ref). Without `liquid_m` the phase is unknown.
  Without `inflow` and `passed` the vents take the water of the pores alone.
- `stencil`: row, column and weights of the 4 P nodes around the marker
- `phimin`, `phimax`: limits of the porosity [-]
- `v_metal`: volume of the metal of the marker [m^3], or per metre of depth [m^2]

# Returns
- `NTuple{2,Float64}`: pore volume that the vents took and pore volume that the limits added [m^3],
  or per metre of depth [m^2]

# Throws
- `DomainError`: if a porosity is not in [0, 1) or a melted fraction is not in [0, 1]
"""
@inline function _drain_marker!(
    water::NamedTuple,
    phim::AbstractVector{Float64},
    m::Int,
    n_rock::Float64,
    XWsolid::Float64,
    loss::NamedTuple,
    stencil::Tuple;
    phimin::Float64,
    phimax::Float64,
    v_metal::Float64=0.0,
)
    i, j, weights = stencil
    share(nodes) = dot4(grid_vector(i, j, nodes), weights)
    liquid_m = get(loss, :liquid_m, nothing)
    liquid = liquid_m === nothing ? 1.0 : liquid_m[m]
    inflow = haskey(loss, :inflow) ? share(loss.inflow) : 0.0
    phi = phim[m]
    V_pore = marker_pore_volume(n_rock, XWsolid, phi, v_metal)
    V_inflow = inflow * V_pore
    phim[m], V_vent, V_cutoff = _drained_porosity(
        n_rock,
        XWsolid,
        phim[m],
        share(loss.flow),
        share(loss.vent),
        liquid;
        phimin,
        phimax,
        v_metal,
        passed=haskey(loss, :passed) ? share(loss.passed) : 0.0,
        drain=haskey(loss, :drain) ? share(loss.drain) : 0.0,
    )
    V_flow = min(V_vent, V_inflow)
    V_own = V_vent - V_flow
    if liquid_m !== nothing && haskey(loss, :through)
        # The net loss already includes these vents. Only record where their water came from.
        sent = share(loss.through) * V_pore
        V_open = drainable_pore_volume(n_rock, XWsolid, phi, phimin, liquid, v_metal)
        source = share(loss.vent_open) * V_open + share(loss.vent_pore) * V_pore
        V_own += source
        V_flow += sent
        V_vent += source + sent
        haskey(water, :vented_node_m) && (water.vented_node_m[m] = sent)
    end
    water.vented_own_m[m], water.vented_flow_m[m] = V_own, V_flow
    return V_vent, V_cutoff
end

"""
Advance marker temperature, pore water, and volatile drainage at the vents in one pass.

$(SIGNATURES)

A rock marker with the pore volume `V` loses the share `f` of its nodes ([`pore_water_loss`](@ref))
and keeps its rock, so its porosity goes from `phi` to `phi (1 - f) / (1 - phi f)`.

# Arguments
- `xm`: Marker x-coordinates [m]
- `ym`: Marker y-coordinates [m]
- `tm`: Marker material phase type
- `tkm`: Marker temperature array [K]
- `phim`: Marker porosity array
- `DT`: Temperature change grid [K]
- `tk2`: Subgrid-diffused temperature grid [K]
- `dt`: Time step length [s]
- `timestep`: Current simulation time step index
- `marknum`: Total number of active markers

# Keyword Arguments
- `coords`: GridCoordinates struct
- `phimin`: Minimum porosity floor
- `phimax`: Maximum porosity ceiling
- `venting`: Boolean flag for surface venting
- `S_vent_grid`: Surface venting loss rate grid [s⁻¹]
- `rhofluidcur`: Reference fluid density [kg/m³]
- `ret_cfg`: Optional RetentionConfig struct
- `XH2Om`: Optional marker dissolved water array [wt%]
- `XCm`: Optional marker dissolved carbon array [ppmw]
- `XNm`: Optional marker dissolved nitrogen array [ppmw]
- `XSm`: Optional marker dissolved sulfur array [ppmw]
- `rhosolid`: Reference solid rock density [kg/m³]
- `Fm`: Optional marker melt fraction array
- `redox_props`: Optional redox volatile properties
- `w3d_m`: Optional precomputed out-of-plane spherical integration lengths [m]
- `pore_loss`: Result of `pore_water_loss` for this step, or `nothing` to leave the porosity as it is
- `n_rock_m`: Marker amount of rock (required with `pore_loss`)
- `v_metal_m`: Marker volume of metal [m³, or m² per metre of depth], or `nothing` without metal
- `XWsolidm`: Marker molar fraction of hydrated silicate [-] (required with `pore_loss`)
- `spherical_flow`: Whether `n_rock_m` is an amount per ring (else per metre of depth)
- `transfer_log_mode`: Transfer logging mode (`:full`, `:summary`, or `:none`; standalone default is `:full` for direct callers, while `vent_and_degas!` passes `cfg.output.transfer_log_mode`)
- `solid_share_m`: Share of the dry solid in the marker volumes ([`dry_solid_shares`](@ref)), or
  `nothing` for the volume outside the pores `phim` (with `Xfe_bulk`: the whole marker volume).
- `T_first`: Marker temperatures after step 1 [K], or `nothing` to take them from `tk2` in step 1

# Returns
- Named tuple with `delta_m_vent` [kg/m], `delta_m_vent_2d` [kg/m], `delta_m_vent_3d` [kg], `vented_vols` NamedTuple or nothing, `records::Vector{TransferRecord}`, `V_cutoff`: pore volume that the limits `phimin` and `phimax` added [m^3], or [m^2] with planar flow, `vented_flow_m`: vented water of each marker that the flow brought in the same step, and `vented_own_m`: the rest of its vented water, both in the same unit

# Throws
- `ArgumentError`: If `transfer_log_mode` is not one of `:summary`, `:full`, `:none`, or if
  `pore_loss` comes without `n_rock_m` or `XWsolidm`.
- `DimensionMismatch`: If `w3d_m` is provided with length smaller than `marknum`.
"""
function advance_marker_thermo_porosity_venting!(
    xm::AbstractVector{Float64},
    ym::AbstractVector{Float64},
    tm::AbstractVector{Int64},
    tkm::AbstractVector{Float64},
    phim::AbstractVector{Float64},
    DT::AbstractMatrix{Float64},
    tk2::AbstractMatrix{Float64},
    dt::Real,
    timestep::Integer,
    marknum::Integer;
    coords::GridCoordinates,
    phimin::Real=1.0e-4,
    phimax::Real=1.0,
    venting::Bool=false,
    S_vent_grid::Union{Nothing,AbstractMatrix{Float64}}=nothing,
    rhofluidcur::Real=1000.0,
    ret_cfg::Union{Nothing,RetentionConfig}=nothing,
    XH2Om::Union{Nothing,AbstractVector{Float64}}=nothing,
    XCm::Union{Nothing,AbstractVector{Float64}}=nothing,
    XNm::Union{Nothing,AbstractVector{Float64}}=nothing,
    XSm::Union{Nothing,AbstractVector{Float64}}=nothing,
    rhosolid::Union{Real,AbstractVector{<:Real}}=3000.0,
    Fm::Union{Nothing,AbstractVector{Float64}}=nothing,
    redox_props=nothing,
    w3d_m::Union{Nothing,AbstractVector{Float64}}=nothing,
    Xfe_bulk::Union{Nothing,AbstractVector{Float64}}=nothing,
    pore_loss::Union{Nothing,NamedTuple}=nothing,
    n_rock_m::Union{Nothing,AbstractVector{Float64}}=nothing,
    v_metal_m::Union{Nothing,AbstractVector{Float64}}=nothing,
    XWsolidm::Union{Nothing,AbstractVector{Float64}}=nothing,
    spherical_flow::Bool=true,
    transfer_log_mode::Symbol=:full,
    solid_share_m::Union{Nothing,Vector{Float64}}=nothing,
    T_first::Union{Nothing,AbstractVector{Float64}}=nothing,
)
    _validate_transfer_log_mode(transfer_log_mode)
    (w3d_m === nothing || length(w3d_m) >= marknum) || throw(
        DimensionMismatch(
            "length(w3d_m) must be >= marknum (got $(length(w3d_m)), expected $marknum)"
        ),
    )

    marknum <= 0 && return (
        delta_m_vent=0.0,
        delta_m_vent_2d=0.0,
        delta_m_vent_3d=0.0,
        vented_vols=nothing,
        records=TransferRecord[],
        V_cutoff=0.0,
        _marker_vent_water(nothing, 0)...,
    )

    xp_val = coords.xp
    yp_val = coords.yp
    dx_val = coords.dx
    dy_val = coords.dy
    jmin_p_val = coords.jmin_p
    jmax_p_val = coords.jmax_p
    imin_p_val = coords.imin_p
    imax_p_val = coords.imax_p

    V_marker = marker_area(coords)
    dt_val = Float64(dt)
    phimin_val = Float64(phimin)
    phimax_val = Float64(phimax)
    rhofluid_val = Float64(rhofluidcur)
    h_conv = (2.0 * M_H) / M_H2O

    pore_loss === nothing ||
        (n_rock_m !== nothing && XWsolidm !== nothing) ||
        throw(ArgumentError("pore_loss needs n_rock_m and XWsolidm"))
    drain_volatiles =
        venting &&
        S_vent_grid !== nothing &&
        ret_cfg !== nothing &&
        ret_cfg.active &&
        ret_cfg.venting_drainage_active &&
        ret_cfg.chi_vent > 0.0 &&
        dt_val > 0.0 &&
        (XH2Om !== nothing || redox_props !== nothing)

    chi = drain_volatiles ? ret_cfg.chi_vent : 0.0
    water = _marker_vent_water(pore_loss, marknum)

    nthreads = max(Threads.nthreads(), Threads.maxthreadid())
    th_cutoff = zeros(Float64, nthreads)
    th_vent_2d = zeros(Float64, nthreads)
    th_vent_3d = zeros(Float64, nthreads)
    th_H2O_2d = zeros(Float64, nthreads)
    th_H2O_3d = zeros(Float64, nthreads)
    th_C_2d = zeros(Float64, nthreads)
    th_C_3d = zeros(Float64, nthreads)
    th_N_2d = zeros(Float64, nthreads)
    th_N_3d = zeros(Float64, nthreads)
    th_S_2d = zeros(Float64, nthreads)
    th_S_3d = zeros(Float64, nthreads)
    th_records =
        transfer_log_mode === :full ? [TransferRecord[] for _ in 1:nthreads] : nothing

    @inbounds begin
        @threads :dynamic for m in 1:marknum
            i, j, weights = fix_weights(
                xm[m],
                ym[m],
                xp_val,
                yp_val,
                dx_val,
                dy_val,
                jmin_p_val,
                jmax_p_val,
                imin_p_val,
                imax_p_val,
            )

            # Update marker temperature
            if T_first !== nothing
                tkm[m] = T_first[m]
            elseif timestep == 1
                interpolate_to_marker!(m, i, j, weights, tkm, tk2)
            else
                interpolate_add_to_marker!(m, i, j, weights, tkm, DT)
            end

            # Rock marker porosity and volatile updates
            if tm[m] < 3
                w3d = if w3d_m !== nothing
                    w3d_m[m]
                else
                    2.0 * hypot(xm[m] - coords.xcenter, ym[m] - coords.ycenter)
                end
                tid = Threads.threadid()

                if pore_loss !== nothing
                    V_vent, V_cutoff = _drain_marker!(
                        water,
                        phim,
                        m,
                        n_rock_m[m],
                        XWsolidm[m],
                        pore_loss,
                        (i, j, weights);
                        phimin=phimin_val,
                        phimax=phimax_val,
                        v_metal=v_metal_m === nothing ? 0.0 : v_metal_m[m],
                    )
                    th_cutoff[tid] += V_cutoff
                    if V_vent > 0.0
                        dm_own = rhofluid_val * V_vent
                        dm_pore_2d = if !spherical_flow
                            dm_own
                        else
                            w3d > 0.0 ? dm_own / w3d : 0.0
                        end
                        dm_pore_3d = spherical_flow ? dm_own : dm_own * w3d
                        th_vent_2d[tid] += dm_pore_2d
                        th_vent_3d[tid] += dm_pore_3d
                        _record_marker_transfer!(
                            th_records,
                            tid,
                            timestep,
                            :pore_venting,
                            :H,
                            m,
                            xm[m],
                            ym[m],
                            dm_pore_2d * h_conv,
                            dm_pore_3d * h_conv,
                        )
                    end
                end

                # Volatile drainage at the vents
                if drain_volatiles
                    s_vent_m = dot4(grid_vector(i, j, S_vent_grid), weights)
                    if s_vent_m > 0.0
                        decay_arg = -s_vent_m * chi * dt_val
                        decay_factor = exp(clamp(decay_arg, -50.0, 0.0))
                        drain_fraction = 1.0 - decay_factor
                        T_m = tkm[m]
                        rho_m = if rhosolid isa Real
                            Float64(rhosolid)
                        else
                            Float64(rhosolid[tm[m]])
                        end
                        M_marker_rock = if Xfe_bulk !== nothing || solid_share_m !== nothing
                            _marker_silicate_fraction(Xfe_bulk, m) *
                            (rho_m * V_marker * _solid_share(solid_share_m, m))
                        else
                            rho_m * V_marker * (1.0 - clamp(phim[m], 0.0, 1.0))
                        end
                        F_m = Fm === nothing ? 0.0 : clamp(Fm[m], 0.0, 1.0)

                        # Water drainage
                        if XH2Om !== nothing
                            C_ret_H2O_ppm = compute_h2o_retention_floor(
                                T_m, ret_cfg; F_melt=F_m
                            )
                            w_ret_H2O = C_ret_H2O_ppm * 1.0e-4
                            w_cur = XH2Om[m]
                            if w_cur > w_ret_H2O
                                w_mob = w_cur - w_ret_H2O
                                dw = w_mob * drain_fraction
                                XH2Om[m] = w_cur - dw
                                dm_h2o_2d = (dw * 0.01) * M_marker_rock
                                dm_h2o_3d = dm_h2o_2d * w3d
                                th_H2O_2d[tid] += dm_h2o_2d
                                th_H2O_3d[tid] += dm_h2o_3d
                                _record_marker_transfer!(
                                    th_records,
                                    tid,
                                    timestep,
                                    :venting,
                                    :H,
                                    m,
                                    xm[m],
                                    ym[m],
                                    dm_h2o_2d * h_conv,
                                    dm_h2o_3d * h_conv,
                                )
                            end
                        end

                        # Carbon drainage
                        if XCm !== nothing
                            C_ret_C = compute_carbon_retention_floor(
                                T_m, ret_cfg; F_melt=F_m
                            )
                            C_cur = XCm[m]
                            if C_cur > C_ret_C
                                C_mob = C_cur - C_ret_C
                                dC = C_mob * drain_fraction
                                XCm[m] = C_cur - dC
                                dm_c_2d = (dC * 1.0e-6) * M_marker_rock
                                dm_c_3d = dm_c_2d * w3d
                                th_C_2d[tid] += dm_c_2d
                                th_C_3d[tid] += dm_c_3d
                                _record_marker_transfer!(
                                    th_records,
                                    tid,
                                    timestep,
                                    :venting,
                                    :C,
                                    m,
                                    xm[m],
                                    ym[m],
                                    dm_c_2d,
                                    dm_c_3d,
                                )
                            end
                        end

                        # Nitrogen drainage
                        if XNm !== nothing
                            C_ret_N = compute_nitrogen_retention_floor(
                                T_m, ret_cfg; F_melt=F_m
                            )
                            C_cur = XNm[m]
                            if C_cur > C_ret_N
                                C_mob = C_cur - C_ret_N
                                dC = C_mob * drain_fraction
                                XNm[m] = C_cur - dC
                                dm_n_2d = (dC * 1.0e-6) * M_marker_rock
                                dm_n_3d = dm_n_2d * w3d
                                th_N_2d[tid] += dm_n_2d
                                th_N_3d[tid] += dm_n_3d
                                _record_marker_transfer!(
                                    th_records,
                                    tid,
                                    timestep,
                                    :venting,
                                    :N,
                                    m,
                                    xm[m],
                                    ym[m],
                                    dm_n_2d,
                                    dm_n_3d,
                                )
                            end
                        end

                        # Sulfur drainage
                        if XSm !== nothing
                            C_ret_S = compute_sulfur_retention_floor(
                                T_m, ret_cfg; F_melt=F_m
                            )
                            C_cur = XSm[m]
                            if C_cur > C_ret_S
                                C_mob = C_cur - C_ret_S
                                dC = C_mob * drain_fraction
                                XSm[m] = C_cur - dC
                                dm_s_2d = (dC * 1.0e-6) * M_marker_rock
                                dm_s_3d = dm_s_2d * w3d
                                th_S_2d[tid] += dm_s_2d
                                th_S_3d[tid] += dm_s_3d
                                _record_marker_transfer!(
                                    th_records,
                                    tid,
                                    timestep,
                                    :venting,
                                    :S,
                                    m,
                                    xm[m],
                                    ym[m],
                                    dm_s_2d,
                                    dm_s_3d,
                                )
                            end
                        end

                        # Gaseous carbon species drainage from redox inventory (CO, CO2, CH4)
                        dn_c_rdx, dn_ch4_rdx = _drain_marker_redox_gases!(
                            redox_props, m, drain_fraction
                        )
                        if dn_c_rdx > 0.0
                            dm_c_rdx_2d = (dn_c_rdx * M_C) * M_marker_rock
                            dm_c_rdx_3d = dm_c_rdx_2d * w3d
                            th_C_2d[tid] += dm_c_rdx_2d
                            th_C_3d[tid] += dm_c_rdx_3d
                            _record_marker_transfer!(
                                th_records,
                                tid,
                                timestep,
                                :venting,
                                :C,
                                m,
                                xm[m],
                                ym[m],
                                dm_c_rdx_2d,
                                dm_c_rdx_3d,
                            )
                        end
                        if dn_ch4_rdx > 0.0
                            dm_h2o_rdx_2d = (2.0 * dn_ch4_rdx * M_H2O) * M_marker_rock
                            dm_h2o_rdx_3d = dm_h2o_rdx_2d * w3d
                            th_H2O_2d[tid] += dm_h2o_rdx_2d
                            th_H2O_3d[tid] += dm_h2o_rdx_3d
                            _record_marker_transfer!(
                                th_records,
                                tid,
                                timestep,
                                :venting,
                                :H,
                                m,
                                xm[m],
                                ym[m],
                                dm_h2o_rdx_2d * h_conv,
                                dm_h2o_rdx_3d * h_conv,
                            )
                        end
                    end
                end
            end
        end
    end

    delta_m_vent_2d = sum(th_vent_2d)
    delta_m_vent_3d = sum(th_vent_3d)
    vented_vols = _reduce_vented_volatiles(
        drain_volatiles,
        th_H2O_2d,
        th_H2O_3d,
        th_C_2d,
        th_C_3d,
        th_N_2d,
        th_N_3d,
        th_S_2d,
        th_S_3d,
    )
    total_records = _finalize_venting_records(
        transfer_log_mode,
        th_records,
        timestep,
        delta_m_vent_2d,
        delta_m_vent_3d,
        h_conv,
        vented_vols,
    )
    return (
        delta_m_vent=delta_m_vent_2d,
        delta_m_vent_2d=delta_m_vent_2d,
        delta_m_vent_3d=delta_m_vent_3d,
        vented_vols=vented_vols,
        records=total_records,
        V_cutoff=sum(th_cutoff),
        water...,
    )
end

"""
    advance_marker_dry_porosity!(pg, xm, ym, tm, tkm, pr, dt; coords, psurface, porosity)

Advance the dry porosity of every rock marker over one time step with the laws of
Henke et al. (2012): cold pressing, then hot sintering (`dry_porosity_update`).

# Details

All 3 checks of `# Throws` run before the threaded marker loop, so a bad argument changes
no marker, also when no marker is rock.

The pressure of a marker is the total pressure `pr` interpolated from the P nodes, minus
the surface anchor `psurface`, clipped at 0 and converted from Pa to bar. The marker
temperature is `tkm` after the update of the step (T^{n+1}). `phi0` keeps the porosity
before sintering at the highest pressure felt and stays fixed once `dphi_sinter` exceeds
`DPHI_SINTERED` (1e-12; a smaller decrease is numerical, not sintering); `tkm_max` keeps
the highest marker temperature; `dphi_sinter` adds the decrease by sintering, so it
equals `phi0 - phi_d` to within `DPHI_SINTERED` for a marker pressed only before it
sintered.

# Arguments
- `pg`: `PorosityGroup` (`phi_d`, `phi0`, `tkm_max`, `dphi_sinter`), updated in place.
- `xm`, `ym`: marker coordinates [m].
- `tm`: marker material type (rock < 3).
- `tkm`: marker temperature [K].
- `pr`: total pressure at P nodes [Pa].
- `dt`: time step [s].
- `coords`: grid coordinates.
- `psurface`: surface pressure anchor of `pr` [Pa].
- `porosity`: `PorosityConfig`.

# Returns
- Number of markers whose sintering step reached the substep cap.

# Throws
- `ArgumentError`: a field of `porosity` outside its domain, checked once per call with
  the checks of the configuration (`_validate_porosity_fields`).
- `DomainError`: `dt` or `psurface` negative or not finite after conversion to
  `Float64`.
"""
function advance_marker_dry_porosity!(
    pg::PorosityGroup,
    xm::AbstractVector{Float64},
    ym::AbstractVector{Float64},
    tm::AbstractVector{<:Integer},
    tkm::AbstractVector{Float64},
    pr::AbstractMatrix{Float64},
    dt::Real;
    coords::GridCoordinates,
    psurface::Real,
    porosity::PorosityConfig,
)
    _validate_porosity_fields(porosity)
    # Check in Float64, the precision of the step: a BigFloat 1e400 is Inf there
    dt_s = require_nonneg_finite(Float64(dt), "time step dt")
    psurface_pa = require_nonneg_finite(Float64(psurface), "surface pressure psurface")
    (; phi_d, phi0, tkm_max, dphi_sinter) = pg
    ncapped = Threads.Atomic{Int}(0)
    @threads :dynamic for m in eachindex(tm)
        @inbounds tm[m] < 3 || continue
        i, j, weights = fix_weights(
            xm[m],
            ym[m],
            coords.xp,
            coords.yp,
            coords.dx,
            coords.dy,
            coords.jmin_p,
            coords.jmax_p,
            coords.imin_p,
            coords.imax_p,
        )
        P_bar = max(0.0, dot4(grid_vector(i, j, pr), weights) - psurface_pa) * 1.0e-5
        u = dry_porosity_update(
            phi_d[m],
            P_bar,
            tkm[m],
            dt_s,
            porosity;
            phi0_prev=phi0[m],
            sintered=dphi_sinter[m] > DPHI_SINTERED,
        )
        @inbounds phi_d[m] = u.phi
        @inbounds phi0[m] = u.phi0
        @inbounds dphi_sinter[m] += u.dphi_sinter
        @inbounds tkm_max[m] = max(tkm_max[m], tkm[m])
        u.capped && Threads.atomic_add!(ncapped, 1)
    end
    return ncapped[]
end
