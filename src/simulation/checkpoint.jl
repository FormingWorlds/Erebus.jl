
"""
Convert seconds to Ma (millions of years).

$(SIGNATURES)

# Details

    - s: period in seconds

# Returns

    - Ma: period in millions of years
"""
function s_to_Ma(s::Real; yearlength::Real=SECONDS_PER_YEAR)
    return s / (yearlength * 1e6)
end

"""
    _telemetry_header() -> String

Header line of the telemetry file. New columns go to the end, so a file of an older run
keeps its column order.

# Returns
- `String`: comma-separated column names
"""
function _telemetry_header()
    return join(
        [
            "step",
            "time_Ma",
            "dt_yr",
            "rplanet",
            "rcore",
            "T_peak",
            "T_mean",
            "phi_max",
            "phi_mean",
            "M_outgassed_total",
            "M_vent_H2O_dissolved",
            "M_atm",
            "M_escaped",
            "F_melt_max",
            "F_melt_mean",
            "dt_aphimax_max",
            "n_flips_last",
            "n_flips_total",
            "M_vent_H2O_pore",
            "water_budget_error",
            "M_H2O_cutoff",
            "M_H2O_to_air",
            "n_joint_solves",
            "n_joint_failed",
            "n_joint_unstable",
            "n_joint_partly_open",
            "n_joint_tipping",
            "joint_growth_max",
            "n_joint_failed_starts",
            "joint_starts",
        ],
        ",",
    )
end

"""
    _extend_telemetry_columns!(filepath, header) -> Bool

Give a telemetry file whose header is the first part of `header` the missing columns, with
empty values at the end of each row that is shorter. The name `M_vent_H2O` in an old header stands for
`M_vent_H2O_dissolved`. Any other file stays as it is.

# Arguments
- `filepath`: existing telemetry file
- `header`: header line of the rows that will follow

# Returns
- `Bool`: `true` if the file was rewritten
"""
function _extend_telemetry_columns!(filepath::AbstractString, header::String)::Bool
    old = replace(readline(filepath), ",M_vent_H2O," => ",M_vent_H2O_dissolved,")
    startswith(header, old * ",") || return false
    n_commas = count(==(','), header)
    partial = tempname(dirname(abspath(filepath)))
    open(partial, "w") do io
        println(io, header)
        for line in Iterators.drop(eachline(filepath), 1)
            println(io, line, ","^max(0, n_commas - count(==(','), line)))
        end
    end
    mv(partial, filepath; force=true)
    return true
end

"""
    init_telemetry(output_dir, filename="telemetry.csv"; append=false)

Initialize telemetry CSV file with header row and return an open writable IO stream. With
`append=true` the rows of an existing file stay, and columns that it lacks are added.
"""
function init_telemetry(
    output_dir::AbstractString, filename::AbstractString="telemetry.csv"; append::Bool=false
)
    mkpath(output_dir)
    filepath = joinpath(output_dir, filename)
    header = _telemetry_header()
    if append && isfile(filepath) && filesize(filepath) > 0
        _extend_telemetry_columns!(filepath, header)
        return open(filepath, "a")
    end
    io = open(filepath, "w")
    println(io, header)
    flush(io)
    return io
end

"""
    stream_telemetry_row!(io, step, time_Ma, dt_yr, rplanet, rcore, T_peak, T_mean,
                          phi_max, phi_mean, M_outgassed, M_vent_H2O, M_atm, M_escaped,
                          F_melt_max, F_melt_mean, dt_aphimax_max, n_flips_last,
                          n_flips_total; M_vent_pore, water_budget, joint)

Stream a single row of scalar diagnostic telemetry to the given IO stream. `M_vent_H2O` is
the vented water that was dissolved in the rock, `M_vent_pore` the vented pore water [kg],
`water_budget` the water sums of the rock ([`zero_water_budget`](@ref)), and `joint` the
summary of the joint solves since the last row ([`_joint_solve_summary`](@ref)).
"""
function stream_telemetry_row!(
    io::IO,
    step::Integer,
    time_Ma::Real,
    dt_yr::Real,
    rplanet::Real,
    rcore::Real,
    T_peak::Real,
    T_mean::Real,
    phi_max::Real,
    phi_mean::Real,
    M_outgassed::Real,
    M_vent_H2O::Real,
    M_atm::Real,
    M_escaped::Real,
    F_melt_max::Real,
    F_melt_mean::Real,
    dt_aphimax_max::Real=0.0,
    n_flips_last::Integer=0,
    n_flips_total::Integer=0;
    M_vent_pore::Real=0.0,
    water_budget::NamedTuple=zero_water_budget(),
    joint::NamedTuple=_joint_solve_summary(JointSolveRecord[]),
)
    println(
        io,
        string(
            step,
            ",",
            time_Ma,
            ",",
            dt_yr,
            ",",
            rplanet,
            ",",
            rcore,
            ",",
            T_peak,
            ",",
            T_mean,
            ",",
            phi_max,
            ",",
            phi_mean,
            ",",
            M_outgassed,
            ",",
            M_vent_H2O,
            ",",
            M_atm,
            ",",
            M_escaped,
            ",",
            F_melt_max,
            ",",
            F_melt_mean,
            ",",
            dt_aphimax_max,
            ",",
            n_flips_last,
            ",",
            n_flips_total,
            ",",
            M_vent_pore,
            ",",
            water_budget_error(water_budget),
            ",",
            water_budget.cutoff,
            ",",
            water_budget.to_air,
            ",",
            joint.n_solves,
            ",",
            joint.n_failed,
            ",",
            joint.n_unstable,
            ",",
            joint.n_partly_open,
            ",",
            joint.n_tipping,
            ",",
            joint.growth,
            ",",
            joint.n_failed_starts,
            ",",
            joint.starts,
        ),
    )
    flush(io)
    return nothing
end

"""
Set up and initialize dynamic simulation parameters.

$(SIGNATURES)

# Details

    - nothing

# Returns

    - timestep: simulation starting time step count
    - dt: simulation initial computational time step [s]
    - timesum: simulation starting time [s]
    - marknum: initial number of markers
    - hrsolidm: initial radiogenic heat production solid phase
    - hrfluidm: initial radiogenic heat production fluid phase
    - YERRNOD: vector of summed yielding errors of nodes over plastic iterations
"""
function setup_dynamic_simulation_parameters(
    cfg::SimulationConfig=default_config();
    coords::GridCoordinates=default_grid_coordinates(),
)
    # timestep counter (current), init to startstep
    timestep::Int64 = cfg.time.start_step
    # computational timestep (current), init to dt_initial [s]
    dt::Float64 = cfg.time.dt_initial * cfg.time.yearlength
    # time sum (current), init to start_time [s]
    timesum::Float64 = cfg.time.start_time * cfg.time.yearlength
    # current number of markers, init to startmarknum
    marknum::Int64 = coords.start_marknum
    # radiogenic heat production solid phase
    hrsolidm::SVector{3,Float64} = start_hrsolidm
    # radiogenic heat production fluid phase
    hrfluidm::SVector{3,Float64} = start_hrfluidm
    # nodes yielding error vector of plastic iterations
    YERRNOD::Vector{Float64} = zeros(Float64, cfg.solver.max_plastic_iterations)
    return timestep, dt, timesum, marknum, hrsolidm, hrfluidm, YERRNOD
end # function setup_dynamic_simulation_parameters()

"""
    _collect_checkpoint_marker_dict(markers; kwargs...)

Collect marker arrays and optional simulation properties into a dictionary for checkpointing.
"""
function _collect_checkpoint_marker_dict(
    markers::Union{Nothing,MarkerArrays};
    xm=nothing,
    ym=nothing,
    tm=nothing,
    tkm=nothing,
    sxxm=nothing,
    sxym=nothing,
    etavpm=nothing,
    phim=nothing,
    rhototalm=nothing,
    rhocptotalm=nothing,
    etatotalm=nothing,
    hrtotalm=nothing,
    ktotalm=nothing,
    tkm_rhocptotalm=nothing,
    etafluidcur_inv_kphim=nothing,
    inv_gggtotalm=nothing,
    fricttotalm=nothing,
    cohestotalm=nothing,
    tenstotalm=nothing,
    rhofluidcur=nothing,
    alphasolidcur=nothing,
    alphafluidcur=nothing,
    XWsolidm0=nothing,
    F_extract_m=nothing,
    Xfem=nothing,
    Xfem0=nothing,
    Xfe_bulk=nothing,
    XH2Om=nothing,
    XCm=nothing,
    XNm=nothing,
    XSm=nothing,
    Xfe_H_m=nothing,
    Xfe_C_m=nothing,
    Xfe_N_m=nothing,
    Xfe_S_m=nothing,
    core_budgets=nothing,
    M_atm_species=nothing,
    M_escaped_species=nothing,
    Xmin_troilite_m=nothing,
    Xmin_schreibersite_m=nothing,
    Xmin_cohenite_m=nothing,
    Xmin_nitride_m=nothing,
    Xmin_metal_matrix_m=nothing,
    Xmin_graphite_m=nothing,
    X_graphite_m=nothing,
    regional_mineral_modes=nothing,
    t_accreted=nothing,
    M_accreted_total=nothing,
    M_planet_val=nothing,
    hcnspo_props=nothing,
    redox_props=nothing,
    s33m=nothing,
    porosity_props=nothing,
    hydrothermal_props=nothing,
    water_rock_props=nothing,
    hydration_props=nothing,
)
    dict = Dict{Symbol,Any}()
    if markers !== nothing
        for fn in fieldnames(CoreGroup)
            dict[fn] = getfield(markers.core, fn)
        end
        for grp in values(markers.groups)
            for fn in fieldnames(typeof(grp))
                dict[fn] = getfield(grp, fn)
            end
        end
    else
        dict[:xm] = xm
        dict[:ym] = ym
        dict[:tm] = tm
        dict[:tkm] = tkm
        dict[:sxxm] = sxxm
        dict[:sxym] = sxym
        s33m !== nothing && (dict[:s33m] = s33m)
        dict[:etavpm] = etavpm
        dict[:phim] = phim
        dict[:rhototalm] = rhototalm
        dict[:rhocptotalm] = rhocptotalm
        dict[:etatotalm] = etatotalm
        dict[:hrtotalm] = hrtotalm
        dict[:ktotalm] = ktotalm
        dict[:tkm_rhocptotalm] = tkm_rhocptotalm
        dict[:etafluidcur_inv_kphim] = etafluidcur_inv_kphim
        dict[:inv_gggtotalm] = inv_gggtotalm
        dict[:fricttotalm] = fricttotalm
        dict[:cohestotalm] = cohestotalm
        dict[:tenstotalm] = tenstotalm
        dict[:rhofluidcur] = rhofluidcur
        dict[:alphasolidcur] = alphasolidcur
        dict[:alphafluidcur] = alphafluidcur
        dict[:XWsolidm0] = XWsolidm0
        F_extract_m !== nothing && (dict[:F_extract_m] = F_extract_m)
        Xfem !== nothing && (dict[:Xfem]=Xfem; dict[:Xfem0]=Xfem0; dict[:Xfe_bulk]=Xfe_bulk)
        XH2Om !== nothing &&
            (dict[:XH2Om]=XH2Om; dict[:XCm]=XCm; dict[:XNm]=XNm; dict[:XSm]=XSm)
        Xfe_H_m !== nothing && (
            dict[:Xfe_H_m]=Xfe_H_m;
            dict[:Xfe_C_m]=Xfe_C_m;
            dict[:Xfe_N_m]=Xfe_N_m;
            dict[:Xfe_S_m]=Xfe_S_m
        )
        Xmin_troilite_m !== nothing && (
            dict[:Xmin_troilite_m]=Xmin_troilite_m;
            dict[:Xmin_schreibersite_m]=Xmin_schreibersite_m;
            dict[:Xmin_cohenite_m]=Xmin_cohenite_m;
            dict[:Xmin_nitride_m]=Xmin_nitride_m;
            dict[:Xmin_metal_matrix_m]=Xmin_metal_matrix_m
        )
        Xmin_graphite_m !== nothing && (dict[:Xmin_graphite_m] = Xmin_graphite_m)
        X_graphite_m !== nothing && (dict[:X_graphite_m] = X_graphite_m)
        t_accreted !== nothing && (dict[:t_accreted] = t_accreted)
        if hcnspo_props !== nothing
            for fn in fieldnames(typeof(hcnspo_props))
                dict[fn] = getfield(hcnspo_props, fn)
            end
        end
        for grp in (
            redox_props,
            porosity_props,
            hydrothermal_props,
            water_rock_props,
            hydration_props,
        )
            grp === nothing && continue
            for fn in fieldnames(typeof(grp))
                dict[fn] = getfield(grp, fn)
            end
        end
    end
    regional_mineral_modes !== nothing &&
        (dict[:regional_mineral_modes] = regional_mineral_modes)
    core_budgets !== nothing && (dict[:core_budgets] = core_budgets)
    M_atm_species !== nothing &&
        (dict[:M_atm_species]=M_atm_species; dict[:M_escaped_species]=M_escaped_species)
    M_accreted_total !== nothing && (dict[:M_accreted_total] = M_accreted_total)
    M_planet_val !== nothing && (dict[:M_planet_val] = M_planet_val)
    return dict
end

"""
Save simulation state to JLD2 output file named after current timestep.

$(SIGNATURES)

# Details

    - output_path: absolute path to output directory
    - timestep: current time step number
    - dt: time step
    - timesum: total simulation time
    - marknum: number of markers
    - ETA... : simulation state variables (at step 0 in `output_00000.jld2`, `HR` and `hrtotalm` of planet markers are zero while air markers hold `start_hrsolidm[3]`; for per-step saves with `timestep >= 1`, `HR` and `hrtotalm` store the step-averaged volumetric radiogenic heating rate [W/m^3] over `[timesum - dt, timesum]`, except on steps where `replenish!` or `telescope_domain!` remaps markers or grids after the thermal solve)
    - porosity_props (keyword): `PorosityGroup` of the dry porosity, written when the
      keyword `markers` is `nothing`; `markers` already carries all of its groups

# Returns

    - nothing
"""
function save_state(
    output_path,
    timestep,
    dt,
    timesum,
    marknum,
    ETA,
    ETA0,
    GGG,
    EXY,
    SXY,
    SXY0,
    wyx,
    COH,
    TEN,
    FRI,
    YNY,
    RHOX,
    RHOFX,
    KX,
    PHIX,
    vx,
    vxf,
    RX,
    qxD,
    gx,
    RHOY,
    RHOFY,
    KY,
    PHIY,
    vy,
    vyf,
    RY,
    qyD,
    gy,
    RHO,
    RHOCP,
    ALPHA,
    ALPHAF,
    HR,
    HA,
    HS,
    ETAP,
    GGGP,
    EXX,
    SXX,
    SXX0,
    tk1,
    tk2,
    vxp,
    vyp,
    vxpf,
    vypf,
    pr,
    pf,
    ps,
    pr0,
    pf0,
    ps0,
    ETAPHI,
    BETAPHI,
    PHI,
    APHI,
    FI,
    ETA5,
    ETA00,
    YNY5,
    YNY00,
    YNY_inv_ETA,
    DSXY,
    EII,
    SII,
    DSXX,
    DMP,
    DHP,
    DQPF,
    XWS,
    XWsolidm0,
    xm,
    ym,
    tm,
    tkm,
    sxxm,
    sxym,
    etavpm,
    phim,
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
    alphafluidcur;
    coords::GridCoordinates=default_grid_coordinates(),
    phim0_val=phim0,
    M_vent_total::Real=0.0,
    M_vent_H2O_total::Real=0.0,
    M_vent_C_total::Real=0.0,
    M_vent_N_total::Real=0.0,
    M_vent_S_total::Real=0.0,
    M_atm_total::Real=0.0,
    M_escaped_total::Real=0.0,
    P_amb::Real=10.0,
    S_vent::Union{Nothing,AbstractMatrix{Float64}}=nothing,
    Xfem=nothing,
    Xfem0=nothing,
    Xfe_bulk=nothing,
    M_atm_species::Union{Nothing,Dict{Symbol,Float64}}=nothing,
    M_escaped_species::Union{Nothing,Dict{Symbol,Float64}}=nothing,
    XH2Om=nothing,
    XCm=nothing,
    XNm=nothing,
    XSm=nothing,
    Xfe_H_m=nothing,
    Xfe_C_m=nothing,
    Xfe_N_m=nothing,
    Xfe_S_m=nothing,
    core_budgets=nothing,
    Xmin_troilite_m=nothing,
    Xmin_schreibersite_m=nothing,
    Xmin_cohenite_m=nothing,
    Xmin_graphite_m=nothing,
    Xmin_nitride_m=nothing,
    Xmin_metal_matrix_m=nothing,
    regional_mineral_modes=nothing,
    DT0::Union{Nothing,AbstractMatrix{Float64}}=nothing,
    t_accreted=nothing,
    M_accreted_total=nothing,
    M_planet_val=nothing,
    rplanet::Union{Nothing,Real}=nothing,
    rcore::Union{Nothing,Real}=nothing,
    telescope_level::Union{Nothing,Integer}=nothing,
    hcnspo_props=nothing,
    redox_props=nothing,
    atm_state::Union{Nothing,AtmosphereState}=nothing,
    F_extract_m=nothing,
    X_graphite_m=nothing,
    markers::Union{Nothing,MarkerArrays}=nothing,
    cfg::Union{Nothing,SimulationConfig}=nothing,
    transfer_log=nothing,
    S33=nothing,
    S330=nothing,
    DS33=nothing,
    s33m=nothing,
    porosity_props=nothing,
    hydrothermal_props=nothing,
    water_rock_props=nothing,
    hydration_props=nothing,
)
    marker_props = _collect_checkpoint_marker_dict(
        markers;
        xm=xm,
        ym=ym,
        tm=tm,
        tkm=tkm,
        sxxm=sxxm,
        sxym=sxym,
        etavpm=etavpm,
        phim=phim,
        rhototalm=rhototalm,
        rhocptotalm=rhocptotalm,
        etatotalm=etatotalm,
        hrtotalm=hrtotalm,
        ktotalm=ktotalm,
        tkm_rhocptotalm=tkm_rhocptotalm,
        etafluidcur_inv_kphim=etafluidcur_inv_kphim,
        inv_gggtotalm=inv_gggtotalm,
        fricttotalm=fricttotalm,
        cohestotalm=cohestotalm,
        tenstotalm=tenstotalm,
        rhofluidcur=rhofluidcur,
        alphasolidcur=alphasolidcur,
        alphafluidcur=alphafluidcur,
        XWsolidm0=XWsolidm0,
        F_extract_m=F_extract_m,
        Xfem=Xfem,
        Xfem0=Xfem0,
        Xfe_bulk=Xfe_bulk,
        XH2Om=XH2Om,
        XCm=XCm,
        XNm=XNm,
        XSm=XSm,
        Xfe_H_m=Xfe_H_m,
        Xfe_C_m=Xfe_C_m,
        Xfe_N_m=Xfe_N_m,
        Xfe_S_m=Xfe_S_m,
        core_budgets=core_budgets,
        M_atm_species=M_atm_species,
        M_escaped_species=M_escaped_species,
        Xmin_troilite_m=Xmin_troilite_m,
        Xmin_schreibersite_m=Xmin_schreibersite_m,
        Xmin_cohenite_m=Xmin_cohenite_m,
        Xmin_nitride_m=Xmin_nitride_m,
        Xmin_metal_matrix_m=Xmin_metal_matrix_m,
        Xmin_graphite_m=Xmin_graphite_m,
        X_graphite_m=X_graphite_m,
        regional_mineral_modes=regional_mineral_modes,
        t_accreted=t_accreted,
        M_accreted_total=M_accreted_total,
        M_planet_val=M_planet_val,
        hcnspo_props=hcnspo_props,
        redox_props=redox_props,
        s33m=s33m,
        porosity_props=porosity_props,
        hydrothermal_props=hydrothermal_props,
        water_rock_props=water_rock_props,
        hydration_props=hydration_props,
    )

    fid = output_path * "output_" * lpad(timestep, 5, "0") * ".jld2"
    @unpack_coords coords Nx Ny Nx1 Ny1 Nxm Nym dx dy dxm dym
    @unpack_coords coords x y xvx yvx xvy yvy xp yp xxm yym xsize ysize xcenter ycenter
    jldsave(
        fid;
        timestep,
        dt,
        Δtreaction,
        reaction_rate_coeff_mode,
        marker_property_mode,
        timesum,
        marknum,
        phim0=phim0_val,
        M_vent_total,
        M_vent_H2O_total,
        M_vent_C_total,
        M_vent_N_total,
        M_vent_S_total,
        M_atm_total,
        M_escaped_total,
        P_amb,
        S_vent=S_vent === nothing ? zeros(Float64, Ny1_val, Nx1_val) : S_vent,
        ratio_al,
        t_half_al,
        dsubgrids=cfg === nothing ? 0.0 : cfg.solver.dsubgrids,
        dsubgridt=cfg === nothing ? SolverConfig().dsubgridt : cfg.solver.dsubgridt,
        hr_al=cfg === nothing ? true : cfg.thermodynamics.hr_al,
        hr_fe=cfg === nothing ? false : cfg.thermodynamics.hr_fe,
        rplanet=rplanet !== nothing ? Float64(rplanet) : 50000.0,
        rcore=rcore !== nothing ? Float64(rcore) : 0.0,
        telescope_level=telescope_level !== nothing ? Int(telescope_level) : 0,
        rcrust=cfg === nothing ? 50000.0 : cfg.geometry.rcrust,
        psurface=cfg === nothing ? 1000.0 : cfg.geometry.psurface,
        xsize=xsize_val,
        ysize=ysize_val,
        xcenter=xcenter_val,
        ycenter=ycenter_val,
        Nx=Nx_val,
        Ny=Ny_val,
        Nx1=Nx1_val,
        Ny1=Ny1_val,
        Nxm=Nxm_val,
        Nym=Nym_val,
        dx=dx_val,
        dy=dy_val,
        dxm=dxm_val,
        dym=dym_val,
        x=x_val,
        y=y_val,
        xvx=xvx_val,
        yvx=yvx_val,
        xvy=xvy_val,
        yvy=yvy_val,
        xp=xp_val,
        yp=yp_val,
        xxm=xxm_val,
        yym=yym_val,
        ETA,
        ETA0,
        GGG,
        EXY,
        SXY,
        SXY0,
        wyx,
        COH,
        TEN,
        FRI,
        YNY,
        RHOX,
        RHOFX,
        KX,
        PHIX,
        vx,
        vxf,
        RX,
        qxD,
        gx,
        RHOY,
        RHOFY,
        KY,
        PHIY,
        vy,
        vyf,
        RY,
        qyD,
        gy,
        RHO,
        RHOCP,
        ALPHA,
        ALPHAF,
        HR,
        HA,
        HS,
        ETAP,
        GGGP,
        EXX,
        SXX,
        SXX0,
        tk1,
        tk2,
        DT0=DT0 === nothing ? zeros(Float64, Ny1_val, Nx1_val) : DT0,
        vxp,
        vyp,
        vxpf,
        vypf,
        pr,
        pf,
        ps,
        pr0,
        pf0,
        ps0,
        ETAPHI,
        BETAPHI,
        PHI,
        APHI,
        FI,
        ETA5,
        ETA00,
        YNY5,
        YNY00,
        YNY_inv_ETA,
        DSXY,
        EII,
        SII,
        DSXX,
        DMP,
        DHP,
        DQPF,
        XWS,
        XWsolidm0,
        (S33 !== nothing ? (; S33) : (;))...,
        (S330 !== nothing ? (; S330) : (;))...,
        (DS33 !== nothing ? (; DS33) : (;))...,
        marker_props...,
        (transfer_log !== nothing ? (; transfer_log) : (;))...,
        (
            if atm_state !== nothing
                (;
                    atm_elem=atm_state.elem,
                    atm_species=atm_state.species,
                    atm_escaped=atm_state.escaped,
                    atm_dO_buffer=atm_state.dO_buffer,
                    atm_log10_fO2=atm_state.log10_fO2,
                    atm_M_atm=atm_state.M_atm,
                    atm_M_escaped=atm_state.M_escaped,
                    atm_P_surf=atm_state.P_surf,
                    atm_T_surf_eq=atm_state.T_surf_eq,
                    atm_tau_LW=atm_state.tau_LW,
                    atm_M_env_bound=atm_state.M_env_bound,
                    atm_F_net_rad=atm_state.F_net_rad,
                    atm_h_rad_eff=atm_state.h_rad_eff,
                    atm_m_graphite=atm_state.m_graphite,
                )
            else
                (;)
            end
        )...,
    )
    return nothing
end

"""
Load simulation state from a JLD2 checkpoint archive.

$(SIGNATURES)

# Arguments
- `checkpoint_path::AbstractString`: Path to the JLD2 checkpoint archive.

# Returns
- `Dict{String,Any}`: Deserialized archive dictionary with `"transfers"` and `"transfer_log"` aliased in memory to the same `Vector{TransferRecord}` without duplicating data on disk.

# Throws
- `ArgumentError`: If `checkpoint_path` does not exist.
"""
function load_state(checkpoint_path::AbstractString)
    isfile(checkpoint_path) ||
        throw(ArgumentError("Checkpoint file does not exist: $checkpoint_path"))
    data = JLD2.load(checkpoint_path)
    if haskey(data, "transfers") && !haskey(data, "transfer_log")
        data["transfer_log"] = data["transfers"]
    elseif haskey(data, "transfer_log") && !haskey(data, "transfers")
        data["transfers"] = data["transfer_log"]
    end
    return data
end

"""
Fill the amounts of iron, FeS and FeO that a restart compares.

$(SIGNATURES)

# Arguments
- `cfg`: saved or requested simulation configuration
- `compare_mix`: true if both configurations specify iron and FeS

# Returns
- Configuration dictionary with both rocks in wt% of dry rock for a mix of iron and FeS.
"""
function _restart_inputs(cfg::SimulationConfig, compare_mix::Bool)
    values = config_to_dict(cfg)
    compare_mix || return values
    mix, acc = values["rock_mix"], values["accretion"]
    if isnan(cfg.rock_mix.w_metal_iron)
        mix["w_metal_iron"], mix["w_metal_sulfide"] = DEFAULT_ROCK_METAL
    end
    if isnan(cfg.rock_mix.w_silicate_FeO)
        mix["w_silicate_FeO"] = _default_FeO(mix["w_metal_iron"])
    end
    if isnan(cfg.accretion.w_metal_iron_accreted)
        for field in ("w_metal_iron", "w_metal_sulfide", "w_silicate_FeO")
            acc[field * "_accreted"] = mix[field]
        end
    elseif isnan(cfg.accretion.w_silicate_FeO_accreted)
        acc["w_silicate_FeO_accreted"] = _default_FeO(cfg.accretion.w_metal_iron_accreted)
    end
    return values
end

"""
    compare_restart_configs(cfg_saved::SimulationConfig, cfg_current::SimulationConfig)::Vector{String}

Compare configuration of saved checkpoint against restart configuration.
Differences in `[output]` (except `output.track_water_rock_ratio` and
`output.track_hydration_temperature`), `time.{n_steps, endtime, start_step, dxymax_air}` and
`solver.{seed, anderson_depth, plastic_stall_passes, joint_spread_starts, direct_solver, pardiso_nthreads, pardiso_max_refine, stokes_skip_*}` are allowed.
All other differences return as `\"section.field\"` strings. The metal shares by volume count only
in a run with metal ([`has_metal`](@ref)), and an accreted share that is not given counts as 0.10.
For a mix of iron and FeS, the comparison includes the defaults of both rocks.
"""
function compare_restart_configs(
    cfg_saved::SimulationConfig, cfg_current::SimulationConfig
)::Vector{String}
    compare_mix = has_rock_mix(cfg_saved) && has_rock_mix(cfg_current)
    d_saved = _restart_inputs(cfg_saved, compare_mix)
    d_curr = _restart_inputs(cfg_current, compare_mix)
    diffs = String[]

    all_secs = sort(collect(union(keys(d_saved), keys(d_curr))))
    for sec in all_secs
        s_saved = get(d_saved, sec, Dict{String,Any}())
        s_curr = get(d_curr, sec, Dict{String,Any}())
        all_flds = sort(collect(union(keys(s_saved), keys(s_curr))))
        for fld in all_flds
            if (
                    sec == "output" &&
                    !(fld in ("track_water_rock_ratio", "track_hydration_temperature"))
                ) ||
                (
                    sec == "time" &&
                    fld in ("n_steps", "endtime", "start_step", "dxymax_air")
                ) ||
                (
                    sec == "solver" && (
                        fld in (
                            "seed",
                            "anderson_depth",
                            "plastic_stall_passes",
                            "joint_spread_starts",
                            "direct_solver",
                            "pardiso_nthreads",
                            "pardiso_max_refine",
                        ) || startswith(fld, "stokes_skip_")
                    )
                )
                continue
            end
            val_saved = get(s_saved, fld, nothing)
            val_curr = get(s_curr, fld, nothing)
            if !isequal(val_saved, val_curr)
                push!(diffs, "$sec.$fld")
            end
        end
    end
    metal_in_use = has_metal(cfg_saved) || has_metal(cfg_current)
    accreted(cfg) = has_rock_mix(cfg) ? NaN : accreted_rock(cfg).share
    return filter(diffs) do d
        d == "coreformation.Xfe_bulk" && return metal_in_use
        d == "accretion.Xfe_bulk_accreted" || return true
        return metal_in_use && !isequal(accreted(cfg_saved), accreted(cfg_current))
    end
end

"""
Refuse to continue metal of iron with FeS as a metal share by volume, and the other way round.

$(SIGNATURES)

# Arguments
- `cfg_saved`, `cfg_current`: configurations of the checkpoint and of the restart
- `holds_metal`: whether the markers of the checkpoint have a metal share. They keep it when a
  restart takes the metal processes out of the configuration.

# Returns
- `nothing`

# Throws
- `CheckpointError`: if both runs have metal and only 1 of them is a mix ([`has_rock_mix`](@ref)),
  or if a run without metal would continue a mix, whose iron and FeS it does not know
"""
function _check_kind_of_metal(
    cfg_saved::SimulationConfig, cfg_current::SimulationConfig, holds_metal::Bool
)
    has_metal(cfg_saved) || holds_metal || return nothing
    has_metal(cfg_current) || has_rock_mix(cfg_saved) || return nothing
    has_rock_mix(cfg_saved) == has_rock_mix(cfg_current) && return nothing
    kind(cfg, metal) =
        if has_rock_mix(cfg)
            "iron with FeS ([rock_mix])"
        elseif metal
            "a share by volume"
        else
            "no metal"
        end
    advice = if !has_metal(cfg_current)
        "keep the metal process of the checkpoint to continue the run"
    elseif has_rock_mix(cfg_current)
        share = cfg_saved.coreformation.Xfe_bulk
        "set coreformation.Xfe_bulk$(isnan(share) ? "" : " = $share") to continue the run"
    else
        "leave coreformation.Xfe_bulk out to continue the run"
    end
    return throw(
        CheckpointError(
            "The metal of the rock cannot change its kind on restart, also not with " *
            "--force-restart-config: checkpoint has $(kind(cfg_saved, true)), " *
            "restart config has $(kind(cfg_current, has_metal(cfg_current))); $advice",
        ),
    )
end

"""
    save_state(output_dir::AbstractString, state::SimulationState, coords::GridCoordinates, cfg::SimulationConfig)

Serialize simulation state, grid coordinates, and configuration to a JLD2 checkpoint archive.
Emits checkpoint schema version 3, including `dt_reduced_by_maxDT` and `dt_post_step`.
"""
function save_state(
    output_dir::AbstractString,
    state::SimulationState,
    coords::GridCoordinates,
    cfg::SimulationConfig;
    dt_reduced_by_maxDT::Bool=false,
    dt_post_step::Union{Nothing,Real}=nothing,
)
    filepath = if endswith(output_dir, ".jld2")
        output_dir
    else
        joinpath(output_dir, "output_" * lpad(state.timestep, 5, "0") * ".jld2")
    end
    mkpath(dirname(filepath))

    grid_dict = Dict{String,Any}(
        string(fn) => getfield(state.grids, fn) for fn in fieldnames(GridArrays)
    )

    marker_dict = Dict{String,Any}()
    for fn in fieldnames(CoreGroup)
        marker_dict[string(fn)] = getfield(state.markers.core, fn)
    end
    for grp in values(state.markers.groups)
        for fn in fieldnames(typeof(grp))
            marker_dict[string(fn)] = getfield(grp, fn)
        end
    end

    coord_dict = Dict{String,Any}(
        string(fn) => getfield(coords, fn) for fn in fieldnames(GridCoordinates)
    )

    acc = state.accumulators

    jldopen(filepath, "w") do f
        f["schema_version"] = 3
        f["cfg"] = cfg
        f["coords"] = coords
        f["timestep"] = state.timestep
        f["dt"] = state.dt
        f["dt_reduced_by_maxDT"] = dt_reduced_by_maxDT
        f["dt_post_step"] = dt_post_step === nothing ? state.dt : Float64(dt_post_step)
        f["timesum"] = state.timesum
        f["marknum"] = length(state.markers)
        f["phim0"] = cfg.thermodynamics.phim0
        f["rng"] = copy(state.rng)
        f["transfers"] = state.transfers
        f["S_vent"] = state.grids.S_vent_grid
        f["accumulators"] = copy(state.accumulators)
        clean_timer = copy(state.timer)
        empty!(clean_timer.timer_stack)
        f["timer"] = clean_timer

        for fn in (
            :M_vent_total,
            :M_vent_H2O_total,
            :M_vent_C_total,
            :M_vent_N_total,
            :M_vent_S_total,
            :M_atm_total,
            :M_escaped_total,
            :P_amb,
            :rplanet,
            :rcore,
            :telescope_level,
            :M_accreted_total,
            :M_planet_val,
            :max_v_seg_prev,
            :stokes_skips_total,
        )
            f[string(fn)] = getfield(acc, fn)
        end
        f["planet_xcenter"] = acc.xcenter
        f["planet_ycenter"] = acc.ycenter
        acc.M_atm_species !== nothing && (f["M_atm_species"] = acc.M_atm_species)
        acc.M_escaped_species !== nothing &&
            (f["M_escaped_species"] = acc.M_escaped_species)
        acc.core_budgets !== nothing && (f["core_budgets"] = acc.core_budgets)
        acc.regional_mineral_modes !== nothing &&
            (f["regional_mineral_modes"] = acc.regional_mineral_modes)

        for (k, v) in grid_dict
            f[k] = v
        end
        for (k, v) in marker_dict
            f[k] = v
        end
        for (k, v) in coord_dict
            f[k] = v
        end

        if state.atm !== nothing
            f["atm_state"] = state.atm
            for fn in (
                :elem,
                :species,
                :escaped,
                :dO_buffer,
                :log10_fO2,
                :M_atm,
                :M_escaped,
                :P_surf,
                :T_surf_eq,
                :tau_LW,
                :M_env_bound,
                :F_net_rad,
                :h_rad_eff,
                :m_graphite,
            )
                f["atm_" * string(fn)] = getfield(state.atm, fn)
            end
        end
    end

    return filepath
end

"""
Read the metal on each marker and recover absent fields from its rock where possible.

$(SIGNATURES)

# Arguments
- `data`: checkpoint arrays by field name
- `core`: marker positions and material types
- `cfg`: simulation configuration for the restart

# Returns
- Metal properties with the volume fraction of metal and sulfur in ppm by mass.

# Raises
- `CheckpointError` if the rock type alone cannot determine a required iron inventory.
"""
function _restore_metal_group(data, core::CoreGroup, cfg::SimulationConfig)
    marknum = length(core.xm)
    metal_vals = Any[]
    rocks = map(material -> start_rock(cfg, material), (1, 2))
    for k in fieldnames(MetalGroup)
        sk = string(k)
        v = get(data, sk, nothing)
        if v !== nothing
            push!(metal_vals, v)
        elseif k === :w_Fe_silicate0_m
            needs_initial_iron = if cfg.redox.active
                !haskey(data, "nFe0_m") || !haskey(data, "Xfe_bulk")
            else
                cfg.thermodynamics.hr_fe
            end
            if has_rock_mix(cfg) &&
                needs_initial_iron &&
                cfg.accretion.active &&
                rocks[1].w_FeO_silicate != accreted_rock(cfg).w_FeO_silicate
                throw(CheckpointError("Missing silicate iron of the accreted rock"))
            end
            push!(
                metal_vals,
                [t < 3 ? rocks[t].w_FeO_silicate * M_Fe / M_FeO : 0.0 for t in core.tm],
            )
        elseif k === :Xfe_bulk
            any(>(0.0), core.v_metal_m) && throw(
                CheckpointError(
                    "Checkpoint holds the metal volume of its markers but not their metal share 'Xfe_bulk'",
                ),
            )
            push!(metal_vals, [t < 3 ? rocks[t].share : 0.0 for t in core.tm])
        elseif k === :Xfe_S_m && !haskey(data, "Xfe_bulk")
            push!(metal_vals, [t < 3 ? 1.0e6 * rocks[t].w_S : 0.0 for t in core.tm])
        elseif k === :Xfe_S_m && has_rock_mix(cfg)
            throw(CheckpointError("Missing sulfur of the saved metal in the rock mix"))
        else
            push!(metal_vals, zeros(Float64, marknum))
        end
    end
    return MetalGroup(metal_vals...)
end

"""
Keep the saved iron inventory or initialise it from each marker when a restart adds
metal or activates redox chemistry.

$(SIGNATURES)

# Arguments
- `markers`: marker arrays with the restored metal and silicate
- `data`: checkpoint arrays by field name
- `cfg`: simulation configuration for the restart

# Returns
- `nothing`. A new redox state sets Fe(0), Fe(II) and Fe(III) [mol/kg] and the oxygen offset.

# Raises
- `CheckpointError` when only part of the iron inventory is present.
"""
function _restore_mix_iron!(markers, data, cfg::SimulationConfig)
    n = count(k -> haskey(data, k), ("nFe0_m", "nFe2_m", "nFe3_m"))
    n in (0, 3) || throw(CheckpointError("Incomplete iron inventory of the rock mix"))
    cfg.redox.active || return nothing
    n == 3 && haskey(data, "Xfe_bulk") && return nothing
    @warn "Restart sets the redox inventory of iron from the metal and silicate of each marker"
    _init_fresh_redox_markers!(
        markers, cfg; w_Fe_silicate_m=markers.groups.metal.w_Fe_silicate0_m
    )
    return nothing
end

"""
    restore_checkpoint_markers(data, core::CoreGroup, effective_cfg::SimulationConfig)

Restore optional marker groups from checkpoint data and validate array lengths.

# Parameters
- `data`: Checkpoint archive dictionary or group mapping.
- `core`: Core marker group.
- `effective_cfg`: Simulation configuration.

# Returns
- `MarkerArrays`: Restored marker arrays with validated array lengths.

# Raises
- `CheckpointError`: If any marker vector length does not match `marknum`, if the markers hold
  metal but no share of it (`Xfe_bulk`), if the rock mix lacks its sulfur or part of its
  iron inventory, or if `porosity.model = :henke2012` and an array of `PorosityGroup` is missing.
"""
function restore_checkpoint_markers(data, core::CoreGroup, effective_cfg::SimulationConfig)
    group_pairs = Pair{Symbol,Any}[]
    marknum = length(core.xm)
    if length(core.tm) != marknum
        throw(
            CheckpointError(
                "Checkpoint marker core array 'tm' length $(length(core.tm)) does not match 'xm' length $(marknum)",
            ),
        )
    end

    if has_metal(effective_cfg) || haskey(data, "Xfem")
        push!(group_pairs, :metal => _restore_metal_group(data, core, effective_cfg))
    end

    if effective_cfg.volatiles.active ||
        effective_cfg.magma_degassing.active ||
        effective_cfg.magma_transport.active ||
        haskey(data, "XH2Om")
        vol_vals = Any[]
        for k in fieldnames(VolatilesGroup)
            sk = string(k)
            v = get(data, sk, nothing)
            push!(vol_vals, v !== nothing ? v : zeros(Float64, marknum))
        end
        push!(group_pairs, :volatiles => VolatilesGroup(vol_vals...))
    end

    if effective_cfg.redox.active || haskey(data, "nFe0_m")
        redox_vals = Any[]
        for k in fieldnames(RedoxGroup)
            sk = string(k)
            v = get(data, sk, nothing)
            push!(redox_vals, v !== nothing ? v : zeros(Float64, marknum))
        end
        push!(group_pairs, :redox => RedoxGroup(redox_vals...))
    end

    if haskey(data, "X_ice_H2O_m") ||
        effective_cfg.volatile_mixture.active ||
        effective_cfg.refractory.active
        hcnspo_vals = Any[]
        for k in fieldnames(HcnspoGroup)
            sk = string(k)
            v = get(data, sk, nothing)
            push!(hcnspo_vals, v !== nothing ? v : zeros(Float64, marknum))
        end
        push!(group_pairs, :hcnspo => HcnspoGroup(hcnspo_vals...))
    end

    if effective_cfg.phase_tracking.active || haskey(data, "Xmin_troilite_m")
        phase_vals = Any[]
        for k in fieldnames(PhaseGroup)
            sk = string(k)
            v = get(data, sk, nothing)
            push!(phase_vals, v !== nothing ? v : zeros(Float64, marknum))
        end
        push!(group_pairs, :phase => PhaseGroup(phase_vals...))
    end

    if effective_cfg.accretion.active || haskey(data, "t_accreted")
        v = get(data, "t_accreted", nothing)
        t_acc = v !== nothing ? v : zeros(Float64, marknum)
        push!(group_pairs, :accretion => AccretionGroup(t_acc))
    end

    _push_restored_porosity!(group_pairs, data, effective_cfg, marknum)
    _push_restored_hydrothermal!(group_pairs, data, effective_cfg, marknum)
    _push_restored_water_rock!(group_pairs, data, effective_cfg, marknum)
    _push_restored_hydration_history!(group_pairs, data, effective_cfg, core)

    markers = MarkerArrays(core, NamedTuple(group_pairs))

    for fn in fieldnames(CoreGroup)
        arr = getfield(markers.core, fn)
        if length(arr) != marknum
            throw(
                CheckpointError(
                    "Core marker array :$fn length $(length(arr)) does not match marknum $marknum",
                ),
            )
        end
    end
    for (gname, grp) in pairs(markers.groups)
        for fn in fieldnames(typeof(grp))
            arr = getfield(grp, fn)
            if length(arr) != marknum
                throw(
                    CheckpointError(
                        "Marker group :$gname array :$fn length $(length(arr)) does not match marknum $marknum",
                    ),
                )
            end
        end
    end

    has_rock_mix(effective_cfg) && _restore_mix_iron!(markers, data, effective_cfg)
    return markers
end

"""
    _push_restored_porosity!(group_pairs, data, effective_cfg, marknum)

Append `:porosity` marker group to `group_pairs` during checkpoint load when `porosity.model === :henke2012`.

# Arguments
- `group_pairs`: Vector of `Symbol => Any` group pairs, updated in place.
- `data`: Deserialized checkpoint dictionary.
- `effective_cfg`: Effective `SimulationConfig` for the restored simulation.
- `marknum`: Expected marker vector length (`Integer`).

# Returns
- `nothing`

# Throws
- `CheckpointError`: If a required dry porosity array is missing or has invalid type/length.
"""
function _push_restored_porosity!(
    group_pairs::Vector{Pair{Symbol,Any}},
    data::AbstractDict,
    effective_cfg::SimulationConfig,
    marknum::Integer,
)
    if effective_cfg.porosity.model === :henke2012
        for k in fieldnames(PorosityGroup)
            haskey(data, string(k)) || throw(
                CheckpointError(
                    "Checkpoint has no dry porosity array $k for porosity.model = henke2012",
                ),
            )
            v = data[string(k)]
            (v isa AbstractVector{<:Real} && length(v) == marknum) || throw(
                CheckpointError(
                    "Checkpoint dry porosity array $k must be a real vector of length $marknum",
                ),
            )
        end
        pvals = [data[string(k)] for k in fieldnames(PorosityGroup)]
        push!(group_pairs, :porosity => PorosityGroup(pvals...))
    end
    return nothing
end

"""
    _push_restored_hydrothermal!(group_pairs, data, effective_cfg, marknum)

Append `:hydrothermal` marker group to `group_pairs` during checkpoint load when `hydrothermal.active = true`.

# Arguments
- `group_pairs`: Vector of `Symbol => Any` group pairs, updated in place.
- `data`: Deserialized checkpoint dictionary.
- `effective_cfg`: Effective `SimulationConfig` for the restored simulation.
- `marknum`: Expected marker vector length (`Integer`).

# Returns
- `nothing`

# Throws
- `CheckpointError`: If `k_hydro_m` has invalid type or length.
"""
function _push_restored_hydrothermal!(
    group_pairs::Vector{Pair{Symbol,Any}},
    data::AbstractDict,
    effective_cfg::SimulationConfig,
    marknum::Integer,
)
    if effective_cfg.hydrothermal.active
        v_kh = get(data, "k_hydro_m", nothing)
        k_hm = if v_kh !== nothing
            (v_kh isa AbstractVector{<:Real} && length(v_kh) == marknum) || throw(
                CheckpointError(
                    "Checkpoint hydrothermal array k_hydro_m must be a real vector of length $marknum",
                ),
            )
            Float64.(v_kh)
        else
            @warn "Checkpoint lacks k_hydro_m for hydrothermal.active = true; initializing relaxation memory to 0"
            zeros(Float64, marknum)
        end
        push!(group_pairs, :hydrothermal => HydrothermalGroup(k_hm))
    end
    return nothing
end

"""
    _push_restored_water_rock!(group_pairs, data, effective_cfg, marknum)

Append `:water_rock` marker group to `group_pairs` during checkpoint load when
`output.track_water_rock_ratio = true`.

# Arguments
- `group_pairs`: Vector of `Symbol => Any` group pairs, updated in place.
- `data`: Deserialized checkpoint dictionary.
- `effective_cfg`: Effective `SimulationConfig` for the restored simulation.
- `marknum`: Expected marker vector length (`Integer`).

# Returns
- `nothing`

# Throws
- `CheckpointError`: If `WR_flux_m` has invalid type or length.
"""
function _push_restored_water_rock!(
    group_pairs::Vector{Pair{Symbol,Any}},
    data::AbstractDict,
    effective_cfg::SimulationConfig,
    marknum::Integer,
)
    if effective_cfg.output.track_water_rock_ratio
        v_wr = get(data, "WR_flux_m", nothing)
        wr_vec = if v_wr !== nothing
            (
                v_wr isa AbstractVector{<:Real} &&
                length(v_wr) == marknum &&
                all(x -> isfinite(x) && x >= 0.0, v_wr)
            ) || throw(
                CheckpointError(
                    "Checkpoint water-rock array WR_flux_m must be a finite non-negative real vector of length $marknum",
                ),
            )
            Float64.(v_wr)
        else
            @warn "Checkpoint lacks WR_flux_m for output.track_water_rock_ratio = true; initializing WR_flux_m to 0"
            zeros(Float64, marknum)
        end
        push!(group_pairs, :water_rock => WaterRockGroup(wr_vec))
    end
    return nothing
end

"""
Append the `:hydration_history` marker group when `output.track_hydration_temperature` is on.

$(SIGNATURES)

# Arguments
- `group_pairs`: vector of `Symbol => Any` group pairs, updated in place
- `data`: checkpoint dictionary. Without the history arrays, each rock marker starts
  its history at its restart temperature.
- `effective_cfg`: configuration of the restored simulation
- `core`: restored marker types and temperatures [K]

# Returns
- `nothing`

# Throws
- `CheckpointError`: if only a part of the arrays is there, or if an array has another length,
  or a negative or non-finite value
"""
function _push_restored_hydration_history!(
    group_pairs::Vector{Pair{Symbol,Any}},
    data::AbstractDict,
    effective_cfg::SimulationConfig,
    core::CoreGroup,
)
    effective_cfg.output.track_hydration_temperature || return nothing
    marknum = length(core.tm)
    names = fieldnames(HydrationHistoryGroup)
    if !any(fn -> haskey(data, string(fn)), names)
        @warn "No hydration history in checkpoint. Peaks start at the restart temperatures."
        length(core.tkm) == marknum ||
            throw(CheckpointError("Temperature and marker counts differ at restart"))
        history = HydrationHistoryGroup(map(_ -> zeros(Float64, marknum), names)...)
        for m in eachindex(core.tm)
            _start_hydration_history!(history, core, m)
        end
        push!(group_pairs, :hydration_history => history)
        return nothing
    end
    arrays = map(names) do fn
        v = get(data, string(fn), nothing)
        ok = v isa AbstractVector{<:Real} && length(v) == marknum
        ok && all(x -> isfinite(x) && x >= 0.0, v) || throw(
            CheckpointError(
                "Checkpoint array $fn must be a finite non-negative vector of length $marknum",
            ),
        )
        return Float64.(v)
    end
    push!(group_pairs, :hydration_history => HydrationHistoryGroup(arrays...))
    return nothing
end

"""
    _missing_s33_array(path, name, like, cfg)

Return zeros shaped like `like` for an out-of-plane stress array that a checkpoint lacks.

# Arguments
- `path`: checkpoint file path, used in the error message
- `name`: name of the missing array (`S33`, `S330`, `DS33` or `s33m`)
- `like`: array whose size the zeros copy (`SXX` at P nodes or `xm` for markers)
- `cfg`: effective `SimulationConfig`; `cfg.geometry.spherical_flow` selects the behaviour

# Returns
- `Array{Float64}`: zeros with `size(like)`

# Throws
- `CheckpointError`: if `cfg.geometry.spherical_flow` is true, since the stress history cannot be rebuilt
"""
function _missing_s33_array(path, name, like, cfg::SimulationConfig)
    cfg.geometry.spherical_flow && throw(
        CheckpointError(
            "Checkpoint '$path' has no S33 stress history ('$name' is missing), " *
            "which geometry.spherical_flow = true requires",
        ),
    )
    return zeros(Float64, size(like))
end

"""
    _restore_core_markers(path, data, cfg) -> CoreGroup

Read the core marker arrays of a checkpoint. A file without `n_rock_m` gives 0 for each amount
of rock, which `fill_rock_amounts!` replaces by the amount at the present porosity. A file of
schema version 2 has no `v_metal_m`: rock without metal gets 0, and rock with metal is an error,
because such a file counts the metal as a part of the silicate.

# Arguments
- `path`: checkpoint file path, used in the error message
- `data`: checkpoint dictionary
- `cfg`: effective `SimulationConfig`

# Returns
- `CoreGroup`

# Throws
- `CheckpointError`: if another core array is missing, or if a file of schema version 2 holds
  rock with metal
"""
function _restore_core_markers(path, data, cfg::SimulationConfig)
    arrays = map(fieldnames(CoreGroup)) do fn
        name = string(fn)
        haskey(data, name) && return data[name]
        fn === :s33m && return _missing_s33_array(path, name, data["xm"], cfg)
        fn === :n_rock_m &&
            get(data, "schema_version", 0) < 3 &&
            return zeros(length(data["xm"]))
        fn === :v_metal_m &&
            get(data, "schema_version", 0) < 3 &&
            return _missing_metal_volume(path, data)
        return throw(
            CheckpointError("Missing required core marker array in checkpoint: '$name'")
        )
    end
    return CoreGroup(arrays...)
end

"""
Give rock without metal the metal share of a forced restart that switches metal on.

$(SIGNATURES)

Each marker keeps the volume of its solid, its porosity and its hydrated fraction. The metal takes
the place of a part of the silicate with its bound water, so the water sums start again.

# Arguments
- `core`: core marker arrays of the file; `n_rock_m` and `v_metal_m` change in place
- `accumulators`: sums of the run; `water_budget` changes in place
- `Xfe_bulk`: new volume of metal over the volume of metal and dry silicate [-]

# Returns
- `nothing`

# Throws
- `DomainError`: if a metal share is not in [0, 1]
"""
function _add_metal_to_rock!(
    core::CoreGroup, accumulators::SimulationAccumulators, Xfe_bulk::AbstractVector{Float64}
)::Nothing
    @inbounds for m in eachindex(core.tm)
        core.tm[m] < 3 || continue
        a_metal = metal_molar_volume(Xfe_bulk[m])
        X = core.XWsolidm[m]
        solid = solid_rock_volume(core.n_rock_m[m], X, core.v_metal_m[m])
        n = solid / solid_rock_volume(1.0, X, a_metal)
        core.n_rock_m[m], core.v_metal_m[m] = n, n * a_metal
    end
    accumulators.water_budget = zero_water_budget()
    return nothing
end

"""
Metal volumes of a checkpoint of schema version 2, which does not hold them: 0 for each marker.

$(SIGNATURES)

# Arguments
- `path`: checkpoint file path, used in the error message
- `data`: checkpoint dictionary

# Returns
- `Vector{Float64}`: zeros, 1 for each marker

# Throws
- `CheckpointError`: if a rock marker of the file holds metal
"""
function _missing_metal_volume(path, data)::Vector{Float64}
    Xfe_bulk = get(data, "Xfe_bulk", nothing)
    if Xfe_bulk !== nothing &&
        any(m -> data["tm"][m] < 3 && Xfe_bulk[m] > 0.0, eachindex(Xfe_bulk))
        throw(
            CheckpointError(
                "The checkpoint '$path' has schema version $(data["schema_version"]) and holds " *
                "rock with metal. This version of Erebus keeps the metal volume of each marker " *
                "(schema version 3), which the file does not have. Start the run again.",
            ),
        )
    end
    return zeros(length(data["xm"]))
end

"""
Restore `AtmosphereState` from a checkpoint dictionary, falling back to `atm_*` flat keys when `atm_state` is absent or reconstructed.

$(SIGNATURES)

# Arguments
- `data`: Deserialized checkpoint dictionary.

# Returns
- `Union{Nothing,AtmosphereState}`: Restored `AtmosphereState` or `nothing`.
"""
function _restore_atmosphere_state(data)
    if haskey(data, "atm_state") && data["atm_state"] isa AtmosphereState
        return copy(data["atm_state"])
    elseif haskey(data, "atm_M_atm") || haskey(data, "atm_elem")
        el = get(data, "atm_elem", ElementInventory())
        sp = get(data, "atm_species", SpeciesInventory())
        esc = get(data, "atm_escaped", ElementInventory())
        return AtmosphereState(;
            elem=el isa ElementInventory ? el : ElementInventory(),
            species=sp isa SpeciesInventory ? sp : SpeciesInventory(),
            escaped=esc isa ElementInventory ? esc : ElementInventory(),
            dO_buffer=Float64(get(data, "atm_dO_buffer", 0.0)),
            log10_fO2=Float64(get(data, "atm_log10_fO2", -40.0)),
            P_surf=Float64(get(data, "atm_P_surf", 0.0)),
            T_surf_eq=Float64(get(data, "atm_T_surf_eq", 0.0)),
            tau_LW=Float64(get(data, "atm_tau_LW", 0.0)),
            M_env_bound=Float64(get(data, "atm_M_env_bound", 0.0)),
            F_net_rad=Float64(get(data, "atm_F_net_rad", 0.0)),
            h_rad_eff=Float64(get(data, "atm_h_rad_eff", 0.0)),
            M_atm=get(data, "atm_M_atm", nothing),
            M_escaped=get(data, "atm_M_escaped", nothing),
            m_graphite=Float64(get(data, "atm_m_graphite", 0.0)),
        )
    end
    return nothing
end

"""
Return the fixed-temperature mask of a restored state.

$(SIGNATURES)

The interpolation step rebuilds the mask each step, so the restored mask is a zero array
with `thermodynamics.surface_temperature = :fixed` and `nothing` otherwise, whatever the
file holds.

# Arguments
- `cfg`: configuration of the restored run
- `data`: checkpoint dictionary; its `"tk1"` entry gives the P grid size

# Returns
- `Union{Nothing,Matrix{Bool}}`

# Throws
- `KeyError`: if `data` has no `"tk1"` entry and the mask is needed
"""
function _restored_fixed_tk(cfg::SimulationConfig, data)
    cfg.thermodynamics.surface_temperature === :fixed || return nothing
    return zeros(Bool, size(data["tk1"]))
end

"""
Check whether a deserialized checkpoint `cfg` contains an active `metal_partition` section
whose struct layout predates `MetalPartitionConfig`.

# Arguments
- `raw_cfg`: Deserialized `"cfg"` entry from a JLD2 checkpoint archive.
- `target_cfg`: Optional restart `SimulationConfig`.

# Returns
- `Bool`: `true` if `raw_cfg` has a reconstructed `metal_partition` section and partitioning is active.
"""
function _has_reconstructed_active_metal_partition(
    raw_cfg, target_cfg::Union{Nothing,SimulationConfig}
)::Bool
    raw_cfg isa SimulationConfig && return false
    props = propertynames(raw_cfg)
    :metal_partition in props || return false
    raw_mp = getproperty(raw_cfg, :metal_partition)
    raw_mp isa MetalPartitionConfig && return false
    mp_props = propertynames(raw_mp)
    saved_active = (:active in mp_props) ? Bool(getproperty(raw_mp, :active)) : false
    target_active = target_cfg !== nothing && target_cfg.metal_partition.active
    return saved_active || target_active
end

"""
Upgrade a JLD2-reconstructed `SimulationConfig` object to the current struct layout.

# Arguments
- `raw_cfg`: Deserialized `"cfg"` entry from a JLD2 checkpoint archive.

# Returns
- `SimulationConfig` when `raw_cfg` is a valid or reconstructible configuration, or `nothing`.
"""
function _upgrade_reconstructed_config(raw_cfg)
    raw_cfg isa SimulationConfig && return raw_cfg
    props = propertynames(raw_cfg)
    all(k -> k in props, (:grid, :geometry, :time)) || return nothing

    def = SimulationConfig()
    sec_pairs = Pair{Symbol,Any}[]
    for sec_name in fieldnames(SimulationConfig)
        def_sec = getfield(def, sec_name)
        SecType = typeof(def_sec)
        if sec_name in props
            raw_sec = getproperty(raw_cfg, sec_name)
            if raw_sec isa SecType
                push!(sec_pairs, sec_name => raw_sec)
            else
                sec_props = propertynames(raw_sec)
                kw_pairs = Pair{Symbol,Any}[]
                mp_active =
                    sec_name === :metal_partition &&
                    (:active in sec_props) &&
                    Bool(getproperty(raw_sec, :active))
                for fn in fieldnames(SecType)
                    if fn in sec_props
                        val = getproperty(raw_sec, fn)
                        if sec_name === :metal_partition
                            if fn === :model_carbon && val in (:grewal2019, :fischer2020)
                                @warn "Checkpoint metal_partition.model_carbon=:$val mapped to :li2016"
                                val = :li2016
                            elseif fn === :model_nitrogen && val === :grewal2019
                                @warn "Checkpoint metal_partition.model_nitrogen=:grewal2019 mapped to :shi2022"
                                val = :shi2022
                            elseif mp_active && fn === :model_hydrogen && val === :clesi2018
                                @warn "Checkpoint metal_partition.model_hydrogen=:clesi2018 now evaluates calibrated Clesi et al. (2018) equations"
                            elseif mp_active &&
                                fn === :model_sulfur &&
                                val === :boujibar2014
                                @warn "Checkpoint metal_partition.model_sulfur=:boujibar2014 now evaluates calibrated Boujibar et al. (2014) equations"
                            end
                        end
                        push!(kw_pairs, fn => val)
                    elseif sec_name === :metal_partition && fn === :dynamic_saturation_caps
                        # Preserve fixed saturation caps when loading checkpoints saved without dynamic_saturation_caps
                        push!(kw_pairs, :dynamic_saturation_caps => false)
                    end
                end
                push!(sec_pairs, sec_name => SecType(; kw_pairs...))
            end
        else
            push!(sec_pairs, sec_name => def_sec)
        end
    end
    return SimulationConfig(; sec_pairs...)
end

"""
    _restore_transfer_log(data::AbstractDict, mode::Symbol) -> Vector{TransferRecord}

Restore checkpoint transfer records according to the effective `transfer_log_mode`.

# Arguments
- `data::AbstractDict`: Deserialized JLD2 checkpoint dictionary.
- `mode::Symbol`: Effective `output.transfer_log_mode` (`:summary`, `:full`, or `:none`).

# Returns
- `Vector{TransferRecord}`: Restored (and compacted or cleared) transfer log vector.
"""
function _restore_transfer_log(data::AbstractDict, mode::Symbol)::Vector{TransferRecord}
    raw_transfers = haskey(data, "transfers") ? data["transfers"] : TransferRecord[]
    if mode === :none
        return TransferRecord[]
    elseif mode === :summary
        return _append_transfer_records!(TransferRecord[], raw_transfers, :summary)
    end
    return copy(raw_transfers)
end

"""
    load_simulation_state(path::AbstractString; force_restart_config::Bool=false, current_cfg::Union{Nothing,SimulationConfig}=nothing)

Load simulation state, coordinates, and saved configuration from a checkpoint archive of
schema version 2 or 3.
Returns `(state::SimulationState, coords::GridCoordinates, cfg_saved::SimulationConfig)`.

`force_restart_config = true` allows a restart configuration that differs from the
saved one, except in `grid.*`, `geometry.*`, `porosity.model` and the kind of metal (iron with FeS,
or a share by volume).

# Throws
- `CheckpointError` on missing file, `schema_version < 2`, rock with metal in a file of version 2,
  missing keys, or configuration mismatch; a different `grid.*`, `geometry.*` or `porosity.model` also with
  `force_restart_config = true`.
- `ArgumentError` if the `[porosity]` section of the effective configuration is invalid.
"""
function load_simulation_state(
    path::AbstractString;
    force_restart_config::Bool=false,
    current_cfg::Union{Nothing,SimulationConfig}=nothing,
    cfg::Union{Nothing,SimulationConfig}=nothing,
)
    target_cfg = cfg !== nothing ? cfg : current_cfg
    isfile(path) || throw(CheckpointError("Checkpoint file does not exist: $path"))

    data = try
        JLD2.load(path)
    catch err
        throw(CheckpointError("Failed to open checkpoint archive '$path': $err"))
    end

    schema_ver = get(data, "schema_version", 0)
    schema_ver < 2 && throw(
        CheckpointError(
            "Unsupported checkpoint schema version: got $schema_ver, expected >= 2"
        ),
    )

    for req in ("cfg", "timestep", "dt", "timesum", "rng", "transfers")
        haskey(data, req) ||
            throw(CheckpointError("Missing required checkpoint key: '$req'"))
    end

    cfg_saved = _upgrade_reconstructed_config(data["cfg"])
    cfg_saved isa SimulationConfig ||
        throw(CheckpointError("Invalid 'cfg' payload in checkpoint archive"))

    if target_cfg !== nothing
        diffs = compare_restart_configs(cfg_saved, target_cfg)
        if _has_reconstructed_active_metal_partition(data["cfg"], target_cfg) &&
            !("metal_partition.schema" in diffs)
            push!(diffs, "metal_partition.schema")
        end
        if !isempty(diffs)
            # Grid geometry and dimension mismatches cannot be overridden (unsupported regridding)
            grid_diffs = filter(
                d -> startswith(d, "grid.") || startswith(d, "geometry."), diffs
            )
            if !isempty(grid_diffs)
                fh = if "geometry.spherical_flow" in grid_diffs
                    " Set geometry.spherical_flow = false if saved false."
                else
                    ""
                end
                throw(
                    CheckpointError(
                        "Unsupported grid geometry override: $(join(grid_diffs, ", ")). " *
                        "Grid dimensions and geometry cannot be changed on restart; a 2-D disk " *
                        "needs geometry.spherical_metric = false and geometry.gravity_mode = \"poisson2d\"." *
                        fh,
                    ),
                )
            end
            # The dry porosity group exists only with henke2012: no restart adds or drops it
            if "porosity.model" in diffs
                throw(
                    CheckpointError(
                        "porosity.model cannot change on restart, also not with " *
                        "--force-restart-config: checkpoint has :$(cfg_saved.porosity.model), " *
                        "restart config has :$(target_cfg.porosity.model)",
                    ),
                )
            end
            _check_kind_of_metal(cfg_saved, target_cfg, haskey(data, "Xfe_bulk"))
            if !force_restart_config
                throw(
                    CheckpointError(
                        "Configuration mismatch between checkpoint and restart config: " *
                        join(diffs, ", ") *
                        ". Pass --force-restart-config to override.",
                    ),
                )
            else
                for d in diffs
                    @warn "Restart configuration override: $d"
                end
            end
        end
    end

    effective_cfg = target_cfg !== nothing ? target_cfg : cfg_saved
    _validate_porosity_config(effective_cfg)

    coords = if haskey(data, "coords") && data["coords"] isa GridCoordinates
        data["coords"]
    else
        GridCoordinates(effective_cfg.grid)
    end

    grid_vals = Any[]
    for fn in fieldnames(GridArrays)
        sfn = string(fn)
        if fn === :fixed_tk
            push!(grid_vals, _restored_fixed_tk(effective_cfg, data))
        elseif !haskey(data, sfn)
            if fn === :Q_metric
                push!(grid_vals, nothing)
            elseif fn in (:S33, :S330, :DS33)
                push!(grid_vals, _missing_s33_array(path, sfn, data["SXX"], effective_cfg))
            elseif fn === :Q_fluid_grid
                # Every thermal solve rebuilds this array, so an older file can leave it out.
                push!(grid_vals, zeros(size(data["tk1"])))
            else
                throw(CheckpointError("Missing required grid array in checkpoint: '$sfn'"))
            end
        else
            push!(grid_vals, data[sfn])
        end
    end
    grids = GridArrays(grid_vals...)

    core = _restore_core_markers(path, data, effective_cfg)

    markers = restore_checkpoint_markers(data, core, effective_cfg)

    accumulators =
        if haskey(data, "accumulators") && data["accumulators"] isa SimulationAccumulators
            copy(data["accumulators"])
        else
            SimulationAccumulators(
                Float64(get(data, "M_vent_total", 0.0)),
                Float64(get(data, "M_vent_H2O_total", 0.0)),
                Float64(get(data, "M_vent_C_total", 0.0)),
                Float64(get(data, "M_vent_N_total", 0.0)),
                Float64(get(data, "M_vent_S_total", 0.0)),
                Float64(get(data, "M_atm_total", 0.0)),
                Float64(get(data, "M_escaped_total", 0.0)),
                Float64(get(data, "P_amb", 10.0)),
                Float64(get(data, "rplanet", 50000.0)),
                Float64(get(data, "rcore", 0.0)),
                Int(get(data, "telescope_level", 0)),
                Float64(get(data, "M_accreted_total", 0.0)),
                Float64(get(data, "M_planet_val", 0.0)),
                Float64(get(data, "planet_xcenter", get(data, "xcenter", coords.xcenter))),
                Float64(get(data, "planet_ycenter", get(data, "ycenter", coords.ycenter))),
                Float64(get(data, "max_v_seg_prev", 0.0)),
                get(data, "M_atm_species", nothing),
                get(data, "M_escaped_species", nothing),
                get(data, "core_budgets", nothing),
                get(data, "regional_mineral_modes", nothing),
                zero_fixed_surface_counts(),
                Int(get(data, "stokes_skips_total", 0)),
                zero_water_budget(),
            )
        end
    haskey(data, "n_rock_m") || fill_rock_amounts!(
        core,
        coords;
        spherical_flow=effective_cfg.geometry.spherical_flow,
        xcenter=accumulators.xcenter,
        ycenter=accumulators.ycenter,
    )
    x_metal = marker_metal_share(markers)
    if x_metal !== nothing && !haskey(data, "Xfe_bulk") && any(>(0.0), x_metal)
        _add_metal_to_rock!(core, accumulators, x_metal)
    end

    atm = _restore_atmosphere_state(data)

    transfers = _restore_transfer_log(data, effective_cfg.output.transfer_log_mode)
    rng = if target_cfg !== nothing && target_cfg.solver.seed != cfg_saved.solver.seed
        @info "Restart: overriding RNG with solver.seed = $(target_cfg.solver.seed)"
        Random.MersenneTwister(target_cfg.solver.seed)
    else
        data["rng"]
    end
    timer = if haskey(data, "timer") && data["timer"] isa TimerOutput
        t = copy(data["timer"])
        empty!(t.timer_stack)
        t
    else
        TimerOutput()
    end
    timestep = Int(data["timestep"])
    dt = Float64(data["dt"])
    timesum = Float64(data["timesum"])

    state = SimulationState(
        grids, markers, accumulators, transfers, atm, rng, timer, timestep, dt, timesum
    )

    return (state, coords, effective_cfg)
end

"""
Load post-step `dt_reduced_by_maxDT` flag and post-step `dt` from a checkpoint archive when restarting.

$(SIGNATURES)

# Arguments
- `restart_from`: Checkpoint archive path (`""` on fresh runs).
- `fallback_dt`: Default `state.dt` [s] when checkpoint lacks `dt_post_step`.

# Returns
- `Tuple{Bool,Float64}`: `(dt_reduced_by_maxDT, dt_post_step)`.
"""
function _load_restart_dt_state(
    restart_from::AbstractString, fallback_dt::Float64
)::Tuple{Bool,Float64}
    isempty(restart_from) && return (false, fallback_dt)
    return jldopen(restart_from, "r") do f
        red = haskey(f, "dt_reduced_by_maxDT") ? Bool(f["dt_reduced_by_maxDT"]) : false
        dt_p = if red && haskey(f, "dt_post_step")
            Float64(f["dt_post_step"])
        else
            fallback_dt
        end
        return (red, dt_p)
    end
end
