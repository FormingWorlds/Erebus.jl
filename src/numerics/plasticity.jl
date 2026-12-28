"""
Exception thrown when plastic iterations fail to converge within `max_plastic_iterations`
after exceeding the maximum allowable timestep reductions (`max_dt_reductions`).

$(FIELDS)
"""
struct PlasticConvergenceError <: Exception
    step::Int
    residual::Float64
    dt::Float64
    msg::String
end

function PlasticConvergenceError(
    step::Int,
    residual::Float64,
    dt::Float64;
    msg::String="Plastic iterations failed to converge",
)
    return PlasticConvergenceError(step, residual, dt, msg)
end

function Base.showerror(io::IO, e::PlasticConvergenceError)
    return print(
        io,
        "PlasticConvergenceError: ",
        e.msg,
        " at step ",
        e.step,
        " (residual: ",
        e.residual,
        ", dt: ",
        e.dt,
        " s)",
    )
end

"""
Compute viscosities, stresses, and density gradients
for hydromechanical solver.

$(SIGNATURES)

# Details

## In

    - ETA: viscoplastic viscosity at basic nodes
    - ETAP: viscosity at P nodes
    - GGG: shear modulus at basic nodes
    - GGGP: shear modulus at P nodes
    - SXY0: σ₀xy XY stress at basic nodes
    - SXX0:σ₀xy XY stress at basic nodes
    - RHOX: density at Vx nodes
    - RHOY: density at Vy nodes
    - dt: time step

## Out 

    - ETAcomp: computational viscosity at basic nodes
    - ETAPcomp: computational viscosity at P nodes
    - SXYcomp: previous XY stresses at basic nodes
    - SXXcomp: previous XX stresses at P nodes
    - SYYcomp: previous YY stresses at P nodes
    - dRHOXdx: density gradient at Vx nodes in x direction
    - dRHOXdy: density gradient at Vx nodes in y direction
    - dRHOYdx: density gradient at Vy nodes in x direction
    - dRHOYdy: density gradient at Vy nodes in y direction

# Returns

    - nothing
"""
function get_viscosities_stresses_density_gradients!(
    ETA,
    ETAP,
    GGG,
    GGGP,
    SXY0,
    SXX0,
    RHOX,
    RHOY,
    dt,
    ETAcomp,
    ETAPcomp,
    SXYcomp,
    SXXcomp,
    SYYcomp,
    dRHOXdx,
    dRHOXdy,
    dRHOYdx,
    dRHOYdy;
    coords::GridCoordinates=default_grid_coordinates(),
)
    Ny1, Nx1 = size(RHOX)
    Nx_val = Nx1 - 1
    Ny_val = Ny1 - 1
    @unpack_coords coords dx dy
    # computational viscosity
    @views @. ETAcomp = ETA*GGG*dt / (GGG*dt + ETA)
    @views @. ETAPcomp = ETAP*GGGP*dt / (GGGP*dt + ETAP)
    # previous stresses
    @views @. SXYcomp = SXY0*ETA / (GGG*dt+ETA)
    @views @. SXXcomp = SXX0 * ETAP / (GGGP * dt + ETAP)
    @views @. SYYcomp = -SXX0 * ETAP / (GGGP * dt + ETAP)
    # density gradients
    @inbounds begin
        @views @. dRHOXdx[:, 2:Nx_val] =
            0.5 * (RHOX[:, 3:Nx1]-RHOX[:, 1:(Nx1 - 2)]) * inv(dx_val)
        @views @. dRHOXdy[2:Ny_val, :] =
            0.5 * (RHOX[3:Ny1, :]-RHOX[1:(Ny1 - 2), :]) * inv(dy_val)
        @views @. dRHOYdx[:, 2:Nx_val] =
            0.5 * (RHOY[:, 3:Nx1]-RHOY[:, 1:(Nx1 - 2)]) * inv(dx_val)
        @views @. dRHOYdy[2:Ny_val, :] =
            0.5 * (RHOY[3:Ny1, :]-RHOY[1:(Ny1 - 2), :]) * inv(dy_val)
    end # @inbounds
    return nothing
end # function get_viscosities_stresses_density_gradients!

"""
Check if point (i, j) lies on or outside domain boundary for gravitational Poisson solver.

$(SIGNATURES)

# Details

    - i: y-index
    - j: x-index
    - Ny1: total number of P nodes in y
    - Nx1: total number of P nodes in x
    - xp_val: x coordinates of P nodes
    - yp_val: y coordinates of P nodes
    - xc_val: center coordinate in x
    - yc_val: center coordinate in y
    - r_limit: radius limit for circular planetary domain

# Returns

    - true if node is boundary or outside domain, false if interior
"""
@inline function is_gravitational_boundary(
    i::Integer,
    j::Integer,
    Ny1::Integer,
    Nx1::Integer,
    xp_val,
    yp_val,
    xc_val,
    yc_val,
    r_limit,
)
    return (
        i == 1 ||
        i == Ny1 ||
        j == 1 ||
        j == Nx1 ||
        distance(xp_val[j], yp_val[i], xc_val, yc_val) > r_limit
    )
end

"""
Compute stress, stress change, and strain rate components.

$(SIGNATURES)

# Details

## In

    - vx: solid vx velocity at Vx nodes
    - vy: solid vy velocity at Vy nodes
    - ETA: viscosity at basic nodes
    - GGG: shear modulus at basic nodes
    - ETAP: viscosity at P nodes
    - GGGP: shear modulus at P nodes
    - SXX0: previous time step σ₀′xx at P nodes
    - SXY0: previous time step σ₀xy at basic nodes
    - dt: computational time step

## Out

    - EXX: ϵxx at P nodes
    - EXY: ϵxy at basic nodes
    - SXX: σ′xx P nodes
    - SXY: σxy at basic nodes
    - DSXX: stress change Δσ′xx at P nodes
    - DSXY: stress change Δσxy at basic nodes
    - EII: second strain rate invariant ϵᴵᴵ at P nodes
    - SII: second stress invariant σᴵᴵ at P nodes

# Returns
    
        - nothing
"""
function compute_stress_strainrate!(
    vx,
    vy,
    ETA,
    GGG,
    ETAP,
    GGGP,
    SXX0,
    SXY0,
    EXX,
    EXY,
    SXX,
    SXY,
    DSXX,
    DSXY,
    EII,
    SII,
    dt;
    coords::GridCoordinates=default_grid_coordinates(),
)
    Ny, Nx = size(EXY)
    @unpack_coords coords dx dy
    @inbounds begin
        # ϵxy, σxy, Δσxy at basic nodes
        for j in 1:1:Nx, i in 1:1:Ny
            EXY[i, j] =
                0.5 * ((vx[i + 1, j]-vx[i, j]) / dy_val + (vy[i, j + 1]-vy[i, j])/dx_val)
            SXY[i, j] = (
                2*ETA[i, j]*EXY[i, j]*GGG[i, j]*dt / (GGG[i, j]*dt+ETA[i, j]) +
                SXY0[i, j]*ETA[i, j] / (GGG[i, j]*dt+ETA[i, j])
            )
            DSXY[i, j] = SXY[i, j] - SXY0[i, j]
        end
        # ϵxx, σ′xx, Δσ'xx and Eᴵᴵ, Sᴵᴵ at P nodes
        for j in 2:1:Nx, i in 2:1:Ny
            EXX[i, j] =
                0.5 * ((vx[i, j]-vx[i, j - 1]) / dx_val - (vy[i, j]-vy[i - 1, j]) / dy_val)
            SXX[i, j] = (
                2*ETAP[i, j]*EXX[i, j]*GGGP[i, j]*dt / (GGGP[i, j]*dt+ETAP[i, j]) +
                SXX0[i, j]*ETAP[i, j] / (GGGP[i, j]*dt+ETAP[i, j])
            )
            DSXX[i, j] = SXX[i, j] - SXX0[i, j]
            EII[i, j] = sqrt(EXX[i, j]^2 + grid_average(i-1, j-1, EXY)^2)
            SII[i, j] = sqrt(SXX[i, j]^2 + grid_average(i-1, j-1, SXY)^2)
        end
    end # @inbounds
    return nothing
end # function compute_stress_strainrate!

"""
Apply symmetry to P node observables.

$(SIGNATURES)

# Details

    - SXX: σ′xx at P nodes
    - APHI: net loss of pore water per porosity at P nodes [1/s]
    - PHI: porosity at P nodes
    - pr: total pressure at P nodes
    - pf: fluid pressure at P nodes
    - ps: solid pressure at P nodes

# Returns

    - nothing
"""
function symmetrize_p_node_observables!(SXX, APHI, PHI, pr, pf, ps)
    Ny1, Nx1 = size(SXX)
    Nx = Nx1 - 1
    Ny = Ny1 - 1
    # top boundary
    @inbounds @views @. begin
        SXX[1, 2:Nx] = SXX[2, 2:Nx]
        APHI[1, 2:Nx] = APHI[2, 2:Nx]
        PHI[1, 2:Nx] = PHI[2, 2:Nx]
        pr[1, 2:Nx] = pr[2, 2:Nx]
        pf[1, 2:Nx] = pf[2, 2:Nx]
        # bottom boundary
        SXX[Ny1, 2:Nx] = SXX[Ny, 2:Nx]
        APHI[Ny1, 2:Nx] = APHI[Ny, 2:Nx]
        PHI[Ny1, 2:Nx] = PHI[Ny, 2:Nx]
        pr[Ny1, 2:Nx] = pr[Ny, 2:Nx]
        pf[Ny1, 2:Nx] = pf[Ny, 2:Nx]
        # left boundary
        SXX[:, 1] = SXX[:, 2]
        APHI[:, 1] = APHI[:, 2]
        PHI[:, 1] = PHI[:, 2]
        pr[:, 1] = pr[:, 2]
        pf[:, 1] = pf[:, 2]
        # right boundary
        SXX[:, Nx1] = SXX[:, Nx]
        APHI[:, Nx1] = APHI[:, Nx]
        PHI[:, Nx1] = PHI[:, Nx]
        pr[:, Nx1] = pr[:, Nx]
        pf[:, Nx1] = pf[:, Nx]
        # solid pressure
        ps = (pr-pf*PHI) * inv(1-PHI)
    end
    return nothing
end # function symmetrize_p_node_observables!

"""
Compute nodal adjustment and return plastic iterations completeness status.

$(SIGNATURES)

# Details

    - ETA: viscoplastic viscosity at basic nodes
    - ETA0: previous time step viscoplastic viscosity at basic nodes
    - ETA5: plastic iterations viscoplastic viscosity at basic nodes
    - GGG: shear modulus at basic nodes
    - SXX: σ′xx at P nodes
    - SXY: σxy at basic nodes
    - pr: total pressure at P nodes
    - pf: fluid pressure at P nodes
    - COH: compressive strength at basic nodes 
    - TEN: tensile strength at basic nodes 
    - FRI: friction at basic nodes
    - YNY: plastic yielding status at basic nodes 
    - YNY5: plastic iterations plastic yielding status at basic nodes
    - YERRNOD: vector of summed yielding errors of nodes over plastic iterations
    - DSY: (SIIB-syield) at basic nodes
    - S33: out-of-plane deviatoric stress at P nodes (keyword), or `nothing`; a size other than that of SXX throws `DimensionMismatch`
    - pore_pressure: uniform pore pressure [Pa] (keyword) that replaces `pf` in the
      effective pressure `pr - pf` of the yield stress, or `nothing` to use `pf`. Pores
      without fluid (`porosity.model = :henke2012`) hold the surface pressure `psurface`.
      A value that is not finite throws `DomainError`
    - dt: time set
    - iplast: plastic iteration step 

# Returns

    - plastic_iterations_complete: true if plastic iterations complete
"""
function compute_nodal_adjustment!(
    ETA,
    ETA0,
    ETA5,
    GGG,
    SXX,
    SXY,
    pr,
    pf,
    COH,
    TEN,
    FRI,
    YNY,
    YNY5,
    YERRNOD,
    DSY,
    dt,
    iplast;
    S33=nothing,
    etawt::Real=0.0,
    etamax::Real=1e23,
    etamin::Real=1e12,
    yerrmax::Real=1e2,
    max_plastic_iterations::Int=10_000,
    nplast::Union{Int,Nothing}=nothing,
    pore_pressure::Union{Real,Nothing}=nothing,
)
    S33 === nothing ||
        size(S33) == size(SXX) ||
        throw(DimensionMismatch("S33 has size $(size(S33)), SXX has size $(size(SXX))"))
    # Check in Float64, the precision of the yield stress: a BigFloat 1e400 is Inf there
    pore_p = pore_pressure === nothing ? nothing : Float64(pore_pressure)
    pore_p === nothing ||
        isfinite(pore_p) ||
        throw(DomainError(pore_pressure, "pore_pressure must be finite"))
    # reset / setup
    Ny, Nx = size(ETA)
    ETA5 .= ETA0
    YNY5 .= 0
    DSY .= 0.0
    ynpl = 0
    ddd = 0.0
    @inbounds begin
        for j in 1:1:Nx, i in 1:1:Ny
            # second stress invariant at basic nodes
            SIIB = _basic_node_sii(i, j, SXX, SXY, S33)
            # second invariant for purely elastic stress buildup at basic nodes
            siiel = SIIB * (GGG[i, j]*dt+ETA[i, j]) / ETA[i, j]
            # interpolate total and fluid pressure at basic nodes
            prB = grid_average(i, j, pr)
            pfB = pore_p === nothing ? grid_average(i, j, pf) : pore_p
            # Yielding stress: confined and tensile fracture.
            # Note: uses Terzaghi effective stress (prB - pfB) for frictional shear and tensile failure,
            # following standard rock mechanics (Terzaghi 1943, Handin et al. 1963).
            syieldc = COH[i, j] + FRI[i, j] * (prB-pfB)
            syieldt = TEN[i, j] + (prB-pfB)
            # non-negative yielding stress requirement
            syield = max(min(syieldc, syieldt), 0.0)
            # update error for previous yielding nodes
            ynn = false
            if YNY[i, j] > 0
                ynn = true
                DSY[i, j] = SIIB - syield
                ddd += DSY[i, j]^2
                ynpl += 1
            end
            # correcting viscosity for yielding
            if syield < siiel
                # update viscosity for basic node
                etapl = dt * GGG[i, j] * syield/(siiel-syield)
                if etapl < ETA0[i, j]
                    # recompute nodal viscosity, apply min/max viscosity cutoffs
                    ETA5[i, j] = etapl^(1.0-etawt) * ETA[i, j]^etawt
                    if ETA5[i, j] > etamax
                        ETA5[i, j] = etamax
                    elseif ETA5[i, j] < etamin
                        ETA5[i, j] = etamin
                    end
                    # mark yielding nodes
                    YNY5[i, j] = 1
                    # update error for new yielding nodes
                    if ynn == false
                        DSY[i, j] = SIIB - syield
                        ddd += DSY[i, j]^2
                        ynpl += 1
                    end
                end
            end
        end
        YERRNOD[iplast] = ynpl > 0 ? sqrt(ddd / ynpl) : 0.0
        # return plastic iteration completeness
        return ynpl == 0 || YERRNOD[iplast] < yerrmax
    end # @inbounds
end # function compute_nodal_adjustment!

"""
    PlasticCycleTracker(; max_period=10)

Per-pass record of the plastic loop state for the cycle stop of the plastic loop. A ring of
state copies long enough to hold a whole run, the scale of each field-scaled array, the
residual and the time step of each pass, and one run counter per period `p`: the number of
consecutive passes that match the earliest pass of the same phase in the run.
[`reset_plastic_cycle!`](@ref) sizes the ring for a window.

# Arguments

    - max_period: longest period checked, in passes

# Returns

    - an empty tracker

# Throws

    - DomainError: `max_period < 1`
"""
mutable struct PlasticCycleTracker
    ring::Vector{Vector{Float64}}
    scale::Matrix{Float64}
    lens::Vector{Int}
    nnode::Int
    Y::Vector{Float64}
    dt::Vector{Float64}
    run::Vector{Int}
    npass::Int
    window::Int
end
function PlasticCycleTracker(; max_period::Integer=10)
    max_period >= 1 || throw(DomainError(max_period, "max_period must be at least 1"))
    return PlasticCycleTracker(
        Vector{Float64}[],
        zeros(0, 0),
        Int[],
        0,
        Float64[],
        Float64[],
        zeros(Int, max_period),
        0,
        0,
    )
end

"""
    reset_plastic_cycle!(tr, fields, scaled, window) -> tr

Clear the pass count and the run counters of `tr` and size its ring for the arrays and the
window of a plastic loop, before the first pass of the loop. The ring holds
`max(window, 3 max_period) + max_period + 1` state copies, so the earliest pass of a run is
still kept when the run ends; it holds none when `window` is 0.

# Arguments

    - tr: [`PlasticCycleTracker`](@ref)
    - fields: tuple of arrays tested node by node
    - scaled: tuple of arrays tested against their field scale
    - window: minimum run length in passes; 0 disables the test

# Returns

    - tr

# Throws

    - DomainError: `window < 0`
"""
function reset_plastic_cycle!(
    tr::PlasticCycleTracker, fields::Tuple, scaled::Tuple, window::Integer
)
    window >= 0 || throw(DomainError(window, "window must be >= 0"))
    nf = length(fields)
    ns = length(scaled)
    same_lens = tr.window == window && length(tr.lens) == nf + ns && size(tr.scale, 1) == ns
    if same_lens
        k = 0
        for f in fields
            k += 1
            if tr.lens[k] != length(f)
                same_lens = false
                break
            end
        end
        if same_lens
            for f in scaled
                k += 1
                if tr.lens[k] != length(f)
                    same_lens = false
                    break
                end
            end
        end
        if same_lens
            fill!(tr.run, 0)
            tr.npass = 0
            return tr
        end
    end
    np = length(tr.run)
    nslot = window > 0 ? max(window, 3 * np) + np + 1 : 0
    lens = Int[length(f) for f in (fields..., scaled...)]
    nstate = sum(lens; init=0)
    nold = length(tr.ring)
    resize!(tr.ring, nslot)
    for i in 1:nslot
        i > nold && (tr.ring[i] = Float64[])
        length(tr.ring[i]) == nstate || resize!(tr.ring[i], nstate)
    end
    size(tr.scale) == (length(scaled), nslot) || (tr.scale = zeros(length(scaled), nslot))
    resize!(tr.Y, nslot)
    resize!(tr.dt, nslot)
    tr.lens = lens
    tr.nnode = sum(length, fields; init=0)
    fill!(tr.run, 0)
    tr.npass = 0
    tr.window = window
    return tr
end

"""
    _cycle_match(a, b, rtol, s=0.0) -> Bool

True when `a == b`, or when both are finite and `abs(a - b) <= rtol * max(abs(a), abs(b), s)`.

# Arguments

    - a, b: values of one quantity at two passes
    - rtol: relative tolerance
    - s: scale of the field the values belong to (same unit as `a`); 0 for a per-node test

# Returns

    - true when the values match
"""
function _cycle_match(a, b, rtol, s=0.0)
    return a == b ||
           (isfinite(a) && isfinite(b) && abs(a - b) <= rtol * max(abs(a), abs(b), s))
end

"""
    _finite_absmax(v, r) -> Float64

Largest finite magnitude of `v[r]`, or 0 when `r` is empty or holds no finite value.

# Arguments

    - v: vector
    - r: index range into `v`

# Returns

    - the largest `abs(v[i])` over finite `v[i]`, `i in r`
"""
function _finite_absmax(v, r)
    m = 0.0
    @inbounds for i in r
        isfinite(v[i]) && (m = max(m, abs(v[i])))
    end
    return m
end

"""
    _pack_cycle_state!(cur, off, fields) -> Int

Copy the arrays of `fields` one after the other into `cur`, starting after index `off`.

# Arguments

    - cur: ring slot of the current pass
    - off: number of values already in `cur`
    - fields: tuple of arrays

# Returns

    - the number of values in `cur` after the copy
"""
_pack_cycle_state!(cur, off, ::Tuple{}) = off
function _pack_cycle_state!(cur, off, fields::Tuple)
    f = first(fields)
    copyto!(cur, off + 1, f, 1, length(f))
    return _pack_cycle_state!(cur, off + length(f), Base.tail(fields))
end

"""
    _cycle_lag_match(tr, cur, prev, ic, ip, rtol) -> Bool

True when every per-node value of `cur` matches `prev` node by node and every value of a
field-scaled array matches with the larger scale of that array in slots `ic` and `ip`.

# Arguments

    - tr: [`PlasticCycleTracker`](@ref)
    - cur, prev: ring slots of the current pass and of the pass `p` before
    - ic, ip: slot indices of `cur` and `prev`
    - rtol: relative tolerance

# Returns

    - true when the two states match
"""
function _cycle_lag_match(tr::PlasticCycleTracker, cur, prev, ic, ip, rtol)
    @inbounds for i in 1:tr.nnode
        _cycle_match(cur[i], prev[i], rtol) || return false
    end
    off = tr.nnode
    nfield = length(tr.lens) - size(tr.scale, 1)
    @inbounds for q in axes(tr.scale, 1)
        s = max(tr.scale[q, ic], tr.scale[q, ip])
        for i in (off + 1):(off + tr.lens[nfield + q])
            _cycle_match(cur[i], prev[i], rtol, s) || return false
        end
        off += tr.lens[nfield + q]
    end
    return true
end

"""
    plastic_cycle_record!(tr, fields, scaled, Y, dt, window; rtol=1.0e-9) -> Bool

Record one plastic pass and return true when the loop state is periodic. The state of a
pass is the arrays in `fields` (viscosity, yield flags, Darcy resistances), the arrays in
`scaled` (velocities, pressures, Darcy fluxes), the residual `Y` and the time step `dt`. A
value `a` of `fields`, `Y` or `dt` matches its value `b` of an earlier pass as `a == b` or
`abs(a - b) <= rtol * max(abs(a), abs(b))`. A value of an array in `scaled` matches as
`a == b` or `abs(a - b) <= rtol * max(abs(a), abs(b), s)`, with `s` the largest finite
magnitude of that array in the two passes, so round-off on values near zero does not break
the match; a value below about 1e-5 of the array scale can differ from the anchor pass by
1e-4 of itself without breaking it. NaN never matches; Inf matches only itself.

For each period `p` in `1:max_period`, a pass counts towards the run of `p` when it matches
the earliest pass of the same phase in the run and the pass `p` before. Every pass of a
phase is thus within `rtol` of one fixed pass, so a drift cannot add up over the run. The
result is true when, for one period, the run reaches `max(window, 3p)` passes.

# Arguments

    - tr: [`PlasticCycleTracker`](@ref), reset for this loop
    - fields: tuple of arrays tested node by node
    - scaled: tuple of arrays tested against their field scale
    - Y: plastic residual of the pass (Pa)
    - dt: time step of the pass (s)
    - window: minimum run length in passes; 0 disables the test
    - rtol: relative tolerance per value

# Returns

    - true when the state is periodic, else false

# Throws

    - ArgumentError: the arrays do not hold the lengths set by [`reset_plastic_cycle!`](@ref),
      or `window` exceeds the window the ring was sized for
    - DomainError: `rtol` negative or not finite, or `window < 0`
"""
function plastic_cycle_record!(
    tr::PlasticCycleTracker,
    fields::Tuple,
    scaled::Tuple,
    Y::Real,
    dt::Real,
    window::Integer;
    rtol::Real=1.0e-9,
)
    (isfinite(rtol) && rtol >= 0) ||
        throw(DomainError(rtol, "rtol must be finite and >= 0"))
    window >= 0 || throw(DomainError(window, "window must be >= 0"))
    window > 0 || return false
    window <= tr.window ||
        throw(ArgumentError("window $window exceeds the window $(tr.window) of the reset"))
    _cycle_lengths_match(tr, fields, scaled) || throw(
        ArgumentError("plastic cycle state does not match the arrays set at the reset")
    )
    nslot = length(tr.ring)
    tr.npass += 1
    k = tr.npass
    ic = mod1(k, nslot)
    cur = tr.ring[ic]
    _pack_cycle_state!(cur, _pack_cycle_state!(cur, 0, fields), scaled)
    off = tr.nnode
    for q in axes(tr.scale, 1)
        n = tr.lens[length(fields) + q]
        tr.scale[q, ic] = _finite_absmax(cur, (off + 1):(off + n))
        off += n
    end
    tr.Y[ic] = Y
    tr.dt[ic] = dt
    cycled = false
    for p in eachindex(tr.run)
        k <= p && continue
        r = tr.run[p]
        # Earliest pass of the same phase in the run, kept in the ring.
        L = p * min((r + p) ÷ p, (nslot - 1) ÷ p)
        ok = _cycle_slot_match(tr, cur, ic, mod1(k - L, nslot), Y, dt, rtol)
        if ok && L > p
            ok = _cycle_slot_match(tr, cur, ic, mod1(k - p, nslot), Y, dt, rtol)
        end
        tr.run[p] = ok ? r + 1 : 0
        cycled |= tr.run[p] >= max(window, 3 * p)
    end
    return cycled
end # function plastic_cycle_record!

"""
    _cycle_slot_match(tr, cur, ic, j, Y, dt, rtol) -> Bool

True when the residual, the time step and the arrays of the current pass match those
stored in ring slot `j`.

# Arguments

    - tr: [`PlasticCycleTracker`](@ref)
    - cur: ring slot of the current pass
    - ic: index of the slot of the current pass
    - j: index of the slot of the earlier pass
    - Y: plastic residual of the current pass (Pa)
    - dt: time step of the current pass (s)
    - rtol: relative tolerance

# Returns

    - true when the two passes match
"""
function _cycle_slot_match(tr::PlasticCycleTracker, cur, ic, j, Y, dt, rtol)
    return _cycle_match(Y, tr.Y[j], rtol) &&
           _cycle_match(dt, tr.dt[j], rtol) &&
           _cycle_lag_match(tr, cur, tr.ring[j], ic, j, rtol)
end

"""
    _cycle_lengths_match(tr, fields, scaled) -> Bool

True when `fields` and `scaled` hold the number of arrays and the array lengths set by
[`reset_plastic_cycle!`](@ref).

# Arguments

    - tr: [`PlasticCycleTracker`](@ref)
    - fields, scaled: tuples of arrays of the pass

# Returns

    - true when the lengths match
"""
function _cycle_lengths_match(tr::PlasticCycleTracker, fields::Tuple, scaled::Tuple)
    length(fields) + length(scaled) == length(tr.lens) || return false
    length(scaled) == size(tr.scale, 1) || return false
    return _lengths_from(tr.lens, 1, fields) &&
           _lengths_from(tr.lens, length(fields) + 1, scaled)
end

"""
    _lengths_from(lens, i, t) -> Bool

True when the arrays of tuple `t` have the lengths `lens[i]`, `lens[i + 1]`, and so on.

# Arguments

    - lens: array lengths set at the reset
    - i: index in `lens` of the first array of `t`
    - t: tuple of arrays

# Returns

    - true when every length matches
"""
_lengths_from(lens, i, ::Tuple{}) = true
function _lengths_from(lens, i, t::Tuple)
    return length(first(t)) == lens[i] && _lengths_from(lens, i + 1, Base.tail(t))
end

"""
    AndersonHistory(depth, n)

History of the type II Anderson acceleration of the plastic loop (Walker and Ni, 2011):
ring buffers with the last `depth` differences of the packed state `x` and of the
fixed-point residual `f = G(x) - x`, the work vectors of the plastic loop (iterate `x`, map
value `g`, next iterate `xn`, least-squares weights `w`, set when `wset`), and the counters of
the stagnation stop.

# Arguments

    - depth: number of difference columns kept; 0 gives plain Picard updates
    - n: length of the packed state

# Returns

    - an empty history

# Throws

    - DomainError: `depth < 0`, `n < 0` or `depth > n`
"""
mutable struct AndersonHistory
    depth::Int
    dX::Matrix{Float64}
    dF::Matrix{Float64}
    A::Matrix{Float64}
    xprev::Vector{Float64}
    fprev::Vector{Float64}
    f::Vector{Float64}
    x::Vector{Float64}
    g::Vector{Float64}
    xn::Vector{Float64}
    w::Vector{Float64}
    beta::Vector{Float64}
    residual_cap::Vector{Float64}
    wset::Bool
    ncol::Int
    head::Int
    hasprev::Bool
    best::Float64
    nstall::Int
    dt::Float64
end
function AndersonHistory(depth::Integer, n::Integer)
    depth >= 0 || throw(DomainError(depth, "depth must be at least 0"))
    n >= 0 || throw(DomainError(n, "state length must be at least 0"))
    depth <= n || throw(DomainError(depth, "depth must not exceed the state length $n"))
    m = depth == 0 ? 0 : n
    return AndersonHistory(
        depth,
        zeros(m, depth),
        zeros(m, depth),
        zeros(m, depth),
        zeros(m),
        zeros(m),
        zeros(m),
        zeros(m),
        zeros(m),
        zeros(m),
        zeros(m),
        ones(m),
        fill(Inf, m),
        false,
        0,
        1,
        false,
        Inf,
        0,
        NaN,
    )
end

"""
    reset_anderson!(h) -> h

Clear the difference columns and the stagnation counters of an [`AndersonHistory`](@ref).

# Arguments

    - h: history

# Returns

    - the history
"""
function reset_anderson!(h::AndersonHistory)
    _clear_anderson_columns!(h)
    h.wset = false
    h.best = Inf
    h.nstall = 0
    h.dt = NaN
    return h
end

"""
    _clear_anderson_columns!(h) -> h

Drop the difference columns and the previous iterate of an [`AndersonHistory`](@ref).

# Arguments

    - h: history

# Returns

    - the history
"""
function _clear_anderson_columns!(h::AndersonHistory)
    h.ncol = 0
    h.head = 1
    h.hasprev = false
    return h
end

"""
    _anderson_entry(v, i) -> Float64

Return entry `i` of a scalar or vector Anderson damping / cap parameter as `Float64`.

# Arguments
- `v`: scalar `Real` or `AbstractVector{Float64}`
- `i`: 1-based entry index

# Returns
- `Float64`: entry value
"""
@inline _anderson_entry(v::Real, ::Int) = Float64(v)
@inline _anderson_entry(v::AbstractVector{Float64}, i::Int) = @inbounds v[i]

"""
    _validate_anderson_damping(xnext, n, beta, residual_cap) -> Bool

Validate `beta` (finite, in `(0, 1]`) and `residual_cap` (non-NaN, positive) for
[`anderson_mix!`](@ref), returning `true` when the exact undamped path applies
(`beta === 1.0 && isinf(residual_cap)`).

# Arguments
- `xnext`: output iterate buffer (checked for aliasing against vector inputs)
- `n`: state length
- `beta`: scalar or length-`n` damping parameter in `(0, 1]`
- `residual_cap`: scalar or length-`n` cap on `beta_i * fbar_i` (> 0, may be `Inf`)

# Returns
- `Bool`: `true` when the exact undamped branch applies

# Throws
- `DimensionMismatch`: vector `beta` or `residual_cap` length differs from `n`
- `DomainError`: invalid `beta` or `residual_cap` value
- `ArgumentError`: `xnext` shares memory with `beta` or `residual_cap`
"""
function _validate_anderson_damping(
    xnext::AbstractVector{Float64},
    n::Int,
    beta::Union{Real,AbstractVector{Float64}},
    residual_cap::Union{Real,AbstractVector{Float64}},
)::Bool
    if beta isa AbstractVector
        length(beta) == n ||
            throw(DimensionMismatch("beta length $(length(beta)) differs from state $n"))
        Base.mightalias(xnext, beta) &&
            throw(ArgumentError("xnext must not share memory with beta"))
        all(b -> isfinite(b) && 0.0 < b <= 1.0, beta) ||
            throw(DomainError(beta, "beta entries must be finite and in (0, 1]"))
    else
        bf = Float64(beta)
        (isfinite(bf) && 0.0 < bf <= 1.0) ||
            throw(DomainError(beta, "beta must be finite and in (0, 1]"))
    end
    if residual_cap isa AbstractVector
        length(residual_cap) == n || throw(
            DimensionMismatch(
                "residual_cap length $(length(residual_cap)) differs from state $n"
            ),
        )
        Base.mightalias(xnext, residual_cap) &&
            throw(ArgumentError("xnext must not share memory with residual_cap"))
        all(c -> !isnan(c) && c > 0.0, residual_cap) ||
            throw(DomainError(residual_cap, "residual_cap entries must be > 0"))
    else
        cf = Float64(residual_cap)
        (!isnan(cf) && cf > 0.0) ||
            throw(DomainError(residual_cap, "residual_cap must be > 0"))
    end
    return beta isa Real &&
           residual_cap isa Real &&
           Float64(beta) == 1.0 &&
           isinf(Float64(residual_cap))
end

"""
    _anderson_damped_fallback!(xnext, x, G, beta, residual_cap) -> xnext

Write the damped residual-capped Picard fallback
`xnext[i] = x[i] + clamp(beta_i * (G[i] - x[i]), -cap_i, cap_i)`.

# Arguments
- `xnext`: output iterate, overwritten
- `x`: current iterate
- `G`: map value `G(x)`
- `beta`: scalar or vector damping in `(0, 1]`
- `residual_cap`: scalar or vector cap on `beta_i * (G[i] - x[i])`

# Returns
- `xnext`
"""
function _anderson_damped_fallback!(
    xnext::AbstractVector{Float64},
    x::AbstractVector{Float64},
    G::AbstractVector{Float64},
    beta::Union{Real,AbstractVector{Float64}},
    residual_cap::Union{Real,AbstractVector{Float64}},
)
    @inbounds for i in eachindex(xnext, x, G)
        bi = _anderson_entry(beta, i)
        ci = _anderson_entry(residual_cap, i)
        xnext[i] = x[i] + clamp(bi * (G[i] - x[i]), -ci, ci)
    end
    return xnext
end

"""
    anderson_mix!(xnext, x, G, h, w; beta=1.0, residual_cap=Inf) -> Bool

Type II Anderson update of a fixed-point iteration (Walker and Ni, 2011, Section 3):
with `f = G - x` and `gamma` the minimiser of `|| w .* (f - dF gamma) ||`, the undamped
default (`beta = 1`, `residual_cap = Inf`) sets `xnext = G - (dX + dF) gamma`. When
`beta < 1` or `residual_cap < Inf` is given, the affine combination `xb = x - dX gamma`
and extrapolated residual `fb = f - dF gamma` combine as
`xnext[i] = xb[i] + clamp(beta_i * fb[i], -cap_i, cap_i)`. The weights `w`, the
column-pivoted QR solve, the drop of columns with a diagonal of `R` below `1e-12` of the
largest, and the residual-correction cap are choices of this code. The update falls back to
`xnext = G` (or the damped Picard step when damped/capped) without history, when all
columns vanish, and (clearing the history) when `f`, `gamma` or `xnext` is not finite or
`maximum(abs, gamma) >= 1e3`. A difference column that overflows clears the history.

# Arguments

    - xnext: next iterate, overwritten
    - x: current iterate
    - G: map value `G(x)`
    - h: [`AndersonHistory`](@ref) of this iteration, updated with `x` and `f`
    - w: non-negative weight of each entry in the least-squares problem
    - beta: scalar or length-`n` damping parameter in `(0, 1]` (keyword, default `1.0`)
    - residual_cap: scalar or length-`n` cap on `beta_i * fb_i` (> 0, keyword, default `Inf`)

# Returns

    - true when the Anderson update was applied, false for the fallback step

# Throws

    - DimensionMismatch: arrays of different lengths, or a history of another length
    - DomainError: invalid weight, `beta`, or `residual_cap`
    - ArgumentError: `xnext` shares memory with `x`, `G`, `w`, `beta`, or `residual_cap`
"""
function anderson_mix!(
    xnext::AbstractVector{Float64},
    x::AbstractVector{Float64},
    G::AbstractVector{Float64},
    h::AndersonHistory,
    w::AbstractVector{Float64};
    beta::Union{Real,AbstractVector{Float64}}=1.0,
    residual_cap::Union{Real,AbstractVector{Float64}}=Inf,
)
    n = length(x)
    length(xnext) == n && length(G) == n && length(w) == n ||
        throw(DimensionMismatch("xnext, x, G and w must have the same length"))
    all(wi -> isfinite(wi) && wi >= 0.0, w) ||
        throw(DomainError(w, "weights must be finite and non-negative"))
    (Base.mightalias(xnext, x) || Base.mightalias(xnext, G) || Base.mightalias(xnext, w)) &&
        throw(ArgumentError("xnext must not share memory with x, G or w"))
    undamped = _validate_anderson_damping(xnext, n, beta, residual_cap)
    if undamped
        copyto!(xnext, G)
    else
        _anderson_damped_fallback!(xnext, x, G, beta, residual_cap)
    end
    h.depth == 0 && return false
    length(h.f) == n ||
        throw(DimensionMismatch("history length $(length(h.f)) differs from state $n"))
    f = h.f
    @. f = G - x
    if !all(isfinite, f)
        _clear_anderson_columns!(h)
        return false
    end
    if h.hasprev
        j = h.head
        @views @. h.dX[:, j] = x - h.xprev
        @views @. h.dF[:, j] = f - h.fprev
        if all(isfinite, view(h.dX, :, j)) && all(isfinite, view(h.dF, :, j))
            h.head = j % h.depth + 1
            h.ncol = min(h.ncol + 1, h.depth)
        else
            _clear_anderson_columns!(h)
        end
    end
    copyto!(h.xprev, x)
    copyto!(h.fprev, f)
    h.hasprev = true
    return h.ncol > 0 && _anderson_apply!(xnext, x, G, h, w, beta, residual_cap, undamped)
end

"""
    _anderson_apply!(xnext, x, G, h, w, beta, residual_cap, undamped) -> Bool

Solve the weighted least-squares problem of [`anderson_mix!`](@ref) on the columns of `h`
and apply the update to `xnext`, which holds the fallback iterate on entry.

# Arguments

    - xnext: next iterate, holds the fallback iterate on entry
    - x: current iterate
    - G: map value
    - h: history with at least one column and the residual in `h.f`
    - w: least-squares weights
    - beta: damping parameter in `(0, 1]`
    - residual_cap: cap on the damped residual correction
    - undamped: true for the undamped `G - (dX + dF) * gamma` path

# Returns

    - true when the update was applied, false for the fallback step
"""
function _anderson_apply!(xnext, x, G, h::AndersonHistory, w, beta, residual_cap, undamped)
    m = h.ncol
    A = view(h.A, :, 1:m)
    @views @. A = w * h.dF[:, 1:m]
    F = qr!(A, ColumnNorm())
    r11 = abs(F.R[1, 1])
    r11 > 0.0 || return false
    k = count(j -> abs(F.R[j, j]) > 1.0e-12 * r11, 1:m)
    b = F.Q' * (w .* h.f)
    gamma = zeros(m)
    gamma[F.p[1:k]] .= UpperTriangular(F.R[1:k, 1:k]) \ b[1:k]
    if !all(isfinite, gamma) || maximum(abs, gamma) >= 1.0e3
        _clear_anderson_columns!(h)
        return false
    end
    if undamped
        for j in 1:m
            @views @. xnext -= gamma[j] * (h.dX[:, j] + h.dF[:, j])
        end
        if !all(isfinite, xnext)
            copyto!(xnext, G)
            _clear_anderson_columns!(h)
            return false
        end
        return true
    end
    n = length(x)
    @inbounds for i in 1:n
        xb = x[i]
        fb = h.f[i]
        for j in 1:m
            gj = gamma[j]
            xb -= gj * h.dX[i, j]
            fb -= gj * h.dF[i, j]
        end
        bi = _anderson_entry(beta, i)
        ci = _anderson_entry(residual_cap, i)
        xnext[i] = xb + clamp(bi * fb, -ci, ci)
    end
    if !all(isfinite, xnext)
        _anderson_damped_fallback!(xnext, x, G, beta, residual_cap)
        _clear_anderson_columns!(h)
        return false
    end
    return true
end

"""
    anderson_dt_changed(dt, dtref) -> Bool

True when the time step `dt` differs from `dtref` by more than `1e-12` of the larger, or
the two differ and one is not finite; this is the relative threshold of the re-solve after
a time step cut.

# Arguments

    - dt: time step of the pass (s)
    - dtref: time step of the history (s)

# Returns

    - true for a changed time step
"""
function anderson_dt_changed(dt::Real, dtref::Real)
    isequal(dt, dtref) && return false
    isfinite(dt) && isfinite(dtref) || return true
    if dt isa Float64 && dtref isa Float64
        scale = max(abs(dt), abs(dtref))
        iszero(scale) && return false
        diff = abs(dt - dtref)
        if isfinite(diff)
            return diff / scale > 1.0e-12
        end
        return abs(0.5 * dt - 0.5 * dtref) / (0.5 * scale) > 1.0e-12
    end
    a, b = promote(dt, dtref)
    if a isa Integer
        a_w = widen(a)
        b_w = widen(b)
        scale_w = max(abs(a_w), abs(b_w))
        iszero(scale_w) && return false
        diff_w = a_w >= b_w ? (a_w - b_w) : (b_w - a_w)
        return diff_w * Int128(1_000_000_000_000) > scale_w
    end
    scale = max(abs(a), abs(b))
    iszero(scale) && return false
    diff = abs(a - b)
    if isfinite(diff)
        return diff / scale > 1.0e-12
    end
    return abs(0.5 * a - 0.5 * b) / (0.5 * scale) > 1.0e-12
end

"""
    anderson_stall_record!(h, Y, dt, npasses) -> Bool

Stagnation stop of the accelerated plastic loop: count the passes since the yield residual
`Y` last fell below `(1 - 1e-12)` times its smallest value. A change of the time step `dt`
from the previous pass ([`anderson_dt_changed`](@ref)) restarts the count.

# Arguments

    - h: [`AndersonHistory`](@ref) of this loop
    - Y: RMS yield residual of the pass (Pa)
    - dt: time step of the pass (s)
    - npasses: number of passes without progress that stops the loop

# Returns

    - true when the loop must stop

# Throws

    - DomainError: `npasses < 1`
"""
function anderson_stall_record!(h::AndersonHistory, Y::Real, dt::Real, npasses::Integer)
    (1 <= npasses <= typemax(Int)) ||
        throw(DomainError(npasses, "npasses must be in 1:typemax(Int)"))
    if anderson_dt_changed(dt, h.dt)
        h.best = Inf
        h.nstall = 0
    end
    h.dt = dt
    improved = if isinf(h.best)
        isfinite(Y)
    elseif h.best > 0.0
        isfinite(Y) && (h.best - Y) / h.best > 1.0e-12
    else
        false
    end
    if improved
        h.best = Float64(Y)
        h.nstall = 0
        return false
    end
    h.nstall < typemax(Int) && (h.nstall += 1)
    return h.nstall >= npasses
end

"""
    anderson_pack_viscosity!(s, ETA, ETA0, YNY) -> s

Pack nodal viscosities as `s = log(min(1, ETA / ETA0))`: exactly 0 on a node that does
not yield, at most `-2e-12` on a yielding node (also where the yield viscosity is clamped
to `etamin` at or above `ETA0`).

# Arguments

    - s: packed values, overwritten
    - ETA: viscosity (Pa s)
    - ETA0: viscosity without yielding (Pa s)
    - YNY: yield flag

# Returns

    - s

# Throws

    - DimensionMismatch: arrays of different lengths
"""
function anderson_pack_viscosity!(s::AbstractVector{Float64}, ETA, ETA0, YNY)
    length(s) == length(ETA) == length(ETA0) == length(YNY) ||
        throw(DimensionMismatch("s, ETA, ETA0 and YNY must have the same length"))
    @inbounds for k in 1:length(s)
        sk = ETA[k] < ETA0[k] ? log(ETA[k] / ETA0[k]) : 0.0
        s[k] = YNY[k] != 0 ? min(sk, -2.0e-12) : sk
    end
    return s
end

"""
    _joint_viscosity(s, eta0, etamin, etamax) -> Float64

Viscosity of a basic node with the log state `s = ln(eta / eta0)`. A node with
`s >= -1e-12` does not yield and has `eta0`; a yielding node has
`clamp(eta0 exp(s), etamin, max(etamin, min(etamax, eta0)))`.

# Arguments

    - s: log viscosity ratio (-)
    - eta0: viscosity without yielding (Pa s)
    - etamin, etamax: viscosity limits of a yielding node (Pa s)

# Returns

    - viscosity (Pa s)
"""
@inline function _joint_viscosity(s, eta0, etamin, etamax)
    s < -1.0e-12 || return eta0
    return clamp(eta0 * exp(s), etamin, max(etamin, min(etamax, eta0)))
end

"""
    anderson_unpack_viscosity!(ETA, YNY, YNY_inv_ETA, s, ETA0, etamin, etamax) -> ETA

Inverse of [`anderson_pack_viscosity!`](@ref) with the yield rule of the plastic loop: a node
with `s >= -1e-12` does not yield and gets `ETA0`; any other node yields, with
`ETA = clamp(ETA0 exp(s), etamin, max(etamin, min(etamax, ETA0)))`, so a yielding node
reaches `etamin` also where `ETA0 <= etamin`.

# Arguments

    - ETA: viscosity (Pa s), overwritten
    - YNY: yield flag, overwritten
    - YNY_inv_ETA: `YNY / ETA` (1 / (Pa s)), overwritten
    - s: packed values
    - ETA0: viscosity without yielding (Pa s)
    - etamin: lower viscosity limit (Pa s)
    - etamax: upper viscosity limit (Pa s)

# Returns

    - ETA

# Throws

    - DimensionMismatch: arrays of different lengths
"""
function anderson_unpack_viscosity!(ETA, YNY, YNY_inv_ETA, s, ETA0, etamin, etamax)
    n = length(s)
    length(ETA) == n && length(YNY) == n && length(YNY_inv_ETA) == n && length(ETA0) == n ||
        throw(DimensionMismatch("viscosity arrays must have the length of s"))
    @inbounds for k in 1:n
        if s[k] < -1.0e-12
            e = _joint_viscosity(s[k], ETA0[k], etamin, etamax)
            ETA[k] = e
            YNY[k] = true
            YNY_inv_ETA[k] = 1.0 / e
        else
            ETA[k] = ETA0[k]
            YNY[k] = false
            YNY_inv_ETA[k] = 0.0
        end
    end
    return ETA
end

"""
    anderson_pack_resistance!(s, r_eff, r_base, r_floor, i_rng, j_rng) -> s

Pack face Darcy resistances as `s = log(clamp(r_eff, r_floor, max(r_base, r_floor)) / r_base)`
on active internal faces `(i in i_rng, j in j_rng)` where `r_base` is finite and positive,
writing `0.0` elsewhere.

# Arguments
- `s`: packed log-resistance vector of length `length(r_base)`, overwritten
- `r_eff`: effective face resistance matrix [Pa s / m^2]
- `r_base`: baseline unfractured face resistance matrix [Pa s / m^2]
- `r_floor`: minimum allowed hydrofractured resistance `rx_floor_prefactor / k_frac_max` [Pa s / m^2]
- `i_rng`, `j_rng`: active internal face index ranges

# Returns
- `s`

# Throws
- `DimensionMismatch`: matrix sizes or packed length mismatch
- `DomainError`: `r_floor` is not finite and positive
"""
function anderson_pack_resistance!(
    s::AbstractVector{Float64},
    r_eff::AbstractMatrix{Float64},
    r_base::AbstractMatrix{Float64},
    r_floor::Real,
    i_rng::AbstractUnitRange{Int},
    j_rng::AbstractUnitRange{Int},
)
    size(r_eff) == size(r_base) || throw(
        DimensionMismatch("r_eff size $(size(r_eff)) differs from r_base $(size(r_base))"),
    )
    length(s) == length(r_base) || throw(
        DimensionMismatch("s length $(length(s)) differs from r_base $(length(r_base))")
    )
    rf = Float64(r_floor)
    (isfinite(rf) && rf > 0.0) ||
        throw(DomainError(r_floor, "r_floor must be finite and positive"))
    fill!(s, 0.0)
    ny = size(r_base, 1)
    @inbounds for j in j_rng, i in i_rng
        r0 = r_base[i, j]
        re = r_eff[i, j]
        if isfinite(r0) && r0 > 0.0 && isfinite(re) && re > 0.0
            r_hi = max(r0, rf)
            rc = clamp(re, rf, r_hi)
            s[(j - 1) * ny + i] = log(rc / r0)
        end
    end
    return s
end

"""
    anderson_unpack_resistance!(r_eff, s, r_base, r_floor, i_rng, j_rng) -> r_eff

Inverse of [`anderson_pack_resistance!`](@ref): reconstruct `r_eff` from packed log-ratios
`s` on active internal faces `(i in i_rng, j in j_rng)`, clamping each face to the exact
reachable hydrofracture range `[r_floor, max(r_base, r_floor)]` and preserving `r_base` on
all ghost, boundary, and non-positive faces.

# Arguments
- `r_eff`: effective face resistance matrix [Pa s / m^2], overwritten
- `s`: packed log-resistance vector of length `length(r_base)`
- `r_base`: baseline unfractured face resistance matrix [Pa s / m^2]
- `r_floor`: minimum allowed hydrofractured resistance [Pa s / m^2]
- `i_rng`, `j_rng`: active internal face index ranges

# Returns
- `r_eff`

# Throws
- `DimensionMismatch`: matrix sizes or packed length mismatch
- `DomainError`: `r_floor` is not finite and positive
"""
function anderson_unpack_resistance!(
    r_eff::AbstractMatrix{Float64},
    s::AbstractVector{Float64},
    r_base::AbstractMatrix{Float64},
    r_floor::Real,
    i_rng::AbstractUnitRange{Int},
    j_rng::AbstractUnitRange{Int},
)
    size(r_eff) == size(r_base) || throw(
        DimensionMismatch("r_eff size $(size(r_eff)) differs from r_base $(size(r_base))"),
    )
    length(s) == length(r_base) || throw(
        DimensionMismatch("s length $(length(s)) differs from r_base $(length(r_base))")
    )
    rf = Float64(r_floor)
    (isfinite(rf) && rf > 0.0) ||
        throw(DomainError(r_floor, "r_floor must be finite and positive"))
    copyto!(r_eff, r_base)
    ny = size(r_base, 1)
    @inbounds for j in j_rng, i in i_rng
        r0 = r_base[i, j]
        if isfinite(r0) && r0 > 0.0
            r_hi = max(r0, rf)
            sk = clamp(s[(j - 1) * ny + i], log(rf / r0), log(r_hi / r0))
            r_eff[i, j] = clamp(r0 * exp(sk), rf, r_hi)
        end
    end
    return r_eff
end

"""
    active_darcy_face_ranges(Ny1, Nx1) -> NTuple{4,UnitRange{Int}}

Return `(ix_rng, jx_rng, iy_rng, jy_rng)` for active internal Darcy faces on a `(Ny1, Nx1)`
staggered pressure grid: x-faces `(2:(Ny1 - 1), 2:(Nx1 - 2))` and y-faces
`(2:(Ny1 - 2), 2:(Nx1 - 1))`.

# Arguments
- `Ny1`, `Nx1`: staggered grid dimensions (`Ny + 1`, `Nx + 1`)

# Returns
- `NTuple{4,UnitRange{Int}}`: `(ix_rng, jx_rng, iy_rng, jy_rng)`
"""
@inline function active_darcy_face_ranges(Ny1::Int, Nx1::Int)
    return (2:(Ny1 - 1), 2:(Nx1 - 2), 2:(Ny1 - 2), 2:(Nx1 - 1))
end

"""
    _stable_log_ratio(a, b) -> Float64

Compute `log(a / b)` for finite strictly positive `a` and `b` using `log1p((a - b) / b)`
when `0.5 < a / b < 2.0` to preserve nearby relative differences and `log(a) - log(b)`
otherwise to avoid quotient overflow or underflow.

# Arguments
- `a`, `b`: finite strictly positive scalars

# Returns
- `Float64`: `log(a / b)`
"""
@inline function _stable_log_ratio(a::Float64, b::Float64)::Float64
    r = a / b
    return (0.5 < r < 2.0) ? log1p((a - b) / b) : (log(a) - log(b))
end

"""
    hydrofracture_resistance_residual(rx_raw, ry_raw, rx_cur, ry_cur, RX, RY) -> Float64

Maximum log-ratio discrepancy `max |log(r_raw / r_cur)|` between post-solve target
hydrofracture resistances (`rx_raw`, `ry_raw`) and the effective resistances assembled into
the Stokes-Darcy matrix (`rx_cur`, `ry_cur`), evaluated strictly over active internal Darcy
faces ([`active_darcy_face_ranges`](@ref)) where baseline `RX` or `RY` is finite and
positive. Returns `Inf` if any active face carries a non-finite `r_raw` or `r_cur`.

# Arguments
- `rx_raw`, `ry_raw`: target resistances evaluated from post-solve `(pr, pf)` [Pa s / m^2]
- `rx_cur`, `ry_cur`: effective resistances used in the matrix solve [Pa s / m^2]
- `RX`, `RY`: baseline unfractured face resistances [Pa s / m^2]

# Returns
- `Float64`: maximum `|log(r_raw / r_cur)|` across active internal Darcy faces [-]

# Throws
- `DimensionMismatch`: mismatched array dimensions
"""
function hydrofracture_resistance_residual(
    rx_raw::AbstractMatrix{Float64},
    ry_raw::AbstractMatrix{Float64},
    rx_cur::AbstractMatrix{Float64},
    ry_cur::AbstractMatrix{Float64},
    RX::AbstractMatrix{Float64},
    RY::AbstractMatrix{Float64},
)::Float64
    sz = size(RX)
    (
        size(rx_raw) == sz &&
        size(ry_raw) == sz &&
        size(rx_cur) == sz &&
        size(ry_cur) == sz &&
        size(RY) == sz
    ) || throw(DimensionMismatch("all resistance matrices must share size $sz"))
    Ny1, Nx1 = sz
    ix_rng, jx_rng, iy_rng, jy_rng = active_darcy_face_ranges(Ny1, Nx1)
    dmax = 0.0
    @inbounds for j in jx_rng, i in ix_rng
        r0 = RX[i, j]
        if isfinite(r0) && r0 > 0.0
            rc = rx_cur[i, j]
            rr = rx_raw[i, j]
            (isfinite(rc) && isfinite(rr)) || return Inf
            if rc > 0.0 && rr > 0.0
                d = abs(_stable_log_ratio(rr, rc))
                d > dmax && (dmax = d)
            end
        end
    end
    @inbounds for j in jy_rng, i in iy_rng
        r0 = RY[i, j]
        if isfinite(r0) && r0 > 0.0
            rc = ry_cur[i, j]
            rr = ry_raw[i, j]
            (isfinite(rc) && isfinite(rr)) || return Inf
            if rc > 0.0 && rr > 0.0
                d = abs(_stable_log_ratio(rr, rc))
                d > dmax && (dmax = d)
            end
        end
    end
    return dmax
end

"""
Pre-allocated state for per-component adaptive sign-flip trust-radius log-relaxation
in the coupled hydrofracture-plasticity fixed-point loop.

$(FIELDS)

# Arguments
- `n::Integer`: state vector length (`>= 0`)
- `shrink::Real`: sign-flip damping multiplier in `(0, 1)` (default `0.65`)
- `grow::Real`: same-sign damping multiplier `> 1` (default `1.25`)
- `bisect_tol::Real`: minimum realized step magnitude for bracket bisection `> 0` (default `1e-12`)
- `rescue_after::Integer`: stalled pass count before rescue mode activates (`>= 1`, default `typemax(Int)` disables rescue)
- `lambda_max::Real`: heuristic moving-target residual-slope limit in rescue mode (`> 0`, `Inf` allowed, default `Inf`)

# Returns
- `AdaptiveRelaxationState`

# Throws
- `DomainError`: invalid `n`, `shrink`, `grow`, `bisect_tol`, `rescue_after`, or `lambda_max`
"""
mutable struct AdaptiveRelaxationState
    x::Vector{Float64}
    x_prev::Vector{Float64}
    g::Vector{Float64}
    xn::Vector{Float64}
    f_prev::Vector{Float64}
    dx::Vector{Float64}
    beta::Vector{Float64}
    beta_init::Vector{Float64}
    beta_min::Vector{Float64}
    beta_max::Vector{Float64}
    cap::Vector{Float64}
    step_cap::Vector{Float64}
    same_count::Vector{Int}
    flips::Vector{Int}
    flip_decay::Vector{Float64}
    decay_floor::Vector{Float64}
    shrink::Float64
    grow::Float64
    bisect_tol::Float64
    rescue_after::Int
    lambda_max::Float64
    has_prev::Bool
    pending::Bool
    rescue::Bool
    rescue_sig::Vector{Float64}
    merit_finite::Bool
    best::Float64
    nstall::Int
    dt::Float64

    function AdaptiveRelaxationState(
        n::Integer;
        shrink::Real=0.65,
        grow::Real=1.25,
        bisect_tol::Real=1.0e-12,
        rescue_after::Integer=typemax(Int),
        lambda_max::Real=Inf,
    )
        n >= 0 || throw(DomainError(n, "state length n must be non-negative"))
        sh = Float64(shrink)
        gr = Float64(grow)
        bt = Float64(bisect_tol)
        (1 <= rescue_after <= typemax(Int)) ||
            throw(DomainError(rescue_after, "rescue_after must be in 1:typemax(Int)"))
        ra = Int(rescue_after)
        lm = Float64(lambda_max)
        (isfinite(sh) && 0.0 < sh < 1.0) ||
            throw(DomainError(shrink, "shrink must be finite and in (0, 1)"))
        (isfinite(gr) && gr > 1.0) ||
            throw(DomainError(grow, "grow must be finite and > 1"))
        (isfinite(bt) && bt > 0.0) ||
            throw(DomainError(bisect_tol, "bisect_tol must be finite and > 0"))
        (
            (isfinite(lambda_max) && isfinite(lm) && lm > 0.0) ||
            (isinf(lambda_max) && lambda_max > 0)
        ) || throw(
            DomainError(
                lambda_max,
                "lambda_max must be positive and either finite in Float64 or Inf",
            ),
        )
        ni = Int(n)
        return new(
            zeros(Float64, ni),
            zeros(Float64, ni),
            zeros(Float64, ni),
            zeros(Float64, ni),
            zeros(Float64, ni),
            zeros(Float64, ni),
            ones(Float64, ni),
            ones(Float64, ni),
            fill(1.0e-3, ni),
            ones(Float64, ni),
            fill(1.5, ni),
            fill(1.5, ni),
            zeros(Int, ni),
            zeros(Int, ni),
            ones(Float64, ni),
            ones(Float64, ni),
            sh,
            gr,
            bt,
            ra,
            lm,
            false,
            false,
            false,
            zeros(Float64, 1),
            false,
            Inf,
            0,
            NaN,
        )
    end
end

"""
    _adaptive_cap_floor(cj) -> Float64

Return the minimum non-bisection trust-radius floor for component cap `cj`.

# Arguments
- `cj`: component residual cap `> 0`

# Returns
- `Float64`: `min(cj, max(1e-8, 1e-4 * cj))`

# Throws
- Nothing
"""
@inline function _adaptive_cap_floor(cj::Float64)::Float64
    return min(cj, max(1.0e-8, 1.0e-4 * cj))
end

"""
    _slope_within_limit(fk, fp, adx, lmax) -> Bool

Return `true` when `|fk - fp| / adx <= lmax` without floating-point overflow on finite
operands (`lmax == Inf` always returns `true`).

# Arguments
- `fk`, `fp`: finite current and previous residuals
- `adx`: strictly positive realized step magnitude `|dx|`
- `lmax`: positive residual-slope threshold (`Inf` disables the check)

# Returns
- `Bool`

# Throws
- Nothing
"""
@inline function _slope_within_limit(
    fk::Float64, fp::Float64, adx::Float64, lmax::Float64
)::Bool
    isinf(lmax) && return true
    df = fk - fp
    if isfinite(df)
        return abs(df) / adx <= lmax
    end
    # fk and fp are finite with opposite signs; halving avoids Inf - Inf or Inf <= Inf.
    return (abs(0.5 * fk - 0.5 * fp) / adx) <= 0.5 * lmax
end

"""
    _rescue_ceilings(bmin, bmax, cj, cap_floor, fdecay, dfloor, flips) -> Tuple{Float64,Float64}

Compute the clamped rescue-mode growth ceilings `(ceil_beta, ceil_cap)` after `flips`
rescue-mode sign reversals (exponent clamped to `[0, 45]`).

# Arguments
- `bmin`, `bmax`: damping weight bounds
- `cj`, `cap_floor`: residual cap and trust-radius floor
- `fdecay`, `dfloor`: per-flip decay base and minimum ceiling
- `flips`: accumulated rescue-mode sign-flip count

# Returns
- `Tuple{Float64,Float64}`: `(ceil_beta, ceil_cap)`

# Throws
- Nothing
"""
@inline function _rescue_ceilings(
    bmin::Float64,
    bmax::Float64,
    cj::Float64,
    cap_floor::Float64,
    fdecay::Float64,
    dfloor::Float64,
    flips::Int,
)::Tuple{Float64,Float64}
    d = fdecay^clamp(flips, 0, 45)
    ceil_beta = clamp(max(dfloor, bmax * d), bmin, bmax)
    ceil_cap = clamp(max(dfloor, cj * d), cap_floor, cj)
    return (ceil_beta, ceil_cap)
end

"""
    _clear_adaptive_relax_history!(st) -> st

Clear damping, trust-radius, iterate-history, flip, rescue, and stagnation fields in `st`
without changing `st.dt`.

# Arguments
- `st`: [`AdaptiveRelaxationState`](@ref) to clear

# Returns
- `st`

# Throws
- Nothing
"""
function _clear_adaptive_relax_history!(st::AdaptiveRelaxationState)
    st.beta .= st.beta_init
    st.step_cap .= st.cap
    fill!(st.dx, 0.0)
    fill!(st.x_prev, 0.0)
    fill!(st.f_prev, 0.0)
    fill!(st.same_count, 0)
    fill!(st.flips, 0)
    st.has_prev = false
    st.pending = false
    st.rescue = false
    st.rescue_sig[1] = 0.0
    st.merit_finite = false
    st.best = Inf
    st.nstall = 0
    return st
end

"""
    reset_adaptive_relax!(st) -> st

Validate per-component bounds (`0 < beta_min <= beta_init <= beta_max <= 1`, `cap > 0`,
`flip_decay` and `decay_floor` in `(0, 1]`, `rescue_after >= 1`, `lambda_max > 0`) and
reset damping, trust-radius caps, flip counts, rescue flags, and stagnation tracking in `st`.

# Arguments
- `st`: [`AdaptiveRelaxationState`](@ref) to reset

# Returns
- `st`

# Throws
- `DomainError`: invalid entry in bounds, rescue decay arrays, `rescue_after`, or `lambda_max`
"""
function reset_adaptive_relax!(st::AdaptiveRelaxationState)
    st.rescue_after >= 1 ||
        throw(DomainError(st.rescue_after, "rescue_after must be at least 1"))
    (!isnan(st.lambda_max) && st.lambda_max > 0.0) ||
        throw(DomainError(st.lambda_max, "lambda_max must be positive and not NaN"))
    @inbounds for j in eachindex(
        st.beta_min, st.beta_init, st.beta_max, st.cap, st.flip_decay, st.decay_floor
    )
        bmin = st.beta_min[j]
        binit = st.beta_init[j]
        bmax = st.beta_max[j]
        cj = st.cap[j]
        fdec = st.flip_decay[j]
        dfl = st.decay_floor[j]
        (
            isfinite(bmin) &&
            isfinite(binit) &&
            isfinite(bmax) &&
            0.0 < bmin <= binit <= bmax <= 1.0
        ) || throw(
            DomainError(
                (bmin, binit, bmax),
                "damping bounds must be finite with 0 < beta_min <= beta_init <= beta_max <= 1",
            ),
        )
        (isfinite(cj) && cj > 0.0) ||
            throw(DomainError(cj, "cap entries must be finite and positive"))
        (isfinite(fdec) && 0.0 < fdec <= 1.0) ||
            throw(DomainError(fdec, "flip_decay entries must be finite and in (0, 1]"))
        (isfinite(dfl) && 0.0 < dfl <= 1.0) ||
            throw(DomainError(dfl, "decay_floor entries must be finite and in (0, 1]"))
    end
    _clear_adaptive_relax_history!(st)
    st.dt = NaN
    return st
end

"""
    _adaptive_relax_aliases(xnext, st, G) -> Bool

Return `true` when `xnext` shares memory with `G` or any read/preserved buffer in `st`,
or when `G` shares memory with any buffer mutated during the sweep.

# Arguments
- `xnext`: output iterate buffer
- `st`: [`AdaptiveRelaxationState`](@ref)
- `G`: fixed-point map evaluation buffer

# Returns
- `Bool`
"""
@inline function _adaptive_relax_aliases(
    xnext::AbstractVector{Float64}, st::AdaptiveRelaxationState, G::AbstractVector{Float64}
)::Bool
    return Base.mightalias(xnext, G) ||
           Base.mightalias(G, st.f_prev) ||
           Base.mightalias(G, st.x_prev) ||
           Base.mightalias(G, st.dx) ||
           Base.mightalias(G, st.beta) ||
           Base.mightalias(G, st.step_cap) ||
           Base.mightalias(G, st.same_count) ||
           Base.mightalias(G, st.flips) ||
           Base.mightalias(G, st.rescue_sig) ||
           Base.mightalias(xnext, st.x) ||
           Base.mightalias(xnext, st.x_prev) ||
           Base.mightalias(xnext, st.f_prev) ||
           Base.mightalias(xnext, st.dx) ||
           Base.mightalias(xnext, st.beta) ||
           Base.mightalias(xnext, st.beta_init) ||
           Base.mightalias(xnext, st.beta_min) ||
           Base.mightalias(xnext, st.beta_max) ||
           Base.mightalias(xnext, st.cap) ||
           Base.mightalias(xnext, st.step_cap) ||
           Base.mightalias(xnext, st.same_count) ||
           Base.mightalias(xnext, st.flips) ||
           Base.mightalias(xnext, st.flip_decay) ||
           Base.mightalias(xnext, st.decay_floor) ||
           Base.mightalias(xnext, st.rescue_sig)
end

"""
    adaptive_relax_step!(xnext, st, G) -> Bool

Compute one per-component adaptive sign-flip trust-radius relaxation step from `st.x`
toward `G`, writing the trial iterate into `xnext` (callers normally pass `st.xn`).

On a residual sign flip, component `j` shrinks `beta[j]` by `st.shrink` (floored at
`beta_min[j]`). When the previous realized step `dx[j]` overshot the root
(`|dx[j]| > bisect_tol` with `dx[j]` and `fk` of opposite sign), it bisects the bracket via
`step = -0.5 * dx[j]` and tightens `step_cap[j]`; otherwise it halves `step_cap[j]` down to
`min(cap[j], max(1e-8, 1e-4 * cap[j]))` and takes a capped damped step. Consecutive
same-sign comparisons (`same_count >= 2`) expand `step_cap[j]` and `beta[j]` toward
`cap[j]` and `beta_max[j]`.

When `st.rescue_after < typemax(Int)`, `st.merit_finite` is `true`, and
`st.nstall >= st.rescue_after`, rescue mode latches on until reset, a non-finite fallback,
or a `dt` change. In rescue mode,
sign flips increment `flips[j]` (zero before rescue), the first rescue reversal keeps
ordinary bracket bisection while from the second rescue reversal onward bisection requires
the overflow-safe heuristic slope check `|fk - f_prev| / |dx[j]| <= lambda_max`,
non-bisection flips preserve inherited sub-floor radii (`min(cap_floor, step_cap[j])`),
growth ceilings decay as `flip_decay[j]^clamp(flips[j], 0, 45)` down to `decay_floor[j]`
(clamped to valid bounds), and `rescue_sig[1]` increments by `1.0` at most once per pass
on activation or when an effective ceiling strictly decreases. Non-finite inputs or trial
overflows clear relaxation, flip, rescue, and stagnation history and return `false`.

Callers must unpack `xnext`, apply physical clamps, re-pack into `st.x`, and call
[`adaptive_relax_commit!`](@ref) before the next step.

# Arguments
- `xnext`: 1-based output iterate buffer (such as `st.xn`), overwritten
- `st`: [`AdaptiveRelaxationState`](@ref) holding current state `st.x` and per-component bounds
- `G`: 1-based fixed-point map evaluation `G(st.x)` (such as `st.g`)

# Returns
- `Bool`: `true` on a valid finite update, `false` when `G`, `st.x`, `G - st.x`, or the trial iterate has non-finite entries

# Throws
- `ArgumentError`: non-1-based indexing, buffer aliasing on `xnext` or `G`, or a prior step was not committed
- `DimensionMismatch`: `xnext` or `G` length differs from `length(st.x)`
"""
function adaptive_relax_step!(
    xnext::AbstractVector{Float64}, st::AdaptiveRelaxationState, G::AbstractVector{Float64}
)::Bool
    Base.require_one_based_indexing(xnext, G)
    n = length(st.x)
    length(xnext) == n && length(G) == n ||
        throw(DimensionMismatch("xnext and G must match state length $n"))
    _adaptive_relax_aliases(xnext, st, G) && throw(
        ArgumentError(
            "xnext or G must not share memory with mutated or preserved st buffers"
        ),
    )
    st.pending && throw(
        ArgumentError("previous adaptive_relax_step! must be committed before stepping")
    )
    finite_ok = true
    @inbounds for j in 1:n
        xj = st.x[j]
        gj = G[j]
        if !(isfinite(xj) && isfinite(gj) && isfinite(gj - xj))
            finite_ok = false
            break
        end
    end
    if !finite_ok
        _clear_adaptive_relax_history!(st)
        copyto!(xnext, st.x)
        return false
    end
    sig_bump = false
    if !st.rescue &&
        st.rescue_after != typemax(Int) &&
        st.merit_finite &&
        st.nstall >= st.rescue_after
        st.rescue = true
        sig_bump = true
    end
    in_rescue = st.rescue
    @inbounds for j in 1:n
        xj = st.x[j]
        fk = G[j] - xj
        fp = st.f_prev[j]
        opp_res = (fk > 0.0 && fp < 0.0) || (fk < 0.0 && fp > 0.0)
        same_res = (fk > 0.0 && fp > 0.0) || (fk < 0.0 && fp < 0.0)
        use_bisect = false
        dxj = st.dx[j]
        if st.has_prev && opp_res
            st.same_count[j] = 0
            st.beta[j] = max(st.beta_min[j], st.shrink * st.beta[j])
            cap_floor = _adaptive_cap_floor(st.cap[j])
            f_new = st.flips[j]
            if in_rescue
                f_old = st.flips[j]
                f_new = f_old < typemax(Int) ? f_old + 1 : f_old
                st.flips[j] = f_new
                if st.flip_decay[j] < 1.0 && 0 <= f_old < 45
                    cb_old, cc_old = _rescue_ceilings(
                        st.beta_min[j],
                        st.beta_max[j],
                        st.cap[j],
                        cap_floor,
                        st.flip_decay[j],
                        st.decay_floor[j],
                        f_old,
                    )
                    cb_new, cc_new = _rescue_ceilings(
                        st.beta_min[j],
                        st.beta_max[j],
                        st.cap[j],
                        cap_floor,
                        st.flip_decay[j],
                        st.decay_floor[j],
                        f_new,
                    )
                    (cb_new < cb_old || cc_new < cc_old) && (sig_bump = true)
                end
            end
            opp_dx = (dxj > 0.0 && fk < 0.0) || (dxj < 0.0 && fk > 0.0)
            adx = abs(dxj)
            if adx > st.bisect_tol &&
                opp_dx &&
                (!in_rescue || f_new < 2 || _slope_within_limit(fk, fp, adx, st.lambda_max))
                use_bisect = true
                st.step_cap[j] = min(st.step_cap[j], abs(-0.5 * dxj))
            else
                flip_floor = in_rescue ? min(cap_floor, st.step_cap[j]) : cap_floor
                st.step_cap[j] = max(flip_floor, 0.5 * st.step_cap[j])
            end
        elseif st.has_prev && same_res
            sc = st.same_count[j]
            sc_new = sc < typemax(Int) ? sc + 1 : sc
            st.same_count[j] = sc_new
            if sc_new >= 2
                if in_rescue
                    cap_floor = _adaptive_cap_floor(st.cap[j])
                    ceil_beta, ceil_cap = _rescue_ceilings(
                        st.beta_min[j],
                        st.beta_max[j],
                        st.cap[j],
                        cap_floor,
                        st.flip_decay[j],
                        st.decay_floor[j],
                        st.flips[j],
                    )
                    st.step_cap[j] = min(ceil_cap, 1.5 * st.step_cap[j])
                    st.beta[j] = min(ceil_beta, st.grow * st.beta[j])
                else
                    st.step_cap[j] = min(st.cap[j], 1.5 * st.step_cap[j])
                    st.beta[j] = min(st.beta_max[j], st.grow * st.beta[j])
                end
            end
        elseif st.has_prev
            st.same_count[j] = 0
        end
        step_j = if use_bisect
            -0.5 * dxj
        else
            sign(fk) * min(st.step_cap[j], st.beta[j] * min(abs(fk), st.cap[j]))
        end
        trial_j = xj + step_j
        if !isfinite(trial_j)
            _clear_adaptive_relax_history!(st)
            copyto!(xnext, st.x)
            return false
        end
        st.f_prev[j] = fk
        st.x_prev[j] = xj
        xnext[j] = trial_j
    end
    sig_bump && (st.rescue_sig[1] += 1.0)
    st.has_prev = true
    st.pending = true
    return true
end

"""
    adaptive_relax_commit!(st) -> st

Record the realized step `st.dx .= st.x .- st.x_prev` after external physical clamping
and re-packing into `st.x`, clearing the pending step guard.

# Arguments
- `st`: [`AdaptiveRelaxationState`](@ref) with updated `st.x`

# Returns
- `st`

# Throws
- `ArgumentError`: called when no step from [`adaptive_relax_step!`](@ref) is pending
"""
function adaptive_relax_commit!(st::AdaptiveRelaxationState)
    st.pending || throw(
        ArgumentError(
            "adaptive_relax_commit! called without a pending adaptive_relax_step!"
        ),
    )
    @inbounds for j in eachindex(st.dx, st.x, st.x_prev)
        st.dx[j] = st.x[j] - st.x_prev[j]
    end
    st.pending = false
    return st
end

"""
    adaptive_relax_stall_record!(st, merit, dt, npasses) -> Bool

Count consecutive passes without strictly more than `1e-12` cumulative relative reduction
below the last qualifying best `merit`. Initial registration from an unset `st.dt = NaN`
records `dt` without clearing committed relaxation history; subsequent `dt` changes beyond
the relative `1e-12` threshold of [`anderson_dt_changed`](@ref) clear all relaxation,
damping, trust-radius, flip, rescue, and stagnation history in `st` before recording the
new merit.

# Arguments
- `st`: [`AdaptiveRelaxationState`](@ref) of this loop
- `merit`: dimensionless loop merit (non-negative; `NaN` or `Inf` counts as non-improving and keeps rescue disabled until a finite merit is recorded)
- `dt`: active time step [s] (finite and strictly positive)
- `npasses`: pass count without progress that stops the loop (`1:typemax(Int)`)

# Returns
- `Bool`: `true` when `st.nstall >= npasses`

# Throws
- `ArgumentError`: called while a prior [`adaptive_relax_step!`](@ref) has not been committed
- `DomainError`: `npasses` outside `1:typemax(Int)`, `dt` not finite and positive, or `merit < 0`
"""
function adaptive_relax_stall_record!(
    st::AdaptiveRelaxationState, merit::Real, dt::Real, npasses::Integer
)::Bool
    !st.pending || throw(
        ArgumentError(
            "adaptive_relax_stall_record! called with a pending adaptive_relax_step!"
        ),
    )
    (1 <= npasses <= typemax(Int)) ||
        throw(DomainError(npasses, "npasses must be in 1:typemax(Int)"))
    dt_f = Float64(dt)
    (isfinite(dt_f) && dt_f > 0.0) ||
        throw(DomainError(dt, "dt must be finite and strictly positive in Float64"))
    !(merit < 0.0) || throw(DomainError(merit, "merit must be non-negative"))
    m_f = Float64(merit)
    (isfinite(merit) && !isfinite(m_f)) &&
        throw(DomainError(merit, "finite merit overflows Float64"))
    (merit > 0.0 && iszero(m_f)) &&
        throw(DomainError(merit, "positive merit underflows Float64"))
    if !isnan(st.dt) && anderson_dt_changed(dt_f, st.dt)
        _clear_adaptive_relax_history!(st)
    end
    st.dt = dt_f
    if !isfinite(m_f)
        st.merit_finite = false
        st.nstall < typemax(Int) && (st.nstall += 1)
        return st.nstall >= npasses
    end
    st.merit_finite = true
    improved = if isinf(st.best)
        true
    elseif st.best > 0.0
        (st.best - merit) / st.best > 1.0e-12
    else
        false
    end
    if improved
        st.best = m_f
        st.nstall = 0
        return false
    end
    st.nstall < typemax(Int) && (st.nstall += 1)
    return st.nstall >= npasses
end

"""
Compare two arrays of identical sizes element-wise and fill a third array with the larger value if positive and zero otherwise.

$(SIGNATURES)

# Details

    - A: first array
    - B: second array
    - C: result array

# Returns

    - nothing
"""
function positive_max!(A, B, C)
    @inbounds for i in eachindex(A)
        C[i] = max(0, ifelse(A[i] > B[i], A[i], B[i]))
    end
    return nothing
end # function positive_max

"""
Decide next pass plastic iteration time step, viscoplastic viscosity,
and basic node yielding status.

$(SIGNATURES)

# Details:

    - ETA: viscoplastic viscosity at basic nodes
    - ETA5: plastic iterations viscoplastic viscosity at basic nodes
    - ETA00: previous time step viscoplastic viscosity at basic nodes
    - YNY: plastic yielding status at basic nodes 
    - YNY5: plastic iterations plastic yielding status at basic nodes
    - YNY00: previous time step plastic yielding status at basic nodes
    - YNY_inv_ETA: inverse of plastic viscosity at yielding basic nodes
    - dt: current time step
    - iplast: current plastic iteration counter

# Returns

    - dt: adjusted next time step
"""
function finalize_plastic_iteration_pass!(
    ETA,
    ETA5,
    ETA00,
    YNY,
    YNY5,
    YNY00,
    YNY_inv_ETA,
    dt,
    iplast;
    dtstep::Int=200,
    dtcoefdn::Real=0.5,
)
    ETA .= ETA5
    YNY .= YNY5
    @views @. YNY_inv_ETA = YNY / ETA
    return dt
end # function finalize_plastic_iteration_pass

"""
Second stress invariant at basic node `(i, j)` from the P-node stresses around it.

$(SIGNATURES)

`J2 = SXY^2 + avg(SXX)^2 + (3/4) avg(S33)^2`, the 3-D form for `tau_xx = SXX - S33/2`,
`tau_yy = -SXX - S33/2`, `tau_33 = S33`.

# Arguments
- `i`, `j`: basic node index
- `SXX`, `S33`: P-node stresses [Pa]; `S33 = nothing` drops the out-of-plane part
- `SXY`: basic-node shear stress [Pa]

# Returns
- `sqrt(J2)` [Pa]
"""
@inline function _basic_node_sii(i, j, SXX, SXY, S33)
    j2 = SXY[i, j]^2 + grid_average(i, j, SXX)^2
    S33 === nothing || (j2 += 0.75 * grid_average(i, j, S33)^2)
    return sqrt(j2)
end

"""
Out-of-plane deviatoric stress `S33` of the spherical slice and the 3-D invariants.

$(SIGNATURES)

At each interior P node, `eps_33` is the weighted divergence of the continuity row minus
the 2-D divergence, `E33' = (2 eps_33 - eps_xx - eps_yy) / 3`, and
`S33 = 2 eta_ve E33' + chi S330` with the visco-elastic factors of `SXX`. `EII` and `SII`
get the term `(3/4) E33'^2` and `(3/4) S33^2`. Ghost rows of `S33` copy the interior.

# Arguments
- `g`: grid arrays with `vx`, `vy`, `ETAP`, `GGGP`, `S330`, `S33`, `DS33`, `EXX`, `EXY`,
  `SXX`, `SXY`, `EII`, `SII` (P and basic nodes); `S33`, `DS33`, `EII`, `SII` are written
- `coords`: grid coordinates
- `dt`: time step [s]
- `xcenter`, `ycenter`: planet centre [m]

# Returns
- `nothing`
"""
function _spherical_stress_update!(g, coords, dt; xcenter, ycenter)
    Ny1, Nx1 = size(g.S33)
    dx, dy = coords.dx, coords.dy
    vx, vy = g.vx, g.vy
    @inbounds for j in 2:(Nx1 - 1), i in 2:(Ny1 - 1)
        mW, mE, mN, mS, _ = flow_metric_face_weights(i, j, coords; xcenter, ycenter)
        exx = (vx[i, j] - vx[i, j - 1]) / dx
        eyy = (vy[i, j] - vy[i - 1, j]) / dy
        e33 =
            ((mE - 1) * vx[i, j] - (mW - 1) * vx[i, j - 1]) / dx +
            ((mS - 1) * vy[i, j] - (mN - 1) * vy[i - 1, j]) / dy
        e33d = (2 * e33 - exx - eyy) / 3
        eta, G = g.ETAP[i, j], g.GGGP[i, j]
        g.S33[i, j] =
            2 * eta * e33d * G * dt / (G * dt + eta) + g.S330[i, j] * eta / (G * dt + eta)
        g.DS33[i, j] = g.S33[i, j] - g.S330[i, j]
        g.EII[i, j] = sqrt(
            g.EXX[i, j]^2 + grid_average(i - 1, j - 1, g.EXY)^2 + 0.75 * e33d^2
        )
        g.SII[i, j] = sqrt(
            g.SXX[i, j]^2 + grid_average(i - 1, j - 1, g.SXY)^2 + 0.75 * g.S33[i, j]^2
        )
    end
    S33 = g.S33
    @views S33[1, 2:(Nx1 - 1)] .= S33[2, 2:(Nx1 - 1)]
    @views S33[Ny1, 2:(Nx1 - 1)] .= S33[Ny1 - 1, 2:(Nx1 - 1)]
    @views S33[:, 1] .= S33[:, 2]
    @views S33[:, Nx1] .= S33[:, Nx1 - 1]
    return nothing
end
