"""
Accumulate `val` into sparse matrix slot `(row, col)` while preserving structural zeros on initial assembly.

$(SIGNATURES)

On an `ExtendableSparseMatrix`, `ExtendableSparse.rawupdateindex!` inserts `(row, col)` into
the sparse pattern even when `val == 0.0`. On a finalized `SparseMatrixCSC`, `(row, col)` is
located via binary search in column `col` and incremented in place.

# Arguments
- `L`: target `ExtendableSparseMatrix{Float64,Int64}` or `SparseMatrixCSC{Float64,Int64}`.
- `val`: scalar increment added to `(row, col)`.
- `row`, `col`: 1-based algebraic row and column indices.

# Returns
- `nothing`

# Throws
- `ArgumentError`: if `L` is a `SparseMatrixCSC` and `(row, col)` is absent from its sparsity pattern.
"""
@inline function _add_lse!(
    L::ExtendableSparseMatrix{Float64,Int64}, val::Real, row::Int, col::Int
)
    ExtendableSparse.rawupdateindex!(L, +, Float64(val), row, col)
    return nothing
end

@inline function _add_lse!(L::SparseMatrixCSC{Float64,Int64}, val::Real, row::Int, col::Int)
    (1 <= col <= size(L, 2) && 1 <= row <= size(L, 1)) ||
        throw(ArgumentError("Index ($row, $col) out of bounds for size $(size(L))"))
    @inbounds begin
        lo = Int(L.colptr[col])
        hi = Int(L.colptr[col + 1]) - 1
        idx = searchsortedfirst(L.rowval, Int64(row), lo, hi, Base.Order.Forward)
        if idx > hi || L.rowval[idx] != Int64(row)
            throw(
                ArgumentError(
                    "Missing pre-seeded CSC slot ($row, $col) in SparseMatrixCSC sink"
                ),
            )
        end
        L.nzval[idx] += Float64(val)
    end
    return nothing
end

"""
Compute a deterministic signature of the structural CSC sparsity topology for hydromechanical assembly.
"""
@inline function _hm_pattern_signature(
    Ny1::Int, Nx1::Int, dof::Int, dry_nodes::Union{Nothing,AbstractMatrix{Bool}}
)::UInt64
    dry_nodes === nothing && return hash((Ny1, Nx1, dof, false))
    return hash((Ny1, Nx1, dof, true, dry_nodes))
end

"""
Resolve the planet centre for an assembly; the weighted rows need an explicit centre.

$(SIGNATURES)

# Arguments
- `xcenter`, `ycenter`: planet centre [m], or `nothing`
- `spherical_flow`: whether the continuity rows take the spherical face weights
- `coords`: grid coordinates
- `gridsize`: `(Ny1, Nx1)` of the field arrays

# Returns
- `(xc, yc)`: the centre [m]; 70000.0 for a `nothing` entry with the option off

# Raises
- `ArgumentError` if `spherical_flow = true` and `xcenter` or `ycenter` is `nothing` or not
  finite.
- `DimensionMismatch` if `spherical_flow = true` and `coords` or the lengths of its `yvy`,
  `yp`, `xvx` and `xp` do not match `gridsize`.
"""
function _assembly_centre(xcenter, ycenter, spherical_flow::Bool, coords, gridsize)
    if spherical_flow
        (xcenter === nothing || ycenter === nothing) &&
            throw(ArgumentError("spherical_flow = true needs xcenter and ycenter"))
        (isfinite(xcenter) && isfinite(ycenter)) ||
            throw(ArgumentError("spherical_flow = true needs a finite xcenter and ycenter"))
        lens = (
            length(coords.yvy), length(coords.yp), length(coords.xvx), length(coords.xp)
        )
        (
            gridsize == (coords.Ny1, coords.Nx1) &&
            lens == (gridsize[1], gridsize[1], gridsize[2], gridsize[2])
        ) || throw(
            DimensionMismatch(
                "field size $gridsize does not match coords $((coords.Ny1, coords.Nx1)) " *
                "with yvy, yp, xvx, xp lengths $lens",
            ),
        )
    end
    return (something(xcenter, 70000.0), something(ycenter, 70000.0))
end

"""
Face multipliers (W, E, N, S) of one continuity row; all 1.0 when `spherical_flow` is off.

$(SIGNATURES)

# Arguments
- `i`, `j`: P-cell indices of a continuity row
- `coords`: grid coordinates
- `spherical_flow`: whether the weights apply
- `xc`, `yc`: planet centre [m]

# Returns
- `(mW, mE, mN, mS)`: dimensionless face multipliers

# Raises
- `DomainError` from `flow_metric_face_weights` for invalid face coordinates.
"""
@inline function _continuity_face_weights(i, j, coords, spherical_flow::Bool, xc, yc)
    spherical_flow || return (1.0, 1.0, 1.0, 1.0)
    mW, mE, mN, mS, _ = flow_metric_face_weights(i, j, coords; xcenter=xc, ycenter=yc)
    return (mW, mE, mN, mS)
end

"""
    _dry_node(dry_nodes, i, j) -> Bool

Whether P node `(i, j)` holds dry material: `dry_nodes[i, j]`, or `false` for
`dry_nodes = nothing` (a run with pore water).

# Arguments
- `dry_nodes`: P-node flags of dry material, or `nothing`.
- `i`, `j`: P-node indices.

# Returns
- `Bool`.
"""
@inline _dry_node(dry_nodes, i, j) = dry_nodes !== nothing && @inbounds dry_nodes[i, j]

"""
    _dry_face(dry_nodes, i1, j1, i2, j2) -> Bool

Whether the Darcy face between P nodes `(i1, j1)` and `(i2, j2)` is closed: one of the 2
holds dry material, which carries no Darcy flux.

# Arguments
- `dry_nodes`: P-node flags of dry material, or `nothing`.
- `i1`, `j1`, `i2`, `j2`: indices of the 2 P nodes of the face.

# Returns
- `Bool`.
"""
@inline _dry_face(dry_nodes, i1, j1, i2, j2) =
    _dry_node(dry_nodes, i1, j1) || _dry_node(dry_nodes, i2, j2)

"""
Check the rate of volume loss before the pressure rows are assembled.

# Arguments
- `steam_loss`: Volume lost per current bulk volume per second at P nodes, or `nothing`.
- `dims`: Dimensions of the pressure grid.
- `dry_nodes`: Flags for nodes without water, or `nothing`.
- `dt`: Step duration [s].

# Returns
- `nothing` for an admissible source.

# Throws
- `DimensionMismatch` for different grid sizes.
- `DomainError` for an invalid rate, invalid step or loss of the entire cell.
- `ArgumentError` for a source on a boundary or a node flagged as dry.
"""
function _check_steam_loss(steam_loss, dims, dry_nodes, dt)
    steam_loss === nothing && return nothing
    isfinite(dt) && dt > 0 ||
        throw(DomainError(dt, "Steam loss requires a positive finite step"))
    size(steam_loss) == dims || throw(DimensionMismatch("Steam loss must fit the P grid"))
    if dry_nodes !== nothing && axes(dry_nodes) != axes(steam_loss)
        throw(DimensionMismatch("Dry nodes must fit the P grid"))
    end
    ny, nx = dims
    for j in 1:nx, i in 1:ny
        rate = steam_loss[i, j]
        iszero(rate) && continue
        if !(rate > 0 && rate * dt < 1)
            throw(DomainError(rate, "Invalid steam loss at P node ($i, $j)"))
        end
        if !(2 < i < ny - 1 && 2 < j < nx - 1) || _dry_node(dry_nodes, i, j)
            throw(ArgumentError("Steam loss requires a wet interior node at ($i, $j)"))
        end
    end
    return nothing
end

"""
Assemble all 6-variable Stokes-Darcy equations owned by grid column `j` into `sink` and `R`.

$(SIGNATURES)

Each grid node `(i, j)` owns algebraic rows `kvx..kpf`, so distinct columns `j` write to
strictly disjoint `(row, col)` entries of `sink` and strictly disjoint slices of `R`.
"""
function _assemble_hm_6var_column!(sink, R, ctx, j::Int)
    (;
        Ny1,
        Nx1,
        Nx_val,
        Ny_val,
        dx_val,
        dy_val,
        xc_val,
        yc_val,
        coords,
        spherical_flow,
        dry_nodes,
        ETA,
        ETAP,
        GGG,
        GGGP,
        SXY0,
        SXX0,
        RHOX,
        RHOY,
        RHOFX,
        RHOFY,
        RX,
        RY,
        ETAPHI,
        BETAPHI,
        PHI,
        gx,
        gy,
        pr0,
        pf0,
        DMP,
        steam_loss,
        dt,
        betasolid,
        betafluid,
        phimin,
        phimax,
        hydrofracture,
        pr,
        pf,
        TEN,
        PHIX,
        PHIY,
        kphim0,
        phim0_val,
        phimin_val,
        kappa_frac,
        gamma_frac,
        k_frac_max,
        ramp_width,
        theta_frac,
        rx_floor_prefactor,
        rx_eff_prev,
        ry_eff_prev,
        rx_eff_out,
        ry_eff_out,
        use_precomputed_r_eff,
        DQPF,
        fluid_overpressure_coupling,
        psurface,
        vxleft_val,
        vxright_val,
        vytop_val,
        vybottom_val,
    ) = ctx

    inv_dx = inv(dx_val)
    inv_dy = inv(dy_val)
    inv_dx2 = inv(dx_val^2)
    inv_dy2 = inv(dy_val^2)

    @inbounds for i in 1:Ny1
        kvx = ((j - 1) * Ny1 + i - 1) * 6 + 1
        kvy = kvx + 1
        kpm = kvx + 2
        kqx = kvx + 3
        kqy = kvx + 4
        kpf = kvx + 5
        betadrained = 0.0
        kbw = 0.0
        ksk = 1.0

        # Vx momentum row
        if i == 1 || i == Ny1 || j == 1 || j == Nx_val || j == Nx1
            _add_lse!(sink, 1.0, kvx, kvx)
            if j == 1
                R[kvx] = vxleft_val
            elseif j == Nx_val
                R[kvx] = vxright_val
            end
            if i == 1 && 1 < j < Nx_val
                _add_lse!(sink, bctop, kvx, kvx + 6)
            elseif i == Ny1 && 1 < j < Nx_val
                _add_lse!(sink, bcbottom, kvx, kvx - 6)
            end
        else
            ETA1 = ETA[i - 1, j] * GGG[i - 1, j] * dt / (GGG[i - 1, j] * dt + ETA[i - 1, j])
            ETA2 = ETA[i, j] * GGG[i, j] * dt / (GGG[i, j] * dt + ETA[i, j])
            ETAP1 = ETAP[i, j] * GGGP[i, j] * dt / (GGGP[i, j] * dt + ETAP[i, j])
            ETAP2 =
                ETAP[i, j + 1] * GGGP[i, j + 1] * dt /
                (GGGP[i, j + 1] * dt + ETAP[i, j + 1])
            SXY1 = SXY0[i - 1, j] * ETA[i - 1, j] / (GGG[i - 1, j] * dt + ETA[i - 1, j])
            SXY2 = SXY0[i, j] * ETA[i, j] / (GGG[i, j] * dt + ETA[i, j])
            SXX1 = SXX0[i, j] * ETAP[i, j] / (GGGP[i, j] * dt + ETAP[i, j])
            SXX2 = SXX0[i, j + 1] * ETAP[i, j + 1] / (GGGP[i, j + 1] * dt + ETAP[i, j + 1])
            dRHOdx = 0.5 * (RHOX[i, j + 1] - RHOX[i, j - 1]) * inv_dx
            dRHOdy = 0.5 * (RHOX[i + 1, j] - RHOX[i - 1, j]) * inv_dy

            _add_lse!(sink, ETAP1 / dx_val^2, kvx, kvx - 6 * Ny1)
            _add_lse!(sink, ETA1 / dy_val^2, kvx, kvx - 6)
            _add_lse!(
                sink,
                -(ETAP1 + ETAP2) * inv_dx2 - (ETA1 + ETA2) * inv_dy2 -
                dRHOdx * gx[i, j] * dt,
                kvx,
                kvx,
            )
            _add_lse!(sink, ETA2 / dy_val^2, kvx, kvx + 6)
            _add_lse!(sink, ETAP2 / dx_val^2, kvx, kvx + 6 * Ny1)
            _add_lse!(
                sink,
                ETAP1 * inv_dx * inv_dy - ETA2 * inv_dx * inv_dy -
                dRHOdy * gx[i, j] * dt * 0.25,
                kvx,
                kvy,
            )
            _add_lse!(
                sink,
                -ETAP2 * inv_dx * inv_dy + ETA2 * inv_dx * inv_dy -
                dRHOdy * gx[i, j] * dt * 0.25,
                kvx,
                kvy + 6 * Ny1,
            )
            _add_lse!(
                sink,
                -ETAP1 * inv_dx * inv_dy + ETA1 * inv_dx * inv_dy -
                dRHOdy * gx[i, j] * dt * 0.25,
                kvx,
                kvy - 6,
            )
            _add_lse!(
                sink,
                ETAP2 * inv_dx * inv_dy - ETA1 * inv_dx * inv_dy -
                dRHOdy * gx[i, j] * dt * 0.25,
                kvx,
                kvy + 6 * Ny1 - 6,
            )
            _add_lse!(sink, Kcont * inv_dx, kvx, kpm)
            _add_lse!(sink, -Kcont * inv_dx, kvx, kpm + 6 * Ny1)
            R[kvx] =
                -RHOX[i, j] * gx[i, j] - (SXY2 - SXY1) * inv_dy - (SXX2 - SXX1) * inv_dx
        end

        # Vy momentum row
        if i == 1 || i == Ny_val || i == Ny1 || j == 1 || j == Nx1
            _add_lse!(sink, 1.0, kvy, kvy)
            if i == 1
                R[kvy] = vytop_val
            elseif i == Ny_val
                R[kvy] = vybottom_val
            end
            if j == 1 && 1 < i < Ny_val
                _add_lse!(sink, bcleft, kvy, kvy + 6 * Ny1)
            elseif j == Nx1 && 1 < i < Ny_val
                _add_lse!(sink, bcright, kvy, kvy - 6 * Ny1)
            end
        else
            ETA1 = ETA[i, j - 1] * GGG[i, j - 1] * dt / (GGG[i, j - 1] * dt + ETA[i, j - 1])
            ETA2 = ETA[i, j] * GGG[i, j] * dt / (GGG[i, j] * dt + ETA[i, j])
            ETAP1 = ETAP[i, j] * GGGP[i, j] * dt / (GGGP[i, j] * dt + ETAP[i, j])
            ETAP2 =
                ETAP[i + 1, j] * GGGP[i + 1, j] * dt /
                (GGGP[i + 1, j] * dt + ETAP[i + 1, j])
            SXY1 = SXY0[i, j - 1] * ETA[i, j - 1] / (GGG[i, j - 1] * dt + ETA[i, j - 1])
            SXY2 = SXY0[i, j] * ETA[i, j] / (GGG[i, j] * dt + ETA[i, j])
            SYY1 = -SXX0[i, j] * ETAP[i, j] / (GGGP[i, j] * dt + ETAP[i, j])
            SYY2 = -SXX0[i + 1, j] * ETAP[i + 1, j] / (GGGP[i + 1, j] * dt + ETAP[i + 1, j])
            dRHOdx = 0.5 * (RHOY[i, j + 1] - RHOY[i, j - 1]) / dx_val
            dRHOdy = 0.5 * (RHOY[i + 1, j] - RHOY[i - 1, j]) / dy_val

            _add_lse!(sink, ETA1 / dx_val^2, kvy, kvy - 6 * Ny1)
            _add_lse!(sink, ETAP1 / dy_val^2, kvy, kvy - 6)
            _add_lse!(
                sink,
                -(ETAP1 + ETAP2) * inv_dy2 - (ETA1 + ETA2) * inv_dx2 -
                dRHOdy * gy[i, j] * dt,
                kvy,
                kvy,
            )
            _add_lse!(sink, ETAP2 * inv_dy2, kvy, kvy + 6)
            _add_lse!(sink, ETA2 * inv_dx2, kvy, kvy + 6 * Ny1)
            _add_lse!(
                sink,
                ETAP1 * inv_dx * inv_dy - ETA2 * inv_dx * inv_dy -
                dRHOdx * gy[i, j] * dt * 0.25,
                kvy,
                kvx,
            )
            _add_lse!(
                sink,
                -ETAP2 * inv_dx * inv_dy + ETA2 * inv_dx * inv_dy -
                dRHOdx * gy[i, j] * dt * 0.25,
                kvy,
                kvx + 6,
            )
            _add_lse!(
                sink,
                -ETAP1 * inv_dx * inv_dy + ETA1 * inv_dx * inv_dy -
                dRHOdx * gy[i, j] * dt * 0.25,
                kvy,
                kvx - 6 * Ny1,
            )
            _add_lse!(
                sink,
                ETAP2 * inv_dx * inv_dy - ETA1 * inv_dx * inv_dy -
                dRHOdx * gy[i, j] * dt * 0.25,
                kvy,
                kvx + 6 - 6 * Ny1,
            )
            _add_lse!(sink, Kcont * inv_dy, kvy, kpm)
            _add_lse!(sink, -Kcont * inv_dy, kvy, kpm + 6)
            R[kvy] =
                -RHOY[i, j] * gy[i, j] - (SXY2 - SXY1) * inv_dx - (SYY2 - SYY1) * inv_dy
        end

        # Solid continuity row
        if i == 1 || i == Ny1 || j == 1 || j == Nx1
            _add_lse!(sink, 1.0, kpm, kpm)
        elseif (
            (i == 2 && 2 <= j <= Nx_val) ||
            (j == 2 && 2 < i < Ny_val) ||
            (i == Ny_val && 2 <= j <= Nx_val) ||
            (j == Nx_val && 2 < i < Ny_val)
        )
            _add_lse!(sink, Kcont, kpm, kpm)
            R[kpm] = psurface
        else
            mW, mE, mN, mS = _continuity_face_weights(
                i, j, coords, spherical_flow, xc_val, yc_val
            )
            _add_lse!(sink, -mW / dx_val, kpm, kvx - 6 * Ny1)
            _add_lse!(sink, mE / dx_val, kpm, kvx)
            _add_lse!(sink, -mN / dy_val, kpm, kvy - 6)
            _add_lse!(sink, mS / dy_val, kpm, kvy)
            if _dry_node(dry_nodes, i, j)
                _add_lse!(sink, Kcont * betasolid / dt, kpm, kpm)
                R[kpm] = betasolid * pr0[i, j] / dt + DMP[i, j]
            else
                betadrained = compute_drained_compressibility(
                    BETAPHI[i, j], PHI[i, j], betasolid; phimin=phimin, phimax=phimax
                )
                kbw = compute_biot_willis_coefficient(betadrained, betasolid)
                ksk = compute_skempton_coefficient(
                    betadrained,
                    PHI[i, j],
                    betasolid,
                    betafluid;
                    phimin=phimin,
                    phimax=phimax,
                )
                _add_lse!(
                    sink,
                    Kcont * (inv(ETAPHI[i, j]) / (1.0 - PHI[i, j]) + betadrained / dt),
                    kpm,
                    kpm,
                )
                _add_lse!(
                    sink,
                    -Kcont *
                    (inv(ETAPHI[i, j]) / (1.0 - PHI[i, j]) + betadrained * kbw / dt),
                    kpm,
                    kpf,
                )
                R[kpm] = betadrained * (pr0[i, j] - kbw * pf0[i, j]) / dt + DMP[i, j]
                steam_loss === nothing || (R[kpm] -= steam_loss[i, j])
            end
        end

        # qx Darcy row
        if i == 1 || i == Ny1 || j == 1 || j == Nx_val || j == Nx1
            _add_lse!(sink, 1.0, kqx, kqx)
            if i == 1 && 1 < j < Nx_val
                _add_lse!(sink, bcftop, kqx, kqx + 6)
            elseif i == Ny1 && 1 < j < Nx_val
                _add_lse!(sink, bcfbottom, kqx, kqx - 6)
            end
        elseif _dry_face(dry_nodes, i, j, i, j + 1)
            _add_lse!(sink, 1.0, kqx, kqx)
        else
            rx_val = if use_precomputed_r_eff
                rx_eff_out[i, j]
            else
                rx_tmp = RX[i, j]
                if hydrofracture && pr !== nothing && pf !== nothing && TEN !== nothing
                    Peff_x = 0.5 * (pr[i, j] + pr[i, j + 1] - pf[i, j] - pf[i, j + 1])
                    sigma_t_x = 0.5 * (TEN[i, j] + TEN[i - 1, j])
                    phi_x = if PHIX !== nothing
                        PHIX[i, j]
                    elseif PHI !== nothing
                        0.5 * (PHI[i, j] + PHI[i, j + 1])
                    else
                        phimin_val
                    end
                    rx_tmp = evaluate_hydrofracture_resistance(
                        RX[i, j],
                        Peff_x,
                        sigma_t_x,
                        phi_x;
                        kphim0=kphim0,
                        phim0_val=phim0_val,
                        phimin_val=phimin_val,
                        kappa_frac=kappa_frac,
                        gamma_frac=gamma_frac,
                        k_frac_max=k_frac_max,
                        ramp_width=ramp_width,
                        rx_floor_prefactor=rx_floor_prefactor,
                    )
                    if rx_eff_prev !== nothing && theta_frac < 1.0
                        rx_tmp =
                            theta_frac * rx_tmp + (1.0 - theta_frac) * rx_eff_prev[i, j]
                    end
                end
                rx_eff_out !== nothing && (rx_eff_out[i, j] = rx_tmp)
                rx_tmp
            end
            _add_lse!(sink, rx_val, kqx, kqx)
            _add_lse!(sink, -Kcont * inv_dx, kqx, kpf)
            _add_lse!(sink, Kcont * inv_dx, kqx, kpf + 6 * Ny1)
            R[kqx] = RHOFX[i, j] * gx[i, j]
        end

        # qy Darcy row
        if i == 1 || i == Ny_val || i == Ny1 || j == 1 || j == Nx1
            _add_lse!(sink, 1.0, kqy, kqy)
            if j == 1 && 1 < i < Ny_val
                _add_lse!(sink, bcfleft, kqy, kqy + 6 * Ny1)
            elseif j == Nx1 && 1 < i < Ny_val
                _add_lse!(sink, bcfright, kqy, kqy - 6 * Ny1)
            end
        elseif _dry_face(dry_nodes, i, j, i + 1, j)
            _add_lse!(sink, 1.0, kqy, kqy)
        else
            ry_val = if use_precomputed_r_eff
                ry_eff_out[i, j]
            else
                ry_tmp = RY[i, j]
                if hydrofracture && pr !== nothing && pf !== nothing && TEN !== nothing
                    Peff_y = 0.5 * (pr[i, j] + pr[i + 1, j] - pf[i, j] - pf[i + 1, j])
                    sigma_t_y = 0.5 * (TEN[i, j] + TEN[i, j - 1])
                    phi_y = if PHIY !== nothing
                        PHIY[i, j]
                    elseif PHI !== nothing
                        0.5 * (PHI[i, j] + PHI[i + 1, j])
                    else
                        phimin_val
                    end
                    ry_tmp = evaluate_hydrofracture_resistance(
                        RY[i, j],
                        Peff_y,
                        sigma_t_y,
                        phi_y;
                        kphim0=kphim0,
                        phim0_val=phim0_val,
                        phimin_val=phimin_val,
                        kappa_frac=kappa_frac,
                        gamma_frac=gamma_frac,
                        k_frac_max=k_frac_max,
                        ramp_width=ramp_width,
                        rx_floor_prefactor=rx_floor_prefactor,
                    )
                    if ry_eff_prev !== nothing && theta_frac < 1.0
                        ry_tmp =
                            theta_frac * ry_tmp + (1.0 - theta_frac) * ry_eff_prev[i, j]
                    end
                end
                ry_eff_out !== nothing && (ry_eff_out[i, j] = ry_tmp)
                ry_tmp
            end
            _add_lse!(sink, ry_val, kqy, kqy)
            _add_lse!(sink, -Kcont * inv_dy, kqy, kpf)
            _add_lse!(sink, Kcont * inv_dy, kqy, kpf + 6)
            R[kqy] = RHOFY[i, j] * gy[i, j]
        end

        # Fluid continuity row
        if i == 1 || i == Ny1 || j == 1 || j == Nx1
            _add_lse!(sink, 1.0, kpf, kpf)
        elseif (
            (i == 2 && 2 <= j <= Nx_val) ||
            (j == 2 && 2 < i < Ny_val) ||
            (i == Ny_val && 2 <= j <= Nx_val) ||
            (j == Nx_val && 2 < i < Ny_val)
        )
            _add_lse!(sink, Kcont, kpf, kpf)
            R[kpf] = psurface
        elseif _dry_node(dry_nodes, i, j)
            _add_lse!(sink, Kcont, kpf, kpf)
            _add_lse!(sink, -Kcont, kpf, kpm)
        else
            mW, mE, mN, mS = _continuity_face_weights(
                i, j, coords, spherical_flow, xc_val, yc_val
            )
            _add_lse!(sink, -mW * inv_dx, kpf, kqx - 6 * Ny1)
            _add_lse!(sink, mE * inv_dx, kpf, kqx)
            _add_lse!(sink, -mN * inv_dy, kpf, kqy - 6)
            _add_lse!(sink, mS * inv_dy, kpf, kqy)
            _add_lse!(
                sink,
                -Kcont * (inv(ETAPHI[i, j]) / (1.0 - PHI[i, j]) + betadrained * kbw / dt),
                kpf,
                kpm,
            )
            _add_lse!(
                sink,
                Kcont *
                (inv(ETAPHI[i, j]) / (1.0 - PHI[i, j]) + betadrained * kbw / ksk / dt),
                kpf,
                kpf,
            )
            rhs_pf = -betadrained * kbw * (pr0[i, j] - (1.0 / ksk) * pf0[i, j]) / dt
            if DQPF !== nothing && fluid_overpressure_coupling
                rhs_pf += DQPF[i, j]
            end
            R[kpf] = rhs_pf
        end
    end
    return nothing
end

"""
Assemble hydromechanical system of equations.

$(SIGNATURES)

# Details

    - ETA: viscosity at basic nodes
    - ETAP: viscosity at P nodes
    - GGG: shear modulus at basic nodes
    - GGGP: shear modulus at P nodes
    - SXY0: previous XY stress at basic nodes
    - SXX0: previous XX stress at P nodes
    - RHOX: total density at Vx nodes
    - RHOY: total density at Vy nodes
    - RHOFX: fluid density at Vx nodes
    - RHOFY: fluid density at Vy nodes
    - RX: ηfluid/Kϕ at Vx nodes
    - RY: ηfluid/Kϕ at Vy nodes
    - ETAPHI: bulk viscosity at P nodes
    - BETAPHI: bulk compressibility at P nodes
    - PHI: porosity at P nodes
    - gx: x gravitational acceleration at Vx nodes
    - gy: y gravitational acceleration at Vy nodes
    - pr0: previous total pressure at P nodes
    - pf0: previous fluid pressure at P nodes
    - DMP: mass transfer term at P nodes
    - dt: time step
    - R: vector to store RHS coefficients
    - coords: grid coordinates
    - L: optional ExtendableSparseMatrix buffer to reuse
    - psurface: surface pressure boundary condition [Pa]
    - steam_loss: prescribed loss per current bulk volume [1/s] at interior P
      nodes with a fluid equation, or `nothing`. The caller must restrict the loss
      to material that supplies water. The dry flags do not identify sticky air.
      The full loss enters the rock equation alone. Pressure changes can absorb
      part of the loss, so the rock can contract by less in a short step.
    - spherical_flow: use the spherical slice: weighted continuity rows
      (`flow_metric_face_weights`) and momentum rows with `tau_33` (`_add_spherical_momentum!`);
      needs `xcenter`, `ycenter`
    - S330: out-of-plane stress history at P nodes [Pa] for `spherical_flow`, or `nothing`
    - dry_nodes: P-node flags of dry material, or `nothing` with pore water
      (`porosity.model = :henke2012` flags every node). A flagged node holds no water:
      its solid continuity row has no compaction term and no fluid pressure, with the
      drained compressibility `betasolid` (Biot-Willis coefficient 0); its fluid row is
      `pf = pr`; and the Darcy faces next to it carry no flux (`qxD = 0`, `qyD = 0`)

# Returns

    - L: LHS coefficient matrix (SparseMatrixCSC)

# Raises

    - ArgumentError: `spherical_flow = true` without a finite centre
    - DimensionMismatch: `spherical_flow = true` with `coords` of another grid size
    - DimensionMismatch: steam and pressure grids differ
    - DomainError: nonfinite or negative steam rate, or removal of the entire cell
    - DomainError: nonpositive or nonfinite step with a steam rate array
    - ArgumentError: steam loss on a dry node or a pressure boundary
"""
function assemble_hydromechanical_lse!(
    ETA,
    ETAP,
    GGG,
    GGGP,
    SXY0,
    SXX0,
    RHOX,
    RHOY,
    RHOFX,
    RHOFY,
    RX,
    RY,
    ETAPHI,
    BETAPHI,
    PHI,
    gx,
    gy,
    pr0,
    pf0,
    DMP,
    dt,
    R;
    betasolid=betasolid,
    betafluid=betafluid,
    phimin=phimin,
    phimax=phimax,
    hydrofracture::Bool=false,
    pr=nothing,
    pf=nothing,
    TEN=nothing,
    KX=nothing,
    KY=nothing,
    PHIX=nothing,
    PHIY=nothing,
    kphim0=nothing,
    phim0_val=nothing,
    phimin_val::Real=Float64(phimin),
    kappa_frac::Real=1.0e3,
    gamma_frac::Real=1.0,
    k_frac_max::Real=1.0e-9,
    ramp_width::Real=0.0,
    theta_frac::Real=1.0,
    rx_floor_prefactor::Real=1.0e-5,
    rx_eff_prev=nothing,
    ry_eff_prev=nothing,
    rx_eff_out=nothing,
    ry_eff_out=nothing,
    use_precomputed_r_eff::Bool=false,
    coords::GridCoordinates=default_grid_coordinates(),
    L=nothing,
    venting::Bool=false,
    venting_mode::Symbol=:darcy_sink,
    k_vent::Real=1.0e-11,
    conductance_factor::Real=1.0,
    ice_sealing::Bool=false,
    t_freeze::Real=273.15,
    dt_seal::Real=10.0,
    k_seal_min_ratio::Real=1.0e-6,
    rplanet::Real=50000.0,
    xcenter::Union{Real,Nothing}=nothing,
    ycenter::Union{Real,Nothing}=nothing,
    spherical_flow::Bool=false,
    S330=nothing,
    P_amb::Real=10.0,
    venting_species::Symbol=:H2O,
    tk=nothing,
    eta_fluid_surf::Real=1.0e-3,
    L_sub::Real=2.83e6,
    S_vent_out=nothing,
    vent_pores=nothing,
    DQPF::Union{AbstractMatrix{<:Real},Nothing}=nothing,
    steam_loss::Union{Matrix{Float64},Nothing}=nothing,
    fluid_overpressure_coupling::Bool=true,
    psurface::Real=psurface,
    workspace=nothing,
    dry_nodes::Union{Nothing,AbstractMatrix{Bool}}=nothing,
)
    Ny1, Nx1 = size(ETAP)
    _check_steam_loss(steam_loss, (Ny1, Nx1), dry_nodes, dt)
    Nx_val = Nx1 - 1
    Ny_val = Ny1 - 1
    xc_val, yc_val = _assembly_centre(xcenter, ycenter, spherical_flow, coords, (Ny1, Nx1))
    @unpack_coords coords dx dy

    sig = _hm_pattern_signature(Ny1, Nx1, 6, dry_nodes)
    use_ws =
        workspace !== nothing &&
        hasproperty(workspace, :Ny1) &&
        hasproperty(workspace, :Nx1) &&
        hasproperty(workspace, :L) &&
        hasproperty(workspace, :is_initialized) &&
        (!hasproperty(workspace, :dof_per_node) || workspace.dof_per_node == 6) &&
        workspace.Ny1 == Ny1 &&
        workspace.Nx1 == Nx1
    if use_ws && (
        (
            workspace.is_initialized &&
            hasproperty(workspace, :pattern_sig) &&
            workspace.pattern_sig != sig
        ) || (!workspace.is_initialized && !isempty(workspace.L.cscmatrix.nzval))
    )
        workspace.L = ExtendableSparseMatrix(Nx1 * Ny1 * 6, Nx1 * Ny1 * 6)
        workspace.is_initialized = false
    end
    use_csc_sink = use_ws && workspace.is_initialized

    L = if use_ws
        workspace.L
    elseif L === nothing
        ExtendableSparseMatrix(Nx1 * Ny1 * 6, Nx1 * Ny1 * 6)
    else
        flush!(L)
        if !isempty(L.cscmatrix.nzval)
            fill!(L.cscmatrix.nzval, 0.0)
        end
        L
    end
    if use_csc_sink
        fill!(L.cscmatrix.nzval, 0.0)
    end
    fill!(R, 0.0)
    if use_precomputed_r_eff
        (rx_eff_out !== nothing && ry_eff_out !== nothing) || throw(
            ArgumentError(
                "use_precomputed_r_eff=true requires non-nothing rx_eff_out and ry_eff_out",
            ),
        )
    else
        if rx_eff_out !== nothing
            rx_eff_out .= RX
        end
        if ry_eff_out !== nothing
            ry_eff_out .= RY
        end
    end
    vxleft_val = strainrate * coords.xsize / 2.0
    vxright_val = -strainrate * coords.xsize / 2.0
    vytop_val = -strainrate * coords.ysize / 2.0
    vybottom_val = strainrate * coords.ysize / 2.0

    ctx = (;
        Ny1,
        Nx1,
        Nx_val,
        Ny_val,
        dx_val,
        dy_val,
        xc_val,
        yc_val,
        coords,
        spherical_flow,
        dry_nodes,
        ETA,
        ETAP,
        GGG,
        GGGP,
        SXY0,
        SXX0,
        RHOX,
        RHOY,
        RHOFX,
        RHOFY,
        RX,
        RY,
        ETAPHI,
        BETAPHI,
        PHI,
        gx,
        gy,
        pr0,
        pf0,
        DMP,
        steam_loss,
        dt,
        betasolid,
        betafluid,
        phimin,
        phimax,
        hydrofracture,
        pr,
        pf,
        TEN,
        PHIX,
        PHIY,
        kphim0,
        phim0_val,
        phimin_val=Float64(phimin_val),
        kappa_frac=Float64(kappa_frac),
        gamma_frac=Float64(gamma_frac),
        k_frac_max=Float64(k_frac_max),
        ramp_width=Float64(ramp_width),
        theta_frac=Float64(theta_frac),
        rx_floor_prefactor=Float64(rx_floor_prefactor),
        rx_eff_prev,
        ry_eff_prev,
        rx_eff_out,
        ry_eff_out,
        use_precomputed_r_eff,
        DQPF,
        fluid_overpressure_coupling,
        psurface=Float64(psurface),
        vxleft_val,
        vxright_val,
        vytop_val,
        vybottom_val,
    )

    sink = use_csc_sink ? L.cscmatrix : L
    if use_csc_sink && Threads.nthreads() > 1
        Threads.@threads for j in 1:Nx1
            _assemble_hm_6var_column!(sink, R, ctx, j)
        end
    else
        for j in 1:Nx1
            _assemble_hm_6var_column!(sink, R, ctx, j)
        end
    end

    if venting && tk !== nothing
        apply_venting_surface_boundary!(
            sink,
            R,
            tk,
            coords,
            rplanet,
            xc_val,
            yc_val,
            P_amb;
            species=venting_species,
            k_vent=k_vent,
            conductance_factor=conductance_factor,
            mode=venting_mode,
            hydrofracture=hydrofracture,
            ice_sealing=ice_sealing,
            t_freeze=t_freeze,
            dt_seal=dt_seal,
            k_seal_min_ratio=k_seal_min_ratio,
            kappa_frac=kappa_frac,
            gamma_frac=gamma_frac,
            k_frac_max=k_frac_max,
            ramp_width=ramp_width,
            pr=pr,
            pf=pf,
            TEN=TEN,
            PHI=PHI,
            phimin=phimin,
            dt=dt,
            eta_fluid_surf=eta_fluid_surf,
            L_sub=L_sub,
            Kcont=Kcont,
            S_vent_out=S_vent_out,
            vent_pores=vent_pores,
            spherical_flow=spherical_flow,
        )
    end

    spherical_flow && _add_spherical_momentum!(
        sink, R, 6, coords, xc_val, yc_val, ETA, ETAP, GGG, GGGP, dt; SXX0, SXY0, S330
    )
    use_csc_sink && return L.cscmatrix
    return _finalize_assembled_lse!(L, workspace, Ny1, Nx1, sig)
end # function assemble_hydromechanical_lse!

"""
Add the pseudo-3-D terms of the spherical slice to the interior momentum rows.

$(SIGNATURES)

The x-row becomes `(1/w) d_j (w tau_xj) - tau_33 d_x w / w - d_x P_t` with `w = 2r`, and
the y-row the same. The 3-D deviatoric stress is `tau_xx = SXX - S33/2`,
`tau_yy = -SXX - S33/2`, with `SXX = eta (eps_xx - eps_yy)` from the 2-D rows and
`S33 = 2 eta (2 eps_33 - eps_xx - eps_yy) / 3`. `eps_33` at a P node is the weighted
divergence of the continuity row minus the 2-D divergence. The face multipliers of a
velocity node come from `flow_metric_face_weights` on its control volume. The rows hold
the 2-D terms already; this function adds the difference, so `P_t` stays unweighted.

# Arguments
- `L`, `R`: system matrix and right-hand side, updated in place
- `nv`: unknowns per node (6 or 4)
- `coords`: grid coordinates
- `xc`, `yc`: planet centre [m]
- `ETA`, `GGG`: viscosity [Pa s] and shear modulus [Pa] at basic nodes
- `ETAP`, `GGGP`: viscosity [Pa s] and shear modulus [Pa] at P nodes
- `dt`: time step [s]
- `SXX0`, `SXY0`: stress history at P and basic nodes [Pa]
- `S330`: out-of-plane stress history at P nodes [Pa], or `nothing` for zero

# Returns
- `nothing`

# Throws
- `DimensionMismatch` if `S330` is not of the P-node size `(Ny1, Nx1)`
"""
function _add_spherical_momentum!(
    L, R, nv::Int, coords, xc, yc, ETA, ETAP, GGG, GGGP, dt; SXX0, SXY0, S330=nothing
)
    Ny1, Nx1 = coords.Ny1, coords.Nx1
    S330 === nothing ||
        size(S330) == (Ny1, Nx1) ||
        throw(DimensionMismatch("S330 has size $(size(S330)), expected $((Ny1, Nx1))"))
    dx, dy = coords.dx, coords.dy
    col(i, j, c) = ((j - 1) * Ny1 + i - 1) * nv + c
    ve(e, g) = e * g * dt / (g * dt + e)
    chi(e, g) = e / (g * dt + e)
    # P node (p, q): coefficients of tau_xx2D and S33 on vx[p,q-1], vx[p,q], vy[p-1,q], vy[p,q].
    function pnode(p, q)
        mW, mE, mN, mS, _ = flow_metric_face_weights(p, q, coords; xcenter=xc, ycenter=yc)
        e = ve(ETAP[p, q], GGGP[p, q])
        exx = (-1 / dx, 1 / dx, 0.0, 0.0)
        eyy = (0.0, 0.0, -1 / dy, 1 / dy)
        e33 = (-(mW - 1) / dx, (mE - 1) / dx, -(mN - 1) / dy, (mS - 1) / dy)
        txx = e .* (exx .- eyy)
        s33 = (2e / 3) .* (2 .* e33 .- exx .- eyy)
        cols = (col(p, q - 1, 1), col(p, q, 1), col(p - 1, q, 2), col(p, q, 2))
        c = chi(ETAP[p, q], GGGP[p, q])
        hs = S330 === nothing ? 0.0 : c * S330[p, q]
        return cols, txx, s33, c * SXX0[p, q], hs
    end
    # Basic node (a, b): coefficients of tau_xy on vx[a,b], vx[a+1,b], vy[a,b], vy[a,b+1].
    function bnode(a, b)
        e = ve(ETA[a, b], GGG[a, b])
        cols = (col(a, b, 1), col(a + 1, b, 1), col(a, b, 2), col(a, b + 1, 2))
        return cols,
        (-e / dy, e / dy, -e / dx, e / dx),
        chi(ETA[a, b], GGG[a, b]) * SXY0[a, b]
    end
    add!(row, cols, coef, f) = foreach((c, v) -> _add_lse!(L, f * v, row, c), cols, coef)
    function x_col!(j)
        for i in 2:(Ny1 - 1)
            row = col(i, j, 1)
            mW, mE, mN, mS, _ = flow_metric_face_weights(
                coords.xp[j] - xc,
                coords.xp[j + 1] - xc,
                coords.xvx[j] - xc,
                coords.yvy[i - 1] - yc,
                coords.yvy[i] - yc,
                coords.yp[i] - yc,
                dx,
                dy,
            )
            hoop = (mE - mW) / dx
            cW, tW, sW, hW, gW = pnode(i, j)
            cE, tE, sE, hE, gE = pnode(i, j + 1)
            cN, xN, hN = bnode(i - 1, j)
            cS, xS, hS = bnode(i, j)
            add!(row, cE, tE, (mE - 1) / dx)
            add!(row, cW, tW, -(mW - 1) / dx)
            add!(row, cS, xS, (mS - 1) / dy)
            add!(row, cN, xN, -(mN - 1) / dy)
            add!(row, cE, sE, -mE / (2dx) - hoop / 2)
            add!(row, cW, sW, mW / (2dx) - hoop / 2)
            R[row] -=
                ((mE - 1) * hE - (mW - 1) * hW) / dx + ((mS - 1) * hS - (mN - 1) * hN) / dy
            R[row] += (mE * gE - mW * gW) / (2dx) + (gW + gE) * hoop / 2
        end
    end
    function y_col!(j)
        for i in 2:(Ny1 - 2)
            row = col(i, j, 2)
            mW, mE, mN, mS, _ = flow_metric_face_weights(
                coords.xvx[j - 1] - xc,
                coords.xvx[j] - xc,
                coords.xp[j] - xc,
                coords.yp[i] - yc,
                coords.yp[i + 1] - yc,
                coords.yvy[i] - yc,
                dx,
                dy,
            )
            hoop = (mS - mN) / dy
            cN, tN, sN, hN, gN = pnode(i, j)
            cS, tS, sS, hS, gS = pnode(i + 1, j)
            cW, xW, hW = bnode(i, j - 1)
            cE, xE, hE = bnode(i, j)
            add!(row, cS, tS, -(mS - 1) / dy)
            add!(row, cN, tN, (mN - 1) / dy)
            add!(row, cE, xE, (mE - 1) / dx)
            add!(row, cW, xW, -(mW - 1) / dx)
            add!(row, cS, sS, -mS / (2dy) - hoop / 2)
            add!(row, cN, sN, mN / (2dy) - hoop / 2)
            R[row] -=
                (-(mS - 1) * hS + (mN - 1) * hN) / dy + ((mE - 1) * hE - (mW - 1) * hW) / dx
            R[row] += (mS * gS - mN * gN) / (2dy) + (gN + gS) * hoop / 2
        end
    end
    if L isa SparseMatrixCSC && Threads.nthreads() > 1
        Threads.@threads for j in 2:(Nx1 - 2)
            x_col!(j)
        end
        Threads.@threads for j in 2:(Nx1 - 1)
            y_col!(j)
        end
    else
        for j in 2:(Nx1 - 2)
            x_col!(j)
        end
        for j in 2:(Nx1 - 1)
            y_col!(j)
        end
    end
    return nothing
end

"""
Flush `ExtendableSparseMatrix` into CSC format while preserving the full geometric stencil pattern.

$(SIGNATURES)

# Parameters
- `L`: assembled `ExtendableSparseMatrix{Float64,Int64}`
- `workspace`: optional LSE workspace tracking `Ny1`, `Nx1`, `is_initialized`, and `pattern_sig`
- `Ny1`: number of vertical grid nodes
- `Nx1`: number of horizontal grid nodes
- `pattern_sig`: optional structural sparsity signature

# Returns
- `SparseMatrixCSC{Float64,Int64}`: finalized CSC matrix
"""
function _finalize_assembled_lse!(
    L::ExtendableSparseMatrix{Float64,Int64},
    workspace,
    Ny1::Int,
    Nx1::Int,
    pattern_sig::UInt64=UInt64(0),
)
    flush!(L)
    owns_matrix =
        workspace !== nothing && (
            (hasproperty(workspace, :L) && workspace.L === L) ||
            (hasproperty(workspace, :LT) && workspace.LT === L)
        )
    if owns_matrix &&
        hasproperty(workspace, :Ny1) &&
        hasproperty(workspace, :Nx1) &&
        hasproperty(workspace, :is_initialized) &&
        workspace.Ny1 == Ny1 &&
        workspace.Nx1 == Nx1
        workspace.is_initialized = true
        if hasproperty(workspace, :pattern_sig)
            workspace.pattern_sig = pattern_sig
        end
    end
    return L.cscmatrix
end

"""
Process hydromechanical solution vector to output physical observables.

$(SIGNATURES)

# Details

    - S: hydromechanical solution vector
    - vx: solid velocity at Vx nodes
    - vy: solid velocity at Vy nodes
    - pr: total pressure at P nodes
    - qxD: qx-Darcy flux at Vx nodes
    - qyD: qy-Darcy flux at Vy nodes
    - pf: fluid pressure at P nodes

# Returns

    - nothing
"""
function process_hydromechanical_solution!(
    S, vx, vy, pr, qxD, qyD, pf; coords::GridCoordinates=default_grid_coordinates()
)
    Ny1, Nx1 = size(vx)
    S_mat = reshape(S, (:, Ny1, Nx1))
    @inbounds begin
        @views @. vx = S_mat[1, :, :]
        @views @. vy = S_mat[2, :, :]
        @views @. pr = S_mat[3, :, :] .* Kcont
        @views @. qxD = S_mat[4, :, :]
        @views @. qyD = S_mat[5, :, :]
        @views @. pf = S_mat[6, :, :] .* Kcont
    end # @inbounds
    # Δp = 0.25 * (pf[2, 2]+pf[2, Nx]+pf[Ny, 2]+pf[Ny, Nx]) - psurface
    # pr .-= Δp
    # pf .-= Δp
    return nothing
end # function process_hydromechanical_solution!

"""
Assemble all condensed 4-variable Stokes-Darcy equations owned by grid column `j` into `sink` and `R`.

$(SIGNATURES)

Each grid node `(i, j)` owns algebraic rows `kvx..kpf`, so distinct columns `j` write to
strictly disjoint `(row, col)` entries of `sink` and strictly disjoint slices of `R`.
"""
function _assemble_hm_4var_column!(sink, R, ctx, j::Int)
    (;
        Ny1,
        Nx1,
        Nx_val,
        Ny_val,
        dx_val,
        dy_val,
        xc_val,
        yc_val,
        coords,
        spherical_flow,
        dry_nodes,
        ETA,
        ETAP,
        GGG,
        GGGP,
        SXY0,
        SXX0,
        RHOX,
        RHOY,
        RHOFX,
        RHOFY,
        rx_eff_calc,
        ry_eff_calc,
        ETAPHI,
        BETAPHI,
        PHI,
        gx,
        gy,
        pr0,
        pf0,
        DMP,
        steam_loss,
        dt,
        betasolid,
        betafluid,
        phimin,
        phimax,
        DQPF,
        fluid_overpressure_coupling,
        psurface,
        vxleft_val,
        vxright_val,
        vytop_val,
        vybottom_val,
    ) = ctx

    inv_dx = inv(dx_val)
    inv_dy = inv(dy_val)
    inv_dx2 = inv(dx_val^2)
    inv_dy2 = inv(dy_val^2)

    @inbounds for i in 1:Ny1
        kvx = ((j - 1) * Ny1 + i - 1) * 4 + 1
        kvy = kvx + 1
        kpm = kvx + 2
        kpf = kvx + 3

        # Vx momentum row
        if i == 1 || i == Ny1 || j == 1 || j == Nx_val || j == Nx1
            _add_lse!(sink, 1.0, kvx, kvx)
            if j == 1
                R[kvx] = vxleft_val
            elseif j == Nx_val
                R[kvx] = vxright_val
            end
            if i == 1 && 1 < j < Nx_val
                _add_lse!(sink, bctop, kvx, kvx + 4)
            elseif i == Ny1 && 1 < j < Nx_val
                _add_lse!(sink, bcbottom, kvx, kvx - 4)
            end
        else
            ETA1 = ETA[i - 1, j] * GGG[i - 1, j] * dt / (GGG[i - 1, j] * dt + ETA[i - 1, j])
            ETA2 = ETA[i, j] * GGG[i, j] * dt / (GGG[i, j] * dt + ETA[i, j])
            ETAP1 = ETAP[i, j] * GGGP[i, j] * dt / (GGGP[i, j] * dt + ETAP[i, j])
            ETAP2 =
                ETAP[i, j + 1] * GGGP[i, j + 1] * dt /
                (GGGP[i, j + 1] * dt + ETAP[i, j + 1])
            SXY1 = SXY0[i - 1, j] * ETA[i - 1, j] / (GGG[i - 1, j] * dt + ETA[i - 1, j])
            SXY2 = SXY0[i, j] * ETA[i, j] / (GGG[i, j] * dt + ETA[i, j])
            SXX1 = SXX0[i, j] * ETAP[i, j] / (GGGP[i, j] * dt + ETAP[i, j])
            SXX2 = SXX0[i, j + 1] * ETAP[i, j + 1] / (GGGP[i, j + 1] * dt + ETAP[i, j + 1])
            dRHOdx = 0.5 * (RHOX[i, j + 1] - RHOX[i, j - 1]) * inv_dx
            dRHOdy = 0.5 * (RHOX[i + 1, j] - RHOX[i - 1, j]) * inv_dy

            _add_lse!(sink, ETAP1 / dx_val^2, kvx, kvx - 4 * Ny1)
            _add_lse!(sink, ETA1 / dy_val^2, kvx, kvx - 4)
            _add_lse!(
                sink,
                -(ETAP1 + ETAP2) * inv_dx2 - (ETA1 + ETA2) * inv_dy2 -
                dRHOdx * gx[i, j] * dt,
                kvx,
                kvx,
            )
            _add_lse!(sink, ETA2 / dy_val^2, kvx, kvx + 4)
            _add_lse!(sink, ETAP2 / dx_val^2, kvx, kvx + 4 * Ny1)
            _add_lse!(
                sink,
                ETAP1 * inv_dx * inv_dy - ETA2 * inv_dx * inv_dy -
                dRHOdy * gx[i, j] * dt * 0.25,
                kvx,
                kvy,
            )
            _add_lse!(
                sink,
                -ETAP2 * inv_dx * inv_dy + ETA2 * inv_dx * inv_dy -
                dRHOdy * gx[i, j] * dt * 0.25,
                kvx,
                kvy + 4 * Ny1,
            )
            _add_lse!(
                sink,
                -ETAP1 * inv_dx * inv_dy + ETA1 * inv_dx * inv_dy -
                dRHOdy * gx[i, j] * dt * 0.25,
                kvx,
                kvy - 4,
            )
            _add_lse!(
                sink,
                ETAP2 * inv_dx * inv_dy - ETA1 * inv_dx * inv_dy -
                dRHOdy * gx[i, j] * dt * 0.25,
                kvx,
                kvy + 4 * Ny1 - 4,
            )
            _add_lse!(sink, Kcont * inv_dx, kvx, kpm)
            _add_lse!(sink, -Kcont * inv_dx, kvx, kpm + 4 * Ny1)
            R[kvx] =
                -RHOX[i, j] * gx[i, j] - (SXX2 - SXX1) * inv_dx - (SXY2 - SXY1) * inv_dy
        end

        # Vy momentum row
        if i == 1 || i == Ny_val || i == Ny1 || j == 1 || j == Nx1
            _add_lse!(sink, 1.0, kvy, kvy)
            if i == 1
                R[kvy] = vytop_val
            elseif i == Ny_val
                R[kvy] = vybottom_val
            end
            if j == 1 && 1 < i < Ny_val
                _add_lse!(sink, bcleft, kvy, kvy + 4 * Ny1)
            elseif j == Nx1 && 1 < i < Ny_val
                _add_lse!(sink, bcright, kvy, kvy - 4 * Ny1)
            end
        else
            ETA1 = ETA[i, j - 1] * GGG[i, j - 1] * dt / (GGG[i, j - 1] * dt + ETA[i, j - 1])
            ETA2 = ETA[i, j] * GGG[i, j] * dt / (GGG[i, j] * dt + ETA[i, j])
            ETAP1 = ETAP[i, j] * GGGP[i, j] * dt / (GGGP[i, j] * dt + ETAP[i, j])
            ETAP2 =
                ETAP[i + 1, j] * GGGP[i + 1, j] * dt /
                (GGGP[i + 1, j] * dt + ETAP[i + 1, j])
            SXY1 = SXY0[i, j - 1] * ETA[i, j - 1] / (GGG[i, j - 1] * dt + ETA[i, j - 1])
            SXY2 = SXY0[i, j] * ETA[i, j] / (GGG[i, j] * dt + ETA[i, j])
            SYY1 = -SXX0[i, j] * ETAP[i, j] / (GGGP[i, j] * dt + ETAP[i, j])
            SYY2 = -SXX0[i + 1, j] * ETAP[i + 1, j] / (GGGP[i + 1, j] * dt + ETAP[i + 1, j])
            dRHOdx = 0.5 * (RHOY[i, j + 1] - RHOY[i, j - 1]) * inv_dx
            dRHOdy = 0.5 * (RHOY[i + 1, j] - RHOY[i - 1, j]) * inv_dy

            _add_lse!(sink, ETA1 / dx_val^2, kvy, kvy - 4 * Ny1)
            _add_lse!(sink, ETAP1 / dy_val^2, kvy, kvy - 4)
            _add_lse!(
                sink,
                -(ETA1 + ETA2) * inv_dx2 - (ETAP1 + ETAP2) * inv_dy2 -
                dRHOdy * gy[i, j] * dt,
                kvy,
                kvy,
            )
            _add_lse!(sink, ETAP2 / dy_val^2, kvy, kvy + 4)
            _add_lse!(sink, ETA2 / dx_val^2, kvy, kvy + 4 * Ny1)
            _add_lse!(
                sink,
                ETAP1 * inv_dx * inv_dy - ETA2 * inv_dx * inv_dy -
                dRHOdx * gy[i, j] * dt * 0.25,
                kvy,
                kvx,
            )
            _add_lse!(
                sink,
                -ETAP2 * inv_dx * inv_dy + ETA2 * inv_dx * inv_dy -
                dRHOdx * gy[i, j] * dt * 0.25,
                kvy,
                kvx + 4,
            )
            _add_lse!(
                sink,
                -ETAP1 * inv_dx * inv_dy + ETA1 * inv_dx * inv_dy -
                dRHOdx * gy[i, j] * dt * 0.25,
                kvy,
                kvx - 4 * Ny1,
            )
            _add_lse!(
                sink,
                ETAP2 * inv_dx * inv_dy - ETA1 * inv_dx * inv_dy -
                dRHOdx * gy[i, j] * dt * 0.25,
                kvy,
                kvx + 4 - 4 * Ny1,
            )
            _add_lse!(sink, Kcont * inv_dy, kvy, kpm)
            _add_lse!(sink, -Kcont * inv_dy, kvy, kpm + 4)
            R[kvy] =
                -RHOY[i, j] * gy[i, j] - (SXY2 - SXY1) * inv_dx - (SYY2 - SYY1) * inv_dy
        end

        # Solid continuity row
        if i == 1 || i == Ny1 || j == 1 || j == Nx1
            _add_lse!(sink, 1.0, kpm, kpm)
        elseif (
            (i == 2 && 2 <= j <= Nx_val) ||
            (j == 2 && 2 < i < Ny_val) ||
            (i == Ny_val && 2 <= j <= Nx_val) ||
            (j == Nx_val && 2 < i < Ny_val)
        )
            _add_lse!(sink, Kcont, kpm, kpm)
            R[kpm] = psurface
        else
            mW, mE, mN, mS = _continuity_face_weights(
                i, j, coords, spherical_flow, xc_val, yc_val
            )
            _add_lse!(sink, -mW / dx_val, kpm, kvx - 4 * Ny1)
            _add_lse!(sink, mE / dx_val, kpm, kvx)
            _add_lse!(sink, -mN / dy_val, kpm, kvy - 4)
            _add_lse!(sink, mS / dy_val, kpm, kvy)
            if _dry_node(dry_nodes, i, j)
                _add_lse!(sink, Kcont * betasolid / dt, kpm, kpm)
                R[kpm] = betasolid * pr0[i, j] / dt + DMP[i, j]
            else
                betadrained = compute_drained_compressibility(
                    BETAPHI[i, j], PHI[i, j], betasolid; phimin=phimin, phimax=phimax
                )
                kbw = compute_biot_willis_coefficient(betadrained, betasolid)
                _add_lse!(
                    sink,
                    Kcont * (inv(ETAPHI[i, j]) / (1.0 - PHI[i, j]) + betadrained / dt),
                    kpm,
                    kpm,
                )
                _add_lse!(
                    sink,
                    -Kcont *
                    (inv(ETAPHI[i, j]) / (1.0 - PHI[i, j]) + betadrained * kbw / dt),
                    kpm,
                    kpf,
                )
                R[kpm] = betadrained * (pr0[i, j] - kbw * pf0[i, j]) / dt + DMP[i, j]
                steam_loss === nothing || (R[kpm] -= steam_loss[i, j])
            end
        end

        # Condensed fluid continuity row
        if i == 1 || i == Ny1 || j == 1 || j == Nx1
            _add_lse!(sink, 1.0, kpf, kpf)
        elseif (
            (i == 2 && 2 <= j <= Nx_val) ||
            (j == 2 && 2 < i < Ny_val) ||
            (i == Ny_val && 2 <= j <= Nx_val) ||
            (j == Nx_val && 2 < i < Ny_val)
        )
            _add_lse!(sink, Kcont, kpf, kpf)
            R[kpf] = psurface
        elseif _dry_node(dry_nodes, i, j)
            _add_lse!(sink, Kcont, kpf, kpf)
            _add_lse!(sink, -Kcont, kpf, kpm)
        else
            betadrained = compute_drained_compressibility(
                BETAPHI[i, j], PHI[i, j], betasolid; phimin=phimin, phimax=phimax
            )
            kbw = compute_biot_willis_coefficient(betadrained, betasolid)
            ksk = compute_skempton_coefficient(
                betadrained, PHI[i, j], betasolid, betafluid; phimin=phimin, phimax=phimax
            )

            _add_lse!(
                sink,
                -Kcont * (inv(ETAPHI[i, j]) / (1.0 - PHI[i, j]) + betadrained * kbw / dt),
                kpf,
                kpm,
            )
            diag_pf =
                Kcont *
                (inv(ETAPHI[i, j]) / (1.0 - PHI[i, j]) + betadrained * kbw / ksk / dt)
            rhs_pf = -betadrained * kbw * (pr0[i, j] - (1.0 / ksk) * pf0[i, j]) / dt
            if DQPF !== nothing && fluid_overpressure_coupling
                rhs_pf += DQPF[i, j]
            end

            mW, mE, mN, mS = _continuity_face_weights(
                i, j, coords, spherical_flow, xc_val, yc_val
            )

            if 1 < i < Ny1 && 1 < j < Nx_val && !_dry_node(dry_nodes, i, j + 1)
                rx2 = rx_eff_calc[i, j]
                coeff_x2 = mE * (Kcont / (dx_val^2 * rx2))
                diag_pf += coeff_x2
                _add_lse!(sink, -coeff_x2, kpf, kpf + 4 * Ny1)
                rhs_pf -= mE * ((RHOFX[i, j] * gx[i, j]) / (dx_val * rx2))
            end

            if 1 < i < Ny1 && 2 < j <= Nx_val && !_dry_node(dry_nodes, i, j - 1)
                rx1 = rx_eff_calc[i, j - 1]
                coeff_x1 = mW * (Kcont / (dx_val^2 * rx1))
                diag_pf += coeff_x1
                _add_lse!(sink, -coeff_x1, kpf, kpf - 4 * Ny1)
                rhs_pf += mW * ((RHOFX[i, j - 1] * gx[i, j - 1]) / (dx_val * rx1))
            end

            if 1 < j < Nx1 && 1 < i < Ny_val && !_dry_node(dry_nodes, i + 1, j)
                ry2 = ry_eff_calc[i, j]
                coeff_y2 = mS * (Kcont / (dy_val^2 * ry2))
                diag_pf += coeff_y2
                _add_lse!(sink, -coeff_y2, kpf, kpf + 4)
                rhs_pf -= mS * ((RHOFY[i, j] * gy[i, j]) / (dy_val * ry2))
            end

            if 1 < j < Nx1 && 2 < i <= Ny_val && !_dry_node(dry_nodes, i - 1, j)
                ry1 = ry_eff_calc[i - 1, j]
                coeff_y1 = mN * (Kcont / (dy_val^2 * ry1))
                diag_pf += coeff_y1
                _add_lse!(sink, -coeff_y1, kpf, kpf - 4)
                rhs_pf += mN * ((RHOFY[i - 1, j] * gy[i - 1, j]) / (dy_val * ry1))
            end

            _add_lse!(sink, diag_pf, kpf, kpf)
            R[kpf] = rhs_pf
        end
    end
    return nothing
end

"""
Assemble condensed 4-variable hydromechanical system of equations with analytical diagonal Darcy elimination.

$(SIGNATURES)

Eliminates the diagonal Darcy flux variables (qxD, qyD) at order-N cost, reducing the linear system
from 6 to 4 unknowns per node: [vx_solid, vy_solid, P_total, P_fluid].

# Details

    - psurface: surface pressure boundary condition [Pa]
    - steam_loss: prescribed loss per current bulk volume [1/s] at interior P
      nodes with a fluid equation, or `nothing`. The caller must restrict the loss
      to material that supplies water. The dry flags do not identify sticky air.
      The full loss enters the rock equation alone. Pressure changes can absorb
      part of the loss, so the rock can contract by less in a short step.
    - xcenter, ycenter: planet centre [m], or `nothing` (70 km for the venting term)
    - spherical_flow: use the spherical slice: weighted continuity rows
      (`flow_metric_face_weights`) and momentum rows with `tau_33` (`_add_spherical_momentum!`);
      needs `xcenter`, `ycenter`
    - S330: out-of-plane stress history at P nodes [Pa] for `spherical_flow`, or `nothing`
    - dry_nodes: P-node flags of dry material, or `nothing`; rows
      as in `assemble_hydromechanical_lse!`, and the eliminated Darcy flux of a face next
      to a flagged node is 0

# Raises

    - ArgumentError: `spherical_flow = true` without a finite centre
    - DimensionMismatch: `spherical_flow = true` with `coords` of another grid size
    - DimensionMismatch: steam and pressure grids differ
    - DomainError: nonfinite or negative steam rate, or removal of the entire cell
    - DomainError: nonpositive or nonfinite step with a steam rate array
    - ArgumentError: steam loss on a dry node or a pressure boundary
"""
function assemble_hydromechanical_4var_lse!(
    ETA,
    ETAP,
    GGG,
    GGGP,
    SXY0,
    SXX0,
    RHOX,
    RHOY,
    RHOFX,
    RHOFY,
    RX,
    RY,
    ETAPHI,
    BETAPHI,
    PHI,
    gx,
    gy,
    pr0,
    pf0,
    DMP,
    dt,
    R;
    betasolid=betasolid,
    betafluid=betafluid,
    phimin=phimin,
    phimax=phimax,
    hydrofracture::Bool=false,
    pr=nothing,
    pf=nothing,
    TEN=nothing,
    KX=nothing,
    KY=nothing,
    PHIX=nothing,
    PHIY=nothing,
    kphim0=nothing,
    phim0_val=nothing,
    phimin_val::Real=Float64(phimin),
    kappa_frac::Real=1.0e3,
    gamma_frac::Real=1.0,
    k_frac_max::Real=1.0e-9,
    ramp_width::Real=0.0,
    theta_frac::Real=1.0,
    rx_floor_prefactor::Real=1.0e-5,
    rx_eff_prev=nothing,
    ry_eff_prev=nothing,
    rx_eff_out=nothing,
    ry_eff_out=nothing,
    use_precomputed_r_eff::Bool=false,
    coords::GridCoordinates=default_grid_coordinates(),
    L=nothing,
    venting::Bool=false,
    venting_mode::Symbol=:darcy_sink,
    k_vent::Real=1.0e-11,
    conductance_factor::Real=1.0,
    ice_sealing::Bool=false,
    t_freeze::Real=273.15,
    dt_seal::Real=10.0,
    k_seal_min_ratio::Real=1.0e-6,
    rplanet::Real=50000.0,
    xcenter::Union{Real,Nothing}=nothing,
    ycenter::Union{Real,Nothing}=nothing,
    spherical_flow::Bool=false,
    S330=nothing,
    P_amb::Real=10.0,
    venting_species::Symbol=:H2O,
    tk=nothing,
    eta_fluid_surf::Real=1.0e-3,
    L_sub::Real=2.83e6,
    S_vent_out=nothing,
    vent_pores=nothing,
    DQPF::Union{AbstractMatrix{<:Real},Nothing}=nothing,
    steam_loss::Union{Matrix{Float64},Nothing}=nothing,
    fluid_overpressure_coupling::Bool=true,
    psurface::Real=psurface,
    workspace=nothing,
    dry_nodes::Union{Nothing,AbstractMatrix{Bool}}=nothing,
)
    Ny1, Nx1 = size(ETAP)
    _check_steam_loss(steam_loss, (Ny1, Nx1), dry_nodes, dt)
    Nx_val = Nx1 - 1
    Ny_val = Ny1 - 1
    xc_val, yc_val = _assembly_centre(xcenter, ycenter, spherical_flow, coords, (Ny1, Nx1))
    @unpack_coords coords dx dy

    sig = _hm_pattern_signature(Ny1, Nx1, 4, dry_nodes)
    use_ws =
        workspace !== nothing &&
        hasproperty(workspace, :Ny1) &&
        hasproperty(workspace, :Nx1) &&
        hasproperty(workspace, :L) &&
        hasproperty(workspace, :is_initialized) &&
        (!hasproperty(workspace, :dof_per_node) || workspace.dof_per_node == 4) &&
        workspace.Ny1 == Ny1 &&
        workspace.Nx1 == Nx1
    if use_ws && (
        (
            workspace.is_initialized &&
            hasproperty(workspace, :pattern_sig) &&
            workspace.pattern_sig != sig
        ) || (!workspace.is_initialized && !isempty(workspace.L.cscmatrix.nzval))
    )
        workspace.L = ExtendableSparseMatrix(Nx1 * Ny1 * 4, Nx1 * Ny1 * 4)
        workspace.is_initialized = false
    end
    use_csc_sink = use_ws && workspace.is_initialized

    L = if use_ws
        workspace.L
    elseif L === nothing
        ExtendableSparseMatrix(Nx1 * Ny1 * 4, Nx1 * Ny1 * 4)
    else
        flush!(L)
        if !isempty(L.cscmatrix.nzval)
            fill!(L.cscmatrix.nzval, 0.0)
        end
        L
    end
    if use_csc_sink
        fill!(L.cscmatrix.nzval, 0.0)
    end
    fill!(R, 0.0)

    rx_eff_prev_use = if rx_eff_prev !== nothing
        rx_eff_prev
    else
        (
            if workspace !== nothing && hasproperty(workspace, :rx_eff_prev)
                workspace.rx_eff_prev
            else
                nothing
            end
        )
    end
    ry_eff_prev_use = if ry_eff_prev !== nothing
        ry_eff_prev
    else
        (
            if workspace !== nothing && hasproperty(workspace, :ry_eff_prev)
                workspace.ry_eff_prev
            else
                nothing
            end
        )
    end
    rx_eff_out_use = if rx_eff_out !== nothing
        rx_eff_out
    else
        (
            if workspace !== nothing && hasproperty(workspace, :rx_eff)
                workspace.rx_eff
            else
                nothing
            end
        )
    end
    ry_eff_out_use = if ry_eff_out !== nothing
        ry_eff_out
    else
        (
            if workspace !== nothing && hasproperty(workspace, :ry_eff)
                workspace.ry_eff
            else
                nothing
            end
        )
    end
    if use_precomputed_r_eff
        (rx_eff_out_use !== nothing && ry_eff_out_use !== nothing) || throw(
            ArgumentError(
                "use_precomputed_r_eff=true requires non-nothing rx_eff_out/ry_eff_out or workspace.rx_eff/ry_eff",
            ),
        )
    else
        if rx_eff_out_use !== nothing
            rx_eff_out_use .= RX
        end
        if ry_eff_out_use !== nothing
            ry_eff_out_use .= RY
        end
    end

    rx_eff_calc = if rx_eff_out_use !== nothing
        rx_eff_out_use
    elseif hydrofracture
        copy(RX)
    else
        RX
    end
    ry_eff_calc = if ry_eff_out_use !== nothing
        ry_eff_out_use
    elseif hydrofracture
        copy(RY)
    else
        RY
    end

    if !use_precomputed_r_eff &&
        hydrofracture &&
        pr !== nothing &&
        pf !== nothing &&
        TEN !== nothing
        function hf_rx_col!(j)
            @inbounds for i in 2:(Ny1 - 1)
                Peff_x = 0.5 * (pr[i, j] + pr[i, j + 1] - pf[i, j] - pf[i, j + 1])
                sigma_t_x = 0.5 * (TEN[i, j] + TEN[i - 1, j])
                phi_x = if PHIX !== nothing
                    PHIX[i, j]
                elseif PHI !== nothing
                    0.5 * (PHI[i, j] + PHI[i, j + 1])
                else
                    phimin_val
                end
                rx_val = evaluate_hydrofracture_resistance(
                    RX[i, j],
                    Peff_x,
                    sigma_t_x,
                    phi_x;
                    kphim0=kphim0,
                    phim0_val=phim0_val,
                    phimin_val=phimin_val,
                    kappa_frac=kappa_frac,
                    gamma_frac=gamma_frac,
                    k_frac_max=k_frac_max,
                    ramp_width=ramp_width,
                    rx_floor_prefactor=rx_floor_prefactor,
                )
                if rx_eff_prev_use !== nothing && theta_frac < 1.0
                    rx_val =
                        theta_frac * rx_val + (1.0 - theta_frac) * rx_eff_prev_use[i, j]
                end
                rx_eff_calc[i, j] = rx_val
            end
        end
        function hf_ry_col!(j)
            @inbounds for i in 2:(Ny_val - 1)
                Peff_y = 0.5 * (pr[i, j] + pr[i + 1, j] - pf[i, j] - pf[i + 1, j])
                sigma_t_y = 0.5 * (TEN[i, j] + TEN[i, j - 1])
                phi_y = if PHIY !== nothing
                    PHIY[i, j]
                elseif PHI !== nothing
                    0.5 * (PHI[i, j] + PHI[i + 1, j])
                else
                    phimin_val
                end
                ry_val = evaluate_hydrofracture_resistance(
                    RY[i, j],
                    Peff_y,
                    sigma_t_y,
                    phi_y;
                    kphim0=kphim0,
                    phim0_val=phim0_val,
                    phimin_val=phimin_val,
                    kappa_frac=kappa_frac,
                    gamma_frac=gamma_frac,
                    k_frac_max=k_frac_max,
                    ramp_width=ramp_width,
                    rx_floor_prefactor=rx_floor_prefactor,
                )
                if ry_eff_prev_use !== nothing && theta_frac < 1.0
                    ry_val =
                        theta_frac * ry_val + (1.0 - theta_frac) * ry_eff_prev_use[i, j]
                end
                ry_eff_calc[i, j] = ry_val
            end
        end
        if Threads.nthreads() > 1
            Threads.@threads for j in 2:(Nx_val - 1)
                hf_rx_col!(j)
            end
            Threads.@threads for j in 2:(Nx1 - 1)
                hf_ry_col!(j)
            end
        else
            for j in 2:(Nx_val - 1)
                hf_rx_col!(j)
            end
            for j in 2:(Nx1 - 1)
                hf_ry_col!(j)
            end
        end
    end
    vxleft_val = strainrate * coords.xsize / 2.0
    vxright_val = -strainrate * coords.xsize / 2.0
    vytop_val = -strainrate * coords.ysize / 2.0
    vybottom_val = strainrate * coords.ysize / 2.0

    ctx = (;
        Ny1,
        Nx1,
        Nx_val,
        Ny_val,
        dx_val,
        dy_val,
        xc_val,
        yc_val,
        coords,
        spherical_flow,
        dry_nodes,
        ETA,
        ETAP,
        GGG,
        GGGP,
        SXY0,
        SXX0,
        RHOX,
        RHOY,
        RHOFX,
        RHOFY,
        rx_eff_calc,
        ry_eff_calc,
        ETAPHI,
        BETAPHI,
        PHI,
        gx,
        gy,
        pr0,
        pf0,
        DMP,
        steam_loss,
        dt,
        betasolid,
        betafluid,
        phimin,
        phimax,
        DQPF,
        fluid_overpressure_coupling,
        psurface=Float64(psurface),
        vxleft_val,
        vxright_val,
        vytop_val,
        vybottom_val,
    )

    sink = use_csc_sink ? L.cscmatrix : L
    if use_csc_sink && Threads.nthreads() > 1
        Threads.@threads for j in 1:Nx1
            _assemble_hm_4var_column!(sink, R, ctx, j)
        end
    else
        for j in 1:Nx1
            _assemble_hm_4var_column!(sink, R, ctx, j)
        end
    end

    if venting && tk !== nothing
        apply_venting_surface_boundary!(
            sink,
            R,
            tk,
            coords,
            rplanet,
            xc_val,
            yc_val,
            P_amb;
            species=venting_species,
            k_vent=k_vent,
            conductance_factor=conductance_factor,
            mode=venting_mode,
            hydrofracture=hydrofracture,
            ice_sealing=ice_sealing,
            t_freeze=t_freeze,
            dt_seal=dt_seal,
            k_seal_min_ratio=k_seal_min_ratio,
            kappa_frac=kappa_frac,
            gamma_frac=gamma_frac,
            k_frac_max=k_frac_max,
            ramp_width=ramp_width,
            pr=pr,
            pf=pf,
            TEN=TEN,
            PHI=PHI,
            phimin=phimin,
            dt=dt,
            eta_fluid_surf=eta_fluid_surf,
            L_sub=L_sub,
            S_vent_out=S_vent_out,
            vent_pores=vent_pores,
            dof_stride=4,
            spherical_flow=spherical_flow,
        )
    end
    spherical_flow && _add_spherical_momentum!(
        sink, R, 4, coords, xc_val, yc_val, ETA, ETAP, GGG, GGGP, dt; SXX0, SXY0, S330
    )
    use_csc_sink && return L.cscmatrix
    return _finalize_assembled_lse!(L, workspace, Ny1, Nx1, sig)
end

"""
Reconstruct Darcy fluxes qxD and qyD from fluid pressure Pf and fluid body forces.

$(SIGNATURES)

The keyword `dry_nodes` takes the P-node flags of dry material or `nothing`; a face next to
a flagged node keeps the flux 0, as in the assembly.
"""
function reconstruct_darcy_fluxes!(
    qxD::AbstractMatrix{Float64},
    qyD::AbstractMatrix{Float64},
    pf::AbstractMatrix{Float64},
    RHOFX::AbstractMatrix{Float64},
    RHOFY::AbstractMatrix{Float64},
    RX::AbstractMatrix{Float64},
    RY::AbstractMatrix{Float64},
    gx::AbstractMatrix{Float64},
    gy::AbstractMatrix{Float64},
    coords::GridCoordinates;
    hydrofracture::Bool=false,
    pr::Union{AbstractMatrix{Float64},Nothing}=nothing,
    pf_eff::Union{AbstractMatrix{Float64},Nothing}=nothing,
    TEN::Union{AbstractMatrix{Float64},Nothing}=nothing,
    KX::Union{AbstractMatrix{Float64},Nothing}=nothing,
    KY::Union{AbstractMatrix{Float64},Nothing}=nothing,
    PHIX::Union{AbstractMatrix{Float64},Nothing}=nothing,
    PHIY::Union{AbstractMatrix{Float64},Nothing}=nothing,
    PHI::Union{AbstractMatrix{Float64},Nothing}=nothing,
    kphim0::Union{Nothing,Real,AbstractVector}=nothing,
    phim0_val::Union{Nothing,Real}=nothing,
    phimin_val::Real=1.0e-4,
    kappa_frac::Real=1.0e3,
    gamma_frac::Real=1.0,
    k_frac_max::Real=1.0e-9,
    ramp_width::Real=0.0,
    rx_floor_prefactor::Real=1.0e-5,
    rx_eff::Union{AbstractMatrix{<:Real},Nothing}=nothing,
    ry_eff::Union{AbstractMatrix{<:Real},Nothing}=nothing,
    dry_nodes::Union{Nothing,AbstractMatrix{Bool}}=nothing,
)
    Ny1, Nx1 = coords.Ny1, coords.Nx1
    dx_val = coords.dx
    dy_val = coords.dy
    Nx_val = coords.Nx
    Ny_val = coords.Ny

    pf_eff_use = pf_eff !== nothing ? pf_eff : pf

    fill!(qxD, 0.0)
    fill!(qyD, 0.0)

    @inbounds for j in 1:Nx1, i in 1:Ny1
        # Internal qxD nodes: 1 < i < Ny1 and 1 < j < Nx_val
        if !(i == 1 || i == Ny1 || j == 1 || j == Nx_val || j == Nx1) &&
            !_dry_face(dry_nodes, i, j, i, j + 1)
            rx_val = if rx_eff !== nothing
                rx_eff[i, j]
            else
                rx_tmp = RX[i, j]
                if hydrofracture && pr !== nothing && TEN !== nothing
                    Peff_x =
                        0.5 * (
                            pr[i, j] + pr[i, j + 1] - pf_eff_use[i, j] -
                            pf_eff_use[i, j + 1]
                        )
                    sigma_t_x = 0.5 * (TEN[i, j] + TEN[i - 1, j])
                    phi_x = if PHIX !== nothing
                        PHIX[i, j]
                    elseif PHI !== nothing
                        0.5 * (PHI[i, j] + PHI[i, j + 1])
                    else
                        phimin_val
                    end
                    rx_tmp = evaluate_hydrofracture_resistance(
                        RX[i, j],
                        Peff_x,
                        sigma_t_x,
                        phi_x;
                        kphim0=kphim0,
                        phim0_val=phim0_val,
                        phimin_val=phimin_val,
                        kappa_frac=kappa_frac,
                        gamma_frac=gamma_frac,
                        k_frac_max=k_frac_max,
                        ramp_width=ramp_width,
                        rx_floor_prefactor=rx_floor_prefactor,
                    )
                end
                rx_tmp
            end
            qxD[i, j] =
                (RHOFX[i, j] * gx[i, j] + (pf[i, j] - pf[i, j + 1]) / dx_val) / rx_val
        end

        # Internal qyD nodes: 1 < j < Nx1 and 1 < i < Ny_val
        if !(i == 1 || i == Ny_val || i == Ny1 || j == 1 || j == Nx1) &&
            !_dry_face(dry_nodes, i, j, i + 1, j)
            ry_val = if ry_eff !== nothing
                ry_eff[i, j]
            else
                ry_tmp = RY[i, j]
                if hydrofracture && pr !== nothing && TEN !== nothing
                    Peff_y =
                        0.5 * (
                            pr[i, j] + pr[i + 1, j] - pf_eff_use[i, j] -
                            pf_eff_use[i + 1, j]
                        )
                    sigma_t_y = 0.5 * (TEN[i, j] + TEN[i, j - 1])
                    phi_y = if PHIY !== nothing
                        PHIY[i, j]
                    elseif PHI !== nothing
                        0.5 * (PHI[i, j] + PHI[i + 1, j])
                    else
                        phimin_val
                    end
                    ry_tmp = evaluate_hydrofracture_resistance(
                        RY[i, j],
                        Peff_y,
                        sigma_t_y,
                        phi_y;
                        kphim0=kphim0,
                        phim0_val=phim0_val,
                        phimin_val=phimin_val,
                        kappa_frac=kappa_frac,
                        gamma_frac=gamma_frac,
                        k_frac_max=k_frac_max,
                        ramp_width=ramp_width,
                        rx_floor_prefactor=rx_floor_prefactor,
                    )
                end
                ry_tmp
            end
            qyD[i, j] =
                (RHOFY[i, j] * gy[i, j] + (pf[i, j] - pf[i + 1, j]) / dy_val) / ry_val
        end
    end

    # Boundary ghost node relations
    @inbounds begin
        for j in 2:Nx_val
            qxD[1, j] = -bcftop * qxD[2, j]
            qxD[Ny1, j] = -bcfbottom * qxD[Ny_val, j]
        end
        for i in 2:Ny_val
            qyD[i, 1] = -bcfleft * qyD[i, 2]
            qyD[i, Nx1] = -bcfright * qyD[i, Nx_val]
        end
    end

    return nothing
end

"""
Process condensed 4-variable hydromechanical solution vector to output physical observables.

$(SIGNATURES)
"""
function process_hydromechanical_4var_solution!(
    S, vx, vy, pr, pf; coords::GridCoordinates=default_grid_coordinates()
)
    Ny1, Nx1 = size(vx)
    S_mat = reshape(S, (4, Ny1, Nx1))
    @inbounds begin
        @views @. vx = S_mat[1, :, :]
        @views @. vy = S_mat[2, :, :]
        @views @. pr = S_mat[3, :, :] * Kcont
        @views @. pf = S_mat[4, :, :] * Kcont
    end
    return nothing
end

"""
Recompute bulk viscosity at P nodes.

# Details

    - ETA: viscoplastic viscosity at basic nodes
    - ETAP: viscosity at P nodes
    - ETAPHI: bulk viscosity at P nodes
    - PHI: porosity at P nodes
    - etaphikoef: coefficient: shear viscosity -> compaction viscosity

# Returns

    - nothing
"""
function recompute_bulk_viscosity!(ETA, ETAP, ETAPHI, PHI, etaphikoef)
    @inbounds begin
        @views @. ETAP[2:(end - 1), 2:(end - 1)] =
            4.0 / (
                inv(ETA[1:(end - 1), 1:(end - 1)]) +
                inv(ETA[2:end, 1:(end - 1)]) +
                inv(ETA[1:(end - 1), 2:end]) +
                inv(ETA[2:end, 2:end])
            )
        @views @. ETAPHI = ifelse(
            PHI > 0.0, etaphikoef * ETAP * inv(PHI), ifelse(ETAP > 0.0, Inf, 0.0)
        )
    end # @inbounds
    return nothing
end

"""
    _darcy_divergence(qxD, qyD, i, j, coords, spherical_flow, xc, yc) -> Float64

Divergence of the Darcy flux at P node `(i, j)` [1/s], with the face weights of the
continuity rows.

# Arguments
- `qxD`, `qyD`: Darcy flux on the vx and vy faces [m/s].
- `i`, `j`: P-node indices, inside the domain boundary.
- `coords`: grid coordinates.
- `spherical_flow`: `geometry.spherical_flow`.
- `xc`, `yc`: centre of the body [m].
"""
@inline function _darcy_divergence(qxD, qyD, i, j, coords, spherical_flow::Bool, xc, yc)
    mW, mE, mN, mS = _continuity_face_weights(i, j, coords, spherical_flow, xc, yc)
    return (mE * qxD[i, j] - mW * qxD[i, j - 1]) / coords.dx +
           (mS * qyD[i, j] - mN * qyD[i - 1, j]) / coords.dy
end

"""
Compute the porosity coefficient Aϕ, the net loss rate of the pore water of a cell per porosity

$(SIGNATURES)

The rock of a cell keeps its volume, so Aϕ is the divergence of the Darcy flux less the water
`DQPF` that the reaction frees in the same step, per porosity. The time step limit uses it.
The vents have their own limit, so their rate `S_vent` only offsets water that flows into the
cell. A node without pores gets 0.

# Arguments
- `APHI`: porosity coefficient at P nodes [1/s], updated in place
- `PHI`: porosity at P nodes [-]
- `qxD`, `qyD`: Darcy flux on the vx and vy faces [m/s]
- `coords`: grid coordinates
- `spherical_flow`: `geometry.spherical_flow`
- `xcenter`, `ycenter`: centre of the body [m]
- `S_vent`: rate of the vents at P nodes [1/s]
- `DQPF`: water that the reaction frees at P nodes [1/s] where the continuity row holds it, or
  `nothing`

# Returns
- `Float64`: largest absolute porosity coefficient [1/s], without the pressure anchor cell (2, 2)
"""
function compute_Aϕ!(
    APHI,
    PHI,
    qxD,
    qyD;
    coords::GridCoordinates,
    spherical_flow::Bool,
    xcenter::Real,
    ycenter::Real,
    S_vent::AbstractMatrix{Float64},
    DQPF::Union{AbstractMatrix{Float64},Nothing}=nothing,
)
    aphimax = 0.0
    @inbounds for j in 2:coords.Nx, i in 2:coords.Ny
        loss = _darcy_divergence(qxD, qyD, i, j, coords, spherical_flow, xcenter, ycenter)
        DQPF === nothing || (loss -= DQPF[i, j])
        loss = max(loss, min(0.0, loss + S_vent[i, j]))
        APHI[i, j] = PHI[i, j] > 0.0 ? loss / PHI[i, j] : 0.0
        i == 2 && j == 2 || (aphimax = max(aphimax, abs(APHI[i, j])))
    end
    return aphimax
end # function compute_Aϕ!

"""
Compute current fluid velocities.

$(SIGNATURES)

# Details

## In

    - PHIX: porosity at Vx nodes
    - PHIY: porosity at Vy nodes
    - qxD: qx-Darcy flux at Vx nodes
    - qyD: qy-Darcy flux at Vy nodes
    - vx: solid velocity at Vx nodes
    - vy: solid velocity at Vy nodes

## Out 

    - vxf: fluid vx velocity at Vx nodes
    - vyf: fluid vy velocity at Vy nodes

# Returns

    - nothing
"""
function compute_fluid_velocities!(
    PHIX,
    PHIY,
    qxD,
    qyD,
    vx,
    vy,
    vxf,
    vyf;
    coords::GridCoordinates=default_grid_coordinates(),
)
    Ny1, Nx1 = size(vxf)
    Nx = Nx1 - 1
    Ny = Ny1 - 1
    @inbounds begin
        # vx velocity
        @views @. vxf[2:Ny, 1:Nx] = qxD[2:Ny, 1:Nx] / PHIX[2:Ny, 1:Nx]
        @views vxf[:, Nx1] .= 0.0
        # top boundary
        @views @. vxf[1, :] = -bcftop * vxf[2, :]
        # bottom boundary
        @views @. vxf[Ny1, :] = -bcfbottom * vxf[Ny, :]
        # vy velocity
        @views @. vyf[1:Ny, 2:Nx] = qyD[1:Ny, 2:Nx] / PHIY[1:Ny, 2:Nx]
        @views vyf[Ny1, :] .= 0.0
        # left boundary
        @views @. vyf[:, 1] = -bcfleft * vyf[:, 2]
        # right boundary
        @views @. vyf[:, Nx1] = -bcfright * vyf[:, Nx]
        # adding solid velocity
        @views @. vxf += vx
        @views @. vyf += vy
    end # @inbounds

    return nothing
end # function compute_fluid_velocities!

"""
    _fill_raw_hydrofracture_resistances!(
        rx_out, ry_out, RX, RY, pr, pf, TEN, PHIX, PHIY;
        kphim0, phim0_val, phimin_val, kappa_frac, gamma_frac,
        k_frac_max, ramp_width, rx_floor_prefactor,
    ) -> nothing

Evaluate raw unrelaxed hydrofracture-enhanced Darcy resistances (`rx_out`, `ry_out`) from
pressures `(pr, pf)` and tensile strength `TEN` over the active internal staggered Darcy
faces (`i in 2:(Ny1 - 1), j in 2:(Nx1 - 2)` for x-faces; `i in 2:(Ny1 - 2),
j in 2:(Nx1 - 1)` for y-faces), copying baseline `(RX, RY)` to all boundary and ghost faces.

# Arguments
- `rx_out`, `ry_out`: output resistance matrices [Pa s / m^2], overwritten
- `RX`, `RY`: baseline unfractured face resistance matrices [Pa s / m^2]
- `pr`, `pf`: total and pore-fluid pressures at P-nodes [Pa]
- `TEN`: rock tensile strength at basic nodes [Pa]
- `PHIX`, `PHIY`: face porosities [-]
- `kphim0`, `phim0_val`: reference permeability [m^2] and reference porosity [-]
- `phimin_val`: minimum active porosity [-]
- `kappa_frac`, `gamma_frac`: hydrofracture permeability multiplier and exponent [-]
- `k_frac_max`: upper permeability cap [m^2]
- `ramp_width`: C1 overpressure regularisation width [-]
- `rx_floor_prefactor`: viscosity prefactor for resistance floor [Pa s]

# Returns
- `nothing`
"""
function _fill_raw_hydrofracture_resistances!(
    rx_out::AbstractMatrix{Float64},
    ry_out::AbstractMatrix{Float64},
    RX::AbstractMatrix{Float64},
    RY::AbstractMatrix{Float64},
    pr::AbstractMatrix{Float64},
    pf::AbstractMatrix{Float64},
    TEN::AbstractMatrix{Float64},
    PHIX::AbstractMatrix{Float64},
    PHIY::AbstractMatrix{Float64};
    kphim0,
    phim0_val,
    phimin_val::Real,
    kappa_frac::Real,
    gamma_frac::Real,
    k_frac_max::Real,
    ramp_width::Real,
    rx_floor_prefactor::Real,
)
    Ny1, Nx1 = size(pr)
    ix_rng, jx_rng, iy_rng, jy_rng = active_darcy_face_ranges(Ny1, Nx1)
    copyto!(rx_out, RX)
    copyto!(ry_out, RY)
    @inbounds for j in jx_rng, i in ix_rng
        Peff_x = 0.5 * (pr[i, j] + pr[i, j + 1] - pf[i, j] - pf[i, j + 1])
        sigma_t_x = 0.5 * (TEN[i, j] + TEN[i - 1, j])
        rx_out[i, j] = evaluate_hydrofracture_resistance(
            RX[i, j],
            Peff_x,
            sigma_t_x,
            PHIX[i, j];
            kphim0=kphim0,
            phim0_val=phim0_val,
            phimin_val=phimin_val,
            kappa_frac=kappa_frac,
            gamma_frac=gamma_frac,
            k_frac_max=k_frac_max,
            ramp_width=ramp_width,
            rx_floor_prefactor=rx_floor_prefactor,
        )
    end
    @inbounds for j in jy_rng, i in iy_rng
        Peff_y = 0.5 * (pr[i, j] + pr[i + 1, j] - pf[i, j] - pf[i + 1, j])
        sigma_t_y = 0.5 * (TEN[i, j] + TEN[i, j - 1])
        ry_out[i, j] = evaluate_hydrofracture_resistance(
            RY[i, j],
            Peff_y,
            sigma_t_y,
            PHIY[i, j];
            kphim0=kphim0,
            phim0_val=phim0_val,
            phimin_val=phimin_val,
            kappa_frac=kappa_frac,
            gamma_frac=gamma_frac,
            k_frac_max=k_frac_max,
            ramp_width=ramp_width,
            rx_floor_prefactor=rx_floor_prefactor,
        )
    end
    return nothing
end
