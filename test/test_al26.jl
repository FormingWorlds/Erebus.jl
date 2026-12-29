module TestAl26

using Erebus
using JLD2
using Test

include("../benchmarks/validation_water_budget.jl")
using .WaterBudgetValidation: small_body_config, YEAR_S

"""
Prepare a small body at one age for the reaction and accretion tests.

# Arguments
- `x`, `X`, `T`: Metal volume fraction [-], hydrated mole fraction [-] and temperature [K].
- `al`, `fe`: Select the heat sources.
- `config`: Optional rock configuration with its own heat sources and temperature.

# Returns
- State, coordinates, workspace, configuration, rock indices and marker arrays.

# Throws
- Configuration errors from `init_simulation`.
"""
function body(; x=0.2, X=0.0, T=1000.0, al=true, fe=false, config=nothing)
    cfg = if config === nothing
        b = small_body_config(; X0=X, T0=T, phi0=0.05, reaction=false, heating=al)
        SimulationConfig(;
            grid=b.grid,
            geometry=b.geometry,
            solver=b.solver,
            time=b.time,
            reaction=b.reaction,
            materials=MaterialConfig(;
                tkm0=b.materials.tkm0, XWsolidm_init=b.materials.XWsolidm_init
            ),
            thermodynamics=ThermalConfig(; hr_al=al, hr_fe=fe, phim0=0.05),
            coreformation=CoreFormationConfig(; percolation_active=true, Xfe_bulk=x),
            redox=RedoxConfig(; active=true, serpentinization_redox=false),
            refractory=RefractoryConfig(; active=true, kinetics_active=true),
        )
    else
        config
    end
    return mktempdir() do dir
        st, co, ws, io, _ = Erebus.init_simulation(cfg; output_path=dir)
        io === nothing || close(io)
        st.dt = 1000.0 * YEAR_S
        rock = findall(<(3), st.markers.tm)
        st.markers.XWsolidm0[rock] .= X
        st.markers.XWsolidm[rock] .= X
        return (; st, co, ws, cfg, rock, a=st.markers, metal=st.markers.groups.metal)
    end
end

"""
Sum the total decay power, including the volume occupied by pores.

# Arguments
- `s`: Body with marker amounts in moles and volumetric heat in W/m^3.

# Returns
- Decay power [W] at the current age, averaged over the step.

# Throws
- `DomainError` for invalid input to `radiogenic_heating!`.
"""
function power(s)
    Erebus.radiogenic_heating!(s.st, s.co, s.cfg)
    c = s.a.core
    return sum(s.rock) do m
        x = c.XWsolidm0[m]
        v = c.n_rock_m[m] * ((1 - x) * Erebus.VDˢ + x * Erebus.VWˢ)
        hasproperty(c, :v_metal_m) && (v += c.v_metal_m[m])
        return c.hrtotalm[m] * v / (1 - c.phim[m])
    end
end

"""
Drive iron into or out of the melt.

# Arguments
- `s`: Body with redox chemistry and metal.
- `ferric`: Give the silicate ferric iron if true and ferrous iron otherwise.

# Returns
- `nothing`. Updates iron abundances and the grid.

# Throws
- Errors from marker interpolation.
"""
function melt!(s, ferric)
    g = s.a.groups.redox
    g.nFe2_m[s.rock] .= ferric ? 0.0 : 1.0
    g.nFe3_m[s.rock] .= ferric ? 1.0 : 0.0
    s.a.Fm[s.rock] .= 0.75
    Erebus.interpolate_markers_to_grid!(s.st, s.co, s.cfg)
    return nothing
end

if isdefined(Erebus, :RockMixConfig)
    include("../benchmarks/validation_rock_mix.jl")
end

@testset "Aluminium in dry rock" begin
    if isdefined(Erebus, :RockMixConfig)
        R = RockMixValidation
        @testset "Iron and FeS in dry and hydrated rock" begin
            for mix in R.ROCK_MIXES, X in (0.0, 0.5), T in (700.0, 1300.0)
                cfg = R.mix_body_config(
                    mix;
                    X0=X,
                    flow=true,
                    phi0=0.05,
                    T0=T,
                    refractory=RefractoryConfig(; active=true, kinetics_active=true),
                )
                th = R.RMV.with_fields(cfg.thermodynamics; hr_al=true, hr_fe=false)
                s = body(; X, config=R.RMV.with_fields(cfg; thermodynamics=th))
                initial = s.metal.Xfe_bulk[s.rock]
                before = power(s)
                Erebus.update_pyrolysis!(s.st, s.co, s.cfg)
                @test any(>(1e-6), s.metal.Xfe_bulk[s.rock] - initial)
                @test power(s) / before ≈ 1.0 rtol=1e-12
            end
        end
    end

    @testset "Solid growth as iron forms magnetite" begin
        # Volumes in cm^3 per kg of dry rock. Three moles of Fe give one of magnetite.
        # Robie and Hemingway (1995), USGS Bulletin 2131, Fe and magnetite.
        s = body()
        m = first(s.rock)
        for w in (0.06, 0.12, 0.18), extent in (0.5, 1.0)
            n = 1000w / 55.845
            rock = 1000(1 - w) / 3.3
            iron = n * 7.092
            product = n * extent * 44.52 / 3
            s.metal.Xfe_bulk[m] = iron / (iron + rock)
            s.a.al26_ratio_m[m] = 1.0
            Erebus.radiogenic_heating!(s.st, s.co, s.cfg)
            before = s.a.hrtotalm[m] * (rock + iron)
            after = rock + product + (1 - extent) * iron
            s.metal.Xfe_bulk[m] = (1 - extent) * iron / after
            Erebus._rescale_al26!(s.a.al26_ratio_m, m, rock, rock + product)
            Erebus.radiogenic_heating!(s.st, s.co, s.cfg)
            @test after > rock + iron
            @test s.a.hrtotalm[m] * after / before ≈ 1.0 rtol=1e-12
        end
    end

    @testset "Organic matter and melt at hydration $X" for X in (0.0, 0.5)
        for process in (:organic, :gain, :loss)
            s = body(; X, T=process === :organic ? 1000.0 : 1800.0)
            x = copy(s.metal.Xfe_bulk[s.rock])
            before = power(s)
            if process === :organic
                Erebus.update_pyrolysis!(s.st, s.co, s.cfg)
            else
                melt!(s, process === :loss)
            end
            change = s.metal.Xfe_bulk[s.rock] .- x
            @test all(process === :loss ? <(-1e-6) : >(1e-6), change)
            @test power(s) / before ≈ 1.0 rtol=1e-12
        end
    end

    @testset "Iron heat in silicate is independent of 26Al" begin
        x = Erebus.metal_mass_to_volume_fraction(0.10, 5450.0, 3300.0)
        s = body(; x, al=false, fe=true)
        before = power(s)
        s.a.al26_ratio_m[s.rock] .= 1.1
        @test isfinite(before) && before > 0
        @test isequal(power(s), before)
        control = body(; x)
        initial = power(control)
        control.a.al26_ratio_m[control.rock] .= 1.1
        @test power(control) / initial ≈ 1.1 rtol=1e-12
    end

    @testset "Restart with and without a marker abundance" begin
        s = body()
        expected = ones(length(s.a))
        expected[s.rock[1:2:end]] .= 1.05
        s.a.al26_ratio_m .= expected
        mktempdir() do dir
            path = joinpath(dir, "rock.jld2")
            Erebus.save_state(path, s.st, s.co, s.cfg)
            restored = first(Erebus.load_simulation_state(path))
            @test isequal(restored.markers.al26_ratio_m, expected)
            data = JLD2.load(path)
            delete!(data, "al26_ratio_m")
            old = joinpath(dir, "uniform.jld2")
            JLD2.save(old, data)
            uniform = first(Erebus.load_simulation_state(old))
            @test all(isone, uniform.markers.al26_ratio_m)
            @test hasproperty(uniform.markers, :al26_ratio_m)
        end
    end

    @testset "Marker abundance in an array checkpoint" begin
        s = body()
        r = s.a.al26_ratio_m
        r[first(s.rock)] = 1.05
        metal = (; Xfem=s.metal.Xfem, Xfem0=s.metal.Xfem0, Xfe_bulk=s.metal.Xfe_bulk)
        saved = Erebus._collect_checkpoint_marker_dict(nothing; metal..., al26_ratio_m=r)
        @test isequal(saved[:al26_ratio_m], r)
        @test_throws ArgumentError Erebus._collect_checkpoint_marker_dict(nothing; metal...)
        data = Dict{String,Any}(string(k) => v for (k, v) in pairs(saved))
        restored = Erebus.restore_checkpoint_markers(data, s.a.core, s.cfg)
        @test isequal(restored.al26_ratio_m, r)
        for invalid in (nothing, true, [1.0], trues(length(r)), fill("bad", length(r)))
            data["al26_ratio_m"] = invalid
            @test_throws Erebus.CheckpointError Erebus.restore_checkpoint_markers(
                data, s.a.core, s.cfg
            )
        end
        for invalid in (0.0, -1.0, Inf, -Inf, NaN)
            r[first(s.rock)] = invalid
            data["al26_ratio_m"] = r
            @test_throws Erebus.CheckpointError Erebus.restore_checkpoint_markers(
                data, s.a.core, s.cfg
            )
            @test_throws DomainError Erebus.assert_marker_arrays_invariants(
                s.a, length(s.a)
            )
            @test_throws DomainError Erebus.radiogenic_heating!(s.st, s.co, s.cfg)
        end
    end

    @testset "Dry volumes and abundance must be positive and finite" begin
        r = [1.05]
        for invalid in (0.0, -1.0, Inf, -Inf, NaN)
            @test_throws DomainError Erebus._rescale_al26!(r, 1, invalid, 1.0)
            @test_throws DomainError Erebus._rescale_al26!(r, 1, 1.0, invalid)
            @test isequal(r, [1.05])
        end
    end

    @testset "A daughter marker shares the abundance of its parent" begin
        s = body()
        a = copy(s.a)
        resize!(a, 1)
        a.tm[1] = 1
        a.al26_ratio_m[1] = 1.05
        dims = (s.co.Nym, s.co.Nxm)
        sources = zeros(Int, dims)
        n = Erebus.replenish_markers!(
            a, fill(Inf, dims), sources; coords=s.co, cfg=s.cfg, randomized=false
        )
        @test -1 in sources
        @test n == 1 + count(==(-1), sources)
        @test isequal(a.al26_ratio_m[2:end], fill(1.05, n - 1))
    end

    @testset "Air added around the body starts with unit abundance" begin
        s = body()
        n = length(s.a)
        Erebus.push_marker!(s.a; tm=3)
        resize!(s.a, n + 2)
        s.a.tm[end] = 3
        Erebus.telescope_marker_arrays!(
            s.a;
            old_coords=s.co,
            new_coords=Erebus.compute_telescoped_coordinates(s.co),
            cfg=s.cfg,
        )
        @test length(s.a) > n + 2
        @test hasproperty(s.a, :al26_ratio_m)
        @test all(isone, s.a.al26_ratio_m[(n + 1):end])
    end

    @testset "Accreted dry rock has its own chondritic inventory" begin
        s = body()
        th = s.cfg.thermodynamics
        q = Erebus.Q_radiogenic(
            th.f_al, th.ratio_al, th.E_al, th.t_half_al / log(2), s.st.timesum; dt=s.st.dt
        )
        m = first(s.rock)
        rho = s.cfg.materials.rhosolidm[1]
        iron = s.cfg.coreformation.rho_metal
        for x in (
            0.0,
            Erebus.metal_mass_to_volume_fraction(0.05, iron, rho),
            0.10,
            Erebus.metal_mass_to_volume_fraction(0.182, iron, rho),
            0.2,
        )
            s.a.tm[m] = 3
            s.a.xm[m], s.a.ym[m] = s.co.xcenter, s.co.ycenter
            s.a.al26_ratio_m[m] = 1.05
            n = Erebus.advance_accretion_boundary!(
                0.0, 1.0, s.a; coords=s.co, cfg=s.cfg, Xfe_accreted=x, XWsolid_accreted=0.0
            )
            @test n == 1
            Erebus.radiogenic_heating!(s.st, s.co, s.cfg)
            density = rho * (1 - x) + iron * x
            per_kg = s.a.hrtotalm[m] / (1 - s.a.phim[m]) / density
            if isapprox(x, 0.2)
                @test isone(s.a.al26_ratio_m[m])
            else
                @test per_kg / q ≈ 1.0 rtol=1e-12
            end
        end
    end

    @testset "Reaction paths need the abundance with metal" begin
        s = body()
        a = s.a
        args = (a.groups.redox, a.tkm, a.pfm0, s.cfg.redox)
        @test_throws UndefKeywordError Erebus.update_marker_redox!(args...)
        @test_throws ArgumentError Erebus.update_marker_redox!(
            args...; Xfe_bulk=s.metal.Xfe_bulk, al26_ratio_m=nothing
        )
        @test_throws DimensionMismatch Erebus.update_marker_redox!(
            args...; Xfe_bulk=s.metal.Xfe_bulk, al26_ratio_m=[1.0]
        )
        refractory = a.groups.hcnspo
        pyro = (
            a.tkm,
            s.st.dt,
            a.phim,
            refractory.X_refr_C_m,
            refractory.X_refr_N_m,
            refractory.X_refr_H_m,
            s.cfg.refractory,
        )
        @test_throws UndefKeywordError Erebus.update_marker_pyrolysis!(pyro...)
        @test_throws ArgumentError Erebus.update_marker_pyrolysis!(
            pyro...; Xfe_bulk=s.metal.Xfe_bulk, al26_ratio_m=nothing
        )
        @test_throws DimensionMismatch Erebus.update_marker_pyrolysis!(
            pyro...; Xfe_bulk=s.metal.Xfe_bulk, al26_ratio_m=[1.0]
        )
    end

    @testset "A shorter step uses the composition before the reaction" begin
        s = body()
        s.a.al26_ratio_m[s.rock] .= 1.05
        s.st.dt /= 2
        power(s)
        expected = copy(s.a.hrtotalm)
        s.st.dt *= 2
        power(s)
        Erebus.snapshot_radiogenic_step_start!(s.ws, s.st, s.cfg)
        Erebus.update_pyrolysis!(s.st, s.co, s.cfg)
        Erebus.interpolate_markers_to_grid!(
            s.st,
            s.co,
            s.cfg;
            p2m_workspace=s.ws.p2m,
            thread_buffers=s.ws.thread_buffers,
            interp_arrays=s.ws.interp_arrays,
        )
        reacted = copy(s.a.al26_ratio_m)
        @test all(>(1.05), reacted[s.rock])
        s.st.dt /= 2
        Erebus._update_radiogenic_heating_for_dt!(s.st, s.co, s.cfg, s.ws)
        @test isequal(s.a.hrtotalm, expected)
        @test isequal(s.a.al26_ratio_m, reacted)
        @test all(isequal(1.05), s.ws.al26_ratio_hr_step_start[s.rock])
        s.st.dt = -1.0
        @test_throws DomainError Erebus._update_radiogenic_heating_for_dt!(
            s.st, s.co, s.cfg, s.ws
        )
        @test isequal(s.a.al26_ratio_m, reacted)
    end
end

end
