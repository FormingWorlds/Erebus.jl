using Erebus
using Erebus.Numerics
using LinearAlgebra
using Random
using SparseArrays
using StaticArrays
using Test

@testset "High-Resolution Marker Lattice, Rock-Halo CFL, Tiled Reactions, and Stokes-Skip" begin
    @testset "GridConfig markers_per_cell validation and GridCoordinates wiring" begin
        cfg_def = default_config()
        @test cfg_def.grid.markers_per_cell_x == 4
        @test cfg_def.grid.markers_per_cell_y == 4

        @test_throws DomainError validate_config(
            SimulationConfig(; grid=GridConfig(; markers_per_cell_x=1))
        )
        @test_throws DomainError validate_config(
            SimulationConfig(; grid=GridConfig(; markers_per_cell_y=0))
        )

        # Low-level synthetic GridCoordinates still supports Nxmc=1, Nymc=1
        c_synth = GridCoordinates(5, 5; Nxmc=1, Nymc=1)
        @test c_synth.Nxmc == 1
        @test c_synth.start_marknum == 16

        cfg_3x3 = SimulationConfig(;
            grid=GridConfig(;
                Nx=9,
                Ny=9,
                xsize=120_000.0,
                ysize=120_000.0,
                markers_per_cell_x=3,
                markers_per_cell_y=3,
            ),
            geometry=GeometryConfig(;
                rplanet=40_000.0, rcrust=40_000.0, xcenter=60_000.0, ycenter=60_000.0
            ),
        )
        validate_config(cfg_3x3)
        c3 = GridCoordinates(cfg_3x3)
        @test c3.Nxmc == 3
        @test c3.Nymc == 3
        @test c3.start_marknum == 8 * 8 * 9

        cfg_2x2 = override_config(
            cfg_3x3,
            Dict{String,Any}(
                "grid.markers_per_cell_x" => 2, "grid.markers_per_cell_y" => 2
            ),
        )
        c2 = GridCoordinates(cfg_2x2)
        @test c2.Nxmc == 2
        @test c2.Nymc == 2
        @test c2.start_marknum == 8 * 8 * 4
    end

    @testset "Telescoping buffer marker density aligns with custom Nxmc x Nymc" begin
        mktempdir() do tmpdir
            cfg_tele = SimulationConfig(;
                grid=GridConfig(;
                    Nx=9,
                    Ny=9,
                    xsize=100_000.0,
                    ysize=100_000.0,
                    markers_per_cell_x=3,
                    markers_per_cell_y=3,
                ),
                geometry=GeometryConfig(;
                    rplanet=20_000.0, rcrust=20_000.0, xcenter=50_000.0, ycenter=50_000.0
                ),
                telescoping=TelescopingConfig(;
                    active=true,
                    r_threshold_fraction=0.5,
                    max_telescope_levels=2,
                    buffer_markers_per_cell=16,
                ),
                output=OutputConfig(; mode=:telemetry, save_final=false, output_dir=tmpdir),
            )
            st, crd, ws, tio, _ = init_simulation(cfg_tele; output_path=tmpdir)
            tio !== nothing && close(tio)
            @test length(st.markers) == 8 * 8 * 9
            crd_ref = Ref(crd)
            # Trigger 1 doubling: 8x8 = 64 old cells -> 16x16 = 256 new cells (192 buffer cells)
            st.accumulators.rplanet = 30_000.0
            expanded = Erebus.telescope_domain!(st, crd_ref, cfg_tele, ws)
            @test expanded == true
            @test crd_ref[].Nxmc == 3
            @test crd_ref[].Nymc == 3
            # 576 existing markers + 192 buffer cells * 9 markers/cell = 2304 markers
            @test length(st.markers) == 8 * 8 * 9 + (16 * 16 - 8 * 8) * 9
            Erebus._finalize_simulation_loop!(ws, nothing)

            # Anisotropic 4 x 3 lattice preserves (4, 3) orientation in new buffer cells
            cfg_aniso = override_config(
                cfg_tele,
                Dict{String,Any}(
                    "grid.markers_per_cell_x" => 4, "grid.markers_per_cell_y" => 3
                ),
            )
            st_a, crd_a, ws_a, tio_a, _ = init_simulation(
                cfg_aniso; output_path=joinpath(tmpdir, "aniso")
            )
            tio_a !== nothing && close(tio_a)
            @test length(st_a.markers) == 8 * 8 * 12
            crd_a_ref = Ref(crd_a)
            st_a.accumulators.rplanet = 30_000.0
            @test Erebus.telescope_domain!(st_a, crd_a_ref, cfg_aniso, ws_a) == true
            @test length(st_a.markers) == 8 * 8 * 12 + (16 * 16 - 8 * 8) * 12
            dx_a = crd_a_ref[].dx
            dy_a = crd_a_ref[].dy
            in_cell11 = [
                m for
                m in 1:length(st_a.markers) if 0.0 <= st_a.markers.core.xm[m] < dx_a &&
                    0.0 <= st_a.markers.core.ym[m] < dy_a
            ]
            @test length(in_cell11) == 12
            @test length(unique(round.(st_a.markers.core.xm[in_cell11]; digits=3))) == 4
            @test length(unique(round.(st_a.markers.core.ym[in_cell11]; digits=3))) == 3
            @test_throws DomainError Erebus.telescope_marker_arrays!(
                st_a.markers;
                old_coords=crd_a,
                new_coords=crd_a_ref[],
                sub_lattice=(0, 3),
                cfg=cfg_aniso,
            )
            # Explicit non-square scalar buffer_markers_per_cell (12 -> 3 x 4) also works cleanly
            st_b, crd_b, ws_b, tio_b, _ = init_simulation(
                cfg_aniso; output_path=joinpath(tmpdir, "scalar12")
            )
            tio_b !== nothing && close(tio_b)
            n_b = Erebus.telescope_marker_arrays!(
                st_b.markers;
                old_coords=crd_b,
                new_coords=crd_a_ref[],
                buffer_markers_per_cell=12,
                cfg=cfg_aniso,
            )
            @test n_b == 8 * 8 * 12 + (16 * 16 - 8 * 8) * 12
            Erebus._finalize_simulation_loop!(ws_b, nothing)
            Erebus._finalize_simulation_loop!(ws_a, nothing)
        end
    end

    @testset "TimeConfig.dxymax_air validation and dynamic 1-cell rock_halo_p CFL" begin
        @test iszero(default_config().time.dxymax_air)
        # Raising dxymax above 0.05 without touching dxymax_air (sentinel 0.0) stays valid
        cfg_hi_cfl = override_config(
            default_config(), Dict{String,Any}("time.dxymax" => 0.25)
        )
        @test isapprox(cfg_hi_cfl.time.dxymax, 0.25; atol=1.0e-15)
        @test isapprox(Erebus._effective_dxymax_air(cfg_hi_cfl.time), 0.25; atol=1.0e-15)

        @test_throws DomainError validate_config(
            SimulationConfig(; time=TimeConfig(; dxymax=0.05, dxymax_air=-0.01))
        )
        @test_throws DomainError validate_config(
            SimulationConfig(; time=TimeConfig(; dxymax=0.10, dxymax_air=0.05))
        )
        @test_throws DomainError validate_config(
            SimulationConfig(; time=TimeConfig(; dxymax=0.05, dxymax_air=0.55))
        )
        @test_throws DomainError validate_config(
            SimulationConfig(; time=TimeConfig(; dxymax=0.05, dxymax_air=NaN))
        )

        # Synthetic 17x17 grid with a small central rock body (R_p = 15 km in 100 km box)
        mktempdir() do tmpdir
            cfg_halo = SimulationConfig(;
                grid=GridConfig(; Nx=17, Ny=17, xsize=100_000.0, ysize=100_000.0),
                geometry=GeometryConfig(;
                    rplanet=15_000.0, rcrust=15_000.0, xcenter=50_000.0, ycenter=50_000.0
                ),
                time=TimeConfig(; dxymax=0.05, dxymax_air=0.40),
                output=OutputConfig(; mode=:telemetry, save_final=false, output_dir=tmpdir),
            )
            st, crd, ws, tio, _ = init_simulation(cfg_halo; output_path=tmpdir)
            tio !== nothing && close(tio)
            Erebus.interpolate_markers_to_grid!(
                st,
                crd,
                cfg_halo;
                p2m_workspace=ws.p2m,
                thread_buffers=ws.thread_buffers,
                interp_arrays=ws.interp_arrays,
                rock_sums=ws.rock_sums,
                rock_p_raw=ws.rock_p_raw,
                rock_halo_p=ws.rock_halo_p,
            )
            # Corner P-node (2, 2) is pure sticky air; center P-node (9, 9) is inside rock_halo_p
            @test ws.rock_halo_p[9, 9] == true
            @test ws.rock_halo_p[2, 2] == false
            @test count(ws.rock_halo_p) > count(ws.rock_p_raw)

            Ny1, Nx1 = crd.Ny1, crd.Nx1
            vx = zeros(Float64, Ny1, Nx1)
            vy = zeros(Float64, Ny1, Nx1)
            vxf = zeros(Float64, Ny1, Nx1)
            vyf = zeros(Float64, Ny1, Nx1)
            # Slow rock velocity (1e-8 m/s) at center + 10x faster corner sticky-air eddy (1e-7 m/s)
            vx[9, 9] = 1.0e-8
            vy[2, 2] = 1.0e-7
            dt_in = 1.0e13

            dt_strict = compute_displacement_timestep(
                vx,
                vy,
                vxf,
                vyf,
                dt_in,
                0.0;
                coords=crd,
                dxymax_val=0.05,
                dxymax_air_val=0.05,
                rock_halo_p=ws.rock_halo_p,
            )
            dt_halo = compute_displacement_timestep(
                vx,
                vy,
                vxf,
                vyf,
                dt_in,
                0.0;
                coords=crd,
                dxymax_val=0.05,
                dxymax_air_val=0.40,
                rock_halo_p=ws.rock_halo_p,
            )
            @test isapprox(dt_strict, 0.05 * crd.dy / 1.0e-7; rtol=1.0e-12)
            # Pure air allows 0.40 * dy / 1e-7 = 4e6 * dy, while rock enforces 0.05 * dx / 1e-8 = 5e6 * dx -> 8x speedup!
            @test isapprox(dt_halo, 0.40 * crd.dy / 1.0e-7; rtol=1.0e-12)

            # Raising rock velocity to 2e-8 m/s makes rock CFL (0.05 * dx / 2e-8 = 2.5e6 * dx) tighter than air!
            vx[9, 9] = 2.0e-8
            dt_rock_bound = compute_adaptive_timestep(
                vx,
                vy,
                vxf,
                vyf,
                dt_in,
                0.0;
                coords=crd,
                dxymax_val=0.05,
                dxymax_air_val=0.40,
                rock_halo_p=ws.rock_halo_p,
                dt_longest_val=1.0e15,
            )
            @test isapprox(dt_rock_bound, 0.05 * crd.dx / 2.0e-8; rtol=1.0e-12)

            # Unpopulated all-false rock_halo_p fails safe to strict dxymax everywhere
            empty_halo = zeros(Bool, Ny1, Nx1)
            dt_empty_halo = compute_displacement_timestep(
                vx,
                vy,
                vxf,
                vyf,
                dt_in,
                0.0;
                coords=crd,
                dxymax_val=0.05,
                dxymax_air_val=0.40,
                rock_halo_p=empty_halo,
            )
            @test isapprox(dt_empty_halo, 0.05 * crd.dy / 1.0e-7; rtol=1.0e-12)

            # Asymmetric rock_halo_p at (4, 13) verifies non-transposed indexing and fluid caps
            asym_halo = zeros(Bool, Ny1, Nx1)
            asym_halo[4, 13] = true
            vx_a = zeros(Float64, Ny1, Nx1)
            vy_a = zeros(Float64, Ny1, Nx1)
            vxf_a = zeros(Float64, Ny1, Nx1)
            vyf_a = zeros(Float64, Ny1, Nx1)
            vxf_a[4, 13] = 3.0e-8
            vyf_a[13, 4] = 8.0e-8
            dt_asym = compute_displacement_timestep(
                vx_a,
                vy_a,
                vxf_a,
                vyf_a,
                dt_in,
                0.0;
                coords=crd,
                dxymax_val=0.05,
                dxymax_fluid_val=0.15,
                dxymax_air_val=0.40,
                rock_halo_p=asym_halo,
            )
            # Rock-halo vxf at (4, 13) gives 0.15*dx / 3e-8 = 5e6*dx; air vyf at (13, 4) gives 0.40*dy / 8e-8 = 5e6*dy;
            # transposed indexing would treat (13, 4) as rock and cut dt to 0.15*dy / 8e-8 = 1.875e6*dy!
            @test isapprox(dt_asym, 0.15 * crd.dx / 3.0e-8; rtol=1.0e-12)
            Erebus._finalize_simulation_loop!(ws, nothing)
        end
    end

    @testset "4-color tiled perform_thermochemical_reaction! parity and -t 1 vs -t 4 determinism" begin
        coords_r = GridCoordinates(17, 17; xsize=100_000.0, ysize=100_000.0)
        Ny1, Nx1 = coords_r.Ny1, coords_r.Nx1
        marknum = coords_r.start_marknum
        rng = MersenneTwister(20261211)

        xm = copy(vec([coords_r.xxm[jx] for iy in 1:coords_r.Nym, jx in 1:coords_r.Nxm]))
        ym = copy(vec([coords_r.yym[iy] for iy in 1:coords_r.Nym, jx in 1:coords_r.Nxm]))
        tm = Int8[
            hypot(xm[m] - 50_000.0, ym[m] - 50_000.0) <= 38_000.0 ? Int8(1) : Int8(3) for
            m in 1:marknum
        ]
        tk2 = [
            300.0 +
            450.0 * exp(
                -((coords_r.xp[j] - 50_000.0)^2 + (coords_r.yp[i] - 50_000.0)^2) /
                (25_000.0^2),
            ) for i in 1:Ny1, j in 1:Nx1
        ]
        pf = fill(2.5e7, Ny1, Nx1)
        rcfg = ReactionConfig(;
            active=true,
            hydration_active=true,
            dehydration_active=true,
            equilibrium_mode=:solid_solution,
        )

        function run_rxn_case(use_tiled::Bool)
            XW0 = fill(0.04, marknum)
            XW = copy(XW0)
            phim = [tm[m] < 3 ? 0.15 + 0.05 * rand(rng) : 0.0 for m in 1:marknum]
            Random.seed!(rng, 20261211)
            phim = [tm[m] < 3 ? 0.15 + 0.05 * rand(rng) : 0.0 for m in 1:marknum]
            phinew = copy(phim)
            pfm0 = fill(2.0e7, marknum)
            DMP = zeros(Ny1, Nx1)
            DHP = zeros(Ny1, Nx1)
            DQPF = zeros(Ny1, Nx1)
            C_rxn = zeros(Ny1, Nx1)
            DMPSUM = zeros(Ny1, Nx1)
            DHPSUM = zeros(Ny1, Nx1)
            WTPSUM = zeros(Ny1, Nx1)
            DQPFSUM = zeros(Ny1, Nx1)
            CRXNSUM = zeros(Ny1, Nx1)
            ws_p2m = use_tiled ? P2MTiledWorkspace(coords_r, marknum, 4) : nothing
            Erebus.perform_thermochemical_reaction!(
                DMP,
                DHP,
                DMPSUM,
                DHPSUM,
                WTPSUM,
                pf,
                tk2,
                tm,
                xm,
                ym,
                XW0,
                XW,
                phim,
                phinew,
                pfm0,
                marknum,
                3.15e10,
                2,
                1;
                coords=coords_r,
                DQPF=DQPF,
                DQPFSUM=DQPFSUM,
                C_rxn=C_rxn,
                CRXNSUM=CRXNSUM,
                cfg=rcfg,
                backload_step1=false,
                p2m_workspace=ws_p2m,
            )
            return (; DMP, DHP, DQPF, C_rxn, XW, phinew, pfm0)
        end

        ref_serial = run_rxn_case(false)
        res_tiled = run_rxn_case(true)
        @test 1.0e-18 < maximum(abs, res_tiled.DMP) < 1.0e-5
        @test isapprox(res_tiled.DMP, ref_serial.DMP; rtol=1.0e-13, atol=1.0e-22)
        @test isapprox(res_tiled.DHP, ref_serial.DHP; rtol=1.0e-13, atol=1.0e-15)
        @test isapprox(res_tiled.DQPF, ref_serial.DQPF; rtol=1.0e-13, atol=1.0e-22)
        @test isapprox(res_tiled.C_rxn, ref_serial.C_rxn; rtol=1.0e-13, atol=1.0e-15)
        @test reinterpret(UInt64, res_tiled.XW) == reinterpret(UInt64, ref_serial.XW)
        @test reinterpret(UInt64, res_tiled.phinew) ==
            reinterpret(UInt64, ref_serial.phinew)

        # Unphysical marker wet solid fraction > 1 inside tiled scatter unwraps DomainError cleanly
        XW0_bad = fill(0.04, marknum)
        m_bad = findfirst(m -> tm[m] < 3, 1:marknum)
        XW0_bad[m_bad] = 1.5
        @test_throws DomainError Erebus.perform_thermochemical_reaction!(
            zeros(Ny1, Nx1),
            zeros(Ny1, Nx1),
            zeros(Ny1, Nx1),
            zeros(Ny1, Nx1),
            zeros(Ny1, Nx1),
            pf,
            tk2,
            tm,
            xm,
            ym,
            XW0_bad,
            fill(0.04, marknum),
            [tm[m] < 3 ? 0.15 : 0.0 for m in 1:marknum],
            [tm[m] < 3 ? 0.15 : 0.0 for m in 1:marknum],
            fill(2.0e7, marknum),
            marknum,
            3.15e10,
            2,
            1;
            coords=coords_r,
            cfg=rcfg,
            backload_step1=false,
            p2m_workspace=P2MTiledWorkspace(coords_r, marknum, 4),
        )

        # Subprocess -t 1 vs -t 4 bitwise identity on tiled reaction + metal/silicate segregation redistribution
        repo_root = normpath(joinpath(@__DIR__, ".."))
        script_det = """
        using Erebus, Random
        coords = GridCoordinates(13, 13; xsize=100_000.0, ysize=100_000.0)
        Ny1, Nx1 = coords.Ny1, coords.Nx1
        Ny, Nx = coords.Ny, coords.Nx
        marknum = coords.start_marknum
        xm = vec([coords.xxm[jx] for iy in 1:coords.Nym, jx in 1:coords.Nxm])
        ym = vec([coords.yym[iy] for iy in 1:coords.Nym, jx in 1:coords.Nxm])
        tm = Int8[hypot(xm[m] - 50_000.0, ym[m] - 50_000.0) <= 38_000.0 ? Int8(1) : Int8(3) for m in 1:marknum]
        tk2 = [320.0 + 400.0 * exp(-((coords.xp[j] - 50_000.0)^2 + (coords.yp[i] - 50_000.0)^2) / (25_000.0^2)) for i in 1:Ny1, j in 1:Nx1]
        pf = fill(2.0e7, Ny1, Nx1)
        XW0 = fill(0.03, marknum); XW = copy(XW0)
        phim = [tm[m] < 3 ? 0.16 : 0.0 for m in 1:marknum]; phinew = copy(phim)
        pfm0 = fill(2.0e7, marknum)
        DMP = zeros(Ny1, Nx1); DHP = zeros(Ny1, Nx1); DQPF = zeros(Ny1, Nx1); C_rxn = zeros(Ny1, Nx1)
        ws_p2m = Erebus.P2MTiledWorkspace(coords, marknum, 4)
        Erebus.perform_thermochemical_reaction!(
            DMP, DHP, zeros(Ny1, Nx1), zeros(Ny1, Nx1), zeros(Ny1, Nx1),
            pf, tk2, tm, xm, ym, XW0, XW, phim, phinew, pfm0, marknum, 2.0e10, 2, 1;
            coords=coords, DQPF=DQPF, DQPFSUM=zeros(Ny1, Nx1), C_rxn=C_rxn, CRXNSUM=zeros(Ny1, Nx1),
            cfg=ReactionConfig(; active=true, hydration_active=true, dehydration_active=true, equilibrium_mode=:solid_solution),
            backload_step1=false, p2m_workspace=ws_p2m,
        )
        # Exercise _redistribute_metal_markers! and _redistribute_silicate_sp_markers!
        rng = MersenneTwister(77)
        Xfe_bulk = [tm[m] < 3 ? 0.08 + 0.04 * rand(rng) : 0.0 for m in 1:marknum]
        Xfem = 0.5 .* Xfe_bulk
        Xfe_H = fill(120.0, marknum); Xfe_C = fill(250.0, marknum); Xfe_N = fill(40.0, marknum); Xfe_S = fill(800.0, marknum)
        C_sp = [tm[m] < 3 ? 200.0 + 50.0 * rand(rng) : 0.0 for m in 1:marknum]
        w3d = [Erebus.marker_out_of_plane_length(xm[m], ym[m], 50_000.0, 50_000.0) for m in 1:marknum]
        W_cell = fill(1.0e8, Ny, Nx); M_fe_cell = fill(1.0e7, Ny, Nx); m_fe = fill(1.05e7, Ny, Nx)
        m_solid_cell = fill(3.0e6, Ny, Nx); cap_cell = fill(5.0e7, Ny, Nx)
        m_H = fill(1.2e9, Ny, Nx); m_C = fill(2.5e9, Ny, Nx); m_N = fill(4.0e8, Ny, Nx); m_S = fill(8.0e9, Ny, Nx)
        Erebus._redistribute_metal_markers!(
            Xfe_bulk, Xfem, xm, ym, tm, marknum, m_fe, M_fe_cell, m_solid_cell, cap_cell, W_cell, CoreFormationConfig();
            Xfe_H_m=Xfe_H, Xfe_C_m=Xfe_C, Xfe_N_m=Xfe_N, Xfe_S_m=Xfe_S,
            m_fe_H=m_H, m_fe_C=m_C, m_fe_N=m_N, m_fe_S=m_S, track_volatiles=true,
            xcenter=50_000.0, ycenter=50_000.0, rplanet=38_000.0, dx_val=coords.dx, dy_val=coords.dy,
            Nx_val=Nx, Ny_val=Ny, dr_min=0.5*coords.dx, spherical_metric=true, w3d_m=w3d,
        )
        Erebus._redistribute_silicate_sp_markers!(
            C_sp, fill(2.0e10, Ny, Nx), fill(2.05e10, Ny, Nx), W_cell, m_fe, Xfe_bulk, xm, ym, tm, marknum;
            cell_cur=zeros(Ny, Nx), cell_min=zeros(Ny, Nx), cell_max=zeros(Ny, Nx), W_sil_new=fill(8.95e7, Ny, Nx),
            xcenter=50_000.0, ycenter=50_000.0, rplanet=38_000.0, dx_val=coords.dx, dy_val=coords.dy,
            Nx_val=Nx, Ny_val=Ny, dr_min=0.5*coords.dx, spherical_metric=true, w3d_m=w3d,
        )
        for a in (DMP, DQPF, DHP, C_rxn, XW, phinew, Xfe_bulk, Xfe_H, C_sp)
            println(join(string.(reinterpret(UInt64, vec(a)); base=16), ' '))
        end
        """
        julia_bin = Base.julia_cmd().exec[1]
        # Bits of every value of the 9 arrays
        bits(n) =
            split(read(`$julia_bin --project=$repo_root -t $n -e $script_det`, String))
        bits_t1, bits_t4 = bits(1), bits(4)
        @test length(bits_t1) == length(bits_t4) == 4 * 14^2 + 5 * 48^2
        @test count(bits_t1 .!= bits_t4) == 0

        # In-process parent execution of threaded metal and silicate-melt marker redistribution
        Ny_r, Nx_r = coords_r.Ny, coords_r.Nx
        dr_min_r = 0.5 * coords_r.dx
        Xfe_b = [tm[m] < 3 ? 0.10 : 0.0 for m in 1:marknum]
        Xfe_m = 0.5 .* Xfe_b
        Xfe_H = fill(100.0, marknum)
        Xfe_C = fill(200.0, marknum)
        Xfe_N = fill(30.0, marknum)
        Xfe_S = fill(600.0, marknum)
        C_sp = [
            tm[m] < 3 ? 120.0 + 140.0 * (xm[m] / coords_r.xsize) : 0.0 for m in 1:marknum
        ]
        w3d = [
            Erebus.marker_out_of_plane_length(xm[m], ym[m], 50_000.0, 50_000.0) for
            m in 1:marknum
        ]
        W_c = zeros(Ny_r, Nx_r)
        M_fe_c = zeros(Ny_r, Nx_r)
        M_sp_init = zeros(Ny_r, Nx_r)
        init_fe_sum = 0.0
        for m in 1:marknum
            tm[m] < 3 || continue
            rm = hypot(xm[m] - 50_000.0, ym[m] - 50_000.0)
            rm <= 38_000.0 || continue
            wm = Erebus._marker_segregation_weight(m, rm, dr_min_r, true, w3d)
            jc = clamp(Int(floor(xm[m] / coords_r.dx)) + 1, 1, Nx_r)
            ic = clamp(Int(floor(ym[m] / coords_r.dy)) + 1, 1, Ny_r)
            W_c[ic, jc] += wm
            M_fe_c[ic, jc] += Xfe_b[m] * wm
            M_sp_init[ic, jc] += (1.0 - Xfe_b[m]) * wm * C_sp[m]
            init_fe_sum += Xfe_b[m] * wm
        end
        m_fe_c = [
            j <= Nx_r ÷ 2 ? 1.15 * M_fe_c[i, j] : 0.85 * M_fe_c[i, j] for
            i in 1:Ny_r, j in 1:Nx_r
        ]
        cap_c = max.(0.60 .* W_c .- M_fe_c, 0.0)
        M_sp_target = [
            j <= Nx_r ÷ 2 ? 0.92 * M_sp_init[i, j] : 1.08 * M_sp_init[i, j] for
            i in 1:Ny_r, j in 1:Nx_r
        ]
        Erebus._redistribute_metal_markers!(
            Xfe_b,
            Xfe_m,
            xm,
            ym,
            tm,
            marknum,
            m_fe_c,
            M_fe_c,
            0.3 .* M_fe_c,
            cap_c,
            W_c,
            CoreFormationConfig();
            Xfe_H_m=Xfe_H,
            Xfe_C_m=Xfe_C,
            Xfe_N_m=Xfe_N,
            Xfe_S_m=Xfe_S,
            m_fe_H=100.0 .* m_fe_c,
            m_fe_C=200.0 .* m_fe_c,
            m_fe_N=30.0 .* m_fe_c,
            m_fe_S=600.0 .* m_fe_c,
            track_volatiles=true,
            xcenter=50_000.0,
            ycenter=50_000.0,
            rplanet=38_000.0,
            dx_val=coords_r.dx,
            dy_val=coords_r.dy,
            Nx_val=Nx_r,
            Ny_val=Ny_r,
            dr_min=dr_min_r,
            spherical_metric=true,
            w3d_m=w3d,
        )
        W_sil_new_c = max.(W_c .- m_fe_c, 0.0)
        Erebus._redistribute_silicate_sp_markers!(
            C_sp,
            M_sp_init,
            M_sp_target,
            W_c,
            m_fe_c,
            Xfe_b,
            xm,
            ym,
            tm,
            marknum;
            cell_cur=zeros(Ny_r, Nx_r),
            cell_min=zeros(Ny_r, Nx_r),
            cell_max=zeros(Ny_r, Nx_r),
            W_sil_new=W_sil_new_c,
            xcenter=50_000.0,
            ycenter=50_000.0,
            rplanet=38_000.0,
            dx_val=coords_r.dx,
            dy_val=coords_r.dy,
            Nx_val=Nx_r,
            Ny_val=Ny_r,
            dr_min=dr_min_r,
            spherical_metric=true,
            w3d_m=w3d,
        )
        final_fe_sum = sum(
            Xfe_b[m] * Erebus._marker_segregation_weight(
                m, hypot(xm[m] - 50_000.0, ym[m] - 50_000.0), dr_min_r, true, w3d
            ) for m in 1:marknum if
            tm[m] < 3 && hypot(xm[m] - 50_000.0, ym[m] - 50_000.0) <= 38_000.0
        )
        final_sp_sum = sum(
            (1.0 - Xfe_b[m]) *
            C_sp[m] *
            Erebus._marker_segregation_weight(
                m, hypot(xm[m] - 50_000.0, ym[m] - 50_000.0), dr_min_r, true, w3d
            ) for m in 1:marknum if
            tm[m] < 3 && hypot(xm[m] - 50_000.0, ym[m] - 50_000.0) <= 38_000.0
        )
        @test isapprox(final_fe_sum, init_fe_sum; rtol=1.0e-12)
        @test isapprox(final_sp_sum, sum(M_sp_init); rtol=1.0e-12)
        @test minimum(Xfe_b[tm .< 3]) < 0.10 < maximum(Xfe_b)
    end

    @testset "Quiescent Stokes-Skip config validation, restart allowlist, and 10-guard discrimination" begin
        sv_def = SolverConfig()
        @test sv_def.stokes_skip_active == false
        @test sv_def.stokes_skip_max_interval == 10
        @test isapprox(sv_def.stokes_skip_max_disp_cells, 5.0e-2; rtol=1.0e-12)
        @test isapprox(sv_def.stokes_skip_max_vel_err_cells, 2.0e-3; rtol=1.0e-12)
        @test isapprox(sv_def.stokes_skip_max_ve_stress_Pa, 2.5e4; rtol=1.0e-12)

        @test_throws DomainError validate_config(
            SimulationConfig(; solver=SolverConfig(; stokes_skip_max_interval=0))
        )
        @test_throws DomainError validate_config(
            SimulationConfig(; solver=SolverConfig(; stokes_skip_max_disp_cells=0.0))
        )
        @test_throws DomainError validate_config(
            SimulationConfig(; solver=SolverConfig(; stokes_skip_max_disp_cells=0.6))
        )
        @test_throws DomainError validate_config(
            SimulationConfig(; solver=SolverConfig(; stokes_skip_max_vel_err_cells=0.0))
        )
        @test_throws DomainError validate_config(
            SimulationConfig(; solver=SolverConfig(; stokes_skip_max_ve_stress_Pa=-1.0))
        )
        @test_throws DomainError validate_config(
            SimulationConfig(; solver=SolverConfig(; stokes_skip_max_dT_K=0.0))
        )
        @test_throws DomainError validate_config(
            SimulationConfig(; solver=SolverConfig(; stokes_skip_max_dlog_phi=0.0))
        )
        @test_throws DomainError validate_config(
            SimulationConfig(; solver=SolverConfig(; stokes_skip_max_dlog_eta=0.0))
        )
        @test_throws DomainError validate_config(
            SimulationConfig(; solver=SolverConfig(; stokes_skip_max_dphi_rxn=-1.0e-5))
        )
        @test_throws DomainError validate_config(
            SimulationConfig(; solver=SolverConfig(; stokes_skip_max_v_seg=-1.0))
        )

        # compare_restart_configs allows changing dxymax_air and stokes_skip_* on restart
        cfg_a = default_config()
        cfg_b = override_config(
            cfg_a,
            Dict{String,Any}(
                "time.dxymax_air" => 0.35,
                "solver.stokes_skip_active" => true,
                "solver.stokes_skip_max_interval" => 6,
                "solver.stokes_skip_max_ve_stress_Pa" => 1.5e4,
            ),
        )
        @test isempty(compare_restart_configs(cfg_a, cfg_b))
        # Changing grid.markers_per_cell_x on restart is forbidden
        cfg_c = override_config(cfg_a, Dict{String,Any}("grid.markers_per_cell_x" => 3))
        @test "grid.markers_per_cell_x" in compare_restart_configs(cfg_a, cfg_c)

        # Quiescent conductive cooling integration: skips steps 3..6, refreshes at step 7, matches full solve
        mktempdir() do tmpdir
            base_quiescent = SimulationConfig(;
                grid=GridConfig(; Nx=33, Ny=33, xsize=140_000.0, ysize=140_000.0),
                geometry=GeometryConfig(;
                    rplanet=45_000.0, rcrust=45_000.0, xcenter=70_000.0, ycenter=70_000.0
                ),
                time=TimeConfig(;
                    start_time=15.0e6,
                    endtime=15.5e6,
                    dt_initial=1_500.0,
                    dt_longest=3_000.0,
                    n_steps=8,
                ),
                thermodynamics=ThermalConfig(;
                    hr_al=true,
                    ratio_al=5.0e-5,
                    tmsolidphase=1400.0,
                    surface_temperature=:insulated,
                ),
                materials=MaterialConfig(; tkm0=SVector(210.0, 210.0, 170.0)),
                reaction=ReactionConfig(;
                    active=true,
                    hydration_active=true,
                    dehydration_active=true,
                    equilibrium_mode=:solid_solution,
                ),
                solver=SolverConfig(;
                    darcy_elimination=true,
                    randomize_composition=false,
                    seed=42,
                    stokes_skip_active=false,
                    stokes_skip_max_interval=4,
                ),
                output=OutputConfig(;
                    mode=:snapshots,
                    savematstep=8,
                    save_final=false,
                    output_dir=joinpath(tmpdir, "full"),
                ),
            )
            cfg_skip = override_config(
                base_quiescent,
                Dict{String,Any}(
                    "solver.stokes_skip_active" => true,
                    "output.output_dir" => joinpath(tmpdir, "skip_run"),
                ),
            )

            st_full = run_simulation(base_quiescent; output_path=joinpath(tmpdir, "full"))
            st_skip_run = run_simulation(cfg_skip; output_path=joinpath(tmpdir, "skip_run"))
            @test st_skip_run.timestep == 8
            @test 3 <= st_skip_run.accumulators.stokes_skips_total <= 5
            @test isapprox(st_skip_run.grids.tk2, st_full.grids.tk2; rtol=1.0e-4)
            @test isapprox(st_skip_run.grids.pr, st_full.grids.pr; rtol=1.0e-3)
            @test isapprox(st_skip_run.grids.pf, st_full.grids.pf; rtol=1.0e-3)
            v_cell_tol =
                1.0e-3 * (base_quiescent.grid.xsize / (base_quiescent.grid.Nx - 1)) /
                st_full.dt
            @test isapprox(
                st_skip_run.grids.vx, st_full.grids.vx; rtol=5.0e-2, atol=v_cell_tol
            )
            @test isapprox(
                st_skip_run.grids.vy, st_full.grids.vy; rtol=5.0e-2, atol=v_cell_tol
            )
            @test isapprox(
                st_skip_run.grids.qxD, st_full.grids.qxD; rtol=5.0e-2, atol=1.0e-16
            )

            # Checkpoint save/load roundtrip preserves non-zero stokes_skips_total
            ckpt_path = joinpath(tmpdir, "skip_run", "output_00008.jld2")
            @test isfile(ckpt_path)
            st_loaded, _, _ = load_simulation_state(ckpt_path; current_cfg=cfg_skip)
            @test st_loaded.accumulators.stokes_skips_total ==
                st_skip_run.accumulators.stokes_skips_total

            # Direct unit tests of individual _can_skip_stokes_darcy guards and self-abort fallback
            st_g, crd_g, ws_g, tio_g, _ = init_simulation(
                cfg_skip; output_path=joinpath(tmpdir, "guards")
            )
            tio_g !== nothing && close(tio_g)
            Erebus.interpolate_markers_to_grid!(
                st_g,
                crd_g,
                cfg_skip;
                p2m_workspace=ws_g.p2m,
                thread_buffers=ws_g.thread_buffers,
                interp_arrays=ws_g.interp_arrays,
                rock_sums=ws_g.rock_sums,
                rock_p_raw=ws_g.rock_p_raw,
                rock_halo_p=ws_g.rock_halo_p,
            )
            Erebus.solve_gravity!(
                st_g, crd_g, cfg_skip; F_grav=ws_g.F_grav, RP=ws_g.RP, SP=ws_g.SP
            )
            Erebus.update_step_start_pressures!(st_g)
            st_g.timestep = 1
            Erebus.solve_stokes_darcy!(
                st_g, crd_g, cfg_skip, ws_g; titer=1, dt_step_initial=st_g.dt
            )
            Erebus.update_step_start_pressures!(st_g)
            st_g.grids.SXX0 .= st_g.grids.SXX
            st_g.grids.SXY0 .= st_g.grids.SXY
            st_g.grids.S330 .= st_g.grids.S33
            st_g.timestep = 2
            Erebus.solve_stokes_darcy!(
                st_g, crd_g, cfg_skip, ws_g; titer=1, dt_step_initial=st_g.dt
            )
            Erebus._snapshot_stokes_skip_reference!(ws_g.stokes_skip, st_g)
            st_g.timestep = 3
            fill!(st_g.grids.DMP, 0.0)
            fill!(st_g.grids.DQPF, 0.0)
            ic = 17

            @test Erebus._can_skip_stokes_darcy(
                st_g, crd_g, cfg_skip, ws_g; will_save_snapshot=false
            ) == true
            # Unpopulated empty rock_halo_p fails safe (returns false without mutating mask)
            saved_halo = copy(ws_g.rock_halo_p)
            fill!(ws_g.rock_halo_p, false)
            @test Erebus._can_skip_stokes_darcy(
                st_g, crd_g, cfg_skip, ws_g; will_save_snapshot=false
            ) == false
            @test !any(ws_g.rock_halo_p)
            copyto!(ws_g.rock_halo_p, saved_halo)
            # Guard 1: snapshot step and max_interval each block skip
            @test Erebus._can_skip_stokes_darcy(
                st_g, crd_g, cfg_skip, ws_g; will_save_snapshot=true
            ) == false
            ws_g.stokes_skip.consecutive_skips = cfg_skip.solver.stokes_skip_max_interval
            @test Erebus._can_skip_stokes_darcy(
                st_g, crd_g, cfg_skip, ws_g; will_save_snapshot=false
            ) == false
            ws_g.stokes_skip.consecutive_skips = 0
            # Guard 2: rollback (timestep <= ref_timestep) blocks skip
            st_g.timestep = 2
            @test Erebus._can_skip_stokes_darcy(
                st_g, crd_g, cfg_skip, ws_g; will_save_snapshot=false
            ) == false
            st_g.timestep = 3
            # Guard 3: plastic yielding (YNY) and fractured_cells each block skip
            st_g.grids.YNY[ic, ic] = 1.0
            @test Erebus._can_skip_stokes_darcy(
                st_g, crd_g, cfg_skip, ws_g; will_save_snapshot=false
            ) == false
            st_g.grids.YNY[ic, ic] = 0.0
            ws_g.fractured_cells[ic, ic] = true
            @test Erebus._can_skip_stokes_darcy(
                st_g, crd_g, cfg_skip, ws_g; will_save_snapshot=false
            ) == false
            ws_g.fractured_cells[ic, ic] = false
            # Guard 4: planetesimal radius or ambient pressure drift blocks skip
            st_g.accumulators.rplanet += 1.0
            @test Erebus._can_skip_stokes_darcy(
                st_g, crd_g, cfg_skip, ws_g; will_save_snapshot=false
            ) == false
            st_g.accumulators.rplanet -= 1.0
            st_g.accumulators.P_amb += 10.0
            @test Erebus._can_skip_stokes_darcy(
                st_g, crd_g, cfg_skip, ws_g; will_save_snapshot=false
            ) == false
            st_g.accumulators.P_amb -= 10.0
            # Guard 5: large reaction source or active venting source blocks skip
            st_g.grids.DQPF[ic, ic] =
                10.0 * cfg_skip.solver.stokes_skip_max_dphi_rxn / st_g.dt
            @test Erebus._can_skip_stokes_darcy(
                st_g, crd_g, cfg_skip, ws_g; will_save_snapshot=false
            ) == false
            st_g.grids.DQPF[ic, ic] = 0.0
            cfg_vent_skip = override_config(
                cfg_skip, Dict{String,Any}("venting.active" => true)
            )
            st_g.grids.S_vent_grid[ic, ic] =
                10.0 * cfg_skip.solver.stokes_skip_max_dphi_rxn / st_g.dt
            @test Erebus._can_skip_stokes_darcy(
                st_g, crd_g, cfg_vent_skip, ws_g; will_save_snapshot=false
            ) == false
            st_g.grids.S_vent_grid[ic, ic] = 0.0
            # Guard 6: positive rock silicate melt Fm, high max_v_seg_prev, or suprasolidus T blocks skip
            m_rock = findfirst(m -> st_g.markers.core.tm[m] < 3, 1:length(st_g.markers))
            st_g.markers.core.Fm[m_rock] = 0.05
            @test Erebus._can_skip_stokes_darcy(
                st_g, crd_g, cfg_skip, ws_g; will_save_snapshot=false
            ) == false
            st_g.markers.core.Fm[m_rock] = 0.0
            st_g.accumulators.max_v_seg_prev = 1.0e-6
            @test Erebus._can_skip_stokes_darcy(
                st_g, crd_g, cfg_skip, ws_g; will_save_snapshot=false
            ) == false
            st_g.accumulators.max_v_seg_prev = 0.0
            old_tk = st_g.grids.tk1[ic, ic]
            old_tk_ref = ws_g.stokes_skip.tk_ref[ic, ic]
            T_sup = cfg_skip.thermodynamics.tmsolidphase + 5.0
            st_g.grids.tk1[ic, ic] = T_sup
            ws_g.stokes_skip.tk_ref[ic, ic] = T_sup
            @test Erebus._can_skip_stokes_darcy(
                st_g, crd_g, cfg_skip, ws_g; will_save_snapshot=false
            ) == false
            st_g.grids.tk1[ic, ic] = old_tk
            ws_g.stokes_skip.tk_ref[ic, ic] = old_tk_ref
            # Guard 7: large VE strain-rate stress on rock_halo_p blocks skip
            old_eii = st_g.grids.EII[ic, ic]
            st_g.grids.EII[ic, ic] = 1.0
            @test Erebus._can_skip_stokes_darcy(
                st_g, crd_g, cfg_skip, ws_g; will_save_snapshot=false
            ) == false
            st_g.grids.EII[ic, ic] = old_eii
            # Guard 8: cumulative solid displacement or single-step pore-fluid displacement blocks skip
            ws_g.stokes_skip.cum_disp_cells = cfg_skip.solver.stokes_skip_max_disp_cells
            @test Erebus._can_skip_stokes_darcy(
                st_g, crd_g, cfg_skip, ws_g; will_save_snapshot=false
            ) == false
            ws_g.stokes_skip.cum_disp_cells = 0.0
            old_vxf = st_g.grids.vxf[ic, ic]
            st_g.grids.vxf[ic, ic] =
                2.0 * cfg_skip.solver.stokes_skip_max_disp_cells * crd_g.dx / st_g.dt
            @test Erebus._can_skip_stokes_darcy(
                st_g, crd_g, cfg_skip, ws_g; will_save_snapshot=false
            ) == false
            st_g.grids.vxf[ic, ic] = old_vxf
            # Guard 10a: previous-step thermal DTmax reduction blocks skip
            ws_g.stokes_skip.thermal_nonlinear_prev = true
            @test Erebus._can_skip_stokes_darcy(
                st_g, crd_g, cfg_skip, ws_g; will_save_snapshot=false
            ) == false
            ws_g.stokes_skip.thermal_nonlinear_prev = false
            # Guard 9: temperature, porosity, ETA, and ETAPHI drift each block skip
            st_g.grids.tk1[ic, ic] += 10.0
            @test Erebus._can_skip_stokes_darcy(
                st_g, crd_g, cfg_skip, ws_g; will_save_snapshot=false
            ) == false
            st_g.grids.tk1[ic, ic] -= 10.0

            old_phi = st_g.grids.PHI[ic, ic]
            st_g.grids.PHI[ic, ic] = old_phi * 1.25 + 1.0e-3
            @test Erebus._can_skip_stokes_darcy(
                st_g, crd_g, cfg_skip, ws_g; will_save_snapshot=false
            ) == false
            st_g.grids.PHI[ic, ic] = old_phi

            st_g.grids.ETA[ic, ic] *= 2.0
            @test Erebus._can_skip_stokes_darcy(
                st_g, crd_g, cfg_skip, ws_g; will_save_snapshot=false
            ) == false
            st_g.grids.ETA[ic, ic] /= 2.0

            st_g.grids.ETAPHI[ic, ic] *= 2.0
            @test Erebus._can_skip_stokes_darcy(
                st_g, crd_g, cfg_skip, ws_g; will_save_snapshot=false
            ) == false
            st_g.grids.ETAPHI[ic, ic] /= 2.0

            # Self-abort inside solve_stokes_darcy!(...; skip_lse_solve=true) restores pre-check ETA & dt before full solve
            eta_pre_abort = copy(st_g.grids.ETA)
            dt_pre_abort = st_g.dt
            st_g.grids.vx[ic, ic] = 100.0 * crd_g.dx / st_g.dt
            sd_abort = Erebus.solve_stokes_darcy!(
                st_g,
                crd_g,
                cfg_skip,
                ws_g;
                titer=1,
                dt_step_initial=st_g.dt,
                skip_lse_solve=true,
            )
            @test sd_abort.plastic_converged == true
            @test sd_abort.did_skip_lse == false
            @test isapprox(st_g.grids.ETA00, eta_pre_abort; rtol=1.0e-14)
            @test st_g.dt <= dt_pre_abort

            # StepSnapshot rollback restores stokes_skips_total, blocks retry skip, and keeps has_ref for Guard 10b
            st_g.timestep = 4
            st_g.accumulators.stokes_skips_total = 3
            ws_g.stokes_skip.has_ref = true
            ws_g.stokes_skip.ref_timestep = 2
            ws_g.stokes_skip.consecutive_skips = 2
            snap_g = snapshot_step_state(st_g, crd_g, ws_g)
            st_g.accumulators.stokes_skips_total = 9
            crd_g_ref = Ref(crd_g)
            restore_step_state!(st_g, crd_g_ref, ws_g, snap_g)
            @test st_g.accumulators.stokes_skips_total == 3
            @test ws_g.stokes_skip.has_ref == true
            @test ws_g.stokes_skip.blocked_timestep == 4
            @test Erebus._can_skip_stokes_darcy(
                st_g, crd_g, cfg_skip, ws_g; will_save_snapshot=false
            ) == false
            Erebus._snapshot_stokes_skip_reference!(ws_g.stokes_skip, st_g)

            # Guard 10b: velocity-error feedback triggers 2-step cooldown, then decrements cleanly
            st_g.timestep = 4
            ws_g.stokes_skip.consecutive_skips = 1
            st_g.grids.vx[ic, ic] =
                ws_g.stokes_skip.vx_ref[ic, ic] +
                10.0 * cfg_skip.solver.stokes_skip_max_vel_err_cells * crd_g.dx / st_g.dt
            Erebus._record_stokes_skip_step_end!(
                st_g,
                crd_g,
                cfg_skip,
                ws_g;
                step_did_skip=false,
                had_pl_or_fr=false,
                th_nonlinear=false,
            )
            @test ws_g.stokes_skip.cooldown_steps == 2
            st_g.timestep = 5
            @test Erebus._can_skip_stokes_darcy(
                st_g, crd_g, cfg_skip, ws_g; will_save_snapshot=false
            ) == false
            Erebus._record_stokes_skip_step_end!(
                st_g,
                crd_g,
                cfg_skip,
                ws_g;
                step_did_skip=false,
                had_pl_or_fr=false,
                th_nonlinear=false,
            )
            @test ws_g.stokes_skip.cooldown_steps == 1

            # DimensionMismatch contract on mismatched StokesSkipWorkspace
            bad_sk = Erebus.StokesSkipWorkspace(5, 5)
            @test_throws DimensionMismatch Erebus._snapshot_stokes_skip_reference!(
                bad_sk, st_g
            )

            # _will_save_snapshot_this_step covers :snapshots and :telemetry save_final branches
            cfg_tel = override_config(
                cfg_skip,
                Dict{String,Any}("output.mode" => "telemetry", "output.save_final" => true),
            )
            @test Erebus._will_save_snapshot_this_step(7, cfg_tel) == false
            @test Erebus._will_save_snapshot_this_step(8, cfg_tel) == true
            Erebus._finalize_simulation_loop!(ws_g, nothing)
        end
    end
end
