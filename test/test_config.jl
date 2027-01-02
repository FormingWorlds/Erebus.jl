using Test
using Erebus
using StaticArrays
using TOML

include("test_helpers.jl")

@testset "Config" begin
    @testset "default_config() matches baseline constants" begin
        cfg = default_config()
        @test cfg isa SimulationConfig
        @test cfg.grid.Nx == 33
        @test cfg.grid.Ny == 33
        @test cfg.grid.xsize ≈ 140000.0 rtol=1e-12
        @test cfg.grid.ysize ≈ 140000.0 rtol=1e-12
        @test cfg.geometry.rplanet ≈ 50000.0 rtol=1e-12
        @test cfg.geometry.rcrust ≈ 50000.0 rtol=1e-12
        # Poroelastic production defaults
        @test cfg.poroelasticity.betasolid ≈ 2.5e-11 rtol=1e-12
        @test cfg.poroelasticity.betafluid ≈ 4.0e-10 rtol=1e-12
        @test cfg.poroelasticity.phimin ≈ 1.0e-4 rtol=1e-12
        @test cfg.poroelasticity.phimax ≈ 0.9999 rtol=1e-12
        @test cfg.time.dt_longest ≈ 1.0e11 / cfg.time.yearlength
        @test cfg.time.dt_initial ≈ 1.0e11 / cfg.time.yearlength
        @test cfg.time.start_time ≈ 2.25e6 rtol=1e-12
        @test cfg.time.endtime ≈ 15.0e6 rtol=1e-12
        @test cfg.time.n_steps == 10
        @test cfg.solver.use_pardiso == false
        @test cfg.solver.dphimax ≈ 0.1

        # Material arrays must match constants.jl element-by-element
        @test cfg.materials.rhosolidm ≈ SVector{3,Float64}([3300.0, 3300.0, 1.0])
        @test cfg.materials.rhofluidm ≈ SVector{3,Float64}([1000.0, 1000.0, 1.0])
        @test cfg.materials.etasolidm ≈ SVector{3,Float64}([1.0e+19, 1.0e+19, 1.0e+16])
        @test cfg.materials.etasolidmm ≈ SVector{3,Float64}([1.0e+19, 1.0e+19, 1.0e+16])
        @test cfg.materials.etafluidm ≈ SVector{3,Float64}([1.0e+12, 1.0e+12, 1.0e-03])
        @test cfg.materials.etafluidmm ≈ SVector{3,Float64}([1.0e-03, 1.0e-03, 1.0e-03])
        @test cfg.materials.rhocpsolidm ≈ SVector{3,Float64}([3.3e+06, 3.3e+06, 3.0e+06])
        @test cfg.materials.rhocpfluidm ≈ SVector{3,Float64}([1.0e+06, 1.0e+06, 3.0e+06])
        @test cfg.materials.alphasolidm ≈ SVector{3,Float64}([3.0e-05, 3.0e-05, 0.0])
        @test cfg.materials.alphafluidm ≈ SVector{3,Float64}([5.0e-05, 5.0e-05, 0.0])
        @test cfg.materials.ksolidm ≈ SVector{3,Float64}([3.0, 3.0, 3000.0])
        @test cfg.materials.kfluidm ≈ SVector{3,Float64}([50.0, 50.0, 3000.0])
        @test cfg.materials.gggsolidm ≈ SVector{3,Float64}([1.0e+10, 1.0e+10, 1.0e+10])
        @test cfg.materials.frictsolidm ≈ SVector{3,Float64}([0.6, 0.6, 0.0])
        @test cfg.materials.cohessolidm ≈ SVector{3,Float64}([1.0e+08, 1.0e+08, 1.0e+08])
        @test cfg.materials.tenssolidm ≈ SVector{3,Float64}([6.0e+07, 6.0e+07, 6.0e+07])
        @test cfg.materials.kphim0 ≈ SVector{3,Float64}([1.0e-13, 1.0e-13, 1.0e-17])
        @test cfg.materials.tkm0 ≈ SVector{3,Float64}([170.0, 170.0, 170.0])

        # Canonical isotopic ratio and reconciled silicate solidus
        @test isapprox(cfg.thermodynamics.ratio_fe, 1.15e-8; rtol=1e-12)
        @test isapprox(cfg.thermodynamics.tmsolidphase, 1400.0; rtol=1e-12)
        @test isapprox(cfg.thermodynamics.tmsolidphase, cfg.melting.T_solidus[1]; atol=1e-6)
    end

    @testset "load_config() from file" begin
        # Default TOML file provides calibrated production configuration
        default_toml = joinpath(@__DIR__, "..", "configs", "default.toml")
        cfg_def = load_config(default_toml)
        @test cfg_def.grid.Nx == 33
        @test cfg_def.grid.xsize ≈ 140000.0 rtol=1e-12
        @test cfg_def.poroelasticity.betasolid ≈ 2.5e-11 rtol=1e-12
        @test cfg_def.poroelasticity.betafluid ≈ 4.0e-10 rtol=1e-12
        @test cfg_def.materials.ksolidm ≈ SVector{3,Float64}([3.0, 3.0, 3000.0])

        # Quick test TOML file
        quick_toml = joinpath(@__DIR__, "..", "configs", "test_quick.toml")
        cfg_q = load_config(quick_toml)
        @test cfg_q.time.n_steps == 2
        @test cfg_q.output.output_dir == "output_test"
        @test cfg_q.output.savematstep == 2
        # Verify inherited defaults for omitted sections
        @test cfg_q.grid.Nx == 33
        @test cfg_q.solver.max_plastic_iterations == 10000
        @test cfg_q.solver.max_dt_reductions == 5
        @test cfg_q.solver.plastic_cycle_window == 10
        @test SolverConfig(plastic_cycle_window=0).plastic_cycle_window == 0
        @test SolverConfig(plastic_cycle_window=4).plastic_cycle_window == 4
        @test SolverConfig(plastic_cycle_window=100).plastic_cycle_window == 100
        for w in (4, 100)
            cfg_w = SimulationConfig(; solver=SolverConfig(plastic_cycle_window=w))
            @test validate_config(cfg_w) === nothing
        end
        # Anderson acceleration of the plastic loop: depth 5 and a 1000-pass stall stop.
        @test cfg_q.solver.anderson_depth == 5
        @test cfg_q.solver.plastic_stall_passes == 1000
        for (d, n) in ((0, 10), (20, 1000), (5, 100_000))
            cfg_a = SimulationConfig(;
                solver=SolverConfig(; anderson_depth=d, plastic_stall_passes=n)
            )
            @test validate_config(cfg_a) === nothing
        end

        # Missing file error check
        @test_throws SystemError load_config("nonexistent_path_to_config.toml")
    end

    @testset "all shipped configs have calibrated dphimax (N3)" begin
        configs_dir = joinpath(@__DIR__, "..", "configs")
        toml_files = filter(f -> endswith(f, ".toml"), readdir(configs_dir))
        @test length(toml_files) >= 16
        for f in toml_files
            path = joinpath(configs_dir, f)
            if f == "test_ensemble_sweep.toml"
                spec = load_ensemble_config(path)
                @test spec.base_config.solver.dphimax ≈ 0.1
            else
                cfg = load_config(path)
                @test cfg.solver.dphimax ≈ 0.1
            end
        end
    end

    @testset "load_config() from string with partial overlays" begin
        toml_str = """
        [poroelasticity]
        betasolid = 1.0e-10

        [time]
        n_steps = 5
        """
        cfg = load_config(toml_str)
        @test cfg.grid.Nx == 33
        @test cfg.grid.Ny == 33
        @test cfg.poroelasticity.betasolid ≈ 1.0e-10 rtol=1e-12
        @test cfg.poroelasticity.betafluid ≈ 4.0e-10 rtol=1e-12 # default preserved
        @test cfg.time.n_steps == 5
        @test cfg.geometry.rplanet ≈ 50000.0 rtol=1e-12 # default preserved

        # The fluid displacement limit is its own key; the solid limit keeps its default
        cfg_fl = load_config("""
        [time]
        dxymax_fluid = 0.2
        """)
        @test cfg_fl.time.dxymax_fluid ≈ 0.2 rtol=1e-12
        @test cfg_fl.time.dxymax ≈ 0.05 rtol=1e-12
        @test default_config().time.dxymax_fluid ≈ 0.15 rtol=1e-12
    end

    @testset "validate_config() schema and physical bounds enforcement" begin
        # Valid baseline
        @test validate_config(default_config()) === nothing

        # Dynamic grid resolutions are valid
        @test validate_config(
            SimulationConfig(grid=GridConfig(Nx=15, Ny=15, xsize=140000.0, ysize=140000.0))
        ) === nothing
        @test validate_config(
            SimulationConfig(grid=GridConfig(Nx=65, Ny=65, xsize=140000.0, ysize=140000.0))
        ) === nothing

        # Invalid grid constraints
        @reject_config grid=GridConfig(Nx=2, Ny=33, xsize=140000.0, ysize=140000.0)
        @reject_config grid=GridConfig(Nx=33, Ny=1, xsize=140000.0, ysize=140000.0)
        @reject_config grid=GridConfig(Nx=33, Ny=33, xsize=-50000.0, ysize=140000.0)
        @reject_config grid=GridConfig(Nx=33, Ny=33, xsize=140000.0, ysize=0.0)

        # Planet exceeding domain boundary (centered)
        @reject_config(
            grid=GridConfig(Nx=33, Ny=33, xsize=80000.0, ysize=80000.0),
            geometry=GeometryConfig(
                rplanet=50000.0,
                rcrust=50000.0,
                xcenter=40000.0,
                ycenter=40000.0,
                psurface=1e3,
            ),
        )

        # Planet exceeding domain boundary (off-center placement)
        @reject_config(
            grid=GridConfig(Nx=33, Ny=33, xsize=80000.0, ysize=80000.0),
            geometry=GeometryConfig(
                rplanet=30000.0,
                rcrust=30000.0,
                xcenter=5000.0,
                ycenter=40000.0,
                psurface=1e3,
            ),
        )

        # Crust radius exceeding planet radius
        @reject_config(
            geometry=GeometryConfig(
                rplanet=40000.0,
                rcrust=50000.0,
                xcenter=70000.0,
                ycenter=70000.0,
                psurface=1e3,
            ),
        )

        # The defaults describe a sphere
        @test GeometryConfig().spherical_metric
        @test GeometryConfig().spherical_flow
        @test GeometryConfig().gravity_mode === :enclosed_mass
        @test default_config().geometry.spherical_flow
        @test !GeometryConfig(; spherical_metric=false).spherical_flow
        @test !GeometryConfig(; spherical_metric=true, spherical_flow=false).spherical_flow

        # TOML and override_config couple spherical_flow to spherical_metric unless set explicitly
        @test load_config("").geometry.spherical_flow
        cfg_disk_toml = load_config("[geometry]\nspherical_metric = false\n")
        @test !cfg_disk_toml.geometry.spherical_metric
        @test !cfg_disk_toml.geometry.spherical_flow
        cfg_therm_toml = load_config(
            "[geometry]\nspherical_metric = true\nspherical_flow = false\n"
        )
        @test cfg_therm_toml.geometry.spherical_metric
        @test !cfg_therm_toml.geometry.spherical_flow
        @test_throws ArgumentError load_config(
            "[geometry]\nspherical_metric = false\nspherical_flow = true\n"
        )
        cfg_shipped_disk = load_config("configs/hydrothermal_benchmark.toml")
        @test !cfg_shipped_disk.geometry.spherical_metric
        @test !cfg_shipped_disk.geometry.spherical_flow
        cfg_override_disk = override_config(
            default_config(), Dict("geometry.spherical_metric" => false)
        )
        @test !cfg_override_disk.geometry.spherical_metric
        @test !cfg_override_disk.geometry.spherical_flow
        cfg_override_sphere = override_config(
            cfg_shipped_disk, Dict("geometry.spherical_metric" => true)
        )
        @test cfg_override_sphere.geometry.spherical_metric
        @test cfg_override_sphere.geometry.spherical_flow
        cfg_disk_int_toml = load_config("[geometry]\nspherical_metric = 0\n")
        @test !cfg_disk_int_toml.geometry.spherical_metric
        @test !cfg_disk_int_toml.geometry.spherical_flow
        cfg_override_int = override_config(
            default_config(), Dict("geometry.spherical_metric" => 0)
        )
        @test !cfg_override_int.geometry.spherical_metric
        @test !cfg_override_int.geometry.spherical_flow
        # Explicit decoupled base (spherical_metric = true, spherical_flow = false) stays false
        cfg_keep_decoupled = override_config(
            cfg_therm_toml, Dict("geometry.spherical_metric" => true, "grid.Nx" => 33)
        )
        @test cfg_keep_decoupled.geometry.spherical_metric
        @test !cfg_keep_decoupled.geometry.spherical_flow
        @test_throws ArgumentError override_config(
            default_config(),
            Dict("geometry.spherical_metric" => false, "geometry.spherical_flow" => true),
        )
        err_iter = try
            override_config(
                default_config(),
                Dict(
                    "solver.hydromech_solver" => :iterative,
                    "solver.experimental" => true,
                ),
            )
            nothing
        catch e
            e
        end
        @test err_iter isa ArgumentError
        @test occursin("requires solver.hydromech_solver = :direct", err_iter.msg)
        @test occursin("geometry.spherical_flow = false", err_iter.msg)
        err_mpi = try
            override_config(default_config(), Dict("mpi.enable" => true))
            nothing
        catch e
            e
        end
        @test err_mpi isa ArgumentError
        @test occursin("requires mpi.enable = false", err_mpi.msg)
        @test occursin("geometry.spherical_flow = false", err_mpi.msg)
        # Ensemble sweeps (grid, lhs, random) over geometry.spherical_metric propagate spherical_flow
        spec_geom = EnsembleSweepSpec(
            default_config();
            sampling_method=:grid,
            parameters=Dict("geometry.spherical_metric" => [false, true]),
        )
        sampled_geom = sample_parameters(spec_geom)
        @test length(sampled_geom) == 2
        @test [t[3].geometry.spherical_metric for t in sampled_geom] == [false, true]
        @test [t[3].geometry.spherical_flow for t in sampled_geom] == [false, true]
        for method in (:lhs, :random)
            spec_m = EnsembleSweepSpec(
                default_config();
                sampling_method=method,
                num_samples=6,
                parameters=Dict("geometry.spherical_metric" => [false, true]),
            )
            sampled_m = sample_parameters(spec_m)
            @test length(sampled_m) == 6
            @test all(
                t[3].geometry.spherical_flow == t[3].geometry.spherical_metric for
                t in sampled_m
            )
        end

        # Documented distributed MPI + matrix-free configuration loads and validates
        cfg_mpi_doc = load_config("""
        [grid]
        xsize = 140000.0
        ysize = 140000.0
        Nx = 1024
        Ny = 1024

        [geometry]
        spherical_flow = false

        [solver]
        experimental = true
        hydromech_solver = "matrix_free"
        darcy_elimination = true
        preconditioner = "block_schur"
        krylov_method = "fgmres"
        krylov_rtol = 1.0e-6

        [mpi]
        enable = true
        px = 2
        py = 2
        halo_width = 1
        """)
        @test cfg_mpi_doc.mpi.enable
        @test !cfg_mpi_doc.geometry.spherical_flow

        # Invalid gravity parameters
        @reject_config geometry=GeometryConfig(gravity_mode=:unknown_mode)
        @reject_config geometry=GeometryConfig(gravity_nr_factor=0)
        @reject_config geometry=GeometryConfig(gravity_nr_factor=-1)

        # Invalid poroelastic parameters
        @reject_config poroelasticity=PoroelasticConfig(
            betasolid=-1.0e-11, betafluid=4e-10, phimin=1e-4, phimax=0.9999
        )
        @reject_config poroelasticity=PoroelasticConfig(
            betasolid=2.5e-11, betafluid=-4e-10, phimin=1e-4, phimax=0.9999
        )
        @reject_config poroelasticity=PoroelasticConfig(
            betasolid=2.5e-11, betafluid=4e-10, phimin=0.9, phimax=0.1
        )
        @reject_config poroelasticity=PoroelasticConfig(
            betasolid=2.5e-11, betafluid=4e-10, phimin=-0.1, phimax=0.9
        )
        @reject_config poroelasticity=PoroelasticConfig(kappa_frac=-1.0)
        @reject_config poroelasticity=PoroelasticConfig(gamma_frac=0.0)
        @reject_config poroelasticity=PoroelasticConfig(k_frac_max=-1.0e-9)

        # Invalid time parameters
        @reject_config(
            time=TimeConfig(
                dt_initial=-1.0,
                dt_longest=100.0,
                dtcoefdn=0.5,
                dtcoefup=1.2,
                dtstep=200,
                dxymax=0.05,
                vpratio=0.33,
                DTmax=20.0,
                yearlength=3.15e7,
                start_time=0.0,
                endtime=1000.0,
                start_step=1,
                n_steps=10,
            ),
        )
        @reject_config(
            time=TimeConfig(
                dt_initial=200.0,
                dt_longest=100.0,
                dtcoefdn=0.5,
                dtcoefup=1.2,
                dtstep=200,
                dxymax=0.05,
                vpratio=0.33,
                DTmax=20.0,
                yearlength=3.15e7,
                start_time=0.0,
                endtime=1000.0,
                start_step=1,
                n_steps=10,
            ),
        )
        @reject_config(
            time=TimeConfig(
                dt_initial=100.0,
                dt_longest=100.0,
                dtcoefdn=0.5,
                dtcoefup=1.2,
                dtstep=200,
                dxymax=0.05,
                vpratio=0.33,
                DTmax=20.0,
                yearlength=3.15e7,
                start_time=0.0,
                endtime=1000.0,
                start_step=1,
                n_steps=0,
            ),
        )
        @reject_config time=TimeConfig(start_time=-1.0)
        @reject_config time=TimeConfig(start_time=10.0, endtime=5.0)

        # Invalid solver parameters: max_dt_reductions must be >= 1
        @reject_config solver=SolverConfig(max_dt_reductions=0)
        # plastic_cycle_window: 0 (off) or at least 4 passes
        @reject_config solver=SolverConfig(plastic_cycle_window=-1)
        @reject_config solver=SolverConfig(plastic_cycle_window=1)
        @reject_config solver=SolverConfig(plastic_cycle_window=2)
        @reject_config solver=SolverConfig(plastic_cycle_window=3)
        @reject_config solver=SolverConfig(plastic_cycle_window=101)
        # anderson_depth: 0 (plain Picard) to 20; plastic_stall_passes: at least 10
        @reject_config solver=SolverConfig(anderson_depth=-1)
        @reject_config solver=SolverConfig(anderson_depth=21)
        @reject_config solver=SolverConfig(plastic_stall_passes=9)
        @reject_config solver=SolverConfig(plastic_stall_passes=0)

        # Invalid output parameters: savematstep and visstep must be >= 1
        @reject_config output=OutputConfig(savematstep=0, visstep=1)
        @reject_config output=OutputConfig(savematstep=10, visstep=0)
        @reject_config output=OutputConfig(telemetrystep=0)
        @reject_config output=OutputConfig(mode=:invalid_mode)
        @reject_config output=OutputConfig(telemetry_file="")

        # Invalid solver parameters
        @reject_config solver=SolverConfig(p2m_mode=:unsupported)
        @reject_config solver=SolverConfig(tile_size=1)
        @reject_config solver=SolverConfig(hydromech_solver=:unknown_solver)
        @reject_config solver=SolverConfig(krylov_method=:unknown_method)
        @reject_config solver=SolverConfig(krylov_rtol=-1.0e-5)
        @reject_config solver=SolverConfig(krylov_atol=-1.0e-5)
        @reject_config solver=SolverConfig(krylov_maxiter=0)
        @reject_config solver=SolverConfig(krylov_restart=0)
        @reject_config solver=SolverConfig(preconditioner=:unknown_prec)

        # Invalid thermodynamics
        @reject_config thermodynamics=ThermalConfig(ratio_al=-0.1)
        @reject_config thermodynamics=ThermalConfig(
            tmfluidphase=1500.0, tmsolidphase=1400.0
        )
    end

    @testset "typo protection and unknown key rejection" begin
        # Unknown section
        bad_section_toml = """
        [unknown_section]
        foo = 123
        """
        @test_throws ArgumentError load_config(bad_section_toml)

        # Unknown key inside valid section
        bad_key_toml = """
        [poroelasticity]
        betasolidd = 1.0e-11
        """
        @test_throws ArgumentError load_config(bad_key_toml)

        # SVector length mismatch
        bad_svector_toml = """
        [materials]
        rhosolidm = [3300.0, 3300.0]
        """
        @test_throws ArgumentError load_config(bad_svector_toml)
    end

    @testset "save_config() roundtrip serialization" begin
        cfg_orig = SimulationConfig(
            poroelasticity=PoroelasticConfig(
                betasolid=3.0e-11, betafluid=5.0e-10, phimin=2e-4, phimax=0.99
            ),
            time=TimeConfig(
                dt_initial=1000.0,
                dt_longest=1000.0,
                dtcoefdn=0.5,
                dtcoefup=1.2,
                dtstep=200,
                dxymax=0.05,
                dxymax_fluid=0.2,
                vpratio=0.33,
                DTmax=20.0,
                yearlength=3.15e7,
                start_time=0.0,
                endtime=1.0e6,
                start_step=1,
                n_steps=4,
            ),
            output=OutputConfig(output_dir="test_roundtrip", savematstep=2, visstep=1),
        )

        tmp_path = tempname() * ".toml"
        try
            save_config(tmp_path, cfg_orig)
            @test isfile(tmp_path)
            cfg_loaded = load_config(tmp_path)

            @test cfg_loaded.grid.Nx == cfg_orig.grid.Nx
            @test cfg_loaded.grid.Ny == cfg_orig.grid.Ny
            @test cfg_loaded.grid.xsize ≈ cfg_orig.grid.xsize
            @test cfg_loaded.grid.ysize ≈ cfg_orig.grid.ysize
            @test cfg_loaded.poroelasticity.betasolid ≈ cfg_orig.poroelasticity.betasolid
            @test cfg_loaded.poroelasticity.betafluid ≈ cfg_orig.poroelasticity.betafluid
            @test cfg_loaded.poroelasticity.phimin ≈ cfg_orig.poroelasticity.phimin
            @test cfg_loaded.poroelasticity.phimax ≈ cfg_orig.poroelasticity.phimax
            @test cfg_loaded.time.n_steps == cfg_orig.time.n_steps
            @test cfg_loaded.time.dxymax_fluid ≈ 0.2 rtol=1e-12
            @test cfg_loaded.output.output_dir == cfg_orig.output.output_dir
            @test cfg_loaded.materials.rhosolidm ≈ cfg_orig.materials.rhosolidm
        finally
            rm(tmp_path, force=true)
        end
    end

    @testset "materials and thermodynamics validation" begin
        # Zero or negative shear modulus
        @test_throws ArgumentError validate_config(
            SimulationConfig(
                materials=MaterialConfig(gggsolidm=SVector{3,Float64}([0.0, 1e10, 1e10]))
            ),
        )
        # Negative conductivity
        @test_throws ArgumentError validate_config(
            SimulationConfig(
                materials=MaterialConfig(ksolidm=SVector{3,Float64}([-3.0, 3.0, 3000.0]))
            ),
        )
        # Invalid radiogenic half-life
        @reject_config thermodynamics=ThermalConfig(t_half_al=-1.0)
        # Material modification away from compiled constants
        @reject_config materials=MaterialConfig(
            rhosolidm=SVector{3,Float64}([4000.0, 3300.0, 1.0])
        )
        # Radiogenic heating calculation keyword arguments and toggling
        hr_sol_on, _, _ = Erebus.calculate_radioactive_heating(true, false, 0.0)
        @test hr_sol_on[1] > 0.0
        hr_sol_off, _, _ = Erebus.calculate_radioactive_heating(false, false, 0.0)
        @test all(iszero, hr_sol_off)
    end

    @testset "output restart_from validation" begin
        # Non-existent checkpoint file
        @reject_config output=OutputConfig(restart_from="nonexistent_checkpoint.jld2")
        # Non-.jld2 extension
        tmp_txt = tempname() * ".txt"
        touch(tmp_txt)
        try
            @reject_config output=OutputConfig(restart_from=tmp_txt)
        finally
            rm(tmp_txt, force=true)
        end
    end

    @testset "Unphysical Disk Configurations" begin
        @reject_config disk=DiskConfig(orbital_distance_au=-1.0)
        @reject_config disk=DiskConfig(stellar_mass_msun=-0.5)
        @reject_config disk=DiskConfig(model=:invalid_disk_model)
        @reject_config disk=DiskConfig(t_visc_0_myr=-0.1)
        @reject_config disk=DiskConfig(gamma=-1.0)
        @reject_config disk=DiskConfig(orbital_distance_au=NaN)
        @reject_config disk=DiskConfig(orbital_distance_au=Inf)
        @reject_config disk=DiskConfig(stellar_mass_msun=NaN)
        @reject_config disk=DiskConfig(t_visc_0_myr=Inf)
    end

    @testset "Unphysical Thermodynamics Configurations" begin
        @reject_config thermodynamics=ThermalConfig(Lᶠ=-100.0)
        @reject_config thermodynamics=ThermalConfig(ratio_al=1.5)
        @reject_config thermodynamics=ThermalConfig(ratio_fe=-0.05)
        @reject_config thermodynamics=ThermalConfig(emissivity=-0.1)
        @reject_config thermodynamics=ThermalConfig(emissivity=1.2)
        @reject_config thermodynamics=ThermalConfig(sigma_sb=-1.0)
        @reject_config thermodynamics=ThermalConfig(sigma_sb=NaN)
        @reject_config thermodynamics=ThermalConfig(sigma_sb=Inf)
        @reject_config thermodynamics=ThermalConfig(fluid_viscosity_mode=:invalid_mode)
        @reject_config thermodynamics=ThermalConfig(fluid_viscosity_T0=-10.0)
        @reject_config thermodynamics=ThermalConfig(fluid_viscosity_T0=NaN)
        @reject_config thermodynamics=ThermalConfig(fluid_viscosity_eta0=-1.0e-3)
        @reject_config thermodynamics=ThermalConfig(fluid_viscosity_eta0=Inf)
        @reject_config thermodynamics=ThermalConfig(tmsolidphase=1416.0)
    end

    @testset "Unphysical Solver Configurations" begin
        @reject_config solver=SolverConfig(etamin=-1.0)
        @reject_config solver=SolverConfig(etamin=10.0, etamax=1.0)
        @reject_config solver=SolverConfig(etaphikoef=-0.1)
        @reject_config solver=SolverConfig(max_plastic_iterations=0)
        @reject_config solver=SolverConfig(max_thermochemical_iterations=0)
        @test_logs (:warn, r"max_thermochemical_iterations.*< 3") validate_config(
            SimulationConfig(;
                solver=SolverConfig(; max_thermochemical_iterations=2),
                reaction=ReactionConfig(; active=true),
            ),
        )
        @test_logs (:warn, r"max_thermochemical_iterations.*< 2") validate_config(
            SimulationConfig(;
                solver=SolverConfig(; max_thermochemical_iterations=1),
                reaction=ReactionConfig(; active=false),
                thermodynamics=ThermalConfig(; ice_latent_heat=true),
            ),
        )
    end

    @testset "Hydrothermal Configurations" begin
        cfg_default = HydrothermalConfig()
        @test cfg_default.active == false
        @test cfg_default.phi_start ≈ 0.30

        @reject_config hydrothermal=HydrothermalConfig(
            active=true, phi_start=0.8, phi_end=0.2
        )
        @reject_config hydrothermal=HydrothermalConfig(active=true, Ra_m_crit=-1.0)
        @reject_config hydrothermal=HydrothermalConfig(
            active=true, k_floor=10.0, k_cutoff=1.0
        )
        @reject_config hydrothermal=HydrothermalConfig(active=true, H_layer_min=-10.0)
        @reject_config hydrothermal=HydrothermalConfig(
            active=true, H_layer_min=20000.0, H_layer=10000.0
        )
    end

    @testset "Accretion Configurations" begin
        cfg_default = AccretionConfig()
        @test cfg_default.active == false
        @test cfg_default.mode === :pebble_hill
        @test cfg_default.M_initial ≈ 1.0e17
        @test cfg_default.R_initial ≈ 20000.0
        @test cfg_default.rho_bulk ≈ 3000.0
        @test cfg_default.M_target ≈ 1.0e20
        @test cfg_default.R_target ≈ 50000.0
        @test cfg_default.h_impact ≈ 0.5
        @test cfg_default.phi_accreted ≈ 0.35
        @test cfg_default.Xfe_bulk_accreted ≈ 0.10
        @test cfg_default.dM_dt_constant ≈ 1.5e6
        @test cfg_default.dR_dt_constant ≈ 5.0e-10

        # Valid config passes validation
        @test validate_config(SimulationConfig(accretion=AccretionConfig(active=true))) ===
            nothing

        # Invalid modes
        @reject_config accretion=AccretionConfig(active=true, mode=:invalid_mode)

        # Invalid mass and radius bounds
        @reject_config accretion=AccretionConfig(active=true, M_initial=-1.0)
        @reject_config accretion=AccretionConfig(
            active=true, M_target=1.0e16, M_initial=1.0e17
        )
        @reject_config accretion=AccretionConfig(active=true, R_initial=-1000.0)
        @reject_config accretion=AccretionConfig(
            active=true, R_target=10000.0, R_initial=20000.0
        )
        @reject_config accretion=AccretionConfig(active=true, rho_bulk=-1000.0)

        # Target radius exceeding domain boundary
        @reject_config accretion=AccretionConfig(active=true, R_target=80000.0)

        # Invalid timing and growth parameters
        @reject_config accretion=AccretionConfig(active=true, t_start_myr=-0.5)
        @reject_config accretion=AccretionConfig(active=true, t_duration_myr=0.0)
        @reject_config accretion=AccretionConfig(active=true, dM_dt_constant=0.0)
        @reject_config accretion=AccretionConfig(active=true, dR_dt_constant=-1.0e-5)
        @reject_config accretion=AccretionConfig(active=true, tau_growth_myr=0.0)

        # Invalid physical fractions
        @reject_config accretion=AccretionConfig(active=true, h_impact=-0.1)
        @reject_config accretion=AccretionConfig(active=true, h_impact=1.5)
        @reject_config accretion=AccretionConfig(active=true, phi_accreted=-0.1)
        @reject_config accretion=AccretionConfig(active=true, phi_accreted=1.2)
        @reject_config accretion=AccretionConfig(active=true, Xfe_bulk_accreted=-0.05)
        @reject_config accretion=AccretionConfig(active=true, Xfe_bulk_accreted=1.05)
        # Metal flow has no place for accreted rock above the packing limit
        flow = CoreFormationConfig(; percolation_active=true)
        @reject_config accretion=AccretionConfig(active=true, Xfe_bulk_accreted=0.66) coreformation=flow

        # Invalid volatile abundances
        @reject_config accretion=AccretionConfig(active=true, XC_accreted_ppm=-10.0)
        @reject_config accretion=AccretionConfig(active=true, XN_accreted_ppm=-1.0)
        @reject_config accretion=AccretionConfig(active=true, XS_accreted_ppm=-50.0)

        # Invalid pebble/turbulence parameters
        @reject_config accretion=AccretionConfig(active=true, stokes_number=0.0)
        @reject_config accretion=AccretionConfig(active=true, alpha_turbulence=-1e-3)

        # TOML deserialization roundtrip
        toml_overlay = """
        [accretion]
        active = true
        mode = "safronov"
        M_initial = 2.0e17
        R_initial = 25000.0
        h_impact = 0.8
        Sigma_pl_0 = 150.0
        """
        cfg_parsed = load_config(toml_overlay)
        @test cfg_parsed.accretion.active == true
        @test cfg_parsed.accretion.mode === :safronov
        @test cfg_parsed.accretion.M_initial ≈ 2.0e17
        @test cfg_parsed.accretion.R_initial ≈ 25000.0
        @test cfg_parsed.accretion.h_impact ≈ 0.8
        @test cfg_parsed.accretion.Sigma_pl_0 ≈ 150.0
    end

    @testset "@reject_config and @unpack_coords helper validation" begin
        # 1. Test @reject_config with both kwarg and raw expression forms
        @reject_config grid=GridConfig(Nx=1)
        @reject_config SimulationConfig(grid=GridConfig(Ny=1))

        # 2. Test @unpack_coords with concrete GridCoordinates
        test_coords = GridCoordinates(33, 33; xsize=100000.0, ysize=100000.0)
        @unpack_coords test_coords dx dy Nx Ny
        @test isapprox(dx_val, 100000.0 / 32; atol=1e-12)
        @test isapprox(dy_val, 100000.0 / 32; atol=1e-12)
        @test Nx_val == 33
        @test Ny_val == 33

        # 3. Test @unpack_coords with default_grid_coordinates()
        default_coords = default_grid_coordinates()
        @unpack_coords default_coords dx dy
        @test isapprox(dx_val, 140000.0 / 32; atol=1e-12)
        @test isapprox(dy_val, 140000.0 / 32; atol=1e-12)
    end

    @testset "Metal flow needs the redox coupling" begin
        apart = RedoxConfig(; active=true, segregation_redox=false)
        setup(redox; melt=true, kw...) = SimulationConfig(;
            redox=redox,
            melting=MeltingConfig(; active=melt),
            coreformation=CoreFormationConfig(; kw...),
            thermodynamics=ThermalConfig(; surface_temperature=:insulated),
            time=TimeConfig(; n_steps=1),
        )
        # Percolation alone needs no melt of the rock
        for flow in (
            (; percolation_active=true, melt=false),
            (; settling_active=true),
            (; percolation_active=true, settling_active=true),
        )
            cfg = setup(apart; flow...)
            err = @test_throws ArgumentError validate_config(cfg)
            for key in (
                "redox.segregation_redox = true", "coreformation.", "--force-restart-config"
            )
                @test occursin(key, err.value.msg)
            end
            @test validate_config(setup(RedoxConfig(; active=true); flow...)) === nothing
            off = RedoxConfig(; active=false, segregation_redox=false)
            @test validate_config(setup(off; flow...)) === nothing
            @test Erebus.check_metal_redox_coupling(setup(off; flow...)) === nothing
            # A run or a restart stops before it reads a checkpoint or makes a folder
            mktempdir() do d
                out = joinpath(d, "run")
                for restart in ("", joinpath(d, "absent.jld2"))
                    err = @test_throws ArgumentError simulation_loop(
                        cfg;
                        output_path=out,
                        restart_from=restart,
                        force_restart_config=true,
                    )
                    @test occursin("segregation_redox", err.value.msg)
                end
                # The step functions start from this state without the loop
                @test_throws ArgumentError Erebus.init_simulation(cfg; output_path=out)
                @test !ispath(out)
            end
        end
        @test validate_config(setup(apart)) === nothing
        # The file reader applies the same rule
        text(on) = """
        [coreformation]
        percolation_active = true
        [redox]
        active = true
        segregation_redox = $on
        """
        @test load_config(text(true)).redox.segregation_redox
        @test_throws ArgumentError load_config(text(false))
    end

    @testset "A run rejects invalid $key (initial $metal, accreted $accreted)" for (
        key, metal, accreted
    ) in (
        ("Xfe_bulk", 0.80, 0.10),
        ("Xfe_bulk", -0.1, 0.10),
        ("Xfe_bulk", NaN, 0.10),
        ("Xfe_bulk_accreted", 0.20, 0.70),
        ("Xfe_bulk_accreted", 0.20, -0.1),
        ("Xfe_bulk_accreted", 0.20, NaN),
    )
        # The settings come from Julia, so no file reader has checked them
        for flow in ((; percolation_active=true), (; settling_active=true))
            cfg = SimulationConfig(;
                melting=MeltingConfig(; active=true),
                coreformation=CoreFormationConfig(; Xfe_bulk=metal, flow...),
                accretion=AccretionConfig(; active=true, Xfe_bulk_accreted=accreted),
            )
            mktempdir() do d
                out = joinpath(d, "run")
                for restart in ("", joinpath(d, "absent.jld2"))
                    err = @test_throws ArgumentError Erebus.init_simulation(
                        cfg; output_path=out, restart_from=restart
                    )
                    @test startswith(err.value.msg, key * " ")
                    @test occursin("phi_pack", err.value.msg)
                end
                @test !ispath(out)
            end
        end
    end

    @testset "RedoxConfig & RefractoryConfig Validation and TOML Roundtrip" begin
        # 1. RedoxConfig constructor validation
        @test_throws ArgumentError RedoxConfig(; reference=:INVALID)
        @test_throws ArgumentError RedoxConfig(; deltaIW_min=3.0, deltaIW_max=1.0)
        @test_throws DomainError RedoxConfig(; initial_x_ferric=-0.1)
        @test_throws DomainError RedoxConfig(; initial_x_ferric=1.1)
        @test_throws DomainError RedoxConfig(; w_graphite_threshold=-1.0)
        @test_throws DomainError RedoxConfig(; w_graphite_threshold=1.5)

        # 2. RedoxConfig & RefractoryConfig constructor domain bounds
        @test_throws DomainError RedoxConfig(; active=true, initial_x_ferric=-0.05)
        @test_throws DomainError RefractoryConfig(;
            active=true, kinetics_active=true, A_C=0.0
        )
        @test_throws DomainError RefractoryConfig(;
            active=true, kinetics_active=true, Ea_C=-1.0
        )
        @test_throws DomainError RefractoryConfig(;
            active=true, kinetics_active=true, dh_pyro_C=-100.0
        )
        @test_throws DomainError RefractoryConfig(; active=true, T_pyro_min=-50.0)

        # 4. TOML load/save roundtrip for redox and refractory
        toml_overlay = """
        [redox]
        active = true
        reference = "crust"
        serpentinization_redox = true
        segregation_redox = true
        deltaIW_min = -5.0
        deltaIW_max = 5.0
        initial_x_ferric = 0.08
        pyrolysis_redox = false
        graphite_buffer_active = false
        w_graphite_threshold = 2.0e-5

        [refractory]
        active = true
        kinetics_active = true
        A_C = 2.0e14
        Ea_C = 2.1e5
        dh_pyro_C = 4.5e5
        T_pyro_min = 320.0
        """
        cfg_parsed = load_config(toml_overlay)
        validate_config(cfg_parsed)
        @test cfg_parsed.redox.active == true
        @test cfg_parsed.redox.reference === :crust
        @test isapprox(cfg_parsed.redox.deltaIW_min, -5.0)
        @test isapprox(cfg_parsed.redox.deltaIW_max, 5.0)
        @test isapprox(cfg_parsed.redox.initial_x_ferric, 0.08)
        @test cfg_parsed.redox.pyrolysis_redox == false
        @test cfg_parsed.redox.graphite_buffer_active == false
        @test isapprox(cfg_parsed.redox.w_graphite_threshold, 2.0e-5)
        @test cfg_parsed.refractory.active == true
        @test cfg_parsed.refractory.kinetics_active == true
        @test isapprox(cfg_parsed.refractory.A_C, 2.0e14)
        @test isapprox(cfg_parsed.refractory.Ea_C, 2.1e5)
        @test isapprox(cfg_parsed.refractory.dh_pyro_C, 4.5e5)
        @test isapprox(cfg_parsed.refractory.T_pyro_min, 320.0)

        # Roundtrip via save_config
        dict_cfg = config_to_dict(cfg_parsed)
        @test haskey(dict_cfg, "redox")
        @test haskey(dict_cfg, "refractory")
        @test dict_cfg["redox"]["reference"] == "crust"
        @test dict_cfg["redox"]["pyrolysis_redox"] == false
        @test dict_cfg["redox"]["graphite_buffer_active"] == false
        @test isapprox(dict_cfg["redox"]["w_graphite_threshold"], 2.0e-5; atol=1e-12)
        @test isapprox(dict_cfg["refractory"]["T_pyro_min"], 320.0; atol=1e-12)
    end

    @testset "MagmaOceanDegassingConfig & EscapeConfig XUV validation and TOML roundtrip" begin
        # 1. MagmaOceanDegassingConfig constructor validation
        cfg_mo = MagmaOceanDegassingConfig(;
            active=true,
            mode=:equilibrium,
            F_melt_threshold=0.5,
            degas_depth_fraction=0.85,
            efficiency=0.9,
        )
        @test cfg_mo.active == true
        @test cfg_mo.mode === :equilibrium
        @test isapprox(cfg_mo.F_melt_threshold, 0.5)
        @test isapprox(cfg_mo.degas_depth_fraction, 0.85)
        @test isapprox(cfg_mo.efficiency, 0.9)

        # Domain errors for MagmaOceanDegassingConfig
        @test_throws ArgumentError MagmaOceanDegassingConfig(; mode=:invalid_mode)
        @test_throws DomainError MagmaOceanDegassingConfig(; F_melt_threshold=-0.1)
        @test_throws DomainError MagmaOceanDegassingConfig(; F_melt_threshold=1.1)
        @test_throws DomainError MagmaOceanDegassingConfig(; degas_depth_fraction=-0.05)
        @test_throws DomainError MagmaOceanDegassingConfig(; degas_depth_fraction=1.05)
        @test_throws DomainError MagmaOceanDegassingConfig(; efficiency=0.0)
        @test_throws DomainError MagmaOceanDegassingConfig(; efficiency=1.5)

        # 2. EscapeConfig XUV domain errors
        @test_throws DomainError EscapeConfig(; epsilon_xuv=0.0)
        @test_throws DomainError EscapeConfig(; epsilon_xuv=-0.1)
        @test_throws DomainError EscapeConfig(; F_xuv_1au_sat=-1.0)
        @test_throws DomainError EscapeConfig(; t_sat_yr=0.0)
        @test_throws DomainError EscapeConfig(; beta_xuv=-0.5)
        @test_throws DomainError EscapeConfig(; r_xuv_ratio=0.8)

        # 3. TOML loading and roundtrip
        toml_overlay = """
        [magma_degassing]
        active = true
        mode = "equilibrium"
        F_melt_threshold = 0.35
        degas_depth_fraction = 0.92
        water_As = 0.45
        redox_coupled = true
        efficiency = 0.85

        [escape]
        active = true
        xuv_driven = true
        epsilon_xuv = 0.20
        F_xuv_1au_sat = 2.5
        t_sat_yr = 5.0e7
        beta_xuv = 1.15
        r_xuv_ratio = 1.05
        tidal_correction = true
        """
        cfg_loaded = load_config(toml_overlay)
        validate_config(cfg_loaded)
        @test cfg_loaded.magma_degassing.active == true
        @test cfg_loaded.magma_degassing.mode === :equilibrium
        @test isapprox(cfg_loaded.magma_degassing.F_melt_threshold, 0.35)
        @test isapprox(cfg_loaded.magma_degassing.degas_depth_fraction, 0.92)
        @test isapprox(cfg_loaded.magma_degassing.water_As, 0.45)
        @test isapprox(cfg_loaded.magma_degassing.efficiency, 0.85)

        @test cfg_loaded.escape.active == true
        @test cfg_loaded.escape.xuv_driven == true
        @test isapprox(cfg_loaded.escape.epsilon_xuv, 0.20)
        @test isapprox(cfg_loaded.escape.F_xuv_1au_sat, 2.5)
        @test isapprox(cfg_loaded.escape.t_sat_yr, 5.0e7)
        @test isapprox(cfg_loaded.escape.beta_xuv, 1.15)
        @test isapprox(cfg_loaded.escape.r_xuv_ratio, 1.05)
        @test cfg_loaded.escape.tidal_correction == true

        # Roundtrip via dict
        dict_repr = config_to_dict(cfg_loaded)
        @test haskey(dict_repr, "magma_degassing")
        @test haskey(dict_repr, "escape")
        @test dict_repr["magma_degassing"]["mode"] == "equilibrium"
        @test isapprox(dict_repr["escape"]["epsilon_xuv"], 0.20)
    end

    @testset "PR 1b: MagmaOceanDegassingConfig deprecation and rejection" begin
        # 1. Direct constructor with crystallization_degassing throws ArgumentError
        @test_throws ArgumentError MagmaOceanDegassingConfig(;
            crystallization_degassing=true
        )

        # 2. TOML parser rejects crystallization_degassing key with descriptive error naming it
        bad_degas_toml = """
        [magma_degassing]
        crystallization_degassing = true
        """
        err = try
            load_config(bad_degas_toml)
            nothing
        catch e
            e
        end
        @test err isa ArgumentError
        @test occursin(
            "crystallization_degassing has been removed; saturation is evaluated in the melt frame",
            sprint(showerror, err),
        )
    end

    @testset "SolverConfig Validation, Cross-Validation, and TOML Roundtrip" begin
        # 1. Invalid preconditioner rejection
        @reject_config solver=SolverConfig(preconditioner=:block_jacobi)
        @reject_config solver=SolverConfig(preconditioner=:unknown_prec)

        # 2. Matrix-free cross-validation constraints (verify specific rejection messages)
        for (kw_extra, needle) in (
            (
                (;
                    solver=SolverConfig(
                        hydromech_solver=:matrix_free,
                        darcy_elimination=false,
                        experimental=true,
                    ),
                ),
                "darcy_elimination",
            ),
            (
                (;
                    solver=SolverConfig(
                        hydromech_solver=:matrix_free,
                        darcy_elimination=true,
                        experimental=true,
                    ),
                    poroelasticity=PoroelasticConfig(hydrofracture=true),
                ),
                "hydrofracture",
            ),
            (
                (;
                    solver=SolverConfig(
                        hydromech_solver=:matrix_free,
                        darcy_elimination=true,
                        experimental=true,
                    ),
                    venting=VentingConfig(active=true),
                ),
                "venting",
            ),
        )
            err_mf = try
                validate_config(
                    SimulationConfig(;
                        geometry=GeometryConfig(spherical_flow=false), kw_extra...
                    ),
                )
                nothing
            catch e
                e
            end
            @test err_mf isa ArgumentError
            @test occursin(needle, sprint(showerror, err_mf))
        end

        # 3. Valid configurations pass validation
        cfg_iter = load_config("""
        [geometry]
        spherical_flow = false

        [solver]
        experimental = true
        hydromech_solver = "iterative"
        krylov_method = "fgmres"
        krylov_rtol = 1.0e-7
        krylov_atol = 1.0e-11
        krylov_maxiter = 150
        krylov_restart = 30
        darcy_elimination = true
        preconditioner = "diagonal"
        """)
        validate_config(cfg_iter)
        @test cfg_iter.solver.hydromech_solver === :iterative
        @test cfg_iter.solver.krylov_method === :fgmres
        @test isapprox(cfg_iter.solver.krylov_rtol, 1.0e-7)
        @test isapprox(cfg_iter.solver.krylov_atol, 1.0e-11)
        @test cfg_iter.solver.krylov_maxiter == 150
        @test cfg_iter.solver.krylov_restart == 30
        @test cfg_iter.solver.darcy_elimination == true
        @test cfg_iter.solver.preconditioner === :diagonal

        cfg_mf = load_config("""
        [geometry]
        spherical_flow = false

        [solver]
        experimental = true
        hydromech_solver = "matrix_free"
        krylov_method = "gmres"
        darcy_elimination = true
        preconditioner = "block_schur"
        """)
        validate_config(cfg_mf)
        @test cfg_mf.solver.hydromech_solver === :matrix_free
        @test cfg_mf.solver.darcy_elimination == true
        @test cfg_mf.solver.preconditioner === :block_schur

        # 4. TOML load and roundtrip
        toml_solver = """
        [geometry]
        spherical_flow = false

        [solver]
        experimental = true
        hydromech_solver = "iterative"
        krylov_method = "bicgstab"
        krylov_rtol = 1.0e-8
        krylov_atol = 1.0e-12
        krylov_maxiter = 300
        krylov_restart = 40
        darcy_elimination = true
        preconditioner = "diagonal"
        """
        cfg_loaded = load_config(toml_solver)
        validate_config(cfg_loaded)
        @test cfg_loaded.solver.hydromech_solver === :iterative
        @test cfg_loaded.solver.krylov_method === :bicgstab
        @test isapprox(cfg_loaded.solver.krylov_rtol, 1.0e-8)
        @test isapprox(cfg_loaded.solver.krylov_atol, 1.0e-12)
        @test cfg_loaded.solver.krylov_maxiter == 300
        @test cfg_loaded.solver.krylov_restart == 40
        @test cfg_loaded.solver.darcy_elimination == true
        @test cfg_loaded.solver.preconditioner === :diagonal

        dict_repr = config_to_dict(cfg_loaded)
        @test haskey(dict_repr, "solver")
        @test dict_repr["solver"]["hydromech_solver"] == "iterative"
        @test dict_repr["solver"]["preconditioner"] == "diagonal"

        # 5. Multigrid configuration and validation
        cfg_mg = load_config("""
        [geometry]
        spherical_flow = false

        [solver]
        experimental = true
        hydromech_solver = "iterative"
        krylov_method = "fgmres"
        preconditioner = "multigrid"
        mg_levels = 5
        mg_pre_smooth = 3
        mg_post_smooth = 3
        mg_smoother = "redblack_gauss_seidel"
        mg_omega = 0.75
        """)
        validate_config(cfg_mg)
        @test cfg_mg.solver.preconditioner === :multigrid
        @test cfg_mg.solver.mg_levels == 5
        @test cfg_mg.solver.mg_pre_smooth == 3
        @test cfg_mg.solver.mg_post_smooth == 3
        @test cfg_mg.solver.mg_smoother === :redblack_gauss_seidel
        @test isapprox(cfg_mg.solver.mg_omega, 0.75)

        @reject_config solver=SolverConfig(mg_levels=0)
        @reject_config solver=SolverConfig(mg_pre_smooth=0)
        @reject_config solver=SolverConfig(mg_post_smooth=0)
        @reject_config solver=SolverConfig(mg_omega=0.0)
        @reject_config solver=SolverConfig(mg_omega=1.5)
        @reject_config solver=SolverConfig(mg_smoother=:invalid_smoother)

        @reject_config geometry=GeometryConfig(psurface=-100.0)
        @reject_config geometry=GeometryConfig(psurface=NaN)
        @reject_config thermodynamics=ThermalConfig(phim0=0.0)
        @reject_config thermodynamics=ThermalConfig(phim0=1.0)
        @reject_config thermodynamics=ThermalConfig(phim0=-0.1)
        @reject_config thermodynamics=ThermalConfig(phim0=NaN)
    end

    @testset "Ice fusion, univariant dehydration, and thermochemical solver config" begin
        th_def = ThermalConfig()
        rx_def = ReactionConfig()
        sv_def = SolverConfig()
        @test th_def.ice_latent_heat == true
        @test isapprox(th_def.dT_ice, 2.0; rtol=1e-12)
        @test rx_def.equilibrium_mode === :univariant
        @test isapprox(rx_def.dT_dehydration, 10.0; rtol=1e-12)
        @test isapprox(rx_def.tkerrmax, 1.0e-3; rtol=1e-12)
        @test sv_def.max_thermochemical_iterations == 50

        cfg_custom = SimulationConfig(;
            solver=SolverConfig(; max_thermochemical_iterations=25),
            thermodynamics=ThermalConfig(; ice_latent_heat=false, dT_ice=4.0),
            reaction=ReactionConfig(;
                equilibrium_mode=:solid_solution, dT_dehydration=6.0, tkerrmax=5.0e-4
            ),
        )
        validate_config(cfg_custom)
        rt_cfg = load_config(sprint(save_config, cfg_custom))
        @test rt_cfg.solver.max_thermochemical_iterations == 25
        @test rt_cfg.thermodynamics.ice_latent_heat == false
        @test isapprox(rt_cfg.thermodynamics.dT_ice, 4.0; rtol=1e-12)
        @test rt_cfg.reaction.equilibrium_mode === :solid_solution
        @test isapprox(rt_cfg.reaction.dT_dehydration, 6.0; rtol=1e-12)
        @test isapprox(rt_cfg.reaction.tkerrmax, 5.0e-4; rtol=1e-12)

        @reject_config solver=SolverConfig(; max_thermochemical_iterations=0)
        @reject_config solver=SolverConfig(; max_thermochemical_iterations=-3)
        @reject_config thermodynamics=ThermalConfig(; dT_ice=0.0)
        @reject_config thermodynamics=ThermalConfig(; dT_ice=-2.0)
        @reject_config thermodynamics=ThermalConfig(; dT_ice=NaN)
        @reject_config thermodynamics=ThermalConfig(; dT_ice=0.99e-2)
        for (dT_ice, ice_latent_heat) in ((1.0e-2, true), (1.0e-6, false))
            thermal = ThermalConfig(; dT_ice, ice_latent_heat)
            @test validate_config(SimulationConfig(; thermodynamics=thermal)) === nothing
        end
        @reject_config thermodynamics=ThermalConfig(;
            ice_latent_heat=true, tmfluidphase=273.0, dT_ice=1200.0, tmsolidphase=1400.0
        )
        @reject_config reaction=ReactionConfig(; equilibrium_mode=:invalid_mode)
        @reject_config reaction=ReactionConfig(; dT_dehydration=0.0)
        @reject_config reaction=ReactionConfig(; dT_dehydration=-5.0)
        @reject_config reaction=ReactionConfig(; dT_dehydration=NaN)
        @reject_config reaction=ReactionConfig(; tkerrmax=0.0)
        @reject_config reaction=ReactionConfig(; tkerrmax=-1.0e-3)
        @reject_config reaction=ReactionConfig(; tkerrmax=NaN)
    end

    @testset "tools/check_config_schema.jl" begin
        cmd = `$(Base.julia_cmd()) --project=$(normpath(joinpath(@__DIR__, "..", "tools"))) $(joinpath(@__DIR__, "..", "tools", "check_config_schema.jl")) --check`
        out = read(cmd, String)
        @test occursin("Schema verification passed", out)
        @test occursin("539 configuration fields", out)
    end

    @testset "Materials config overrides constants in marker initialization" begin
        # Non-default material properties for fields supported by MaterialConfig overrides
        mod_ggg = SVector{3,Float64}([2.5e10, 2.5e10, 1.0e10])
        mod_frict = SVector{3,Float64}([0.75, 0.75, 0.0])
        mod_cohes = SVector{3,Float64}([1.5e8, 1.5e8, 1.0e8])
        mod_tens = SVector{3,Float64}([8.0e7, 8.0e7, 6.0e7])
        mod_alphasolid = SVector{3,Float64}([2.5e-5, 2.5e-5, 0.0])
        mod_alphafluid = SVector{3,Float64}([4.5e-5, 4.5e-5, 0.0])
        mod_kphim0 = SVector{3,Float64}([2.0e-13, 2.0e-13, 1.0e-17])
        mod_rhocpsolid = SVector{3,Float64}([3.5e6, 3.5e6, 2.5e6])
        mod_rhocpfluid = SVector{3,Float64}([4.2e6, 4.2e6, 2.0e6])

        cfg_mat = SimulationConfig(
            materials=MaterialConfig(
                gggsolidm=mod_ggg,
                frictsolidm=mod_frict,
                cohessolidm=mod_cohes,
                tenssolidm=mod_tens,
                alphasolidm=mod_alphasolid,
                alphafluidm=mod_alphafluid,
                kphim0=mod_kphim0,
                rhocpsolidm=mod_rhocpsolid,
                rhocpfluidm=mod_rhocpfluid,
            ),
        )
        validate_config(cfg_mat)

        coords = GridCoordinates(cfg_mat.grid)
        marknum = coords.Nxm * coords.Nym
        markers = init_marker_arrays(marknum, cfg_mat, coords)

        Erebus.define_markers!(
            markers;
            coords=coords,
            xcenter_val=coords.xcenter,
            ycenter_val=coords.ycenter,
            rplanet_val=cfg_mat.geometry.rplanet,
            rcrust_val=cfg_mat.geometry.rcrust,
            XWsolidm_init_val=cfg_mat.materials.XWsolidm_init,
            phim0_val=cfg_mat.thermodynamics.phim0,
            tkm0_val=cfg_mat.materials.tkm0,
            gggsolidm_val=cfg_mat.materials.gggsolidm,
            frictsolidm_val=cfg_mat.materials.frictsolidm,
            cohessolidm_val=cfg_mat.materials.cohessolidm,
            tenssolidm_val=cfg_mat.materials.tenssolidm,
            alphasolidm_val=cfg_mat.materials.alphasolidm,
            alphafluidm_val=cfg_mat.materials.alphafluidm,
            rhocpsolidm_val=cfg_mat.materials.rhocpsolidm,
        )

        core = markers.core
        rock_idx = findfirst(==(1), core.tm)
        @test isapprox(core.tenstotalm[rock_idx], mod_tens[1]; rtol=1e-12)
        @test isapprox(core.cohestotalm[rock_idx], mod_cohes[1]; rtol=1e-12)
        @test isapprox(core.inv_gggtotalm[rock_idx], inv(mod_ggg[1]); rtol=1e-12)
        @test isapprox(core.fricttotalm[rock_idx], mod_frict[1]; rtol=1e-12)
        @test isapprox(core.alphasolidcur[rock_idx], mod_alphasolid[1]; rtol=1e-12)
        air_idx = findfirst(==(3), core.tm)
        @test isapprox(core.rhocptotalm[air_idx], mod_rhocpsolid[3]; rtol=1e-12)

        # 3-class discrimination guards: ensure marker values differ from baseline module constants
        @test !isapprox(core.tenstotalm[rock_idx], Erebus.tenssolidm[1]; rtol=0.1)
        @test !isapprox(core.cohestotalm[rock_idx], Erebus.cohessolidm[1]; rtol=0.1)
        @test !isapprox(core.inv_gggtotalm[rock_idx], inv(Erebus.gggsolidm[1]); rtol=0.1)
        @test !isapprox(core.rhocptotalm[air_idx], Erebus.rhocpsolidm[3]; rtol=0.1)

        # Marker property update test with custom kphim0, rhocpsolidm, and rhocpfluidm
        mode = 9
        Erebus.compute_marker_properties!(
            rock_idx,
            core.tm,
            core.tkm,
            core.rhototalm,
            core.rhocptotalm,
            core.etatotalm,
            core.hrtotalm,
            core.ktotalm,
            core.tkm_rhocptotalm,
            core.etafluidcur_inv_kphim,
            Erebus.start_hrsolidm,
            Erebus.start_hrfluidm,
            core.phim,
            core.XWsolidm0,
            mode,
            core.rhofluidcur;
            coords=coords,
            kphim0_val=cfg_mat.materials.kphim0,
            phim0_val=cfg_mat.thermodynamics.phim0,
            rhocpsolidm_val=cfg_mat.materials.rhocpsolidm,
            rhocpfluidm_val=cfg_mat.materials.rhocpfluidm,
        )
        expected_rhocp = Erebus.total(
            mod_rhocpsolid[1], mod_rhocpfluid[1], core.phim[rock_idx]
        )
        @test isapprox(core.rhocptotalm[rock_idx], expected_rhocp; rtol=1e-12)
        default_const_rhocp = Erebus.total(
            Erebus.rhocpsolidm[1], Erebus.rhocpfluidm[1], core.phim[rock_idx]
        )
        @test !isapprox(core.rhocptotalm[rock_idx], default_const_rhocp; rtol=0.1)
        expected_eta_inv_k = Erebus.ηᶠcur_inv_kᵠ(
            cfg_mat.materials.kphim0[1],
            core.phim[rock_idx],
            1.0e12;
            phim0=cfg_mat.thermodynamics.phim0,
        )
        @test isapprox(core.etafluidcur_inv_kphim[rock_idx], expected_eta_inv_k; rtol=1e-10)
        # Verify it does not equal the default constant calculation
        default_const_eta_inv_k = Erebus.ηᶠcur_inv_kᵠ(
            Erebus.kphim0[1], core.phim[rock_idx], 1.0e12; phim0=Erebus.phim0
        )
        @test !isapprox(
            core.etafluidcur_inv_kphim[rock_idx], default_const_eta_inv_k; rtol=0.1
        )
    end

    @testset "Permeability reference porosity scaling" begin
        k_ref = 1.0e-13
        custom_phim0 = 0.35
        eta_fluid = 1.0e-3

        # Physical invariant: at phi = phim0, Kozeny-Carman permeability equals k_ref exactly
        k_at_ref = Erebus.kphi(k_ref, custom_phim0; phim0=custom_phim0)
        @test isapprox(k_at_ref, k_ref; rtol=1e-12)

        # 3-class discrimination guard: without phim0 kwarg, ratio deviates by > 5x
        k_wrong = Erebus.kphi(k_ref, custom_phim0) # uses default phim0 = 0.2
        @test !isapprox(k_wrong, k_at_ref; rtol=0.1)

        # η / k at phi = phim0 must equal eta_fluid / k_ref
        eta_inv_k_at_ref = Erebus.ηᶠcur_inv_kᵠ(
            k_ref, custom_phim0, eta_fluid; phim0=custom_phim0
        )
        @test isapprox(eta_inv_k_at_ref, eta_fluid / k_ref; rtol=1e-12)

        # Error contracts (DomainError on unphysical reference porosity)
        @test_throws DomainError Erebus.kphi(k_ref, 0.2; phim0=-0.05)
        @test_throws DomainError Erebus.kphi(k_ref, 0.2; phim0=1.2)
        @test_throws DomainError Erebus.ηᶠcur_inv_kᵠ(k_ref, 0.2, eta_fluid; phim0=-0.1)
        @test_throws DomainError Erebus.ηᶠcur_inv_kᵠ(k_ref, 0.2, eta_fluid; phim0=1.0)
    end

    @testset "Stokes-Darcy pressure boundary condition uses psurface" begin
        Nx, Ny = 8, 8
        coords = GridCoordinates(GridConfig(Nx=Nx, Ny=Ny, xsize=1.0e5, ysize=1.0e5))
        Nx1, Ny1 = Nx + 1, Ny + 1

        ETA = fill(1.0e20, Ny, Nx)
        ETAP = fill(1.0e20, Ny1, Nx1)
        GGG = fill(1.0e10, Ny, Nx)
        GGGP = fill(1.0e10, Ny1, Nx1)
        SXY0 = zeros(Ny, Nx)
        SXX0 = zeros(Ny1, Nx1)
        RHOX = fill(3000.0, Ny1, Nx)
        RHOY = fill(3000.0, Ny, Nx1)
        RHOFX = fill(1000.0, Ny1, Nx)
        RHOFY = fill(1000.0, Ny, Nx1)
        RX = fill(1.0e15, Ny1, Nx)
        RY = fill(1.0e15, Ny, Nx1)
        ETAPHI = fill(1.0e18, Ny1, Nx1)
        BETAPHI = fill(1.0e-11, Ny1, Nx1)
        PHI = fill(0.1, Ny1, Nx1)
        gx = zeros(Ny1, Nx)
        gy = fill(10.0, Ny, Nx1)
        pr0 = zeros(Ny1, Nx1)
        pf0 = zeros(Ny1, Nx1)
        DMP = zeros(Ny1, Nx1)
        dt = 1.0e7

        # 4-var assembly with custom psurface = 5.0e5 Pa vs baseline 1.0e3 Pa
        p_base = 1.0e3
        p_custom = 5.0e5
        R_base = zeros(4 * Ny1 * Nx1)
        R_custom = zeros(4 * Ny1 * Nx1)

        Erebus.assemble_hydromechanical_4var_lse!(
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
            R_base;
            coords=coords,
            psurface=p_base,
        )
        Erebus.assemble_hydromechanical_4var_lse!(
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
            R_custom;
            coords=coords,
            psurface=p_custom,
        )

        # 6-var assembly with custom psurface
        R6_base = zeros(6 * Ny1 * Nx1)
        R6_custom = zeros(6 * Ny1 * Nx1)
        Erebus.assemble_hydromechanical_lse!(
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
            R6_base;
            coords=coords,
            psurface=p_base,
        )
        Erebus.assemble_hydromechanical_lse!(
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
            R6_custom;
            coords=coords,
            psurface=p_custom,
        )

        # Check all boundary perimeter nodes (top, bottom, left, right)
        perimeter_nodes = Tuple{Int,Int}[]
        for j in 2:Nx
            push!(perimeter_nodes, (2, j))
            push!(perimeter_nodes, (Ny, j))
        end
        for i in 3:(Ny - 1)
            push!(perimeter_nodes, (i, 2))
            push!(perimeter_nodes, (i, Nx))
        end

        for (i, j) in perimeter_nodes
            # 4-var checks
            kpm_4 = 4 * ((j - 1) * Ny1 + i) - 1
            kpf_4 = 4 * ((j - 1) * Ny1 + i)
            @test isapprox(R_base[kpm_4], p_base; rtol=1e-12)
            @test isapprox(R_base[kpf_4], p_base; rtol=1e-12)
            @test isapprox(R_custom[kpm_4], p_custom; rtol=1e-12)
            @test isapprox(R_custom[kpf_4], p_custom; rtol=1e-12)
            @test isapprox(R_custom[kpm_4] - R_base[kpm_4], p_custom - p_base; rtol=1e-12)

            # 6-var checks
            kpm_6 = 6 * ((j - 1) * Ny1 + i) - 3
            kpf_6 = 6 * ((j - 1) * Ny1 + i)
            @test isapprox(R6_base[kpm_6], p_base; rtol=1e-12)
            @test isapprox(R6_base[kpf_6], p_base; rtol=1e-12)
            @test isapprox(R6_custom[kpm_6], p_custom; rtol=1e-12)
            @test isapprox(R6_custom[kpf_6], p_custom; rtol=1e-12)
            @test isapprox(R6_custom[kpm_6] - R6_base[kpm_6], p_custom - p_base; rtol=1e-12)
        end
    end
end
