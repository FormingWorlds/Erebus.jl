using Test
using Erebus

isdefined(@__MODULE__, :WaterBudgetValidation) ||
    include(joinpath(@__DIR__, "..", "benchmarks", "validation_water_budget.jl"))

const WBV = WaterBudgetValidation

# Largest error of the water sum over all steps and the change of the hydrated fraction
function wb_summary(; kwargs...)
    rows = WBV.run_water_budget(WBV.small_body_config(; kwargs...))
    return (;
        rows,
        err=maximum(abs, WBV.water_budget_error(rows)),
        dX=rows[end].X_mean - rows[1].X_mean,
        vented=rows[end].vented / rows[1].water,
    )
end

const WB_DEHYDRATION = (; X0=0.9, phi0=0.05, T0=760.0)
const WB_VENT = (; reaction=false, venting=true, dt_yr=3000.0)

@testset "Water budget of a rock body" begin
    @testset "Closed cells: $name" for (name, kwargs, dX_min) in (
        ("hydration", (;), 0.02),
        ("hydration, incompressible", (; beta_solid=0.0, beta_fluid=0.0), 0.02),
        ("hydration, planar flow", (; spherical=false), 0.02),
        ("dehydration", WB_DEHYDRATION, 0.05),
        ("dehydration, dry start", (; WB_DEHYDRATION..., phi0=1.0e-4), 5.0e-5),
    )
        r = wb_summary(; kwargs...)
        @test abs(r.dX) > dX_min
        @test r.err < 1.0e-10
        @test iszero(r.vented)
    end

    @testset "Connected cells: $name" for (name, kwargs, dX_min, vented_min) in (
        ("hydration", (; k_rock=1.0e-13), 0.02, 0.0),
        ("vent of closed cells", WB_VENT, 0.0, 0.01),
        ("vent with inflow", (; WB_VENT..., k_rock=1.0e-13), 0.0, 0.02),
        (
            "vent with inflow and dehydration",
            (; WB_DEHYDRATION..., venting=true, k_rock=1.0e-13),
            0.015,
            0.01,
        ),
    )
        r = wb_summary(; kwargs...)
        @test abs(r.dX) >= dX_min
        @test r.vented >= vented_min
        @test r.err < 1.0e-10
    end

    @testset "The freed bound water of a heated body is found again" begin
        r = wb_summary(;
            X0=0.95,
            phi0=0.01,
            T0=655.0,
            k_rock=1.0e-12,
            venting=true,
            heating=true,
            ratio_al=2.0e-4,
            t_react=1.0e12,
            n_steps=150,
            Nx=9,
        )
        @test r.rows[1].T_max < 667.0 < r.rows[end].T_max
        @test r.rows[end].X_mean < 0.1 * r.rows[1].X_mean
        @test 0.05 < r.vented < 1.0
        @test r.err < 5.0e-3
    end
end
