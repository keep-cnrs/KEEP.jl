using Test
using StaticArrays: SA
using Logging: NullLogger, with_logger

import KEEP.PointMass4 as PM4
using KEEP.LimitCycle
using KEEP.PointMassPara: build_para, build_vbpara, optimal_torque_slope

"Replicate the settling step of `compute_limit_cycle` (no refinement)."
function settled_shooting(u0, vbp; tol)
    cb = build_poincare_callback(10tol)
    sol = PM4.integrate(u0, 1e9, vbp; callback=cb, save_end=false, tol=tol)
    return build_shooting(sol)
end

"Replicate the old `compute_limit_cycle` path: settle, refine, shoot."
function reference_lc(u0, vbp; tol, kwargs...)
    shooting = settled_shooting(u0, vbp; tol=tol)
    refined, _ = refine_shooting(shooting, vbp;
        sense=shooting[3] > 0 ? (+) : (-), tol=tol)
    return shoot(refined, vbp; tol=tol, kwargs...)
end

@testset "refine_shooting: reuse of the final Newton shoot" begin
    tol = 1e-9
    vbp = build_vbpara(build_para())
    u0 = SA[0.0, 0.0, 0.0, -10.0, 0.0]

    # Public API unchanged: a 2-tuple whose residual bounds a fresh shoot.
    shooting = settled_shooting(u0, vbp; tol=tol)
    sense = shooting[3] > 0 ? (+) : (-)
    refined, res = refine_shooting(shooting, vbp; sense=sense, tol=tol)
    @test length((refined, res)) == 2
    lc_fresh = shoot(refined, vbp; tol=tol)
    @test maximum(abs, endpoint_residuals(lc_fresh; sense=sense)) <= res

    # No kwargs: the returned solution is bit-identical to the old settle-refine-shoot.
    expected = reference_lc(u0, vbp; tol=tol)
    lc = compute_limit_cycle(u0, vbp; tol=tol)
    @test lc !== nothing
    @test lc.t == expected.t
    @test lc.u == expected.u

    # With kwargs the extra integration is still performed (more saved points).
    lc_kw = compute_limit_cycle(u0, vbp; tol=tol, save_everystep=true)
    @test lc_kw !== nothing
    @test length(lc_kw.t) > length(lc.t)
end

@testset "refine_shooting: slow-spiral seed closes" begin
    vbp_H = build_vbpara(build_para(
        w0=7.0, l=200.0, I=62.0, b=1.0,
        Δφ=deg2rad(10), Δθ=deg2rad(6)))
    # The rounded seed SA[0.002693, -2.412045, 0.0, 1.208399, 0.0] no longer
    # reproduces; use the exact seed 4 from the earlier Halton sweep (lc_exp.jl).
    u0 = SA[2.356194490192345, -1.6580627893946132, 0.0, 4.500000000000002, 0.0]
    tol = 1e-7

    # Without refinement the slow spiral fools the closure test into a false cycle.
    rejected = with_logger(NullLogger()) do
        compute_limit_cycle(u0, vbp_H; tol=tol, refine=false)
    end
    @test rejected === nothing

    lc = compute_limit_cycle(u0, vbp_H; tol=tol)
    @test lc !== nothing
    sense = lc.u[1][4] > 0 ? (+) : (-)
    @test maximum(abs, endpoint_residuals(lc; sense=sense)) < 10tol
end

@testset "optimal_torque_slope: error message on non-convergence" begin
    err = try
        optimal_torque_slope(build_para(); maxiter=1, rtol=0.0)
        nothing
    catch e
        e
    end
    @test err isa ErrorException
    @test occursin("in 1 iterations (rtol = 0.0)", err.msg)
end
