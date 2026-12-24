using Test
using StaticArrays: SA
using Logging: NullLogger, with_logger

import KEEP.PointMass4 as PM4
using KEEP.LimitCycle
using KEEP.PointMassPara: build_para, build_vbpara
using KEEP.Optimization: pto_optim, pto_optim!, default_bounds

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

@testset "pto_optim: closed-form PTO design" begin
    p = build_para()
    d = pto_optim(p)
    @test d.active
    @test d.I == 113.0
    # amplitude constraint is active: b = ω √(2 I_c² - I²) and |α| = π/2
    @test d.b ≈ d.ω * sqrt(2d.Ic^2 - d.I^2)
    @test d.P ≈ π * d.ω * d.C / 4 * sqrt(1 - d.I^2 / (2d.Ic^2))
    @test d.C / (d.ω * sqrt(d.I^2 * d.ω^2 + d.b^2)) ≈ π / 2

    # Case B (inactive constraint) for a heavy arm
    heavy = pto_optim(p; Imin=2d.Ic)
    @test !heavy.active
    @test heavy.b ≈ heavy.I * heavy.ω
    @test heavy.P ≈ heavy.C^2 / (4heavy.I * heavy.ω)

    q, d2 = pto_optim!(copy(p))
    @test q.I == d2.I && q.b == d2.b
    lo, up = default_bounds([:l, :I, :b, :Δφ])
    @test lo == [15.0, 113.0, 1e-3, deg2rad(10)]
    @test up == [200.0, 4000.0, 1e6, deg2rad(45)]
end
