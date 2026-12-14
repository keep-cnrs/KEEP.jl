using Test
using StaticArrays: SA
using QuasiMonteCarlo: sample, HaltonSample

using KEEP.PointMassPara: build_vbpara
using KEEP.LimitCycle: DTAU0, compute_limit_cycle

@testset "DTAU0 seed converges with the sign of dτ" begin
    vbp = build_vbpara()
    pts = sample(16, Float64[-π, -π], Float64[π, π], HaltonSample())
    for (α, τ) in eachcol(pts), s in (+1, -1)
        lc = compute_limit_cycle(SA[α, τ, 0.0, s * DTAU0, 0.0], vbp;
            tol=1e-5, refine=false)
        @test lc !== nothing
        @test sign(lc.u[1][4]) == s
    end
end
