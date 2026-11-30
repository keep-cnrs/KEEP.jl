using Test
using KEEP.LimitCycle: get_convergence_rate

@testset "get_convergence_rate" begin
    d = [1.0, 0.1, 0.01, 1e-3, 1e-4]

    fit = get_convergence_rate(d, 1:5)
    @test fit.rate ≈ 1.0
    @test (fit.i1, fit.i2) == (1, 5)
    @test_throws ArgumentError get_convergence_rate(d, 3:3)

    fit = get_convergence_rate(d; ceiling=0.5, floor=1e-4)
    @test (fit.i1, fit.i2) == (2, 4)
    @test fit.rate ≈ 1.0
end
