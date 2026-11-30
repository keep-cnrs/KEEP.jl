using Test
using KEEP.LimitCycle: get_convergence_rate

@testset "get_convergence_rate" begin
    d = [1.0, 0.1, 0.01, 1e-3, 1e-4]

    fit = get_convergence_rate(d, 1:5)
    @test fit.rate ≈ 1.0
    @test (fit.i1, fit.i2) == (1, 5)
    @test_throws ArgumentError get_convergence_rate(d, 3:3)

    # explicit bounds: delegation to the index method
    fit = get_convergence_rate(d; ceiling=0.5, floor=1e-4)
    @test (fit.i1, fit.i2) == (2, 4)
    @test fit.rate ≈ 1.0

    # default floor inferred from the latest residuals: 10 * d[end-1] = 0.01
    fit = get_convergence_rate(d)
    @test (fit.i1, fit.i2) == (1, 2)
    @test fit.rate ≈ 1.0  # one decade per lap on this series
end
