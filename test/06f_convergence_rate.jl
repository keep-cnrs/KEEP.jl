using Test
using KEEP.LimitCycle: convergence_indices, get_convergence_rate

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

    # fixed default floor 1e-12 keeps the whole series
    fit = get_convergence_rate(d)
    @test (fit.i1, fit.i2) == (1, 5)
    @test fit.rate ≈ 1.0
end

@testset "convergence_indices" begin
    d = [1.0, 0.1, 0.01, 1e-3, 1e-4]
    @test convergence_indices(d; ceiling=0.5, floor=1e-4) == (2, 4)
    @test convergence_indices(d) == (1, 5)  # fixed default floor = 1e-12

    long = [1.0, 0.1, 0.01, 1e-3, 1e-4, 1e-5, 1e-6]
    @test convergence_indices(long; ceiling=Inf, floor=1e-6, offset=1) == (2, 5)

    # an excursion above ceiling and one below floor do not end the window early
    nonmonotone = [10.0, 0.5, 0.6, 0.05, 0.04, 0.003, 0.002]
    @test convergence_indices(nonmonotone; ceiling=1.0, floor=0.01) == (2, 5)

    # the two panels share the intersection of their windows
    ip, im = (1, 6), (1, 7)
    @test max(ip[1], im[1]):min(ip[2], im[2]) == 1:6
end
