# Section 1 figures: the spindle torus of the possible kite positions, and the
# parametrization of the eight in tau.
#
#   arm tip  A(α) = a * (cos α, sin α, 0)
#   kite     K(α, β) = A(α) + l * (cos β * (cos α, sin α, 0) + sin β * ẑ)
#
# The line of length l points anywhere in the radial-vertical plane. Revolving
# the sphere of radius l about the arm axis gives a torus; l > a => spindle.
#
# Outputs: figs/spindle_torus.{pdf,png}, figs/eight_plot.{pdf,png}.
using Plots
using LinearAlgebra: norm

include(joinpath(@__DIR__, "helpers.jl"))

function run_modeling(; fast::Bool=false)
    #region spindle_torus
    ## Spindle torus
    a, l = 2, 3

    # sanity check: a sampled point is exactly l from its arm tip
    β0 = deg2rad(30)  # line elevation
    kite_pos = [a + l * cos(β0), 0, l * sin(β0)]
    @assert isapprox(norm(kite_pos - [a, 0, 0]), l; atol=1e-8)

    # mesh as flat line segments (GR's wireframe chokes on matrix grids); a mesh
    # rather than a surface so the self-intersecting interior stays visible
    lg = range(0, 2π; length=120)  # points along each grid line
    lk = range(0, 2π; length=40)   # grid lines
    xs = Float64[]
    ys = Float64[]
    zs = Float64[]
    for βj in lk
        for αi in lg
            push!(xs, (a + l * cos(βj)) * cos(αi))
            push!(ys, (a + l * cos(βj)) * sin(αi))
            push!(zs, l * sin(βj))
        end
        push!(xs, NaN)
        push!(ys, NaN)
        push!(zs, NaN)
    end
    for αj in lk
        for βi in lg
            push!(xs, (a + l * cos(βi)) * cos(αj))
            push!(ys, (a + l * cos(βi)) * sin(αj))
            push!(zs, l * sin(βi))
        end
        push!(xs, NaN)
        push!(ys, NaN)
        push!(zs, NaN)
    end

    fig = plot(
        xs,
        ys,
        zs;
        c=:black,
        alpha=0.4,
        lw=0.5,
        aspect_ratio=:equal,
        xlabel="x (m)",
        ylabel="y (m)",
        zlabel="z (m)",
        label="",
        legend=false,
    )   # no title nor legend: described in the caption

    # set of possible arm-tip positions: circle of radius a in the xy-plane
    θc = range(0, 2π; length=200)
    arm_tip_pars = (; c=:blue, lw=3, label="Arm-tip locus")
    plot!(fig, a * cos.(θc), a * sin.(θc), zero(θc); arm_tip_pars..., label="")

    # example arm and kite at α = 0, β = 30°
    arm_and_lines_pars = (; c=:black, lw=3, label="Arm and lines")
    plot!(fig, [0, a], [0, 0], [0, 0]; arm_and_lines_pars..., label="")
    plot!(fig, [a, kite_pos[1]], [0, 0], [0, kite_pos[3]]; arm_and_lines_pars..., label="")

    longitude_pars = (; c=:orange, lw=2, label="Kite longitude")
    latitude_pars = (; c=:green, lw=2, label="Kite latitude")
    plot!(fig, a .+ l .* cos.(θc), zero(θc), l .* sin.(θc); longitude_pars..., label="")
    plot!(
        fig,
        (a + l * cos(β0)) .* cos.(θc),
        (a + l * cos(β0)) .* sin.(θc),
        fill(l * sin(β0), length(θc));
        latitude_pars...,
        label="",
    )

    kite_pars = (; c=:red, ms=7, label="Kite")
    scatter!(fig, [kite_pos[1]], [0], [kite_pos[3]]; kite_pars..., label="")

    plot!(;
        leftmargin=-4Plots.mm,
        rightmargin=-4Plots.mm,
        topmargin=-6Plots.mm,
        bottommargin=-2Plots.mm,
    )
    plot!(; size=plot_size(2, 2))  # full text width; equal aspect, so the height sets the size
    # one tick at each end of each axis, plus 0 when it is interior
    plot!(
        fig;
        xticks=edge_ticks(fig[1], :x; include_zero=true),
        yticks=edge_ticks(fig[1], :y; include_zero=true),
        zticks=edge_ticks(fig[1], :z; include_zero=true),
    )

    files = save_figure(fig, "spindle_torus")
    #endregion

    #region eight_plot
    ## Parametrization in tau
    τ_φ = 90.0
    τ_θ = 225.0
    dx, dy = 1 / 4, 1 / 2
    up_col, down_col = 1, 2

    τ = range(0, 360; length=501)
    θ = τ -> sind(2 * τ)
    φ = τ -> sind(τ)

    plot(; xmirror=true)
    plot!(;
        xticks=([-1, 0, 1], (raw"$-Δφ$", raw"$φ = 0$", raw"$Δφ$")),
        yticks=([-1, 0, 1], (raw"$θ_0 + Δθ$", raw"$θ = θ_0$", raw"$θ_0 - Δθ$")),
    )

    plot!(φ.(τ), θ.(τ); c=:gray)

    plot!(φ.([0, τ_φ]), θ.([τ_φ, τ_φ]); color=:black)
    annotate!(
        sum(φ.([0, τ_φ])) / 2,
        sum(θ.([τ_φ, τ_φ])) / 2 - 0.1,
        (raw"$Δφ$", ANNOTATIONFONTSIZE, :black, :top),
    )

    plot!(φ.([τ_θ, τ_θ]), θ.([τ_θ, 0]); color=:black)
    annotate!(
        sum(φ.([τ_θ, τ_θ])) / 2 + 0.05,
        sum(θ.([τ_θ, 0])) / 2,
        (raw"$Δθ$", ANNOTATIONFONTSIZE, :black, :left),
    )
    quiver!([0], [0]; quiver=([dx], [-dy]), c=up_col)
    quiver!([0], [0]; quiver=([-dx], [dy]), c=down_col)
    annotate!(
        dx - 0.05,
        -dy - 0.25,
        (raw"$\dot{\tau} > 0$", ANNOTATIONFONTSIZE, :center, PALETTE[up_col]),
    )
    annotate!(
        -dx + 0.05,
        dy + 0.25,
        (raw"$\dot{\tau} < 0$", ANNOTATIONFONTSIZE, :center, PALETTE[down_col]),
    )
    plot!(; size=SIZE_HALF .* (2, 1), topmargin=1Plots.mm, leftmargin=14Plots.mm)  # full text width
    append!(files, save_figure(current(), "eight_plot"))
    #endregion
    return files
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_modeling()
end
