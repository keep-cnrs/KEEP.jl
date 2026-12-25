# Sections 2 and 4 (power take-off, optimization) figures and tables (files table6, table2
# and table3): optimization of the design parameters
# Θ = (ℓ, I, b, Δφ) (line length, arm inertia, braking coefficient, eight
# half-width) at the reference wind speed, then at each wind speed, and the
# sensitivity to the half-height of the eight Δθ (held fixed in the optimization).
#
# The reference is the default parameters with the torque slope set by the
# kinetic criterion b = I ω (`PMP.optimal_torque_slope`, one limit cycle per
# iteration), not the default torque slope. The optimizations are limited by an
# iteration count (not by wall-clock time), so the results do not depend on the
# machine; `fast=true` shrinks the limits and the grids to test the workflow.
#
# Outputs: figs/{optimization_wind_sweep_{power,tension,params},optimization_dtheta,
# optimization_landscape,optimization_timeseries_all,
# pto_inertia}.{pdf,png} and tables/table{2,3,6,7}.tex, tables/numbers_optimization.tex.
#
# Not part of the paper build (kept in applications/jtcam-paper/jtcam-archive/Section_Optimization.jl):
# the 10×10 shape map and the console report.
using KEEP: PointMass4 as PM4
using KEEP: PointMassPara as PMP
using KEEP: LimitCycle as LC
using KEEP: Optimization as OPT

using Plots
using PyFormattedStrings: @f_str
using SplitApplyCombine: invert
using Logging: with_logger, NullLogger
using LinearAlgebra: norm, eigvals, dot, cross
using KEEP.PointMass4: SA
using ForwardDiff: ForwardDiff

include(joinpath(@__DIR__, "helpers.jl"))

## Settings
const TOL = 1e-5
# Ipopt iteration limits (a converged solve takes a few dozen iterations); the
# wall-clock time is only a safety net that is not expected to bind.
const MAX_ITER = 300
const SWEEP_MAX_ITER = 150
const DTHETA_MAX_ITER = 300   # per continuation step of `dtheta_opt_sweep` (warm start)
const DTHETA_STEP = 0.5       # largest continuation step in Δθ (deg)
const TRUST = 0.5             # relative half-width of the trust box of each continuation step
const DTHETA_MIN_STEP = 0.05  # a step that fails is halved down to this (deg)
const WALL_SAFETY = 3600.0
const WIND_REF = 9.0
const GLIDE_LOW = 5                           # glide ratio of the sensitivity study (Table 1: 7)
const DPHI_REC = 30.0                         # half-width (deg) of the design recommended with gentler turns
const SENSE = +
const SYMS = [:l, :I, :b, :Δφ]  # ℓ, I, b and the half-width
const L_BOUNDS = (15.0, 200.0)               # line length ℓ (m)
"""
Generator and gear train that the bounds of `I` and `b` are built on (orders of magnitude,
not a design of the power train): Siemens torque motor SIMOTICS T-1FW3, size 1FW3281 (shaft
height 280), driven by the arm through a gear train of ratio `ratio`.
- `M`, `n`: rated torque (N m) and speed (rpm) of the 400 rpm winding 1FW3281-3.J,
  configuration manual 08/2020 (A5E46027705B), table 6-58;
- `J`: moment of inertia of the rotor (kg m²), about 3.6 in the same table (3.8, 3.2 and
  3.6 kg m² depending on the shaft; 3.6 for the plug-on shaft).
The ratio 4 is the smallest integer for which the rated torque covers the RMS torque
`sqrt(P b)` of the arm over the whole wind sweep, at an RMS speed below the rated one (both
checked in `numbers_tex`). Seen from the arm, the rotor has the inertia `ratio² J`. The
inertia of the gears is not included.
"""
const GENERATOR = (; J=3.6, M=2350.0, n=400.0, ratio=4)
const GENERATOR_INERTIA = GENERATOR.ratio^2 * GENERATOR.J
# Braking slope b: the control can bring the torque down to zero (the lower bound only keeps
# b > 0); at the upper bound the generator reaches its rated torque at an arm speed of 1 rad/s.
const B_BOUNDS = (1.0, GENERATOR.ratio * GENERATOR.M)
"""
Smallest inertia about the pivot (kg m²) of an arm made of a round tube of 6061-T6
aluminum, loaded at its tip, perpendicularly to it, by the line tension `Tmax` (N): the
bending moment at the pivot is `M = Tmax a`, the section modulus must be at least
`W = SF M / σy`, and the wall of the tube of outer diameter `D` follows. The tube is
taken uniform, so that `I = m a² / 3`. The turntable and the generator are not included.
"""
function arm_inertia_min(Tmax; a, SF=2.0, σy=276e6, ρ=2700.0, D=0.25)
    W = SF * Tmax * a / σy                  # section modulus (m³)
    d4 = D^4 - 32D * W / π                  # W = π (D⁴ - d⁴) / (32 D)
    d4 > 0 ||
        error("arm_inertia_min: a solid bar of diameter $D m does not withstand $Tmax N")
    d = d4^(1 / 4)                          # inner diameter (m)
    m = ρ * π / 4 * (D^2 - d^2) * a
    return (; I=m * a^2 / 3, m, wall=(D - d) / 2, W, Tmax, SF, σy, D)
end
const PTO_TS = 1000.0                         # max wing loading T_s (N/m²) of the PTO estimate
# Lower bound of I: the arm withstands the maximum line tension T_max = T_s S of the PTO
# estimate. The tension exceeds T_max in strong winds (the optimization does not constrain
# it): `numbers_tex` checks that the arms of the wind sweep withstand it all the same.
const ARM_SIZING = let p = PMP.build_para()
    arm_inertia_min(PTO_TS * p.S; a=p.a)
end
# Arm inertia I (kg m²): from the lightest arm with its generator, to the same with an extra
# mass of 1 t at the tip of the arm.
const EXTRA_MASS = 1000.0
const I_BOUNDS = let Imin = round(ARM_SIZING.I + GENERATOR_INERTIA)
    (Imin, Imin + EXTRA_MASS * PMP.build_para().a^2)
end
const DPHI_BOUNDS = deg2rad.((10.0, 90.0))   # fixed shape box, in radians
const DTHETA_RANGE = (2.0, 20.0)              # Δθ sweep, in degrees
# Starting designs (ℓ, I, b, Δφ) of the multi-start of the reference optimization (ℓ in m,
# I in kg m², b in N m s/deg or :fixedpoint for b = Iω, Δφ in deg): the paper's start,
# then designs spread over the box (shorter or longer lines, lighter or heavier arm).
const MULTISTARTS = [
    (31.0, 1300.0, :fixedpoint, 50.0),
    (31.0, 100.0, 5.0, 20.0),
    (18.0, 100.0, 8.0, 14.0),
    (20.0, 200.0, 10.0, 30.0),
    (40.0, 3000.0, 100.0, 70.0),
    (50.0, 1300.0, 50.0, 50.0),
    (80.0, 500.0, 30.0, 40.0),
    (25.0, 3500.0, 130.0, 25.0),
]

# Marks shared by the wind sweep, the landscape and the Δθ plots: the floor of
# the landscape's y axis, the translucent band that marks the reference
# condition (the same as at the reference wind speed) and the thin line of the
# horizontal floor. Built here and passed to the plot functions.
const GUIDES = (;
    ymin=0.9, line=(; c=:black, lw=5, alpha=0.3), floor=(; c=:black, lw=1, alpha=1)
)

# Parameter names, units and scales from the stored value to the displayed one: an angle
# is shown in degrees, and b in N m s/rad, the unit of the formulas.
const TEX = Dict(
    :l => (raw"$\ell$", raw"\si{\meter}", identity),
    :I => (raw"$I$", raw"\si{\kilogram\meter\squared}", identity),
    :b => (raw"$b$", raw"\si{\newton\meter\second\per\radian}", identity),
    :Δφ => (raw"$\Delta\phi$", raw"\si{\degree}", rad2deg),
)

# Parameter names and units for the axis titles and the legends
const LABELS = Dict(:l => "ℓ", :I => "I", :b => "b", :Δθ => "Δθ", :Δφ => "Δφ")

## Helpers
## Helpers
"""
Average power, line-tension extrema, peak kite speed and acceleration, period of a cycle."""
function cycle_stats(sol; n=2001)
    # `compute_limit_cycle` returns `nothing` when no periodic orbit was found: report
    # NaN instead of crashing, so the caller treats the point as a failure.
    sol === nothing && return (; P=NaN, Tmin=NaN, Tmax=NaN, vmax=NaN, amax=NaN, period=NaN)
    ts = range(sol.t[1], sol.t[end], n)
    us = sol.(ts)
    p = sol.prob.p
    tension = PM4.compute_line_tension.(us, Ref(p))
    # the tension is exact everywhere (regular form, PM4._accelerations_tension)
    all(isfinite, tension) || error("cycle_stats: non-finite line tension along the cycle")
    acceleration = norm.(PM4.kite_acceleration.(us, Ref(p)))
    position(q) = PM4.compute_OK(PM4.compute_Rτ(q, p), p)
    speed = [norm(PM4.jacobian(position, u[SA[1, 2]]) * u[SA[3, 4]]) for u in us]
    return (;
        P=sol.u[end][5] / sol.t[end],
        Tmin=minimum(tension),
        Tmax=maximum(tension),
        vmax=maximum(speed),
        amax=maximum(acceleration),
        period=sol.t[end],
    )
end

# Limit cycle, optimization, and limit cycle of the optimized system, for one
# value of one parameter. `lower`/`upper` are the box constraints of `syms`.
# `p_fixed` is the parameter set the no-optimization cycle is taken at, so a
# continuation can start from a neighbor's optimum `p0` without moving the
# reference curve. `guess` is Ipopt's initial guess (see `warm_guess`), which
# lets a retry start from the neighboring cycle states instead of cold.
function compute_results(
    param, value; syms, p0, p_fixed=p0, lower, upper, sense, tol, iters=MAX_ITER, guess=(;)
)
    p_fixed = copy(p_fixed)
    p_fixed[param] = value

    # Limit cycle at the reference parameters, before re-optimizing
    vbp0 = PMP.build_vbpara(p_fixed)
    lc0 = LC.compute_limit_cycle(vbp0; sense=sense, save_everystep=true, tol=tol)
    stats_no_opt = cycle_stats(lc0)

    # Optimize the selected parameters, starting from `p0`
    p0 = copy(p0)
    p0[param] = value
    solution, stats, _ = with_logger(NullLogger()) do
        return OPT.optimize(
            p0,
            syms,
            lower,
            upper;
            sense,
            tol,
            max_iter=iters,
            max_wall_time=WALL_SAFETY,
            initial_guess=guess,
        )
    end
    p_opt = copy(p0)
    p_opt[syms] .= solution.params[syms]  # physical units

    # Limit cycle at the optimized parameters. A start that drifts to a corner of the
    # box can return parameters whose cycle does not close (CI run 45900062200, 7 m/s:
    # period 8 s): report the start as failed instead of stopping the whole sweep.
    vbp = PMP.build_vbpara(p_opt)
    lc = try
        LC.compute_limit_cycle(vbp; sense=sense, save_everystep=true, tol=tol)
    catch e
        @warn "no limit cycle at the optimized parameters: start discarded" param value status =
            stats.status exception = e
        return nothing
    end
    stats_opt = cycle_stats(lc)

    return stats_no_opt, stats_opt, collect(p_opt[syms]), stats, solution
end

"""
Wind sweep: hold `p_ref` fixed, or re-optimize `syms` inside `lower`/`upper` at
each wind speed, marching outward from the reference wind `i_ref`.

Keeping `p_ref` is a feasible point of the optimization at every wind speed, so
a re-optimization that converges *below* the fixed curve is not the maximum
there: it is a different branch. Each wind speed therefore tries its starts in
order (the reference, then the neighboring wind's optimum with its cycle states
as Ipopt's initial guess), keeps the best of them, and stops as soon as one
beats the fixed curve; if none does, the point is kept and a warning is emitted.
If no start converges, the optimum is followed from the neighbor through the half
step in wind speed; a point that still fails is an error if `strict`.
The wide boxes make the objective multimodal, so no single start succeeds at
every wind speed.

Returns the statistics with and without re-optimization and the optimized
parameters.
"""
function wind_sweep(
    syms, p_ref, winds, lower, upper, i_ref; rtol=1e-3, iters=SWEEP_MAX_ITER, strict=true
)
    n = length(winds)
    no_opt = Vector{Any}(undef, n)
    opt = Vector{Any}(undef, n)
    theta = Vector{Vector{Float64}}(undef, n)
    sols = Vector{Any}(undef, n)
    ok = falses(n)
    from_theta(θ) = (p=copy(p_ref); p[syms].=θ; p)
    guess_of(j) = isassigned(sols, j) ? warm_guess(sols[j]) : (;)

    "Starts at wind speed `i`: the reference, then the already-solved neighbor."
    function starts(i)
        i == i_ref && return ((p_ref, (;)),)
        j = i < i_ref ? i + 1 : i - 1
        isassigned(theta, j) || return ((p_ref, (;)),)
        return ((p_ref, (;)), (from_theta(theta[j]), guess_of(j)), (p_ref, guess_of(j)))
    end

    "Best converged optimum at wind speed `w` among the starts `cands`, or nothing."
    function attempt(w, cands)
        best = nothing
        for (p0, guess) in cands
            r = compute_results(
                :w0,
                w;
                syms,
                p0,
                p_fixed=p_ref,
                lower,
                upper,
                sense=SENSE,
                tol=TOL,
                iters=iters,
                guess=guess,
            )
            r === nothing && continue  # no cycle at the optimized parameters
            (!strict || r[4].status == :first_order) || continue  # strict=false: smoke tests keep unconverged points
            (best === nothing || r[2].P > best[2].P) && (best = r)
            # Keeping `p_ref` is always feasible, so the optimum cannot be below the
            # fixed curve: a converged point below it is another branch, try the next start.
            r[2].P >= r[1].P * (1 - rtol) && break
        end
        return best
    end

    function solve!(i)
        best = attempt(winds[i], starts(i))
        j = i < i_ref ? i + 1 : i - 1
        if best === nothing && i != i_ref && isassigned(theta, j)
            # No start converges: continuation from the neighbor through the half step.
            wmid = (winds[i] + winds[j]) / 2
            @info "    no start converges: continuation through $(wmid) m/s"
            mid = attempt(wmid, starts(i))
            mid === nothing || (
                best = attempt(
                    winds[i],
                    ((from_theta(mid[3]), warm_guess(mid[5])), (p_ref, warm_guess(mid[5]))),
                )
            )
        end
        best === nothing && return (ok[i] = false)
        no_opt[i], opt[i], theta[i], sols[i] = best[1], best[2], best[3], best[5]
        ok[i] = opt[i].P >= no_opt[i].P * (1 - rtol)
        return nothing
    end

    for i in i_ref:-1:1
        @info "  wind sweep $(i)/$(n): $(winds[i]) m/s"
        solve!(i)
    end
    for i in (i_ref + 1):n
        @info "  wind sweep $(i)/$(n): $(winds[i]) m/s"
        solve!(i)
    end
    for i in eachindex(winds)
        ok[i] && continue
        if !isassigned(opt, i)
            strict && error("wind sweep at $(winds[i]) m/s: no converged re-optimization")
            @warn "wind sweep at $(winds[i]) m/s: no converged re-optimization"
            continue
        end
        @warn "wind sweep at $(winds[i]) m/s: best re-optimization ($(round(opt[i].P / 1000; digits=3)) kW) does not beat the fixed parameters ($(round(no_opt[i].P / 1000; digits=3)) kW)"
    end
    return (; syms, no_opt, opt, theta)
end

maxnormalize(x) = x ./ maximum(x)

"""
Neighbor solution as an Ipopt initial guess: its cycle states, period and power, in
the physical units that `OPT.optimize` returns and takes. `optimize` itself clamps a
guess that sits on a bound strictly into its box (in its dimensionless units).
"""
warm_guess(::Nothing) = (;)
warm_guess(s) = (; α0=s.α0, dα0=s.dα0, dτ0=s.dτ0, tf=s.tf, P=s.P)

"""
One optimization step, limited to `iters` Ipopt iterations.
"""
function opt_step(p, syms, lower, upper; iters=MAX_ITER, strict=false)
    solution, stats, _ = with_logger(NullLogger()) do
        return OPT.optimize(
            p,
            syms,
            lower,
            upper;
            sense=SENSE,
            tol=TOL,
            max_iter=iters,
            max_wall_time=WALL_SAFETY,
        )
    end
    if stats.status != :first_order
        msg = "opt_step($(join(syms, ", "))) did not converge: $(stats.status) after $(stats.iter) iterations"
        strict ? error(msg) : @warn msg
    end
    p_next = copy(p)
    p_next[syms] .= solution.params[syms]  # physical units
    return (; p=p_next, P=solution.P, iter=stats.iter, status=stats.status, sol=solution)
end

"""
Periodic orbit returned by the solver for the design `p` (`s`: the solution of `opt_step`, in
physical units, which are also those of the integration): its non-trivial Floquet multiplier
of largest modulus `μ`, the largest swing `αmax` (rad) of the arm along it, and its closure
error after one period.
"""
function orbit_floquet(p, s)
    vbp = PMP.build_vbpara(p)
    y0 = [s.α0, 0.0, s.dα0, s.dτ0]
    flow =
        y ->
            PM4.integrate(PM4.build_u(y[1], y[2], y[3], y[4], zero(y[1])), s.tf, vbp).u[end][1:4]
    μ = eigvals(ForwardDiff.jacobian(flow, y0))
    itriv = argmin(abs.(μ .- 1))
    sol = PM4.integrate(PM4.build_u(y0..., 0.0), s.tf, vbp; save_everystep=true)
    return (;
        μ=maximum(abs, μ[setdiff(eachindex(μ), itriv)]),
        αmax=maximum(u -> abs(u[1]), sol.u),
        closure=norm(flow(y0) .- y0 .- [0, 2π, 0, 0]),
    )
end

"""
Multi-start of the reference optimization: `OPT.optimize` with the settings of the paper
from each design of `MULTISTARTS` (ℓ in m, I in kg m², b in N m s/deg or `:fixedpoint`
for b = Iω, Δφ in deg). The result of each start is classified: the optimum `p_ref`
(first-order point with the same power); another first-order point whose orbit is the
attracting cycle of its design (`:other`); a first-order point whose orbit is not the cycle
obtained by settling at its design, with its Floquet multiplier (`:unstable` if it is above
1); no convergence (`:fail`: iteration limit, or an iterate without a closed cycle).
"""
function multistart(p_ref, lower, upper; iters=MAX_ITER, starts=MULTISTARTS)
    Pref = cycle_report(p_ref).P
    map(starts) do (l, I, b, dphi)
        p = PMP.build_para(; w0=WIND_REF)
        p.l, p.I, p.Δφ = l, I, deg2rad(dphi)
        start = (l, I, b, dphi)
        r = try
            p.b = if b === :fixedpoint
                PMP.optimal_torque_slope(p; tol=1e-9, rtol=1e-9, maxiter=50)
            else
                b * rad2deg(1)
            end
            opt_step(p, SYMS, lower, upper; iters, strict=false)
        catch e
            @warn "multi-start from (ℓ, I, b, Δφ) = ($l, $I, $b, $dphi): solve failed" exception =
                e
            nothing
        end
        r === nothing && return (; start, kind=:fail, P=NaN, p=nothing, fq=nothing)
        r.status == :first_order || return (; start, kind=:fail, P=NaN, p=r.p, fq=nothing)
        Pc = try
            cycle_report(r.p).P
        catch
            NaN
        end
        if !(isfinite(Pc) && abs(Pc - r.P) < 1e-3 * abs(Pc))
            # the solver's orbit is not the cycle reached by settling at this design
            fq = try
                orbit_floquet(r.p, r.sol)
            catch
                nothing
            end
            fq === nothing && return (; start, kind=:fail, P=NaN, p=r.p, fq)
            return (; start, kind=fq.μ > 1 ? :unstable : :otherorbit, P=r.P, p=r.p, fq)
        end
        same =
            abs(Pc - Pref) < 1e-4 * Pc &&
            all(isapprox.(collect(r.p[SYMS]), collect(p_ref[SYMS]); rtol=1e-3))
        return (; start, kind=same ? :ref : :other, P=Pc, p=r.p, fq=nothing)
    end
end

"""
Power against the sharpness of the turns: the half-width Δφ of the eight is held at each value
of `dphis` (deg) and (ℓ, I, b) are optimized, from the optimum `p_ref` and from the initial
design `p_start`; the best converged solve whose power is that of its recomputed cycle is kept.
Each row has the design, its cycle (`cycle_report`) and the smallest radius of curvature of the
trajectory of the kite (`curvature_check`); `nothing` if no solve converged.
"""
function dphi_study(
    p_ref, p_start, lower, upper; dphis=(50.0, 40.0, 30.0, 25.0, 20.0), iters=MAX_ITER
)
    syms = [:l, :I, :b]
    lo, up = lower[1:3], upper[1:3]
    map(dphis) do d
        best = nothing
        for p0 in (p_ref, p_start)
            q = copy(p0)
            q.Δφ = deg2rad(d)
            r = try
                opt_step(q, syms, lo, up; iters, strict=false)
            catch
                nothing
            end
            (r === nothing || r.status != :first_order) && continue
            rep = try
                cycle_report(r.p)
            catch
                nothing
            end
            (rep === nothing || !(abs(rep.P - r.P) < 1e-3 * rep.P)) && continue
            (best === nothing || rep.P > best.rep.P) && (best = (; p=r.p, rep))
        end
        best === nothing && return (; dphi=d, p=nothing, rep=nothing, rmin=NaN)
        return (; dphi=d, best..., rmin=curvature_check(best.p).rmin)
    end
end

"""
Reaction of the figure-eight cone on the kite along the cycle of `p` (dτ > 0), from Newton's
law for the kite, `F_c = m r̈ - F_a - F_g + F_ℓ ℓ̂`: mean and maximum of its norm, mean of the
norm of the aerodynamic force, and the largest component of `F_c` in the tangent plane of
the cone (zero up to rounding, checked). Also the flight regime: mean wing loading (tension
of the lines over the kite area, N/m²) and mean apparent wind speed (m/s).
"""
function cone_reaction(p; n=4000)
    vbp = PMP.build_vbpara(p)
    lc = LC.compute_limit_cycle(vbp; sense=SENSE, tol=TOL, save_everystep=true)
    L, M, T = PMP.lmt(vbp)
    rows = map(range(0, lc.t[end], n + 1)[1:(end - 1)]) do t
        u = lc(t)
        k = PM4._kinematics(u[1], u[2], vbp)
        F_a, F_g, _, Rdot = PM4._forces(k, SA[u[3], u[4]], vbp)
        Fl = PM4.compute_line_tension(u, vbp)
        lhat = (k.R * k.rhat - k.A * k.ahat) / k.ELL
        wind = SA[abs(k.R * k.rhat[3] / (vbp.z0 * L)) ^ (1 / vbp.n_wind), 0, 0] * L / T
        wa = norm(wind - Rdot * k.rhat - k.R * u[4] * k.rhatp)
        Fc = M * PM4.kite_acceleration(u, vbp) - F_a - F_g + Fl * lhat
        tang = sqrt(dot(Fc, k.rhat)^2 + dot(Fc, k.rhatp)^2 / k.nrhatp2)
        return (; Fc=norm(Fc), Fa=norm(F_a), Fl, wa, tang)
    end
    mean(f) = sum(f, rows) / length(rows)
    tang = maximum(r -> r.tang, rows)
    claim(
        tang < 1e-6 * maximum(r -> r.Fc, rows),
        "the reaction of the cone is normal to the cone";
        tang,
    )
    return (;
        mean=mean(r -> r.Fc),
        max=maximum(r -> r.Fc, rows),
        Fa=mean(r -> r.Fa),
        loading=mean(r -> r.Fl) / p.S,
        wa=mean(r -> r.wa),
    )
end

"""
Sensitivity to the drag of the lines: the drag of the `n` lines of diameter `d_ℓ` (cylinders
of drag coefficient `cdl`, of which the kite carries the fraction 1/8 of the formula for F_a)
is counted apart from that of the kite, and the drag coefficient of the kite alone is lowered
so that the total is unchanged for the lines of the initial design (as if the glide ratio
had been measured with them). The drag of the lines then varies with ℓ. Returns the power of
the initial design and of the optimum `p_ref` held fixed, the design re-optimized over Θ
(best of the starts `p_ref` and `p_start`), and the glide ratio of the kite alone.
"""
function line_drag_study(p_ref, p_start, lower, upper; cdl=1.0, iters=MAX_ITER)
    Lcal = p_start.l
    calibrated(p) = (
        q=copy(p);
        q.C_D_l=cdl;
        q.C_D=p_start.C_D - cdl * PMP.NB_LINES * p.d_l * Lcal / (4 * p.S);
        q
    )
    best = nothing
    for p0 in (p_ref, p_start)
        r = try
            opt_step(calibrated(p0), SYMS, lower, upper; iters, strict=false)
        catch
            nothing
        end
        (r === nothing || r.status != :first_order) && continue
        rep = try
            cycle_report(r.p)
        catch
            nothing
        end
        (rep === nothing || !(abs(rep.P - r.P) < 1e-3 * rep.P)) && continue
        (best === nothing || rep.P > best.rep.P) && (best = (; p=r.p, rep))
    end
    q0 = calibrated(p_start)
    return (;
        P0=cycle_report(q0).P,
        Pref=cycle_report(calibrated(p_ref)).P,
        best,
        Gkite=q0.C_L / q0.C_D,
        cdl,
    )
end

"""
One Ipopt solve for the parameters `q` from the warm start `g`, inside the trust box
[θ/(1+ρ), θ(1+ρ)] ∩ [lower, upper] around θ = q[syms]: from a good warm start, Ipopt
sometimes wanders to the corners of the loose global box and fails. A solution on a face of
the trust box that is not a face of the global box is not a local optimum of the problem:
the box is recentered there and the solve repeated, at most `recenter` times. Never throws:
`ok` tells whether the solve converged.
"""
function trust_solve(q, syms, g, lower, upper; iters=DTHETA_MAX_ITER, ρ=TRUST, recenter=5)
    r = (; p=copy(q), ok=false, sol=nothing, P=NaN, iter=0)
    for _ in 0:recenter
        θ = collect(q[syms])
        lo, up = max.(lower, θ ./ (1 + ρ)), min.(upper, θ .* (1 + ρ))
        r = try
            solution, st, _ = with_logger(NullLogger()) do
                return OPT.optimize(
                    q,
                    syms,
                    lo,
                    up;
                    sense=SENSE,
                    tol=TOL,
                    max_iter=iters,
                    max_wall_time=WALL_SAFETY,
                    initial_guess=g,
                )
            end
            p = copy(q)
            p[syms] .= solution.params[syms]
            (; p, ok=st.status == :first_order, sol=solution, P=solution.P, iter=st.iter)
        catch
            (; p=copy(q), ok=false, sol=nothing, P=NaN, iter=0)
        end
        r.ok || return r
        x = collect(r.p[syms])
        on_trust = any(
            i ->
                (isapprox(x[i], lo[i]; rtol=1e-6) && lo[i] > lower[i]) ||
                (isapprox(x[i], up[i]; rtol=1e-6) && up[i] < upper[i]),
            eachindex(x),
        )
        on_trust || return r
        q, g = r.p, warm_guess(r.sol)
    end
    return (; r..., ok=false)  # still on the trust box: give up this step
end

"""
Optimization at the glide ratio `G` (drag coefficient changed, lift coefficient kept), by
continuation in the glide ratio from the optimum `p_ref`, in warm-started steps of at most
`step`, halved when a solve fails: a cold start at `G` converges on some hosts only (CI run
49409767076). Returns the design `p`, its power `P` recomputed on the limit cycle (`NaN` if
the continuation is lost), and `Pfixed`, the power of `p_ref` at the same glide ratio.
"""
function glide_study(
    p_ref, lower, upper; G=GLIDE_LOW, step=0.5, min_step=0.05, iters=DTHETA_MAX_ITER
)
    with_glide(p, g) = (q=copy(p); q.C_D=q.C_L / g; q)
    power(p) =
        try
            cycle_report(p).P
        catch
            NaN
        end
    Pfixed = power(with_glide(p_ref, G))
    cur, g, h = trust_solve(p_ref, SYMS, (;), lower, upper; iters),
    p_ref.C_L / p_ref.C_D,
    step
    while cur.ok && g - G > 1e-9
        next = g - h <= G + 1e-9 ? float(G) : g - h
        r = trust_solve(
            with_glide(cur.p, next), SYMS, warm_guess(cur.sol), lower, upper; iters
        )
        if r.ok
            cur, g, h = r, next, min(step, 2h)
        else
            h /= 2
            h < min_step && break
        end
    end
    P = cur.ok && g - G <= 1e-9 ? power(cur.p) : NaN
    isfinite(P) && abs(P - cur.P) < 1e-3 * P ||
        (@warn "glide ratio continuation lost at G = $g" P cur.P; P=NaN)
    return (; p=cur.p, P, Pfixed)
end

"""
Δθ sweep at the optimum: take the limit cycle at each absolute angle (in
degrees) in `angles_deg` with Θ fixed. Starting from the equilibrium of the
modified system perturbed by `dτ = 1` picks the same (dτ > 0) pumping cycle at
every point. An explicit `u0` overrides this seed (Ipopt's feasible-point guess).
"""
function dtheta_study(p, angles_deg; n=2001, u0=nothing)
    return map(angles_deg) do a
        q = copy(p)
        q.Δθ = deg2rad(a)
        v = PMP.build_vbpara(q)
        seed = if u0 === nothing
            q0 = equilibrium_seed(v)
            PM4.build_u(; α=q0[1], τ=q0[2], dτ=1)
        else
            u0
        end
        sol = LC.compute_limit_cycle(seed, v; tol=TOL, save_everystep=true, tf=100.0)
        return (; Δθ=a, cycle_stats(sol; n)...)
    end
end

"""
Δθ sweep with re-optimization, by continuation: march outward from the nominal
angle `nominal` (degrees, where `p_ref` is the optimum) to each angle of
`angles_deg`, in steps of at most `step` degrees, and re-optimize `syms` inside
`lower`/`upper` at every step from the previous optimum, with its cycle states as
Ipopt's initial guess. Cold starts away from the nominal drift to the corners of
the loose `Θ` box (I, b up to 1e6) and fail; small warm-started steps stay on
the nominal branch. A failed step is retried with half the step, down to
`min_step`; below it, the remaining angles on that side are reported as `NaN`,
not as a gain, and the angles where it is lost are returned (`NaN` if it is not).
`iters` is the per-step iteration limit. Holding `Θ` at the
nominal is always feasible, so a converged point below the fixed-`Θ` value is
flagged (another branch). Statistics come from `dtheta_study` at the solved
point, i.e. from the same dτ > 0 cycle as the fixed curve.
"""
function dtheta_opt_sweep(
    p_ref,
    syms,
    angles_deg,
    lower,
    upper;
    nominal,
    step=DTHETA_STEP,
    min_step=DTHETA_MIN_STEP,
    iters=DTHETA_MAX_ITER,
    rtol=1e-3,
)
    at_angle(p, a) = (q=copy(p); q.Δθ=deg2rad(a); q)
    attempt(a, p0, g) = trust_solve(at_angle(p0, a), syms, g, lower, upper; iters)
    # the cycle of the solved point, settled from the solver's own initial state (a
    # fixed u0 can settle on another cycle of the re-optimized system)
    u0_of(r) = PM4.build_u(; α=r.sol.α0, dα=r.sol.dα0, dτ=r.sol.dτ0)
    failed(a) = (; Δθ=a, P=NaN, Tmin=NaN, Tmax=NaN, vmax=NaN, amax=NaN, period=NaN)
    function record(a, cur)
        fixed = only(dtheta_study(p_ref, [a]))   # Θ held at the nominal
        cur.P < fixed.P * (1 - rtol) &&
            @warn "re-optimization at Δθ = $(a)° is below the fixed Θ ($(round(fixed.P / 1000; digits=3)) kW): another branch" cur.P
        st = only(dtheta_study(cur.p, [a]; u0=u0_of(cur)))
        abs(st.P - cur.P) <= rtol * abs(cur.P) ||
            @warn "Δθ = $(a)°: the recomputed cycle ($(round(st.P / 1000; digits=3)) kW) is not the solver's ($(round(cur.P / 1000; digits=3)) kW)"
        return st
    end
    # the nominal point itself: p_ref is the optimum there, solve once for its cycle states
    start = attempt(nominal, p_ref, (;))
    start.ok ||
        @warn "Δθ continuation: the nominal re-optimization at $(nominal)° does not converge"
    stats = Vector{Any}(undef, length(angles_deg))
    lost_at = Dict(-1 => NaN, +1 => NaN)  # where the continuation is lost, per side
    for side in (-1, +1)
        # the nominal angle itself (zero steps) goes with the right side
        idx = findall(a -> side < 0 ? a < nominal - 1e-9 : a >= nominal - 1e-9, angles_deg)
        sort!(idx; by=i -> abs(angles_deg[i] - nominal))
        cur, a, h, lost = start, nominal, step, !start.ok
        for i in idx
            target = angles_deg[i]
            while !lost && abs(target - a) > 1e-9
                next = a + side * min(h, abs(target - a))
                r = attempt(next, cur.p, warm_guess(cur.sol))
                if r.ok
                    cur, a, h = r, next, min(step, 2h)
                else
                    h /= 2
                    h < min_step && (
                        lost=true;
                        lost_at[side]=next;
                        @warn "Δθ continuation lost at $(round(next; digits=3))° (from $(a)°)"
                    )
                end
            end
            stats[i] = if lost
                failed(target)
            else
                try
                record(target, cur)
            catch e  # no closed cycle at the solved point: a gap, not a crash
                @warn "Δθ = $(target)°: no limit cycle at the re-optimized parameters" exception =
                    e
                failed(target)
            end
            end
            @info "  Δθ = $(target)°: " *
                (lost ? "failed" : "P = $(round(stats[i].P / 1000; digits=3)) kW")
        end
    end
    return (; stats, lost_below=lost_at[-1], lost_above=lost_at[+1])
end

"""
Objective landscape around the optimal point `p`, one parameter at a time:
scale one parameter by each factor `x ∈ [1 - window, 1 + window]`, keep the
other parameters at their optimum, and take the power of the limit cycle at
those fixed parameters — the objective the optimizer maximizes once the cycle
is solved. Powers are normalized by their value at `x = 1`, so the optimum
plots at `(1, 1)`. `lower` and `upper` are the box constraints of `syms`
(physical units), returned as normalized factors so the caller can mark them.
"""
function landscape(p, syms; lower, upper, window=0.1, npoints=21, tol=TOL)
    xs = range(1 - window, 1 + window; length=npoints)
    power(sym, x) = begin
        q = copy(p)
        q[sym] = x * p[sym]
        lc = try
            LC.compute_limit_cycle(PMP.build_vbpara(q); sense=SENSE, tol=tol)
        catch
            nothing        # no closed cycle with this sign: report a gap, not a crash
        end
        return lc === nothing ? NaN : lc.u[end][5] / lc.t[end]
    end
    vals = [power(sym, x) for sym in syms, x in xs]
    k0 = findmin(abs.(xs .- 1))[2]  # the optimum, where the landscape is normalized
    return (;
        xs=collect(xs),
        syms=collect(syms),
        window,
        ys=[row ./ row[k0] for row in eachrow(vals)],
        center=collect(p[syms]),  # the optimum in physical units, for the x axis
        box=[(lo / p[sym], up / p[sym]) for (sym, lo, up) in zip(syms, lower, upper)],
    )
end

## Tables
"One optimized parameter, in the units shown in the table."
struct OptVar
    sym::String
    unit::String
    low::Float64
    up::Float64
    guess::Float64
    sol::Float64
end

"Limit-cycle statistics of one parameter set, plus the norm of its endpoint residual."
function cycle_report(p)
    sol = LC.compute_limit_cycle(
        PMP.build_vbpara(p); sense=SENSE, tol=TOL, save_everystep=true
    )
    return (; cycle_stats(sol)..., residual=norm(LC.endpoint_residuals(sol; sense=SENSE)))
end

const RESIDUAL_BOUND = 1e-6   # bound printed for the residual of the recomputed cycles (Table 5)

"""
Relative change (%) of the average power when a fraction `k` of the mass of the lines is
added to the inertia of the kite, at unchanged weight: the kite has mass `m + k m_ℓ` and
the lines `(1 - 2k) m_ℓ`, half of which is in the weight. The model of the paper is `k = 0`;
`k = 1/3` is a rigid uniform line turning about the tip of the arm."""
function line_inertia_effect(p, k)
    ml = PMP.NB_LINES * π * p.l * p.ρ_l * p.d_l^2 / 4
    q = copy(p)
    q.m = p.m + k * ml
    q.ρ_l = (1 - 2k) * p.ρ_l
    return 100 * (cycle_report(q).P / cycle_report(p).P - 1)
end

"Math-mode scientific notation, e.g. `\$3.7\\times10^{-9}\$`."
function latex_sci(x)
    x == 0 && return raw"$0$"
    e = floor(Int, log10(abs(x)))
    return raw"$" *
           string(round(x / exp10(e); digits=1)) *
           raw"\times10^{" *
           string(e) *
           raw"}$"
end

"""
The two siunitx tables of the optimization section: the boxes of Θ = (ℓ, I, b,
Δφ) and the optimization results at `WIND_REF`, initial guess against solution.
Every number comes from `p_init`, `p_opt` and their limit cycles; Δφ is shown in
degrees and b in N m s/rad. Δθ is held fixed, so it only enters the first caption.
"""
function latex_tables(p_init, p_opt, lower, upper)
    s0, s1 = cycle_report(p_init), cycle_report(p_opt)
    # claims of the two captions
    x = collect(p_opt[SYMS])
    claim(
        all(lower .* (1 + 1e-3) .< x .< upper .* (1 - 1e-3)),
        "the optimum is interior to the box (Table 4)";
        x,
    )
    claim(
        p_opt.l < p_init.l &&
            p_opt.I < p_init.I / 2 &&
            p_opt.b < p_init.b &&
            p_opt.Δφ < p_init.Δφ,
        "the optimum has shorter lines, a much lighter arm, a smaller b and a narrower eight (Table 5)",
    )
    claim(
        s1.period < s0.period && s1.P > s0.P && s1.Tmax > s0.Tmax,
        "the optimized cycle is faster, produces more power, with a higher line tension (Table 5)",
    )
    data = [
        let (sym, unit, scale) = TEX[k]
            OptVar(
                sym,
                unit,
                scale(lower[i]),
                scale(upper[i]),
                scale(p_init[k]),
                scale(p_opt[k]),
            )
        end for (i, k) in enumerate(SYMS)
    ]

    num(x) = f"{x:.1f}"
    bounds_rows = [
        f"    {v.sym} ({v.unit}) & {num(v.low)} & {num(v.up)} \\\\ " for v in data
    ]
    results_rows = [
        f"    {v.sym} ({v.unit}) & {v.guess:.1f} & {v.sol:.1f} \\\\ " for v in data
    ]
    push!(results_rows, raw"    \midrule")
    push!(
        results_rows,
        f"    Average power (\\si{{\\kilo\\watt}}) & {s0.P / 1000:.2f} & {s1.P / 1000:.2f} \\\\ ",
    )
    push!(
        results_rows,
        f"    Period (\\si{{\\second}}) & {s0.period:.2f} & {s1.period:.2f} \\\\ ",
    )
    push!(
        results_rows,
        f"    Min line tension (\\si{{\\kilo\\newton}}) & {s0.Tmin / 1000:.2f} & {s1.Tmin / 1000:.2f} \\\\ ",
    )
    push!(
        results_rows,
        f"    Max line tension (\\si{{\\kilo\\newton}}) & {s0.Tmax / 1000:.2f} & {s1.Tmax / 1000:.2f} \\\\ ",
    )
    push!(
        results_rows,
        f"    Max kite speed (\\si{{\\meter\\per\\second}}) & {s0.vmax:.1f} & {s1.vmax:.1f} \\\\ ",
    )
    push!(
        results_rows,
        f"    Max kite acceleration (\\si{{\\meter\\per\\square\\second}}) & {s0.amax:.0f} & {s1.amax:.0f} \\\\ ",
    )
    claim(
        s1.vmax > s0.vmax && s1.amax > s0.amax,
        "the kite of the optimum is faster and turns harder (Table 5)";
        s0,
        s1,
    )
    # the residual is rounding noise after Newton's method (it changes from one host to
    # the next): print a bound, checked
    claim(
        max(s0.residual, s1.residual) < RESIDUAL_BOUND,
        "the residuals of Table 5 are below the printed bound";
        r0=s0.residual,
        r1=s1.residual,
    )
    resb = raw"{$<10^{" * string(round(Int, log10(RESIDUAL_BOUND))) * raw"}$}"
    push!(results_rows, "    Residual of periodicity & " * resb * " & " * resb * " \\\\ ")

    table_descr = join(
        [
            raw"\begin{table}[htb]",
            raw"\centering",
            raw"\caption{Design parameters \(\Theta = (\ell, I, b, \Delta\phi)\) of the optimization of Section~\ref{sec:opt-power} and their box constraints. " *
            raw"The half-height of the eight is held fixed, \(\Delta\theta = \SI{" *
            string(round(rad2deg(p_init.Δθ); digits=2)) *
            raw"}{\degree}\), as are the other parameters of Table~\ref{tab:params}. " *
            raw"The bounds exclude designs that clearly cannot be built or flown, for the reasons given in the text; those of \(I\) and \(b\) come from the size of the arm and from a commercial generator. Without drag of the lines, the optimum is interior (Table~\ref{tab:opt_results}).}",
            raw"\begin{tabular}{l S S}",
            raw"    \toprule",
            "    {Symbol (unit)} & {Lower bound} & {Upper bound} \\\\",
            raw"    \midrule",
            bounds_rows...,
            raw"    \bottomrule",
            raw"\end{tabular}",
            raw"\label{tab:opt_descr}",
            raw"\end{table}",
        ],
        "\n",
    )

    table_opt = join(
        [
            raw"\begin{table}[htb]",
            raw"\centering",
            raw"\caption{Optimization at the reference wind speed \(w_0 = \SI{" *
            string(round(Int, WIND_REF)) *
            raw"}{\meter\per\second}\): design parameters \(\Theta\) (top) and characteristics of the limit cycle with \(\dot\tau > 0\) (bottom), " *
            raw"for the initial guess (the parameters of Table~\ref{tab:params}) and for the dynamic optimum found by Ipopt. " *
            raw"The optimum has shorter lines, a much lighter arm, a smaller braking coefficient and a narrower eight; its cycle is faster and produces more power, with a higher line tension and a larger acceleration of the kite. " *
            raw"The last row is the norm of the residual of the periodicity conditions~\eqref{eq:cycle-bvp} on the recomputed cycle.}",
            raw"\begin{tabular}{l S S}",
            raw"    \toprule",
            "    {Symbol (unit)} & {Initial guess} & {Dynamic optimum} \\\\",
            raw"    \midrule",
            results_rows...,
            raw"    \bottomrule",
            raw"\end{tabular}",
            raw"\label{tab:opt_results}",
            raw"\end{table}",
        ],
        "\n",
    )

    return table_descr, table_opt
end

"""
Curvature of the kite trajectory without arm (a = 0), for the eight of `p`: the
geodesic curvature κ_g of the spherical eight (section "Curvature of the kite
trajectory") and ℓκ = √(1 + κ_g²), at the lobe tip τ = π/2 and maximized over a
fine τ grid.
"""
function curvature_stats(p; n=200_000)
    Δθ, Δφ, θ0 = p.Δθ, p.Δφ, p.θ0
    function κg(τ)
        θ = θ0 + Δθ * sin(2τ)
        v = sqrt(4Δθ^2 * cos(2τ)^2 + Δφ^2 * sin(θ)^2 * cos(τ)^2)
        return (
            2Δθ * Δφ * sin(θ) * sin(τ) * (2 + cos(2τ)) +
            Δφ * cos(θ) * cos(τ) * (8Δθ^2 * cos(2τ)^2 + Δφ^2 * sin(θ)^2 * cos(τ)^2)
        ) / v^3
    end
    K(τ) = sqrt(1 + κg(τ)^2)
    τs = range(0, 2π, n + 1)[1:(end - 1)]
    Ks = K.(τs)
    i = argmax(Ks)
    # κ(τ + π) = κ(τ) (κ_g changes sign): report the maximizer modulo π, independent of
    # which of the two symmetric grid points argmax picks
    return (; kg_tip=κg(π / 2), K_tip=K(π / 2), K_max=Ks[i], τ_max=mod(τs[i], π))
end

"""
Floquet multipliers of the dτ > 0 cycle of `p`: the largest modulus among the three
non-trivial ones (`μ`) and the error on the trivial multiplier 1 (`err`), from the
monodromy matrix computed by forward-mode AD through the integrator.
"""
function floquet(p)
    vbp = PMP.build_vbpara(p)
    lc = LC.compute_limit_cycle(vbp; sense=SENSE, save_everystep=true)
    T = lc.t[end]
    flow =
        y ->
            PM4.integrate(PM4.build_u(y[1], y[2], y[3], y[4], zero(y[1])), T, vbp).u[end][1:4]
    μ = eigvals(ForwardDiff.jacobian(flow, collect(lc.u[1][1:4])))
    itriv = argmin(abs.(μ .- 1))
    return (; μ=maximum(abs, μ[setdiff(eachindex(μ), itriv)]), err=abs(μ[itriv] - 1))
end

"""
A posteriori curvature check on the optimized cycle of `p` (dτ > 0), with the arm: the
curvature κ = ‖ṙ × r̈‖/‖ṙ‖³ of the kite trajectory, maximized over the cycle; the bounds
A₁ = max|α'|, A₂ = max|α''| (prime = d/dτ) of the arm law along the cycle; and the upper
bound (eq:curv-bound) evaluated with the box of the optimization (ℓ ≥ ℓ₋ = L_BOUNDS[1],
Δφ in DPHI_BOUNDS, Δθ and θ0 fixed), and at the design point itself (ℓ₋ = ℓ, Δφ₋ = Δφ₊ =
Δφ), with these A₁, A₂. Returns radii (m): `rmin` the smallest radius of curvature of
the cycle, `rbox` and `rpt` the radii guaranteed by the bound (both ≤ `rmin`, checked).
"""
function curvature_check(p; n=4000)
    vbp = PMP.build_vbpara(p)
    lc = LC.compute_limit_cycle(vbp; sense=SENSE, tol=TOL, save_everystep=true)
    vel(u) = (
        k=PM4._kinematics(u[1], u[2], vbp);
        (k.R_α * u[3] + k.R_τ * u[4]) * k.rhat + k.R * u[4] * k.rhatp
    )
    cross3(x, y) = (x[2]y[3] - x[3]y[2], x[3]y[1] - x[1]y[3], x[1]y[2] - x[2]y[1])
    rows = map(range(0, lc.t[end], n + 1)[1:(end - 1)]) do t
        u = collect(lc(t)[1:4])
        du = PM4.dynamics(u, vbp)[1:4]
        v = vel(u)
        acc = ForwardDiff.derivative(s -> vel(u .+ s .* du), 0.0)
        κ = norm(collect(cross3(v, acc))) / norm(v)^3
        α1 = u[3] / u[4]                                   # α' = α̇/τ̇
        α2 = (du[3] * u[4] - u[3] * du[4]) / u[4]^3          # α'' = (α̈τ̇ - α̇τ̈)/τ̇³
        return (; κ, α1, α2)
    end
    κmax = maximum(r -> r.κ, rows)
    A1, A2 = maximum(r -> abs(r.α1), rows), maximum(r -> abs(r.α2), rows)
    # bound (eq:curv-bound) on a box: ℓ ≥ ℓm, Δφ in [Δφm, Δφp], Δθ and θ0 fixed
    function κbound(ℓm, Δφm, Δφp)
        a, Δθm, Δθp = p.a, p.Δθ, p.Δθ
        J = (p.θ0 - Δθp, p.θ0 + Δθp)
        0 < J[1] && J[2] < π || error("curvature bound: J not in (0, π)")
        js = range(J..., 10_001)
        m, M, C = minimum(sin, js), maximum(sin, js), maximum(x -> abs(cos(x)), js)
        vstar = m * Δφm >= 4Δθm ? 2Δθm : m * Δφm * sqrt(1 / 2 - m^2 * Δφm^2 / (64 * Δθm^2))
        κg = 2sqrt(2) * M * Δθp * Δφp / vstar^3 + 2C / m
        Γ1 = 2Δθp + Δφp + A1
        Γ2 = Γ1^2 + 4Δθp + Δφp + A2
        V1 = 4Δθp + Δφp + Δφp^2 / 2 + 4Δθp * Δφp
        εp = a / sqrt(ℓm^2 - a^2)
        U = εp * (Γ2 + εp^2 * Γ1^2) / vstar^2 + εp * Γ1 * V1 / vstar^3
        return sqrt(κg^2 + (1 + U)^2) / (ℓm - a)
    end
    κbox = κbound(first(L_BOUNDS), DPHI_BOUNDS...)   # the box of the optimization
    κpt = κbound(p.l, p.Δφ, p.Δφ)                     # the design point itself
    claim(
        κmax <= min(κbox, κpt), "curvature: the a posteriori bound holds"; κmax, κbox, κpt
    )
    return (; rmin=1 / κmax, rbox=1 / κbox, rpt=1 / κpt, A1, A2)
end

#region pto_design
"""
Average power `b C² / (2 (I²ω² + b²))` of the decoupled model (eq:power_PTO)."""
pto_power(I, b; C, ω) = b * C^2 / (2 * (I^2 * ω^2 + b^2))

"Amplitude of the arm angle in the decoupled model."
pto_amplitude(I, b; C, ω) = C / (ω * sqrt(I^2 * ω^2 + b^2))

"""
Inertia `2C/(πω²)` at which the arm swings by π/2 with no braking at all; the parameter
`ε` of the text is the ratio of the inertia to this one."""
pto_iref(; C, ω) = 2C / (π * ω^2)

"""
Best braking coefficient for a given inertia when the amplitude constraint |α| ≤ π/2 is
inactive: `b = Iω`. Admissible if and only if `I ≥ √2 C/(πω²)`, i.e. `ε ≥ 1/√2`."""
pto_optimum_inactive(I; C, ω) = (; I, b=I * ω, P=C^2 / (4I * ω), active=false)

"""
Best braking coefficient for a given inertia when the amplitude constraint is active
(`ε ≤ 1/√2`): the amplitude is π/2, which gives `b = 2C/(πω) √(1 - ε²)`."""
function pto_optimum_active(I; C, ω)
    s = sqrt(1 - (I / pto_iref(; C, ω))^2)
    return (; I, b=2C / (π * ω) * s, P=π * ω * C / 4 * s, active=true)
end

"""
Optimum of the decoupled model for an arm of inertia at least `Imin`: the power decreases
with the inertia in both regimes, so that the joint optimum over `(I, b)` is at `I = Imin`,
with the braking coefficient of the regime `Imin` is in."""
function pto_optimum(Imin; C, ω)
    return if Imin / pto_iref(; C, ω) < 1 / sqrt(2)
        pto_optimum_active(Imin; C, ω)
    else
        pto_optimum_inactive(Imin; C, ω)
    end
end

"""
Power take-off estimate of section "Estimation of power take-off" (Alain Nême's decoupled
model) for the parameters `p` of Table 1, with the maximum wing loading `Ts` (N/m²),
which is not a model parameter: kite speed at the center of the eight, length of the
eight, angular frequency ω, then the optimal design `pto_optimum` (`pto` is its power per
unit kite area, `pto0` the supremum as `Imin → 0`, `Iseq` the threshold between the two
regimes and `Wseq` the power per unit area there).
"""
function pto_estimate(p; Ts=PTO_TS, Imin=I_BOUNDS[1], n=100_000, approx=false)
    G = p.C_L / p.C_D
    Vk = p.w0 * (p.l * cos(p.θ0) / p.z0)^(1 / p.n_wind) * sqrt((1 + G^2) * sin(p.θ0)^2 - 1)
    τs = range(0, 2π, n + 1)[1:(end - 1)]
    L81 = if approx
        l81_approx(p)
    else
        2π / n * sum(
        τ -> sqrt((2p.Δθ * cos(2τ))^2 + sin(p.θ0 + p.Δθ * sin(2τ))^2 * (p.Δφ * cos(τ))^2),
        τs,
    )
    end
    ω = 2π * Vk / (p.l * L81)
    C = Ts * p.S * p.a * sin(p.θ0)
    Iref = pto_iref(; C, ω)
    opt = pto_optimum(Imin; C, ω)
    # the closed form is the optimum: no admissible (I, b) of a grid gives more power, in
    # either regime (checked at Imin and on both sides of the threshold)
    for I0 in (Imin, 0.6Iref, 0.8Iref, 1.2Iref)
        o = pto_optimum(I0; C, ω)
        feasible(I, b) = pto_amplitude(I, b; C, ω) <= π / 2 * (1 + 1e-12)
        grid = maximum(
            (
                pto_power(I, b; C, ω) for
                I in I0 .* (1:0.05:4), b in Iref * ω .* range(1e-3, 5, 1001) if
                feasible(I, b)
            );
            init=0.0,
        )
        feasible(o.I, o.b) &&
        grid <= o.P * (1 + 1e-9) &&
        isapprox(pto_power(o.I, o.b; C, ω), o.P; rtol=1e-9) || error(
            "PTO estimate: the closed-form design is not the optimum of the decoupled model at I ≥ $I0",
        )
    end
    return (;
        opt.I,
        opt.b,
        ε=opt.I / Iref,
        opt.active,
        Iref,
        pto=opt.P / p.S,
        pto0=π * C * ω / 4 / p.S,
        Iseq=Iref / sqrt(2),
        L81,
        ω,
        C,
        Vk,
        Wseq=π * C * ω / (4sqrt(2)) / p.S,
    )
end
#endregion

#region pto_figure
"""
Power of the decoupled model at the optimal braking, as a function of the (smallest
admissible) inertia of the arm: constraint active (blue), inactive (orange), with the
smallest inertia of the arm (circle) and that of the initial guess `p` (diamond)."""
function plot_pto_inertia(p)
    (; C, ω, I, Iref, Iseq) = pto_estimate(p)
    P(x) = pto_optimum(x; C, ω).P / 1000
    xmax = 2Iref
    plt = plot(;
        xlabel="I (kg m²)",
        ylabel="Power (kW)",
        xlims=(0, xmax),
        ylims=(0, 1.08 * P(0.0)),
        legend=false,
        widen=false,
        size=plot_size(1, 2),
        leftmargin=10Plots.mm,
        bottommargin=6Plots.mm,
        rightmargin=4Plots.mm,
    )
    # b = Iω below the threshold: more power, but the arm would swing by more than π/2
    xs = range(C / (4ω * 1.08 * 1000P(0.0)) * C, Iseq, 100)
    plot!(plt, xs, [pto_optimum_inactive(x; C, ω).P / 1000 for x in xs]; c=2, ls=:dot)
    plot!(plt, range(0, Iseq, 200), P; c=1)
    plot!(plt, range(Iseq, xmax, 200), P; c=2)
    vline!(plt, [Iseq]; c=:black, lw=1, ls=:dash)
    scatter!(plt, [I], [P(I)]; c=:black, shape=:circle)
    scatter!(plt, [p.I], [P(p.I)]; c=:black, shape=:diamond)
    return plt
end
#endregion

"""
Upper bound (W) on the average power of any periodic motion of the full model
(eq:energy-bound): over a period the generator receives the mean work of the aerodynamic
force on the kite, at most `2/27 ρ S C_R³ / C_D² w³` with `C_R² = C_L² + C_D²` (maximum over
the apparent wind). `w` is the wind at the highest altitude `(l + a) cos(θ0 - Δθ)` that the
kite can reach. The drag of the lines, zero in the paper, is not covered.
"""
function energy_bound(p)
    iszero(p.C_D_l) ||
        error("energy_bound: the drag of the lines is not taken into account")
    w = p.w0 * ((p.l + p.a) * cos(p.θ0 - p.Δθ) / p.z0)^(1 / p.n_wind)
    return 2 / 27 * p.ρ_a * p.S * hypot(p.C_L, p.C_D)^3 / p.C_D^2 * w^3
end

"Estimate (eq:L81_PTO_approx) of the length of the spherical eight (appendix-eight)."
function l81_approx(p)
    s = p.Δφ * sin(p.θ0)
    return 4s + 8p.Δθ^2 / s * (log(2s / p.Δθ) - 5 / 6 - 2 / 15 * s^2)
end

"""
Table `tab:pto` (file table6): the power take-off estimate of section "Estimation of power
take-off" for the parameters `p` of Table 1, with the length of the eight from its
integral (eq:L81_PTO) and from its estimate (eq:L81_PTO_approx).
"""
function pto_table(p)
    cols = (pto_estimate(p), pto_estimate(p; approx=true))
    claim(all(c -> c.active, cols), "PTO: the amplitude constraint is active at I = I_min")
    row(name, f) = "    " * name * " & " * join((f(c) for c in cols), " & ") * " \\\\"
    lines = [
        "% Generated by main.jl (optimization section): power take-off estimate.",
        "\\begin{table}[htb]",
        "\\centering",
        "\\caption{Power take-off estimate of Section~\\ref{sec:1D-PTO} for the parameters of Table~\\ref{tab:params}, " *
        "with the maximum wing loading \\(T_s = \\SI{$(round(Int, PTO_TS))}{\\newton\\per\\square\\meter}\\) and the smallest inertia \\(I_{\\min}\\) of Table~\\ref{tab:opt_descr}. " *
        "The length \\(L_8\\) of the eight is computed from the integral~\\eqref{eq:L81_PTO} (left) or from its estimate~\\eqref{eq:L81_PTO_approx} (right): the results differ by less than 1\\%, so that the estimate is enough. " *
        "Top: angular frequency \\(\\omega\\) of the kite, amplitude \\(C\\) of the torque of the lines, and optimal design, which has the smallest admissible inertia and a braking coefficient \\(b\\) set by the amplitude constraint \\(\\abs{\\alpha} \\le \\pi/2\\); its power is given per unit of surface area of the kite, \\(\\bar P/S\\), and in total, \\(\\bar P\\). " *
        "Bottom: the inertia above which this constraint is no longer active, where the power is \\(\\sqrt2\\) times smaller than its supremum \\(\\bar P_{\\max}\\).}",
        "\\label{tab:pto}",
        "\\begin{tabular}{l S S}",
        "    \\toprule",
        "    & {\\(L_8\\) from~\\eqref{eq:L81_PTO}} & {\\(L_8\\) from~\\eqref{eq:L81_PTO_approx}} \\\\",
        "    \\midrule",
        row("\\(\\omega\\) (\\si{\\radian\\per\\second})", c -> f"{c.ω:.3f}"),
        row("\\(C\\) (\\si{\\kilo\\newton\\meter})", c -> f"{c.C / 1000:.2f}"),
        row("\\(\\varepsilon\\)", c -> f"{c.ε:.3f}"),
        row("\\(I = I_{\\min}\\) (\\si{\\kilogram\\meter\\squared})", c -> f"{c.I:.0f}"),
        row("\\(b\\) (\\si{\\newton\\meter\\second\\per\\radian})", c -> f"{c.b:.0f}"),
        row(
            "\\(\\bar P/S\\) (\\si{\\kilo\\watt\\per\\square\\meter})",
            c -> f"{c.pto / 1000:.2f}",
        ),
        row(
            "\\(\\bar P\\) for \\(S = \\SI{$(round(Int, p.S))}{\\square\\meter}\\) (\\si{\\kilo\\watt})",
            c -> f"{c.pto * p.S / 1000:.1f}",
        ),
        row(
            "\\(\\bar P_{\\max}/S\\) (\\si{\\kilo\\watt\\per\\square\\meter})",
            c -> f"{c.pto0 / 1000:.2f}",
        ),
        "    \\midrule",
        row("Threshold: \\(I\\) (\\si{\\kilogram\\meter\\squared})", c -> f"{c.Iseq:.0f}"),
        row(
            "Threshold: \\(\\bar P/S\\) (\\si{\\kilo\\watt\\per\\square\\meter})",
            c -> f"{c.Wseq / 1000:.2f}",
        ),
        "    \\bottomrule",
        "\\end{tabular}",
        "\\end{table}",
    ]
    # the text claims the two expressions of L change the results by less than 1 %
    claim(
        all(
            f -> abs(f(cols[1]) - f(cols[2])) < 0.01 * abs(f(cols[1])),
            (c -> c.ω, c -> c.b, c -> c.pto, c -> c.Iseq),
        ),
        "the two expressions of L change the PTO estimate by less than 1 %";
        c1=cols[1],
        c2=cols[2],
    )
    return join(lines, "\n")
end

"""
Table of the power against the half-width Δφ of the eight (`dphi_study`), with the optimum
`p_ref` and the initial design `p_start` for comparison: the design (ℓ, I, b), the power, the
period, the maximum tension, the maximum acceleration of the kite (in g) and the smallest
radius of curvature of its trajectory.
"""
function dphi_table(dphi, p_ref, p_start; rec=DPHI_REC)
    g = 9.81
    row(name, p, rep, rmin) =
        "    " *
        name *
        " & " *
        join(
            [
                f"{p.l:.1f}",
                f"{p.I:.0f}",
                f"{p.b:.0f}",
                f"{rep.P / 1000:.2f}",
                f"{rep.period:.2f}",
                f"{rep.Tmax / 1000:.2f}",
                f"{rep.amax / g:.0f}",
                f"{rmin:.2f}",
            ],
            " & ",
        ) *
        " \\\\"
    rows = [row(f"{d.dphi:.0f}", d.p, d.rep, d.rmin) for d in dphi if d.p !== nothing]
    lines = [
        "% Generated by main.jl (optimization section): power against the half-width of the eight.",
        "\\begin{table}[htb]",
        "\\centering",
        "\\caption{Power against the sharpness of the turns, at the reference wind speed \\(w_0 = \\SI{$(round(Int, WIND_REF))}{\\meter\\per\\second}\\): " *
        "the half-width \\(\\Delta\\phi\\) of the eight is held at each value of the first column and \\((\\ell, I, b)\\) are optimized in the box of Table~\\ref{tab:opt_descr}. " *
        "The last two rows are the optimum over \\(\\Theta\\) and the initial design (Table~\\ref{tab:opt_results}). " *
        "The columns give the design, the average power \\(\\bar P\\), the period, the maximum tension of the lines, the maximum acceleration of the kite in units of \\(g\\), and the smallest radius of curvature of its trajectory. " *
        "Once \\((\\ell, I, b)\\) follow, the power hardly depends on \\(\\Delta\\phi\\) below \\(\\Delta\\phi = \\SI{$(round(Int, rec))}{\\degree}\\), while the acceleration grows quickly: the last percent of power are bought with sharper turns.}",
        "\\label{tab:dphi}",
        "\\small\\setlength{\\tabcolsep}{4pt}",
        "\\begin{tabular}{l S S S S S S S S}",
        "    \\toprule",
        "    {\\(\\Delta\\phi\\)} & {\\(\\ell\\)} & {\\(I\\)} & {\\(b\\)} & {\\(\\bar P\\)} & {Period} & {\\(\\max F_\\ell\\)} & {Max acc.} & {Min radius} \\\\",
        "    {(\\si{\\degree})} & {(\\si{\\meter})} & {(\\si{\\kilogram\\meter\\squared})} & {(\\si{\\newton\\meter\\second\\per\\radian})} & {(\\si{\\kilo\\watt})} & {(\\si{\\second})} & {(\\si{\\kilo\\newton})} & {(\\(g\\))} & {(\\si{\\meter})} \\\\",
        "    \\midrule",
        rows...,
        "    \\midrule",
        row(
            f"{rad2deg(p_ref.Δφ):.1f}" * " (optimum)",
            p_ref,
            cycle_report(p_ref),
            curvature_check(p_ref).rmin,
        ),
        row(
            f"{rad2deg(p_start.Δφ):.0f}" * " (initial)",
            p_start,
            cycle_report(p_start),
            curvature_check(p_start).rmin,
        ),
        "    \\bottomrule",
        "\\end{tabular}",
        "\\end{table}",
    ]
    return join(lines, "\n")
end

"""
`tables/numbers_optimization.tex`: every number the text of the optimization section quotes, as
LaTeX macros, so that the text cannot drift from the generated tables and figures.
"""
function numbers_tex(;
    p_start,
    p_ref,
    opt_iter,
    winds,
    sweep,
    dtheta,
    dtheta_opt,
    dtheta_lost,
    ms,
    land,
    glide,
    dphi,
    ldrag,
)
    s0, s1 = cycle_report(p_start), cycle_report(p_ref)
    ok = [
        isassigned(sweep.opt, i) &&
            isassigned(sweep.no_opt, i) &&
            isassigned(sweep.theta, i) for i in eachindex(winds)
    ]
    w = collect(winds)[ok]
    P(v) = getproperty.(v, :P)
    o, fx = sweep.opt[ok], sweep.no_opt[ok]
    losses = 100 .* (P(o) .- P(fx)) ./ P(o)
    loss, iloss = findmax(losses)
    dT = maximum(100 .* (getproperty.(fx, :Tmax) ./ getproperty.(o, :Tmax) .- 1))
    Tmin = minimum(min.(getproperty.(o, :Tmin), getproperty.(fx, :Tmin)))
    # captions of the wind-sweep figures
    claim(
        iloss == 1,
        "in relative value, the fixed design loses the most power at the lowest wind speed";
        losses,
    )
    claim(
        P(o)[end] - P(fx)[end] > P(o)[1] - P(fx)[1],
        "the power curves separate (in absolute value) at high wind speeds",
    )
    claim(
        fx[end].Tmax > o[end].Tmax,
        "at high wind speeds the fixed design has the larger maximum tension",
    )
    claim(Tmin > 0, "the lines remain taut over the sweep")
    θs = sweep.theta[ok]
    par(k) = [θ[findfirst(==(k), SYMS)] for θ in θs]
    claim(
        all(diff(par(:b)) .> 0) &&
            all(diff(par(:l)) .< 0) &&
            all(diff(par(:I)) .< 0) &&
            all(diff(par(:Δφ)) .< 0),
        "along the sweep b increases, ℓ, I and Δφ decrease";
        b=par(:b),
        l=par(:l),
        I=par(:I),
        dphi=par(:Δφ),
    )
    # tension against the structural limit T_s S of the PTO estimate (section 2)
    Fs = PTO_TS * p_start.S
    iTs = findfirst(x -> x.Tmax > Fs, o)
    # power-law exponents along the optimized sweep (least squares in log-log)
    slope(y) = ([ones(length(w)) log.(w)] \ log.(y))[2]
    b_opt = [θ[findfirst(==(:b), SYMS)] for θ in sweep.theta[ok]]
    c = curvature_stats(p_ref)
    # Δθ sweep (caption of fig:opt-dtheta): power relative to the nominal with Θ fixed
    ang = [d.Δθ for d in dtheta]
    i0 = argmin(abs.(ang .- rad2deg(p_ref.Δθ)))
    Pfix, Popt = P(dtheta) ./ dtheta[i0].P, P(dtheta_opt) ./ dtheta[i0].P
    # the caption claims: Θ fixed peaks at the nominal; re-optimized decreases
    # steadily above the nominal
    claim(
        argmax(Pfix) == i0, "Δθ caption: with Θ fixed the power peaks at the nominal angle"
    )
    claim(
        all(isfinite, Popt[i0:end]) && all(diff(Popt[i0:end]) .< 0),
        "Δθ caption: the re-optimized power decreases steadily above the nominal angle",
    )
    # below the nominal angle, the continuation is fragile: depending on the host, it is
    # lost near 4° (CI runs 46139319516, 45912488604) or reaches 2° with a peak at 4°
    # (run 46137278622). The caption fragment `DthetaBelow` states what this run gives.
    ibest = argmax(i -> isfinite(Popt[i]) ? Popt[i] : -Inf, eachindex(Popt))  # an index
    below = if isfinite(dtheta_lost)
        "below the nominal angle, the continuation is lost at \\(" *
        f"{dtheta_lost:.1f}" *
        "^\\circ\\), so that no re-optimized value is shown at smaller angles"
    else
        claim(all(isfinite, Popt), "Δθ caption: re-optimized values at every angle"; Popt)
        where = if ibest == 1
            "is largest at the lower end of the range, \\("
        else
            "peaks, among the sampled angles, at \\("
        end
        "the continuation reaches the whole range, and the re-optimized power " *
        where *
        f"{ang[ibest]:.1f}" *
        "^\\circ\\), " *
        f"{100 * (Popt[ibest] - 1):.1f}" *
        "\\,\\% above its nominal value"
    end
    r1(x) = f"{x:.1f}"
    r2(x) = f"{x:.2f}"
    # power, acceleration and tension of the re-optimized design at the lowest angle of the
    # sweep. Like `DthetaBelow`, these sentences depend on how far the continuation goes on
    # this host: they are empty when it does not reach that angle.
    lowtext, lowcaption = "", ""
    if isfinite(Popt[1]) && isfinite(Popt[i0])
        acc = getproperty.(dtheta_opt, :amax)
        gain, ratio = Popt[1] - 1, acc[1] / acc[i0]
        claim(
            0 < gain < 0.1 && ratio > 1.3,
            "Δθ: at the lowest angle the re-optimized kite gains little power and accelerates much harder";
            ang,
            Popt,
            acc,
        )
        at = "at \\(" * f"{ang[1]:g}" * "^\\circ\\), "
        lowtext =
            "Below it, the gain is small: " *
            at *
            "the re-optimized power is only \\(" *
            r1(100 * gain) *
            "\\%\\) above its nominal value, whereas the maximum acceleration of the kite is \\(" *
            r1(ratio) *
            "\\) times larger. The maximum tension at this angle is \\SI{" *
            r1(dtheta_opt[1].Tmax / 1000) *
            "}{\\kilo\\newton}, against \\SI{" *
            r2(s1.Tmax / 1000) *
            "}{\\kilo\\newton} at the nominal angle."
        lowcaption =
            "A" *
            at[2:end] *
            "the re-optimized design gains \\(" *
            r1(100 * gain) *
            "\\%\\) of power, but the maximum acceleration is multiplied by \\(" *
            r1(ratio) *
            "\\)."
    end
    pto = pto_estimate(p_start)
    cc = curvature_check(p_ref)
    # inertia of the lines (modeling section): one third of their mass, then all of it
    lines3, lines1 = (
        maximum(abs, line_inertia_effect.((p_start, p_ref), k)) for k in (1 / 3, 1.0)
    )
    claim(
        lines3 < 1 && lines1 < 5,
        "the inertia of the lines hardly changes the power";
        lines3,
        lines1,
    )
    # the optimal design of the decoupled estimate (lightest arm), in the full model
    p_pto = copy(p_start)
    p_pto.I = pto.I
    p_pto.b = pto.b
    s_pto = cycle_report(p_pto)
    claim(
        s_pto.P < s0.P,
        "in the full model, the lightest arm of the PTO estimate gives less power than the initial guess";
        s_pto,
        s0,
    )
    fq0, fq1 = floquet(p_start), floquet(p_ref)
    # the arms of the sweep (the lightest one) withstand its largest tension
    Isweep, Tsweep = minimum(par(:I)), maximum(x -> x.Tmax, [o; fx])
    Ineed = arm_inertia_min(Tsweep; a=p_start.a).I + GENERATOR_INERTIA
    # the generator of the bounds covers the sweep: RMS torque sqrt(P b), RMS speed sqrt(P / b)
    Mrms, wrms = sqrt.(P(o) .* b_opt), sqrt.(P(o) ./ b_opt)
    claim(
        maximum(Mrms) < GENERATOR.ratio * GENERATOR.M &&
            maximum(wrms) * GENERATOR.ratio < GENERATOR.n * 2π / 60,
        "the generator covers the RMS torque and speed of the arm over the sweep";
        Mrms,
        wrms,
    )
    claim(
        maximum(Mrms) > (GENERATOR.ratio - 1) * GENERATOR.M,
        "the gear ratio is the smallest one for the sweep";
        Mrms,
    )
    claim(
        Isweep > Ineed,
        "the arms of the sweep withstand the largest tension of the sweep";
        Isweep,
        Ineed,
        Tsweep,
    )
    claim(fq1.μ < 1 && fq1.err < 1e-6, "the optimized cycle is attracting"; fq1)
    claim(
        fq1.μ > fq0.μ,
        "the optimized cycle is less strongly attracting than the initial one";
        fq0,
        fq1,
    )
    # §2 against §4: the 1D estimate is an upper bound of the power of the full model
    claim(
        pto.pto * p_start.S > s1.P,
        "the 1D estimate exceeds the power of the full model (upper bound)",
    )
    Ebound0, Ebound1 = energy_bound(p_start), energy_bound(p_ref)
    claim(
        s0.P < 0.55Ebound0 && s1.P < 0.55Ebound1,
        "the full model gives at most about half of the energy bound";
        P0=s0.P,
        Ebound0,
        P1=s1.P,
        Ebound1,
    )
    claim(
        1.8 < pto.pto * p_start.S / Ebound0 < 2.2,
        "the PTO estimate is about twice the energy bound";
        Ppto=pto.pto * p_start.S,
        Ebound0,
    )
    # lower glide ratio: the optimization is solved again
    pG = copy(p_start)
    pG.C_D = pG.C_L / GLIDE_LOW
    claim(isfinite(glide.P), "the optimization at the lower glide ratio converges")
    claim(glide.P < s1.P, "a lower glide ratio gives less power"; PG=glide.P, P1=s1.P)
    claim(
        !(glide.P < glide.Pfixed * (1 - 1e-4)),
        "at the lower glide ratio, the re-optimized design is at least as good as the optimum held fixed";
        glide.P,
        glide.Pfixed,
    )
    claim(
        s1.Tmax > Fs,
        "the optimum exceeds the tension T_s S of the PTO estimate (no tension constraint)";
        s1.Tmax,
        Fs,
    )
    claim(
        s1.Tmax < 1.15 * Fs,
        "the optimum is only slightly past T_s S at the reference wind (within 15%)";
        s1.Tmax,
        Fs,
    )
    bnds = (l=L_BOUNDS, I=I_BOUNDS, b=B_BOUNDS, Δφ=DPHI_BOUNDS)
    claim(
        all(
            k -> bnds[k][1] * (1 + 1e-3) < getproperty(p_ref, k) < bnds[k][2] * (1 - 1e-3),
            SYMS,
        ),
        "the optimum lies strictly inside the box of Table opt_descr (no parameter on a bound)",
    )
    claim(
        all(
            k ->
                bnds[k][1] * (1 + 1e-3) < getproperty(glide.p, k) < bnds[k][2] * (1 - 1e-3),
            SYMS,
        ),
        "the optimum at the lower glide ratio lies strictly inside the box";
        Θ=collect(glide.p[SYMS]),
    )
    # landscape (caption of fig:opt-landscape): maximum at the optimum, most sensitive to ℓ,
    # almost insensitive to b
    lmin = [minimum(y) for y in land.ys]
    il, ib = findfirst(==(:l), land.syms), findfirst(==(:b), land.syms)
    claim(
        all(y -> maximum(y) <= 1 + 1e-6, land.ys),
        "landscape: the power is largest at the optimum along each slice",
    )
    claim(
        argmin(lmin) == il && lmin[ib] > 0.99,
        "landscape: most sensitive to ℓ, almost insensitive to b";
        lmin,
    )
    # multi-start of the reference optimization
    sciq(x) = (e=floor(Int, log10(x)); f"{x / exp10(e):.1f} \\times 10^{{{e}}}")  # math mode
    cnt(k) = count(r -> r.kind == k, ms)
    nref, nother, nunst, nfail = cnt(:ref),
    cnt(:other) + cnt(:otherorbit), cnt(:unstable),
    cnt(:fail)
    claim(
        all(r -> !(r.P > s1.P * (1 + 1e-4)), ms),
        "no start of the multi-start finds more power than the optimum";
        P=getproperty.(ms, :P),
    )
    claim(nref >= 1, "the paper's start reaches the optimum of Table 5")
    onbound(r) = join(
        [
            TEX[k][1] * (side == 1 ? " on its lower bound" : " on its upper bound") for
            k in SYMS for side in 1:2 if isapprox(r.p[k], bnds[k][side]; rtol=1e-3)
        ],
        " and ",
    )
    num(n) = if n <= 10
        ("none", "one", "two", "three", "four", "five", "six", "seven", "eight", "nine", "ten")[n + 1]
    else
        string(n)
    end
    parts = [
        "the optimum of Table~\\ref{tab:opt_results} is reached from $(num(nref)) of them"
    ]
    if nunst > 0
        u = ms[findfirst(r -> r.kind == :unstable, ms)]
        claim(
            all(r -> r.kind != :unstable || isapprox(r.P, u.P; rtol=1e-3), ms),
            "the unstable first-order points of the multi-start are the same point",
        )
        lows = [TEX[k][1] for k in SYMS if isapprox(u.p[k], bnds[k][1]; rtol=1e-3)]
        ups = [TEX[k][1] for k in SYMS if isapprox(u.p[k], bnds[k][2]; rtol=1e-3)]
        side(v, w) = if isempty(v)
            ""
        else
            join(v, " and ") * (length(v) == 1 ? " on its $w bound" : " on their $w bounds")
        end
        ob = join(filter(!isempty, [side(lows, "lower"), side(ups, "upper")]), ", and ")
        push!(
            parts,
            "$(num(nunst)) converge to another first-order point, of lower power (\\SI{" *
            r1(u.P / 1000) *
            "}{\\kilo\\watt})" *
            (isempty(ob) ? "" : ", with " * ob) *
            ", whose periodic orbit is unstable (largest modulus of its Floquet multipliers \\(" *
            r1(u.fq.μ) *
            "\\)) and is not the one obtained by settling at that design" *
            (
                if u.fq.αmax > π / 2
                    ": the arm swings by up to \\(" *
                    f"{rad2deg(u.fq.αmax):.0f}" *
                    "^\\circ\\) and passes the upwind direction"
                else
                    ""
                end
            ),
        )
    end
    if nother > 0
        o2 = ms[findfirst(r -> r.kind in (:other, :otherorbit), ms)]
        push!(
            parts,
            "$(num(nother)) reach$(nother == 1 ? "es" : "") another first-order point, with a power of \\SI{" *
            r2(o2.P / 1000) *
            "}{\\kilo\\watt}",
        )
    end
    nfail > 0 && push!(parts, "the other $(num(nfail)) stop on the iteration limit")
    mstext =
        join(parts[1:(end - 1)], "; ") *
        (length(parts) > 1 ? "; and " : "") *
        parts[end] *
        "; no start gives more power"
    # power against the half-width of the eight (Table tab:dphi)
    # a solve that did not converge (possible in a fast run) gives NaN, and a failed claim
    nanrep = (; P=NaN, Tmin=NaN, Tmax=NaN, vmax=NaN, amax=NaN, period=NaN)
    ri(x) = isfinite(x) ? string(round(Int, x)) : "--"
    function at_dphi(d)
        i = findfirst(r -> r.dphi == d, dphi)
        ok = i !== nothing && dphi[i].p !== nothing
        claim(ok, "the design with Δφ held at $(d)° converges")
        return ok ? dphi[i] : (; dphi=d, p=nothing, rep=nanrep, rmin=NaN)
    end
    rows = [d for d in dphi if d.p !== nothing]
    rec, d20 = at_dphi(DPHI_REC), at_dphi(20.0)
    Pd = [d.rep.P for d in rows]
    claim(
        all(diff(Pd) .> 0) && all(Pd .< s1.P * (1 + 1e-4)),
        "with Δφ held, the power increases as Δφ decreases, up to the optimum";
        Pd,
    )
    claim(
        rec.rep.amax < s0.amax && rec.rmin > cc.rmin && rec.rep.P > s0.P,
        "the recommended design turns more gently than the initial and optimal ones, and gives more power than the initial one";
        rec.rep,
        rmin=rec.rmin,
    )
    # reaction of the cone (modeling section, Table tab:dphi)
    cone0, cone1 = cone_reaction(p_start), cone_reaction(p_ref)
    coner = rec.p === nothing ? (; mean=NaN, max=NaN, Fa=1.0) : cone_reaction(rec.p)
    claim(
        cone1.mean / cone1.Fa > 2 * cone0.mean / cone0.Fa,
        "the optimum relies much more on the reaction of the cone than the initial design";
        cone0,
        cone1,
    )
    # flight regime, against the published envelope of soft kites (conclusion): 300 N/m², 24 m/s
    claim(
        all(c -> c.loading > 300 && c.wa > 24, (cone0, cone1)),
        "the mean wing loading and apparent wind exceed the published envelope for both designs";
        cone0,
        cone1,
    )
    r2s(x) = string(Int(round(x; sigdigits=2)))
    # drag of the lines (sensitivity)
    claim(ldrag.best !== nothing, "the optimization with the drag of the lines converges")
    lb = something(ldrag.best, (; p=(; l=NaN, Δφ=NaN), rep=nanrep))
    claim(
        isapprox(lb.p.Δφ, DPHI_BOUNDS[1]; rtol=1e-3),
        "with the drag of the lines, the optimum goes to the lower bound of Δφ";
        Δφ=rad2deg(lb.p.Δφ),
    )
    claim(
        lb.p.l < p_ref.l && lb.rep.amax > 2 * s1.amax,
        "with the drag of the lines, the lines are shorter and the turns much sharper";
        lb.rep,
    )
    claim(
        abs(ldrag.P0 / s0.P - 1) < 0.01,
        "the drag of the lines, calibrated on the initial lines, leaves the initial power unchanged";
        ldrag.P0,
        s0.P,
    )

    macros = [
        "WindRef" => string(round(Int, WIND_REF)),
        "IpoptTol" => "10^{$(round(Int, log10(TOL)))}",
        "IvpTol" => "10^{$(round(Int, log10(TOL / 10)))}",
        "PostTol" => "10^{$(round(Int, log10(TOL)))}",
        "IpoptIter" => string(opt_iter),
        "PowerInit" => r2(s0.P / 1000),
        "PowerOpt" => r2(s1.P / 1000),
        "PowerGain" => string(round(Int, 100 * (s1.P / s0.P - 1))),
        "PeriodInit" => r2(s0.period),
        "PeriodOpt" => r2(s1.period),
        "DthetaFixed" => r1(rad2deg(p_ref.Δθ)),
        "SweepWindMin" => string(round(Int, first(w))),
        "SweepWindMax" => string(round(Int, last(w))),
        "SweepMaxLoss" => r1(loss),
        "SweepMaxTensionIncrease" => r1(dT),
        "SweepMaxLossWind" => string(round(Int, w[iloss])),
        "SweepLossHigh" => r1(losses[end]),
        "PtoFs" => string(round(Int, Fs / 1000)),
        "SweepTsWind" => iTs === nothing ? "--" : string(round(Int, w[iTs])),
        "SweepTmaxHigh" => r1(o[end].Tmax / 1000),
        "SweepTmaxHighFixed" => r1(fx[end].Tmax / 1000),
        "TensionMaxOpt" => r2(s1.Tmax / 1000),
        "PtoKitePower" => r1(pto.pto * p_start.S / 1000),
        "KiteArea" => string(round(Int, p_start.S)),
        # the same powers per unit of surface area of the kite (kW/m²)
        "PtoPowerArea" => r2(pto.pto / 1000),
        "PowerInitArea" => r2(s0.P / p_start.S / 1000),
        "PowerOptArea" => r2(s1.P / p_ref.S / 1000),
        "PtoRatio" => r1(pto.pto * p_start.S / s0.P),
        "PtoRatioOpt" => r1(pto.pto * p_start.S / s1.P),
        "EnergyBound" => string(round(Int, Ebound0 / 1000)),
        "EnergyBoundOpt" => string(round(Int, Ebound1 / 1000)),
        "PtoVk" => r1(pto.Vk),
        "AccMaxInit" => string(round(Int, s0.amax)),
        "AccMaxOpt" => string(round(Int, s1.amax)),
        "AccMaxOptG" => string(round(Int, s1.amax / 9.81)),
        "MultiStartCount" => string(length(ms)),
        "MultiStartText" => mstext,
        "DphiRec" => string(round(Int, DPHI_REC)),
        "PowerDphiRec" => r2(rec.rep.P / 1000),
        "DphiRecGain" => ri(100 * (rec.rep.P / s0.P - 1)),
        "DphiRecLoss" => r1(100 * (1 - rec.rep.P / s1.P)),
        "DphiRecAccG" => ri(rec.rep.amax / 9.81),
        "DphiRecRadius" => r1(rec.rmin),
        "AccMaxInitG" => string(round(Int, s0.amax / 9.81)),
        "DphiTwentyLoss" => r1(100 * (1 - d20.rep.P / s1.P)),
        "DphiTwentyAccG" => ri(d20.rep.amax / 9.81),
        "ConeMeanOpt" => r2(cone1.mean / 1000),
        "ConeMaxOpt" => r2(cone1.max / 1000),
        "ConeRatioOpt" => string(round(Int, 100 * cone1.mean / cone1.Fa)),
        "ConeRatioInit" => string(round(Int, 100 * cone0.mean / cone0.Fa)),
        "ConeRatioRec" => ri(100 * coner.mean / coner.Fa),
        "WingLoadingOpt" => r2s(cone1.loading),
        "WingLoadingInit" => r2s(cone0.loading),
        "AppWindOpt" => r2s(cone1.wa),
        "AppWindInit" => r2s(cone0.wa),
        "LineDragCd" => string(ldrag.cdl),
        "LineDragGlideKite" => r2(ldrag.Gkite),
        "LineDragPowerRef" => r2(ldrag.Pref / 1000),
        "LineDragPower" => r2(lb.rep.P / 1000),
        "LineDragEll" => r1(lb.p.l),
        "LineDragDphi" => ri(rad2deg(lb.p.Δφ)),
        "LineDragAccG" => ri(lb.rep.amax / 9.81),
        "SweepMinTension" => r2(Tmin / 1000),
        "ExpPower" => r2(slope(P(o))),
        "ExpTension" => r2(slope(getproperty.(o, :Tmax))),
        "ExpBrake" => r2(slope(b_opt)),
        "ExpPeriod" => r2(slope(getproperty.(o, :period))),
        "CurvMaxRadius" => r1(p_ref.l / c.K_max),
        "GlideRef" => string(round(Int, p_ref.C_L / p_ref.C_D)),
        "PtoIMin" => string(round(Int, pto.I)),
        "PtoIThreshold" => string(round(Int, pto.Iseq)),
        "PtoEps" => f"{pto.ε:.3f}",
        "ArmSweepInertia" => string(round(Int, Ineed)),
        "SweepInertiaMin" => string(floor(Int, Isweep)),
        "ArmSafety" => string(round(Int, ARM_SIZING.SF)),
        "ArmInertia" => string(round(Int, ARM_SIZING.I)),
        "ExtraMass" => string(round(Int, EXTRA_MASS)),
        "GenInertia" => r1(GENERATOR.J),
        "GenRatio" => string(GENERATOR.ratio),
        "GenInertiaArm" => string(round(Int, GENERATOR_INERTIA)),
        "GenTorque" => string(round(Int, GENERATOR.M)),
        "GenSpeed" => string(round(Int, GENERATOR.n)),
        "GlideLow" => string(GLIDE_LOW),
        "PowerOptGlideLow" => r2(glide.P / 1000),
        "PowerGlideLoss" => f"{100 * (1 - glide.P / s1.P):.0f}",
        "PtoKitePowerGlideLow" => r1(pto_estimate(pG).pto * pG.S / 1000),
        "EnergyBoundGlideLow" => string(round(Int, energy_bound(pG) / 1000)),
        "ArmYield" => string(round(Int, ARM_SIZING.σy / 1e6)),
        "ArmDiameter" => string(round(Int, 1000ARM_SIZING.D)),
        "ArmWall" => r1(1000ARM_SIZING.wall),
        "ArmMass" => string(round(Int, ARM_SIZING.m)),
        "FloquetInit" => sciq(fq0.μ),
        "FloquetOpt" => sciq(fq1.μ),
        "CurvArmRadius" => r2(cc.rmin),
        "CurvPointRadius" => r2(cc.rpt),
        "CurvAOne" => r2(cc.A1),
        "CurvATwo" => r2(cc.A2),
        "PtoLEightApprox" => f"{l81_approx(p_start):.3f}",
        "PtoLEightErr" => r1(100 * abs(l81_approx(p_start) / pto.L81 - 1)),
        "DthetaStep" => string(DTHETA_STEP),
        "DthetaMax" => string(round(Int, last(ang))),
        "DthetaFixedLoss" => string(round(Int, 100 * (1 - last(Pfix)))),
        "LinesThird" => r1(lines3),
        "LinesAll" => r1(lines1),
        "DthetaBelow" => below,
        "DthetaLowText" => lowtext,
        "DthetaLowCaption" => lowcaption,
        "PtoFullPower" => r2(s_pto.P / 1000),
        "DthetaOptLoss" => r1(100 * (1 - last(Popt))),
    ]
    return join(
        [
            "% Generated by main.jl (optimization section): numbers quoted in the text.";
            ["\\newcommand{\\$k}{$v}" for (k, v) in macros]
        ],
        "\n",
    )
end

## Plots
## Plot: wind sweep over Θ
"""
Three half-width panels of the wind sweep: average power, line tension (min–max
envelope), and the re-optimized parameters normalized by their maximum over the
wind range. The dotted black curve is the 9 m/s reference held fixed, and a
translucent black band marks that reference wind speed in every panel. The
parameter panel has no legend: the braking coefficient is annotated at the lower
left, where its curve is, and the other three are stacked on the right in their
vertical order at the last wind speed.
"""
function plot_wind_sweep(winds, sweep, i_ref, guides)
    (; syms, no_opt, opt, theta) = sweep
    power_vec = [s.P for s in opt]
    min_tension_vec = [s.Tmin for s in opt]
    max_tension_vec = [s.Tmax for s in opt]
    power0 = [s.P for s in no_opt]
    min_tension0 = [s.Tmin for s in no_opt]
    max_tension0 = [s.Tmax for s in no_opt]
    theta_norm = [maxnormalize(θ) for θ in invert(theta)]
    ref = "Fixed at $(round(Int, WIND_REF)) m/s"
    ref_style = (; ls=:dot, c=:black)

    # Average power
    f1 = plot(;
        ylabel="Power (kW)",
        legend=:topleft,
        xformatter=:plain,
        xlabel="Wind speed (m/s)",
        ylims=(0, 60),
        yticks=0:20:100,
        widen=true,
    )
    plot!(f1, winds, power0 ./ 1000; ref_style...)
    plot!(f1, winds, power_vec ./ 1000; c=1)

    # Line tension, min–max envelope (lower is better for wearing the lines out)
    f2 = plot(;
        ylabel="Line tension (kN)",
        legend=:topleft,
        xformatter=:plain,
        xlabel="Wind speed (m/s)",
        ylims=(0, 40),
        yticks=0:20:100,
        widen=true,
    )
    plot!(f2, winds, [max_tension0 ./ 1000, min_tension0 ./ 1000]; ref_style...)
    plot!(
        f2,
        winds,
        max_tension_vec ./ 1000;
        fillrange=min_tension_vec ./ 1000,
        c=1,
        fillalpha=0.1,
    )
    plot!(f2, winds, min_tension_vec ./ 1000; c=1)

    # Optimized parameters, normalized by their maximum over the wind range
    n = length(syms)
    f3 = plot(;
        yticks=((0, 1), ("0", "max")),
        ylim=(0, 1),
        ylabel="Parameters",
        xformatter=:plain,
        xlabel="Wind speed (m/s)",
        legend=false,
        widen=true,
    )
    # plot!(f3, winds, [[p for _ in winds] for p in invert(theta_norm)[i_ref]]; lw=1.5, ref_style...)
    plot!(f3, winds, theta_norm; c=permutedims(collect(1:n)))

    # the reference wind speed is marked by the same band as the other guide
    # lines; the backend draws series in list order, so moving it in front of
    # the data keeps the band under the curves
    for f in (f1, f2, f3)
        vline!(f, [WIND_REF]; guides.line...)
        pushfirst!(f[1].series_list, pop!(f[1].series_list))
    end

    # annotations instead of a legend: the braking coefficient at the lower
    # left (its curve is the lowest there), then the other three stacked on the
    # right below the curves, in their vertical order at the last wind speed
    names = Dict(
        :l => "Line length",
        :I => "Arm inertia",
        :b => "Arm braking coefficient",
        :Δφ => "Eight half-width",
    )
    ib = findfirst(==(:b), syms)
    annotate!(
        f3,
        first(winds) + 0.25,
        theta_norm[ib][1] - 0.14,
        (names[:b], ANNOTATIONFONTSIZE, :left, PALETTE[ib]),
    )
    y = 0.62
    for i in sortperm([theta_norm[i][end] for i in eachindex(syms)]; rev=true)
        i == ib && continue
        annotate!(
            f3,
            last(winds) - 0.25,
            y,
            (names[syms[i]], ANNOTATIONFONTSIZE, :right, PALETTE[i]),
        )
        y -= 0.10
    end

    # three panels of a third of the text height, half text width; the margins
    # leave room for the axis labels (the theme sets margin = 0)
    fig = plot(
        f1,
        f2,
        f3;
        layout=(3, 1),
        size=plot_size(2, 1),
        leftmargin=10Plots.mm,
        bottommargin=4Plots.mm,
    )
    # the three panels share one x axis: only the bottom panel labels it
    foreach(i -> plot!(fig; subplot=i, xformatter=x -> "", xlabel=""), (1, 2))
    return (; fig, panels=(f1, f2, f3))
end

## Plot: Δθ sensitivity (justifies holding Δθ fixed)
"""
The power, line-tension and kite-acceleration panels of the Δθ sweep, side by side: Δθ in degrees,
2° to 20° in steps of 2°, which includes the nominal angle. The power is
normalized by its value at the nominal with Θ fixed, so the two conditions meet
at 1 there and the gap between them is what holding Θ costs. Θ held at the
optimum is drawn as black points, Θ re-optimized at each angle as a black line
with triangles (no legend: see the caption);
the tension panel draws both min–max envelopes, the fixed one as points and the
re-optimized one filled. A `guides.line` band marks the nominal angle.
"""
function plot_dtheta(dtheta, dopt, guides, mark)
    ang = [d.Δθ for d in dtheta]
    i0 = argmin(abs.(ang .- mark))
    style = (; c=:black)

    Pn = [d.P for d in dtheta] ./ dtheta[i0].P
    Pn_opt = [d.P for d in dopt] ./ dtheta[i0].P
    Tmin0 = [d.Tmin / 1000 for d in dtheta]
    Tmax0 = [d.Tmax / 1000 for d in dtheta]
    Tmin1 = [d.Tmin / 1000 for d in dopt]
    Tmax1 = [d.Tmax / 1000 for d in dopt]

    # power relative to its value at the nominal Δθ with Θ fixed, so the nominal
    # sits at 1 on both curves and the axis runs from 0 to the peak
    # no legend: GR draws legend markers at 0.8 × the legend font size, whatever
    # `markersize`, so with `thickness_scaling` they dwarf the data; the caption
    # gives the encoding instead
    f1 = plot(
        ang,
        Pn;
        style...,
        seriestype=:scatter,
        ms=4,
        label="",
        ylabel="P / P*",
        xlabel="Δθ (deg)",
        ylims=(0, 1.03max(1, maximum(filter(isfinite, Pn_opt); init=1))),
        yticks=([0, 0.5, 1], ["0", "0.5", "1"]),
        legend=false,
    )
    # markers: a converged angle between two failed ones (NaN) still shows
    plot!(f1, ang, Pn_opt; style..., markershape=:utriangle, ms=4, label="")

    f2 = plot(
        ang,
        Tmax0;
        style...,
        seriestype=:scatter,
        ms=4,
        label="",
        ylabel="Line tension (kN)",
        xlabel="Δθ (deg)",
    )
    scatter!(f2, ang, Tmin0; style..., ms=4, label="")
    plot!(f2, ang, Tmax1; style..., label="", fillrange=Tmin1, fillalpha=0.1)
    plot!(f2, ang, Tmin1; style..., label="")

    f3 = plot(
        ang,
        [d.amax / 1000 for d in dtheta];
        style...,
        seriestype=:scatter,
        ms=4,
        label="",
        ylabel="Max acceleration (km/s²)",
        xlabel="Δθ (deg)",
        ylims=(0, Inf),
    )
    plot!(
        f3,
        ang,
        [d.amax / 1000 for d in dopt];
        style...,
        markershape=:utriangle,
        ms=4,
        label="",
    )

    foreach(f -> vline!(f, [mark]; guides.line...), (f1, f2, f3))
    foreach(f -> plot!(f; xticks=2:6:20, xlim=extrema(ang)), (f1, f2, f3))
    # the backend draws the series in list order, so moving the band in front of
    # the data keeps it under the curves
    for f in (f1, f2, f3)
        pushfirst!(f[1].series_list, pop!(f[1].series_list))
    end

    # the margins are per panel (the theme sets margin = 0)
    plot!(f1; leftmargin=14Plots.mm, bottommargin=10Plots.mm)
    plot!(f2; leftmargin=8Plots.mm, bottommargin=10Plots.mm)
    plot!(f3; leftmargin=8Plots.mm, bottommargin=10Plots.mm)
    return plot(f1, f2, f3; layout=(1, 3), size=plot_size(1, 2))
end

## Plot: objective landscape around the Θ optimum
"""
Plot a normalized landscape from `landscape`: one row of four panels, one per
parameter, with a single `P / P*` label on the left. Each panel is drawn in the
color of its parameter in the wind-sweep parameter panel. The x axis is the
parameter in its own units, spanning ±`window` around the optimum, whose value
is the middle tick (`-10%`, value, `+10%`). The y axis is the same in every
panel, `(guides.ymin, 1)`, labeled on the leftmost panel only, with ticks at
`guides.ymin` and 1 (the power curve of a parameter that loses more than 10 % is
clipped at the floor). The cost function (still normalized by its optimum) is a
line, solid inside the box constraint and dotted outside it, the crossing
interpolated linearly between the two samples that bracket the bound. Each box
constraint is a black double vertical line, always drawn (clipped when it falls
outside the window) and on top of the line. A `guides.line` band marks the
optimum vertically and a `guides.floor` line the power floor horizontally; both
are drawn under the data.
"""
function plot_landscape(land, guides)
    (; xs, syms, ys, window, box, center) = land
    lo, hi = 1 - window, 1 + window

    # the margins are per panel (the theme sets margin = 0) and leave room for
    # the tick labels, which sit outside the axis in every panel
    panels = [
        begin
            x0 = TEX[syms[i]][3](center[i])  # the optimum, in display units
            ticks = (
                [x0 * lo, x0, x0 * hi],
                [f"-{100window:.0f}%", f"{x0:.2f}", f"+{100window:.0f}%"],
            )
            plt = plot(;
                xlims=(x0 * lo, x0 * hi),
                ylims=(guides.ymin, 1),
                xticks=ticks,
                title="$(LABELS[sym])",
                ylabel=(i == 1 ? "P / P*" : ""),
                # only the leftmost panel labels its two ticks
                yticks=(
                    if i == 1
                        ([guides.ymin, 1], [plain_tick(guides.ymin), "1"])
                    else
                        ([guides.ymin, 1], ["", ""])
                    end
                ),
                leftmargin=(i == 1 ? 18 : 3)Plots.mm,
                rightmargin=4Plots.mm,
                bottommargin=5Plots.mm,
                topmargin=2.5Plots.mm,
            )
            # value of the sampled curve at a factor x, linearly interpolated
            function interp(x)
                k = clamp(searchsortedlast(xs, x), 1, length(xs) - 1)
                return ys[i][k] +
                       (x - xs[k]) / (xs[k + 1] - xs[k]) * (ys[i][k + 1] - ys[i][k])
            end
            # factors from a to b, with the ends inserted (they need not be samples)
            piece(a, b) = vcat(a, xs[(a .< xs) .& (xs .< b)], b)
            xa, xb = max(box[i][1], lo), min(box[i][2], hi)  # box ∩ window
            xa < xb &&
                plot!(plt, x0 .* piece(xa, xb), interp.(piece(xa, xb)); c=i, ls=:solid)
            for (a, b) in ((lo, min(xa, hi)), (max(xb, lo), hi))
                a < b && plot!(plt, x0 .* piece(a, b), interp.(piece(a, b)); c=i, ls=:dot)
            end
            for edge in box[i], k in (-1, 1)  # box constraint: double line, on top
                vline!(plt, [x0 * (edge + k * window / 40)]; c=:black, lw=1.2)
            end
            # every panel draws the shared floor and the optimum line
            hline!([guides.ymin]; guides.floor...)
            vline!([x0]; guides.line...)
            # the backend draws the series in list order, so move the two guide
            # lines in front of the data to keep them underneath it
            series = plt[1].series_list
            pushfirst!(series, pop!(series), pop!(series))
            plt
        end for (i, sym) in enumerate(syms)
    ]

    return plot(
        panels...;
        layout=(1, length(syms)),
        size=plot_size(1 / 2, 2),
        framestyle=:grid,
        grid=false,
    )
end

function run_optimization(; fast::Bool=false)
    my_defaults()
    # fast: tiny iteration limits and grids, only to test the workflow (results are not the paper's)
    it_ref, it_sweep, it_dtheta =
        fast ? (40, 25, 25) : (MAX_ITER, SWEEP_MAX_ITER, DTHETA_MAX_ITER)
    files = String[]

    #region opt_setup
    p_start = PMP.build_para(; w0=WIND_REF)
    p_start.b = PMP.optimal_torque_slope(p_start; tol=1e-9, rtol=1e-9, maxiter=50)  # b = I ω
    lower = [first(L_BOUNDS), first(I_BOUNDS), first(B_BOUNDS), first(DPHI_BOUNDS)]
    upper = [last(L_BOUNDS), last(I_BOUNDS), last(B_BOUNDS), last(DPHI_BOUNDS)]

    @info "opt: reference at $(WIND_REF) m/s over Θ = ($(join(SYMS, ", ")))"
    opt_ref = opt_step(p_start, SYMS, lower, upper; iters=it_ref, strict=!fast)
    p_ref = opt_ref.p  # the Θ optimum at the reference wind speed
    # the power of the solver's orbit must be that of the cycle recomputed from p_ref
    # (settling + Newton), which every table and figure uses
    let Pc = cycle_report(p_ref).P, gap = abs(opt_ref.P - Pc) / abs(Pc)
        msg = "optimum: solver power $(opt_ref.P) vs recomputed cycle $Pc (rel. gap $gap)"
        gap < 1e-3 || (fast ? @warn(msg) : error(msg))
    end
    #endregion

    #region opt_wind_sweep
    winds = range(5, 15; length=fast ? 3 : 11)
    i_ref = findfirst(x -> x >= WIND_REF, winds)
    @info "opt: wind sweep, $(length(winds)) speeds from $(first(winds)) to $(last(winds)) m/s"
    sweep = wind_sweep(
        SYMS, p_ref, winds, lower, upper, i_ref; iters=it_sweep, strict=!fast
    )
    #endregion

    #region opt_dtheta
    dtheta_angles = collect(range(DTHETA_RANGE...; length=fast ? 3 : 10))
    @info "opt: Δθ sweep with Θ fixed, $(length(dtheta_angles)) angles"
    dtheta = dtheta_study(p_ref, dtheta_angles)

    dsweep = dtheta_opt_sweep(
        p_ref,
        SYMS,
        dtheta_angles,
        lower,
        upper;
        nominal=rad2deg(p_ref.Δθ),
        iters=it_dtheta,
        step=fast ? 3.0 : DTHETA_STEP,
    )
    dtheta_opt, dtheta_lost = dsweep.stats, dsweep.lost_below
    #endregion

    #region opt_landscape
    LANDSCAPE = landscape(p_ref, SYMS; lower, upper, npoints=fast ? 5 : 21)
    #endregion
    @info "opt: reference with the glide ratio $(GLIDE_LOW)"
    glide = glide_study(p_ref, lower, upper; iters=it_dtheta)
    @info "opt: multi-start of the reference optimization"
    ms = multistart(
        p_ref, lower, upper; iters=it_ref, starts=fast ? MULTISTARTS[1:2] : MULTISTARTS
    )
    @info "opt: power against the half-width of the eight"
    dphi = dphi_study(p_ref, p_start, lower, upper; iters=it_ref)
    @info "opt: sensitivity to the drag of the lines"
    ldrag = line_drag_study(p_ref, p_start, lower, upper; iters=it_ref)

    #region opt_tables
    ## Tables
    table_descr, table_opt = latex_tables(p_start, p_ref, lower, upper)
    push!(files, write_table("table2", table_descr), write_table("table3", table_opt))
    push!(files, write_table("table6", pto_table(p_start)))
    push!(files, write_table("table7", dphi_table(dphi, p_ref, p_start)))
    push!(
        files,
        write_table(
            "numbers_optimization",
            numbers_tex(;
                p_start,
                p_ref,
                opt_iter=opt_ref.iter,
                winds,
                sweep,
                dtheta,
                dtheta_opt,
                dtheta_lost,
                ms,
                land=LANDSCAPE,
                glide,
                dphi,
                ldrag,
            ),
        ),
    )
    #endregion

    ## Figures
    my_defaults()
    #region fig_wind_sweep
    (; fig, panels) = plot_wind_sweep(winds, sweep, i_ref, GUIDES)
    for (f, panel) in zip(panels, ("power", "tension", "params"))
        plot!(f; size=plot_size(4 / 3, 2), leftmargin=10Plots.mm, bottommargin=6Plots.mm)  # full text width
        append!(files, save_figure(f, "optimization_wind_sweep_$(panel)"))
    end
    #endregion

    my_defaults()
    #region fig_dtheta
    fig_dtheta = plot_dtheta(dtheta, dtheta_opt, GUIDES, rad2deg(p_ref.Δθ))
    append!(files, save_figure(fig_dtheta, "optimization_dtheta"))
    #endregion

    my_defaults()
    append!(files, save_figure(plot_pto_inertia(p_start), "pto_inertia"))

    my_defaults()
    #region fig_landscape
    fig_land = plot_landscape(LANDSCAPE, GUIDES)
    append!(files, save_figure(fig_land, "optimization_landscape"))
    #endregion

    my_defaults()
    #region fig_timeseries
    sols = map((p_start, p_ref)) do p
        return LC.compute_limit_cycle(
            PMP.build_vbpara(p); sense=SENSE, tol=TOL, save_everystep=true
        )
    end
    # initial guess (I = 1300, b = Iω; not the PTO optimum of section C) and the same
    # system optimized for average power
    fig_ts = plot_time_series_grid(sols; titles=("Initial guess", "Dynamic optimum"))
    append!(files, save_figure(fig_ts, "optimization_timeseries_all"))
    #endregion
    check_claims("optimization"; fast)
    return files
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_optimization()
end
