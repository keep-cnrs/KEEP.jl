# Compare PTO approach to other methods that do not involve numerical integration. Some involve quadrature, others don't.

#=
Compare power of nominal parameters, PTO, 07_limit_cycle_optimization.jl
Compare all quantities in Optimization.pto_optim against their actual values from a run with an arm length
 - of 0 meter (or 1e-3 if division by arm length)
 - of default length (2 m) using a fixed point algorithm: compute limit cycle -> get period -> compute b -> start again (do it 5 times)
to see where the no-dynamics pto diverges from simulation.

The `a -> 0` run isolates the kite dynamics (no back-reaction of the arm on the lines).
There, C ∝ a and Ic ∝ C, so its measured C, Ic and P are rescaled to the nominal
arm length a = 2 m before being compared with `pto_optim(build_para())`.

Finally (§4): three no-integration models with arm feedback, in order of fidelity:
  - closed form: small-Δφ expansion of the lever arm, no quadrature or fitted constants;
  - explicit: algebraic one-way kite orbit + linear arm response, plus one explicit
    feedback pass;
  - implicit: self-consistent harmonic balance (5 algebraic equations) on `PM4.dynamics`.
=#

using Test
using StaticArrays: SA, @SMatrix
using LinearAlgebra: norm
using Printf: @sprintf
using NonlinearSolve: NonlinearProblem, solve

import KEEP.PointMass4 as PM4
using KEEP.PointMassPara: build_para, build_vbpara, lmt
using KEEP.LimitCycle: compute_limit_cycle, endpoint_residuals
using KEEP.TorqueFunction: reset_torque_function!, set_torque_function!, LINEAR_TORQUE, torque_function
using KEEP.Optimization: pto_optim

reset_torque_function!()
set_torque_function!(LINEAR_TORQUE)

const TOL = 1e-9
const N_SAMPLES = 2001
const A_NOM = 2.0      # default arm length (m)
const A_ZERO = 1e-3    # a = 0 is forbidden: lmt(p) divides by p.a

p0 = build_para()
d = pto_optim(p0)

"Integrate one period of the attracting limit cycle with dτ > 0 for `p` (physical units)."
cycle(p; tol=TOL) = compute_limit_cycle(build_vbpara(p); sense=(+), tol=tol, save_everystep=true)

"Power (W) delivered over one period, from the accumulated-work state W."
cycle_power(lc) = lc.u[end][5] / lc.t[end]

"""
    measure(lc, vbp; N=N_SAMPLES)

Physical values of the quantities returned by `Optimization.pto_optim`, measured on
a simulated limit cycle `lc` with parameters `vbp`.

`C` is the amplitude of the torque of the lines on the arm (`aλ Fℓ`), `Vk` the mean
kite speed, `r` the mean tether length, `L_8` the effective length of the eight
(`2π Vk / (ω r)`), and `L8_geom` the exact geometric length of the prescribed eight
on the unit sphere. `Ic`, `ε` and `active` are the pto_optim formulas applied to the
measured `C` and `ω`.
"""
function measure(lc, vbp; N=N_SAMPLES)
    t = range(lc.t[1], lc.t[end], length=N)
    us = lc.(t)
    T = lc.t[end]
    ω = 2π / T
    P = cycle_power(lc)
    L, M, Tchar = lmt(vbp)
    I = vbp.I * M * L^2
    b = vbp.b * M * L^2 / Tchar

    dt = step(t)
    w = fill(dt, N)
    w[1] = w[end] = dt / 2  # trapezoidal rule over the closed cycle
    C = Fmax = Vk = r = L8_geom = P_quad = 0.0
    for (i, u) in enumerate(us)
        k = PM4._kinematics(u[1], u[2], vbp)
        Fl = PM4.compute_line_tension(u, vbp)
        aλ = k.A * (k.R / k.ELL) * sin(k.θ) * sin(k.φ - k.α)
        C = max(C, abs(aλ * Fl))
        Fmax = max(Fmax, Fl)

        Rdot = k.R_α * u[3] + k.R_τ * u[4]
        D_OK = @SMatrix [k.rhat[1] k.R*k.rhatp[1]
                         k.rhat[2] k.R*k.rhatp[2]
                         k.rhat[3] k.R*k.rhatp[3]]
        Vk += w[i] * norm(D_OK * SA[Rdot, u[4]]) / T
        r += w[i] * k.R / T
        L8_geom += w[i] * sqrt(k.θp^2 + sin(k.θ)^2 * k.φp^2) * u[4]
        P_quad += w[i] * u[3] * torque_function(u[3] * Tchar, vbp) * M * L^2 * Tchar^-2 / T
    end

    Ic = sqrt(2) * C / (π * ω^2)
    return (; I, b, P, P_quad, C, ω, Vk, r, L_8=2π * Vk / (ω * r), L8_geom,
        Ic, ε=I / Ic, active=I <= Ic,
        Ts_eff=C / (p0.S * vbp.a * sin(p0.θ0)), Fmax=Fmax, αmax=maximum(abs, first.(lc.u)))
end

"PTO optimality rule of `Optimization.pto_optim` applied to a measured `(ω, C)`."
function pto_braking(ω, C, I)
    Ic = sqrt(2) * C / (π * ω^2)
    active = I <= Ic
    return (; b=active ? ω * sqrt(2Ic^2 - I^2) : I * ω, Ic, ε=I / Ic, active)
end

function print_table(title, rows)
    println("\n", title)
    for row in rows
        println("  ", join(rpad.(row, 18)))
    end
end

function print_comparison(title, design, sim)
    rows = [["quantity", "pto_optim", "simulation", "rel. diff"]]
    for k in (:I, :b, :P, :C, :ω, :Vk, :L_8, :Ic, :ε)
        a, b = getproperty(design, k), getproperty(sim, k)
        push!(rows, [string(k), @sprintf("%.4g", a), @sprintf("%.4g", b),
                     @sprintf("%+.1f%%", 100 * (b - a) / a)])
    end
    push!(rows, ["active", string(design.active), string(sim.active), ""])
    print_table(title, rows)
end

## 1. Power of the three designs

# Optimum of `07_limit_cycle_optimization.jl` (syms = [:l, :I, :b], tol = 1e-6),
# quoted so this file does not re-run Ipopt.
p_07 = build_para(l=47.44981635552437, I=3541.2576001327293, b=3862.557112458963)
p_pto = build_para(I=d.I, b=d.b)

lc_nom, lc_pto, lc_07 = cycle(p0), cycle(p_pto), cycle(p_07)
P_nom, P_pto, P_07 = cycle_power(lc_nom), cycle_power(lc_pto), cycle_power(lc_07)

@testset "power: nominal, PTO, 07 optimum" begin
    print_table("Average power from limit-cycle simulation (W)", [
        ["design", "I (kg m²)", "b (N m s)", "P (W)"],
        ["nominal", @sprintf("%.4g", p0.I), @sprintf("%.4g", p0.b), @sprintf("%.4g", P_nom)],
        ["pto_optim", @sprintf("%.4g", p_pto.I), @sprintf("%.4g", p_pto.b), @sprintf("%.4g", P_pto)],
        ["07 optimum", @sprintf("%.4g", p_07.I), @sprintf("%.4g", p_07.b), @sprintf("%.4g", P_07)],
        ["PTO estimate", @sprintf("%.4g", d.I), @sprintf("%.4g", d.b), @sprintf("%.4g", d.P)],
    ])
    for lc in (lc_nom, lc_pto, lc_07)
        @test maximum(abs, endpoint_residuals(lc)) < 10TOL
        @test isapprox(cycle_power(lc), measure(lc, lc.prob.p).P_quad; rtol=1e-4)
    end
    @test P_07 > P_nom > P_pto                 # PTO design loses power to nominal
    @test d.P > 5P_pto                         # the one-way estimate overestimates power by > 5x
    @test isapprox(P_07, 10213.6555; rtol=1e-3)  # reference value from 07_limit_cycle_optimization.jl
end

## 2. Arm length -> 0: kite dynamics without the arm

# In the a -> 0 limit, C ∝ a, Ic ∝ C and P ∝ a² (linear arm dynamics driven by C),
# so rescale the measured quantities to a = A_NOM for comparison with pto_optim(p0).
function rescale_to_nom(m, a)
    k = A_NOM / a
    Ic = m.Ic * k
    return merge(m, (; C=m.C * k, Ic, P=m.P * k^2, ε=m.I / Ic, active=m.I <= Ic))
end

@testset "a -> 0: no-dynamics PTO vs simulation" begin
    p_zero = build_para(a=A_ZERO, I=d.I, b=d.b)
    lc_zero = cycle(p_zero)
    m_zero = measure(lc_zero, build_vbpara(p_zero))
    m_zero_scaled = rescale_to_nom(m_zero, A_ZERO)
    print_comparison("a = 1e-3 m (rescaled to a = 2 m) vs pto_optim(p0)", d, m_zero_scaled)
    println(@sprintf("  kite: Vk = %.4g m/s (est %.4g), ω = %.4g rad/s (est %.4g), L8 = %.5g (est %.5g, exact %.5g)",
        m_zero.Vk, d.Vk, m_zero.ω, d.ω, m_zero.L8_geom, d.L_8, m_zero.L8_geom))
    println(@sprintf("  wing loading: Ts_eff = %.4g N/m², max(Fℓ)/S = %.4g N/m² (pto assumes %.4g)",
        m_zero.Ts_eff, m_zero.Fmax / p0.S, 1000.0))

    # The kite follows the prescribed eight: L8 from speed/period equals its geometric length.
    @test isapprox(m_zero.L_8, m_zero.L8_geom; rtol=1e-3)
    @test isapprox(m_zero.L8_geom, 3.377385; rtol=1e-3)  # integral of L_8, vs 3.3631 expansion
    # The pto estimate's ω error comes from Vk (+19%), not from L_8 (-0.4%).
    @test isapprox(d.Vk / m_zero.Vk, d.ω / m_zero.ω; rtol=1e-2)
    @test 0.15 < (d.ω - m_zero.ω) / m_zero.ω < 0.25

    # a = 1e-4 confirms that a = 1e-3 is in the a -> 0 regime.
    p_small = build_para(a=1e-4, I=d.I, b=d.b)
    m_small = rescale_to_nom(measure(cycle(p_small), build_vbpara(p_small)), 1e-4)
    @test isapprox(m_small.ω, m_zero.ω; rtol=1e-3)
    @test isapprox(m_small.C, m_zero_scaled.C; rtol=2e-3)
    @test isapprox(m_small.P, m_zero_scaled.P; rtol=5e-3)
    @test isapprox(m_small.Ic, m_zero_scaled.Ic; rtol=2e-3)
end

## 3. Default arm length (2 m): fixed point on the period -> b

# Recompute the limit cycle from the measured ω and C using pto_optim's optimality rule
# (`b = ω √(2 Ic² - I²)` or `b = I ω`), five times, to see where it settles.
function pto_fixed_point(p, design; n=5)
    b = design.b
    history = []
    for _ in 1:n
        pi = build_para(I=design.I, b=b)
        lc = cycle(pi)
        m = measure(lc, build_vbpara(pi))
        b_new = pto_braking(m.ω, m.C, design.I).b
        push!(history, (; b, b_new, m...))
        b = b_new
    end
    p_fixed = build_para(I=design.I, b=b)
    lc_fixed = cycle(p_fixed)
    return history, p_fixed, lc_fixed, cycle_power(lc_fixed)
end

history, p_fixed, lc_fixed, P_fixed = pto_fixed_point(p0, d)
m_fixed = last(history)
m_next = measure(lc_fixed, build_vbpara(p_fixed))

@testset "a = 2 m: fixed point on b(ω)" begin
    @test isapprox(pto_braking(d.ω, d.C, d.I).b, d.b; rtol=1e-12)  # reproduces pto_optim

    rows = [["iter", "b", "ω", "P", "C", "Ic", "ε", "b_new"]]
    for (it, h) in enumerate(history)
        push!(rows, [string(it), @sprintf("%.4g", h.b), @sprintf("%.4g", h.ω),
                     @sprintf("%.4g", h.P), @sprintf("%.4g", h.C),
                     @sprintf("%.4g", h.Ic), @sprintf("%.3g", h.ε),
                     @sprintf("%.4g", h.b_new)])
    end
    print_table("Fixed point: limit cycle -> (ω, C) -> b, starting from pto_optim", rows)

    print_comparison("a = 2 m fixed point vs pto_optim(p0)", d, m_fixed)
    println(@sprintf("  fixed-point residual |b_new - b| / b = %.2e; αmax = %.3g rad",
        abs(m_fixed.b_new - m_fixed.b) / m_fixed.b, m_fixed.αmax))

    last_b = m_fixed.b_new
    @test isapprox(pto_braking(m_next.ω, m_next.C, d.I).b, last_b; rtol=1e-2)  # genuine fixed point
    @test abs(last_b - history[end-1].b_new) / last_b < 1e-2  # settled in 5 iterations
    @test isapprox(m_fixed.L_8, m_fixed.L8_geom; rtol=1e-3)
    @test P_fixed < d.P / 10  # even at the fixed point, pto_optim overestimates power by > 10x
end

#=
# A no-integration proxy with arm feedback: derivation

## 1. Why this should improve on `Optimization.pto_optim`

`pto_optim` is Alain Nême's **one-way coupled** estimate: the kite is assumed to fly
the prescribed eight on the sphere at constant speed

    Vk = w0 (r cos θ0 / z0)^(1/n_wind) sqrt((1 + G²) sin²θ0 - 1),   G = C_L / C_D,
    ω  = 2π Vk / (r L_8),      C = Ts S a sin θ0,   Ts = 1000 N/m²,

and the arm is driven by `I α̈ = C cos(ωt) - b α̇` with `|α| ≤ π/2`. The kite's
trajectory does not depend on the arm angle `α` at all. Sections 2–3 quantify the
consequences for the default parameters (`I = 113 kg m²`, `b = 3208 N m s/rad`):

 * already in the `a → 0` limit (arm decoupled from the lines), the kite's actual mean
   speed is `49.9 m/s` instead of `Vk = 59.2 m/s` (+19 %) and `ω = 2.994 rad/s` instead
   of `3.569 rad/s` (+16 %), while the geometric length `L_8` is accurate to 0.4 %;
   the effective torque amplitude corresponds to `Ts_eff = 831 N/m²`, not `1000 N/m²`.
   Even without arm feedback, `pto_optim` therefore overestimates power by ~2.1×.
 * at `a = 2 m`, the arm swings by `|α| ≈ 0.75 rad`. That swing rotates the tether
   direction `l̂`, hence the kite's apparent wind, speed and line tension, and it
   changes the lever arm `aλ` of the tension about O. The limit cycle closes at
   `ω = 2.523 rad/s`, `P = 5.79 kW` — versus `50.4 kW` predicted by `pto_optim`
   (a factor 8.7). Iterating the PTO optimality condition on the simulated period
   drives `b` from `3208` down to `454` and `P` to `1.45 kW` (a factor 35).

The closed-form arm solution is fine; the error comes from the missing arm → kite
feedback and the uniform-speed assumption. A no-integration proxy needs `α` and the
kite's phase speed `τ̇` to determine each other.

## 2. Why harmonic balance on the algebraic right-hand side

`PM4.dynamics(u, vbp)` is an **algebraic** function of `u = (α, τ, α̇, τ̇, W)`: it
returns `(α̇, τ̇, α̈, τ̈, P_inst)`. It computes `(α̈, τ̈, Fℓ)` by solving a 3×3 linear
system (kite Newton law projected on the tangent plane of the cone + arm balance
`I α̈ = aλ Fℓ - b α̇`) and takes no derivatives of `u` as input. You can evaluate the
exact force balance at any state without stepping in time.

A periodic orbit of `u̇ = F(u)` then reduces to a low-order Fourier series in `τ` and
a small nonlinear system of algebraic Galerkin (harmonic-balance) equations:
project `F(u(τ)) - u̇_req(τ)` onto the retained harmonics and solve for the
coefficients. No shooting, no Poincaré map, no long-time integration, and both
feedback pathways (α → kite trajectory → line torque → α) stay in play.

The full model has the reflection symmetry
    S(α, τ, α̇, τ̇) = (-α, τ + π, -α̇, τ̇),
so on the symmetric limit cycle `α` and `α̇` have only **odd** harmonics in `τ`, while
`τ̇` has only **even** harmonics (confirmed by Fourier analysis of the simulated cycles:
`α` at k = 1, 3, 5, …; `τ̇` at k = 0, 2, 4, …). This fixes the parity of the ansatz.

We build three proxies in order of increasing fidelity:
  1. a closed-form model (no quadrature, no simulation-derived constant), extending
     `pto_optim` with an analytic lever-arm feedback;
  2. an explicit one-pass approximation on a τ-grid, showing that the feedback is
     too strong for a single linearized pass;
  3. an implicit, self-consistent harmonic-balance system (5 algebraic equations).

## 3. Geometry and notation

Let `a` be the arm length, `l` the tether length, `I` the arm inertia and `b` the linear
generator braking coefficient (`LINEAR_TORQUE`, torque `b α̇`, instantaneous power
`b α̇²`). The kite flies on the prescribed eight on the unit sphere,

    θ(τ) = θ0 + Δθ sin 2τ,   φ(τ) = φ0 + Δφ sin τ,
    r̂(τ) = (sin θ cos φ, sin θ sin φ, cos θ).

The arm tip is `A = a α̂(α)` with `α̂ = (cos α, sin α, 0)` and the kite position is
`K = R r̂(τ)`, where `R(α, τ)` solves the loop closure `|K - A| = l`:

    R = a cos γ + sqrt(l² - a² sin² γ),   cos γ = α̂(α) · r̂(τ).

The tether unit vector is `l̂ = (K - A) / l`, the line tension is `Fℓ`, and the torque
of the lines about O is

    T = aλ(α, τ) Fℓ,   aλ = (a R / l) sin θ sin(φ - α)   [lever arm of the lines].

The arm balance is `I α̈ = T - b α̇`, and the average generated power is `P = ⟨b α̇²⟩_t`.

## 4. Fully closed-form proxy (no quadrature, no simulation constants)

Like `pto_optim`, this model uses "explicit computations only". Keep its assumptions
(`T = T_max = Ts S`, `r ≈ l`, `sin θ ≈ sin θ0`, `ω = d.ω`, `C₀ = d.C = Ts S a sin θ0`),
but replace the constant-amplitude torque `C₀ cos(ωt)` by the geometric lever arm
of the tether with the arm swinging:

    T(τ) = C₀ sin(φ(τ) - α(τ)),   φ(τ) = Δφ sin τ,   α(τ) = a₁ sin τ + a₂ cos τ.

Write `z = Δφ` and expand to the same low order as `pto_optim`'s `L_8` expansion:

    sin(z sin τ) = (z - z³/8) sin τ + (z³/24) sin 3τ + O(z⁵),
    cos(z sin τ) = (1 - z²/4) + (z²/4) cos 2τ + O(z⁴).

Using `sin(z sin τ - α) ≈ sin(z sin τ) - α cos(z sin τ)` and
`cos 2τ sin τ = (sin 3τ - sin τ)/2`, `cos 2τ cos τ = (cos 3τ + cos τ)/2`, the first
harmonic of the line torque is `T₁ = (T_s, T_c)` with

    T_s = C₀ [β - γ a₁],   T_c = -C₀ δ a₂,
    β = z - z³/8,   γ = 1 - 3z²/8,   δ = 1 - z²/8.

Closing with the arm transfer `L(ω) a = T₁` (derived below in §5) gives a 2×2
closed-form linear system:

    κ = (I ω² - C₀ δ) / (b ω),   a₂ = C₀ β / [(C₀ γ - I ω²) κ - b ω],   a₁ = κ a₂,
    A = √(a₁² + a₂²),   ψ = atan(a₂, a₁),   P = (b ω² / 2)(a₁² + a₂²).

No quadrature, grid, root solve or simulation-derived constant: only `p` and
`pto_optim(p)`. The lever arm reduces the torque and power relative to `pto_optim`
(50.4 kW → 25.5 / 16.1 / 4.39 kW on the three designs), but `ω` is still
`pto_optim`'s (3.569 rad/s), so the kite-speed error carries over.

## 5. Explicit proxy (uniform kite phase speed, with quadrature)

Take the arm swing and the kite phase speed as

    α(τ) = a₁ sin τ + a₂ cos τ = A sin(τ + ψ),   a₁ = A cos ψ,  a₂ = A sin ψ,
    τ̇ = ω   (constant),

so that `α̇ = ω (a₁ cos τ - a₂ sin τ)` and `α̈ = -ω² α`. Evaluate the exact RHS on the
uniform phase grid `τ_j = 2π j / N` at `u_j = (α_j, τ_j, α̇_j, ω, 0)` and define

    T₁ = (T_s, T_c) = (2/N) Σ_j T(τ_j) (sin τ_j, cos τ_j)   [first harmonic of the line torque],
    r̄(ω, a) = (1/N) Σ_j F₄(u_j)                            [mean phase acceleration τ̈].

For a periodic orbit, `⟨τ̈⟩_t = 0`; with uniform `τ̇ = ω` the time and phase averages
coincide, so the period condition is `r̄(ω, a) = 0`. Starting from `ω = d.ω` and `a = 0`,
one explicit Newton step gives the kite's frequency with the arm frozen:

    ω₀ = ω - r̄(ω, 0) / ∂_ω r̄(ω, 0)     (∂_ω by one finite difference of the algebraic RHS).

Substituting the ansatz into `I α̈ + b α̇ = T_s sin τ + T_c cos τ` gives the linear
arm transfer relation

    L(ω) a = T₁,    L(ω) = [ -I ω²   -b ω ;  b ω   -I ω² ],   det L = (I ω²)² + (b ω)²,
    a = L(ω)⁻¹ T₁,   P = ⟨b α̇²⟩ = (b ω² / 2) (a₁² + a₂²).

That takes three algebraic RHS evaluations. One explicit feedback pass then solves
`r̄(ω, a₀) = 0` for `ω₁`, recomputes `T₁(ω₁, a₀)` and sets `a₁ = L(ω₁)⁻¹ T₁`. It
overshoots: `∂T₁/∂a` is large at `a = 0` because `sin(φ - α)` changes quickly with
`α`, so one linearized pass can't capture the feedback.

## 6. Implicit proxy: self-consistent harmonic balance (with quadrature)

§5 assumes `τ̇ = ω` constant, but on the simulated cycles `τ̇` varies by more than a
factor 2 (1.89–5.22 rad/s for the PTO design). For a non-uniform orbit the fundamental
frequency is the **harmonic mean** of `τ̇`,

    T = ∫₀ᵀ dt = ∫₀^{2π} dτ / τ̇(τ),   ω := 2π / T = 2π / ∫₀^{2π} dτ / τ̇(τ),

not its arithmetic mean over `τ`. We therefore parametrize the orbit as

    α(τ) = A sin(τ + ψ),
    τ̇(τ) = ω / g(τ),   g(τ) = 1 + c₂ sin(2τ + φ₂),   ⟨g⟩_τ = 1,

with `⟨f⟩_τ = (1/N) Σ_{j=0}^{N-1} f(τ_j)`. Because `⟨g⟩_τ = 1`, the period is
`T = ∫₀^{2π} g dτ / ω = 2π / ω`, so `ω` is the fundamental frequency by construction,
and `c₂, φ₂` describe the second-harmonic speed variation along the eight.

Chain rule along the orbit (`d/dt = τ̇ d/dτ`, subscript `τ` = derivative w.r.t. `τ`):

    α_τ  = A cos(τ + ψ),          α_ττ = -A sin(τ + ψ),
    g_τ  = 2 c₂ cos(2τ + φ₂),     τ̇_τ = -ω g_τ / g²,
    α̇    = τ̇ α_τ,
    α̈_req = d/dt (τ̇ α_τ) = τ̇ (τ̇_τ α_τ + τ̇ α_ττ),
    τ̈_req = d/dt (τ̇)     = τ̇ τ̇_τ.

Evaluating the exact RHS at `u(τ) = (α, τ, α̇, τ̇, 0)` defines two residual functions

    r_α(τ) = F₃(u(τ)) - α̈_req(τ),    r_τ(τ) = F₄(u(τ)) - τ̈_req(τ),

which vanish pointwise for the exact periodic orbit (higher harmonics of α and τ̇
would be needed for that). Projecting onto the retained harmonics (Galerkin
conditions, `N = 256` uniform phase points) gives five algebraic equations:

    ⟨r_α sin τ⟩ = 0,  ⟨r_α cos τ⟩ = 0                       (arm equation, k = 1),
    ⟨r_τ⟩ = 0,        ⟨r_τ sin 2τ⟩ = 0,  ⟨r_τ cos 2τ⟩ = 0    (kite phase equation, k = 0, 2).

The mean equation is the exact zero-mean condition of the periodic orbit:
    `0 = ⟨τ̈⟩_t = ⟨g r_τ⟩_τ = ⟨r_τ⟩_τ + c₂[cos φ₂ ⟨r_τ sin 2τ⟩_τ + sin φ₂ ⟨r_τ cos 2τ⟩_τ]`,
which vanishes because all three projected equations hold. The other two are the
lowest-order even-harmonic balance of the kite phase equation.

Newton with a ForwardDiff Jacobian solves these five equations for
`x = (A, ψ, ω, c₂, φ₂)`, from several starting points to reach the physical branch.
The power is the time average of the ansatz: since `dt = g dτ / ω`,
`⟨f⟩_t = ⟨g f⟩_τ`, hence

    P = b ⟨α̇²⟩_t = b ⟨(ω A cos(τ+ψ)/g)² g⟩_τ
      = (b A² ω² / N) Σ_j cos²(τ_j + ψ) / g(τ_j).

## 7. Quadratures and "magic numbers" (audit)

`pto_optim` uses **no quadrature**: `L_8` comes from the closed-form
expansion~\eqref{eq:L81_PTO_approx}, `Vk`, `C`, `ω`, `b*`, `P*` are elementary
expressions, and no coefficient is fitted to a simulation. The other models:

| model | quadrature over τ? | simulation-derived constants? |
|---|---|---|
| `pto_optim` | no (analytic expansion of `L_8`) | no |
| §4 closed form | no (Taylor expansion in `Δφ`) | no |
| §5 explicit | yes: `N = 128` uniform sums for `T₁`, `r̄` | no |
| §6 implicit HB | yes: `N = 256` uniform sums for the Galerkin projections and power | yes (see below) |

The explicit proxy evaluates the exact non-polynomial RHS `PM4.dynamics` and
line tension on a τ-grid, so it needs numerical quadrature; `N = 128` is a grid
resolution, not a physical fit. The implicit proxy has quadratures and a few
constants chosen after inspecting the simulated limit cycles: the multi-start seeds
`(A ∈ {0.7, 1.0}, ψ ∈ {-1.0, -0.6, -0.2}, ω ∈ {0.65, 0.8} d.ω, c₂ = -0.3,
φ₂ = -1.5)`, the branch filter `0.5 < ω < 4, 0 < A < 1.6, |c₂| < 1.2`, and the
choice of one harmonic for `α` plus one even harmonic for `τ̇` (matching the
observed Fourier parity, not fitted amplitudes). Those are solving aids, not
physical constants: the five Galerkin equations contain no fitted parameter. §4
shows that a model with neither quadrature nor simulation-derived constants is
possible, though it keeps `pto_optim`'s `ω` and loses accuracy. Dropping the
remaining seeds from §6 needs a global solver for the harmonic-balance system,
which has spurious branches such as `ω → 0`.

## 8. Limits of the proxies

All proxies keep the kite on the prescribed eight `(θ(τ), φ(τ))` and truncate the
Fourier series of `α` and `τ̇`; the simulated cycles also have small third/fifth
harmonics of `α` and fourth/sixth harmonics of `τ̇`. None imposes `pto_optim`'s
amplitude constraint `|α| ≤ π/2`, which the full model doesn't have either. The
implicit proxy still predicts `ω`, `A` and `P` within ~8 % of the simulated
limit cycles on all three designs, against 30–60 % error on `ω` and 460–3400 % on
`P` for `pto_optim`, for a fraction of the cost of integrating the ODE.
=#

## 4. Better no-integration proxies: closed form, explicit, implicit

"""
Fully closed-form proxy with arm feedback: no quadrature, no simulation-derived constant.
Uses `pto_optim`'s `C`, `ω` and a small-Δφ expansion of the first harmonic of the line
torque `C sin(Δφ sin τ - α(τ))`, closed by the linear arm transfer `L(ω) a = T₁`.
"""
function closed_form_proxy(p, design)
    I, b, ω, C0, z = p.I, p.b, design.ω, design.C, p.Δφ
    β = z - z^3 / 8             # first harmonic of sin(z sin τ)
    γ = 1 - 3z^2 / 8            # sin τ coefficient of cos(z sin τ) · α
    δ = 1 - z^2 / 8             # cos τ coefficient of cos(z sin τ) · α
    κ = (I * ω^2 - C0 * δ) / (b * ω)
    a2 = C0 * β / ((C0 * γ - I * ω^2) * κ - b * ω)
    a1 = κ * a2
    return (; A=hypot(a1, a2), ψ=atan(a2, a1), ω, P=b * ω^2 * (a1^2 + a2^2) / 2)
end

"First harmonic of the line torque and mean phase acceleration on the uniform-τ orbit `α(τ) = a[1] sin τ + a[2] cos τ`, `dτ/dt = ω`."
function algebraic_harmonics(a, ω, vbp; N=128)
    s = c = rτ = 0.0
    for j in 0:N-1
        τ = 2π * j / N
        α = a[1] * sin(τ) + a[2] * cos(τ)
        dα = ω * (a[1] * cos(τ) - a[2] * sin(τ))
        u = SA[α, τ, dα, ω, 0.0]
        du = PM4.dynamics(u, vbp)          # exact algebraic force balance, no time stepping
        k = PM4._kinematics(α, τ, vbp)
        Fl = PM4.compute_line_tension(u, vbp)
        T = k.A * (k.R / k.ELL) * sin(k.θ) * sin(k.φ - k.α) * Fl
        s += T * sin(τ)
        c += T * cos(τ)
        rτ += du[4]
    end
    return SA[2s / N, 2c / N], rτ / N
end

"Linear harmonic response of `I α̈ + b α̇ = T₁ sin/cos τ` (returns `(a₁, a₂)` of `α`)."
function arm_response(T, ω, I, b)
    den = (I * ω^2)^2 + (b * ω)^2
    return SA[(-I * ω^2 * T[1] + b * ω * T[2]) / den,
              (-b * ω * T[1] - I * ω^2 * T[2]) / den]
end

"One explicit Newton step solving `⟨ddτ⟩(a, ω) = 0`, starting from frequency `ω`."
function explicit_ω(a, ω, vbp)
    _, r = algebraic_harmonics(a, ω, vbp)
    ε = 1e-3ω
    _, r2 = algebraic_harmonics(a, ω + ε, vbp)
    return ω - r / ((r2 - r) / ε)
end

"""
Fully explicit proxy (one pass, no iterative solve):
 1. algebraic kite orbit with α = 0 gives ω and the line-torque first harmonic;
 2. linear arm response gives the swing amplitude and power;
 3. one explicit feedback pass feeds that swing back into the algebraic kite balance.
"""
function explicit_proxy(p, design)
    vbp = build_vbpara(p)
    L, M, Tc = lmt(vbp)
    I = vbp.I * M * L^2
    b = vbp.b * M * L^2 / Tc
    ω0 = explicit_ω(SA[0.0, 0.0], design.ω, vbp)
    T0, _ = algebraic_harmonics(SA[0.0, 0.0], ω0, vbp)
    a0 = arm_response(T0, ω0, I, b)
    P0 = b * ω0^2 * sum(abs2, a0) / 2
    ω1 = explicit_ω(a0, ω0, vbp)
    T1, _ = algebraic_harmonics(a0, ω1, vbp)
    a1 = arm_response(T1, ω1, I, b)
    P1 = b * ω1^2 * sum(abs2, a1) / 2
    return (; ω=ω0, A=hypot(a0...), P=P0, ω_fb=ω1, A_fb=hypot(a1...), P_fb=P1)
end

"""
Galerkin residual of the implicit proxy:
 `α(τ) = A sin(τ + ψ)`, `dτ/dt = ω / g(τ)` with `g = 1 + c₂ sin(2τ + φ₂)`.
Since `mean(g) = 1`, the fundamental frequency is exactly `ω = 2π/T`. The five
unknowns solve two first-harmonic arm equations and three even-harmonic kite-phase
equations, using only algebraic evaluations of `PM4.dynamics` on a τ-grid.
"""
function harmonic_residual(x, vbp; N=256)
    A, ψ, ω, c2, φ2 = x
    R = zero(x)
    for j in 0:N-1
        τ = 2π * j / N
        g = 1 + c2 * sin(2τ + φ2)
        gp = 2c2 * cos(2τ + φ2)
        dτ = ω / g
        dτ_ = -ω * gp / g^2                  # d(dτ)/dτ
        α = A * sin(τ + ψ)
        dα_ = A * cos(τ + ψ)                 # dα/dτ
        dα = dτ * dα_
        ddα_req = dτ * (dτ_ * dα_ - dτ * A * sin(τ + ψ))
        ddτ_req = dτ * dτ_
        du = PM4.dynamics(SA[α, τ, dα, dτ, 0.0], vbp)
        rα = du[3] - ddα_req
        rτ = du[4] - ddτ_req
        R += SA[rα * sin(τ), rα * cos(τ), rτ, rτ * sin(2τ), rτ * cos(2τ)]
    end
    return R ./ N
end

"Self-consistent harmonic-balance proxy; multi-start selects the physical branch (no ODE integration)."
function implicit_proxy(p, design)
    vbp = build_vbpara(p)
    L, M, Tc = lmt(vbp)
    b = vbp.b * M * L^2 / Tc
    best = nothing
    for A in (0.7, 1.0), ψ in (-1.0, -0.6, -0.2), ω in (0.65design.ω, 0.8design.ω)
        guess = SA[A, ψ, ω, -0.3, -1.5]
        sol = solve(NonlinearProblem((x, _) -> harmonic_residual(x, vbp), guess);
            abstol=1e-10, reltol=1e-10)
        x, r = sol.u, maximum(abs, sol.resid)
        physical = 0.5 < x[3] < 4 && 0 < x[1] < 1.6 && abs(x[4]) < 1.2 && r < 1e-7
        if physical && (best === nothing || r < best[2])
            best = (x, r)
        end
    end
    best === nothing && error("implicit_proxy: no physical harmonic-balance solution")
    x, r = best
    A, ψ, ω, c2, φ2 = x
    N = 256
    # ⟨α̇²⟩_t = ⟨(ω A cos(τ+ψ)/g)²⟩_t = (A²ω²/N) Σ cos²(τ+ψ)/g, since ⟨·⟩_t = ⟨g ·⟩_τ
    P = (b * A^2 * ω^2 / N) *
        sum(cos(τ + ψ)^2 / (1 + c2 * sin(2τ + φ2)) for τ in (2π * j / N for j in 0:N-1))
    return (; A, ψ, ω, c2, φ2, P, resid=r)
end

@testset "no-integration proxies with arm feedback" begin
    designs = [("nominal", p0, lc_nom, P_nom),
               ("pto", p_pto, lc_pto, P_pto),
               ("fixed", p_fixed, lc_fixed, P_fixed)]
    rows = [["design", "simulation", "pto_optim", "closed form", "explicit", "+1 fb pass", "implicit HB"]]
    for (name, p, lc, P_sim) in designs
        ω_sim = 2π / lc.t[end]
        α_sim = maximum(abs, first.(lc.u))
        c = closed_form_proxy(p, d)
        e = explicit_proxy(p, d)
        h = implicit_proxy(p, d)
        push!(rows, [name, @sprintf("%.4g W", P_sim), @sprintf("%.4g W", d.P),
                     @sprintf("%.4g W", c.P), @sprintf("%.4g W", e.P),
                     @sprintf("%.4g W", e.P_fb), @sprintf("%.4g W", h.P)])
        println(@sprintf("  %-8s ω: sim %.4g | pto %.4g | closed form %.4g | explicit %.4g | implicit %.4g",
            name, ω_sim, d.ω, c.ω, e.ω, h.ω))
        println(@sprintf("  %-8s A: sim %.4g | closed form %.4g | explicit %.4g | implicit %.4g (ψ = %.4g, c₂ = %.4g)",
            name, α_sim, c.A, e.A, h.A, h.ψ, h.c2))

        @test isfinite(c.P) && 0 < c.P < d.P  # closed-form feedback reduces pto_optim's power
        @test h.resid < 1e-8
        @test isapprox(h.ω, ω_sim; rtol=0.12)
        @test isapprox(h.A, α_sim; rtol=0.12)
        @test isapprox(h.P, P_sim; rtol=0.15)
        @test abs(h.P - P_sim) / P_sim < abs(d.P - P_sim) / P_sim / 10
        @test abs(e.ω - ω_sim) < abs(d.ω - ω_sim) # algebraic kite orbit beats pto_optim's ω
        @test abs(e.P_fb - P_sim) > abs(e.P - P_sim)  # one explicit feedback pass overshoots
    end
    print_table("Average power: simulation vs no-integration models", rows)
end

reset_torque_function!()
