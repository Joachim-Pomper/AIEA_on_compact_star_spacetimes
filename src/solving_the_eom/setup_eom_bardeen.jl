using DifferentialEquations
using OrdinaryDiffEqLowOrderRK: RK4

"""
    Bardeendl(; M, R)

Construct a Bardeen spacetime in dimensionless coordinates. The mass `M` and
regularization radius `R` enter the metric functions only through the
combination `c = M / R`.
"""
struct Bardeendl

    c::Float64 # Combination C = M/R (dimensionless)
    m::Float64
    r::Float64
    rs::Float64

    function Bardeendl(; M::Real, R::Real)
        m = Float64(M)
        r = Float64(R)
        c = m/r 
        rs = 2m/r

        if c > sqrt(3)*3/4
            @warn "with c=$(c) the Bardeen Spacetime will have a horizon."
        end

        return new(c, m, r, rs)
    end
end

"""Metric function of the Bardeen spacetime, f(rho) = h(rho)"""
function hfun(obj::Bardeendl, rho::Float64)
    rho2 = rho * rho
    return 1 - 2obj.c * rho2 / (rho2 + 1)^1.5
end

"""
    _bardeen_eom_coefficients(obj, rho) -> (coefficients, b1mht1dr, h)

Compute the Bardeen metric coefficients required by the conformalon EOM.

Returns the tuple `coefficients = (b, b', b'', b''', ht, ht', ht'', ht''')`,
with derivatives taken with respect to the dimensionless radius `rho`, along
with the center-regular combination `b1mht1dr = (b' - ht') / rho` and the
radial metric function `h`. The Bardeen metric function is
`f(rho) = h(rho) = 1 - 2*c*rho^2/(rho^2+1)^(3/2)`, with `b := f'/(rho*f)` and
`ht := (f-1)/rho^2`. All derivatives are evaluated analytically; in
particular, `b1mht1dr` is formed without division by `rho` and is therefore
well-defined at `rho == 0`.

INPUTS
------
obj  [Bardeendl] Bardeen spacetime instance.
rho  [Float64] Dimensionless radius at which to evaluate.

OUTPUTS
-------
coefficients  [NTuple{8,Float64}] `(b, b', b'', b''', ht, ht', ht'', ht''')`.
b1mht1dr      [Float64] Center-regular combination `(b' - ht') / rho`.
h             [Float64] Radial metric function, `hfun(obj, rho)`.
"""
@inline function _bardeen_eom_coefficients(obj::Bardeendl, rho::Float64)

    c = obj.c
    rho2 = rho * rho
    s = 1 + rho2

    inv_s = inv(s)
    inv_sqrt_s = inv(sqrt(s))
    inv_s2 = inv_s * inv_s
    inv_s3 = inv_s2 * inv_s
    inv_s4 = inv_s3 * inv_s
    inv_s5 = inv_s4 * inv_s

    h = 1 - 2c * rho2 * inv_s * inv_sqrt_s
    hinv = inv(h)

    # hp0 = h' / rho, regular at rho == 0
    hp0 = 2c * (rho2 - 2) * inv_s2 * inv_sqrt_s
    h2 = c * (-4rho2^2 + 22rho2 - 4) * inv_s3 * inv_sqrt_s
    h3 = 6c * rho * (2rho2^2 - 21rho2 + 12) * inv_s4 * inv_sqrt_s
    # b = (h'/rho)/h, as required by A = f'/f = rho*b in
    # auxiliary_ode.ipynb. Differentiate h*b = p to avoid divisions by rho.
    p = hp0
    p1_over_rho = 6c * (4 - rho2) * inv_s3 * inv_sqrt_s
    p2 = 6c * (4rho2^2 - 27rho2 + 4) * inv_s4 * inv_sqrt_s
    p3 = -30c * rho * (4rho2^2 - 41rho2 + 18) * inv_s5 * inv_sqrt_s
    h1 = rho * hp0

    b0 = p * hinv
    b1_over_rho = (p1_over_rho - hp0 * b0) * hinv
    b1 = rho * b1_over_rho
    b2 = (p2 - h2 * b0 - 2h1 * b1) * hinv
    b3 = (p3 - h3 * b0 - 3h2 * b1 - 3h1 * b2) * hinv

    ht0 = -2c * inv_s * inv_sqrt_s
    # ht1_over_rho = ht1 / rho, regular at rho == 0
    ht1_over_rho = 6c * inv_s2 * inv_sqrt_s
    ht1 = rho * ht1_over_rho
    ht2 = 6c * (1 - 4rho2) * inv_s3 * inv_sqrt_s
    ht3 = 30c * rho * (4rho2 - 3) * inv_s4 * inv_sqrt_s

    b1mht1dr = b1_over_rho - ht1_over_rho

    coefficients = (b0, b1, b2, b3, ht0, ht1, ht2, ht3)
    return coefficients, b1mht1dr, h
end

@inline function bardeen_ht_b_functions(obj::Bardeendl, rho::Float64)
    coefficients, _, _ = _bardeen_eom_coefficients(obj, rho)
    return coefficients
end

"""Evaluate all EOM coefficients and `(b₁ - ht₁) / rho` in one pass."""
@inline function bardeen_eom_coefficients(obj::Bardeendl, rho::Float64)
    return _bardeen_eom_coefficients(obj, rho)
end

"""Auxiliary equation of motion for the relevant conformalon"""
@inline function bardeen_eom_relevant_conformalon!(du, u, (bd, alpha_qft), rho)
    coefficients, b1mht1dr, h = bardeen_eom_coefficients(bd, rho)
    h2w1 = wfun1(rho, coefficients...)
    h2w2 = wfun2(rho, coefficients...)
    h2w3 = wfun3(rho, coefficients...)
    h2w4 = wfun4(rho, coefficients..., -b1mht1dr)
    source = source_gb_fun(rho, coefficients...)
    source -= 2/3*source_boxR_fun(rho, coefficients...)
    source -= alpha_qft*source_cc_fun(rho, coefficients...)

    du[1] = u[2]
    du[2] = u[3]
    du[3] = u[4]
    du[4] = (source / 2 -
             (h2w4 * u[1] + h2w3 * u[2] + h2w2 * u[3] + h2w1 * u[4])) / h^2
    return nothing
end

"""Auxiliary equation of motion for the marginal conformalon"""
@inline function bardeen_eom_marginal_conformalon!(du, u, (bd, alpha_qft), rho)
    coefficients, b1mht1dr, h = bardeen_eom_coefficients(bd, rho)
    h2w1 = wfun1(rho, coefficients...)
    h2w2 = wfun2(rho, coefficients...)
    h2w3 = wfun3(rho, coefficients...)
    h2w4 = wfun4(rho, coefficients..., -b1mht1dr)
    source = (1-alpha_qft)*source_cc_fun(rho, coefficients...)

    du[1] = u[2]
    du[2] = u[3]
    du[3] = u[4]
    du[4] = (source / 2 -
             (h2w4 * u[1] + h2w3 * u[2] + h2w2 * u[3] + h2w1 * u[4])) / h^2
    return nothing
end

"""Homogeneous version of auxiliary equation of motion for the conformalon"""
@inline function bardeen_eom_conformalon_homogeneous!(du, u, (bd, alpha_qft), rho)
    coefficients, b1mht1dr, h = bardeen_eom_coefficients(bd, rho)
    h2w1 = wfun1(rho, coefficients...)
    h2w2 = wfun2(rho, coefficients...)
    h2w3 = wfun3(rho, coefficients...)
    h2w4 = wfun4(rho, coefficients..., -b1mht1dr)

    du[1] = u[2]
    du[2] = u[3]
    du[3] = u[4]
    du[4] = -(h2w4 * u[1] + h2w3 * u[2] + h2w2 * u[3] + h2w1 * u[4]) / h^2
    return nothing
end
