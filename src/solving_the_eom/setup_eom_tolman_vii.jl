using DifferentialEquations
using OrdinaryDiffEqLowOrderRK: RK4

include(joinpath(@__DIR__, "..", "background_tolman_vii", "background_tolman_vii.jl"))


"""
    _tolmanvii_eom_coefficients(obj, rho) -> (coefficients, b1dr, ht1dr, h)

Compute the Tolman VII metric coefficients required by the conformalon EOM.

Returns the tuple `coefficients = (b, b', b'', b''', ht, ht', ht'', ht''')`,
with derivatives taken with respect to the dimensionless radius `rho`, along
with the center-regular quotients `b1dr = b' / rho` and `ht1dr = ht' / rho`
and the radial metric function `h`. The calculation is fused so that the
shared values of `h`, `sqrt(h)`, `wt`, and `u` are evaluated only once. All
derivatives are evaluated analytically; in particular, `b1dr` and `ht1dr`
are formed without division by `rho` and are therefore well-defined at
`rho == 0`. Combinations such as `(b' - ht') / rho` are formed from them.

INPUTS
------
obj  [TolmanVIIdl] Tolman VII spacetime instance.
rho  [Float64] Dimensionless radius at which to evaluate.

OUTPUTS
-------
coefficients  [NTuple{8,Float64}] `(b, b', b'', b''', ht, ht', ht'', ht''')`.
b1dr          [Float64] Center-regular quotient `b' / rho`.
ht1dr         [Float64] Center-regular quotient `ht' / rho`.
h             [Float64] Radial metric function, `hfun(obj, rho)`.
"""
@inline function _tolmanvii_eom_coefficients(obj::TolmanVIIdl, rho::Float64)

    denominator = 5 - 3obj.mu
    k = 2obj.c / denominator
    rho2 = rho * rho

    ht0 = -k * (5 - 3obj.mu * rho2)
    ht1 = 6k * obj.mu * rho
    ht2 = 6k * obj.mu
    ht3 = 0.0

    h = hfun(obj, rho)
    sqrt_h = sqrt(h)
    h1 = k * rho * (-10 + 12obj.mu * rho2)
    h2 = k * (-10 + 36obj.mu * rho2)
    h3 = 72k * obj.mu * rho
    hinv = inv(h)
    h1_h = h1 * hinv

    wt = obj.q / sqrt_h
    wt1 = -0.5 * wt * h1_h #holds, only assuming h>0, which is true.
    wt2 = wt * (-0.5 * h2 * hinv + 0.75 * h1_h^2)
    wt3 = wt * (-0.5 * h3 * hinv + 2.25 * h1 * h2 * hinv^2 -
                1.875 * h1_h^3)

    u = cot(_z_from_sqrt_h(obj, rho, sqrt_h))
    one_plus_u2 = 1 + u * u
    z1 = rho * wt
    z2 = wt + rho * wt1
    z3 = 2wt1 + rho * wt2
    u1 = -one_plus_u2 * z1
    u2 = one_plus_u2 * (-z2 + 2u * z1^2)
    u3 = one_plus_u2 * (-z3 + 6u * z1 * z2 -
                        2(1 + 3u^2) * z1^3)

    b0 = 2wt * u
    b1 = 2(wt1 * u + wt * u1)
    b2 = 2(wt2 * u + 2wt1 * u1 + wt * u2)
    b3 = 2(wt3 * u + 3wt2 * u1 + 3wt1 * u2 + wt * u3)
    b1dr = -2wt^2 * one_plus_u2 - wt * u *
             (k * (-10 + 12obj.mu * rho2)) * hinv
    ht1dr = 6k * obj.mu

    coefficients = (b0, b1, b2, b3, ht0, ht1, ht2, ht3)
    return coefficients, b1dr, ht1dr, h
end

"""
    _schwarzschild_interior_coefficients(obj, rho) -> (coefficients, b1dr, ht1dr, h)

Compute the metric coefficients required by the conformalon EOM for the
constant density star (Schwarzschild interior), i.e. the `mu == 0` limit of
the Tolman VII spacetime.

With `a = sqrt(1 - 2C)`, `h = 1 - 2C*rho^2` and `f = (3a - sqrt(h))^2 / 4`,
the coefficient functions are `ht = (h - 1) / rho^2 = -2C` and
`b = f' / (rho*f) = 4C / D` with `D = sqrt(h) * (3a - sqrt(h))`. The output
format is identical to [`_tolmanvii_eom_coefficients`](@ref). All derivatives
are evaluated analytically, and `b1dr = b' / rho` is formed without
division by `rho`, such that it is well-defined at `rho == 0`. Since `ht` is
constant, `ht1dr = ht' / rho = 0`.

INPUTS
------
obj  [TolmanVIIdl] Tolman VII spacetime instance with `mu == 0`.
rho  [Float64] Dimensionless radius at which to evaluate.

OUTPUTS
-------
coefficients  [NTuple{8,Float64}] `(b, b', b'', b''', ht, ht', ht'', ht''')`.
b1dr          [Float64] Center-regular quotient `b' / rho`.
ht1dr         [Float64] Center-regular quotient `ht' / rho`.
h             [Float64] Radial metric function, `hfun(obj, rho)`.
"""
@inline function _schwarzschild_interior_coefficients(obj::TolmanVIIdl, rho::Float64)

    c = obj.c
    a3 = 3sqrt(1 - 2c)

    ht0 = -2c
    ht1 = 0.0
    ht2 = 0.0
    ht3 = 0.0

    h = hfun(obj, rho)
    s = sqrt(h)
    sinv = inv(s)
    hinv = inv(h)
    h1 = -4c * rho
    h2 = -4c

    # derivatives of s = sqrt(h), using h''' = 0
    s1 = 0.5 * h1 * sinv
    s2 = (0.5 * h2 - 0.25 * h1^2 * hinv) * sinv
    s3 = (-0.75 * h1 * h2 + 0.375 * h1^3 * hinv) * hinv * sinv

    # D = s*(3a - s) = 3a*s - h and its derivatives
    D = s * (a3 - s)
    D1 = a3 * s1 - h1
    D2 = a3 * s2 - h2
    D3 = a3 * s3
    D1dr = c * (4 - 2a3 * sinv) # D' / rho
    Dinv = inv(D)

    b0 = 4c * Dinv
    b1 = -b0 * D1 * Dinv
    b2 = -b0 * (D2 - 2D1^2 * Dinv) * Dinv
    b3 = -b0 * (D3 - 6D1 * D2 * Dinv + 6D1^3 * Dinv^2) * Dinv
    b1dr = -b0 * D1dr * Dinv
    ht1dr = 0.0

    coefficients = (b0, b1, b2, b3, ht0, ht1, ht2, ht3)
    return coefficients, b1dr, ht1dr, h
end

@inline function tolmanvii_ht_b_functions(obj::TolmanVIIdl, rho::Float64)
    coefficients, _, _, _ = tolmanvii_eom_coefficients(obj, rho)
    return coefficients
end

"""
Evaluate all EOM coefficients, `b₁ / rho` and `ht₁ / rho` in one pass. Selects
the constant density implementation for `mu == 0`.
"""
@inline function tolmanvii_eom_coefficients(obj::TolmanVIIdl, rho::Float64)
    if obj.mu == 0.0
        return _schwarzschild_interior_coefficients(obj, rho)
    else
        return _tolmanvii_eom_coefficients(obj, rho)
    end
end

"""Auxiliary equation of motion for the relevant conformalon"""
@inline function tolmanvii_eom_relevant_conformalon!(du, u, (tvii, alpha_qft), rho)
    coefficients, b1dr, ht1dr, h = tolmanvii_eom_coefficients(tvii, rho)
    h2w1 = wfun1(rho, coefficients...)
    h2w2 = wfun2(rho, coefficients...)
    h2w3 = wfun3(rho, coefficients...)
    h2w4 = wfun4(rho, coefficients... , ht1dr - b1dr)
    source =  source_gb_fun(rho, coefficients...)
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
@inline function tolmanvii_eom_marginal_conformalon!(du, u, (tvii, alpha_qft), rho)
    coefficients, b1dr, ht1dr, h = tolmanvii_eom_coefficients(tvii, rho)
    h2w1 = wfun1(rho, coefficients...)
    h2w2 = wfun2(rho, coefficients...)
    h2w3 = wfun3(rho, coefficients...)
    h2w4 = wfun4(rho, coefficients... , ht1dr - b1dr)
    source = (1-alpha_qft)*source_cc_fun(rho, coefficients...)

    du[1] = u[2]
    du[2] = u[3]
    du[3] = u[4]
    du[4] = (source / 2 -
             (h2w4 * u[1] + h2w3 * u[2] + h2w2 * u[3] + h2w1 * u[4])) / h^2
    return nothing
end

"""Homogeneous version of auxiliary equation of motion for the conformalon"""
@inline function tolmanvii_eom_conformalon_homogeneous!(du, u, (tvii, alpha_qft), rho)
    coefficients, b1dr, ht1dr, h = tolmanvii_eom_coefficients(tvii, rho)
    h2w1 = wfun1(rho, coefficients...)
    h2w2 = wfun2(rho, coefficients...)
    h2w3 = wfun3(rho, coefficients...)
    h2w4 = wfun4(rho, coefficients... , ht1dr - b1dr)
    
    du[1] = u[2]
    du[2] = u[3]
    du[3] = u[4]
    du[4] = -(h2w4 * u[1] + h2w3 * u[2] + h2w2 * u[3] + h2w1 * u[4]) / h^2
    return nothing
end
