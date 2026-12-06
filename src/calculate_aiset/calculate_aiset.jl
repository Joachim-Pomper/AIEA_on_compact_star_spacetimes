include(joinpath(@__DIR__, "regular_expressions_aiset.jl"))

# No differentiation of an ODE interpolant beyond its first derivative is needed.
_aiset_solution(chi) = hasproperty(chi, :interior_solution) ? chi.interior_solution : chi
_aiset_jet(f::Tuple, r) = map(g -> g(r), f)
_aiset_jet(f, r) = f(r)

"""
    aiset_phi_series(chi; r_series=0.01, vanishing_c3=nothing, c3_atol=1e-8)
        -> NTuple{6}

Estimate the Laurent coefficients `(c₋₁, c₀, …, c₄)` of `phi = chi/r` about
`r = 0`.

The first four coefficients come directly from the central state
`(chi, chi', chi'', chi''')` at `r = 0`. If the state also provides
`chi''''`, `c₃ = chi''''(0)/24` is taken directly and `c₄` from the slope of
a quadratic fit of `chi''''` at `0`, `r_series/2` and `r_series`. Otherwise,
a quadratic fit of `chi'''` at the same points supplies `c₃` and `c₄`. The
result is an estimate: reduce the fitting radius to check convergence
against the ODE interpolation error. Apart from the regular-core rule below,
nonzero singular/odd modes are never silently removed. When exact
coefficients are available, pass them as `phi_series` to the evaluators
instead.

If `c₃ = chi''''(0)/24` vanishes from analytic arguments, `c₃` is fixed to
zero. With `chi''''` provided, the fit of `chi''''` is then pinned to zero
at `r = 0`. Without it, `c₄` is obtained from a fit of `chi'''` with zero
slope at `r = 0`, in which the cubic term is eliminated using both fit
points.

By default (`vanishing_c3=nothing`) the core is treated as regular whenever
`|c₋₁| <= c3_atol` and `|c₁| <= c3_atol`. Then `c₋₁` and `c₁` are set to
exactly zero, which removes the round-off remnants that would otherwise
make `phi` and `phi'/r` singular at `r = 0`, and `c₃ = 0` is fixed since
`c₋₁ = c₁ = 0` implies `c₃ = 0`. Pass `true` or `false` to fix or estimate
`c₃` without this check; `c₋₁` and `c₁` are then returned unchanged.

INPUTS
------
chi           [Any] Conformalon solution. A callable `chi(r)` returning
              `(chi, chi', chi'', chi''')` (optionally also `chi''''`), an
              `AuxiliaryEomSolution`, or a tuple of derivative functions.
r_series      [Real](0.01) Outer radius of the fit for `c₃` and `c₄`; must
              be positive and finite.
vanishing_c3  [Union{Nothing,Bool}](nothing) Fix `c₃ = 0` (`true`),
              estimate it (`false`), or decide from `c₋₁` and `c₁`
              (`nothing`), in which case `c₋₁` and `c₁` are also set to
              zero if they lie within `c3_atol`.
c3_atol       [Real](1e-8) Absolute tolerance below which `c₋₁` and `c₁`
              count as zero when `vanishing_c3=nothing`.

OUTPUTS
-------
c  [NTuple{6}] Coefficients `(c₋₁, c₀, c₁, c₂, c₃, c₄)` of `phi`.
"""
function aiset_phi_series(chi; r_series=0.01, vanishing_c3=nothing, c3_atol=1e-8)
    isfinite(r_series) && r_series > 0 || throw(ArgumentError("r_series must be positive and finite"))
    sol = _aiset_solution(chi)
    u = _aiset_jet(sol, zero(r_series))
    # Regular core: c_-1 = c_1 = 0 up to the solver error, hence c_3 = 0.
    regular_core = isnothing(vanishing_c3) &&
                   abs(u[1]) <= c3_atol && abs(u[3]/2) <= c3_atol
    isnothing(vanishing_c3) && (vanishing_c3 = regular_core)
    cm1, c1 = regular_core ? (zero(u[1]), zero(u[3])) : (u[1], u[3]/2)
    h = r_series / 2
    if length(u) >= 5
        # chi'''' = e0 + second*r + k*r²/2, exact at r = 0, h, 2h.
        e0 = vanishing_c3 ? zero(u[5]) : u[5]
        em, e1 = _aiset_jet(sol, h)[5], _aiset_jet(sol, r_series)[5]
        first = e0
        second = (4*(em-e0) - (e1-e0)) / (2h)
        return (cm1, u[2], c1, u[4]/6, first/24, second/120)
    end
    d0, dm, d1 = u[4], _aiset_jet(sol, h)[4], _aiset_jet(sol, r_series)[4]
    if vanishing_c3
        # chi''' = d0 + second*r²/2 + k*r³/6; the combination cancels k.
        first = zero(d0 / h)
        second = (8*(dm-d0) - (d1-d0)) / (2h^2)
    else
        # chi''' = d0 + first*r + second*r²/2, exact at r = 0, h, 2h.
        first = (4*(dm-d0) - (d1-d0)) / (2h)
        second = (d1 - 2dm + d0) / h^2
    end
    return (cm1, u[2], c1, u[4]/6, first/24, second/120)
end

"""
    _aiset_series_value(c, r, derivative=0, shift=0; difference=false)
        -> Number

Evaluate a derivative of the truncated Laurent series of `phi`, optionally
divided by `r^shift`.

The series is `phi(r) = Σₚ cₚ rᵖ` for `p = -1, …, 4`, and the function
returns `phi⁽ⁿ⁾(r)/r^shift` with `n = derivative`. With `difference=true`,
it instead returns `(phi'' - phi'/r)/r^shift`, combined coefficient by
coefficient so that the cancelling leading terms never produce 0/0; this
mode assumes `derivative=2`. Terms with vanishing coefficient are skipped
before negative powers are taken, so finite limits can be evaluated at
`r = 0`.

INPUTS
------
c           [Tuple] Coefficients `(c₋₁, c₀, c₁, c₂, c₃, c₄)` of `phi`.
r           [Real] Radius at which the series is evaluated.
derivative  [Int](0) Order `n` of the radial derivative.
shift       [Int](0) Additional power of `1/r` applied to the result.
difference  [Bool](false) Evaluate `(phi'' - phi'/r)/r^shift` instead.

OUTPUTS
-------
value  [Number] `phi⁽ⁿ⁾(r)/r^shift`, or the difference expression.
"""
function _aiset_series_value(c, r, derivative=0, shift=0; difference=false)
    value = zero(c[1] + r)
    for (i, coefficient) in enumerate(c)
        power = i - 2
        factor = prod((power-j for j in 0:derivative-1); init=1)
        # (phi'' - phi'/r)/r², combined coefficient by coefficient.
        difference && (factor = power*(power-2))
        term = coefficient * factor
        iszero(term) && continue
        exponent = power - derivative - shift
        if iszero(r) && exponent < 0
            throw(DomainError(r, "The supplied field has a singular central limit; evaluate at r > 0."))
        end
        value += term * r^exponent
    end
    return value
end

"""
    _aiset_phi_direct(chi, r) -> NTuple{5}

Compute `phi = chi/r` and its first four radial derivatives directly from
the conformalon solution at `r > 0`.

The derivatives follow from `chi = r*phi`, i.e. from the recursion
`phi⁽ⁿ⁾ = (chi⁽ⁿ⁾ - n*phi⁽ⁿ⁻¹⁾)/r`. The fourth derivative `chi''''` is taken
from the fifth state entry if present, otherwise from the first derivative
of a dense ODE solution. The recursion divides by `r` and is therefore only
used outside the series region.

INPUTS
------
chi  [Any] Conformalon solution, as accepted by `aiset_phi_series`.
r    [Real] Radius; must be positive.

OUTPUTS
-------
p  [NTuple{5}] `(phi, phi', phi'', phi''', phi'''')` at `r`.
"""
function _aiset_phi_direct(chi, r)
    sol = _aiset_solution(chi)
    u = _aiset_jet(sol, r)
    fourth = length(u) >= 5 ? u[5] : sol(r, Val{1})[4]
    p0 = u[1]/r
    p1 = (u[2]-p0)/r
    p2 = (u[3]-2p1)/r
    p3 = (u[4]-3p2)/r
    p4 = (fourth-4p3)/r
    return (p0, p1, p2, p3, p4)
end

"""
    _aiset_irregular(component, r, b, ht, p, c) -> NTuple{3}

Evaluate the irregular parts of the `A`, `B` and `C` components inside the
series region, free of 0/0 at `r = 0`.

The expressions are algebraically identical to the exported `*_irreg`
expressions of `regular_expressions_aiset.jl`. The terms with inverse
powers of `r` are rewritten via `phi'/r`, `phi'''/r` and
`(phi'' - phi'/r)/r²`, each evaluated from the Laurent series with
`_aiset_series_value`, so the cancelling `phi''/r² - phi'/r³` is evaluated
as a single series. The metric difference `(b' - ht')/r` is replaced by
its limit `b'' - ht''` at `r = 0`. 
INPUTS
------
component  [Int] Diagonal entry: 1, 2 or 3 for the 00, 11 or 22 component.
r          [Real] Radius; nonnegative.
b          [Tuple] Jet `(b, b', b'', b''')` of `b = f'/(r*f)` at `r`.
ht         [Tuple] Jet `(ht, ht', ht'', ht''')` of `ht = (h-1)/r²` at `r`.
p          [NTuple{5}] `(phi, phi', phi'', phi''', phi'''')` at `r`.
c          [NTuple{6}] Laurent coefficients `(c₋₁, …, c₄)` of `phi`.

OUTPUTS
-------
irregular  [NTuple{3}] Irregular parts `(a, b, c)` of the `A`, `B` and `C`
           components.
"""
function _aiset_irregular(component, r, b, ht, p, c)
    p0, p1, p2, p3, p4 = p
    q = _aiset_series_value(c, r, 1, 1)
    s = _aiset_series_value(c, r, 3, 1)
    t = _aiset_series_value(c, r, 2, 2; difference=true)
    delta = iszero(r) ? b[3]-ht[3] : (b[2]-ht[2])/r
    if component == 1
        a = -p2^2/3 - 8q*p2/3 - 4q^2
        bb = (b[1]+52ht[1])*p2/3 + 2p4/3 + (-4b[1]+32ht[1])*q/3 + 8s/3
        cc = (5b[1]^2+10b[1]*ht[1]+14(b[3]-ht[3])/3+16delta/3)*p0
    elseif component == 2
        a = p2^2 - 8q*p2/3 + 4q^2
        bb = (b[1]+8ht[1])*p2 + (10b[1]-4ht[1])*q/3 + 4s/3 + 8t/3
        cc = (-5b[1]^2/3-10b[1]*ht[1]/3-2(b[3]-ht[3])/3-8delta/3)*p0
    else
        a = -p2^2/3 + 8q*p2/3
        bb = (10b[1]+22ht[1])*p2/3 + 2p4/3 + (b[1]-2ht[1]/3)*q + 2s - 4t/3
        cc = (-5b[1]^2/3-10b[1]*ht[1]/3-2(b[3]-ht[3])-4delta/3)*p0
    end
    return (a, bb, cc)
end

const _AISET_REG = (
    (a_00_reg, b_00_reg, c_00_reg),
    (a_11_reg, b_11_reg, c_11_reg),
    (a_22_reg, b_22_reg, c_22_reg)
)
const _AISET_IRREG = (
    (a_00_irreg, b_00_irreg, c_00_irreg),
    (a_11_irreg, b_11_irreg, c_11_irreg),
    (a_22_irreg, b_22_irreg, c_22_irreg)
)

"""
    aiset_components(r, chi, b, ht; r_series=0.01, phi_series=nothing,
                     vanishing_c3=nothing, c3_atol=1e-8) -> NamedTuple

Return the diagonal components of the AISET tensors `A`, `B` and `C` at
radius `r`.

The components are given in the mixed-component convention of
`regular_expressions_aiset.jl`. Spherical symmetry makes the 33 entry equal
to the 22 entry and all off-diagonal entries vanish. All derivatives and
radii must use the same radial coordinate.

For `0 <= r < r_series`, phi is replaced by its Laurent expansion through
`r⁴` (neglecting `r⁵` and higher), and that polynomial is differentiated.
This is not an order-four expansion of the final tensor; the metric
functions are still evaluated at `r`. For larger radii, `chi''''` is taken
from the fifth state entry, or from the first derivative of a dense ODE
solution. Only the domain of the supplied solution is supported; the
function does not extrapolate an analytic exterior.

At `r = 0`, regular spherical metrics require `b'(0) = ht'(0) = 0`.
Singular field limits raise a `DomainError`; finite even fields are
evaluated without 0/0. For grids, cache `aiset_phi_series(chi; r_series)`
and pass it as `phi_series`; `vanishing_c3` and `c3_atol` are then unused.

INPUTS
------
r             [Real] Radius; nonnegative and finite.
chi           [Any] Conformalon solution, as accepted by
              `aiset_phi_series`.
b             [Any] `b = f'/(r*f)`. A callable returning
              `(value, first, second, third derivative)`, or a tuple of
              four such functions.
ht            [Any] `ht = (h-1)/r²`, in the same form as `b`.
r_series      [Real](0.01) Radius below which the Laurent expansion of
              phi is used; must be positive and finite.
phi_series    [Union{Nothing,Tuple}](nothing) Cached coefficients
              `(c₋₁, …, c₄)`. If `nothing`, they are computed with
              `aiset_phi_series` when needed.
vanishing_c3  [Union{Nothing,Bool}](nothing) Passed to `aiset_phi_series`;
              by default `c₃ = 0` is assumed if `c₋₁ = c₁ = 0`.
c3_atol       [Real](1e-8) Tolerance for `c₋₁ = c₁ = 0`, passed to
              `aiset_phi_series`.

OUTPUTS
-------
components  [NamedTuple] `(A=(A00,A11,A22), B=(B00,B11,B22),
            C=(C00,C11,C22))`.
"""
function aiset_components(r, chi, b, ht; r_series=0.01, phi_series=nothing,
                          vanishing_c3=nothing, c3_atol=1e-8)
    isfinite(r) && r >= 0 || throw(ArgumentError("r must be nonnegative and finite"))
    isfinite(r_series) && r_series > 0 || throw(ArgumentError("r_series must be positive and finite"))
    bv, hv = _aiset_jet(b, r), _aiset_jet(ht, r)
    length(bv) == length(hv) == 4 || throw(ArgumentError("metric jets must contain four entries"))
    if iszero(r) && (!iszero(bv[2]) || !iszero(hv[2]))
        throw(DomainError(r, "Central evaluation requires b'(0)=ht'(0)=0."))
    end
    use_series = r < r_series
    c = use_series ? (isnothing(phi_series) ? aiset_phi_series(chi; r_series, vanishing_c3, c3_atol) : phi_series) : nothing
    use_series && length(c) != 6 && throw(ArgumentError("phi_series must contain c_-1 through c_4"))
    p = use_series ? ntuple(n -> _aiset_series_value(c, r, n-1), 5) : _aiset_phi_direct(chi, r)
    args = (r, bv..., hv..., p...)
    entries = ntuple(3) do i
        irregular = use_series ? _aiset_irregular(i, r, bv, hv, p, c) : map(f -> f(args...), _AISET_IRREG[i])
        ntuple(j -> _AISET_REG[i][j](args...) + irregular[j], 3)
    end
    return (A=ntuple(i -> entries[i][1], 3),
            B=ntuple(i -> entries[i][2], 3), 
            C=ntuple(i -> entries[i][3], 3))
end

# Generate the 12 convenience wrappers a_00, ..., a_33, b_00, ..., c_33.
# For example, a_00(...) returns aiset_components(...).A[1]. Both 22 and 33
# select entry 3 because these mixed components coincide by spherical symmetry.
# Symbol builds the function/field names; @eval inserts them and defines each
# documented function. QuoteNode(field) inserts the literal :A/:B/:C symbol,
# while kwargs... forwards options such as r_series to aiset_components.
# Each wrapper computes all components before selecting one; when several are
# needed at the same radius, call aiset_components once and reuse its result.
for (i, suffix) in enumerate(("00", "11", "22", "33"))
    index = min(i, 3)
    for tensor in (:a, :b, :c)
        name, field = Symbol(tensor, "_", suffix), Symbol(uppercase(string(tensor)))
        documentation = "Evaluate the $(tensor) tensor's $(suffix) component; see `aiset_components`."
        @eval begin
            @doc $documentation function $name(r, chi, b, ht; kwargs...)
                return getproperty(aiset_components(r, chi, b, ht; kwargs...), $(QuoteNode(field)))[$index]
            end
        end
    end
end

"""
    aiset_relevant(r, chi, b, ht; alpha, kwargs...) -> NTuple{4}

Return the rescaled AISET `A/2 + B - alpha*C` of the relevant conformalon,
i.e. its contribution to `T/b_E`, at radius `r`.

This is the single-field part `A[phi]/2 + B[phi] - alpha*C[phi]` of the
paper's decomposition of the AISET, with the overall factor `b_E` removed.
No dimensional radius conversion or gravitational coupling is applied.

INPUTS
------
r       [Real] Radius; nonnegative and finite.
chi     [Any] Solution for the relevant conformalon phi, see
        `aiset_components`.
b       [Any] Metric jet of `b = f'/(r*f)`, see `aiset_components`.
ht      [Any] Metric jet of `ht = (h-1)/r²`, see `aiset_components`.
alpha   [Real] Dimensionless coefficient `alpha` of the effective action.
kwargs  Keywords passed to `aiset_components`.

OUTPUTS
-------
T  [NTuple{4}] Mixed diagonal components `(T00, T11, T22, T33)`, with
   `T33 = T22`.
"""
function aiset_relevant(r, chi, b, ht; alpha, kwargs...)
    v = aiset_components(r, chi, b, ht; kwargs...)
    result = ntuple(i -> v.A[i]/2 + v.B[i] - alpha*v.C[i], 3)
    return (result..., result[3])
end

"""
    aiset_marginal(r, chi, b, ht; alpha, kwargs...) -> NTuple{4}

Return the rescaled AISET `A/2 + (1-alpha)*C` of the marginal conformalon
at radius `r`.

The paper's marginal part `b_W*(A[psi]/(2(1-alpha)^2) + C[psi]/(1-alpha))`
equals `b_E*bw_tilde*(A[psi]/2 + (1-alpha)*C[psi])` with
`bw_tilde = b_W/(b_E*(1-alpha)^2)`. This function returns the bracket, so it
stays finite at `alpha = 1`. No dimensional radius conversion or
gravitational coupling is applied.

INPUTS
------
r       [Real] Radius; nonnegative and finite.
chi     [Any] Solution for the marginal conformalon psi, see
        `aiset_components`.
b       [Any] Metric jet of `b = f'/(r*f)`, see `aiset_components`.
ht      [Any] Metric jet of `ht = (h-1)/r²`, see `aiset_components`.
alpha   [Real] Dimensionless coefficient `alpha` of the effective action.
kwargs  Keywords passed to `aiset_components`.

OUTPUTS
-------
T  [NTuple{4}] Mixed diagonal components `(T00, T11, T22, T33)`, with
   `T33 = T22`.
"""
function aiset_marginal(r, chi, b, ht; alpha, kwargs...)
    v = aiset_components(r, chi, b, ht; kwargs...)
    result = ntuple(i -> v.A[i]/2 + (1-alpha)*v.C[i], 3)
    return (result..., result[3])
end

"""
    calculate_aiset(r, chi, b, ht; alpha, bw_tilde=0, chi_marginal=nothing,
                    marginal_phi_series=nothing, kwargs...) -> NTuple{4}

Return the two-field AISET rescaled by `b_E`, i.e. `T/b_E`, at radius `r`.

The result is `aiset_relevant(phi) + bw_tilde*aiset_marginal(psi)` with the
dimensionless `bw_tilde = b_W/(b_E*(1-alpha)^2)`. This reproduces the
paper's decomposition of the AISET divided by `b_E`. The marginal part is
only evaluated if `chi_marginal` is supplied and `bw_tilde` is nonzero. No
dimensional radius conversion or gravitational coupling is applied.

INPUTS
------
r                    [Real] Radius; nonnegative and finite.
chi                  [Any] Solution for the relevant conformalon phi, see
                     `aiset_components`.
b                    [Any] Metric jet of `b = f'/(r*f)`, see
                     `aiset_components`.
ht                   [Any] Metric jet of `ht = (h-1)/r²`, see
                     `aiset_components`.
alpha                [Real] Dimensionless coefficient `alpha` of the
                     effective action.
bw_tilde             [Real](0) Dimensionless coupling
                     `b_W/(b_E*(1-alpha)^2)` of the marginal field.
chi_marginal         [Any](nothing) Solution for the marginal conformalon
                     psi.
marginal_phi_series  [Union{Nothing,Tuple}](nothing) Cached Laurent
                     coefficients of the marginal field.
kwargs               Keywords passed to `aiset_components` for each field.

OUTPUTS
-------
T  [NTuple{4}] Components `(T00, T11, T22, T33)` of `T/b_E`, with
   `T33 = T22`.
"""
function calculate_aiset(r, chi, b, ht; alpha, bw_tilde=0,
                         chi_marginal=nothing, marginal_phi_series=nothing,
                         kwargs...)
    result = aiset_relevant(r, chi, b, ht; alpha, kwargs...)
    if !isnothing(chi_marginal) && !iszero(bw_tilde)
        options = merge((; kwargs...), (; phi_series=marginal_phi_series))
        w = aiset_marginal(r, chi_marginal, b, ht; alpha, options...)
        result = result .+ bw_tilde .* w
    end
    return result
end

for (i, suffix) in enumerate(("00", "11", "22", "33"))
    name = Symbol("aiset_", suffix)
    @eval $name(r, chi, b, ht; kwargs...) = calculate_aiset(r, chi, b, ht; kwargs...)[$i]
end
