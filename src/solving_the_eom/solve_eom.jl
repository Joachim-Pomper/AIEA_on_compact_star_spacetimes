
"""
    ConformalonSourceKind

Which source term the interior auxiliary equation was solved with.

VALUES
------
RelevantInhomogeneous  The relevant conformalon `varphi`, sourced by
                          `(E - 2/3 Box R) - alpha*F` (`cr = -1/3`).
MarginalInhomogeneous  The marginal conformalon `psi`, sourced by
                          `(1 - alpha)*F` (`cr = 0`).
Homogeneous            The homogeneous equation shared by both
                          fields, i.e. with the source term dropped
                          entirely (`cr = 0`).
"""
@enum ConformalonSourceKind begin
    RelevantInhomogeneous
    MarginalInhomogeneous
    Homogeneous
end

"""
    AuxiliaryEomSolution{S}

Container bundling the numerical interior solution of the conformalon
auxiliary equation `chi(rho) = rho*varphi(rho)` with everything needed to
also evaluate the analytic exterior (Schwarzschild) solution `varphi(rho)`
for `rho > 1`, and to inspect the matching of the two across the stellar
surface `rho = 1`.

FIELDS
------
interior_solution        [S] Dense `ODESolution` of `(chi, chi', chi'',
                         chi''')`, integrated inward from `rho = 1`
                         to `rho = 0`.
equ_type                 [ConformalonSourceKind] Which equation was
                         solved, see [`ConformalonSourceKind`](@ref).
exterior_coeffs          [Vector{Float64}] Coefficients
                         `(varphi_infinity, varphi_q, varphi_h,
                         varphi_c)` of the analytic exterior
                         solution, ordered as in `phi_hom_mat`.
core_coeffs              [Vector{Float64}] Coefficients `(c_-1, c_0, c_1, c_2)`
                         of the taylor expansion of the conformalon at `rho=0`
                         varphi_c)` of the analytic exterior
                         solution, ordered as in `phi_hom_mat`.
schwarzschild_radius     [Float64] Dimensionless Schwarzschild radius
                         `rs` entering the exterior solution.
alpha_qft                [Float64] Anomaly ratio `alpha = -b_F/b_E`.
cr                       [Float64] Coefficient of the box-R term used
                         in the boundary matching condition.
h_boundary               [Float64] Metric function `h` at the stellar
                         surface `rho = 1`.
energy_inside            [Float64] Energy density just inside the
                         boundary (`rho = 1^-`).
energy_prime_inside      [Float64] Radial derivative of the energy
                         density just inside the boundary.
boundary_interior_state  [Vector{Float64}] `(chi, chi', chi'', chi''')`
                         just inside the boundary (`rho = 1^-`),
                         i.e. the initial condition handed to the
                         ODE solver.
boundary_exterior_state  [Vector{Float64}] `(varphi, varphi', varphi'',
                         varphi''')` at `rho = 1`, evaluated from
                         the analytic exterior solution.
"""
struct AuxiliaryEomSolution{S<:SciMLBase.AbstractODESolution}
    interior_solution::S
    equ_type::ConformalonSourceKind
    exterior_coeffs::Vector{Float64}
    core_coeffs::Vector{Float64}
    schwarzschild_radius::Float64
    alpha_qft::Float64
    cr::Float64
    h_boundary::Float64
    energy_inside::Float64
    energy_prime_inside::Float64
    boundary_interior_state::Vector{Float64}
    boundary_exterior_state::Vector{Float64}
end

"""
    solve_conformalon_inwards(
        equ_type, exterior_coeffs, tvii, rs, cr, alpha_qft,
        h_boundary, e_inside, eprime_inside, algorithm=RK4(); kwargs...,
    ) -> ConformalonSolution

Solve the interior conformalon auxiliary equation and package the result
together with the analytic exterior solution, integrating inwards.

The equation selected by `equ_type` is integrated inward from the stellar
surface (`rho = 1`) to the core (`rho = 0`). The result is bundled into a
[`ConformalonSolution`](@ref) together with everything needed to also
evaluate the analytic exterior (Schwarzschild) solution and to inspect the
matching of interior and exterior across the stellar surface.

INPUTS
------
equ_type              [ConformalonSourceKind] Equation type to solve
exterior_coeffs   [Vector{Float64}] Coefficients `(varphi_infinity,
                  varphi_q, varphi_h, varphi_c)` of the analytic exterior 
                  solution.
tvii              [TolmanVIIdl] Tolman VII background spacetime.
rs                [Real] Dimensionless Schwarzschild radius.
cr                [Real] Coefficient of the box-R term used in the
                  boundary matching condition.
alpha_qft         [Real] Anomaly ratio `alpha = -b_F/b_E`.
h_boundary        [Real] Metric function `h` at the surface `rho=1`.
e_inside          [Real] Energy density just inside the boundary.
eprime_inside     [Real] Radial derivative of the energy density
                  just inside the boundary.
algorithm         [SciMLBase.AbstractODEAlgorithm](RK4()) Algorithm
                  passed to `solve`.
kwargs            [Vararg] Forwarded to `solve` e.g. (`reltol`, `abstol`, `dt`).

OUTPUTS
-------
solution  [ConformalonSolution] Bundled interior solution together with
              everything needed to evaluate the exterior solution and
              inspect the boundary matching, see
              [`ConformalonSolution`](@ref).
"""
function solve_conformalon_inwards(
    equ_type::ConformalonSourceKind,
    exterior_coeffs,
    tvii::TolmanVIIdl,
    rs::Real,
    cr::Real,
    alpha_qft::Real,
    h_boundary::Real,
    e_inside::Real,
    eprime_inside::Real,
    algorithm=RK4();
    kwargs...,
)
    rhs! = if equ_type === RelevantInhomogeneous
        (du, u, _, rho) -> tolmanvii_eom_relevant_conformalon!(du, u, (tvii, alpha_qft), rho)
    elseif equ_type === MarginalInhomogeneous
        (du, u, _, rho) -> tolmanvii_eom_marginal_conformalon!(du, u, (tvii, alpha_qft), rho)
    elseif equ_type === Homogeneous
        (du, u, _, rho) -> tolmanvii_eom_conformalon_homogeneous!(du, u, (tvii, alpha_qft), rho)
    else
        throw(ArgumentError("unsupported ConformalonSourceKind: $(equ_type)"))
    end

    # The analytic exterior includes (1 - alpha) times the particular solution.
    # Homogeneous modes must omit that term in both matching and evaluation.
    exterior_alpha = equ_type === Homogeneous ? 1.0 : alpha_qft
    interior_solution = solve_initial_value_problem_inwards(
        rhs!, exterior_coeffs, rs, cr, exterior_alpha,
        h_boundary, e_inside, eprime_inside, algorithm; kwargs...,
    )

    boundary_interior_state = collect(Float64, interior_solution(1.0))
    boundary_exterior_state = collect(Float64, phi_ss_general(1.0, rs, exterior_coeffs, exterior_alpha))

    chi_vec_at0 = collect(Float64, interior_solution(0.0))
    core_coeffs = extract_coeffs_at_core(chi_vec_at0)

    return AuxiliaryEomSolution(
        interior_solution,
        equ_type,
        collect(Float64, exterior_coeffs),
        collect(Float64, core_coeffs),
        Float64(rs),
        Float64(alpha_qft),
        Float64(cr),
        Float64(h_boundary),
        Float64(e_inside),
        Float64(eprime_inside),
        boundary_interior_state,
        boundary_exterior_state,
    )
end

"""
    solve_initial_value_problem_inwards(
        ode_function, basis_coefficients::AbstractVector{<:Real},
        rs::Real, cr::Real, alpha_qft::Real, h_boundary::Real,
        e_inside::Real, eprime_inside::Real,
        algorithm::SciMLBase.AbstractODEAlgorithm=RK4(); kwargs...,
    ) -> SciMLBase.AbstractODESolution

Match an analytic Schwarzschild exterior solution to the stellar surface,
then integrate the auxiliary state inward to the stellar core.

The auxiliary state `u = [chi, chi', chi'', chi''']` is integrated from
dimensionless radius `rho = 1` to `rho = 0`, where `chi = rho*varphi`. The
boundary state at `rho = 1` is computed by [`aux_initial_at_boundary`]
(@ref) from the exterior coefficients and background quantities passed
in.

INPUTS
------
ode_function         [Any] SciML-compatible callable, either in-place
                       `f!(du, u, p, rho)` or out-of-place `f(u, p, rho)`.
                       No parameter object is supplied to `ODEProblem`,
                       so `p` is `SciMLBase.NullParameters()`; capture
                       background parameters in a closure or callable
                       struct. The callable type is preserved by the
                       type parameter `F`.
basis_coefficients   [AbstractVector{<:Real}] Exactly four homogeneous
                       exterior coefficients in the order
                       `(varphi_infinity, varphi_q, varphi_horizon,
                       varphi_constant)`.
rs                   [Real] Schwarzschild radius divided by the
                       stellar radius. The exterior surface evaluation
                       requires `0 < rs < 1`.
cr                   [Real] Box-R coefficient for surface matching,
                       conventionally `-1/3` for the relevant
                       inhomogeneous equation and `0` for the marginal
                       or homogeneous equation.
alpha_qft            [Real] Exterior source parameter. 
h_boundary           [Real] Radial metric function `h` at `rho = 1`.
e_inside             [Real] Dimensionless energy density at `rho = 1⁻`.
eprime_inside        [Real] Interior derivative of that density with
                       respect to `rho`, evaluated at `rho = 1⁻`.
algorithm            [SciMLBase.AbstractODEAlgorithm](RK4()) ODE
                       solver.
kwargs               [Vararg] Forwarded unchanged to `solve`, for
                       example `reltol`, `abstol`, `dt`, `adaptive`,
                       `dtmax`, `saveat`, or `dense`.

OUTPUTS
-------
solution  [SciMLBase.AbstractODESolution] Raw SciML ODE solution, with
              integration interval `(1.0, 0.0)`. Saved radii and
              interpolation availability depend on the solver keywords.
              Check `SciMLBase.successful_retcode(solution)` before
              using the result: this wrapper does not turn an
              unsuccessful solver return code into an exception or
              guarantee that integration reached the core.
"""
function solve_initial_value_problem_inwards(
    ode_function::F,
    basis_coefficients::AbstractVector{<:Real},
    rs::Real,
    cr::Real,
    alpha_qft::Real,
    h_boundary::Real,
    e_inside::Real,
    eprime_inside::Real,
    algorithm::SciMLBase.AbstractODEAlgorithm=RK4();
    kwargs...,
) where {F}
    length(basis_coefficients) == 4 ||
        throw(ArgumentError("basis_coefficients must contain exactly four values"))
    0 < rs < 1 ||
        throw(ArgumentError("rs must satisfy 0 < rs < 1"))

    right_boundary = aux_initial_at_boundary(
        basis_coefficients,
        rs,
        cr,
        alpha_qft,
        h_boundary,
        e_inside,
        eprime_inside,
    )

    problem = ODEProblem(ode_function, right_boundary, (1.0, 0.0))
    return solve(problem, algorithm; kwargs...)
end

# ---------------------------------------------------------------------------- #
# Additional checks
# ---------------------------------------------------------------------------- #

"""
    integrated_weyl_square_interior(
        tvii::TolmanVIIdl; n_intervals::Integer=10_000,
    ) -> Float64

Integrate the dimensionless Weyl square over the interior of the Tolman VII
star, i.e. `I_F = int_0^1 rho^2 * F(rho) * sqrt(f(rho)/h(rho)) drho`.

The integral is evaluated with the composite trapezoidal rule on
`n_intervals` equal intervals. The temporal metric function is normalized
to match the Schwarzschild exterior, `f = (1 - 2C) * sin(z)^2 / sin(z1)^2`.
Since `source_cc_fun` already supplies `rho * F`, only one additional factor
of `rho` is required. The integrand vanishes at the regular center, so the
`rho = 0` node does not contribute.

INPUTS
------
tvii         [TolmanVIIdl] Tolman VII background spacetime.
n_intervals  [Integer](10_000) Number of equal trapezoidal intervals on
             `0 <= rho <= 1`. Must be positive.

OUTPUTS
-------
integral  [Float64] Interior Weyl integral `I_F`.
"""
function integrated_weyl_square_interior(tvii::TolmanVIIdl; n_intervals::Integer=10_000)
    n_intervals >= 1 || throw(ArgumentError("n_intervals must be positive"))
    step = 1.0 / n_intervals
    integral = 0.0
    for i in 1:n_intervals
        rho = i * step
        coefficients, _, _, h = tolmanvii_eom_coefficients(tvii, rho)
        sqrt_f = sqrt(ffun(tvii, rho))
        integrand = rho * source_cc_fun(rho, coefficients...) * sqrt_f / sqrt(h)
        weight = i == n_intervals ? 0.5 : 1.0
        integral += weight * integrand
    end
    return step * integral
end

"""
    predict_phi1(
        tvii::TolmanVIIdl, alpha_coeff::Real; n_intervals::Integer=10_000,
    ) -> Float64

Predict the core linear coefficient `phi_1` of the conformalon, assuming
`phi_q = 0` and a vanishing core singular coefficient `c_-1 = 0`.

The prediction is based on the relation
`2sqrt(f(0))*phi_1 + phi_q/(2C) = alpha_coeff*(I_F + 16C^2)/2`,
where `I_F` is the interior Weyl integral and `16C^2` the exterior
contribution. `f(0)` uses the Schwarzschild time normalization. The signed
source coefficient `alpha_coeff` selects the equation: `-alpha_qft` for the
relevant, `1 - alpha_qft` for the marginal and `0` for the homogeneous
equation.

INPUTS
------
tvii         [TolmanVIIdl] Tolman VII background spacetime.
alpha_coeff  [Real] Signed source coefficient of the chosen equation.
n_intervals  [Integer](10_000) Integration resolution, forwarded to
             [`integrated_weyl_square_interior`](@ref).

OUTPUTS
-------
phi_1  [Float64] Predicted core linear coefficient.
"""
function predict_phi1(tvii::TolmanVIIdl, alpha_coeff::Real; n_intervals::Integer=10_000)
    total_weyl = integrated_weyl_square_interior(tvii; n_intervals) + 16tvii.c^2
    sqrt_f0 = sqrt(ffun(tvii, 0.0))
    return alpha_coeff * total_weyl / (4sqrt_f0)
end

"""
    predict_phiq(
        tvii::TolmanVIIdl, alpha_coeff::Real; n_intervals::Integer=10_000,
    ) -> Float64

Predict the exterior coefficient `phi_q` of the conformalon, assuming
`phi_1 = 0` and a vanishing core singular coefficient `c_-1 = 0`.

The prediction uses `phi_q = (2C)*alpha_coeff*(I_F + 16C^2)/2`, which
follows from the relation given in [`predict_phi1`](@ref) with `phi_1 = 0`.
The interior integral `I_F` is computed by
[`integrated_weyl_square_interior`](@ref). As in [`predict_phi1`](@ref),
`alpha_coeff` is `-alpha_qft` for the relevant, `1 - alpha_qft` for the
marginal and `0` for the homogeneous equation.

INPUTS
------
tvii         [TolmanVIIdl] Tolman VII background spacetime.
alpha_coeff  [Real] Signed source coefficient of the chosen equation.
n_intervals  [Integer](10_000) Integration resolution, forwarded to
             [`integrated_weyl_square_interior`](@ref).

OUTPUTS
-------
phi_q  [Float64] Predicted exterior coefficient.
"""
function predict_phiq(tvii::TolmanVIIdl, alpha_coeff::Real; n_intervals::Integer=10_000)
    total_weyl = integrated_weyl_square_interior(tvii; n_intervals) + 16tvii.c^2
    return tvii.c * alpha_coeff * total_weyl
end
