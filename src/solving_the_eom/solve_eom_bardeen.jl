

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
    aux_initial_at_large_rho(phi_coeff_vec, rho_max, rs, alpha_qft) -> Vector{Float64}

Evaluate the analytic Schwarzschild exterior solution and its first three
derivatives at `rho_max`, and convert them to the auxiliary state `(chi,
chi', chi'', chi''')`, with `chi(rho) = rho*varphi(rho)`.

Unlike the Tolman VII stellar surface, the Bardeen metric is regular and
smooth for every `rho >= 0`: it only approaches Schwarzschild asymptotically
as `rho -> infinity`, with no matter shell and therefore no discontinuity to
match across. So, unlike [`aux_initial_at_boundary`](@ref), this function
does not need `cr`, `h_boundary`, `e_inside` or `eprime_inside`: the
auxiliary state is simply continuous with its analytic exterior value at
`rho_max`, which becomes exact only in the `rho_max -> infinity` limit.

INPUTS
------
phi_coeff_vec  [AbstractVector{<:Real}] Four homogeneous exterior
               coefficients `(varphi_infinity, varphi_q, varphi_horizon,
               varphi_constant)`.
rho_max        [Real] Large radius at which the Bardeen metric is assumed
               to closely approximate Schwarzschild.
rs             [Real] Dimensionless Schwarzschild radius, `rs = 2c`.
alpha_qft      [Real] Exterior source parameter.

OUTPUTS
-------
state  [Vector{Float64}] `(chi, chi', chi'', chi''')` at `rho_max`.
"""
function aux_initial_at_large_rho(phi_coeff_vec, rho_max::Real, rs::Real, alpha_qft::Real)
    phi, dphi, ddphi, dddphi = phi_ss_general(rho_max, rs, phi_coeff_vec, alpha_qft)

    chi = rho_max * phi
    dchi = phi + rho_max * dphi
    ddchi = 2dphi + rho_max * ddphi
    dddchi = 3ddphi + rho_max * dddphi

    return [chi, dchi, ddchi, dddchi]
end

"""
    solve_conformalon_inwards(
        equ_type, exterior_coeffs, bd, rho_max, alpha_qft, algorithm=RK4();
        kwargs...,
    ) -> AuxiliaryEomSolution

Solve the interior conformalon auxiliary equation on a Bardeen background and
package the result together with the analytic exterior solution, integrating
inward from a large radius `rho_max` to the regular core `rho = 0`.

The equation selected by `equ_type` is integrated inward from `rho_max`
(where the Bardeen metric is assumed to closely approximate Schwarzschild)
to `rho = 0`. As there is no stellar surface or matter shell for the Bardeen
background, there is no boundary discontinuity to match across: `cr`,
`h_boundary`, `e_inside` and `eprime_inside` are all fixed to benign
placeholder values (`0.0`) in the returned [`AuxiliaryEomSolution`](@ref),
which are only meaningful for the Tolman VII stellar-surface matching.

INPUTS
------
equ_type          [ConformalonSourceKind] Equation type to solve.
exterior_coeffs   [AbstractVector{<:Real}] Coefficients `(varphi_infinity,
                  varphi_q, varphi_h, varphi_c)` of the analytic exterior
                  solution.
bd                [Bardeendl] Bardeen background spacetime.
rho_max           [Real] Large radius at which the exterior solution is
                  imposed as the initial condition for the inward
                  integration.
alpha_qft         [Real] Anomaly ratio `alpha = -b_F/b_E`.
algorithm         [SciMLBase.AbstractODEAlgorithm](RK4()) Algorithm
                  passed to `solve`.
kwargs            [Vararg] Forwarded to `solve`, e.g. (`reltol`, `abstol`, `dt`).

OUTPUTS
-------
solution  [AuxiliaryEomSolution] Bundled interior solution together with
              everything needed to evaluate the exterior solution and
              inspect the core coefficients, see
              [`AuxiliaryEomSolution`](@ref).
"""
function solve_conformalon_inwards(
    equ_type::ConformalonSourceKind,
    exterior_coeffs,
    bd::Bardeendl,
    rho_max::Real,
    alpha_qft::Real,
    algorithm=RK4();
    kwargs...,
)
    rhs! = if equ_type === RelevantInhomogeneous
        (du, u, _, rho) -> bardeen_eom_relevant_conformalon!(du, u, (bd, alpha_qft), rho)
    elseif equ_type === MarginalInhomogeneous
        (du, u, _, rho) -> bardeen_eom_marginal_conformalon!(du, u, (bd, alpha_qft), rho)
    elseif equ_type === Homogeneous
        (du, u, _, rho) -> bardeen_eom_conformalon_homogeneous!(du, u, (bd, alpha_qft), rho)
    else
        throw(ArgumentError("unsupported ConformalonSourceKind: $(equ_type)"))
    end

    # The analytic exterior includes (1 - alpha) times the particular solution.
    # Homogeneous modes must omit that term in both matching and evaluation.
    exterior_alpha = equ_type === Homogeneous ? 1.0 : alpha_qft
    rs = bd.rs
    interior_solution = solve_initial_value_problem_from_large_rho(
        rhs!, exterior_coeffs, rho_max, rs, exterior_alpha, algorithm; kwargs...,
    )
    SciMLBase.successful_retcode(interior_solution) && interior_solution.t[end] == 0.0 ||
        error("Bardeen integration did not reach the core successfully: $(interior_solution.retcode)")

    boundary_interior_state = collect(Float64, interior_solution(rho_max))
    boundary_exterior_state = collect(Float64, phi_ss_general(rho_max, rs, exterior_coeffs, exterior_alpha))

    chi_vec_at0 = collect(Float64, interior_solution(0.0))
    core_coeffs = extract_coeffs_at_core(chi_vec_at0)

    return AuxiliaryEomSolution(
        interior_solution,
        equ_type,
        collect(Float64, exterior_coeffs),
        collect(Float64, core_coeffs),
        rs,
        Float64(alpha_qft),
        0.0, # cr: no boundary matching for the Bardeen background
        0.0, # h_boundary: no boundary matching for the Bardeen background
        0.0, # energy_inside: no matter shell for the Bardeen background
        0.0, # energy_prime_inside: no matter shell for the Bardeen background
        boundary_interior_state,
        boundary_exterior_state,
    )
end

"""
    solve_initial_value_problem_from_large_rho(
        ode_function, basis_coefficients::AbstractVector{<:Real},
        rho_max::Real, rs::Real, alpha_qft::Real,
        algorithm::SciMLBase.AbstractODEAlgorithm=RK4(); kwargs...,
    ) -> SciMLBase.AbstractODESolution

Impose the analytic Schwarzschild exterior solution at a large radius
`rho_max` as the initial condition, then integrate the auxiliary state
inward to the regular Bardeen core at `rho = 0`.

The auxiliary state `u = [chi, chi', chi'', chi''']` is integrated from
`rho_max` to `rho = 0`, where `chi = rho*varphi`. The initial state at
`rho_max` is computed by [`aux_initial_at_large_rho`](@ref) from the
exterior coefficients; unlike the Tolman VII case there is no discontinuity
to match, as the Bardeen background has no matter shell.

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
rho_max              [Real] Large radius at which the Bardeen metric is
                       assumed to closely approximate Schwarzschild. The
                       exterior evaluation requires `rho_max > rs`.
rs                   [Real] Schwarzschild radius of the total mass,
                       `rs = 2c`.
alpha_qft            [Real] Exterior source parameter.
algorithm            [SciMLBase.AbstractODEAlgorithm](RK4()) ODE
                       solver.
kwargs               [Vararg] Forwarded unchanged to `solve`, for
                       example `reltol`, `abstol`, `dt`, `adaptive`,
                       `dtmax`, `saveat`, or `dense`.

OUTPUTS
-------
solution  [SciMLBase.AbstractODESolution] Raw SciML ODE solution, with
              integration interval `(rho_max, 0.0)`. Saved radii and
              interpolation availability depend on the solver keywords.
              Check `SciMLBase.successful_retcode(solution)` before
              using the result: this wrapper does not turn an
              unsuccessful solver return code into an exception or
              guarantee that integration reached the core.
"""
function solve_initial_value_problem_from_large_rho(
    ode_function::F,
    basis_coefficients::AbstractVector{<:Real},
    rho_max::Real,
    rs::Real,
    alpha_qft::Real,
    algorithm::SciMLBase.AbstractODEAlgorithm=RK4();
    kwargs...,
) where {F}
    length(basis_coefficients) == 4 ||
        throw(ArgumentError("basis_coefficients must contain exactly four values"))
    0 < rs < rho_max ||
        throw(ArgumentError("rho_max must satisfy rho_max > rs > 0"))

    large_rho_boundary = aux_initial_at_large_rho(basis_coefficients, rho_max, rs, alpha_qft)

    problem = ODEProblem(ode_function, large_rho_boundary, (Float64(rho_max), 0.0))
    return solve(problem, algorithm; kwargs...)
end
