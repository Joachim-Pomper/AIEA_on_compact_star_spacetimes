# This file assumes the following symbols from `code_base/solving_the_eom/`
# are already in scope (e.g. via `include`), and are not defined here:
#
#   - `AuxiliaryEomSolution` (struct) and its fields
#     `interior_solution`, `kind`, `alpha_qft`, `schwarzschild_radius`,
#     and `exterior_coeffs` -- from `solve_eom.jl`.
#   - `Homogeneous`, a value of the `ConformalonSourceKind` enum --
#     from `solve_eom.jl`.
#   - `phi_ss_general` -- from `eom_intial_conditions.jl`.
#   - Assumes `using Plots` and `plotly()` were executed. 

# Fixed categorical color order (never cycled/reassigned by content), the
# first slots of the validated default palette (blue, orange, aqua, yellow).
const CHI_PLOT_SERIES_COLORS = ("#2a78d6", "#eb6834", "#1baf7a", "#eda100")

"""
    conformalon_derivative(sol, rho, order=0) -> Real

Evaluate the `order`-th radial derivative of the conformalon `varphi` at
`rho`.

For `0 < rho <= 1` the interpolated interior state `chi = rho*varphi` is
converted to `varphi` and its derivatives; for `rho > 1` the analytic
exterior solution is evaluated directly. At `rho = 0` this function
throws a `DomainError`, since evaluation there requires a separate core
limit and the field may be singular.

INPUTS
------
sol        [AuxiliaryEomSolution] Solved conformalon, see
              [`AuxiliaryEomSolution`](@ref).
rho        [Real] Radius at which to evaluate.
order      [Integer](0) Derivative order, `0 <= order <= 3`.
rho_thresh [Real] Boundary for rho, at which we assume Schwarzschild valid

OUTPUTS
-------
derivative  [Real] The `order`-th radial derivative of `varphi` at `rho`.

    conformalon_derivative(sol, rho::AbstractVector{<:Real}, order=0)
        -> Vector{<:Real}

Broadcast form, evaluating the same quantity at each radius in `rho` and
returning a `Vector`.
"""
function conformalon_derivative(
    sol::AuxiliaryEomSolution, 
    rho::Real, 
    order::Integer=0, 
    rho_thresh::Real=1.0,
    )
    0 <= order <= 3 || throw(ArgumentError("order must be between 0 and 3, got $(order)"))
    rho > 0 || throw(DomainError(rho, "conformalon derivatives require rho > 0; use a core limit at rho = 0"))
    if rho <= rho_thresh
        chi_derivatives = sol.interior_solution(rho)
        inv_rho = inv(rho)
        derivative = chi_derivatives[1] * inv_rho
        for n in 1:order
            derivative = (chi_derivatives[n + 1] - n * derivative) * inv_rho
        end
        return derivative
    else
        exterior_alpha = sol.equ_type === Homogeneous ? 1.0 : sol.alpha_qft
        return phi_ss_general(rho, sol.schwarzschild_radius, sol.exterior_coeffs, exterior_alpha)[order + 1]
    end
end

function conformalon_derivative(
    sol::AuxiliaryEomSolution, 
    rho::AbstractVector{<:Real}, 
    order::Integer=0, 
    rho_thresh::Real=1.0,
    )
    return [conformalon_derivative(sol, r, order, rho_thresh) for r in rho]
end

"""
    auxiliary_field_derivative(sol, rho, order=0) -> Real

Evaluate the `order`-th radial derivative of the auxiliary field
`chi(rho) = rho*varphi(rho)` at `rho`, on the interior and exterior
alike.

For `rho <= 1` this is dense interpolation of the numerical interior
solution, which already solves for `chi` directly. For `rho > 1` the
analytic exterior solution is converted from `varphi` to `chi` via the
product rule (`chi^(n) = rho*varphi^(n) + n*varphi^(n-1)` for `n >= 1`).
The two agree at `rho = 1` up to the matching discontinuities allowed at
second and third order (see the boundary-matching discussion in the
paper); at zeroth and first order `chi` is continuous by construction.

INPUTS
------
sol        [AuxiliaryEomSolution] Solved conformalon, see
              [`AuxiliaryEomSolution`](@ref).
rho        [Real] Radius at which to evaluate.
order      [Integer](0) Derivative order, `0 <= order <= 3`.
rho_thresh [Real] Boundary for rho, at which we assume Schwarzschild valid

OUTPUTS
-------
derivative  [Real] The `order`-th radial derivative of `chi` at `rho`.

    auxiliary_field_derivative(sol, rho::AbstractVector{<:Real}, order=0)
        -> Vector{<:Real}

Broadcast form, evaluating the same quantity at each radius in `rho` and
returning a `Vector`.
"""
function auxiliary_field_derivative(
    sol::AuxiliaryEomSolution, 
    rho::Real, 
    order::Integer=0,
    rho_thresh::Real=1.0,
    )
    0 <= order <= 3 || throw(ArgumentError("order must be between 0 and 3, got $(order)"))
    rho <= rho_thresh && return sol.interior_solution(rho)[order + 1]

    return _exterior_auxiliary_field_derivative(sol, rho, order)
end

function _exterior_auxiliary_field_derivative(sol::AuxiliaryEomSolution, rho::Real, order::Integer)
    exterior_alpha = sol.equ_type === Homogeneous ? 1.0 : sol.alpha_qft
    varphi_derivatives = phi_ss_general(
        rho, sol.schwarzschild_radius, sol.exterior_coeffs, exterior_alpha
    )
    order == 0 && return rho * varphi_derivatives[1]
    return rho * varphi_derivatives[order + 1] + order * varphi_derivatives[order]
end

function auxiliary_field_derivative(
    sol::AuxiliaryEomSolution, 
    rho::AbstractVector{<:Real}, 
    order::Integer=0,
    rho_thresh::Real=1.0,
    )
    return [auxiliary_field_derivative(sol, r, order, rho_thresh) for r in rho]
end

"""
    plot_chi_solutions(
        labeled_solutions;
        rho_max=2.0, rho_match=1.0, n_points=400, legend_position=:rt,
        figure_size=(900, 500), diff_degree=0, ylim_value=nothing, title=nothing,
    ) -> Plots.Plot

Plot the `diff_degree`-th radial derivative of the auxiliary field
`chi(rho) = rho*varphi(rho)` for one or more solutions in a single panel.

The plot spans `rho = 0` to `rho = rho_max`, covering both the interior
(numerical) and exterior (analytic) solution, with the matching radius
`rho_match` marked by a vertical reference line. This generalizes beyond
the Tolman VII stellar surface (`rho_match = 1`, the default): for a
background like Bardeen, which has no matter shell, `rho_match` is instead
the large radius at which the exterior Schwarzschild solution was imposed
as an (approximate) initial condition, see [`solve_conformalon_inwards`
for `Bardeendl`](@ref). The notebook selects the plotting backend with
`Plots.plotly()`. When the boundary values differ beyond numerical
tolerance (`atol=rtol=1e-8`), a filled circle marks the interior value and
an open circle the exterior value.

INPUTS
------
labeled_solutions  [Any] Collection of `label => solution` pairs, e.g.
                      `["relevant" => relevant_inhomogeneous_solution,
                      "marginal" => marginal_inhomogeneous_solution]`.
                      At most `length(CHI_PLOT_SERIES_COLORS)` series
                      are supported.
rho_max            [Real](2.0) Upper radius bound of the plot.
rho_match          [Real](1.0) Radius at which the interior (numerical)
                      and exterior (analytic Schwarzschild) solutions
                      meet; `1.0` for the Tolman VII stellar surface, or
                      a large radius for a background like Bardeen with
                      no exact boundary.
n_points           [Integer](400) Total samples, split equally between
                      interior and exterior when rho_max > rho_match (the
                      exterior gets the extra sample for odd counts). Both
                      segments include rho = rho_match and are plotted
                      separately.
legend_position    [Symbol](:rt) Legend corner: `:rt`, `:lt`, `:rb`, or
                      `:lb`.
figure_size        [Tuple]((900, 500)) Figure size in pixels,
                      `(width, height)`.
diff_degree        [Integer](0) Derivative order plotted,
                      `0 <= diff_degree <= 3`.
ylim_value         [Union{Nothing,Tuple}](nothing) Fixed `(low, high)`
                      y-axis limits; `nothing` leaves them on
                      auto-scale.
title              [Union{Nothing,AbstractString}](nothing) Custom plot
                      title; `nothing` uses the default title for the
                      derivative order. An empty string hides the title.

OUTPUTS
-------
figure  [Plots.Plot] The assembled figure.
"""
function plot_chi_solutions(
    labeled_solutions;
    rho_max::Real=2.0,
    rho_match::Real=1.0,
    n_points::Integer=400,
    legend_position=:rt,
    figure_size=(900, 500),
    diff_degree=0,
    ylim_value=nothing,
    title::Union{Nothing,AbstractString}=nothing,
)
    length(labeled_solutions) <= length(CHI_PLOT_SERIES_COLORS) || throw(ArgumentError(
        "plot_chi_solutions supports at most $(length(CHI_PLOT_SERIES_COLORS)) series"
    ))

    0 <= diff_degree <= 3 || throw(ArgumentError("diff_degree must be between 0 and 3"))
    rho_max > 0 || throw(ArgumentError("rho_max must be positive"))
    min_points = rho_max > rho_match ? 4 : 2
    n_points >= min_points || throw(ArgumentError("n_points must be at least $(min_points)"))
    n_inside = rho_max > rho_match ? n_points ÷ 2 : n_points
    interior_rhos = range(0.0, min(rho_match, rho_max); length=n_inside)
    exterior_rhos = rho_max > rho_match ? range(rho_match, rho_max; length=n_points - n_inside) : nothing

    legend_location = get(Dict(:rt => :topright, :lt => :topleft,
        :rb => :bottomright, :lb => :bottomleft), legend_position, legend_position)
    derivative_marks = repeat("′", diff_degree)
    figure = Plots.plot(;
        size=figure_size,
        xlabel="ρ",
        ylabel="χ(ρ)",
        title=isnothing(title) ? "Conformalon auxiliary field χ" * derivative_marks : title,
        legend=legend_location,
        legend_title=diff_degree == 0 ? "χ = ρφ" : "χ$derivative_marks = (ρφ)$derivative_marks",
    )

    for (index, (label, solution)) in enumerate(labeled_solutions)
        chi_values = auxiliary_field_derivative(solution, interior_rhos, diff_degree, rho_match)
        Plots.plot!(
            figure, interior_rhos, chi_values;
            label=label, color=CHI_PLOT_SERIES_COLORS[index], linewidth=2,
        )
        if !isnothing(exterior_rhos)
            exterior_values = [_exterior_auxiliary_field_derivative(solution, r, diff_degree) for r in exterior_rhos]
            Plots.plot!(
                figure, exterior_rhos, exterior_values;
                label="", color=CHI_PLOT_SERIES_COLORS[index], linewidth=2,
            )
            if !isapprox(chi_values[end], exterior_values[1]; atol=1e-8, rtol=1e-8)
                color = CHI_PLOT_SERIES_COLORS[index]
                Plots.scatter!(
                    figure, [rho_match], [chi_values[end]];
                    label="", marker=:circle, markersize=5,
                    markercolor=color, markerstrokecolor=color,
                )
                Plots.scatter!(
                    figure, [rho_match], [exterior_values[1]];
                    label="", marker=:circle, markersize=5,
                    markercolor=figure[1][:background_color_inside],
                    markerstrokecolor=color, markerstrokewidth=2,
                )
            end
        end
    end

    Plots.vline!(
        figure, [rho_match];
        color=:gray, linestyle=:dash, linewidth=1.5, label="matching radius (ρ = $(rho_match))",
    )
    isnothing(ylim_value) || Plots.ylims!(figure, ylim_value)

    return figure
end


"""
    plot_phi_solutions(
        labeled_solutions;
        rho_max=2.0, rho_match=1.0, rho_cutoff=1e-3, n_points=400,
        legend_position=:rt, figure_size=(900, 500), diff_degree=0,
        ylim_value=nothing, title=nothing,
    ) -> Plots.Plot

Plot `phi = chi/rho` or its radial derivatives through order three.
Accepts the same solution pairs and styling options as [`plot_chi_solutions`](@ref).
The additional `rho_cutoff` sets the smallest sampled and displayed radius;
require `0 < rho_cutoff < rho_max`. Increase it to exclude the region where
inverse powers of rho amplify numerical errors. A physical core singularity
is not removed by this cutoff.

Interior derivatives use [`conformalon_derivative`](@ref), with the recurrence
`phi^(n) = (chi^(n) - n*phi^(n-1))/rho`, starting from `phi = chi/rho`.
Exterior derivatives come directly from the analytic Schwarzschild solution.
When the plotted interval crosses `rho_match`, the two segments are sampled
separately (both include the boundary), and unequal boundary values are marked
as in `plot_chi_solutions`. Intervals entirely inside or outside are supported.
No solution is evaluated below `rho_cutoff`.

# Example
```julia
plot_phi_solutions(["relevant" => relevant_inhomogeneous_solution];
    rho_cutoff=0.05, rho_match=50.0, rho_max=20.0, diff_degree=1)
```
"""
function plot_phi_solutions(
    labeled_solutions;
    rho_max::Real=2.0,
    rho_cutoff::Real=1e-3,
    rho_match::Real=1.0,
    n_points::Integer=400,
    legend_position=:rt,
    figure_size=(900, 500),
    diff_degree=0,
    ylim_value=nothing,
    title::Union{Nothing,AbstractString}=nothing,
)
    length(labeled_solutions) <= length(CHI_PLOT_SERIES_COLORS) || throw(ArgumentError(
        "plot_phi_solutions supports at most $(length(CHI_PLOT_SERIES_COLORS)) series"
    ))

    0 <= diff_degree <= 3 || throw(ArgumentError("diff_degree must be between 0 and 3"))
    isfinite(rho_max) && isfinite(rho_cutoff) && 0 < rho_cutoff < rho_max ||
        throw(ArgumentError("require finite radii with 0 < rho_cutoff < rho_max"))
    isfinite(rho_match) && rho_match > 0 ||
        throw(ArgumentError("rho_match must be finite and positive"))
    split_domain = rho_cutoff < rho_match < rho_max
    min_points = split_domain ? 4 : 2
    n_points >= min_points || throw(ArgumentError("n_points must be at least $(min_points)"))
    n_inside = split_domain ? n_points ÷ 2 : n_points
    interior_rhos = rho_cutoff < rho_match ?
        range(rho_cutoff, min(rho_match, rho_max); length=n_inside) : nothing
    exterior_rhos = rho_max > rho_match ?
        range(max(rho_cutoff, rho_match), rho_max;
            length=split_domain ? n_points - n_inside : n_points) : nothing

    legend_location = get(Dict(:rt => :topright, :lt => :topleft,
        :rb => :bottomright, :lb => :bottomleft), legend_position, legend_position)
    derivative_marks = repeat("′", diff_degree)
    figure = Plots.plot(;
        size=figure_size,
        xlabel="ρ",
        ylabel="φ$(derivative_marks)(ρ)",
        xlims=(rho_cutoff, rho_max),
        title=isnothing(title) ? "Conformalon field φ" * derivative_marks : title,
        legend=legend_location,
        legend_title=diff_degree == 0 ? "φ = χ/ρ" : "φ$derivative_marks = (χ/ρ)$derivative_marks",
    )

    for (index, (label, solution)) in enumerate(labeled_solutions)
        phi_values = isnothing(interior_rhos) ? nothing :
            conformalon_derivative(solution, interior_rhos, diff_degree, rho_match)
        if !isnothing(interior_rhos)
            Plots.plot!(
                figure, interior_rhos, phi_values;
                label=label, color=CHI_PLOT_SERIES_COLORS[index], linewidth=2,
            )
        end
        if !isnothing(exterior_rhos)
            exterior_values = [conformalon_derivative(solution, r, diff_degree, 0.0) for r in exterior_rhos]
            Plots.plot!(
                figure, exterior_rhos, exterior_values;
                label=isnothing(interior_rhos) ? label : "", color=CHI_PLOT_SERIES_COLORS[index], linewidth=2,
            )
            if split_domain && !isapprox(phi_values[end], exterior_values[1]; atol=1e-8, rtol=1e-8)
                color = CHI_PLOT_SERIES_COLORS[index]
                Plots.scatter!(
                    figure, [rho_match], [phi_values[end]];
                    label="", marker=:circle, markersize=5,
                    markercolor=color, markerstrokecolor=color,
                )
                Plots.scatter!(
                    figure, [rho_match], [exterior_values[1]];
                    label="", marker=:circle, markersize=5,
                    markercolor=figure[1][:background_color_inside],
                    markerstrokecolor=color, markerstrokewidth=2,
                )
            end
        end
    end

    if rho_cutoff <= rho_match <= rho_max
        Plots.vline!(
            figure, [rho_match];
            color=:gray, linestyle=:dash, linewidth=1.5,
            label="matching radius (ρ = $(rho_match))",
        )
    end
    isnothing(ylim_value) || Plots.ylims!(figure, ylim_value)

    return figure
end
