#!/usr/bin/env julia
#
# This script plots the asymptotic coefficients of the  conformalon as 
# functions of the compactness, for two stellar backgrounds :
#   - Tolman VII solution
#   - Constant density (Schwarzschild interior) star
#
# In both cases we assume a vanishing singular core coefficient varphi_{-1} = 0
# and use the resulting linear relation between \varphi_q and \varphi_1 to predict
# one or the other for two different scenarios:
# 1) plot varphi_1 of the solution regular at infinity (varphi_q = 0)
# 2) plot varphi_q of the solution regular at the core (varphi_1 = 0)
#
# The solid lines show this prediction along the Tolman VII compactness-radius
# sequence [1], produced by [2]. The markers show the numerical solutions at the
# 25 stars marked in that sequence, obtained by running [3] once per star and
# background (about 16 s per run, 4 runs in parallel).
#
# Usage:
#   julia plot_coefficients_vs_compactness.jl [--key=value ...]
#
# Recognized keys:
#   mu, b_E, b_F, n_intervals, output_dir
# 
# References
# [1] outputs/data/tolman_vii_compactness_radius_relation.h5
# [2] scripts/tolman_vii_sly4_comparison.jl
# [3] scripts/solve_on_tolmanvii.jl

const REPO_ROOT = normpath(joinpath(@__DIR__, ".."))
pushfirst!(LOAD_PATH, joinpath(REPO_ROOT, ".julia-env"))

using OrdinaryDiffEqLowOrderRK
using HDF5
using CairoMakie

const CODE_BASE = joinpath(REPO_ROOT, "src", "solving_the_eom")
include(joinpath(CODE_BASE, "regular_expression_eom.jl"))
include(joinpath(CODE_BASE, "eom_intial_conditions.jl"))
include(joinpath(CODE_BASE, "setup_eom_tolman_vii.jl"))
include(joinpath(CODE_BASE, "solve_eom.jl"))

const DATA_PATH = joinpath(REPO_ROOT, "outputs", "data", "tolman_vii_compactness_radius_relation.h5")
const SOLVE_SCRIPT = joinpath(REPO_ROOT, "scripts", "solve_on_tolmanvii.jl")
const SOLUTION_DIR = joinpath(
    REPO_ROOT, "outputs", "data", "tolman_vii_solutions", "compactness_sequence",
)

# -------------------------------------------------------------------------- #
# Command-line arguments
# -------------------------------------------------------------------------- #

const ARGUMENT_DEFAULTS = Dict{String,Any}(
    "mu" => 1.0,
    "b_E" => -1 / (360*(4*pi)^2),  # one conformally coupled scalar (Duff 1977)
    "b_F" =>  1 / (120*(4*pi)^2),
    "n_intervals" => 10_000,
    "output_dir" => joinpath(REPO_ROOT, "outputs", "figures", "coefficients_vs_compactness"),
)

const INTEGER_ARGUMENT_KEYS = ("n_intervals",)
const STRING_ARGUMENT_KEYS  = ("output_dir" ,)

"Parse `--key=value` command line arguments, seeded with `ARGUMENT_DEFAULTS`."
function parse_script_arguments(args)
    if "--help" in args || "-h" in args
        println("Usage: julia plot_coefficients_vs_compactness.jl [--key=value ...]")
        println("Recognised keys and defaults:")
        for (key, value) in sort(collect(ARGUMENT_DEFAULTS); by=first)
            println("  --$key=$value")
        end
        exit(0)
    end

    settings = deepcopy(ARGUMENT_DEFAULTS)
    for arg in args
        m = match(r"^--([A-Za-z_]+)=(.+)$", arg)
        m === nothing && error("cannot parse argument \"$arg\"; expected --key=value")
        key, value = m.captures
        haskey(settings, key) || error("unknown argument --$key")
        settings[key] = if key in INTEGER_ARGUMENT_KEYS
            parse(Int, value)
        elseif key in STRING_ARGUMENT_KEYS
            value
        else
            parse(Float64, value)
        end
    end
    return settings
end

# -------------------------------------------------------------------------- #
# Constant density star
# -------------------------------------------------------------------------- #

"""
    sqrt_f0_constant_density(c::Real) -> Float64

Square root of the temporal metric function at the core of a constant
density star, normalized to match the Schwarzschild exterior, i.e.
`sqrt(f(0)) = (3sqrt(1 - 2C) - 1)/2`.

INPUTS
------
c  [Real] Compactness `C = M/R`, must satisfy `0 < C < 4/9`.

OUTPUTS
-------
sqrt_f0  [Float64] `sqrt(f(rho = 0))`.
"""
function sqrt_f0_constant_density(c::Real)
    0 < c < 4 / 9 || throw(ArgumentError("constant density star requires 0 < C < 4/9, got C=$c"))
    return (3sqrt(1 - 2c) - 1) / 2
end

"""
    predict_phi1_constant_density(c::Real, alpha_coeff::Real) -> Float64

Constant density counterpart of [`predict_phi1`](@ref). The interior is
conformally flat, so the interior Weyl integral vanishes, `I_F = 0`, and
only the exterior contribution `16C^2` remains.

INPUTS
------
c            [Real] Compactness `C = M/R`.
alpha_coeff  [Real] Signed source coefficient of the chosen equation.

OUTPUTS
-------
phi_1  [Float64] Predicted core linear coefficient, assuming `phi_q = 0`.
"""
function predict_phi1_constant_density(c::Real, alpha_coeff::Real)
    return alpha_coeff * 16c^2 / (4sqrt_f0_constant_density(c))
end

"""
    predict_phiq_constant_density(c::Real, alpha_coeff::Real) -> Float64

Constant density counterpart of [`predict_phiq`](@ref), with `I_F = 0`.

INPUTS
------
c            [Real] Compactness `C = M/R`.
alpha_coeff  [Real] Signed source coefficient of the chosen equation.

OUTPUTS
-------
phi_q  [Float64] Predicted exterior coefficient, assuming `phi_1 = 0`.
"""
function predict_phiq_constant_density(c::Real, alpha_coeff::Real)
    return alpha_coeff * 16c^3
end


"""
    solve_star(mass_solar, radius_km, mu, b_e, b_f)

Solve the conformalon equations for one star with `SOLVE_SCRIPT` and return `(; phi1,
phiq)` of the relevant conformalon: `phi1` of the solution regular at infinity and
`phiq` of the solution regular at the core.
"""
function solve_star(mass_solar, radius_km, mu, b_e, b_f)
    arguments = [
        "--mass_solar=$mass_solar",
        "--radius_km=$radius_km",
        "--mu=$mu",
        "--b_E=$b_e",
        "--b_F=$b_f",
        "--output_dir=$SOLUTION_DIR",
        "--save_figures=false",
    ]
    output_lines = readlines(`$(Base.julia_cmd()) $SOLVE_SCRIPT $arguments`)
    output_path = chopprefix(only(filter(startswith("Output file: "), output_lines)),
                             "Output file: ")
    phi1, phiq = HDF5.h5open(output_path, "r") do file
        (
            HDF5.attrs(file["regular_at_infinity/relevant"])["core_coefficients"][3],
            HDF5.attrs(file["regular_at_core/relevant"])["exterior_coefficients"][2],
        )
    end

    return (; phi1, phiq)
end

# ========================================================================== #
# MAIN SCRIPT: everything above defines constants and functions, the code
# below parses the arguments, solves, plots and saves.
# ========================================================================== #

# -------------------------------------------------------------------------- #
# Coefficients along the compactness sequence
# -------------------------------------------------------------------------- #

settings = parse_script_arguments(ARGS)

mu  = settings["mu"]
b_e = settings["b_E"]
b_f = settings["b_F"]
n_intervals = settings["n_intervals"]
output_dir  = settings["output_dir"]

iszero(b_e) && error("b_E must be nonzero (alpha_qft = -b_F/b_E)")
alpha_qft = -b_f / b_e
alpha_coeff = -alpha_qft  # relevant conformalon varphi

compactness_values, mass_values, radius_values, selected_indices = HDF5.h5open(
    DATA_PATH, "r",
) do file
    read(file["tolman_vii_mass_radius/compactness"]),
    read(file["tolman_vii_mass_radius/mass_solar"]),
    read(file["tolman_vii_mass_radius/radius_km"]),
    read(file["tolman_vii_mass_radius/selected_indices"])
end

tvii_backgrounds = [TolmanVIIdl(compactness=c, mu=mu) for c in compactness_values]

phi1_tolman = [predict_phi1(tvii, alpha_coeff; n_intervals) for tvii in tvii_backgrounds]
phiq_tolman = [predict_phiq(tvii, alpha_coeff; n_intervals) for tvii in tvii_backgrounds]
phi1_constant = predict_phi1_constant_density.(compactness_values, alpha_coeff)
phiq_constant = predict_phiq_constant_density.(compactness_values, alpha_coeff)

# The constant density star is the Tolman VII spacetime with mu = 0.
println("Solving the conformalon equations for $(length(selected_indices)) stars per background...")
tolman_solved = asyncmap(selected_indices; ntasks=4) do i
    solve_star(mass_values[i], radius_values[i], mu, b_e, b_f)
end
constant_solved = asyncmap(selected_indices; ntasks=4) do i
    solve_star(mass_values[i], radius_values[i], 0.0, b_e, b_f)
end

# -------------------------------------------------------------------------- #
# Plotting
# -------------------------------------------------------------------------- #

latex = CairoMakie.Makie.LaTeXStrings.LaTeXString
axis_label_size   = 16
tick_label_size   = 14
legend_label_size = 14

"""
Plot a coefficient of both backgrounds against the compactness, with the
prediction along the full sequence as lines and the numerical solutions of
the selected stars as markers, and save it to `output_dir` as `filename.pdf`
and to its `png` subfolder as `filename.png`.
"""
function plot_coefficient_vs_compactness(
    tolman_values, constant_values, tolman_solved_values, constant_solved_values, ylabel,
    filename,
)
    fig = Figure(size=(450, 400))
    ax = Axis(
        fig[1, 1];
        xlabel=latex("\\mathrm{Compactness}\\;\\mathcal{C}"),
        ylabel=latex(ylabel),
        xlabelsize=axis_label_size,
        ylabelsize=axis_label_size,
        xticklabelsize=tick_label_size,
        yticklabelsize=tick_label_size,
    )

    tolman_line = lines!(ax, compactness_values, tolman_values;
                         color=:dodgerblue, linewidth=3)
    scatter!(ax, compactness_values[selected_indices], tolman_solved_values;
             color=:dodgerblue, strokecolor=:white, strokewidth=1, markersize=9)
    constant_line = lines!(ax, compactness_values, constant_values;
                           color=:crimson, linewidth=3)
    scatter!(ax, compactness_values[selected_indices], constant_solved_values;
             color=:crimson, strokecolor=:white, strokewidth=1, markersize=9)

    axislegend(
        ax, [tolman_line, constant_line],
        [latex("\\mathrm{Tolman\\ VII}"), latex("\\mathrm{Constant\\ density}")];
        position=:lb, labelsize=legend_label_size,
    )

    mkpath(joinpath(output_dir, "png"))
    CairoMakie.save(joinpath(output_dir, filename * ".pdf"), fig)
    CairoMakie.save(joinpath(output_dir, "png", filename * ".png"), fig)
    return fig
end

phi1_tolman_solved = [s.phi1 for s in tolman_solved]
phiq_tolman_solved = [s.phiq for s in tolman_solved]
phi1_constant_solved = [s.phi1 for s in constant_solved]
phiq_constant_solved = [s.phiq for s in constant_solved]

plot_coefficient_vs_compactness(
    phi1_tolman, phi1_constant, phi1_tolman_solved, phi1_constant_solved, "\\phi_1",
    "conformalon_phi1_vs_compactness",
)
plot_coefficient_vs_compactness(
    phiq_tolman, phiq_constant, phiq_tolman_solved, phiq_constant_solved, "\\phi_q",
    "conformalon_phiq_vs_compactness",
)

println("alpha_qft = $alpha_qft, compactness in $(extrema(compactness_values))")
for (label, solved, predicted) in (
    ("phi_1 Tolman VII", phi1_tolman_solved, phi1_tolman[selected_indices]),
    ("phi_q Tolman VII", phiq_tolman_solved, phiq_tolman[selected_indices]),
    ("phi_1 constant density", phi1_constant_solved, phi1_constant[selected_indices]),
    ("phi_q constant density", phiq_constant_solved, phiq_constant[selected_indices]),
)
    max_relative_error = maximum(abs.(solved .- predicted) ./ abs.(predicted))
    println("max relative deviation solved vs predicted, $label: $max_relative_error")
end
println("Wrote conformalon_phi1_vs_compactness and conformalon_phiq_vs_compactness (pdf, png) to $output_dir")
