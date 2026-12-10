#!/usr/bin/env julia
#
# Load the conformalon solutions written by solve_on_tolmanvii.jl and prepare
# everything required to evaluate the anomaly induced stress-energy tensor
# (AISET) with src/calculate_aiset/calculate_aiset.jl:
# 1) Background: Tolman VII metric jets b = f'/(rho*f) and ht = (h-1)/rho²,
#    rebuilt from the compactness and mu stored in the metadata.
# 2) Fields: callables returning (chi, chi', chi'', chi''', chi'''') of the
#    solutions regular at the core, for the relevant (phi) and marginal (psi)
#    conformalon, looked up from the stored profiles (grid points only).
#    The default r_series = 0.01 and r_series/2 must therefore be nodes.
# 3) QFT: alpha_qft = -b_F/b_E.
# 4) Exterior (1 <= rho <= r_max): Schwarzschild metric jets and the analytic
#    exterior solution phi_ss_general with the stored exterior coefficients;
#    chi'''' there follows from the EOM itself.
# All radii are the dimensionless rho = r/R, the coordinate of the solver.
# The stored profiles only cover the interior 0 <= rho <= 1.
#
# Usage:
#   julia plot_aiset.jl [path/to/solutions.h5] [--r_max=3.0]
#
# Without a path the default SLy4 causal-crossing star with a single conformally
# coupled scalar field is loaded (see DEFAULT_INPUT_PATH).

const REPO_ROOT = normpath(joinpath(@__DIR__, ".."))
pushfirst!(LOAD_PATH, joinpath(REPO_ROOT, ".julia-env"))

using HDF5
using CairoMakie

include(joinpath(REPO_ROOT, "src", "solving_the_eom", "regular_expression_eom.jl"))
include(joinpath(REPO_ROOT, "src", "solving_the_eom", "eom_intial_conditions.jl"))
include(joinpath(REPO_ROOT, "src", "solving_the_eom", "setup_eom_tolman_vii.jl"))
include(joinpath(REPO_ROOT, "src", "calculate_aiset", "calculate_aiset.jl"))

const DEFAULT_INPUT_PATH = joinpath(
    REPO_ROOT, "outputs", "data", "tolman_vii_solutions",
    "tolmanvii_conformalon_solutions_M1p970243_R10p815284_mu1p0_bEm1p8em5_bF5p3em5.h5",
)
const DEFAULT_R_MAX = 3.0

# -------------------------------------------------------------------------- #
# Command-line arguments
# -------------------------------------------------------------------------- #

if "--help" in ARGS || "-h" in ARGS
    println("Usage: julia plot_aiset.jl [path/to/solutions.h5] [--r_max=$DEFAULT_R_MAX]")
    println("  default path: $DEFAULT_INPUT_PATH")
    println("  --r_max: largest rho = r/rbar shown in the plots")
    exit(0)
end

positional_args = String[]
r_max = DEFAULT_R_MAX
for arg in ARGS
    m = match(r"^--r_max=(.+)$", arg)
    if m !== nothing
        global r_max = parse(Float64, m.captures[1])
    elseif startswith(arg, "--")
        error("unknown argument $arg; recognised: --r_max=<value>")
    else
        push!(positional_args, arg)
    end
end
length(positional_args) <= 1 ||
    error("expected at most one path argument, got $(length(positional_args))")
isfinite(r_max) && r_max > 0 || error("--r_max must be positive and finite, got $r_max")
input_path = isempty(positional_args) ? DEFAULT_INPUT_PATH : positional_args[1]
isfile(input_path) || error("input file not found: $input_path")
println("Input file: $input_path")
println("r_max: $r_max")

# -------------------------------------------------------------------------- #
# Lookup of the stored derivative profiles
# -------------------------------------------------------------------------- #

const JET_DATASETS = ("chi", "dchi", "ddchi", "dddchi", "ddddchi")

"""
Callable lookup `jet(rho) -> (chi, chi', chi'', chi''', chi'''')` of profiles
stored on a grid. Only grid points can be evaluated; `rho` must match a node
up to a round-off tolerance, otherwise a `DomainError` is raised. No
interpolation is performed.
"""
struct GridJet
    rho::Vector{Float64}
    jet::Matrix{Float64}   # 5 × n: chi, chi', chi'', chi''', chi''''
    atol::Float64          # round-off tolerance for matching a node
    function GridJet(rho::Vector{Float64}, jet::Matrix{Float64})
        size(jet) == (5, length(rho)) || throw(ArgumentError("jet must be 5 × length(rho)"))
        issorted(rho) || throw(ArgumentError("rho must be increasing"))
        return new(rho, jet, 1e-9 * (rho[end] - rho[1]))
    end
end

function (g::GridJet)(r::Real)
    i = searchsortedfirst(g.rho, r)
    # The nearest node is either g.rho[i-1] or g.rho[i].
    j = argmin(k -> abs(g.rho[k] - r), max(i - 1, 1):min(i, length(g.rho)))
    abs(g.rho[j] - r) <= g.atol ||
        throw(DomainError(r, "not a grid point; only the stored rho grid can be evaluated"))
    return ntuple(k -> g.jet[k, j], 5)
end

"Read one solution group written by `write_conformalon_solution!`."
function read_conformalon_solution(group)
    all(name -> haskey(group, name), JET_DATASETS) || error(
        "group $(HDF5.name(group)) lacks one of $JET_DATASETS; " *
        "regenerate the file with the current solve_on_tolmanvii.jl")
    rho = read(group["rho"])
    jet = permutedims(stack([read(group[name]) for name in JET_DATASETS]))
    a = HDF5.attrs(group)
    return (
        chi                   = GridJet(rho, jet),
        rho                   = rho,
        core_coefficients     = a["core_coefficients"],
        exterior_coefficients = a["exterior_coefficients"],
        equation_kind         = a["equation_kind"],
    )
end

# -------------------------------------------------------------------------- #
# Load background, QFT and regular-at-core solutions
# -------------------------------------------------------------------------- #

metadata, relevant, marginal = HDF5.h5open(input_path, "r") do file
    m = HDF5.attrs(file["metadata"])
    background = (
        mass_solar  = m["mass_solar"],
        radius_km   = m["radius_km"],
        mu          = m["mu"],
        compactness = m["compactness"],
        b_E         = m["b_E"],
        b_F         = m["b_F"],
        alpha_qft   = m["alpha_qft"],
        rs          = m["schwarzschild_radius"],
    )
    relevant_solution = read_conformalon_solution(file["regular_at_core/relevant"])
    marginal_solution = read_conformalon_solution(file["regular_at_core/marginal"])
    (background, relevant_solution, marginal_solution)
end
println("Metadata: $metadata")

tvii = TolmanVIIdl(compactness=metadata.compactness, mu=metadata.mu)

"Metric jet `(b, b', b'', b''')` of `b = f'/(rho*f)` for Tolman VII."
metric_b(rho) = tolmanvii_ht_b_functions(tvii, Float64(rho))[1:4]

"Metric jet `(ht, ht', ht'', ht''')` of `ht = (h-1)/rho²` for Tolman VII."
metric_ht(rho) = tolmanvii_ht_b_functions(tvii, Float64(rho))[5:8]

alpha_qft = metadata.alpha_qft

# Weyl-invariant term b_W = -b_E*alpha² of the two-field action of
# Mazur/Mottola, as used by Numajiri; bw_tilde = b_W/(b_E*(1-alpha)²).
bw_tilde = -alpha_qft^2 / (1 - alpha_qft)^2
println("alpha_qft = $alpha_qft, bw_tilde = $bw_tilde")

# The regular-at-core solutions have c_-1 = c_0 = c_1 = 0 up to the solver
# error; aiset_phi_series then fixes c_3 = 0 if both lie below c3_atol.
# The series are cached once and reused for all radii below r_series.
phi_series = aiset_phi_series(relevant.chi)
psi_series = aiset_phi_series(marginal.chi)
for (label, sol, series) in (("relevant", relevant, phi_series),
                             ("marginal", marginal, psi_series))
    c = sol.core_coefficients
    println("$label ($(sol.equation_kind)): core coefficients (c_-1, c_0, c_1, c_2) = $c")
    println("  Laurent series (c_-1, ..., c_4): $series")
end

interior_inputs = (
    chi                 = relevant.chi,
    chi_marginal        = marginal.chi,
    b                   = metric_b,
    ht                  = metric_ht,
    alpha               = alpha_qft,
    bw_tilde            = bw_tilde,
    phi_series          = phi_series,
    marginal_phi_series = psi_series,
    rho                 = filter(<=(r_max), relevant.rho),
)

# -------------------------------------------------------------------------- #
# Schwarzschild exterior
# -------------------------------------------------------------------------- #

rs = metadata.rs

"""
Metric jet `(b, b', b'', b''')` of `b = f'/(rho*f) = rs/(rho²(rho-rs))` for
the Schwarzschild exterior, from the partial fractions
`b = -1/(rs*rho) - 1/rho² + 1/(rs*(rho-rs))`.
"""
schwarzschild_b(rho) = ntuple(4) do k
    n = k - 1
    (-1)^n * factorial(n) * (-1 / (rs * rho^(n + 1)) - (n + 1) / rho^(n + 2) +
                             1 / (rs * (rho - rs)^(n + 1)))
end

"Metric jet `(ht, ht', ht'', ht''')` of `ht = (h-1)/rho² = -rs/rho³` for Schwarzschild."
schwarzschild_ht(rho) = (-rs / rho^3, 3rs / rho^4, -12rs / rho^5, 60rs / rho^6)

"Source of the relevant EOM, as in `tolmanvii_eom_relevant_conformalon!`."
relevant_source(rho, coefficients) = source_gb_fun(rho, coefficients...) -
    2 / 3 * source_boxR_fun(rho, coefficients...) -
    alpha_qft * source_cc_fun(rho, coefficients...)

"Source of the marginal EOM, as in `tolmanvii_eom_marginal_conformalon!`."
marginal_source(rho, coefficients) = (1 - alpha_qft) * source_cc_fun(rho, coefficients...)

"""
Callable `jet(rho) -> (chi, chi', chi'', chi''', chi'''')` of the analytic
exterior solution with exterior coefficients `coeffs`. The first four entries
follow from `phi_ss_general` and `chi = rho*phi`; `chi''''` is obtained from
the EOM with the given `source`, exactly as in the interior ODE.
"""
struct ExteriorJet{F}
    coeffs::Vector{Float64}
    source::F
end

function (e::ExteriorJet)(rho::Real)
    rho > rs || throw(DomainError(rho, "the exterior solution requires rho > rs"))
    p = phi_ss_general(rho, rs, e.coeffs, alpha_qft)
    chi = (rho * p[1], p[1] + rho * p[2], 2p[2] + rho * p[3], 3p[3] + rho * p[4])
    coefficients = (schwarzschild_b(rho)..., schwarzschild_ht(rho)...)
    h = 1 + rho^2 * coefficients[5]
    h2w1 = wfun1(rho, coefficients...)
    h2w2 = wfun2(rho, coefficients...)
    h2w3 = wfun3(rho, coefficients...)
    h2w4 = wfun4(rho, coefficients...,
                 default_ht1mb1dr_fun(rho, coefficients[6], coefficients[2]))
    chi4 = (e.source(rho, coefficients) / 2 -
            (h2w4 * chi[1] + h2w3 * chi[2] + h2w2 * chi[3] + h2w1 * chi[4])) / h^2
    return (chi..., chi4)
end

relevant_exterior = ExteriorJet(collect(Float64, relevant.exterior_coefficients), relevant_source)
marginal_exterior = ExteriorJet(collect(Float64, marginal.exterior_coefficients), marginal_source)

# Self-check: chi'''' from the EOM must agree with a finite difference of the
# analytic chi'''. A mismatch signals inconsistent exterior conventions.
for (label, jet) in (("relevant", relevant_exterior), ("marginal", marginal_exterior))
    for rho in (1.5, 3.0)
        step = 1e-4
        fd = (jet(rho + step)[4] - jet(rho - step)[4]) / (2step)
        eom = jet(rho)[5]
        ok = isapprox(eom, fd; rtol=1e-5, atol=1e-8)
        println("  check exterior $label chi''''($rho): EOM $eom vs FD $fd -> $(ok ? "OK" : "FAILED")")
        ok || @warn "Exterior chi'''' of the $label field disagrees with the EOM at rho=$rho"
    end
end

# Continuity check at the surface: chi and chi' are continuous across rho = 1.
for (label, sol, jet) in (("relevant", relevant, relevant_exterior),
                          ("marginal", marginal, marginal_exterior))
    inside, outside = sol.chi(1.0), jet(1.0)
    println("  surface $label (chi, chi'): inside $(inside[1:2]), outside $(outside[1:2])")
end

# Exterior grid with the interior spacing, starting at the surface. Its first
# point rho = 1 is the exterior limit, used to detect jumps at the boundary.
interior_spacing = relevant.rho[2] - relevant.rho[1]
exterior_rho = r_max > 1 ?
    collect(range(1.0, r_max; length=max(2, round(Int, (r_max - 1) / interior_spacing) + 1))) :
    Float64[]

exterior_inputs = (
    chi                 = relevant_exterior,
    chi_marginal        = marginal_exterior,
    b                   = schwarzschild_b,
    ht                  = schwarzschild_ht,
    alpha               = alpha_qft,
    bw_tilde            = bw_tilde,
    phi_series          = nothing,
    marginal_phi_series = nothing,
    rho                 = exterior_rho,
)

# -------------------------------------------------------------------------- #
# AISET on the interior and exterior grids
# -------------------------------------------------------------------------- #

"Two-field AISET `T/b_E` at `rho` for the region described by `inputs`."
aiset_at(rho, inputs) = calculate_aiset(
    rho,
    inputs.chi,
    inputs.b,
    inputs.ht;
    alpha               = inputs.alpha,
    bw_tilde            = inputs.bw_tilde,
    chi_marginal        = inputs.chi_marginal,
    phi_series          = inputs.phi_series,
    marginal_phi_series = inputs.marginal_phi_series,
)

# Constant field phi = 1, i.e. chi = rho, with all derivatives of phi zero.
constant_phi_chi(rho) = (rho, one(rho), zero(rho), zero(rho), zero(rho))
const CONSTANT_PHI_SERIES = (0.0, 1.0, 0.0, 0.0, 0.0, 0.0)

"`C` tensor `(C00, C11, C22, C33)` of the constant field phi = 1 at `rho`."
function c_tensor_constant_phi(rho, inputs)
    C = aiset_components(
        rho,
        constant_phi_chi,
        inputs.b,
        inputs.ht;
        phi_series = CONSTANT_PHI_SERIES,
    ).C
    return (C..., C[3])
end

"""
Relevant (phi) and marginal (psi) parts of `T/b_E` at `rho` separately, and
the `C` tensor of the constant field phi = 1, for the region `inputs`.
"""
aiset_parts_at(rho, inputs) = (
    relevant = aiset_relevant(
        rho,
        inputs.chi,
        inputs.b,
        inputs.ht;
        alpha      = inputs.alpha,
        phi_series = inputs.phi_series),
    marginal = aiset_marginal(
        rho,
        inputs.chi_marginal,
        inputs.b,
        inputs.ht;
        alpha      = inputs.alpha,
        phi_series = inputs.marginal_phi_series),
    c_constant_phi = c_tensor_constant_phi(rho, inputs),
)

"""
Contributions to `T/b_E` on `inputs.rho`: per grid point the relevant and
marginal parts, the `C` tensor of phi = 1 and the two-field total, each as
`(T00, T11, T22, T33)`. Evaluated once and shared by all plots.
"""
function aiset_profiles_on(inputs)
    parts = [aiset_parts_at(rho, inputs) for rho in inputs.rho]
    return (
        rho            = inputs.rho,
        relevant       = [p.relevant for p in parts],
        marginal       = [p.marginal for p in parts],
        two_field      = [aiset_at(rho, inputs) for rho in inputs.rho],
        c_constant_phi = [p.c_constant_phi for p in parts],
    )
end

"Component `k` of `(T00, T11, T22, T33)`, or the trace for `k = :trace`."
component_value(v, k) = k === :trace ? sum(v) : v[k]

"""
Component `k` (1: T00, 2: T11, 3: T22, 4: T33, `:trace`: T^mu_mu) of all
contributions in `profiles`, multiplied by `factor`.
"""
component_profile(profiles, k; factor=1.0) = (
    rho            = profiles.rho,
    relevant       = [factor * component_value(v, k) for v in profiles.relevant],
    marginal       = [factor * component_value(v, k) for v in profiles.marginal],
    two_field      = [factor * component_value(v, k) for v in profiles.two_field],
    c_constant_phi = [factor * component_value(v, k) for v in profiles.c_constant_phi],
)

aiset_profiles_interior = aiset_profiles_on(interior_inputs)
aiset_profiles_exterior = aiset_profiles_on(exterior_inputs)
println("Evaluated T/b_E on $(length(interior_inputs.rho)) interior and " *
        "$(length(exterior_inputs.rho)) exterior grid points; " *
        "T00 at the core = $(aiset_profiles_interior.two_field[1][1])")

# -------------------------------------------------------------------------- #
# Plots: energy density and pressures of the solution regular at the core
# -------------------------------------------------------------------------- #

const FIGURE_DIR = joinpath(REPO_ROOT, "outputs", "figures", "aiset")

# Show the legend naming the individual contributions.
show_labels = false

# A jump at the surface is marked if it exceeds this fraction of the largest
# absolute value of all curves in the plot. Using the plot-wide scale keeps
# curves that vanish up to round-off (e.g. traceless contributions) unmarked.
const JUMP_RTOL = 1e-6

# The inset zooms in on rho in [INSET_RHO_MIN, r_max]; the same window is
# marked by a thin box on the main axis. Its y-range is fixed per plot, or
# fitted to the curves inside the window if none is given.
const INSET_RHO_MIN = 0.95

# Connector lines between zoom box and inset, as pairs
# (box corner) => (inset corner) in fractions (x, y) of the width and height;
# (0, 0) is the lower left and (1, 1) the upper right corner.
const INSET_CONNECTIONS = ((0, 0) => (0, 1), (1, 0) => (1, 1))

latex = CairoMakie.Makie.LaTeXStrings.LaTeXString
axis_label_size   = 16
tick_label_size   = 14
legend_label_size = 14
# In-axis legend: 10% larger than the previous 12 pt labels and default
# (20 px) patches, and placed LEGEND_MARGIN px from the right y-axis and
# from the lower x-axis alike.
inset_legend_label_size = 1.1 * 12
legend_patch_size       = 1.1 * 20
const LEGEND_MARGIN     = 10
inset_tick_size   = 10
marker_size       = 9

"""
Curve styles and legend labels `(key, color, linestyle, label)` for the
mixed component with upper index `up` and lower index `down`, e.g. `"0"` for
`T^0_0` or `"\\mu", "\\nu"` for generic spacetime indices.
"""
aiset_curves(up, down=up) = (
    (:relevant, :dodgerblue, :solid,
     "\\frac{1}{2}A^{$(up)}_{$(down)}[\\phi] + B^{$(up)}_{$(down)}[\\phi] - " *
     "\\gamma C^{$(up)}_{$(down)}[\\phi]"),
    (:marginal, :crimson, :solid,
     "\\frac{1}{2}A^{$(up)}_{$(down)}[\\psi] + (1-\\gamma) C^{$(up)}_{$(down)}[\\psi]"),
    (:two_field, :black, :dash,
     "\\langle\\hat{T}^{$(up)}_{$(down)}\\rangle[g;\\phi,\\psi]"),
    (:c_constant_phi, :darkorange, :dot,
     "C^{$(up)}_{$(down)}[1]"),
)

# Legend shared by all figures (arranged as subfigures in the paper).
const GENERIC_AISET_CURVES = aiset_curves("\\mu", "\\nu")

# Placement of the lower-right element (inset or legend) inside the axis.
# Left edge 0.5% of the axis width left of halign = 0.95 and bottom edge 10%
# of the axis height above valign = 0.08, for an inset of the size below.
const INSET_WIDTH  = 0.5
const INSET_HEIGHT = 0.42
const INSET_HALIGN = (0.95 * (1 - INSET_WIDTH) - 0.005) / (1 - INSET_WIDTH)
const INSET_VALIGN = (0.08 * (1 - INSET_HEIGHT) + 0.10) / (1 - INSET_HEIGHT)

# Inset in the upper right corner (used for the radial pressure), mirroring the right
# margin at the top, with its lower corners joined to the box's upper corners.
const INSET_VALIGN_UPPER      = 0.95
const INSET_CONNECTIONS_UPPER = ((0, 1) => (0, 0), (1, 1) => (1, 0))

"""
Draw all `curves` into `ax`, interior and exterior as separate segments, and
mark jumps at the surface `rho = 1` with a closed circle at the interior
value and an open circle at the exterior limit. A vertical gray line marks
the stellar surface. Returns the interior line of each curve, for the legend.
"""
function draw_aiset_component!(ax, interior, exterior, curves;
                               report_jumps=false, markersize=marker_size)
    # Stellar surface, drawn first so that it stays behind the curves.
    vlines!(ax, 1.0; color=:gray60, linewidth=1)

    plots = map(curves) do (key, color, linestyle, _)
        y_in, y_out = getproperty(interior, key), getproperty(exterior, key)
        line = lines!(ax, interior.rho, y_in; color, linestyle, linewidth=2.5)
        isempty(y_out) || lines!(ax, exterior.rho, y_out; color, linestyle, linewidth=2.5)
        line
    end

    # Markers are drawn after all lines so that they stay on top.
    has_surface = !isempty(exterior.rho) && interior.rho[end] == 1.0
    has_surface || return collect(plots)
    scale = maximum(maximum(abs, getproperty(region, key))
                    for region in (interior, exterior), (key, _, _, _) in curves)
    for (key, color, _, _) in curves
        # Compare the values at rho = 1 from the left (interior) and right.
        y_in, y_out = getproperty(interior, key)[end], getproperty(exterior, key)[1]
        jump = abs(y_in - y_out) > JUMP_RTOL * scale
        report_jumps && println("  surface check $key: left $y_in, right $y_out -> " *
                                (jump ? "jump" : "continuous"))
        jump || continue
        scatter!(ax, [1.0], [y_in]; color, strokecolor=color, strokewidth=1.5, markersize)
        scatter!(ax, [1.0], [y_out]; color=:white, strokecolor=color, strokewidth=1.5,
                 markersize)
    end
    return collect(plots)
end

"""
y-range `(y0, y1)` of all `curves` for `rho` in `[x0, x1]`, over interior
and exterior, padded by 5%.
"""
function fitted_y_limits(interior, exterior, curves, x0, x1)
    values = Float64[]
    for region in (interior, exterior), (key, _, _, _) in curves
        mask = x0 .<= region.rho .<= x1
        append!(values, getproperty(region, key)[mask])
    end
    y0, y1 = extrema(values)
    pad = y1 > y0 ? 0.05 * (y1 - y0) : max(abs(y0), 1.0) * 0.05
    return y0 - pad, y1 + pad
end

"""
Plot the contributions `interior` and `exterior` of one AISET component
against `rho` with y-axis label `ylabel`, and save the figure to
`FIGURE_DIR` as `filename.pdf` and to its `png` subfolder as
`filename.png`. With
`lower_right = :inset`, an inset in the lower right corner zooms in on the
exterior and a thin box on the main axis marks the zoomed region; with
`lower_right = :legend`, a framed legend of `GENERIC_AISET_CURVES` takes its
place. `ytick_step` sets ticks and grid lines at its multiples (`nothing`:
automatic); `inset_y_limits = nothing` fits the inset y-range, and a single
`nothing` bound, e.g. `(-1.5, nothing)`, fits only that bound.
`inset_valign` and `inset_connections` set the inset's vertical position and
which corners of zoom box and inset are joined; the inset starts at
`rho = inset_rho_min`. `main_y_limits` fixes the y-range of the main axis
(`nothing`: automatic). `legend_position` places the legend (Makie
`axislegend` position, e.g. `:rb` or `:rt`). With `core_lines = true`,
horizontal lines mark the single-field (`:relevant`) and two-field values at
the core, labelled with their values at the right end below and above the
line, respectively.
"""
function plot_aiset_component(interior, exterior, curves, ylabel, filename;
                              show_labels=true, ytick_step=nothing,
                              inset_y_limits=nothing, lower_right=:inset,
                              inset_valign=INSET_VALIGN,
                              inset_connections=INSET_CONNECTIONS,
                              inset_rho_min=INSET_RHO_MIN, main_y_limits=nothing,
                              legend_position=:rb, core_lines=false)
    # Square without the legend; the legend adds a row on top.
    fig = Figure(size=(480, show_labels ? 560 : 480))
    ax = Axis(
        fig[1, 1];
        xlabel=latex("\\rho = r/\\bar{r}"),
        ylabel=latex(ylabel),
        xlabelsize=axis_label_size,
        ylabelsize=axis_label_size,
        xticklabelsize=tick_label_size,
        yticklabelsize=tick_label_size,
    )
    # Ticks, labels and horizontal grid lines at multiples of ytick_step.
    isnothing(ytick_step) || (ax.yticks = -100ytick_step:ytick_step:100ytick_step)
    if core_lines
        # Values at the core rho = 0, drawn behind the curves. The single-field
        # value is labelled below its line, the two-field value above.
        for (key, color, linestyle, align, offset) in (
                (:relevant, :dodgerblue, :solid, (:right, :top), (-4, -2)),
                (:two_field, :black, :dash, (:right, :bottom), (-4, 2)))
            y_core = getproperty(interior, key)[1]
            hlines!(ax, y_core; color, linestyle, linewidth=1)
            text!(ax, r_max, y_core; text=string(round(y_core; sigdigits=3)),
                  color, align, offset, fontsize=tick_label_size)
        end
    end
    plots = draw_aiset_component!(ax, interior, exterior, curves; report_jumps=true)
    # rho axis from the core to r_max, without automatic margins.
    xlims!(ax, 0, r_max)
    isnothing(main_y_limits) || ylims!(ax, main_y_limits...)

    if lower_right === :legend
        axislegend(ax, plots, [latex(label) for (_, _, _, label) in GENERIC_AISET_CURVES];
                   position=legend_position, framevisible=true, backgroundcolor=:white,
                   labelsize=inset_legend_label_size,
                   patchsize=(legend_patch_size, legend_patch_size),
                   # (left, right, bottom, top) distances from the axis edges.
                   margin=(LEGEND_MARGIN, LEGEND_MARGIN, LEGEND_MARGIN, LEGEND_MARGIN))
    elseif lower_right === :inset && !isempty(exterior.rho) && exterior.rho[end] > inset_rho_min
        x0, x1 = inset_rho_min, exterior.rho[end]
        # Bounds given as nothing are fitted to the curves in the window.
        fitted = fitted_y_limits(interior, exterior, curves, x0, x1)
        y0, y1 = isnothing(inset_y_limits) ? fitted :
            (something(inset_y_limits[1], fitted[1]), something(inset_y_limits[2], fitted[2]))
        lines!(ax, [x0, x1, x1, x0, x0], [y0, y0, y1, y1, y0];
               color=:gray40, linewidth=0.8)

        inset = Axis(
            fig[1, 1];
            width=Relative(INSET_WIDTH),
            height=Relative(INSET_HEIGHT),
            halign=INSET_HALIGN,
            valign=inset_valign,
            backgroundcolor=:white,
            xticklabelsize=inset_tick_size,
            yticklabelsize=inset_tick_size,
        )
        # Draw the inset above the main axis.
        translate!(inset.blockscene, 0, 0, 150)
        draw_aiset_component!(inset, interior, exterior, curves; markersize=0.8marker_size)
        limits!(inset, x0, x1, y0, y1)

        # Connector lines in figure pixel coordinates, updated with the final
        # layout. They live in the inset's block scene, i.e. above the main
        # axis and below the inset axis.
        connectors = lift(ax.scene.viewport, ax.finallimits,
                          inset.scene.viewport) do viewport, data_limits, inset_viewport
            data_to_pixel(x, y) = Point2f(viewport.origin .+ viewport.widths .*
                ((Point2f(x, y) .- data_limits.origin) ./ data_limits.widths))
            points = Point2f[]
            for ((bx, by), (ix, iy)) in inset_connections
                push!(points, data_to_pixel(x0 + bx * (x1 - x0), y0 + by * (y1 - y0)))
                push!(points, Point2f(inset_viewport.origin .+
                                      inset_viewport.widths .* Point2f(ix, iy)))
            end
            points
        end
        linesegments!(inset.blockscene, connectors; color=:gray40, linewidth=0.8)
    end

    if show_labels
        # fig[0, 1] inserts a new row above the axis.
        Legend(fig[0, 1], plots, [latex(label) for (_, _, _, label) in curves];
               orientation=:horizontal, nbanks=2, framevisible=false,
               labelsize=legend_label_size, tellwidth=false, tellheight=true)
    end

    mkpath(joinpath(FIGURE_DIR, "png"))
    CairoMakie.save(joinpath(FIGURE_DIR, filename * ".pdf"), fig)
    CairoMakie.save(joinpath(FIGURE_DIR, "png", filename * ".png"), fig)
    println("Wrote $filename (pdf, png) to $FIGURE_DIR")
    return fig
end

"`rbar^4/b_E <T^i_i>` written with the prefactor `prefactor` in LaTeX."
aiset_ylabel(prefactor, ii) =
    "$(prefactor)\\langle\\hat{T}^{$(ii)}_{$(ii)}\\rangle^{\\mathrm{Ren.}}_g"

b_E = metadata.b_E

# Energy density: the plotted T00/b_E equals -rbar^4/|b_E| <T^0_0> for
# b_E < 0, which has the sign of the energy density -<T^0_0>.
energy_density_interior = component_profile(aiset_profiles_interior, 1)
energy_density_exterior = component_profile(aiset_profiles_exterior, 1)

# Pressures and trace: plotted as rbar^4/|b_E| <T^i_i>, i.e. the computed
# T/b_E times sign(b_E), so that the plotted value has the sign of <T^i_i>.
pressure_factor = b_E < 0 ? -1.0 : 1.0
pressure_prefactor = b_E < 0 ? "\\frac{\\bar{r}^4}{|b_E|}" : "\\frac{\\bar{r}^4}{b_E}"

# Negative trace -T^mu_mu = -(T00 + T11 + T22 + T33), plotted as
# -rbar^4/|b_E| <T^mu_mu> so that its range matches the energy density.
trace_interior = component_profile(aiset_profiles_interior, :trace; factor=-pressure_factor)
trace_exterior = component_profile(aiset_profiles_exterior, :trace; factor=-pressure_factor)

# Energy density and trace share one main-axis y-range covering both, so that
# the subfigures have a common scale.
common_y_limits = let
    ed = fitted_y_limits(energy_density_interior, energy_density_exterior,
                         aiset_curves("0"), 0.0, r_max)
    tr = fitted_y_limits(trace_interior, trace_exterior, aiset_curves("\\mu"), 0.0, r_max)
    (min(ed[1], tr[1]), max(ed[2], tr[2]))
end
println("Common y-limits of energy density and trace: $common_y_limits")

println("Energy density:")
plot_aiset_component(
    energy_density_interior,
    energy_density_exterior,
    aiset_curves("0"),
    aiset_ylabel(b_E < 0 ? "-\\frac{\\bar{r}^4}{|b_E|}" : "\\frac{\\bar{r}^4}{b_E}", "0"),
    "regular_at_core_energy_density";
    show_labels, ytick_step=20, inset_y_limits=(-8.0, 1.0),
    main_y_limits=(-160.0, 130.0),
    # Inset bottom edge 7% of the axis height above the x-axis (default 14.6%).
    inset_valign=0.07 / (1 - INSET_HEIGHT),
)

# Radial (k = 2) and tangential (k = 3) pressure profiles.
pressure_profiles = Dict(
    k => (component_profile(aiset_profiles_interior, k; factor=pressure_factor),
          component_profile(aiset_profiles_exterior, k; factor=pressure_factor))
    for k in (2, 3)
)

# Main-axis y-range covering both pressure components (tangential pressure).
pressure_y_limits = let
    radial = fitted_y_limits(pressure_profiles[2]..., aiset_curves("1"), 0.0, r_max)
    tangential = fitted_y_limits(pressure_profiles[3]..., aiset_curves("2"), 0.0, r_max)
    (min(radial[1], tangential[1]), max(radial[2], tangential[2]))
end
println("Common y-limits of the pressures: $pressure_y_limits")

println("radial pressure:")
plot_aiset_component(
    pressure_profiles[2]...,
    aiset_curves("1"),
    aiset_ylabel(pressure_prefactor, "1"),
    "regular_at_core_radial_pressure";
    show_labels,
    ytick_step=3,
    core_lines=true,
    main_y_limits=(-15.0, 30.0),
    inset_y_limits=(-1.0, 3.0),
    inset_valign=INSET_VALIGN_UPPER,
    inset_connections=INSET_CONNECTIONS_UPPER,
)

# The tangential pressure carries the shared legend instead of an inset.
println("tangential pressure:")
plot_aiset_component(
    pressure_profiles[3]...,
    aiset_curves("2"),
    aiset_ylabel(pressure_prefactor, "2"),
    "regular_at_core_tangential_pressure";
    show_labels,
    lower_right=:legend,
    legend_position=:rt,
    ytick_step=3,
    core_lines=true,
    main_y_limits=pressure_y_limits,
)

println("trace:")
plot_aiset_component(
    trace_interior,
    trace_exterior,
    aiset_curves("\\mu"),
    aiset_ylabel("-" * pressure_prefactor, "\\mu"),
    "regular_at_core_trace";
    show_labels,
    ytick_step=10,
    main_y_limits=(-80.0, 20.0),
    inset_rho_min=0.8,
    inset_y_limits=(-10.0, 1.0),
)
