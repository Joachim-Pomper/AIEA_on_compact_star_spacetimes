#!/usr/bin/env julia
#
# Non-interactive counterpart of notebooks/conformalon_eom_tolman_vii.ipynb.
#
# For a Tolman VII interior + Schwarzschild exterior background and a choice
# of underlying QFT (entering only through alpha_qft = -b_F/b_E), this script
# 1) Solves the two inhomogeneous auxiliary equations (relevant field varphi,
#    marginal field psi) and the four homogeneous basis solutions.
# 2) Assembles the affine linear map c = c_I + Q*phi from exterior mode
#    coefficients phi = (varphi_infinity, varphi_q, varphi_h, varphi_c) to
#    core Frobenius coefficients c = (c_-1, c_0, c_1, c_2).
# 3) Uses that map to construct, for both fields (relevant and marginal), the 
#    solution regular at the core and the solution regular at infinity.
# 4) Stores everything in a single HDF5 file and, unless --save_figures=false,
#    saves the figures of the reference notebook (pdf, png) to
#    outputs/figures/tolman_vii_solutions/<output file name>/.
#
# Usage:
#   julia solve_on_tolmanvii.jl [--key=value ...]
#
# Recognized keys:
#   mass_solar, radius_km, mu, b_E, b_F, reltol, abstol, n_profile_points,
#   output_dir, quiet, save_figures
# Use --quiet (or --quiet=true) to suppress console progress messages while
# retaining the log file. Warnings and errors remain visible.
# The default values reproduce the SLy4 causal-crossing star with a
# single conformally coupled scalar field, as used in the reference notebook.

const REPO_ROOT = normpath(joinpath(@__DIR__, ".."))
pushfirst!(LOAD_PATH, joinpath(REPO_ROOT, ".julia-env"))

using OrdinaryDiffEqLowOrderRK
using Dates
using HDF5
using Plots: Plots

const EOM_SCRIPT_DIR = joinpath(REPO_ROOT, "src", "solving_the_eom")
include(joinpath(EOM_SCRIPT_DIR, "regular_expression_eom.jl"))
include(joinpath(EOM_SCRIPT_DIR, "eom_intial_conditions.jl"))
include(joinpath(EOM_SCRIPT_DIR, "setup_eom_tolman_vii.jl"))
include(joinpath(EOM_SCRIPT_DIR, "solve_eom.jl"))
include(joinpath(REPO_ROOT, "notebooks", "utils", "plotting.jl"))

# The notebook uses the interactive plotly backend; GR writes pdf and png files.
Plots.gr()

# conversion factor for 1 solar mass into geometric units, 
# were length is measured in km. 
const SOLAR_MASS_GEOMETRIC_KM = 1.4766250385

# -------------------------------------------------------------------------- #
# Command-line arguments
# -------------------------------------------------------------------------- #

const ARGUMENT_DEFAULTS = Dict{String,Any}(
    "mass_solar" => 1.9665271358529932,
    "radius_km" => 10.794888802249108,
    "mu" => 1.0,
    "b_E" => -1 / (360*(4*pi)^2),  # one conformally coupled scalar (Duff 1977)
    "b_F" =>  1 / (120*(4*pi)^2),
    "reltol" => 1e-10,
    "abstol" => 1e-10,
    "n_profile_points" => 2001,
    "output_dir" => joinpath(REPO_ROOT, "outputs", "data", "tolman_vii_solutions"),
    "quiet" => false,
    "save_figures" => true,
)

const INTEGER_ARGUMENT_KEYS = ("n_profile_points",)
const STRING_ARGUMENT_KEYS = ("output_dir",)
const BOOLEAN_ARGUMENT_KEYS = ("quiet", "save_figures")

"Parse `--key=value` command line arguments, seeded with `ARGUMENT_DEFAULTS`."
function parse_script_arguments(args)
    if "--help" in args || "-h" in args
        println("Usage: julia solve_on_tolmanvii.jl [--key=value ...]")
        println("  --quiet: suppress console progress messages, retaining the log file")
        println("Recognised keys and defaults:")
        for (key, value) in sort(collect(ARGUMENT_DEFAULTS); by=first)
            println("  --$key=$value")
        end
        exit(0)
    end

    settings = deepcopy(ARGUMENT_DEFAULTS)
    for arg in args
        if arg == "--quiet"
            settings["quiet"] = true
            continue
        end
        m = match(r"^--([A-Za-z_]+)=(.+)$", arg)
        m === nothing && error("cannot parse argument \"$arg\"; expected --key=value")
        key, value = m.captures
        haskey(settings, key) || error("unknown argument --$key")
        settings[key] = if key in INTEGER_ARGUMENT_KEYS
            parse(Int, value)
        elseif key in STRING_ARGUMENT_KEYS
            value
        elseif key in BOOLEAN_ARGUMENT_KEYS
            parse(Bool, value)
        else
            parse(Float64, value)
        end
    end
    return settings
end

"Best-effort git commit hash of this repository, `\"unknown\"` if unavailable."
function repository_git_hash(repo_root)
    try
        return readchomp(`git -C $repo_root rev-parse HEAD`)
    catch
        return "unknown"
    end
end

"Turn a real number into a filesystem- and identifier-safe token."
function filename_token(x::Real; digits=6)
    token = string(round(x; digits=digits))
    token = replace(token, "-" => "m")
    token = replace(token, "." => "p")
    return token
end

# -------------------------------------------------------------------------- #
# Background spacetime and QFT
# -------------------------------------------------------------------------- #

settings = parse_script_arguments(ARGS)

mass_solar = settings["mass_solar"]
radius_km = settings["radius_km"]
mu = settings["mu"]
b_e = settings["b_E"]
b_f = settings["b_F"]
reltol = settings["reltol"]
abstol = settings["abstol"]
n_profile_points = settings["n_profile_points"]
output_dir = settings["output_dir"]

identifier = join(
    (
        "M$(filename_token(mass_solar))",
        "R$(filename_token(radius_km))",
        "mu$(filename_token(mu))",
        "bE$(filename_token(b_e))",
        "bF$(filename_token(b_f))",
    ),
    "_",
)
background_name = iszero(mu) ? "schwarzschild_interior" : "tolmanvii"
output_basename = "$(background_name)_conformalon_solutions_$identifier"
output_path = joinpath(output_dir, "$output_basename.h5")
log_path = joinpath(output_dir, "logs", "$output_basename.log")
mkpath(output_dir)
mkpath(dirname(log_path))

# Start a fresh log for this run without retaining an open file handle.
open(log_path, "w") do io
end

"Append `msg` to this run's log file and print it unless `--quiet` is set."
function logmsg(msg)
    settings["quiet"] || println(msg)
    open(log_path, "a") do io
        println(io, msg)
    end
    return nothing
end

"""
Check that `value` vanishes within absolute tolerance `tol`, logging the
outcome under `label` to screen (unless `--quiet`) and to the log file.
On failure also emit `@warn`, which stays visible even with `--quiet` set.
"""
function check_vanishes(label, value; tol=1e-10)
    ok = isapprox(value, 0.0; atol=tol)
    logmsg("  check: $label = $value (tol=$tol) -> $(ok ? "OK" : "FAILED")")
    ok || @warn "Regularity check failed: $label = $value, expected |$label| < $tol"
    return ok
end

logmsg("Arguments: $settings")
logmsg("Output file: $output_path")
logmsg("Log file: $log_path")

iszero(b_e) && error("b_E must be nonzero (alpha_qft = -b_F/b_E)")
alpha_qft = -b_f / b_e

compactness = SOLAR_MASS_GEOMETRIC_KM * mass_solar / radius_km
schwarzschild_radius_dl = 2compactness
0 < schwarzschild_radius_dl < 1 ||
    error("compach_boundarytness=$compactness gives r_s/R=$schwarzschild_radius_dl, outside (0,1)")
tvii = TolmanVIIdl(compactness=compactness, mu=mu)

rho_surface = 1.0
h_boundary = hfun(tvii, rho_surface)
energy_inside = epsilonDL(tvii, rho_surface)
energy_prime_inside = epsilonPrimeDL(tvii, rho_surface)

# Box-R matching coefficient for each kind of source term: -1/3 for the
# relevant inhomogeneous equation, 0 for the marginal or homogeneous one.
default_matching_cr(skind::ConformalonSourceKind) =
    skind === RelevantInhomogeneous ? -1 / 3 : 0.0

"Solve the conformalon auxiliary equation of `skind` (type of source) inward from the stellar surface."
function solve_conformalon(skind::ConformalonSourceKind, exterior_coefficients)
    solution = solve_conformalon_inwards(
        skind, exterior_coefficients, tvii, schwarzschild_radius_dl,
        default_matching_cr(skind), alpha_qft, h_boundary, energy_inside,
        energy_prime_inside, RK4(); reltol=reltol, abstol=abstol,
    )
    logmsg("  $skind, phi=$exterior_coefficients -> retcode=$(solution.interior_solution.retcode), core_coeffs=$(solution.core_coeffs)")
    return solution
end

# -------------------------------------------------------------------------- #
# Inhomogeneous and homogeneous solutions
# -------------------------------------------------------------------------- #

logmsg("Solving inhomogeneous particular solutions...")
zero_exterior = [0.0, 0.0, 0.0, 0.0]
relevant_inhomogeneous_solution = solve_conformalon(RelevantInhomogeneous, zero_exterior)
marginal_inhomogeneous_solution = solve_conformalon(MarginalInhomogeneous, zero_exterior)

logmsg("Solving homogeneous fundamental system...")
homogeneous_solution_inf = solve_conformalon(Homogeneous, [1.0, 0.0, 0.0, 0.0])
homogeneous_solution_q   = solve_conformalon(Homogeneous, [0.0, 1.0, 0.0, 0.0])
homogeneous_solution_h   = solve_conformalon(Homogeneous, [0.0, 0.0, 1.0, 0.0])
homogeneous_solution_c   = solve_conformalon(Homogeneous, [0.0, 0.0, 0.0, 1.0])

# -------------------------------------------------------------------------- #
# Affine linear map c = c_I + Q*phi
# -------------------------------------------------------------------------- #

q_mat = stack([
    homogeneous_solution_inf.core_coeffs,
    homogeneous_solution_q.core_coeffs  ,
    homogeneous_solution_h.core_coeffs  ,
    homogeneous_solution_c.core_coeffs  ,
])
ci_vec_rel = relevant_inhomogeneous_solution.core_coeffs
ci_vec_mar = marginal_inhomogeneous_solution.core_coeffs

# -------------------------------------------------------------------------- #
# Solution regular at infinity: varphi_infinity = varphi_q = varphi_c = 0,
# and varphi_h chosen so that c_-1 = 0.
# -------------------------------------------------------------------------- #

logmsg("Solving for the solution regular at infinity...")
q_denom_reginf = q_mat[1, 3]
phi_h_rel = -ci_vec_rel[1] / q_denom_reginf
phi_h_mar = -ci_vec_mar[1] / q_denom_reginf

phi_vec_reginf_rel = [0.0, 0.0, phi_h_rel, 0.0]
phi_vec_reginf_mar = [0.0, 0.0, phi_h_mar, 0.0]

solution_reginf_relevant = solve_conformalon(RelevantInhomogeneous, phi_vec_reginf_rel)
solution_reginf_marginal = solve_conformalon(MarginalInhomogeneous, phi_vec_reginf_mar)

# Here the interesting values to plot are (in order of interest)
# c_1, varphi_h, c_2, c_0

# Perfom checks that c_-1 is zero, as the boundary conditions would require
check_vanishes("regular-at-infinity relevant c_-1", solution_reginf_relevant.core_coeffs[1])
check_vanishes("regular-at-infinity marginal c_-1", solution_reginf_marginal.core_coeffs[1])

# -------------------------------------------------------------------------- #
# Solution regular at the core: c_-1 = c_0 = c_1 = 0, obtained by inverting
# the affine map and fixing c_2 by demanding varphi_infinity = 0.
# -------------------------------------------------------------------------- #

logmsg("Solving for the solution regular at the core...")
q_inv_mat = inv(q_mat)
q_inv_q_row = vec(q_inv_mat[1, :])
q_inv_denom = q_inv_mat[1, 4]

c_2_rel = (transpose(q_inv_q_row) * ci_vec_rel) / q_inv_denom
c_2_mar = (transpose(q_inv_q_row) * ci_vec_mar) / q_inv_denom

phi_vec_regc_rel = q_inv_mat * ([0.0, 0.0, 0.0, c_2_rel] - ci_vec_rel)
phi_vec_regc_mar = q_inv_mat * ([0.0, 0.0, 0.0, c_2_mar] - ci_vec_mar)

solution_regc_relevant = solve_conformalon(RelevantInhomogeneous, phi_vec_regc_rel)
solution_regc_marginal = solve_conformalon(MarginalInhomogeneous, phi_vec_regc_mar)

# Here the interesting values to plot are (in order of interest)
# vaprhi_q, c_2, c_0

# Perfom checks that c_-1 and c_1 are zero, as the boundary conditions would require
check_vanishes("regular-at-core relevant c_-1", solution_regc_relevant.core_coeffs[1])
check_vanishes("regular-at-core relevant c_1" , solution_regc_relevant.core_coeffs[3])
check_vanishes("regular-at-core marginal c_-1", solution_regc_marginal.core_coeffs[1])
check_vanishes("regular-at-core marginal c_1" , solution_regc_marginal.core_coeffs[3])

# -------------------------------------------------------------------------- #
# HDF5 output
# -------------------------------------------------------------------------- #

"""
Write one `AuxiliaryEomSolution` into HDF5 group `group`: its dense interior
trajectory as datasets, and its asymptotic coefficients and the affine
representation `c = c_i_vec + q_mat*exterior_coeffs` that produced it (for
homogeneous basis solutions `c_i_vec` is the zero vector) as attributes.
The fourth derivative `ddddchi` is obtained by evaluating the right-hand
side of the solved ODE on the interpolated state, not by differentiating
the interpolant.
"""
function write_conformalon_solution!(group, sol::AuxiliaryEomSolution, q_mat, c_i_vec, n_points)
    rho_grid = collect(range(0.0, 1.0; length=n_points))
    state_grid = stack([collect(Float64, sol.interior_solution(rho)) for rho in rho_grid])

    # chi'''' = du[4] from the ODE itself; prob.f is the integrated equation.
    ode = sol.interior_solution.prob
    du = zeros(Float64, 4)
    ddddchi = map(eachindex(rho_grid)) do i
        ode.f(du, state_grid[:, i], ode.p, rho_grid[i])
        du[4]
    end

    group["rho"]     = rho_grid
    group["chi"]     = state_grid[1, :]
    group["dchi"]    = state_grid[2, :]
    group["ddchi"]   = state_grid[3, :]
    group["dddchi"]  = state_grid[4, :]
    group["ddddchi"] = ddddchi

    a = HDF5.attrs(group)
    a["equation_kind"]               = string(sol.equ_type)
    a["cr"]                          = sol.cr
    a["exterior_coefficients"]       = sol.exterior_coeffs
    a["exterior_coefficient_labels"] = "varphi_infinity, varphi_q, varphi_horizon, varphi_constant"
    a["core_coefficients"]           = sol.core_coeffs
    a["core_coefficient_labels"]     = "c_-1, c_0, c_1, c_2"
    a["boundary_interior_state"]     = sol.boundary_interior_state
    a["boundary_exterior_state"]     = sol.boundary_exterior_state
    a["predicted_core_coefficients"] = c_i_vec + q_mat * sol.exterior_coeffs
    a["retcode"]                     = string(sol.interior_solution.retcode)
    return nothing
end

zero_shift = [0.0, 0.0, 0.0, 0.0]

HDF5.h5open(output_path, "w") do file
    metadata = HDF5.create_group(file, "metadata")
    m = HDF5.attrs(metadata)
    m["description"] =
        "Conformalon EOM solutions on a Tolman VII interior + Schwarzschild " *
        "exterior background; non-interactive counterpart of " *
        "notebooks/conformalon_eom_tolman_vii.ipynb"
    m["generating_script"]    = "scripts/solve_on_tolmanvii.jl"
    m["git_commit_hash"]      = repository_git_hash(REPO_ROOT)
    m["generated_at"]         = string(Dates.now())
    m["mass_solar"]           = mass_solar
    m["radius_km"]            = radius_km
    m["mu"]                   = mu
    m["compactness"]          = compactness
    m["schwarzschild_radius"] = schwarzschild_radius_dl
    m["b_E"]                  = b_e
    m["b_F"]                  = b_f
    m["alpha_qft"]            = alpha_qft
    m["h_boundary"]           = h_boundary
    m["energy_inside"]        = energy_inside
    m["energy_prime_inside"]  = energy_prime_inside
    m["reltol"]               = reltol
    m["abstol"]               = abstol
    m["n_profile_points"]     = n_profile_points
    m["log_file"]             = log_path

    affine_map = HDF5.create_group(file, "affine_map")
    affine_map["q_matrix"] = q_mat
    aa = HDF5.attrs(affine_map)
    aa["description"] =
        "Affine map c = c_I + Q*phi from exterior mode coefficients " *
        "(varphi_infinity, varphi_q, varphi_h, varphi_c) to core Frobenius " *
        "coefficients (c_-1, c_0, c_1, c_2). Q (dataset \"matrix\") is shared " *
        "by both conformalon fields; c_I differs between the relevant " *
        "(varphi) and marginal (psi) fields."
    aa["shift_vector_relevant"] = ci_vec_rel
    aa["shift_vector_marginal"] = ci_vec_mar

    write_conformalon_solution!(
        HDF5.create_group(file, "inhomogeneous_relevant"),
        relevant_inhomogeneous_solution, q_mat, ci_vec_rel, n_profile_points,
    )
    write_conformalon_solution!(
        HDF5.create_group(file, "inhomogeneous_marginal"),
        marginal_inhomogeneous_solution, q_mat, ci_vec_mar, n_profile_points,
    )
    write_conformalon_solution!(
        HDF5.create_group(file, "homogeneous_infinity"),
        homogeneous_solution_inf, q_mat, zero_shift, n_profile_points,
    )
    write_conformalon_solution!(
        HDF5.create_group(file, "homogeneous_q"),
        homogeneous_solution_q, q_mat, zero_shift, n_profile_points,
    )
    write_conformalon_solution!(
        HDF5.create_group(file, "homogeneous_horizon"),
        homogeneous_solution_h, q_mat, zero_shift, n_profile_points,
    )
    write_conformalon_solution!(
        HDF5.create_group(file, "homogeneous_constant"),
        homogeneous_solution_c, q_mat, zero_shift, n_profile_points,
    )

    regular_at_core = HDF5.create_group(file, "regular_at_core")
    HDF5.attrs(regular_at_core)["description"] =
        "Solution with c_-1 = c_0 = c_1 = 0 and varphi_infinity = 0, for " *
        "both conformalon fields."
    write_conformalon_solution!(
        HDF5.create_group(regular_at_core, "relevant"),
        solution_regc_relevant, q_mat, ci_vec_rel, n_profile_points,
    )
    write_conformalon_solution!(
        HDF5.create_group(regular_at_core, "marginal"),
        solution_regc_marginal, q_mat, ci_vec_mar, n_profile_points,
    )

    regular_at_infinity = HDF5.create_group(file, "regular_at_infinity")
    HDF5.attrs(regular_at_infinity)["description"] =
        "Solution with varphi_infinity = varphi_q = varphi_c = 0 and c_-1 = " *
        "0, for both conformalon fields."
    write_conformalon_solution!(
        HDF5.create_group(regular_at_infinity, "relevant"),
        solution_reginf_relevant, q_mat, ci_vec_rel, n_profile_points,
    )
    write_conformalon_solution!(
        HDF5.create_group(regular_at_infinity, "marginal"),
        solution_reginf_marginal, q_mat, ci_vec_mar, n_profile_points,
    )
end

logmsg("Wrote 8 conformalon solutions to $output_path")


# -------------------------------------------------------------------------- #
# Figures
# -------------------------------------------------------------------------- #

"""
    plot_core_coeffs_vs_phi_h(c_i_vec, q_horizon_column, phi_h_values, title)

Plot the core coefficients `c = c_i_vec + q_horizon_column*phi_h` against `phi_h`.
"""
function plot_core_coeffs_vs_phi_h(c_i_vec, q_horizon_column, phi_h_values, title)
    c_values = [c_i_vec .+ q_horizon_column .* phi_h for phi_h in phi_h_values]
    figure = Plots.plot(;
        size=(900, 500),
        xlabel="φₕ",
        ylabel="c",
        title=title,
        legend=:outerright,
    )
    for (index, label) in enumerate(("c₋₁", "c₀", "c₁", "c₂"))
        Plots.plot!(
            figure, phi_h_values, [c[index] for c in c_values];
            label=label, color=CHI_PLOT_SERIES_COLORS[index], linewidth=2,
        )
    end
    Plots.hline!(figure, [0.0]; color=:gray, linestyle=:dash, linewidth=1, label=nothing)

    return figure
end


"""
    save_figure(figure, figure_dir, name)

Save `figure` as `name.pdf` in `figure_dir` and as `name.png` in its `png`
subfolder.
"""
function save_figure(figure, figure_dir, name)
    mkpath(joinpath(figure_dir, "png"))
    Plots.savefig(figure, joinpath(figure_dir, "$name.pdf"))
    Plots.savefig(figure, joinpath(figure_dir, "png", "$name.png"))
    return nothing
end


if settings["save_figures"]
    figure_dir = joinpath(
        REPO_ROOT, "outputs", "figures", "tolman_vii_solutions", output_basename,
    )
    mkpath(figure_dir)

    # Figures of the reference notebook: chi and its derivatives, with the
    # notebook's legend position for each derivative order.
    primes = ("", "′", "′′", "′′′")
    chi_figure_groups = (
        (
            "inhomogeneous",
            "Inhomogeneous conformalon solutions",
            [
                "relevant" => relevant_inhomogeneous_solution,
                "marginal" => marginal_inhomogeneous_solution,
            ],
            (:rt, :rb, :rt, :rb),
        ),
        (
            "homogeneous",
            "Homogeneous conformalon basis solutions",
            [
                "chi_inf" => homogeneous_solution_inf,
                "chi_q"   => homogeneous_solution_q,
                "chi_h"   => homogeneous_solution_h,
                "chi_c"   => homogeneous_solution_c,
            ],
            (:lt, :right, :rb, :rt),
        ),
        (
            "regular_at_infinity",
            "Conformalon regular at infinity",
            [
                "relevant" => solution_reginf_relevant,
                "marginal" => solution_reginf_marginal,
            ],
            (:right, :right, :right, :right),
        ),
        (
            "regular_at_core",
            "Conformalon regular at the core",
            [
                "relevant" => solution_regc_relevant,
                "marginal" => solution_regc_marginal,
            ],
            (:lt, :lt, :lt, :lt),
        ),
    )
    for (name, title, labeled_solutions, legend_positions) in chi_figure_groups
        for diff_degree in 0:3
            figure = plot_chi_solutions(
                labeled_solutions;
                legend_position=legend_positions[diff_degree + 1],
                title="$title, χ$(primes[diff_degree + 1])",
                figure_size=(900, 500),
                diff_degree=diff_degree,
            )
            save_figure(figure, figure_dir, "$(name)_chi_d$(diff_degree)")
        end
    end

    phi_h_values = collect(range(-1.0, 4.0; length=200))
    q_horizon_column = vec(homogeneous_solution_h.core_coeffs)
    save_figure(
        plot_core_coeffs_vs_phi_h(
            ci_vec_rel, q_horizon_column, phi_h_values,
            "Core coefficients vs φ_h (relevant, c_r = -1/3)",
        ),
        figure_dir,
        "core_coeffs_vs_phi_h_relevant",
    )
    save_figure(
        plot_core_coeffs_vs_phi_h(
            ci_vec_mar, q_horizon_column, phi_h_values,
            "Core coefficients vs φ_h (marginal, c_r = 0)",
        ),
        figure_dir,
        "core_coeffs_vs_phi_h_marginal",
    )

    save_figure(
        plot_phi_solutions(
            [
                "relevant" => solution_reginf_relevant,
                "marginal" => solution_reginf_marginal,
            ];
            legend_position=:right,
            title="Conformalon regular at infinity",
            figure_size=(900, 500),
        ),
        figure_dir,
        "regular_at_infinity_phi",
    )
    save_figure(
        plot_phi_solutions(
            [
                "relevant" => solution_regc_relevant,
                "marginal" => solution_regc_marginal,
            ];
            legend_position=:lt,
            title="Conformalon regular at the core",
            figure_size=(900, 500),
            rho_max=6,
        ),
        figure_dir,
        "regular_at_core_phi",
    )

    logmsg("Saved 20 figures (pdf, png) to $figure_dir")
end
