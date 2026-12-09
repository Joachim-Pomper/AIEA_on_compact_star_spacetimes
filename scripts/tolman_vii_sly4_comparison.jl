# Compare the Tolman VII spacetime with SLy4 neutron stars.
#
# The SLy4 EOS (CompOSE table, BPS outer crust below it) gives a mass-radius sequence.
# Its star at the Tolman VII causality limit, compactness 0.269, defines a Tolman VII
# star (mu = 1), whose exact EOS gives a second sequence. The script plots both EOS,
# both sequences, and the radial profiles and metric functions of the two stars at the
# causality limit, and saves the sequences to an HDF5 file.
#
# Run from the repository root:
#     julia --project=.julia-env scripts/tolman_vii_sly4_comparison.jl
#
# The notebook notebooks/tolman_vii_sly4_comparison.ipynb includes this file and calls
# its functions step by step; `main` only runs when the script is executed directly.

using DelimitedFiles: readdlm

using CairoMakie: @L_str, Axis, Figure, axislegend, band!, hlines!, lines!, save, scatter!
using CairoMakie: set_theme!, text!, theme_latexfonts, xlims!, ylims!
using HDF5: attrs, create_group, h5open

const REPO_ROOT = normpath(joinpath(@__DIR__, ".."))
const COMPOSE_DIR = joinpath(REPO_ROOT, "data", "eos", "SLy4_CompOSE")
const BPS_PATH = joinpath(REPO_ROOT, "data", "eos", "BPS_table", "bps_table.txt")
const FIGURE_DIR = joinpath(REPO_ROOT, "outputs", "figures", "tolman_vii_sly4_comparison")
const DATA_PATH = joinpath(
    REPO_ROOT, "outputs", "data", "tolman_vii_compactness_radius_relation.h5",
    )

# Units: the TOV solver uses G = c = M_sun = 1, with length unit G*M_sun/c^2.
const C_LIGHT = 2.99792458e10  # cm s^-1, exact
const G_NEWTON = 6.67430e-8  # cm^3 g^-1 s^-2, CODATA 2018
const GM_SUN = 1.3271244e26  # cm^3 s^-2, IAU 2015 nominal
const LENGTH_UNIT_KM = GM_SUN / C_LIGHT^2 / 1e5  # G*M_sun/c^2 ≈ 1.4766 km
const CGS_TO_TOV = G_NEWTON / C_LIGHT^4 * (1e5 * LENGTH_UNIT_KM)^2  # erg cm^-3 -> M_sun^-2
const MEV_FM3_TO_CGS = 1.602176634e33  # MeV fm^-3 -> erg cm^-3
const MEV_FM3_TO_TOV = MEV_FM3_TO_CGS * CGS_TO_TOV
const PER_CM3_TO_PER_FM3 = 1e-39

# Physics settings
const CRUST_TRANSITION_DENSITY = 1e-7  # fm^-3, lowest RG(SLY4) density; BPS below it
const MINIMUM_CENTRAL_PRESSURE = 1e34 * CGS_TO_TOV  # 1e34 erg cm^-3
const N_SEQUENCE_STARS = 512
const COMPACTNESS_CAUSAL = 0.269  # Tolman VII sound speed below c for smaller C
const COMPACTNESS_CRITICAL = 0.3862  # Tolman VII central pressure diverges, z(0) = 0
const MAXIMUM_RADIUS_KM = 12.5
const N_OUTPUT_STARS = 100
const N_MARKER_STARS = 25

# Plot style, shared by all figures
const FIGURE_SIZE = (450, 400)
const AXIS_LABEL_SIZE = 16
const TICK_LABEL_SIZE = 14
const TICK_SIZE = 6
const ANNOTATION_SIZE = 13
const LEGEND_LABEL_SIZE = 14

include(joinpath(REPO_ROOT, "src", "background_spacetimes", "eos_tolman_vii.jl"))
include(joinpath(REPO_ROOT, "src", "tov_solver", "tov_solver.jl"))


"""
    apply_plot_theme()

Set the shared, paper-ready Makie theme for all figures.
"""
function apply_plot_theme()
    set_theme!(
        theme_latexfonts();
        fontsize=TICK_LABEL_SIZE,
        Axis=(
            xlabelsize     =AXIS_LABEL_SIZE,
            ylabelsize     =AXIS_LABEL_SIZE,
            xticklabelsize =TICK_LABEL_SIZE,
            yticklabelsize =TICK_LABEL_SIZE,
            xticksize      =TICK_SIZE,
            yticksize      =TICK_SIZE,
            xminorticksize =TICK_SIZE / 2,
            yminorticksize =TICK_SIZE / 2,
            ),
        Legend=(labelsize=LEGEND_LABEL_SIZE,),
        )
    return nothing
end


"""
    save_figure(figure, name)

Save `figure` as PDF in `FIGURE_DIR` and as PNG in its `png` subfolder.

# ARGUMENTS
- `figure::Figure`        : figure to save.
- `name::AbstractString`  : file name without extension.

# RETURNS
- `Figure`: the saved figure.
"""
function save_figure(figure::Figure, name::AbstractString)
    mkpath(joinpath(FIGURE_DIR, "png"))
    save(joinpath(FIGURE_DIR, name * ".pdf"), figure)
    save(joinpath(FIGURE_DIR, "png", name * ".png"), figure)

    return figure
end


"""
    read_compose_eos(directory)

Read a one-dimensional cold neutron-star EOS table in the CompOSE format.

Only `eos.nb` and `eos.thermo` are read, see `data/eos/SLy4_CompOSE/README.md`.

# ARGUMENTS
- `directory::AbstractString`: folder with the CompOSE files.

# RETURNS
- `NamedTuple`: `(; number_density, energy_density, pressure)` in fm^-3 and MeV fm^-3,
  ordered by increasing number density.

# THROWS
- `ArgumentError`: if the number density of the table is not strictly increasing.
"""
function read_compose_eos(directory::AbstractString)
    grid_lines = filter(!isempty, strip.(readlines(joinpath(directory, "eos.nb"))))
    index_min = parse(Int, grid_lines[1])
    number_density_grid = parse.(Float64, grid_lines[3:end])

    thermo_lines = filter(!isempty, strip.(readlines(joinpath(directory, "eos.thermo"))))
    neutron_mass = parse(Float64, split(thermo_lines[1])[1])
    rows = split.(thermo_lines[2:end])
    number_density = [
        number_density_grid[parse(Int, row[2]) - index_min + 1] for row in rows
        ]
    pressure_per_baryon = [parse(Float64, row[4]) for row in rows]
    energy_per_mass = [parse(Float64, row[10]) for row in rows]

    is_increasing = all(diff(number_density) .> 0)
    is_increasing || throw(ArgumentError(
        "number density in $directory is not strictly increasing; expected a cold "
        * "one-dimensional CompOSE table",
        ))

    pressure = pressure_per_baryon .* number_density
    energy_density = (energy_per_mass .+ 1) .* number_density .* neutron_mass
    return (; number_density, energy_density, pressure)
end


"""
    read_bps_table(path)

Read the BPS crust table and convert it to the units of [`read_compose_eos`](@ref).

# ARGUMENTS
- `path::AbstractString`: path of `bps_table.txt`, see `data/eos/BPS_table/README.md`.

# RETURNS
- `NamedTuple`: `(; number_density, energy_density, pressure)` in fm^-3 and MeV fm^-3.
"""
function read_bps_table(path::AbstractString)
    table = readdlm(path; comments=true)
    energy_density = table[:, 1] .* C_LIGHT^2 ./ MEV_FM3_TO_CGS
    pressure = table[:, 2] ./ MEV_FM3_TO_CGS
    number_density = table[:, 3] .* PER_CM3_TO_PER_FM3
    return (; number_density, energy_density, pressure)
end


"""
    add_crust(core, crust, transition_density)

Attach `crust` to `core` by switching tables at `transition_density`.

Below `transition_density` the crust rows are used, at and above it the core rows.

# ARGUMENTS
- `core::NamedTuple`          : core EOS table, as from [`read_compose_eos`](@ref).
- `crust::NamedTuple`         : crust EOS table, as from [`read_bps_table`](@ref).
- `transition_density::Real`  : baryon number density of the switch in fm^-3.

# RETURNS
- `NamedTuple`: `(; number_density, energy_density, pressure)` of the combined table.

# THROWS
- `ArgumentError`: if `transition_density` lies outside the range of either table, or
  the combined pressure or energy density is not strictly increasing.
"""
function add_crust(core::NamedTuple, crust::NamedTuple, transition_density::Real)
    is_in_core = first(core.number_density) <= transition_density
    is_in_crust = transition_density <= last(crust.number_density)
    (is_in_core && is_in_crust) || throw(ArgumentError(
        "transition density $transition_density fm^-3 must lie in both tables; choose "
        * "a value between $(first(core.number_density)) and "
        * "$(last(crust.number_density)) fm^-3",
        ))

    is_crust = crust.number_density .< transition_density
    is_core = core.number_density .>= transition_density
    number_density = vcat(crust.number_density[is_crust], core.number_density[is_core])
    energy_density = vcat(crust.energy_density[is_crust], core.energy_density[is_core])
    pressure = vcat(crust.pressure[is_crust], core.pressure[is_core])

    is_increasing = all(diff(pressure) .> 0) && all(diff(energy_density) .> 0)
    is_increasing || throw(ArgumentError(
        "combined EOS is not strictly increasing at transition density "
        * "$transition_density fm^-3; choose another transition density",
        ))

    return (; number_density, energy_density, pressure)
end


"""
    build_tov_eos(table)

Build the EOS input of [`solve_tov`](@ref) from a table in MeV fm^-3.

The energy density is interpolated linearly in the pressure, and extrapolated linearly
from the end rows. The surface is placed at the lowest tabulated pressure.

# ARGUMENTS
- `table::NamedTuple`: EOS table with fields `energy_density` and `pressure`,
  ordered by increasing pressure.

# RETURNS
- `NamedTuple`: `(; energy_density, surface_pressure)` in units G = c = M_sun = 1,
  with `energy_density` a function of the pressure.

# NOTES
For the pure RG(SLY4) table, linear interpolation reproduces the radii of the CompOSE
file `eos.mr` within 2 m for M <= 2 M_sun;
"""
function build_tov_eos(table::NamedTuple)
    pressures = table.pressure .* MEV_FM3_TO_TOV
    energy_densities = table.energy_density .* MEV_FM3_TO_TOV
    function energy_density(pressure::Real)
        i = clamp(searchsortedlast(pressures, pressure), 1, length(pressures) - 1)
        slope = (
            (energy_densities[i + 1] - energy_densities[i])
            / (pressures[i + 1] - pressures[i])
            )
        return energy_densities[i] + slope * (pressure - pressures[i])
    end

    return (; energy_density, surface_pressure=first(pressures))
end


"""
    solve_mass_radius(eos, central_pressures)

Solve the TOV equations for each central pressure.

# ARGUMENTS
- `eos::NamedTuple`                          : EOS input, as from [`build_tov_eos`](@ref).
- `central_pressures::AbstractVector{<:Real}`: central pressures in M_sun^-2.

# RETURNS
- `NamedTuple`: `(; mass, radius, compactness, central_pressure)` with mass in M_sun,
  radius in km, and central pressure in M_sun^-2.
"""
function solve_mass_radius(eos::NamedTuple, central_pressures::AbstractVector{<:Real})
    stars = [
        solve_tov(eos.energy_density, pressure, eos.surface_pressure)
        for pressure in central_pressures
        ]
    mass = [star.mass for star in stars]
    radius = [star.radius for star in stars] .* LENGTH_UNIT_KM
    compactness = [star.mass / star.radius for star in stars]
    central_pressure = collect(central_pressures)
    return (; mass, radius, compactness, central_pressure)
end


"""
    find_compactness_crossing(sequence, target)

Find the first star of `sequence` with compactness `target`, by interpolation.

Mass and radius are interpolated linearly, the central pressure logarithmically.

# ARGUMENTS
- `sequence::NamedTuple`: stellar sequence, as from [`solve_mass_radius`](@ref).
- `target::Real`        : compactness to find.

# RETURNS
- `NamedTuple`: `(; mass, radius, compactness, central_pressure)` of the crossing.

# THROWS
- `DomainError`: if the compactness of `sequence` does not cross `target`.
"""
function find_compactness_crossing(sequence::NamedTuple, target::Real)
    compactness = sequence.compactness
    i = findfirst(
        k -> (compactness[k] - target) * (compactness[k + 1] - target) <= 0,
        1:(length(compactness) - 1),
        )
    isnothing(i) && throw(DomainError(
        target,
        "stellar sequence does not reach this compactness; extend its central pressures",
        ))

    fraction = (target - compactness[i]) / (compactness[i + 1] - compactness[i])
    # linear interpolated quantities
    mass = sequence.mass[i] + fraction * (sequence.mass[i + 1] - sequence.mass[i])
    radius = sequence.radius[i] + fraction * (sequence.radius[i + 1] - sequence.radius[i])
    # log interpolated quantities
    pressure_ratio = sequence.central_pressure[i + 1] / sequence.central_pressure[i]
    central_pressure = sequence.central_pressure[i] * pressure_ratio^fraction
    
    return (; mass, radius, compactness=target, central_pressure)
end


"""
    compute_tolman_vii_sequence(crossing)

Compute the stellar sequence of the Tolman VII EOS defined by the star `crossing`.

The EOS of the Tolman VII star (`mu = 1`) with the mass and radius of `crossing` is
solved for central pressures up to its own central pressure. Stars with radius above
`MAXIMUM_RADIUS_KM` are dropped, and `N_OUTPUT_STARS` stars are kept, including both
ends. The surface is placed at `1e-14` times the central pressure of the Tolman VII
star; as `epsilon ∝ sqrt(P)` near the surface, the neglected layer is thinner than
`1e-6` of the radius for all stars of the sequence.

# ARGUMENTS
- `crossing::NamedTuple`: star with fields `mass` (M_sun) and `radius` (km).

# RETURNS
- `NamedTuple`: `(; eos, sequence, marker_indices)` with the [`TolmanVIIEOS`](@ref),
  the kept sequence, and `N_MARKER_STARS` evenly spaced indices into it for markers.

# THROWS
- `DomainError`: if fewer than `N_OUTPUT_STARS` stars lie within `MAXIMUM_RADIUS_KM`.
"""
function compute_tolman_vii_sequence(crossing::NamedTuple)
    eos = TolmanVIIEOS(crossing.mass, crossing.radius / LENGTH_UNIT_KM)
    central_pressures = exp.(range(
        log(MINIMUM_CENTRAL_PRESSURE), log(eos.central_pressure); length=N_SEQUENCE_STARS,
        ))
    central_pressures[end] = eos.central_pressure  # exp(log(x)) can round above x
    solver_eos = (;
        energy_density   =Base.Fix1(energy_density, eos),
        surface_pressure =1e-14 * eos.central_pressure,
        )
    dense = solve_mass_radius(solver_eos, central_pressures)

    within_cap = findall(<=(MAXIMUM_RADIUS_KM), dense.radius)
    length(within_cap) >= N_OUTPUT_STARS || throw(DomainError(
        length(within_cap),
        "too few Tolman VII stars within $MAXIMUM_RADIUS_KM km; increase "
        * "N_SEQUENCE_STARS or MAXIMUM_RADIUS_KM",
        ))

    kept_positions = round.(Int, range(1, length(within_cap); length=N_OUTPUT_STARS))
    kept = within_cap[unique(kept_positions)]
    sequence = map(field -> field[kept], dense)
    marker_indices = round.(Int, range(1, length(kept); length=N_MARKER_STARS))
    return (; eos, sequence, marker_indices)
end


"""
    compute_tolman_vii_eos_curve(eos; n_points=400)

Evaluate the Tolman VII EOS as a curve `(epsilon(rho), p(rho))` through the star.

# ARGUMENTS
- `eos::TolmanVIIEOS`: Tolman VII EOS.

# KEYWORDS
- `n_points::Integer=400`: number of points in the dimensionless radius `rho`.

# RETURNS
- `NamedTuple`: `(; energy_density, pressure)` in MeV fm^-3, from center to surface.
"""
function compute_tolman_vii_eos_curve(eos::TolmanVIIEOS; n_points::Integer=400)
    rho = range(0.0, 1.0; length=n_points)
    scale = eos.kappa_r2 * MEV_FM3_TO_TOV
    energy_density = [epsilonDL(eos.tvii, r) for r in rho] ./ scale
    pressure = [pressureDL(eos.tvii, r) for r in rho] ./ scale
    return (; energy_density, pressure)
end


"""
    compute_profiles(sly4_eos, crossing; n_points=400)

Compute the radial profiles of the SLy4, Tolman VII and constant density stars.

The SLy4 star is solved at the central pressure of `crossing`. The Tolman VII (`mu = 1`)
and constant density (`mu = 0`) stars have the compactness of `crossing`. All profiles
are functions of `xi = r/R`, with the dimensionless combinations `kappa*R^2*epsilon` and
`kappa*R^2*p`, `kappa = 8pi`, and the metric functions `f = -g_tt`, `h = 1/g_rr`.

# ARGUMENTS
- `sly4_eos::NamedTuple`: SLy4 EOS input, as from [`build_tov_eos`](@ref).
- `crossing::NamedTuple`: SLy4 star at the causality limit, as from
  [`find_compactness_crossing`](@ref).

# KEYWORDS
- `n_points::Integer=400`: number of points of the analytic profiles.

# RETURNS
- `NamedTuple`: `(; sly4, tolman_vii, constant_density)`, each with fields `xi`, `f`
  and `h`; `sly4` and `tolman_vii` also with `energy_density` and `pressure`.
"""
function compute_profiles(
    sly4_eos::NamedTuple,
    crossing::NamedTuple;
    n_points::Integer=400,
    )

    star = solve_tov(
        sly4_eos.energy_density, crossing.central_pressure, sly4_eos.surface_pressure,
        )
    kappa_r2 = 8pi * star.radius^2
    sly4 = (
        xi             =star.r ./ star.radius,
        energy_density =kappa_r2 .* star.energy_density,
        pressure       =kappa_r2 .* star.pressure,
        f              =exp.(2 .* star.nu),
        h              =1 .- 2 .* star.m ./ star.r,
        )

    xi = collect(range(0.0, 1.0; length=n_points))
    tvii = TolmanVIIdl(compactness=crossing.compactness, mu=1.0)
    tolman_vii = (
        xi             =xi,
        energy_density =[epsilonDL(tvii, x) for x in xi],
        pressure       =[pressureDL(tvii, x) for x in xi],
        f              =[ffun(tvii, x) for x in xi],
        h              =[hfun(tvii, x) for x in xi],
        )

    constant = TolmanVIIdl(compactness=crossing.compactness, mu=0.0)
    constant_density = (
        xi =xi,
        f  =[ffun(constant, x) for x in xi],
        h  =[hfun(constant, x) for x in xi],
        )

    return (; sly4, tolman_vii, constant_density)
end


"""
    plot_equations_of_state(sly4, sly4_with_crust, tolman_vii)

Plot energy density against pressure for the three EOS on logarithmic axes.

Only finite, strictly positive values are plotted.

# ARGUMENTS
- `sly4::NamedTuple`           : SLy4 table without crust.
- `sly4_with_crust::NamedTuple`: SLy4 table with the BPS crust.
- `tolman_vii::NamedTuple`     : Tolman VII EOS curve, as from
  [`compute_tolman_vii_eos_curve`](@ref).

# RETURNS
- `Figure`: the figure.
"""
function plot_equations_of_state(
    sly4::NamedTuple,
    sly4_with_crust::NamedTuple,
    tolman_vii::NamedTuple,
    )

    figure = Figure(size=FIGURE_SIZE)
    axis = Axis(
        figure[1, 1];
        xscale =log10,
        yscale =log10,
        xlabel =L"P\;[\mathrm{MeV/fm^3}]",
        ylabel =L"\epsilon\;[\mathrm{MeV/fm^3}]",
        )

    curves = (
        (sly4_with_crust, L"\mathrm{SLy4\ +\ crust}", :darkorange, :solid),
        (sly4, L"\mathrm{SLy4}", :black, :dash),
        (tolman_vii, L"\mathrm{Tolman\ VII}", :dodgerblue, :solid),
        )
    for (eos, label, color, linestyle) in curves
        is_valid = (
            isfinite.(eos.pressure) .& isfinite.(eos.energy_density)
            .& (eos.pressure .> 0) .& (eos.energy_density .> 0)
            )
        lines!(
            axis, eos.pressure[is_valid], eos.energy_density[is_valid];
            label     =label,
            color     =color,
            linestyle =linestyle,
            linewidth =3,
            )
    end

    axislegend(axis; position=:rb)
    return figure
end


"""
    plot_compactness_radius(sly4, tolman_vii, crossing)

Plot compactness against radius for the SLy4 and Tolman VII sequences.

The shaded regions mark the acausal and the divergent-pressure Tolman VII stars, and
the star marks `crossing`.

# ARGUMENTS
- `sly4::NamedTuple`      : SLy4 sequence, as from [`solve_mass_radius`](@ref).
- `tolman_vii::NamedTuple`: Tolman VII result, as from
  [`compute_tolman_vii_sequence`](@ref).
- `crossing::NamedTuple`  : SLy4 star at the causality limit.

# RETURNS
- `Figure`: the figure.
"""
function plot_compactness_radius(
    sly4::NamedTuple,
    tolman_vii::NamedTuple,
    crossing::NamedTuple,
    )

    tolman = tolman_vii.sequence
    markers = tolman_vii.marker_indices
    radius_min = min(minimum(sly4.radius), minimum(tolman.radius))
    radius_max = max(maximum(sly4.radius), maximum(tolman.radius))
    padding = 0.03 * (radius_max - radius_min)
    x_left = radius_min - padding
    x_right = radius_max + padding
    y_bottom = max(0.0, min(minimum(sly4.compactness), minimum(tolman.compactness)) - 0.02)
    y_top = max(0.43, maximum(sly4.compactness) + 0.02)

    figure = Figure(size=FIGURE_SIZE)
    axis = Axis(
        figure[1, 1];
        xlabel=L"\mathrm{Radius}\;[\mathrm{km}]",
        ylabel=L"Compactness",
        )

    band!(
        axis, [x_left, x_right], fill(COMPACTNESS_CAUSAL, 2), fill(COMPACTNESS_CRITICAL, 2);
        color=(:grey, 0.14),
        )
    band!(
        axis, [x_left, x_right], fill(COMPACTNESS_CRITICAL, 2), fill(y_top, 2);
        color=(:grey, 0.25),
        )
    hlines!(
        axis, [COMPACTNESS_CAUSAL, COMPACTNESS_CRITICAL];
        color=:grey40, linestyle=:dash, linewidth=2,
        )
    text!(
        axis, x_right - padding, COMPACTNESS_CRITICAL - 0.01;
        text     =L"\mathrm{Acausal\ Tolman\ VII}",
        align    =(:right, :top),
        color    =:grey30,
        fontsize =ANNOTATION_SIZE,
        )
    text!(
        axis, x_right - padding, y_top - 0.01;
        text     =L"\mathrm{Divergent\ central\ pressure}",
        align    =(:right, :top),
        color    =:grey25,
        fontsize =ANNOTATION_SIZE,
        )

    sly4_line = lines!(axis, sly4.radius, sly4.compactness; color=:darkorange, linewidth=3)
    tolman_line = lines!(
        axis, tolman.radius, tolman.compactness;
        color=:dodgerblue, linewidth=3,
        )
    scatter!(
        axis, tolman.radius[markers], tolman.compactness[markers];
        color=:dodgerblue, strokecolor=:white, strokewidth=1, markersize=9,
        )
    scatter!(
        axis, [crossing.radius], [crossing.compactness];
        color=:black, marker=:star5, markersize=16,
        )

    xlims!(axis, x_left, x_right)
    ylims!(axis, y_bottom, y_top)
    axislegend(
        axis, [sly4_line, tolman_line],
        [L"\mathrm{SLy4}", L"\mathrm{Tolman\ VII}"];
        position=:lb,
        )
    return figure
end


"""
    plot_mass_radius(sly4, tolman_vii, crossing)

Plot mass against radius for the SLy4 and Tolman VII sequences.

For fixed compactness `C`, the mass threshold is linear in radius,
`M/M_sun = C*R/(G*M_sun/c^2)`. The shaded regions mark the acausal and the
divergent-pressure Tolman VII stars, and the star marks `crossing`.

# ARGUMENTS
- `sly4::NamedTuple`      : SLy4 sequence, as from [`solve_mass_radius`](@ref).
- `tolman_vii::NamedTuple`: Tolman VII result, as from
  [`compute_tolman_vii_sequence`](@ref).
- `crossing::NamedTuple`  : SLy4 star at the causality limit.

# RETURNS
- `Figure`: the figure.
"""
function plot_mass_radius(sly4::NamedTuple, tolman_vii::NamedTuple, crossing::NamedTuple)
    tolman = tolman_vii.sequence
    markers = tolman_vii.marker_indices
    radius_min = min(minimum(sly4.radius), minimum(tolman.radius))
    radius_max = max(maximum(sly4.radius), maximum(tolman.radius))
    padding = 0.03 * (radius_max - radius_min)
    x_left = radius_min - padding
    x_right = radius_max + padding

    threshold_radii = [x_left, x_right]
    causal_mass = COMPACTNESS_CAUSAL .* threshold_radii ./ LENGTH_UNIT_KM
    critical_mass = COMPACTNESS_CRITICAL .* threshold_radii ./ LENGTH_UNIT_KM
    mass_top = 1.08 * max(maximum(sly4.mass), maximum(tolman.mass), maximum(critical_mass))

    figure = Figure(size=FIGURE_SIZE)
    axis = Axis(
        figure[1, 1];
        xlabel=L"\mathrm{Radius}\;[\mathrm{km}]",
        ylabel=L"M\;[M_\odot]",
        )

    band!(axis, threshold_radii, causal_mass, critical_mass; color=(:grey, 0.14))
    band!(axis, threshold_radii, critical_mass, fill(mass_top, 2); color=(:grey, 0.25))
    for threshold_mass in (causal_mass, critical_mass)
        lines!(
            axis, threshold_radii, threshold_mass;
            color=:grey40, linestyle=:dash, linewidth=2,
            )
    end

    annotation_radius = x_right - padding
    annotation_compactness = (COMPACTNESS_CAUSAL + COMPACTNESS_CRITICAL) / 2
    text!(
        axis,
        annotation_radius,
        annotation_compactness * annotation_radius / LENGTH_UNIT_KM;
        text     =L"\mathrm{Acausal\ Tolman\ VII}",
        align    =(:right, :top),
        color    =:grey30,
        fontsize =ANNOTATION_SIZE,
        )
    text!(
        axis, annotation_radius, 0.98 * mass_top;
        text     =L"\mathrm{Divergent\ central\ pressure}",
        align    =(:right, :top),
        color    =:grey25,
        fontsize =ANNOTATION_SIZE,
        )

    sly4_line = lines!(axis, sly4.radius, sly4.mass; color=:darkorange, linewidth=3)
    tolman_line = lines!(axis, tolman.radius, tolman.mass; color=:dodgerblue, linewidth=3)
    scatter!(
        axis, tolman.radius[markers], tolman.mass[markers];
        color=:dodgerblue, strokecolor=:white, strokewidth=1, markersize=9,
        )
    scatter!(
        axis, [crossing.radius], [crossing.mass];
        color=:black, marker=:star5, markersize=16,
        )

    xlims!(axis, x_left, x_right)
    ylims!(axis, 0.0, mass_top)
    axislegend(
        axis, [sly4_line, tolman_line],
        [L"\mathrm{SLy4}", L"\mathrm{Tolman\ VII}"];
        position=:lb,
        )
    return figure
end


"""
    plot_energy_pressure_profiles(profiles)

Plot the dimensionless energy density and pressure profiles of the SLy4 and Tolman VII
stars.

# ARGUMENTS
- `profiles::NamedTuple`: profiles, as from [`compute_profiles`](@ref).

# RETURNS
- `Figure`: the figure.
"""
function plot_energy_pressure_profiles(profiles::NamedTuple)
    tolman = profiles.tolman_vii
    sly4 = profiles.sly4

    figure = Figure(size=FIGURE_SIZE)
    axis = Axis(
        figure[1, 1];
        xlabel=L"\rho=r/\bar{r}",
        ylabel=L"\tilde{\epsilon},\,\tilde{p}",
        )

    lines!(
        axis, tolman.xi, tolman.energy_density;
        color=:dodgerblue, linewidth=3, label=L"\mathrm{Tolman\ VII},\ \tilde{\epsilon}",
        )
    lines!(
        axis, tolman.xi, tolman.pressure;
        color=:dodgerblue, linewidth=3, linestyle=:dash,
        label=L"\mathrm{Tolman\ VII},\ \tilde{p}",
        )
    lines!(
        axis, sly4.xi, sly4.energy_density;
        color=:darkorange, linewidth=3, label=L"\mathrm{SLy4},\ \tilde{\epsilon}",
        )
    lines!(
        axis, sly4.xi, sly4.pressure;
        color=:darkorange, linewidth=3, linestyle=:dash,
        label=L"\mathrm{SLy4},\ \tilde{p}",
        )

    xlims!(axis, 0, 1)
    ylims!(axis, -0.2, 4.2)
    axislegend(axis; position=:rt)
    return figure
end


"""
    plot_metric_profiles(profiles; should_include_constant_density=false)

Plot the metric functions `f = -g_tt` and `h = 1/g_rr` of the SLy4 and Tolman VII stars.

# ARGUMENTS
- `profiles::NamedTuple`: profiles, as from [`compute_profiles`](@ref).

# KEYWORDS
- `should_include_constant_density::Bool=false`: whether the constant density star is
  added.

# RETURNS
- `Figure`: the figure.
"""
function plot_metric_profiles(
    profiles::NamedTuple;
    should_include_constant_density::Bool=false,
    )

    curves = (
        (profiles.tolman_vii, "\\mathrm{Tolman\\ VII}", :dodgerblue),
        (profiles.sly4, "\\mathrm{SLy4}", :darkorange),
        )
    if should_include_constant_density
        curves = (
            curves...,
            (profiles.constant_density, "\\mathrm{Constant\\ density}", :crimson),
            )
    end

    figure = Figure(size=FIGURE_SIZE)
    axis = Axis(
        figure[1, 1];
        xlabel=L"\rho=r/\bar{r}",
        ylabel=L"f,\,h",
        )
    for (profile, name, color) in curves
        lines!(
            axis, profile.xi, profile.f;
            color=color, linewidth=3, label=L"%$(name),\ f",
            )
        lines!(
            axis, profile.xi, profile.h;
            color=color, linewidth=3, linestyle=:dash, label=L"%$(name),\ h",
            )
    end

    xlims!(axis, 0, 1)
    if should_include_constant_density
        ylims!(axis, 0, 1.4)
        axislegend(axis; position=:rt, nbanks=2)
    else
        ylims!(axis, 0, 1.1)
        axislegend(axis; position=:rt)
    end

    return figure
end


"""
    save_results(path, sly4, crossing, tolman_vii)

Save the SLy4 and Tolman VII sequences and the causal crossing to an HDF5 file.

An existing file at `path` is replaced.

# ARGUMENTS
- `path::AbstractString`  : HDF5 file to write.
- `sly4::NamedTuple`      : SLy4 sequence, as from [`solve_mass_radius`](@ref).
- `crossing::NamedTuple`  : SLy4 star at the causality limit.
- `tolman_vii::NamedTuple`: Tolman VII result, as from
  [`compute_tolman_vii_sequence`](@ref).

# RETURNS
- `String`: `path`.
"""
function save_results(
    path::AbstractString,
    sly4::NamedTuple,
    crossing::NamedTuple,
    tolman_vii::NamedTuple,
    )

    mkpath(dirname(path))
    tolman = tolman_vii.sequence
    h5open(path, "w") do file
        metadata = attrs(create_group(file, "metadata"))
        metadata["description"] =
            "Tolman VII mass-radius relation derived at the SLy4 causal crossing"
        metadata["source_eos"] = "SLy4 (CompOSE RG(SLY4)) with BPS crust"
        metadata["crust_transition_density_fm_minus3"] = CRUST_TRANSITION_DENSITY
        metadata["causal_compactness"] = crossing.compactness
        metadata["causal_mass_solar"] = crossing.mass
        metadata["causal_radius_km"] = crossing.radius
        metadata["tolman_mu"] = 1.0
        metadata["maximum_radius_km"] = MAXIMUM_RADIUS_KM
        metadata["number_of_points"] = length(tolman.mass)

        sly4_group = create_group(file, "sly4_compactness_radius")
        sly4_group["mass_solar"] = sly4.mass
        sly4_group["radius_km"] = sly4.radius
        sly4_group["compactness"] = sly4.compactness
        attrs(sly4_group["mass_solar"])["unit"] = "M_sun"
        attrs(sly4_group["radius_km"])["unit"] = "km"
        attrs(sly4_group["compactness"])["unit"] = "dimensionless"

        tolman_group = create_group(file, "tolman_vii_mass_radius")
        tolman_group["mass_solar"] = tolman.mass
        tolman_group["radius_km"] = tolman.radius
        tolman_group["compactness"] = tolman.compactness
        tolman_group["central_pressure_cgs"] = tolman.central_pressure ./ CGS_TO_TOV
        tolman_group["selected_indices"] = tolman_vii.marker_indices
        attrs(tolman_group["mass_solar"])["unit"] = "M_sun"
        attrs(tolman_group["radius_km"])["unit"] = "km"
        attrs(tolman_group["compactness"])["unit"] = "dimensionless"
        attrs(tolman_group["central_pressure_cgs"])["unit"] = "erg/cm^3"
        attrs(tolman_group["selected_indices"])["indexing"] = "Julia one-based"
    end

    return path
end


"""
    main()

Compute all results, save all figures to `FIGURE_DIR` and the sequences to `DATA_PATH`.
"""
function main()
    apply_plot_theme()

    sly4 = read_compose_eos(COMPOSE_DIR)
    sly4_with_crust = add_crust(sly4, read_bps_table(BPS_PATH), CRUST_TRANSITION_DENSITY)
    sly4_eos = build_tov_eos(sly4_with_crust)
    central_pressures = exp.(range(
        log(MINIMUM_CENTRAL_PRESSURE), log(last(sly4_with_crust.pressure) * MEV_FM3_TO_TOV);
        length=N_SEQUENCE_STARS,
        ))
    sly4_sequence = solve_mass_radius(sly4_eos, central_pressures)
    crossing = find_compactness_crossing(sly4_sequence, COMPACTNESS_CAUSAL)
    @info "Found SLy4 causal crossing" crossing.mass crossing.radius

    tolman_vii = compute_tolman_vii_sequence(crossing)
    tolman_vii_curve = compute_tolman_vii_eos_curve(tolman_vii.eos)
    profiles = compute_profiles(sly4_eos, crossing)

    save_figure(
        plot_equations_of_state(sly4, sly4_with_crust, tolman_vii_curve),
        "tolman_vii_equations_of_state",
        )
    save_figure(
        plot_compactness_radius(sly4_sequence, tolman_vii, crossing),
        "tolman_vii_compactness_radius",
        )
    save_figure(
        plot_mass_radius(sly4_sequence, tolman_vii, crossing),
        "tolman_vii_mass_radius",
        )
    save_figure(
        plot_energy_pressure_profiles(profiles),
        "tolman_vii_energy_pressure_profiles",
        )
    save_figure(plot_metric_profiles(profiles), "tolman_vii_metric_profiles")
    save_figure(
        plot_metric_profiles(profiles; should_include_constant_density=true),
        "tolman_vii_sly4_constant_density_metric_profiles",
        )
    save_results(DATA_PATH, sly4_sequence, crossing, tolman_vii)
    @info "Saved figures and data" FIGURE_DIR DATA_PATH
    return nothing
end


if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
