using OrdinaryDiffEqVerner: ODEProblem, ReturnCode, Vern7, solve


"""
    solve_tov(energy_density, central_pressure, surface_pressure; n_points=400)

Solve the TOV equations for a barotropic EOS, with the log-pressure as radial variable.

Units are G = c = M_sun = 1: masses in M_sun, lengths in G*M_sun/c^2 (≈ 1.4766 km),
pressures and energy densities in M_sun^-2.

# ARGUMENTS
- `energy_density::Function`  : EOS, energy density as function of the pressure.
- `central_pressure::Real`    : central pressure.
- `surface_pressure::Real`    : pressure at which the surface is placed.

# KEYWORDS
- `n_points::Integer=400`: number of profile points, half of them evenly spaced in the
  pressure and half in its logarithm, such that core and crust are both resolved.

# RETURNS
- `NamedTuple`: `(; mass, radius, r, pressure, energy_density, m, nu)` with the
  gravitational mass, the areal radius, and the profiles from center to surface of
  radius, pressure, energy density, enclosed mass and metric potential `nu`,
  `g_tt = -exp(2nu)`, matched to the Schwarzschild exterior at the surface.

# THROWS
- `ArgumentError`: if not `0 < surface_pressure < central_pressure`.
- `DomainError`  : if the integration fails at this central pressure.

# NOTES
With `x = log(P)` the TOV equations read

    dr/dx  = -P*r*(r - 2m)/((epsilon + P)*(m + 4pi*r^3*P)),
    dm/dx  = 4pi*r^2*epsilon*dr/dx,
    dnu/dx = -P/(epsilon + P).

They are integrated from the radius `r0 = 1e-4/sqrt(epsilon_c)`, with initial values
from the Taylor expansion about the center, to `x = log(surface_pressure)`. In
contrast to the radius as variable, the error control then resolves the pressure
relative to its size down to the surface, which spans many orders of magnitude in a
neutron star crust, and the surface needs no event detection. The layer with
`P < surface_pressure` is neglected.
"""
function solve_tov(
    energy_density::Function,
    central_pressure::Real,
    surface_pressure::Real;
    n_points::Integer=400,
    )

    is_ordered = 0 < surface_pressure < central_pressure
    is_ordered || throw(ArgumentError(
        "need 0 < surface_pressure < central_pressure, got surface_pressure = "
        * "$surface_pressure and central_pressure = $central_pressure",
        ))

    epsilon_c = energy_density(central_pressure)
    r0 = 1e-4 / sqrt(epsilon_c)
    pressure_0 = (
        central_pressure
        - (2pi / 3) * (epsilon_c + central_pressure)
        * (epsilon_c + 3central_pressure) * r0^2
        )
    m0 = (4pi / 3) * epsilon_c * r0^3

    x_log_span = (log(pressure_0), log(surface_pressure))
    x_linear = log.(range(surface_pressure, pressure_0; length=n_points ÷ 2))
    x_logarithmic = range(x_log_span[2], x_log_span[1]; length=n_points ÷ 2)
    x_save = sort(unique(vcat(x_linear, x_logarithmic)); rev=true)

    problem = ODEProblem(_tov_rhs!, [r0, m0, 0.0], x_log_span, energy_density)
    solution = solve(problem, Vern7(); reltol=1e-10, abstol=1e-12, saveat=x_save)
    solution.retcode == ReturnCode.Success || throw(DomainError(
        central_pressure,
        "TOV integration failed with return code $(solution.retcode); check that the "
        * "EOS covers the pressures from surface_pressure to central_pressure",
        ))

    r = solution[1, :]
    m = solution[2, :]
    pressure = exp.(solution.t)
    mass = m[end]
    radius = r[end]
    nu = solution[3, :] .- solution[3, end] .+ log(1 - 2mass / radius) / 2
    return (; mass, radius, r, pressure, energy_density=energy_density.(pressure), m, nu)
end


"""
    _tov_rhs!(du, u, energy_density, x)

Evaluate the TOV equations for the state `u = [r, m, nu]` at `x = log(P)`.
"""
function _tov_rhs!(du, u, energy_density, x)
    r, m, _ = u
    pressure = exp(x)
    epsilon = energy_density(pressure)
    dr_dx = (
        -pressure * r * (r - 2m)
        / ((epsilon + pressure) * (m + 4pi * r^3 * pressure))
        )

    du[1] = dr_dx
    du[2] = 4pi * r^2 * epsilon * dr_dx
    du[3] = -pressure / (epsilon + pressure)
    return nothing
end
