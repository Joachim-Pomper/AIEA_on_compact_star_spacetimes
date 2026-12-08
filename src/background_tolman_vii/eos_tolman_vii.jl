include(joinpath(@__DIR__, "background_tolman_vii.jl"))


"""
    TolmanVIIEOS(mass, radius)

Construct the exact barotropic EOS of the Tolman VII star with `mu = 1`.

Evaluate it with [`energy_density`](@ref). Units are G = c = M_sun = 1.

# FIELDS
- `tvii::TolmanVIIdl`          : Tolman VII spacetime of the star.
- `kappa_r2::Float64`          : `8pi*radius^2`, converts to units G = c = M_sun = 1.
- `central_pressure::Float64`  : central pressure of the star in M_sun^-2.

# ARGUMENTS
- `mass::Real`  : gravitational mass in M_sun.
- `radius::Real`: areal radius in units of G*M_sun/c^2 (≈ 1.4766 km).

# THROWS
- `ArgumentError`: if `mass` or `radius` is not positive.
- `DomainError`  : if the compactness `mass/radius` is at or above the critical value
  ≈ 0.3862, where the central pressure diverges.

# NOTES
The EOS covers `0 <= P <= central_pressure`.
"""
struct TolmanVIIEOS
    tvii            ::TolmanVIIdl
    kappa_r2        ::Float64
    central_pressure::Float64

    function TolmanVIIEOS(mass::Real, radius::Real)
        mass > 0 || throw(ArgumentError("mass must be positive, got $mass"))
        radius > 0 || throw(ArgumentError("radius must be positive, got $radius"))

        tvii = TolmanVIIdl(compactness=mass / radius, mu=1.0)
        kappa_r2 = 8pi * radius^2
        central_pressure = pressureDL(tvii, 0.0) / kappa_r2
        central_pressure > 0 || throw(DomainError(
            tvii.c,
            "Tolman VII central pressure is not finite and positive at this compactness; "
            * "use a compactness below the critical value ≈ 0.3862.",
            ))

        return new(tvii, kappa_r2, central_pressure)
    end
end


"""
    energy_density(eos, pressure)

Compute the energy density of the Tolman VII EOS at `pressure`.

The pressure is inverted for the dimensionless radius `rho` by bisection on the
analytic pressure [`pressureDL`](@ref), and `epsilon(rho)` is returned.

# ARGUMENTS
- `eos::TolmanVIIEOS`: Tolman VII EOS.
- `pressure::Real`   : pressure in M_sun^-2, `0 <= pressure <= eos.central_pressure`.

# RETURNS
- `Float64`: the energy density in M_sun^-2.

# THROWS
- `DomainError`: if `pressure` lies outside `0 <= pressure <= eos.central_pressure`.
"""
function energy_density(eos::TolmanVIIEOS, pressure::Real)
    is_in_range = 0 <= pressure <= eos.central_pressure
    is_in_range || throw(DomainError(
        pressure,
        "pressure outside the Tolman VII EOS range [0, $(eos.central_pressure)]",
        ))

    pressure_dl = pressure * eos.kappa_r2
    rho_low = 0.0
    rho_high = 1.0
    for _ in 1:60  # pressureDL decreases from rho = 0 to rho = 1
        rho_mid = (rho_low + rho_high) / 2
        if pressureDL(eos.tvii, rho_mid) > pressure_dl
            rho_low = rho_mid
        else
            rho_high = rho_mid
        end
    end

    rho = (rho_low + rho_high) / 2
    return epsilonDL(eos.tvii, rho) / eos.kappa_r2
end

