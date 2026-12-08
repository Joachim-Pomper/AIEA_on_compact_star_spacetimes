"""
    TolmanVIIdl(; compactness, mu=1.0)

Construct a Tolman VII spacetime in dimensionless coordinates, with the radius of the
star as length scale.

# FIELDS
- `c::Float64`            : compactness `C = GM/(Rc^2)`.
- `r::Float64`            : radius of the star, `1.0` in these units.
- `mu::Float64`           : self-boundedness, `epsilon(R) = epsilon_c*(1 - mu)`.
- `q::Float64`            : integration constant `sqrt(6mu*C/(5 - 3mu))`.
- `z1::Float64`           : surface value `z(1)` of the auxiliary z-radius.
- `inv_w_surface::Float64`: inverse `1/w(1)` of the log argument of `z(rho)`.
- `c_density::Float64`    : central energy density `kappa*R^2*epsilon_c`.

# KEYWORDS
- `compactness::Real`: compactness `C = GM/(Rc^2)`.
- `mu::Real=1.0`     : self-boundedness; `mu = 1` is the classic Tolman VII star.

# NOTES
For `mu == 0` the spacetime reduces to the constant density star (Schwarzschild
interior solution). The auxiliary quantities `q`, `z1` and `inv_w_surface` then
vanish, and [`zfun`](@ref), [`wtfun`](@ref) and [`ufun`](@ref) throw an
`ArgumentError`.
"""
struct TolmanVIIdl

    c::Float64           # Compactness (dimensionless)
    r::Float64           # Radius of the Star (dimensionless)
    mu::Float64          # self-boundedness (dimensionless)
    q::Float64           # integration constant 1 (dimensionless)
    z1::Float64          # integration constant 2 (dimensionless)
    inv_w_surface::Float64 # 1/w(1), inverse log argument of z(rho) at rho = 1
    c_density::Float64   # central energy density kappa*R^2*epsilon_c
    
    function TolmanVIIdl(; compactness::Real, mu::Real=1.0)

        c = Float64(compactness)
        r = 1.0
        mu_f = Float64(mu)
        q = sqrt(6.0 * mu_f * c / (5.0 - 3.0 * mu_f))
        z1 = atan(q * sqrt(1.0 - 2.0 * c) / c)
        # 1/w(1) = mu / (sqrt(1-2C)*mu + q*(5/6 - mu)), free of 1/mu terms;
        # it vanishes like sqrt(mu) for mu -> 0 (0/0 at mu == 0, set to limit)
        inv_w_surface = mu_f == 0.0 ? 0.0 :
                        mu_f / (sqrt(1.0 - 2.0 * c) * mu_f + q * (5.0 / 6.0 - mu_f))
        c_dens = 30.0 * c / (5.0 - 3.0 * mu_f)

        return new(c, r, mu_f, q, z1, inv_w_surface, c_dens)
    end
end


"""
    epsilonDL(obj, rho)

Compute the dimensionless Tolman VII energy density `kappa*R^2*epsilon(rho)`.

# ARGUMENTS
- `obj::TolmanVIIdl`: Tolman VII spacetime.
- `rho::Float64`    : dimensionless radius, `0 <= rho <= 1`.

# RETURNS
- `Float64`: the dimensionless energy density `kappa*R^2*epsilon(rho)`.
"""
function epsilonDL(obj::TolmanVIIdl, rho::Float64)
    return obj.c_density * (1 - obj.mu * rho^2)
end


"""
    epsilonPrimeDL(obj, rho)

Compute the derivative of `kappa*R^2*epsilon(rho)` with respect to `rho`.

# ARGUMENTS
- `obj::TolmanVIIdl`: Tolman VII spacetime.
- `rho::Float64`    : dimensionless radius, `0 <= rho <= 1`.

# RETURNS
- `Float64`: the derivative `kappa*R^2*d(epsilon)/d(rho)`.
"""
function epsilonPrimeDL(obj::TolmanVIIdl, rho::Float64)
    return -2 * obj.c_density * obj.mu * rho
end


"""
    pressureDL(obj, rho)

Compute the dimensionless Tolman VII pressure `kappa*R^2*p(rho)`.

The pressure is `kappa*R^2*p = 2*(q*sqrt(h)*cot(z) - C*(5 - 3mu*rho^2)/(5 - 3mu))`
and vanishes at the surface `rho = 1`.

# ARGUMENTS
- `obj::TolmanVIIdl`: Tolman VII spacetime.
- `rho::Float64`    : dimensionless radius, `0 <= rho <= 1`.

# RETURNS
- `Float64`: the dimensionless pressure `kappa*R^2*p(rho)`.

# NOTES
For `mu == 0` the constant density (Schwarzschild interior) expression
`kappa*R^2*p = c_density*(sqrt(h) - sqrt(1-2C))/(3sqrt(1-2C) - sqrt(h))` is used.
"""
function pressureDL(obj::TolmanVIIdl, rho::Float64)
    sqrt_h = sqrt(hfun(obj, rho))
    if obj.mu == 0.0
        a = sqrt(1 - 2obj.c)
        return obj.c_density * (sqrt_h - a) / (3a - sqrt_h)
    else
        return 2 * (
            obj.q * sqrt_h * ufun(obj, rho)
            - obj.c * (5 - 3obj.mu * rho^2) / (5 - 3obj.mu)
            )
    end
end


"""
    hfun(obj, rho)

Compute the radial metric function `h(rho) = 1/g_rr` of the Tolman VII spacetime.

# ARGUMENTS
- `obj::TolmanVIIdl`: Tolman VII spacetime.
- `rho::Float64`    : dimensionless radius, `0 <= rho <= 1`.

# RETURNS
- `Float64`: `h = 1 - 2C*rho^2*(5 - 3mu*rho^2)/(5 - 3mu)`.
"""
function hfun(obj::TolmanVIIdl, rho::Float64)
    return 1-2*obj.c*rho^2 * (5-3*obj.mu*rho^2)/(5-3*obj.mu)
end


"""
    ffun(obj, rho)

Compute the temporal metric function `f(rho) = -g_tt` of the Tolman VII spacetime.

`f` is normalized to match the Schwarzschild exterior, `f(1) = 1 - 2C`.

# ARGUMENTS
- `obj::TolmanVIIdl`: Tolman VII spacetime.
- `rho::Float64`    : dimensionless radius, `0 <= rho <= 1`.

# RETURNS
- `Float64`: `f = (1 - 2C)*(sin(z)/sin(z1))^2`.

# NOTES
For `mu == 0` the constant density (Schwarzschild interior) expression
`f = (3sqrt(1-2C) - sqrt(h))^2/4` is used, since the general expression is undefined
there. For `mu << 1` the general expression may suffer from numerical cancellation.
"""
function ffun(obj::TolmanVIIdl, rho::Float64)
    if obj.mu == 0.0
        return 0.25 * (3sqrt(1 - 2obj.c) - sqrt(hfun(obj, rho)))^2
    else
        return (1 - 2obj.c) * (sin(zfun(obj, rho)) / sin(obj.z1))^2
    end
end


"""
    fprimefun(obj, rho)

Compute the derivative of the temporal metric function `f(rho)` with respect to `rho`.

# ARGUMENTS
- `obj::TolmanVIIdl`: Tolman VII spacetime.
- `rho::Float64`    : dimensionless radius, `0 <= rho <= 1`.

# RETURNS
- `Float64`: the derivative `df/drho`.

# NOTES
For `mu == 0` the constant density expression is used, as in [`ffun`](@ref).
See also: [`ffun`](@ref).
"""
function fprimefun(obj::TolmanVIIdl, rho::Float64)
    if obj.mu == 0.0
        sqrt_h = sqrt(hfun(obj, rho))
        return obj.c * rho * (3sqrt(1 - 2obj.c) - sqrt_h) / sqrt_h
    else
        return 2ffun(obj, rho) * ufun(obj, rho) * rho * wtfun(obj, rho)
    end
end


"""
    _check_mu_nonzero(obj, name)

Throw an `ArgumentError` naming `name` if `obj` is the constant density star.
"""
@inline function _check_mu_nonzero(obj::TolmanVIIdl, name::AbstractString)
    obj.mu == 0.0 && throw(ArgumentError(
        "$name is undefined for the constant density star (mu == 0)"))
    return nothing
end


"""
    _z_from_sqrt_h(obj, rho, sqrt_h)

Evaluate the auxiliary z-radius `z = z1 - log(w(rho)/w(1))/2` from a given `sqrt(h)`.
"""
@inline function _z_from_sqrt_h(obj::TolmanVIIdl, rho::Float64, sqrt_h::Float64)
    # The log argument is `w = sqrt(h) + q*(5/(6mu) - rho^2)`, the conjugate of the
    # log argument `sqrt(h) - q*(5/(6mu) - rho^2)` of the standard form of z(rho), as
    # their product is the constant `1 - 25C/(6mu(5 - 3mu))`. In contrast to the
    # standard form, `w` is strictly positive on `0 <= rho <= 1` for all `C < 4/9`,
    # and does not suffer from cancellation for small `mu` or close to the degenerate
    # parameter line `C = 6mu(5 - 3mu)/25`. The difference `w(rho) - w(1)` is formed
    # explicitly, such that `z - z1` is accurate even for `mu -> 0`. Only the inverse
    # `1/w(1)` is stored, which is free of `1/mu` terms and vanishes like `sqrt(mu)`.
    w_diff = sqrt_h - sqrt(1 - 2obj.c) + obj.q * (1 - rho^2)
    return obj.z1 - 0.5 * log1p(w_diff * obj.inv_w_surface)
end


"""
    zfun(obj, rho)

Compute the auxiliary z-radius `z(rho)` of the Tolman VII spacetime.

It parametrizes the temporal metric function, `f = (1 - 2C)*(sin(z)/sin(z1))^2`.

# ARGUMENTS
- `obj::TolmanVIIdl`: Tolman VII spacetime.
- `rho::Float64`    : dimensionless radius, `0 <= rho <= 1`.

# RETURNS
- `Float64`: the auxiliary z-radius, with `z(1) = z1`.

# THROWS
- `ArgumentError`: if `obj` is the constant density star, `mu == 0`.
"""
function zfun(obj::TolmanVIIdl, rho::Float64)
    _check_mu_nonzero(obj, "zfun")
    return _z_from_sqrt_h(obj, rho, sqrt(hfun(obj, rho)))
end


"""
    wtfun(obj, rho)

Compute the auxiliary function `wt = rho^-1*dz/drho = q/sqrt(h)`.

# ARGUMENTS
- `obj::TolmanVIIdl`: Tolman VII spacetime.
- `rho::Float64`    : dimensionless radius, `0 <= rho <= 1`.

# RETURNS
- `Float64`: the auxiliary function `wt(rho)`.

# THROWS
- `ArgumentError`: if `obj` is the constant density star, `mu == 0`.
"""
function wtfun(obj::TolmanVIIdl, rho::Float64)
    _check_mu_nonzero(obj, "wtfun")
    return obj.q / sqrt(hfun(obj, rho))
end 


"""
    ufun(obj, rho)

Compute the auxiliary function `u = cot(z) = cos(z)/sin(z)`.

# ARGUMENTS
- `obj::TolmanVIIdl`: Tolman VII spacetime.
- `rho::Float64`    : dimensionless radius, `0 <= rho <= 1`.

# RETURNS
- `Float64`: the auxiliary function `u(rho)`.

# THROWS
- `ArgumentError`: if `obj` is the constant density star, `mu == 0`.
"""
function ufun(obj::TolmanVIIdl, rho::Float64)
    _check_mu_nonzero(obj, "ufun")
    return cot(zfun(obj, rho))
end
