def q_tvii(c, mu):
    r"""Auxiliary Tolman VII quantity ``q``."""
    return sqrt(6*mu*c/(5 - 3*mu))


def z_surface_tvii(c, mu, q):
    r"""Surface value ``z(1)`` fixed by ``cot(z(1))``."""
    return arctan(q*sqrt(1 - 2*c)/c)


def z_tvii(xi, c, mu, q, z_1):
    r"""Auxiliary Tolman VII variable ``z(xi)``."""
    
    h_xi = h_tvii(xi, c, mu)
    numerator = sqrt(h_xi) + q*(xi^2 - 5/(6*mu))
    denominator = sqrt(1 - 2*c) + q*(1 - 5/(6*mu))

    return z_1 + log(numerator/denominator)/2


def energy_density_tvii(xi, c, mu):
    r"""
    Dimensionless Tolman VII energy density.

    This returns ``kappa*R^2*epsilon(xi)``.  The dimensional density is obtained
    by dividing by ``kappa*R^2``.
    """
    return 30*c*(1 - mu*xi^2)/(5 - 3*mu)


def pressure_tvii(xi, c, mu, q, z_1):
    r"""
    Dimensionless Tolman VII pressure.

    This returns ``kappa*R^2*p(xi)``.  The dimensional pressure is obtained by
    dividing by ``kappa*R^2``.
    """
    h_xi = h_tvii(xi, c, mu)
    z_xi = z_tvii(xi, c, mu, q, z_1)

    return 2*(q*sqrt(h_xi)/tan(z_xi) - c*(5 - 3*mu*xi^2)/(5 - 3*mu))


def h_tvii(xi, c, mu):
    r"""Tolman VII radial metric coefficient ``h(xi)``."""
    return 1 - 2*c*xi^2*(5 - 3*mu*xi^2)/(5 - 3*mu)


def f_tvii(xi, c, mu , q, z_1):
    r"""Tolman VII temporal metric coefficient ``f(xi)``."""
    z_xi = z_tvii(xi, c, mu, q, z_1)

    return (1 - 2*c)*sin(z_xi)^2/sin(z_1)^2


def fh_schwarzschild(xi, c):
    r"""Exterior Schwarzschild radial metric coefficient ``h(xi)``."""
    return 1 - 2*c/xi


def curvature_abcd(f_expr, h_expr, x):
    r"""
    Dimensionless Riemann components A, B, C, D from eqs. (A11)-(A12).

    The derivatives are taken with respect to the dimensionless radial
    coordinate ``x``. The returned values are the corresponding ``R^2``-scaled
    curvature components.
    """
    df_expr = diff(f_expr, x)
    dh_expr = diff(h_expr, x)

    A_expr = -sqrt(h_expr/f_expr)*diff(sqrt(h_expr/f_expr)*df_expr, x)/2
    B_expr = -h_expr*df_expr/(2*x*f_expr)
    C_expr = -dh_expr/(2*x)
    D_expr = (1 - h_expr)/x^2

    return (
        A_expr,
        B_expr,
        C_expr,
        D_expr,
    )
