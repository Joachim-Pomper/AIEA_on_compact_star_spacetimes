"""
Trace anomaly coefficients from the free-field content of the underlying QFT.

Following Duff (1977), Nucl. Phys. B125, 334, the renormalized trace of a set of free massless conformally coupled fields is

    <T> = c * F - a * E + (box R term),

with `F = C_{abcd}C^{abcd}` the squared Weyl tensor and `E` the Euler density,

    c = (N_s + 6 N_f + 12 N_v) / (120 (4pi)^2),
    a = (N_s + 11 N_f + 62 N_v) / (360 (4pi)^2).

Here `N_s` counts real conformally coupled scalars, `N_f` Dirac fermions
(a Weyl or Majorana fermion counts as 1/2) and `N_v` Maxwell fields.

In the notation of the paper, `<T> = b_E (E - 2/3 Box R) - b_E*alpha*F + ...`, hence

    b_E   = -a,
    b_F   = -alpha*b_E = c,
    alpha = -b_F / b_E = c / a.

Units are hbar = c = 1.
"""
function anomaly_coefficients(; n_scalars::Real=0, n_dirac::Real=0, n_vectors::Real=0)
    (n_scalars >= 0 && n_dirac >= 0 && n_vectors >= 0) ||
        throw(ArgumentError("field multiplicities must be non-negative"))
    n_scalars + n_dirac + n_vectors > 0 ||
        throw(ArgumentError("at least one field is required to define the anomaly"))

    norm = (4pi)^2
    c_weyl = (n_scalars + 6n_dirac + 12n_vectors) / (120norm)
    a_euler = (n_scalars + 11n_dirac + 62n_vectors) / (360norm)

    b_e = -a_euler
    b_f = c_weyl
    alpha = -b_f / b_e
    return (; b_e, b_f, alpha)
end
