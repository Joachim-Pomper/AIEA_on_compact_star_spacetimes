

# -------------------------------------------------------------------------- #
# Analytic solution in Schwarzschild exterior 
# -------------------------------------------------------------------------- #

"""Dilogarithm `Li₂(x)` for the real Schwarzschild exterior domain of inverse radius `0 ≤ x ≤ 1`."""
function _dilog01(x::T) where {T<:AbstractFloat}
    isfinite(x) || throw(DomainError(x, "dilogarithm requires a finite argument"))
    zero(T) <= x <= one(T) ||
        throw(DomainError(x, "dilogarithm argument must be in [0, 1]"))
    x == zero(T) && return zero(T)
    x == one(T)  && return T(pi)^2 / T(6)

    if x > T(0.5)
        return T(pi)^2 / T(6) - log(x) * log1p(-x) - _dilog01(one(T) - x)
    end

    term = x
    result = x
    for k in 2:10_000
        term *= x
        increment = term / (k * k)
        updated = result + increment
        updated == result && return result
        result = updated
    end
    error("dilogarithm series failed to converge after 9999 iterations")
end

_dilog01(x::Real) = _dilog01(float(x))

"""Auxiliary function F entering the analytic conformalon solutions."""
function big_f_aux(r, r_s)
    x = r / r_s
    return _dilog01(inv(x)) - x * (x + 2) / 2 * log(x) +
           (x * x + 2x - 3) / 2 * log(x - 1)
end


"""Homogeneous conformalon solution `phi_ss_h` in a Schwarzschild background."""
phi_ss_h(r, r_s) = log1p(-r_s / r)

"""Radial derivative of `phi_ss_h`."""
dphi_ss_h(r, r_s) = r_s / (r * (r - r_s))

"""Second radial derivative of `phi_ss_h`."""
ddphi_ss_h(r, r_s) = -r_s * (2r - r_s) / (r^2 * (r - r_s)^2)

"""Third radial derivative of `phi_ss_h`."""
dddphi_ss_h(r, r_s) =
    2r_s * (3r^2 - 3r * r_s + r_s^2) / (r^3 * (r - r_s)^3)


"""Homogeneous conformalon solution `phi_ss_inf` in a Schwarzschild background."""
function phi_ss_inf(r, r_s)
    x = r / r_s
    return (x + 1)^2 / 2 + log(x)
end

"""Radial derivative of `phi_ss_inf`."""
function dphi_ss_inf(r, r_s)
    x = r / r_s
    return (x + 1 + inv(x)) / r_s
end

"""Second radial derivative of `phi_ss_inf`."""
function ddphi_ss_inf(r, r_s)
    x = r / r_s
    return (1 - inv(x)^2) / r_s^2
end

"""Third radial derivative of `phi_ss_inf`."""
function dddphi_ss_inf(r, r_s)
    x = r / r_s
    return 2 / (r_s^3 * x^3)
end


"""Homogeneous conformalon solution `phi_ss_q` in a Schwarzschild background."""
function phi_ss_q(r, r_s)
    h = phi_ss_h(r, r_s)
    return 2h / 3 - phi_ss_inf(r, r_s) * h / 3 - r / (3r_s) +
           2big_f_aux(r, r_s) / 3
end

"""Radial derivative of `phi_ss_q`."""
function dphi_ss_q(r, r_s)
    x = r / r_s
    return ((x + 1 + inv(x)) * log1p(-inv(x)) -
            log(x) / (x * (x - 1))) / (3r_s) - (3 + x) / (6r)
end

"""Second radial derivative of `phi_ss_q`."""
function ddphi_ss_q(r, r_s)
    x = r / r_s
    denominator = x * (x - 1)
    log_h = log1p(-inv(x))
    a = x + 1 + inv(x)
    da = 1 - inv(x)^2
    db = (x - 1 - (2x - 1) * log(x)) / denominator^2
    return (da * log_h + a / denominator - db) / (3r_s^2) +
           1 / (2r_s^2 * x^2)
end

"""Third radial derivative of `phi_ss_q`."""
function dddphi_ss_q(r, r_s)
    x = r / r_s
    denominator = x * (x - 1)
    log_h = log1p(-inv(x))
    a = x + 1 + inv(x)
    da = 1 - inv(x)^2
    dda = 2 / x^3
    ddlog_h = -(2x - 1) / denominator^2
    numerator = x - 1 - (2x - 1) * log(x)
    dnumerator = -1 - 2log(x) + inv(x)
    ddb = (dnumerator * denominator - 2numerator * (2x - 1)) / denominator^3
    return (dda * log_h + 2da / denominator + a * ddlog_h - ddb) /
           (3r_s^3) - 1 / (r_s^3 * x^3)
end

"""Inhomogeneous conformalon solution `phi_ss_I` in a Schwarzschild background."""
function phi_ss_i(r, r_s)
    x = r / r_s
    return -log(x) - x / 3 - 2big_f_aux(r, r_s) / 3
end

"""Radial derivative of `phi_ss_I`."""
function dphi_ss_i(r, r_s)
    x = r / r_s
    return -2 * (x + 1 + inv(x)) * log1p(-inv(x)) / (3r_s) -
           (3 + 2x) / (3r)
end

"""Second radial derivative of `phi_ss_i`."""
function ddphi_ss_i(r, r_s)
    x = r / r_s
    denominator = x * (x - 1)
    log_h = log1p(-inv(x))
    a = x + 1 + inv(x)
    da = 1 - inv(x)^2
    return -2 * (da * log_h + a / denominator) / (3r_s^2) +
           1 / (r_s^2 * x^2)
end

"""Third radial derivative of `phi_ss_i`."""
function dddphi_ss_i(r, r_s)
    x = r / r_s
    denominator = x * (x - 1)
    log_h = log1p(-inv(x))
    a = x + 1 + inv(x)
    da = 1 - inv(x)^2
    dda = 2 / x^3
    ddlog_h = -(2x - 1) / denominator^2
    return -2 * (dda * log_h + 2da / denominator + a * ddlog_h) /
           (3r_s^3) - 2 / (r_s^3 * x^3)
end

# -------------------------------------------------------------------------- #
# General solution on the schwarzschild exterior
# -------------------------------------------------------------------------- #

"""Matrix of homogeneous Schwarzschild solutions and their first three derivatives."""
function phi_hom_mat(r, rs)
    return [
        phi_ss_inf(r, rs)    phi_ss_q(r, rs)    phi_ss_h(r, rs)    one(r);
        dphi_ss_inf(r, rs)   dphi_ss_q(r, rs)   dphi_ss_h(r, rs)   zero(r);
        ddphi_ss_inf(r, rs)  ddphi_ss_q(r, rs)  ddphi_ss_h(r, rs)  zero(r);
        dddphi_ss_inf(r, rs) dddphi_ss_q(r, rs) dddphi_ss_h(r, rs) zero(r)
    ]
end

"""Column vector containing the inhomogeneous solution and its first three derivatives."""
function phi_inhom_vec(r, rs)
    return [
        phi_ss_i(r, rs)
        dphi_ss_i(r, rs)
        ddphi_ss_i(r, rs)
        dddphi_ss_i(r, rs)
    ]
end

"""General homogeneous solution for the conformalon in a Schwarzschild background"""
function phi_ss_hom(r, rs, phi_vec)
    return phi_hom_mat(r, rs) * vec(phi_vec)
end

"""General solution for the conformalon in a Schwarzschild background"""
function phi_ss_general(r, rs, phi_vec, alpha_qcd)
    return phi_ss_hom(r, rs, phi_vec) + 
           (1 - alpha_qcd) * phi_inhom_vec(r, rs)
end

# -------------------------------------------------------------------------- #
# Matching conditions across the boundary
# -------------------------------------------------------------------------- #

"""Implement the matching condition for the second derivative of the conformalon"""
function _discon_ddphi(dphi_boundary, cr, h_boundary, e_inside)
    return (2*cr + dphi_boundary) / (2*h_boundary) * (-e_inside)
end

"""Implement the matching condition for the second derivative of the conformalon"""
function _discon_dddphi(dphi_boundary, ddphi_inside, cr, h_boundary, e_inside, eprime_inside)

    # Matching the last one is a bit tricky, as we need [epsilon*ddphi]
    discon_e_ddphi = -e_inside*ddphi_inside 

    result = _discon_ddphi(dphi_boundary, cr, h_boundary, eprime_inside)
    result += 3*discon_e_ddphi/(2*h_boundary)
    result += e_inside*(3*h_boundary + 1)*cr/(2*h_boundary^2)
    result += e_inside*(9 - 11*h_boundary)/(12*h_boundary^2)*dphi_boundary

    return result
end

"""Given `phi`, `phi'`, `phi''`, `phi'''` on the inside, retrieve the values on the 
outside of the stars boundary""" 
function match_inside_2_outside(phi_vec, cr, h_boundary, e_inside, eprime_inside)
    phi_o, dphi_o, ddphi_i, dddphi_i = phi_vec
    ddphi_o  = ddphi_i +_discon_ddphi(dphi_o, cr, h_boundary, e_inside)
    dddphi_o = dddphi_i + _discon_dddphi(dphi_o, ddphi_i, cr, h_boundary, e_inside, eprime_inside)

    return vec([phi_o, dphi_o, ddphi_o, dddphi_o])
end

"""Given `phi`, `phi'`, `phi''`, `phi'''` on the outside, retrieve the values on the 
inside of the stars boundary"""
function match_outside_2_inside(phi_vec, cr, h_boundary, e_inside, eprime_inside)
    phi_i, dphi_i, ddphi_o, dddphi_o = phi_vec
    ddphi_i  = ddphi_o - _discon_ddphi(dphi_i, cr, h_boundary, e_inside)
    dddphi_i = dddphi_o - _discon_dddphi(dphi_i, ddphi_i, cr, h_boundary, e_inside, eprime_inside)

    return vec([phi_i, dphi_i, ddphi_i, dddphi_i])
end

# -------------------------------------------------------------------------- #
# Initial conditions at boundary
# -------------------------------------------------------------------------- #

# Matrix that incorporates the derivative of chi(r) = r*phi(r)
const der_mat = [
    1 0 0 0;
    1 1 0 0;
    0 2 1 0;
    0 0 3 1
 ]

"""Provides the initial values for the auxiliary equation at the boundary of the star, 
by choosing a solution of the conformalon in schwarzschild and matching it across the 
boundary of the star, to provide the auxiliary fields value just inside the star.
"""
function aux_initial_at_boundary(phi_coeff_vec, rs, cr, alpha_qft, h_boundary, e_inside, eprime_inside)

    phi_vec_out = phi_ss_general(1, rs, phi_coeff_vec, alpha_qft)
    phi_vec_in = match_outside_2_inside(phi_vec_out, cr, h_boundary, e_inside, eprime_inside)

    return der_mat*phi_vec_in
end

"""Provides the values of the auxiliary field at the core by specifying the expansion 
coefficients of the conformalon around r=0.   
"""
function aux_initial_at_core(phi_coeff_vec)
    return phi_coeff_vec[1], phi_coeff_vec[2], 2*phi_coeff_vec[3], 6*phi_coeff_vec[4]
end

# -------------------------------------------------------------------------- #
# Coefficient extraction 
# -------------------------------------------------------------------------- #

"""inverse function to phi_ss_general. 

Given all derivatives of the general conformalon solution at a fixed point r, this
functions determines the coefficients of this solution.
"""
function decompose_schwarzschild_coeffs(phi_vec, r, rs, alpha_qcd)
    r > rs || throw(ArgumentError("r must be greater than rs: r=$(r), rs=$(rs)"))
    
    inv_m = inv(phi_hom_mat(r,rs))
    inhom_vec = phi_inhom_vec(r, rs)
    return inv_m*vec(phi_vec - (1-alpha_qcd)*inhom_vec)
end

"""inverse function to aux_initial_at_core

Given the value of chi at r=0, returns the respective coefficients of phi for the 
expansion around r=0"""
function extract_coeffs_at_core(chi_vec_at0)
    return chi_vec_at0[1], chi_vec_at0[2], chi_vec_at0[3]/2, chi_vec_at0[4]/6
end