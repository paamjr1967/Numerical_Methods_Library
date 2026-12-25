"""bessel_prime

Copyright (c) 2013 Anton Bikineev

Translated from boost/math/special_functions/bessel_prime.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

_function_49 = None
def function_49():
    global _function_49
    if _function_49 is None:
        _function_49 = 'boost::math::cyl_bessel_j_prime<%1%>(%1%,%1%)'
    return _function_49
_function_50 = None
def function_50():
    global _function_50
    if _function_50 is None:
        _function_50 = 'boost::math::cyl_bessel_i_prime<%1%>(%1%,%1%)'
    return _function_50
_function_51 = None
def function_51():
    global _function_51
    if _function_51 is None:
        _function_51 = 'boost::math::sph_bessel_prime<%1%>(%1%,%1%)'
    return _function_51
def cyl_bessel_j_prime_imp(v, x):
    if x < 0.0 and _floor(v) != v:
        return _raise_domain_error(function_49(), 'Got x = %1%, but function requires x >= 0', x)
    if x == 0.0:
        if v == 1.0:
            return 0.5
        if v == -1.0:
            return -0.5
        if _floor(v) == v or v > 1.0:
            return 0.0
        return _raise_domain_error(function_49(), 'Got x = %1%, but function is indeterminate for this order', x)
    if asymptotic_bessel_derivative_large_x_limit(v, x):
        return asymptotic_bessel_j_derivative_large_x_2(v, x)
    if abs(x) < 5.0 or abs(v) > (x * x)/4.0:
        inversed = False
        if _floor(v) == v and v < 0.0:
            v = -v
            if (itrunc(v) & 1) != 0:
                inversed = True
        r = bessel_j_derivative_small_z_series(v, x)
        return -r if inversed else r
    if v == 0.0:
        return -cyl_bessel_j_imp_2(1.0, x)
    return bessel_j_derivative_linear(v, x)
def sph_bessel_j_prime_imp(v, x):
    if x < 0.0:
        return _raise_domain_error(function_51(), 'Got x = %1%, but function requires x >= 0.', x)
    if v == 0:
        return _raise_overflow_error(function_51(), None) if x == 0.0 else -sph_bessel_j_imp(1, x)
    if x == 0.0:
        return _raise_domain_error(function_51(), 'Got x = %1%, but function is indeterminate for this order', x)
    return sph_bessel_j_derivative_linear(v, x)
def cyl_bessel_i_prime_imp(v, x):
    if x < 0.0 and _floor(v) != v:
        return _raise_domain_error(function_50(), 'Got x = %1%, but function requires x >= 0', x)
    if x == 0.0:
        if v == 1.0 or v == -1.0:
            return 0.5
        if _floor(v) == v or v > 1.0:
            return 0.0
        return _raise_domain_error(function_50(), 'Got x = %1%, but function is indeterminate for this order', x)
    if v == 0.0:
        return cyl_bessel_i_imp(1.0, x)
    return bessel_i_derivative_linear(v, x)
def cyl_bessel_k_prime_imp(v, x):
    if x <= 0.0:
        return _raise_domain_error('boost::math::cyl_bessel_k_prime<%1%>(%1%,%1%)', 'Got x = %1%, but function requires x > 0', x)
    if v == 0.0:
        return -cyl_bessel_k_imp_2(1.0, x)
    return bessel_k_derivative_linear_3(v, x)
def cyl_neumann_prime_imp(v, x):
    if x <= 0.0:
        return _raise_domain_error('boost::math::cyl_neumann_prime<%1%>(%1%,%1%)', 'Got x = %1%, but function requires x > 0', x)
    if asymptotic_bessel_derivative_large_x_limit(v, x):
        return asymptotic_bessel_y_derivative_large_x_2(v, x)
    if v > 0.0 and _floor(v) != v:
        eps = 2.220446049250313e-16
        if _log(1.1102230246251565e-16) > v * _log(_div(x * x, v * 4.0)):
            return bessel_y_derivative_small_z_series(v, x)
    if v == 0.0:
        return -cyl_neumann_imp_2(1.0, x)
    return bessel_y_derivative_linear(v, x)
def sph_neumann_prime_imp(v, x):
    if x <= 0.0:
        return _raise_domain_error('boost::math::sph_neumann_prime<%1%>(%1%,%1%)', 'Got x = %1%, but function requires x > 0.', x)
    if v == 0:
        return -sph_neumann_imp(1, x)
    return sph_neumann_derivative_linear(v, x)
def cyl_bessel_j_prime(v, x):
    return checked_narrowing_cast(cyl_bessel_j_prime_imp(v, x), 'boost::math::cyl_bessel_j_prime<%1%,%1%>(%1%,%1%)')
def cyl_bessel_j_prime_2(v, x):
    return cyl_bessel_j_prime(v, x)
def sph_bessel_prime(v, x):
    return checked_narrowing_cast(sph_bessel_j_prime_imp(v, x), 'boost::math::sph_bessel_j_prime<%1%>(%1%,%1%)')
def sph_bessel_prime_2(v, x):
    return sph_bessel_prime(v, x)
def cyl_bessel_i_prime(v, x):
    return checked_narrowing_cast(cyl_bessel_i_prime_imp(v, x), 'boost::math::cyl_bessel_i_prime<%1%>(%1%,%1%)')
def cyl_bessel_i_prime_2(v, x):
    return cyl_bessel_i_prime(v, x)
def cyl_bessel_k_prime(v, x):
    return checked_narrowing_cast(cyl_bessel_k_prime_imp(v, x), 'boost::math::cyl_bessel_k_prime<%1%,%1%>(%1%,%1%)')
def cyl_bessel_k_prime_2(v, x):
    return cyl_bessel_k_prime(v, x)
def cyl_neumann_prime(v, x):
    return checked_narrowing_cast(cyl_neumann_prime_imp(v, x), 'boost::math::cyl_neumann_prime<%1%,%1%>(%1%,%1%)')
def cyl_neumann_prime_2(v, x):
    return cyl_neumann_prime(v, x)
def sph_neumann_prime(v, x):
    return checked_narrowing_cast(sph_neumann_prime_imp(v, x), 'boost::math::sph_neumann_prime<%1%>(%1%,%1%)')
def sph_neumann_prime_2(v, x):
    return sph_neumann_prime(v, x)

# names of other modules; imported last because the modules refer to each other
from ..policies.error_handling import checked_narrowing_cast
from ..special_functions.bessel import cyl_bessel_i_imp, cyl_bessel_j_imp_2, cyl_bessel_k_imp_2, cyl_neumann_imp_2, sph_bessel_j_imp, sph_neumann_imp
from ..special_functions.detail.bessel_derivatives_linear import bessel_i_derivative_linear, bessel_j_derivative_linear, bessel_k_derivative_linear_3, bessel_y_derivative_linear, sph_bessel_j_derivative_linear, sph_neumann_derivative_linear
from ..special_functions.detail.bessel_jy_derivatives_asym import asymptotic_bessel_derivative_large_x_limit, asymptotic_bessel_j_derivative_large_x_2, asymptotic_bessel_y_derivative_large_x_2
from ..special_functions.detail.bessel_jy_derivatives_series import bessel_j_derivative_small_z_series, bessel_y_derivative_small_z_series
from ..special_functions.trunc import itrunc
