"""bessel_derivatives_linear

Copyright (c) 2013 Anton Bikineev

Translated from boost/math/special_functions/detail/bessel_derivatives_linear.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *

def bessel_j_derivative_linear(v, x):
    return (cyl_bessel_j_imp_2(v - 1.0, x) - cyl_bessel_j_imp_2(v + 1.0, x))/2.0
def sph_bessel_j_derivative_linear(v, x):
    return _div(float(v), x) * sph_bessel_j_imp(v, x) - sph_bessel_j_imp(v + 1, x)
def bessel_i_derivative_linear(v, x):
    result = cyl_bessel_i_imp(v - 1.0, x)
    if result >= 1.7976931348623157e+308:
        return result
    result2 = cyl_bessel_i_imp(v + 1.0, x)
    return result/2.0 + result2/2.0
def bessel_k_derivative_linear(v, x):
    result = cyl_bessel_k_imp(v - 1.0, x)
    if result >= 1.7976931348623157e+308:
        return -result
    result2 = cyl_bessel_k_imp(v + 1.0, x)
    if result2 >= 1.7976931348623157e+308 + result:
        return -_raise_overflow_error('cyl_bessel_k_prime<%1>', None)
    result = result/-2.0
    result2 = result2/-2.0
    return result + result2
def bessel_k_derivative_linear_2(v, x):
    result = cyl_bessel_k_imp_3(itrunc_3(v - 1.0), x)
    if result >= 1.7976931348623157e+308:
        return -result
    result2 = cyl_bessel_k_imp_3(itrunc_3(v + 1.0), x)
    if result2 >= 1.7976931348623157e+308 + result:
        return -_raise_overflow_error('cyl_bessel_k_prime<%1>', None)
    result = result/-2.0
    result2 = result2/-2.0
    return result + result2
def bessel_k_derivative_linear_3(v, x):
    if _floor(v) == v:
        return bessel_k_derivative_linear_2(v, x)
    return bessel_k_derivative_linear(v, x)
def bessel_y_derivative_linear(v, x):
    return (cyl_neumann_imp_2(v - 1.0, x) - cyl_neumann_imp_2(v + 1.0, x))/2.0
def sph_neumann_derivative_linear(v, x):
    return _div(float(v), x) * sph_neumann_imp(v, x) - sph_neumann_imp(v + 1, x)

# names of other modules; imported last because the modules refer to each other
from ...special_functions.bessel import cyl_bessel_i_imp, cyl_bessel_j_imp_2, cyl_bessel_k_imp, cyl_bessel_k_imp_3, cyl_neumann_imp_2, sph_bessel_j_imp, sph_neumann_imp
from ...special_functions.trunc import itrunc_3
