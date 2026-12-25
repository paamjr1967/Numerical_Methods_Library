"""bessel

Copyright (c) 2007, 2013 John Maddock
Copyright Christopher Kormanyos 2013.

Translated from boost/math/special_functions/bessel.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isfinite, _isinf

class sph_bessel_j_small_z_series_term():
    def __init__(self, v_, x):
        self.N = 0
        self.v = v_
        self.mult = 0.0
        self.term = 0.0
        self.mult = x/2.0
        if self.v + 3 > 170:
            self.term = float(self.v) * _log(self.mult) - lgamma_4(float(self.v + 1) + 0.5)
            self.term = _exp(self.term)
        else:
            self.term = _div(_pow(self.mult, float(self.v)), tgamma_5(float(self.v + 1) + 0.5))
        self.mult *= -self.mult
    def __call__(self):
        r = self.term
        self.N += 1
        self.term *= _div(self.mult, float(self.N) * (_f32(float(self.N + self.v)) + 0.5))
        return r
def sph_bessel_j_small_z_series(v, x):
    s = sph_bessel_j_small_z_series_term(v, x)
    max_iter = [1000000]
    result = sum_series_30(s, 2.220446049250313e-16, (max_iter, 0))
    check_series_iterations('boost::math::sph_bessel_j_small_z_series<%1%>(%1%,%1%)', max_iter[0])
    return result * _sqrt(0.7853981633974483)
def cyl_bessel_j_imp_final(v, x):
    result_J = [0.0]
    y = [0.0]
    bessel_jy(v, x, (result_J, 0), (y, 0), 1)
    return result_J[0]
def cyl_bessel_j_imp(v, x):
    if x < 0.0:
        if _floor(v) == v:
            r = cyl_bessel_j_imp_final(v, -x)
            if (iround(v) & 1) != 0:
                r = -r
            return r
        function = 'boost::math::bessel_j<%1%>(%1%,%1%)'
        return _raise_domain_error(function, 'Got x = %1%, but we need x >= 0', x)
    return cyl_bessel_j_imp_final(v, x)
def cyl_bessel_j_imp_2(v, x):
    ival = iconv(v)
    if 0.0 == v - float(ival):
        return bessel_jn(ival, x)
    return cyl_bessel_j_imp(v, x)
def cyl_bessel_j_imp_3(v, x):
    return bessel_jn(v, x)
def sph_bessel_j_imp(n, x):
    if x < 0.0:
        return _raise_domain_error('boost::math::sph_bessel_j<%1%>(%1%,%1%)', 'Got x = %1%, but function requires x > 0.', x)
    if n == 0:
        return 0.0 if _isinf(x) else sinc_pi_2(x)
    if x == 0.0:
        return 0.0
    if x < 1.0:
        return sph_bessel_j_small_z_series(n, x)
    return _sqrt(_div(3.141592653589793, 2.0 * x)) * cyl_bessel_j_imp(float(n) + 0.5, x)
def cyl_bessel_i_imp_final(v, x):
    function = 'boost::math::cyl_bessel_i<%1%>(%1%,%1%)'
    if x == 0.0:
        if v < 0.0:
            return 0.0 if _floor(v) == v else _raise_overflow_error(function, None)
        return 1.0 if v == 0.0 else 0.0
    if v == 0.5:
        if x >= log_max_value():
            e = _exp(x/2.0)
            return e * _div(e, _sqrt(2.0 * x * 3.141592653589793))
        return _sqrt(_div(2.0, x * 3.141592653589793)) * _sinh(x)
    if v == 0.0:
        return bessel_i0(x)
    if v == 1.0:
        return bessel_i1(x)
    if v > 0.0 and _div(x, v) < 0.25:
        return bessel_i_small_z_series(v, x)
    result_I = [0.0]
    result_K = [0.0]
    bessel_ik(v, x, (result_I, 0), (result_K, 0), 1)
    return result_I[0]
def cyl_bessel_i_imp(v, x):
    function = 'boost::math::cyl_bessel_i<%1%>(%1%,%1%)'
    if x < 0.0:
        if _floor(v) == v:
            r = cyl_bessel_i_imp_final(v, -x)
            if (iround(v) & 1) != 0:
                r = -r
            return r
        return _raise_domain_error(function, 'Got x = %1%, but we need x >= 0', x)
    return cyl_bessel_i_imp_final(v, x)
def cyl_bessel_k_imp(v, x):
    function = 'boost::math::cyl_bessel_k<%1%>(%1%,%1%)'
    if x < 0.0:
        return _raise_domain_error(function, 'Got x = %1%, but we need x > 0', x)
    if x == 0.0:
        return _raise_overflow_error(function, None) if v == 0.0 else _raise_domain_error(function, 'Got x = %1%, but we need x > 0', x)
    result_I = [0.0]
    result_K = [0.0]
    bessel_ik(v, x, (result_I, 0), (result_K, 0), 2)
    return result_K[0]
def cyl_bessel_k_imp_2(v, x):
    if _floor(v) == v:
        return bessel_kn(itrunc_3(v), x)
    return cyl_bessel_k_imp(v, x)
def cyl_bessel_k_imp_3(v, x):
    return bessel_kn(v, x)
def cyl_neumann_imp(v, x):
    function = 'boost::math::cyl_neumann<%1%>(%1%,%1%)'
    if x <= 0.0:
        return -_raise_overflow_error(function, None) if v == 0.0 and x == 0.0 else _raise_domain_error(function, 'Got x = %1%, but result is complex for x <= 0', x)
    result_J = [0.0]
    y = [0.0]
    bessel_jy(v, x, (result_J, 0), (y, 0), 2)
    if not _isfinite(y[0]):
        return -_raise_overflow_error(function, None)
    return y[0]
def cyl_neumann_imp_2(v, x):
    if _floor(v) == v:
        r = bessel_yn(itrunc(v), x)
        return r
    r2 = cyl_neumann_imp(v, x)
    return r2
def cyl_neumann_imp_3(v, x):
    return bessel_yn(v, x)
def sph_neumann_imp(v, x):
    function = 'boost::math::sph_neumann<%1%>(%1%,%1%)'
    if x < 0.0:
        return _raise_domain_error(function, 'Got x = %1%, but function requires x > 0.', x)
    if x < 4.450147717014403e-308:
        return -_raise_overflow_error(function, None)
    result = cyl_neumann_imp(float(v) + 0.5, x)
    tx = _sqrt(_div(3.141592653589793, 2.0 * x))
    if tx > 1.0 and _div(1.7976931348623157e+308, tx) < abs(result):
        return -_raise_overflow_error(function, None)
    return result * tx
def cyl_bessel_j_zero_imp(v, m):
    function = 'boost::math::cyl_bessel_j_zero<%1%>(%1%, int)'
    half_epsilon = 1.1102230246251565e-16
    if not _isfinite(v):
        return _raise_domain_error(function, 'Order argument is %1%, but must be finite >= 0 !', v)
    if m < 0:
        return _raise_domain_error(function, "Requested the %1%'th zero, but the rank must be positive !", float(m))
    order_is_negative = v < 0.0
    vv = v if not order_is_negative else -v
    order_is_zero = vv < 1.1102230246251565e-16
    order_is_integer = vv - _floor(vv) < 1.1102230246251565e-16
    if m == 0:
        if order_is_zero:
            return _raise_domain_error(function, "Requested the %1%'th zero of J0, but the rank must be > 0 !", float(m))
        if order_is_negative and not order_is_integer:
            return _raise_domain_error(function, "Requested the %1%'th zero of Jv for negative, non-integer order, but the rank must be > 0 !", float(m))
        return 0.0
    guess_root = initial_guess_3(vv if order_is_integer else v, m)
    number_of_iterations = [200]
    delta_lo = 0.2 if guess_root > 0.20000000298023224 else guess_root/2.0
    jvm = newton_raphson_iterate_7(function_object_jv_and_jv_prime(vv if order_is_integer else v, order_is_zero), guess_root, guess_root - delta_lo, guess_root + 0.20000000298023224, 53, (number_of_iterations, 0))
    if number_of_iterations[0] >= 200:
        return _raise_evaluation_error(function, 'Unable to locate root in a reasonable time: Current best guess is %1%', jvm)
    return jvm
def cyl_neumann_zero_imp(v, m):
    function = 'boost::math::cyl_neumann_zero<%1%>(%1%, int)'
    if not _isfinite(v):
        return _raise_domain_error(function, 'Order argument is %1%, but must be finite >= 0 !', v)
    if m < 0:
        return _raise_domain_error(function, "Requested the %1%'th zero, but the rank must be positive !", float(m))
    half_epsilon = 1.1102230246251565e-16
    order_is_negative = v < 0.0
    vv = v if not order_is_negative else -v
    order_is_integer = vv - _floor(vv) < 1.1102230246251565e-16
    if order_is_negative and order_is_integer:
        return cyl_neumann_zero_imp(vv, m)
    delta_half_integer = vv - (_floor(vv) + 0.5)
    order_is_negative_half_integer = order_is_negative and (delta_half_integer > -1.1102230246251565e-16 and delta_half_integer < 1.1102230246251565e-16)
    if m == 0 and not order_is_negative_half_integer:
        return _raise_domain_error(function, "Requested the %1%'th zero of Yv for negative, non-half-integer order, but the rank must be > 0 !", float(m))
    if order_is_negative_half_integer:
        return cyl_bessel_j_zero_imp(vv, m)
    guess_root = initial_guess_4(v, m)
    number_of_iterations = [200]
    delta_lo = 0.2 if guess_root > 0.20000000298023224 else guess_root/2.0
    yvm = newton_raphson_iterate_8(function_object_yv_and_yv_prime(v), guess_root, guess_root - delta_lo, guess_root + 0.20000000298023224, 53, (number_of_iterations, 0))
    if number_of_iterations[0] >= 200:
        return _raise_evaluation_error(function, 'Unable to locate root in a reasonable time: Current best guess is %1%', yvm)
    return yvm
def cyl_bessel_j(v, x):
    return checked_narrowing_cast(cyl_bessel_j_imp_2(v, x), 'boost::math::cyl_bessel_j<%1%>(%1%,%1%)')
def cyl_bessel_j_2(v, x):
    return checked_narrowing_cast(cyl_bessel_j_imp_3(v, x), 'boost::math::cyl_bessel_j<%1%>(%1%,%1%)')
def cyl_bessel_j_3(v, x):
    return cyl_bessel_j(v, x)
def sph_bessel(v, x):
    return checked_narrowing_cast(sph_bessel_j_imp(v, x), 'boost::math::sph_bessel<%1%>(%1%,%1%)')
def sph_bessel_2(v, x):
    return sph_bessel(v, x)
def cyl_bessel_i(v, x):
    return checked_narrowing_cast(cyl_bessel_i_imp(v, x), 'boost::math::cyl_bessel_i<%1%>(%1%,%1%)')
def cyl_bessel_i_2(v, x):
    return checked_narrowing_cast(cyl_bessel_i_imp(float(v), x), 'boost::math::cyl_bessel_i<%1%>(%1%,%1%)')
def cyl_bessel_i_3(v, x):
    return cyl_bessel_i(v, x)
def cyl_bessel_k(v, x):
    return checked_narrowing_cast(cyl_bessel_k_imp_2(v, x), 'boost::math::cyl_bessel_k<%1%>(%1%,%1%)')
def cyl_bessel_k_2(v, x):
    return cyl_bessel_k(v, x)
def cyl_neumann(v, x):
    return checked_narrowing_cast(cyl_neumann_imp_2(v, x), 'boost::math::cyl_neumann<%1%>(%1%,%1%)')
def cyl_neumann_2(v, x):
    return checked_narrowing_cast(cyl_neumann_imp_3(v, x), 'boost::math::cyl_neumann<%1%>(%1%,%1%)')
def cyl_neumann_3(v, x):
    return cyl_neumann(v, x)
def sph_neumann(v, x):
    return checked_narrowing_cast(sph_neumann_imp(v, x), 'boost::math::sph_neumann<%1%>(%1%,%1%)')
def sph_neumann_2(v, x):
    return sph_neumann(v, x)
def cyl_bessel_j_zero(v, m):
    return checked_narrowing_cast(cyl_bessel_j_zero_imp(v, m), 'boost::math::cyl_bessel_j_zero<%1%>(%1%,%1%)')
def cyl_bessel_j_zero_2(v, m):
    return cyl_bessel_j_zero(v, m)
def cyl_bessel_j_zero_3(v, start_index, number_of_zeros, out_it):
    for i in range(_s32(number_of_zeros)):
        out_it[0][out_it[1]] = cyl_bessel_j_zero(v, start_index + i)
        out_it = (out_it[0], out_it[1] + 1)
    return out_it
def cyl_bessel_j_zero_4(v, start_index, number_of_zeros, out_it):
    return cyl_bessel_j_zero_3(v, start_index, number_of_zeros, out_it)
def cyl_neumann_zero(v, m):
    return checked_narrowing_cast(cyl_neumann_zero_imp(v, m), 'boost::math::cyl_neumann_zero<%1%>(%1%,%1%)')
def cyl_neumann_zero_2(v, m):
    return cyl_neumann_zero(v, m)
def cyl_neumann_zero_3(v, start_index, number_of_zeros, out_it):
    for i in range(_s32(number_of_zeros)):
        out_it[0][out_it[1]] = cyl_neumann_zero(v, start_index + i)
        out_it = (out_it[0], out_it[1] + 1)
    return out_it
def cyl_neumann_zero_4(v, start_index, number_of_zeros, out_it):
    return cyl_neumann_zero_3(v, start_index, number_of_zeros, out_it)

# names of other modules; imported last because the modules refer to each other
from ..policies.error_handling import check_series_iterations, checked_narrowing_cast
from ..special_functions.detail.bessel_i0 import bessel_i0
from ..special_functions.detail.bessel_i1 import bessel_i1
from ..special_functions.detail.bessel_ik import bessel_i_small_z_series, bessel_ik
from ..special_functions.detail.bessel_jn import bessel_jn
from ..special_functions.detail.bessel_jy import bessel_jy
from ..special_functions.detail.bessel_jy_zero import function_object_jv_and_jv_prime, function_object_yv_and_yv_prime, initial_guess_3, initial_guess_4
from ..special_functions.detail.bessel_kn import bessel_kn
from ..special_functions.detail.bessel_yn import bessel_yn
from ..special_functions.detail.iconv import iconv
from ..special_functions.gamma import lgamma_4, tgamma_5
from ..special_functions.round import iround
from ..special_functions.sinc import sinc_pi_2
from ..special_functions.trunc import itrunc, itrunc_3
from ..tools.precision import log_max_value
from ..tools.roots import newton_raphson_iterate_7, newton_raphson_iterate_8
from ..tools.series import sum_series_30
