"""airy

Copyright John Maddock 2012.
Copyright Matt Borland 2024.

Translated from boost/math/special_functions/airy.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def airy_ai_zero_value():
    return 0.3550280538878172
def airy_bi_zero_value():
    return 0.6149266274460007
def airy_ai_prime_zero_value():
    return 0.2588194037928068
def airy_bi_prime_zero_value():
    return 0.4482883573538264
class airy_maclaurin_series():
    def __init__(self, first, x, a_, b_):
        self.term = first
        self.x3 = x * x * x
        self.a = a_
        self.b = b_
        self.k = 0
    def __call__(self):
        result = self.term
        self.k += 1
        self.term *= _div(self.x3, float(3 * self.k + self.a) * float(3 * self.k + self.b))
        return result
def airy_maclaurin_sum(first, x, a, b):
    series = airy_maclaurin_series(first, x, a, b)
    max_iter = [1000000]
    result = sum_series_33(series, 2.220446049250313e-16, (max_iter, 0))
    check_series_iterations('boost::math::airy<%1%>(%1%)', max_iter[0])
    return result
def airy_f(x):
    return airy_maclaurin_sum(1.0, x, -1, 0)
def airy_g(x):
    return airy_maclaurin_sum(x, x, 0, 1)
def airy_f_prime(x):
    return airy_maclaurin_sum((x * x)/2.0, x, 0, 2)
def airy_g_prime(x):
    return airy_maclaurin_sum(1.0, x, -2, 0)
def airy_ai_imp(x):
    if x > -3.0 and x < 0.5:
        return airy_ai_zero_value() * airy_f(x) - airy_ai_prime_zero_value() * airy_g(x)
    if x < 0.0:
        p = (-x * _sqrt(-x) * 2.0)/3.0
        v = 0.3333333333333333
        j1 = cyl_bessel_j(v, p)
        j2 = cyl_bessel_j(-v, p)
        ai = (_sqrt(-x) * (j1 + j2))/3.0
        return ai
    p2 = (2.0 * x * _sqrt(x))/3.0
    v2 = 0.3333333333333333
    ai2 = (cyl_bessel_k(v2, p2) * _sqrt(x/3.0))/3.141592653589793
    return ai2
def airy_bi_imp(x):
    if x > -3.0 and x < 8.0:
        return airy_bi_zero_value() * airy_f(x) + airy_bi_prime_zero_value() * airy_g(x)
    if x < 0.0:
        p = (-x * _sqrt(-x) * 2.0)/3.0
        v = 0.3333333333333333
        j1 = cyl_bessel_j(v, p)
        j2 = cyl_bessel_j(-v, p)
        bi = _sqrt((-x)/3.0) * (j2 - j1)
        return bi
    p2 = (2.0 * x * _sqrt(x))/3.0
    v2 = 0.3333333333333333
    j1_2 = cyl_bessel_i(-v2, p2)
    j2_2 = cyl_bessel_i(v2, p2)
    bi2 = _sqrt(x/3.0) * (j1_2 + j2_2)
    return bi2
def airy_ai_prime_imp(x):
    if x > -3.0 and x < 0.5:
        return airy_ai_zero_value() * airy_f_prime(x) - airy_ai_prime_zero_value() * airy_g_prime(x)
    if x < 0.0:
        p = (-x * _sqrt(-x) * 2.0)/3.0
        v = 0.6666666666666666
        j1 = cyl_bessel_j(v, p)
        j2 = cyl_bessel_j(-v, p)
        aip = (-x * (j1 - j2))/3.0
        return aip
    p2 = (2.0 * x * _sqrt(x))/3.0
    v2 = 0.6666666666666666
    aip2 = (-cyl_bessel_k(v2, p2) * x)/5.441398092702653
    return aip2
def airy_bi_prime_imp(x):
    if x > -3.0 and x < 8.0:
        return airy_bi_zero_value() * airy_f_prime(x) + airy_bi_prime_zero_value() * airy_g_prime(x)
    if x < 0.0:
        p = (-x * _sqrt(-x) * 2.0)/3.0
        v = 0.6666666666666666
        j1 = cyl_bessel_j(v, p)
        j2 = cyl_bessel_j(-v, p)
        aip = (-x * (j1 + j2))/1.7320508075688772
        return aip
    p2 = (2.0 * x * _sqrt(x))/3.0
    v2 = 0.6666666666666666
    j1_2 = cyl_bessel_i(-v2, p2)
    j2_2 = cyl_bessel_i(v2, p2)
    aip2 = (x * (j1_2 + j2_2))/1.7320508075688772
    return aip2
def airy_ai_zero_imp(m):
    if m < 0:
        return _raise_domain_error('boost::math::airy_ai_zero<%1%>(%1%, int)', "Requested the %1%'th zero, but the rank must be 1 or more !", float(m))
    if m & 0xffffffff == 0:
        return _raise_domain_error('boost::math::airy_ai_zero<%1%>(%1%,%1%)', 'The requested rank of the zero is %1%, but must be 1 or more !', float(m))
    guess_root = initial_guess(m)
    my_digits10 = 15
    iterations_allowed = 30
    iterations_used = [30]
    tolerance = 0.0
    if m <= 10:
        tolerance = 0.30000001192092896
    elif m <= 100:
        tolerance = 0.10000000149011612
    elif m <= 1000:
        tolerance = 0.05000000074505806
    else:
        tolerance = _div(1.0, _sqrt(float(m)))
    am = newton_raphson_iterate_9(function_object_ai_and_ai_prime(), guess_root, guess_root - tolerance, guess_root + tolerance, 53, (iterations_used, 0))
    return am
def airy_bi_zero_imp(m):
    if m < 0:
        return _raise_domain_error('boost::math::airy_bi_zero<%1%>(%1%, int)', "Requested the %1%'th zero, but the rank must 1 or more !", float(m))
    if m & 0xffffffff == 0:
        return _raise_domain_error('boost::math::airy_bi_zero<%1%>(%1%,%1%)', 'The requested rank of the zero is %1%, but must be 1 or more !', float(m))
    guess_root = initial_guess_2(m)
    my_digits10 = 15
    iterations_allowed = 30
    iterations_used = [30]
    tolerance = 0.0
    if m <= 10:
        tolerance = 0.30000001192092896
    elif m <= 100:
        tolerance = 0.10000000149011612
    elif m <= 1000:
        tolerance = 0.05000000074505806
    else:
        tolerance = _div(1.0, _sqrt(float(m)))
    bm = newton_raphson_iterate_10(function_object_bi_and_bi_prime(), guess_root, guess_root - tolerance, guess_root + tolerance, 53, (iterations_used, 0))
    return bm
def airy_ai(x):
    return checked_narrowing_cast(airy_ai_imp(x), 'boost::math::airy<%1%>(%1%)')
def airy_ai_2(x):
    return airy_ai(x)
def airy_bi(x):
    return checked_narrowing_cast(airy_bi_imp(x), 'boost::math::airy<%1%>(%1%)')
def airy_bi_2(x):
    return airy_bi(x)
def airy_ai_prime(x):
    return checked_narrowing_cast(airy_ai_prime_imp(x), 'boost::math::airy<%1%>(%1%)')
def airy_ai_prime_2(x):
    return airy_ai_prime(x)
def airy_bi_prime(x):
    return checked_narrowing_cast(airy_bi_prime_imp(x), 'boost::math::airy<%1%>(%1%)')
def airy_bi_prime_2(x):
    return airy_bi_prime(x)
def airy_ai_zero(m):
    return checked_narrowing_cast(airy_ai_zero_imp(m), 'boost::math::airy_ai_zero<%1%>(unsigned)')
def airy_ai_zero_2(m):
    return airy_ai_zero(m)
def airy_ai_zero_3(start_index, number_of_zeros, out_it):
    for i in range(number_of_zeros):
        out_it[0][out_it[1]] = airy_ai_zero(_s32(((start_index & 0xffffffff) + i) & 0xffffffff))
        out_it = (out_it[0], out_it[1] + 1)
    return out_it
def airy_ai_zero_4(start_index, number_of_zeros, out_it):
    return airy_ai_zero_3(start_index, number_of_zeros, out_it)
def airy_bi_zero(m):
    return checked_narrowing_cast(airy_bi_zero_imp(m), 'boost::math::airy_bi_zero<%1%>(unsigned)')
def airy_bi_zero_2(m):
    return airy_bi_zero(m)
def airy_bi_zero_3(start_index, number_of_zeros, out_it):
    for i in range(number_of_zeros):
        out_it[0][out_it[1]] = airy_bi_zero(_s32(((start_index & 0xffffffff) + i) & 0xffffffff))
        out_it = (out_it[0], out_it[1] + 1)
    return out_it
def airy_bi_zero_4(start_index, number_of_zeros, out_it):
    return airy_bi_zero_3(start_index, number_of_zeros, out_it)

# names of other modules; imported last because the modules refer to each other
from ..policies.error_handling import check_series_iterations, checked_narrowing_cast
from ..special_functions.bessel import cyl_bessel_i, cyl_bessel_j, cyl_bessel_k
from ..special_functions.detail.airy_ai_bi_zero import function_object_ai_and_ai_prime, function_object_bi_and_bi_prime, initial_guess, initial_guess_2
from ..tools.roots import newton_raphson_iterate_10, newton_raphson_iterate_9
from ..tools.series import sum_series_33
