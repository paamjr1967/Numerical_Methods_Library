"""hypergeometric_2F0

Copyright 2014 Anton Bikineev
Copyright 2014 Christopher Kormanyos
Copyright 2014 John Maddock
Copyright 2014 Paul Bristow

Translated from boost/math/special_functions/hypergeometric_2F0.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isfinite

_function_57 = None
def function_57():
    global _function_57
    if _function_57 is None:
        _function_57 = 'boost::math::hypergeometric_2F0<%1%,%1%,%1%>(%1%,%1%,%1%)'
    return _function_57
class hypergeometric_2F0_cf():
    def __init__(self, a1_, a2_, z_):
        self.a1 = a1_
        self.a2 = a2_
        self.z = z_
        self.k = -2
    def __call__(self):
        self.k += 1
        if self.k <= 0:
            return [self.z * self.a1 * self.a2, 1]
        return [_div(-self.z * (self.a1 + float(self.k)) * (self.a2 + float(self.k)), float(self.k + 1)), 1.0 + _div(self.z * (self.a1 + float(self.k)) * (self.a2 + float(self.k)), float(self.k + 1))]
def hypergeometric_2F0_cf_imp(a1, a2, z, function):
    evaluator = hypergeometric_2F0_cf(a1, a2, z)
    max_iter = [1000000]
    cf = continued_fraction_b_3(evaluator, 2.220446049250313e-16, (max_iter, 0))
    check_series_iterations(function, max_iter[0])
    return cf
def hypergeometric_2F0_neg_int_recurrence(n, b, z, function):
    product = two_product().init()
    bz = [0.0]
    rbz = [0.0]
    product(b, z, (bz, 0), (rbz, 0))
    g1 = 1.0 - bz[0]
    e1 = two_sum_error(1.0, -bz[0], g1) - rbz[0]
    g0 = 1.0
    e0 = 0.0
    for k in range(1, n):
        u = float(k) + b
        eu = two_sum_error(float(k), b, u)
        v = [0.0]
        rv = [0.0]
        product(u, z, (v, 0), (rv, 0))
        rv[0] += eu * z
        a = 1.0 - v[0]
        ea = two_sum_error(1.0, -v[0], a) - rv[0]
        c = [0.0]
        ec = [0.0]
        product(float(k), z, (c, 0), (ec, 0))
        s1 = [0.0]
        r1 = [0.0]
        s2 = [0.0]
        r2 = [0.0]
        product(a, g1, (s1, 0), (r1, 0))
        product(c[0], g0, (s2, 0), (r2, 0))
        d = s1[0] + s2[0]
        ed = two_sum_error(s1[0], s2[0], d)
        e2 = a * e1 + c[0] * e0 + ed + r1[0] + r2[0] + ea * g1 + ec[0] * g0
        g0 = g1
        g1 = d
        e0 = e1
        e1 = e2
    if not _isfinite(g1):
        return _raise_overflow_error(function, None)
    if not (abs(e1) < abs(g1)/32.0):
        return _raise_evaluation_error(function, 'The recurrence loses too many digits to give an accurate result, last value was %1%', g1 + e1)
    return g1 + e1
def hypergeometric_2F0_imp(a1, a2, z, asymptotic):
    if z == 0.0:
        return 1.0
    is_a1_integer = a1 == _floor(a1)
    is_a2_integer = a2 == _floor(a2)
    if (not asymptotic and not is_a1_integer) and not is_a2_integer:
        return _raise_overflow_error(function_57(), None)
    if not is_a1_integer or a1 > 0.0:
        a1, a2 = a2, a1
        is_a1_integer, is_a2_integer = is_a2_integer, is_a1_integer
    if not asymptotic and (not is_a1_integer or a1 > 0.0):
        return _raise_overflow_error(function_57(), None)
    if a1 == 0.0:
        return 1.0
    if a1 == a2 - 0.5 and z < 0.0:
        n = _s32(lltrunc_3(-2.0 * a1) & 0xffffffffffffffff)
        smz = _sqrt(-z)
        return _pow(_div(2.0, smz), float(-n)) * hermite(n & 0xffffffff, _div(1.0, smz))
    if is_a1_integer and is_a2_integer:
        if a1 < 1.0 and a2 <= a1:
            n2 = (lltrunc_3(-a1) & 0xffffffffffffffff) & 0xffffffff
            m = (lltrunc_3(-a2 - float(n2)) & 0xffffffffffffffff) & 0xffffffff
            return _pow(z, float(n2)) * factorial(n2) * laguerre_4(n2, m, -_div(1.0, z))
        elif a2 < 1.0 and a1 <= a2:
            n3 = (lltrunc_3(-a2) & 0xffffffffffffffff) & 0xffffffff
            m2 = (lltrunc_3(-a1 - float(n3)) & 0xffffffffffffffff) & 0xffffffff
            return _pow(z, float(n3)) * factorial(n3) * laguerre_4(n3, m2, -_div(1.0, z))
    if a2 > 0.0 and z > 0.0:
        return hypergeometric_2F0_neg_int_recurrence(lltrunc_3(-a1) & 0xffffffff, a2, z, function_57())
    if (a1 * a2 * z < 0.0 and a2 < -5.0) and abs(a1 * a2 * z) > 0.5:
        return hypergeometric_2F0_cf_imp(a1, a2, z, function_57())
    return hypergeometric_2F0_generic_series(a1, a2, z)
def hypergeometric_2F0(a1, a2, z):
    return checked_narrowing_cast(hypergeometric_2F0_imp(a1, a2, z, False), 'boost::math::hypergeometric_2F0<%1%>(%1%,%1%,%1%)')
def hypergeometric_2F0_2(a1, a2, z):
    return hypergeometric_2F0(a1, a2, z)

# names of other modules; imported last because the modules refer to each other
from ..policies.error_handling import check_series_iterations, checked_narrowing_cast
from ..special_functions.detail.hypergeometric_series import hypergeometric_2F0_generic_series
from ..special_functions.factorials import factorial
from ..special_functions.hermite import hermite
from ..special_functions.laguerre import laguerre_4
from ..special_functions.trunc import lltrunc_3
from ..tools.compensated_arithmetic import two_product, two_sum_error
from ..tools.fraction import continued_fraction_b_3
