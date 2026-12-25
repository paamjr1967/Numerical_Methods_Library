"""hypergeometric_asym

Copyright 2014 Anton Bikineev
Copyright 2014 Christopher Kormanyos
Copyright 2014 John Maddock
Copyright 2014 Paul Bristow

Translated from boost/math/special_functions/detail/hypergeometric_asym.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *

_function_53 = None
def function_53():
    global _function_53
    if _function_53 is None:
        _function_53 = 'boost::math::hypergeometric_1F1_asym_large_z_series<%1%>(%1%, %1%, %1%)'
    return _function_53
def hypergeometric_1F1_asym_large_z_series(a, b, z, log_scaling):
    prefix = 0.0
    e = 0
    s = [0]
    if z < 0.0:
        a = b - a
        z = -z
        prefix = 1.0
    else:
        e = 9223372036854775807 if z >= 9.223372036854776e+18 else lltrunc_2(z)
        log_scaling[0][log_scaling[1]] += e
        if z - float(e) > log_max_value():
            return _raise_overflow_error(function_53(), None)
        prefix = _exp(z - float(e))
    if abs(a) < 10.0 and abs(b) < 10.0:
        prefix *= _div(_pow(z, a) * _pow(z, -b) * tgamma_5(b), tgamma_5(a))
    else:
        t = _log(z) * (a - b)
        e = lltrunc_2(t)
        log_scaling[0][log_scaling[1]] += e
        prefix *= _exp(t - float(e))
        t = lgamma(b, (s, 0))
        e = lltrunc_2(t)
        log_scaling[0][log_scaling[1]] += e
        prefix *= float(s[0]) * _exp(t - float(e))
        t = lgamma(a, (s, 0))
        e = lltrunc_2(t)
        log_scaling[0][log_scaling[1]] -= e
        prefix = _div(prefix, float(s[0]) * _exp(t - float(e)))
    k = 0
    a1_poch = 1.0 - a
    a2_poch = b - a
    z_mult = _div(1.0, z)
    sum_ = 0.0
    abs_sum = 0.0
    term = 1.0
    last_term = 0.0
    while True:
        sum_ += term
        last_term = term
        abs_sum += abs(sum_)
        term *= a1_poch * a2_poch * z_mult
        term = _div(term, float((k := k + 1)))
        a1_poch += 1.0
        a2_poch += 1.0
        if abs(sum_) * 2.220446049250313e-16 > abs(term):
            break
        if _div(abs(sum_), abs_sum) < 2.220446049250313e-16:
            return _raise_evaluation_error(function_53(), 'Large-z asymptotic approximation to 1F1 has destroyed all the digits in the result due to cancellation.  Current best guess is %1%', prefix * sum_)
        if k > 1000000:
            return _raise_evaluation_error(function_53(), '1F1: Unable to locate solution in a reasonable time: large-z asymptotic approximation.  Current best guess is %1%', prefix * sum_)
        if k > 10 and abs(term) > abs(last_term):
            return _raise_evaluation_error(function_53(), 'Large-z asymptotic approximation to 1F1 is divergent.  Current best guess is %1%', prefix * sum_)
    return prefix * sum_
def hypergeometric_1F1_asym_region(a, b, z):
    half_digits = 26
    in_region = False
    if abs(a) < 0.0010000000474974513:
        return False
    if z > 0.0:
        one_minus_a = 1.0 - a
        b_minus_a = b - a
        if abs(_div((one_minus_a + float(half_digits)) * (b_minus_a + float(half_digits)), float(half_digits) * z)) < 0.7:
            in_region = True
            if one_minus_a < 0.0 or b_minus_a < 0.0:
                if abs(_div(one_minus_a * b_minus_a, z)) > 0.5:
                    in_region = False
    elif abs(_div((1.0 - (b - a) + float(half_digits)) * (a + float(half_digits)), float(half_digits) * z)) < 0.7:
        if _floor(b - a) == b - a and b - a < 0.0:
            return False
        in_region = True
        a1 = 1.0 - (b - a)
        if a1 < 0.0 or a < 0.0:
            if abs(_div(a1 * a, z)) > 0.5:
                in_region = False
    if in_region:
        if a < 0.0 and _floor(a) == a:
            in_region = False
        if b < 0.0 and _floor(b) == b:
            in_region = False
        if abs(z) < 40.0:
            in_region = False
    return in_region

# names of other modules; imported last because the modules refer to each other
from ...special_functions.gamma import lgamma, tgamma_5
from ...special_functions.trunc import lltrunc_2
from ...tools.precision import log_max_value
