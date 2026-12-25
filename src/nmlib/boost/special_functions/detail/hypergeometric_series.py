"""hypergeometric_series

Copyright 2014 Anton Bikineev
Copyright 2014 Christopher Kormanyos
Copyright 2014 John Maddock
Copyright 2014 Paul Bristow

Translated from boost/math/special_functions/detail/hypergeometric_series.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *

class hypergeometric_pFq_generic_series_term():
    def __init__(self, b_, z_):
        self.n = 0
        self.term = 1.0
        self.b = b_
        self.z = z_
    def __call__(self):
        r = self.term
        self.term *= _div(1.0, (self.b + float(self.n)) * float(self.n + 1)) * self.z
        self.n += 1
        return r
class hypergeometric_pFq_generic_series_term_2():
    def __init__(self, a1_, a2_, z_):
        self.n = 0
        self.term = 1.0
        self.a1 = a1_
        self.a2 = a2_
        self.z = z_
    def __call__(self):
        r = self.term
        self.term *= _div((self.a1 + float(self.n)) * (self.a2 + float(self.n)), float(self.n + 1)) * self.z
        self.n += 1
        return r
def sum_pFq_series(term):
    max_iter = [1000000]
    result = sum_series_34(term, 2.220446049250313e-16, (max_iter, 0))
    check_series_iterations('boost::math::hypergeometric_pFq_generic_series<%1%>(%1%,%1%,%1%)', max_iter[0])
    return result
def sum_pFq_series_2(term):
    max_iter = [1000000]
    result = sum_series_35(term, 2.220446049250313e-16, (max_iter, 0))
    check_series_iterations('boost::math::hypergeometric_pFq_generic_series<%1%>(%1%,%1%,%1%)', max_iter[0])
    return result
def hypergeometric_0F1_generic_series(b, z):
    s = hypergeometric_pFq_generic_series_term(b, z)
    return sum_pFq_series(s)
def log_pochhammer(z, n, s):
    if z + float(n) < 0.0:
        r = log_pochhammer(-z - float(n) + 1.0, n, s)
        if s is not None:
            s[0][s[1]] *= -1 if (n & 1) != 0 else 1
        return r
    s1 = [0]
    s2 = [0]
    r2 = lgamma(z + float(n), (s1, 0)) - lgamma(z, (s2, 0))
    if s is not None:
        s[0][s[1]] = s1[0] * s2[0]
    return r2
def hypergeometric_1F1_generic_series(a, b, z, log_scaling, function):
    sum_ = 0.0
    term = 1.0
    upper_limit = _sqrt(1.7976931348623157e+308)
    diff = 0.0
    lower_limit = _div(1.0, upper_limit)
    n = 0
    log_scaling_factor = lltrunc_3(log_max_value()) - 2
    scaling_factor = _exp(float(log_scaling_factor))
    term_m1 = 0.0
    local_scaling = 0
    small_a = abs(a) < 0.25
    summit_location = 0
    have_minima = False
    sq = 4.0 * a * z + b * b - 2.0 * b * z + z * z
    if sq >= 0.0:
        t = (-_sqrt(sq) - b + z)/2.0
        if t > 1.0:
            have_minima = True
        t = (_sqrt(sq) - b + z)/2.0
        if t > 0.0:
            summit_location = itrunc_3(t) & 0xffffffff
    if summit_location > 250000:
        s1 = [0]
        s2 = [0]
        term = log_pochhammer(a, summit_location, (s1, 0)) + float(summit_location) * _log(z) - log_pochhammer(b, summit_location, (s2, 0)) - lgamma_4(float(summit_location + 1))
        local_scaling = lltrunc_3(term)
        log_scaling[0][log_scaling[1]] += local_scaling
        term = float(s1[0] * s2[0]) * _exp(term - float(local_scaling))
        n = summit_location
    else:
        summit_location = 0
    saved_term = term
    saved_scale = local_scaling
    while True:
        sum_ += term
        if abs(sum_) >= upper_limit:
            sum_ = _div(sum_, scaling_factor)
            term = _div(term, scaling_factor)
            log_scaling[0][log_scaling[1]] += log_scaling_factor
            local_scaling += log_scaling_factor
        if abs(sum_) < lower_limit:
            sum_ *= scaling_factor
            term *= scaling_factor
            log_scaling[0][log_scaling[1]] -= log_scaling_factor
            local_scaling -= log_scaling_factor
        term_m1 = term
        term *= _div(a + float(n), (b + float(n)) * float(n + 1)) * z
        if (n - summit_location) & 0xffffffff > 1000000:
            return _raise_evaluation_error(function, 'Series did not converge, best value is %1%', sum_)
        n += 1
        diff = abs(_div(term, sum_))
        if not ((diff > 2.220446049250313e-16 or abs(term_m1) < abs(term)) or (small_a and n < 10)): break
    if summit_location != 0:
        term = saved_term * _exp(float(local_scaling - saved_scale))
        n = summit_location
        term *= _div((b + float((n - 1) & 0xffffffff)) * float(n), (a + float((n - 1) & 0xffffffff)) * z)
        n = (n - 1) & 0xffffffff
        while True:
            sum_ += term
            if n == 0:
                break
            if abs(sum_) >= upper_limit:
                sum_ = _div(sum_, scaling_factor)
                term = _div(term, scaling_factor)
                log_scaling[0][log_scaling[1]] += log_scaling_factor
                local_scaling += log_scaling_factor
            if abs(sum_) < lower_limit:
                sum_ *= scaling_factor
                term *= scaling_factor
                log_scaling[0][log_scaling[1]] -= log_scaling_factor
                local_scaling -= log_scaling_factor
            term_m1 = term
            term *= _div((b + float((n - 1) & 0xffffffff)) * float(n), (a + float((n - 1) & 0xffffffff)) * z)
            if (summit_location - n) & 0xffffffff > 1000000:
                return _raise_evaluation_error(function, 'Series did not converge, best value is %1%', sum_)
            n = (n - 1) & 0xffffffff
            diff = abs(_div(term, sum_))
            if not (diff > 2.220446049250313e-16 or abs(term_m1) < abs(term)): break
    if (have_minima and n != 0) and summit_location != 0:
        backstop = n
        n = 0
        term = _exp(float(-local_scaling))
        while True:
            sum_ += term
            if abs(sum_) >= upper_limit:
                sum_ = _div(sum_, scaling_factor)
                term = _div(term, scaling_factor)
                log_scaling[0][log_scaling[1]] += log_scaling_factor
            if abs(sum_) < lower_limit:
                sum_ *= scaling_factor
                term *= scaling_factor
                log_scaling[0][log_scaling[1]] -= log_scaling_factor
            term *= _div(a + float(n), (b + float(n)) * float(n + 1)) * z
            if n > 1000000:
                return _raise_evaluation_error(function, 'Series did not converge, best value is %1%', sum_)
            if (n := n + 1) == backstop:
                break
            diff = abs(_div(term, sum_))
            if not diff > 2.220446049250313e-16: break
    return sum_
def hypergeometric_2F0_generic_series(a1, a2, z):
    s = hypergeometric_pFq_generic_series_term_2(a1, a2, z)
    return sum_pFq_series_2(s)

# names of other modules; imported last because the modules refer to each other
from ...policies.error_handling import check_series_iterations
from ...special_functions.gamma import lgamma, lgamma_4
from ...special_functions.trunc import itrunc_3, lltrunc_3
from ...tools.precision import log_max_value
from ...tools.series import sum_series_34, sum_series_35
