"""hypergeometric_1F1_large_abz

Copyright 2018 John Maddock

Translated from boost/math/special_functions/detail/hypergeometric_1F1_large_abz.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *

def is_negative_integer(x):
    return x <= 0.0 and _floor(x) == x
class hypergeometric_1F1_igamma_series():
    def __init__(self, alpha, delta, x_):
        self.delta_poch = -delta
        self.alpha_poch = alpha
        self.x = x_
        self.k = 0
        self.cache_offset = 0
        self.term = 0.0
        self.gamma_cache = [0.0]*64
        self.log_scaling = 0
        log_term = _log(x_) * -alpha
        self.log_scaling = lltrunc_3(log_term - 3.0 - log_min_value()/50.0)
        self.term = _exp(log_term - float(self.log_scaling))
        self.refill_cache()
    def __call__(self):
        if self.k - self.cache_offset >= 64:
            self.cache_offset += 64
            self.refill_cache()
        result = self.term * self.gamma_cache[self.k - self.cache_offset]
        self.term *= _div(self.delta_poch * self.alpha_poch, float(_preinc((self.__dict__, 'k'), 1)) * self.x)
        self.delta_poch += 1.0
        self.alpha_poch += 1.0
        return result
    def refill_cache(self):
        self.gamma_cache[63] = gamma_p(self.alpha_poch + 63.0, self.x)
        for i in range(63, 0, -1):
            self.gamma_cache[i - 1] = 1.0 if self.gamma_cache[i] >= 1.0 else self.gamma_cache[i] + _div(regularised_gamma_prefix(self.alpha_poch + float(i - 1), self.x), self.alpha_poch + float(i - 1))
def hypergeometric_1F1_igamma(a, b, x, b_minus_a, log_scaling):
    if b_minus_a == 0.0:
        scale = lltrunc_2(x)
        log_scaling[0][log_scaling[1]] += scale
        return _exp(x - float(scale))
    s = hypergeometric_1F1_igamma_series(b_minus_a, a - 1.0, x)
    log_scaling[0][log_scaling[1]] += s.log_scaling
    max_iter = [1000000]
    result = sum_series_40(s, 2.220446049250313e-16, (max_iter, 0))
    check_series_iterations('boost::math::tgamma<%1%>(%1%,%1%)', max_iter[0])
    log_prefix = x + lgamma_4(b) - lgamma_4(a)
    scale2 = lltrunc_3(log_prefix)
    log_scaling[0][log_scaling[1]] += scale2
    return result * _exp(log_prefix - float(scale2))
def hypergeometric_1F1_shift_on_a(h, a_local, b_local, x, a_shift, log_scaling):
    a = a_local + float(a_shift)
    if a_shift == 0:
        return h
    elif a_shift > 0:
        crossover_a = (b_local - x)/2.0
        crossover_shift = itrunc_3(crossover_a - a_local)
        if crossover_shift > 1:
            if crossover_shift > a_shift:
                crossover_shift = a_shift
            crossover_a = a_local + float(crossover_shift)
            b_coef = hypergeometric_1F1_recurrence_b_coefficients().init(crossover_a, b_local, x)
            max_iter = [1000000]
            b_ratio = function_ratio_from_backwards_recurrence(b_coef, 2.220446049250313e-16, (max_iter, 0))
            check_series_iterations('boost::math::hypergeometric_1F1_large_abz<%1%>(%1%,%1%,%1%)', max_iter[0])
            first = 1.0
            second = _div(1.0 + crossover_a - b_local, crossover_a) + _div(_div(b_local - 1.0, crossover_a), b_ratio)
            a_coef = hypergeometric_1F1_recurrence_a_coefficients(crossover_a, b_local, x)
            backwards_scale = [0]
            comparitor = apply_recurrence_relation_backward_2(a_coef, crossover_shift & 0xffffffff, second, first, (backwards_scale, 0), None)
            log_scaling[0][log_scaling[1]] -= backwards_scale[0]
            if h < 1.0 and 1.7976931348623157e+308 * h > comparitor:
                scale = lltrunc_2(_log(h)) + 1
                h *= _exp(float(-scale))
                log_scaling[0][log_scaling[1]] += scale
            comparitor = _div(comparitor, h)
            first = _div(first, comparitor)
            second = _div(second, comparitor)
            if crossover_shift < a_shift:
                a_coef_2 = hypergeometric_1F1_recurrence_a_coefficients(crossover_a + 1.0, b_local, x)
                h = apply_recurrence_relation_forward_3(a_coef_2, (a_shift - crossover_shift - 1) & 0xffffffff, first, second, log_scaling, None)
            else:
                h = first
        else:
            b_coef2 = hypergeometric_1F1_recurrence_b_coefficients().init(a_local, b_local, x)
            max_iter2 = [1000000]
            b_ratio2 = function_ratio_from_backwards_recurrence(b_coef2, 2.220446049250313e-16, (max_iter2, 0))
            check_series_iterations('boost::math::hypergeometric_1F1_large_abz<%1%>(%1%,%1%,%1%)', max_iter2[0])
            second2 = _div(1.0 + a_local - b_local, a_local) * h + _div(_div(b_local - 1.0, a_local) * h, b_ratio2)
            a_coef2 = hypergeometric_1F1_recurrence_a_coefficients(a_local + 1.0, b_local, x)
            h = apply_recurrence_relation_forward_3(a_coef2, (a_shift := a_shift - 1) & 0xffffffff, h, second2, log_scaling, None)
    else:
        b_coef3 = hypergeometric_1F1_recurrence_b_coefficients().init(a, b_local, x)
        max_iter3 = [1000000]
        b_ratio3 = function_ratio_from_backwards_recurrence(b_coef3, 2.220446049250313e-16, (max_iter3, 0))
        check_series_iterations('boost::math::hypergeometric_1F1_large_abz<%1%>(%1%,%1%,%1%)', max_iter3[0])
        first2 = 1.0
        second3 = _div(1.0 + a - b_local, a) + _div(b_local - 1.0, a) * _div(1.0, b_ratio3)
        if a_shift == -1:
            h = _div(h, second3)
        else:
            a_coef3 = hypergeometric_1F1_recurrence_a_coefficients(a + 1.0, b_local, x)
            comparitor2 = apply_recurrence_relation_forward_3(a_coef3, (-(a_shift + 1)) & 0xffffffff, first2, second3, None, None)
            if 2.2250738585072014e-308 * comparitor2 > h:
                rescale = lltrunc_3(_log(abs(h)))
                scale2 = _exp(float(-rescale))
                h *= scale2
                log_scaling[0][log_scaling[1]] += rescale
            h = _div(h, comparitor2)
    return h
def hypergeometric_1F1_shift_on_b(h, a, b_local, x, b_shift, log_scaling):
    b = b_local + float(b_shift)
    if b_shift == 0:
        return h
    elif b_shift > 0:
        b_coef = hypergeometric_1F1_recurrence_b_coefficients().init(a, b, x)
        max_iter = [1000000]
        first = 1.0
        second = _div(1.0, function_ratio_from_backwards_recurrence(b_coef, 2.220446049250313e-16, (max_iter, 0)))
        check_series_iterations('boost::math::hypergeometric_1F1_large_abz<%1%>(%1%,%1%,%1%)', max_iter[0])
        if b_shift == 1:
            h = _div(h, second)
        else:
            b_coef_2 = hypergeometric_1F1_recurrence_b_coefficients().init(a, b - 1.0, x)
            local_scale = [0]
            comparitor = apply_recurrence_relation_backward_4(b_coef_2, (b_shift := b_shift - 1) & 0xffffffff, first, second, (local_scale, 0), None)
            log_scaling[0][log_scaling[1]] -= local_scale[0]
            if 2.2250738585072014e-308 * comparitor > h:
                rescale = lltrunc_3(_log(abs(h)))
                scale = _exp(float(-rescale))
                h *= scale
                log_scaling[0][log_scaling[1]] += rescale
            h = _div(h, comparitor)
    else:
        second2 = 0.0
        if a == b_local:
            second2 = _div(-b_local * (1.0 - b_local - x) * h, b_local * (b_local - 1.0))
        else:
            b_coef2 = hypergeometric_1F1_recurrence_b_coefficients().init(a, b_local, x)
            max_iter2 = [1000000]
            second2 = _div(h, function_ratio_from_backwards_recurrence(b_coef2, 2.220446049250313e-16, (max_iter2, 0)))
            check_series_iterations('boost::math::hypergeometric_1F1_large_abz<%1%>(%1%,%1%,%1%)', max_iter2[0])
        if b_shift == -1:
            h = second2
        else:
            b_coef_2_2 = hypergeometric_1F1_recurrence_b_coefficients().init(a, b_local - 1.0, x)
            h = apply_recurrence_relation_backward_4(b_coef_2_2, (-(b_shift := b_shift + 1)) & 0xffffffff, h, second2, log_scaling, None)
    return h
def hypergeometric_1F1_large_igamma(a, b, x, b_minus_a, log_scaling):
    b_shift = 0 if b * 2.0 < x else itrunc_3(b - x/2.0)
    a_shift = -itrunc_3(b - float(b_shift) - a - 1.0) if a > b - float(b_shift) else -itrunc_3(b - float(b_shift) - a)
    if a_shift < 0:
        b_shift -= a_shift
        a_shift = 0
    a_local = a - float(a_shift)
    b_local = b - float(b_shift)
    b_minus_a_local = b_minus_a if a_shift == 0 and b_shift == 0 else b_local - a_local
    local_scaling = [0]
    h = hypergeometric_1F1_igamma(a_local, b_local, x, b_minus_a_local, (local_scaling, 0))
    log_scaling[0][log_scaling[1]] += local_scaling[0]
    h = hypergeometric_1F1_shift_on_a(h, a_local, b_local, x, a_shift, log_scaling)
    h = hypergeometric_1F1_shift_on_b(h, a, b_local, x, b_shift, log_scaling)
    return h
def hypergeometric_1F1_large_series(a, b, z, log_scaling):
    a_shift = 0
    b_shift = 0
    if a * z > b:
        a_shift = itrunc_3(a) - 5
        b_shift = itrunc_3(b - z - 1.0) if b < z else 0
    if a_shift < 5:
        a_shift = 0
    a_local = a - float(a_shift)
    b_local = b - float(b_shift)
    h = hypergeometric_1F1_generic_series(a_local, b_local, z, log_scaling, 'hypergeometric_1F1_large_series<%1%>(a,b,z)')
    if a_shift != 0 and a_local == 0.0:
        scale = [0]
        h2 = hypergeometric_1F1_generic_series(a_local + 1.0, b_local, z, (scale, 0), 'hypergeometric_1F1_large_series<%1%>(a,b,z)')
        if scale[0] != log_scaling[0][log_scaling[1]]:
            h2 *= _exp(float(scale[0] - log_scaling[0][log_scaling[1]]))
        coef = hypergeometric_1F1_recurrence_a_coefficients(a_local + 1.0, b_local, z)
        h = apply_recurrence_relation_forward_3(coef, (a_shift - 1) & 0xffffffff, h, h2, log_scaling, None)
        h = hypergeometric_1F1_shift_on_b(h, a, b_local, z, b_shift, log_scaling)
    else:
        h = hypergeometric_1F1_shift_on_a(h, a_local, b_local, z, a_shift, log_scaling)
        h = hypergeometric_1F1_shift_on_b(h, a, b_local, z, b_shift, log_scaling)
    return h
def hypergeometric_1F1_large_13_3_6_series(a, b, z, log_scaling):
    b_shift = itrunc_3(b - a)
    if b_shift < 0 and b - float(b_shift) != a:
        b_shift -= 1
    b_local = b - float(b_shift)
    if b_local - a - 0.5 <= 0.0 and b_local != a:
        b_shift -= 1
        b_local += 1.0
    h = hypergeometric_1F1_AS_13_3_6(a, b_local, z, b_local - a, log_scaling)
    return hypergeometric_1F1_shift_on_b(h, a, b_local, z, b_shift, log_scaling)
def hypergeometric_1F1_large_abz(a, b, z, log_scaling):
    current_cost = (_sqrt(16.0 * z * (3.0 * a + z) + 9.0 * b * b - 24.0 * b * z) - 3.0 * b + 4.0 * z)/6.0
    current_method = 0
    cost = a + (z - b if b < z else 0.0)
    if (b > 1.0 and cost < current_cost) and (b > z or not is_negative_integer(b - a)):
        current_method = 1
        current_cost = cost
    b_shift = abs(0.0 if b * 2.0 < z else b - z/2.0)
    a_shift = abs(-(b - b_shift - a - 1.0) if a > b - b_shift else -(b - b_shift - a))
    cost = 1000.0 + b_shift + a_shift
    if b > 1.0 and cost <= current_cost:
        current_method = 2
        current_cost = cost
    cost = 50.0 + abs(b - a)
    if (((b > 1.0 and cost <= current_cost) and z < log_max_value()) and z < 11356.0) and b - a != 0.5:
        current_method = 3
        current_cost = cost
    if current_method == 0:
        return hypergeometric_1F1_generic_series(a, b, z, log_scaling, 'hypergeometric_1f1_large_abz<%1%>(a,b,z)')
    elif current_method == 1:
        return hypergeometric_1F1_large_series(a, b, z, log_scaling)
    elif current_method == 2:
        return hypergeometric_1F1_large_igamma(a, b, z, b - a, log_scaling)
    elif current_method == 3:
        return hypergeometric_1F1_large_13_3_6_series(a, b, z, log_scaling)
    return 0.0

# names of other modules; imported last because the modules refer to each other
from ...policies.error_handling import check_series_iterations
from ...special_functions.detail.hypergeometric_1F1_bessel import hypergeometric_1F1_AS_13_3_6
from ...special_functions.detail.hypergeometric_1F1_recurrence import hypergeometric_1F1_recurrence_a_coefficients, hypergeometric_1F1_recurrence_b_coefficients
from ...special_functions.detail.hypergeometric_series import hypergeometric_1F1_generic_series
from ...special_functions.gamma import gamma_p, lgamma_4, regularised_gamma_prefix
from ...special_functions.trunc import itrunc_3, lltrunc_2, lltrunc_3
from ...tools.precision import log_max_value, log_min_value
from ...tools.recurrence import apply_recurrence_relation_backward_2, apply_recurrence_relation_backward_4, apply_recurrence_relation_forward_3, function_ratio_from_backwards_recurrence
from ...tools.series import sum_series_40
