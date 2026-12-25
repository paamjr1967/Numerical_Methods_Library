"""hypergeometric_1F1_by_ratios

Copyright 2018 John Maddock

Translated from boost/math/special_functions/detail/hypergeometric_1F1_by_ratios.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *

def hypergeometric_1F1_from_function_ratio_negative_b(a, b, z, log_scaling, ratio):
    local_scaling = [0]
    M2 = hypergeometric_1F1_imp(1.0 + a - b, 2.0 - b, z, (local_scaling, 0))
    log_scaling[0][log_scaling[1]] -= local_scaling[0]
    if abs(M2) > 1.0:
        s = lltrunc_3(_log(abs(M2)))
        log_scaling[0][log_scaling[1]] -= s
        local_scaling[0] += s
        M2 *= _exp(float(-s))
    max_iter = [1000000]
    coef2 = hypergeometric_1F1_recurrence_a_and_b_coefficients().init(1.0 + a - b + 1.0, 2.0 - b + 1.0, z, 0)
    M3 = function_ratio_from_backwards_recurrence_2(coef2, 2.220446049250313e-16, (max_iter, 0)) * M2
    check_series_iterations('boost::math::hypergeometric_1F1_from_function_ratio_negative_b_positive_a<%1%>(%1%,%1%,%1%)', max_iter[0])
    fz = lltrunc_3(z)
    log_scaling[0][log_scaling[1]] += fz
    rhs = (1.0 - b) * _exp(z - float(fz))
    lhs = _div((a - b + 1.0) * z * M3, 2.0 - b) + (1.0 - b) * M2 - _div(a * z * ratio * M2, b)
    return _div(rhs, lhs)
def hypergeometric_1F1_from_function_ratio_negative_b_2(a, b, z, log_scaling):
    max_iter = [1000000]
    coef = hypergeometric_1F1_recurrence_a_and_b_coefficients().init(a + 1.0, b + 1.0, z, 0)
    ratio = function_ratio_from_backwards_recurrence_2(coef, 2.220446049250313e-16, (max_iter, 0))
    check_series_iterations('boost::math::hypergeometric_1F1_from_function_ratio_negative_b_positive_a<%1%>(%1%,%1%,%1%)', max_iter[0])
    return hypergeometric_1F1_from_function_ratio_negative_b(a, b, z, log_scaling, ratio)
def hypergeometric_1F1_from_function_ratio_negative_b_forwards(a, b, z, log_scaling):
    max_iter = [1000000]
    coef = hypergeometric_1F1_recurrence_a_and_b_coefficients().init(a, b, z, 0)
    ratio = _div(1.0, function_ratio_from_forwards_recurrence_2(coef, 2.220446049250313e-16, (max_iter, 0)))
    check_series_iterations('boost::math::hypergeometric_1F1_from_function_ratio_negative_b_positive_a<%1%>(%1%,%1%,%1%)', max_iter[0])
    scale = [0]
    steps = itrunc_3(_ceil(-b))
    reference_value = hypergeometric_1F1_imp(a + float(steps), b + float(steps), z, log_scaling)
    found = apply_recurrence_relation_forward_2(hypergeometric_1F1_recurrence_a_and_b_coefficients().init(a + 1.0, b + 1.0, z, 0), (steps - 1) & 0xffffffff, 1.0, ratio, (scale, 0), None)
    log_scaling[0][log_scaling[1]] -= scale[0]
    if abs(reference_value) < 1.0 and abs(reference_value) < 2.2250738585072014e-308 * abs(found):
        s = lltrunc_3(log_max_value())
        log_scaling[0][log_scaling[1]] -= s
        reference_value *= _exp(float(s))
    elif abs(found) < 1.0 and abs(reference_value) > 1.7976931348623157e+308 * abs(found):
        s2 = lltrunc_3(log_max_value())
        log_scaling[0][log_scaling[1]] += s2
        reference_value = _div(reference_value, _exp(float(s2)))
    return _div(reference_value, found)
def hypergeometric_1F1_from_function_ratio_negative_ab(a, b, z, log_scaling):
    max_iter = [1000000]
    coef = hypergeometric_1F1_recurrence_b_coefficients().init(a, b + 1.0, z)
    ratio = function_ratio_from_backwards_recurrence(coef, 2.220446049250313e-16, (max_iter, 0))
    check_series_iterations('boost::math::hypergeometric_1F1_from_function_ratio_negative_b_positive_a<%1%>(%1%,%1%,%1%)', max_iter[0])
    ratio = _div((a - b) * ratio + b, a)
    local_scaling = [0]
    M2 = hypergeometric_1F1_imp(1.0 + a - b, 2.0 - b, z, (local_scaling, 0))
    log_scaling[0][log_scaling[1]] -= local_scaling[0]
    local_scaling2 = [0]
    M3 = hypergeometric_1F1_imp(2.0 + a - b, 3.0 - b, z, (local_scaling2, 0))
    if local_scaling[0] != local_scaling2[0]:
        M3 *= _exp(float(local_scaling2[0] - local_scaling[0]))
    fz = lltrunc_3(z)
    log_scaling[0][log_scaling[1]] += fz
    rhs = (1.0 - b) * _exp(z - float(fz))
    lhs = _div((a - b + 1.0) * z * M3, 2.0 - b) + (1.0 - b) * M2 - _div(a * z * ratio * M2, b)
    return _div(rhs, lhs)

# names of other modules; imported last because the modules refer to each other
from ...policies.error_handling import check_series_iterations
from ...special_functions.detail.hypergeometric_1F1_recurrence import hypergeometric_1F1_recurrence_a_and_b_coefficients, hypergeometric_1F1_recurrence_b_coefficients
from ...special_functions.hypergeometric_1F1 import hypergeometric_1F1_imp
from ...special_functions.trunc import itrunc_3, lltrunc_3
from ...tools.precision import log_max_value
from ...tools.recurrence import apply_recurrence_relation_forward_2, function_ratio_from_backwards_recurrence, function_ratio_from_backwards_recurrence_2, function_ratio_from_forwards_recurrence_2
