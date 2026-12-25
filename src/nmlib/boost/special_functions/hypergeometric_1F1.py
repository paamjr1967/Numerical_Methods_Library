"""hypergeometric_1F1

Copyright 2014 Anton Bikineev
Copyright 2014 Christopher Kormanyos
Copyright 2014 John Maddock
Copyright 2014 Paul Bristow

Translated from boost/math/special_functions/hypergeometric_1F1.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isinf

_max_scaling = None
def max_scaling():
    global _max_scaling
    if _max_scaling is None:
        _max_scaling = lltrunc_3(log_max_value()) - 2
    return _max_scaling
_max_scale_factor = None
def max_scale_factor():
    global _max_scale_factor
    if _max_scale_factor is None:
        _max_scale_factor = _exp(float(max_scaling()))
    return _max_scale_factor
_max_scaling_2 = None
def max_scaling_2():
    global _max_scaling_2
    if _max_scaling_2 is None:
        _max_scaling_2 = log_max_value() - 2.0
    return _max_scaling_2
_max_scale_factor_2 = None
def max_scale_factor_2():
    global _max_scale_factor_2
    if _max_scale_factor_2 is None:
        _max_scale_factor_2 = _exp(max_scaling_2())
    return _max_scale_factor_2
_function_56 = None
def function_56():
    global _function_56
    if _function_56 is None:
        _function_56 = 'boost::math::hypergeometric_1F1<%1%,%1%,%1%>(%1%,%1%,%1%)'
    return _function_56
def check_hypergeometric_1F1_parameters(a, b):
    if b <= 0.0 and b == _floor(b):
        if (a >= 0.0 or a < b) or a != _floor(a):
            return False
    return True
def hypergeometric_1F1_divergent_fallback(a, b, z, log_scaling):
    function = 'hypergeometric_1F1_divergent_fallback<%1%>(%1%,%1%,%1%)'
    if b > 0.0:
        if z < b:
            return hypergeometric_1F1_backward_recurrence_for_negative_a(a, b, z, function, log_scaling)
        return hypergeometric_1F1_backwards_recursion_on_b_for_negative_a(a, b, z, function, log_scaling)
    if a < 0.0:
        if b < a and z < (-b)/4.0:
            return hypergeometric_1F1_from_function_ratio_negative_ab(a, b, z, log_scaling)
        can_use_recursion = z - b + 100.0 < 1000000.0 and 100.0 - a < 1000000.0
        sqr = 4.0 * a * z + b * b - 2.0 * b * z + z * z
        iterations_to_convergence = 0.5 * (-_sqrt(sqr) - b + z) if sqr > 0.0 else -a - b
        if can_use_recursion and max(a, b) + iterations_to_convergence > -300.0:
            return hypergeometric_1F1_backwards_recursion_on_b_for_negative_a(a, b, z, function, log_scaling)
        if a < b and can_use_recursion:
            return hypergeometric_1F1_backwards_recursion_on_b_for_negative_a(a, b, z, function, log_scaling)
    else:
        domain = hypergeometric_1F1_negative_b_recurrence_region(a, b, z)
        if domain < 0 and (a > 1.0 or True):
            return hypergeometric_1F1_from_function_ratio_negative_b_2(a, b, z, log_scaling)
        elif domain > 0:
            return hypergeometric_1F1_from_function_ratio_negative_b_forwards(a, b, z, log_scaling)
    return hypergeometric_1F1_checked_series_impl(a, b, z, log_scaling)
def cyl_bessel_i_shrinkage_rate(z):
    if z < -160.0:
        return 1.0
    if z < -40.0:
        return 0.75
    if z < -20.0:
        return 0.5
    if z < -7.0:
        return 0.25
    if z < -2.0:
        return 0.10000000149011612
    return 0.05000000074505806
def hypergeometric_1F1_is_13_3_6_region(a, b, z):
    if abs(a) == 0.5:
        return False
    if (z < 0.0 and abs(_div(10.0 * a, b)) < 1.0) and abs(a) < 50.0:
        shrinkage = cyl_bessel_i_shrinkage_rate(z)
        if abs(_div((2.0 * a - 1.0) * (2.0 * a - b), b)) < 2.0 and abs(_div(shrinkage * (2.0 * a + 9.0) * (2.0 * a - b + 10.0), 10.0 * (b + 10.0))) < 0.75:
            return True
    return False
def hypergeometric_1F1_need_kummer_reflection(a, b, z):
    if z > 0.0:
        return False
    if z < -1.0:
        return True
    if a > 0.0:
        if b > 0.0:
            return abs(_div((a + 10.0) * z, 10.0 * (b + 10.0))) < 1.0
        return True
    if b > 0.0:
        return False
    return True
def hypergeometric_1F1_imp(a, b, z, log_scaling):
    if z == 0.0 or a == 0.0:
        return 1.0
    if not check_hypergeometric_1F1_parameters(a, b):
        return _raise_domain_error(function_56(), 'Function is indeterminate for negative integer b = %1%.', b)
    if a == -1.0:
        r = 1.0 - _div(z, b)
        if abs(r) < 0.5:
            r = _div(b - z, b)
        return r
    b_minus_a = b - a
    if b_minus_a == 0.0:
        if a < 0.0 and _floor(a) == a:
            if (a < -20.0 and z > 0.0) and z < 1.0:
                return _exp(z) * gamma_q(1.0 - a, z)
            return hypergeometric_1F1_checked_series_impl(a, b, z, log_scaling)
        scale = lltrunc_2(z)
        log_scaling[0][log_scaling[1]] += scale
        return _exp(z - float(scale))
    if b_minus_a == -1.0 and abs(a) > 0.5:
        if (a < 0.0 and a == _ceil(a)) and a > -50.0:
            return hypergeometric_1F1_generic_series(a, b, z, log_scaling, function_56())
        log_scaling[0][log_scaling[1]] = lltrunc_3(_floor(z))
        local_z = z - float(log_scaling[0][log_scaling[1]])
        return _div((b + z) * _exp(local_z), b)
    if a == 1.0 and b == 2.0:
        return _div(expm1(z), z)
    if b - a == b and abs(_div(z, b)) < 2.220446049250313e-16:
        return 1.0
    if z < 0.0:
        if hypergeometric_1F1_is_13_3_6_region(a, b, z):
            r2 = hypergeometric_1F1_AS_13_3_6(b_minus_a, b, -z, a, log_scaling)
            scale2 = lltrunc_2(z)
            log_scaling[0][log_scaling[1]] += scale2
            return r2 * _exp(z - float(scale2))
        if b < 0.0 and abs(a) < 0.01:
            if b - _ceil(b) == a:
                scaling = lltrunc_3(z)
                r3 = _exp(z - float(scaling)) * hypergeometric_1F1_imp(b_minus_a, b, -z, log_scaling)
                log_scaling[0][log_scaling[1]] += scaling
                return r3
            if b < -1.0 and max_b_for_1F1_small_a_negative_b_by_ratio(z) < b:
                return hypergeometric_1F1_small_a_negative_b_by_ratio(a, b, z, log_scaling)
            if b > -1.0 and b < -0.5:
                first = hypergeometric_1F1_imp_2(a, b + 2.0, z)
                second = hypergeometric_1F1_imp_2(a, b + 1.0, z)
                return apply_recurrence_relation_backward(hypergeometric_1F1_recurrence_small_b_coefficients(a, b, z, 1), 1, first, second, None, None)
            r4 = hypergeometric_1F1_AS_13_3_6(b_minus_a, b, -z, a, log_scaling)
            scale3 = lltrunc_2(z)
            log_scaling[0][log_scaling[1]] += scale3
            return r4 * _exp(z - float(scale3))
    if hypergeometric_1F1_asym_region(a, b, z):
        saved_scale = log_scaling[0][log_scaling[1]]
        try:
            return hypergeometric_1F1_asym_large_z_series(a, b, z, log_scaling)
        except _evaluation_error:
            pass
        log_scaling[0][log_scaling[1]] = saved_scale
    if (abs(_div(a * z, b)) < 3.5 and abs(z * 100.0) < abs(b)) and (abs(a) > 0.01 or b < -5.0):
        return hypergeometric_1F1_rational(a, b, z)
    if hypergeometric_1F1_need_kummer_reflection(a, b, z):
        if a == 1.0:
            return hypergeometric_1F1_pade(b, z)
        if b < 0.0 and _floor(b) == b:
            if a > -50.0:
                return hypergeometric_1F1_generic_series(a, b, z, log_scaling, function_56())
            return hypergeometric_1F1_imp(a, float_next_2(b), z, log_scaling)
        scaling2 = lltrunc_3(z)
        r5 = _exp(z - float(scaling2)) * hypergeometric_1F1_imp(b_minus_a, b, -z, log_scaling)
        log_scaling[0][log_scaling[1]] += scaling2
        return r5
    series_is_divergent = _div((a + 1.0) * z, b + 1.0) < -1.0
    if ((series_is_divergent and a < 0.0) and b < 0.0) and a > -1.0:
        series_is_divergent = False
    if ((not series_is_divergent and a < 0.0) and b < 0.0) and b > a:
        convergence_point = _sqrt((a - 1.0) * (a - b)) - a
        if -b < convergence_point:
            n = -_floor(b)
            series_is_divergent = _div((a + n) * z, (b + n) * n) < -1.0
    elif (not series_is_divergent and b < 0.0) and a > 0.0:
        series_is_divergent = True
    if ((series_is_divergent and b < -1.0) and b > -5.0) and a > b:
        series_is_divergent = False
    if series_is_divergent:
        if (a < 0.0 and _floor(a) == a) and -a < 1000000.0:
            return hypergeometric_1F1_backward_recurrence_for_negative_a(a, b, z, function_56(), log_scaling)
        if b > 0.0:
            z_limit = abs(_div(2.0 * a - b, _sqrt(abs(a))))
            if z < z_limit and hypergeometric_1F1_is_tricomi_viable_positive_b(a, b, z):
                return hypergeometric_1F1_AS_13_3_7_tricomi(a, b, z, log_scaling)
        else:
            if a < 0.0:
                z_limit2 = abs(_div(2.0 * a - b, _sqrt(abs(a))))
                if ((z < z_limit2 or a > -500.0) and (b > -500.0 or b - 2.0 * a > 0.0)) and z < -a:
                    if not ((a < b and z > -b) or z > z_limit2):
                        return hypergeometric_1F1_AS_13_3_7_tricomi(a, b, z, log_scaling)
                    if b > -1.0:
                        return hypergeometric_1F1_AS_13_3_7_tricomi(a, b, z, log_scaling)
        return hypergeometric_1F1_divergent_fallback(a, b, z, log_scaling)
    if hypergeometric_1F1_is_13_3_6_region(b_minus_a, b, -z):
        return hypergeometric_1F1_AS_13_3_6(a, b, z, b_minus_a, log_scaling)
    if (a > 0.0 and b > 0.0) and a * z > 50.0:
        return hypergeometric_1F1_large_abz(a, b, z, log_scaling)
    if b < 0.0:
        return hypergeometric_1F1_checked_series_impl(a, b, z, log_scaling)
    return hypergeometric_1F1_generic_series(a, b, z, log_scaling, function_56())
def hypergeometric_1F1_imp_2(a, b, z):
    log_scaling = [0]
    result = hypergeometric_1F1_imp(a, b, z, (log_scaling, 0))
    while not _isinf(result) and log_scaling[0] > max_scaling():
        result *= max_scale_factor()
        log_scaling[0] -= max_scaling()
    while log_scaling[0] < -max_scaling():
        result = _div(result, max_scale_factor())
        log_scaling[0] += max_scaling()
    if log_scaling[0] != 0:
        result *= _exp(float(log_scaling[0]))
    return result
def log_hypergeometric_1F1_imp(a, b, z, sign):
    log_scaling = [0]
    result = hypergeometric_1F1_imp(a, b, z, (log_scaling, 0))
    if sign is not None:
        sign[0][sign[1]] = -1 if result < 0.0 else 1
    result = _log(abs(result)) + float(log_scaling[0])
    return result
def hypergeometric_1F1_regularized_imp(a, b, z):
    log_scaling = [0]
    result = hypergeometric_1F1_imp(a, b, z, (log_scaling, 0))
    result_sign = [1]
    scale = float(log_scaling[0]) - lgamma(b, (result_sign, 0))
    while scale > max_scaling_2():
        if abs(result) > 1.0 and _div(abs(1.7976931348623157e+308), result) <= max_scale_factor_2():
            return _raise_overflow_error('hypergeometric_1F1_regularized', None)
        result *= max_scale_factor_2()
        scale -= max_scaling_2()
    while scale < -max_scaling_2():
        result = _div(result, max_scale_factor_2())
        scale += max_scaling_2()
    if scale != 0.0:
        scale = _exp(scale)
        if (scale > 1.0 and abs(result) > 1.0) and abs(_div(1.7976931348623157e+308, result)) <= scale:
            return _raise_overflow_error('hypergeometric_1F1_regularized', None)
        result *= scale
    return result * float(result_sign[0])
def hypergeometric_1F1(a, b, z):
    return checked_narrowing_cast(hypergeometric_1F1_imp_2(a, b, z), 'boost::math::hypergeometric_1F1<%1%>(%1%,%1%,%1%)')
def hypergeometric_1F1_2(a, b, z):
    return hypergeometric_1F1(a, b, z)
def hypergeometric_1F1_regularized(a, b, z):
    return checked_narrowing_cast(hypergeometric_1F1_regularized_imp(a, b, z), 'boost::math::hypergeometric_1F1<%1%>(%1%,%1%,%1%)')
def hypergeometric_1F1_regularized_2(a, b, z):
    return hypergeometric_1F1_regularized(a, b, z)
def log_hypergeometric_1F1(a, b, z):
    return checked_narrowing_cast(log_hypergeometric_1F1_imp(a, b, z, None), 'boost::math::hypergeometric_1F1<%1%>(%1%,%1%,%1%)')
def log_hypergeometric_1F1_2(a, b, z):
    return log_hypergeometric_1F1(a, b, z)

# names of other modules; imported last because the modules refer to each other
from ..policies.error_handling import checked_narrowing_cast
from ..special_functions.detail.hypergeometric_1F1_bessel import hypergeometric_1F1_AS_13_3_6, hypergeometric_1F1_AS_13_3_7_tricomi, hypergeometric_1F1_is_tricomi_viable_positive_b
from ..special_functions.detail.hypergeometric_1F1_by_ratios import hypergeometric_1F1_from_function_ratio_negative_ab, hypergeometric_1F1_from_function_ratio_negative_b_2, hypergeometric_1F1_from_function_ratio_negative_b_forwards
from ..special_functions.detail.hypergeometric_1F1_large_abz import hypergeometric_1F1_large_abz
from ..special_functions.detail.hypergeometric_1F1_negative_b_regions import hypergeometric_1F1_negative_b_recurrence_region
from ..special_functions.detail.hypergeometric_1F1_recurrence import hypergeometric_1F1_backward_recurrence_for_negative_a, hypergeometric_1F1_backwards_recursion_on_b_for_negative_a, hypergeometric_1F1_recurrence_small_b_coefficients
from ..special_functions.detail.hypergeometric_1F1_small_a_negative_b_by_ratio import hypergeometric_1F1_small_a_negative_b_by_ratio, max_b_for_1F1_small_a_negative_b_by_ratio
from ..special_functions.detail.hypergeometric_asym import hypergeometric_1F1_asym_large_z_series, hypergeometric_1F1_asym_region
from ..special_functions.detail.hypergeometric_pFq_checked_series import hypergeometric_1F1_checked_series_impl
from ..special_functions.detail.hypergeometric_pade import hypergeometric_1F1_pade
from ..special_functions.detail.hypergeometric_rational import hypergeometric_1F1_rational
from ..special_functions.detail.hypergeometric_series import hypergeometric_1F1_generic_series
from ..special_functions.expm1 import expm1
from ..special_functions.gamma import gamma_q, lgamma
from ..special_functions.next import float_next_2
from ..special_functions.trunc import lltrunc_2, lltrunc_3
from ..tools.precision import log_max_value
from ..tools.recurrence import apply_recurrence_relation_backward
