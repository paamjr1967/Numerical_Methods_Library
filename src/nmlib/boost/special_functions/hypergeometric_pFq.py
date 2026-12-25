"""hypergeometric_pFq

Copyright 2018 John Maddock

Translated from boost/math/special_functions/hypergeometric_pFq.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

_function_58 = None
def function_58():
    global _function_58
    if _function_58 is None:
        _function_58 = 'boost::math::hypergeometric_pFq<%1%>(%1%,%1%,%1%)'
    return _function_58
def hypergeometric_pFq(aj, bj, z, p_abs_error):
    scale = [0]
    r = hypergeometric_pFq_checked_series_impl(aj, bj, z, iteration_terminator(1000000), (scale, 0))
    if float(scale[0]) > log_max_value():
        return float(-1 if r[0] < 0.0 else 1) * _raise_overflow_error(function_58(), None)
    mul = _exp(float(scale[0]))
    if abs(r[0]) > 1.0:
        if _div(1.7976931348623157e+308, abs(r[0])) < mul:
            return float(-1 if r[0] < 0.0 else 1) * _raise_overflow_error(function_58(), None)
    r[0] *= mul
    r[1] *= mul
    if p_abs_error is not None:
        p_abs_error[0][p_abs_error[1]] = r[1] * 2.220446049250313e-16
    elif r[0] != 0.0 and not (r[1] * 2.220446049250313e-16 <= 1.4901161193847656e-08 * abs(r[0])):
        return _raise_evaluation_error(function_58(), 'Cancellation is so severe that fewer than half the digits in the result are correct, last result was %1%', r[0])
    return checked_narrowing_cast(r[0], function_58())
def hypergeometric_pFq_2(aj, bj, z, p_abs_error):
    return hypergeometric_pFq(aj, bj, z, p_abs_error)

# names of other modules; imported last because the modules refer to each other
from ..policies.error_handling import checked_narrowing_cast
from ..special_functions.detail.hypergeometric_pFq_checked_series import hypergeometric_pFq_checked_series_impl, iteration_terminator
from ..tools.precision import log_max_value
