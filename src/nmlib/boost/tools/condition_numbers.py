"""condition_numbers

(C) Copyright Nick Thompson 2019.

Translated from boost/math/tools/condition_numbers.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def evaluation_condition_number(f, x):
    fx = f(x)
    if _isnan(fx):
        return _nan
    caught_exception = False
    fp = _nan
    try:
        fp = finite_difference_derivative_6(f, x, None)
    except Exception:
        caught_exception = True
    if _isnan(fp) or caught_exception:
        fp = finite_difference_derivative_7(f, x, None)
        if _isnan(fp):
            eps = 2.220446049250313e-16
            h = -2.0 * _sqrt(2.220446049250313e-16)
            h = make_xph_representable(x, h)
            yh = f(x + h)
            y0 = f(x)
            diff = yh - y0
            fp = _div(diff, h)
            if _isnan(fp):
                return _nan
    if fx == 0.0:
        if x == 0.0 or fp == 0.0:
            return _nan
        return _inf
    return abs(_div(x * fp, fx))

# names of other modules; imported last because the modules refer to each other
from ..differentiation.finite_difference import finite_difference_derivative_6, finite_difference_derivative_7, make_xph_representable
