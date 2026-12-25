"""relative_difference

(C) Copyright John Maddock 2006, 2015

Translated from boost/math/special_functions/relative_difference.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isnan

def relative_difference(arg_a, arg_b):
    a = arg_a
    b = arg_b
    min_val = 2.2250738585072014e-308
    max_val = 1.7976931348623157e+308
    if _isnan(a) or _isnan(b):
        return max_val
    if abs(b) > max_val:
        if abs(a) > max_val:
            return 0.0 if int(a < 0.0) == int(b < 0.0) else max_val
        return max_val
    elif abs(a) > max_val:
        return max_val
    if (int(a < 0.0) != int(b < 0.0) and a != 0.0) and b != 0.0:
        return max_val
    a = abs(a)
    b = abs(b)
    if a < min_val:
        a = min_val
    if b < min_val:
        b = min_val
    return max(abs(_div(a - b, a)), abs(_div(a - b, b)))
def epsilon_difference(arg_a, arg_b):
    r = relative_difference(arg_a, arg_b)
    if 3.991680619069439e+292 < r:
        return 1.7976931348623157e+308
    return r/2.220446049250313e-16
