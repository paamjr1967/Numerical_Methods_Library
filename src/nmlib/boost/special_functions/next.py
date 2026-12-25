"""next

(C) Copyright John Maddock 2008.

Translated from boost/math/special_functions/next.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _fpclassify, _isfinite, _own_float_distance_by_bits, _sign

_function_77 = None
def function_77():
    global _function_77
    if _function_77 is None:
        _function_77 = 'float_next<%1%>(%1%)'
    return _function_77
_function_78 = None
def function_78():
    global _function_78
    if _function_78 is None:
        _function_78 = 'float_prior<%1%>(%1%)'
    return _function_78
_function_79 = None
def function_79():
    global _function_79
    if _function_79 is None:
        _function_79 = 'float_advance<%1%>(%1%, int)'
    return _function_79
_function_80 = None
def function_80():
    global _function_80
    if _function_80 is None:
        _function_80 = 'float_distance<%1%>(%1%, %1%)'
    return _function_80
_val = None
def val():
    global _val
    if _val is None:
        _val = calc_min_shifted()
    return _val
def normalize_value(val):
    return val
def get_smallest_value():
    return 2.2250738585072014e-308 if (0 & 32832) != 0 else 5e-324
def get_smallest_value_2():
    return get_smallest_value()
def calc_min_shifted():
    return _ldexp(2.2250738585072014e-308, 54)
def get_min_shift_value():
    return val()
def float_next_imp(val):
    expon = [0]
    fpclass = _fpclassify(val)
    if fpclass == 1:
        if val < 0.0:
            return -1.7976931348623157e+308
        return val
    elif fpclass == 0:
        return _raise_domain_error(function_77(), 'Argument must be finite, but got %1%', val)
    if val >= 1.7976931348623157e+308:
        return _raise_overflow_error(function_77(), None)
    if val == 0.0:
        return get_smallest_value_2()
    if ((fpclass != 3 and fpclass != 2) and abs(val) < get_min_shift_value()) and val != -2.2250738585072014e-308:
        return _ldexp(float_next(_ldexp(val, 106)), -106)
    if -0.5 == _frexp(val, (expon, 0)):
        expon[0] -= 1
    diff = _ldexp(1.0, expon[0] - 53)
    if diff == 0.0:
        diff = get_smallest_value_2()
    return val + diff
def float_next(val):
    return float_next_imp(normalize_value(val))
def float_next_2(val):
    return float_next(val)
def float_prior_imp(val):
    expon = [0]
    fpclass = _fpclassify(val)
    if fpclass == 1:
        if val > 0.0:
            return 1.7976931348623157e+308
        return val
    elif fpclass == 0:
        return _raise_domain_error(function_78(), 'Argument must be finite, but got %1%', val)
    if val <= -1.7976931348623157e+308:
        return -_raise_overflow_error(function_78(), None)
    if val == 0.0:
        return -get_smallest_value_2()
    if ((fpclass != 3 and fpclass != 2) and abs(val) < get_min_shift_value()) and val != 2.2250738585072014e-308:
        return _ldexp(float_prior(_ldexp(val, 106)), -106)
    remain = _frexp(val, (expon, 0))
    if remain == 0.5:
        expon[0] -= 1
    diff = _ldexp(1.0, expon[0] - 53)
    if diff == 0.0:
        diff = get_smallest_value_2()
    return val - diff
def float_prior(val):
    return float_prior_imp(normalize_value(val))
def float_prior_2(val):
    return float_prior(val)
def nextafter(val, direction):
    return float_next(val) if val < direction else (val if val == direction else float_prior(val))
def nextafter_2(val, direction):
    return nextafter(val, direction)
def float_distance_imp(a, b):
    if not _isfinite(a):
        return _raise_domain_error(function_80(), 'Argument a must be finite, but got %1%', a)
    if not _isfinite(b):
        return _raise_domain_error(function_80(), 'Argument b must be finite, but got %1%', b)
    bits_result = [0.0]
    if _own_float_distance_by_bits(a, b, (bits_result, 0)):
        return bits_result[0]
    if a > b:
        return -float_distance(b, a)
    if a == b:
        return 0.0
    if a == 0.0:
        return 1.0 + abs(float_distance(-get_smallest_value_2() if b < 0.0 else get_smallest_value_2(), b))
    if b == 0.0:
        return 1.0 + abs(float_distance(-get_smallest_value_2() if a < 0.0 else get_smallest_value_2(), a))
    if _sign(a) != _sign(b):
        return 2.0 + abs(float_distance(-get_smallest_value_2() if b < 0.0 else get_smallest_value_2(), b)) + abs(float_distance(-get_smallest_value_2() if a < 0.0 else get_smallest_value_2(), a))
    if a < 0.0:
        return float_distance(-b, -a)
    expon = [0]
    _frexp(2.2250738585072014e-308 if _fpclassify(a) == 3 else a, (expon, 0))
    upper = _ldexp(1.0, expon[0])
    result = 0.0
    if b > upper:
        expon2 = [0]
        _frexp(b, (expon2, 0))
        upper2 = _ldexp(0.5, expon2[0])
        result = float_distance_2(upper2, b)
        result += float(expon2[0] - expon[0] - 1) * _ldexp(1.0, 52)
    expon[0] = 53 - expon[0]
    mb = 0.0
    x = 0.0
    y = 0.0
    z = 0.0
    if _fpclassify(a) == 3 or b - a < 2.2250738585072014e-308:
        a2 = _ldexp(a, 53)
        b2 = _ldexp(b, 53)
        mb = -min(_ldexp(upper, 53), b2)
        x = a2 + mb
        z = x - a2
        y = a2 - (x - z) + (mb - z)
        expon[0] -= 53
    else:
        mb = -min(upper, b)
        x = a + mb
        z = x - a
        y = a - (x - z) + (mb - z)
    if x < 0.0:
        x = -x
        y = -y
    result += _ldexp(x, expon[0]) + _ldexp(y, expon[0])
    return result
def float_distance(a, b):
    return float_distance_imp(normalize_value(a), normalize_value(b))
def float_distance_2(a, b):
    return float_distance(a, b)
def float_advance_imp(val, distance):
    fpclass = _fpclassify(val)
    if fpclass == 0 or fpclass == 1:
        return _raise_domain_error(function_79(), 'Argument val must be finite, but got %1%', val)
    if val < 0.0:
        return -float_advance(-val, -distance)
    if distance == 0:
        return val
    if distance == 1:
        return float_next(val)
    if distance == -1:
        return float_prior(val)
    if abs(val) < get_min_shift_value():
        if distance > 0:
            while True:
                val = float_next(val)
                if not (distance := distance - 1) != 0: break
        else:
            while True:
                val = float_prior(val)
                if not (distance := distance + 1) != 0: break
        return val
    expon = [0]
    _frexp(val, (expon, 0))
    limit = _ldexp(0.5 if distance < 0 else 1.0, expon[0])
    limit_distance = float_distance_2(val, limit)
    while abs(limit_distance) < float(abs(distance)):
        distance -= itrunc_3(limit_distance)
        val = limit
        if distance < 0:
            limit = limit/2.0
            expon[0] -= 1
        else:
            limit *= 2.0
            expon[0] += 1
        limit_distance = float_distance_2(val, limit)
        if distance != 0 and limit_distance == 0.0:
            return _raise_evaluation_error(function_79(), 'Internal logic failed while trying to increment floating point value %1%: most likely your FPU is in non-IEEE conforming mode.', val)
    if 0.5 == _frexp(val, (expon, 0)) and distance < 0:
        expon[0] -= 1
    diff = 0.0
    if val != 0.0:
        diff = float(distance) * _ldexp(1.0, expon[0] - 53)
    if diff == 0.0:
        diff = float(distance) * get_smallest_value_2()
    return (val := val + diff)
def float_advance(val, distance):
    return float_advance_imp(normalize_value(val), distance)
def float_advance_2(val, distance):
    return float_advance(val, distance)

# names of other modules; imported last because the modules refer to each other
from ..special_functions.trunc import itrunc_3
