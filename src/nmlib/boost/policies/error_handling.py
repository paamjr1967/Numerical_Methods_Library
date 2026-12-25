"""error_handling

Copyright John Maddock 2007.
Copyright Paul A. Bristow 2007.
Copyright Matt Borland 2024.

Translated from boost/math/policies/error_handling.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def check_overflow(val, result, function):
    if abs(val) > 1.7976931348623157e+308:
        _raise_overflow_error(function, None)
        result[0][result[1]] = val
        return True
    return False
def check_overflow_2(val, result, function):
    re = [val.real]
    im = [val.imag]
    r = check_overflow(val.real, (re, 0), function)
    r = check_overflow(val.imag, (im, 0), function) or r
    result[0][result[1]] = complex(re[0], im[0])
    return r
def check_overflow_3(_a, _a2, _a3):
    return False
def check_underflow(_a, _a2, _a3):
    return False
def check_underflow_2(_a, _a2, _a3):
    return False
def check_denorm(_a, _a2, _a3):
    return False
def check_denorm_2(_a, _a2, _a3):
    return False
def checked_narrowing_cast(val, function):
    result = [0.0]
    if check_overflow(val, (result, 0), function):
        return result[0]
    if check_underflow(val, (result, 0), function):
        return result[0]
    if check_denorm(val, (result, 0), function):
        return result[0]
    return val
def checked_narrowing_cast_2(val, function):
    result = [complex(0.0)]
    if check_overflow_2(val, (result, 0), function):
        return result[0]
    if check_underflow_2(val, (result, 0), function):
        return result[0]
    if check_denorm_2(val, (result, 0), function):
        return result[0]
    return val
def checked_narrowing_cast_3(val, function):
    result = [0.0]
    if check_overflow_3(val, (result, 0), function):
        return result[0]
    if check_underflow(val, (result, 0), function):
        return result[0]
    if check_denorm(val, (result, 0), function):
        return result[0]
    return val
def check_series_iterations(function, max_iter):
    if max_iter >= 1000000:
        _raise_evaluation_error(function, 'Series evaluation exceeded %1% iterations, giving up now.', float(max_iter))
def check_root_iterations(function, max_iter):
    if max_iter >= 200:
        _raise_evaluation_error(function, 'Root finding evaluation exceeded %1% iterations, giving up now.', float(max_iter))
def pair_from_single(val):
    return [val, val]
