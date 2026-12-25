"""factorials

Copyright John Maddock 2006, 2010.

Translated from boost/math/special_functions/factorials.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _sign

def factorial(i):
    if i <= 170:
        return unchecked_factorial(i)
    result = tgamma_5(float(i + 1))
    if result > 1.7976931348623157e+308:
        return result
    return _floor(result + 0.5)
def factorial_2(i):
    return factorial(i)
def double_factorial(i):
    if (i & 1) != 0:
        if i < 170:
            n = ((i - 1) & 0xffffffff)//2
            return _ceil(_div(unchecked_factorial(i), _ldexp(1.0, _s32(n)) * unchecked_factorial(n)) - 0.5)
        result = _div(tgamma_5(float(i)/2.0 + 1.0), _sqrt(3.141592653589793))
        if _ldexp(1.7976931348623157e+308, _idiv(-_s32(i + 1), 2)) > result:
            return _ceil(result * _ldexp(1.0, _idiv(_s32(i + 1), 2)) - 0.5)
    else:
        n2 = i//2
        result2 = factorial(n2)
        if _ldexp(1.7976931348623157e+308, -_s32(n2)) > result2:
            return result2 * _ldexp(1.0, _s32(n2))
    return _raise_overflow_error('boost::math::double_factorial<%1%>(unsigned)', None)
def double_factorial_2(i):
    return double_factorial(i)
def rising_factorial_imp(x, n):
    if x < 0.0:
        inv = False
        if n < 0:
            x += float(n)
            n = -n
            inv = True
        result = float(-1 if (n & 1) != 0 else 1) * falling_factorial_2(-x, n & 0xffffffff)
        if inv:
            result = _div(1.0, result)
        return result
    if n == 0:
        return 1.0
    if x == 0.0:
        if n < 0:
            return -tgamma_delta_ratio(x + 1.0, float(-n))
        return 0.0
    if x < 1.0 and x + float(n) < 0.0:
        val = tgamma_delta_ratio(1.0 - x, float(-n))
        return -val if (n & 1) != 0 else val
    return _div(1.0, tgamma_delta_ratio(x, float(n)))
def falling_factorial_imp(x, n):
    if x == 0.0:
        return 0.0
    if x < 0.0:
        return float(-1 if (n & 1) != 0 else 1) * rising_factorial_2(-x, _s32(n))
    if n == 0:
        return 1.0
    if x < 0.5:
        if n > 168:
            t1 = x * falling_factorial_2(x - 1.0, 168)
            t2 = falling_factorial_2(x - 170.0 + 1.0, (((n - 170) & 0xffffffff) + 1) & 0xffffffff)
            if _div(1.7976931348623157e+308, abs(t1)) < abs(t2):
                return float(_sign(t1) * _sign(t2)) * _raise_overflow_error('boost::math::falling_factorial<%1%>', None)
            return t1 * t2
        return x * falling_factorial_2(x - 1.0, (n - 1) & 0xffffffff)
    if x <= float((n - 1) & 0xffffffff):
        xp1 = x + 1.0
        n2 = itrunc(_floor(xp1)) & 0xffffffff
        if float(n2) == xp1:
            return 0.0
        result = tgamma_delta_ratio(xp1, -float(n2))
        x -= float(n2)
        result *= x
        n2 += 1
        if n2 < n:
            result *= falling_factorial_2(x - 1.0, (n - n2) & 0xffffffff)
        return result
    return tgamma_delta_ratio(x + 1.0, -float(n))
def falling_factorial(x, n):
    return falling_factorial_imp(x, n)
def falling_factorial_2(x, n):
    return falling_factorial_imp(x, n)
def rising_factorial(x, n):
    return rising_factorial_imp(x, n)
def rising_factorial_2(x, n):
    return rising_factorial_imp(x, n)

# names of other modules; imported last because the modules refer to each other
from ..special_functions.detail.unchecked_factorial import unchecked_factorial
from ..special_functions.gamma import tgamma_5, tgamma_delta_ratio
from ..special_functions.trunc import itrunc
