"""fibonacci

Copyright 2020, Madhur Chauhan

Translated from boost/math/special_functions/fibonacci.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def unchecked_fibonacci(n):
    if n <= 2:
        return (0 if n == 0 else 1) & 0xffffffffffffffff
    mask = 1
    ct = 1
    while ct != 64 and (mask << 1) & 0xffffffffffffffff <= n:
        ct += 1
        mask = (mask << 1) & 0xffffffffffffffff
    a = 1
    b = 1
    mask = mask >> 1
    while mask != 0:
        t1 = a * a
        a = (2 * a * b - t1) & 0xffffffffffffffff
        b = b * b + t1
        if (mask & n) != 0:
            t1 = b
            b = b + a
            a = t1
        mask = mask >> 1
    return a
def fibonacci(n):
    if n > 20 and float(n) * 0.6942419136306173 - 1.160964047443681 > 64.0:
        return _raise_overflow_error('boost::math::fibonacci<%1%>(unsigned long long)', 'Possible overflow detected.')
    return unchecked_fibonacci(n)
def fibonacci_2(n):
    return fibonacci(n)
