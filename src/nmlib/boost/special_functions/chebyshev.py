"""chebyshev

(C) Copyright Nick Thompson 2017.

Translated from boost/math/special_functions/chebyshev.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def chebyshev_next(x, Tn, Tn_1):
    return 2.0 * x * Tn - Tn_1
def expt(p, q):
    r = 1.0
    while q != 0:
        if q % 2 == 1:
            r *= p
            q = (q - 1) & 0xffffffff
        p *= p
        q = q//2
    return r
def chebyshev_imp(n, x):
    T0 = 1.0
    T1 = 0.0
    if x > 1.0:
        return _cosh(float(n) * _acosh(x))
    if x < -1.0:
        if (n & 1) != 0:
            return -_cosh(float(n) * _acosh(-x))
        return _cosh(float(n) * _acosh(-x))
    T1 = x
    if n == 0:
        return T0
    l = 1
    while l < n:
        T0, T1 = T1, T0
        T1 = chebyshev_next(x, T0, T1)
        l += 1
    return T1
def chebyshev_imp_2(n, x):
    T0 = 1.0
    T1 = 0.0
    if x > 1.0 or x < -1.0:
        t = _sqrt(x * x - 1.0)
        return _div(expt(x + t, n + 1) - expt(x - t, n + 1), 2.0 * t)
    T1 = 2.0 * x
    if n == 0:
        return T0
    l = 1
    while l < n:
        T0, T1 = T1, T0
        T1 = chebyshev_next(x, T0, T1)
        l += 1
    return T1
def chebyshev_t(n, x):
    return checked_narrowing_cast(chebyshev_imp(n, x), 'boost::math::chebyshev_t<%1%>(unsigned, %1%)')
def chebyshev_t_2(n, x):
    return chebyshev_t(n, x)
def chebyshev_u(n, x):
    return checked_narrowing_cast(chebyshev_imp_2(n, x), 'boost::math::chebyshev_u<%1%>(unsigned, %1%)')
def chebyshev_u_2(n, x):
    return chebyshev_u(n, x)
def chebyshev_t_prime(n, x):
    if n == 0:
        return 0.0
    return checked_narrowing_cast(float(n) * chebyshev_imp_2((n - 1) & 0xffffffff, x), 'boost::math::chebyshev_t_prime<%1%>(unsigned, %1%)')
def chebyshev_t_prime_2(n, x):
    return chebyshev_t_prime(n, x)
def unchecked_chebyshev_clenshaw_recurrence(c, length, a, b, x):
    t = 0.0
    u = 0.0
    cutoff = 0.6
    if x - a < b - x:
        u = _div(2.0 * (x - a), b - a)
        t = u - 1.0
        if t > -0.6:
            b2 = 0.0
            b1 = c[0][c[1] + (length - 1)]
            j = (length - 2) & 0xffffffffffffffff
            while j >= 1:
                tmp = 2.0 * t * b1 - b2 + c[0][c[1] + j]
                b2 = b1
                b1 = tmp
                j = (j - 1) & 0xffffffffffffffff
            return t * b1 - b2 + c[0][c[1]]/2.0
        b1_2 = c[0][c[1] + (length - 1)]
        d = b1_2
        b2_2 = 0.0
        r = (length - 2) & 0xffffffffffffffff
        while r >= 1:
            d = 2.0 * u * b1_2 - d + c[0][c[1] + r]
            b2_2 = b1_2
            b1_2 = d - b1_2
            r = (r - 1) & 0xffffffffffffffff
        return t * b1_2 - b2_2 + c[0][c[1]]/2.0
    u = _div(-2.0 * (b - x), b - a)
    t = u + 1.0
    if t < 0.6:
        b2_3 = 0.0
        b1_3 = c[0][c[1] + (length - 1)]
        j2 = (length - 2) & 0xffffffffffffffff
        while j2 >= 1:
            tmp2 = 2.0 * t * b1_3 - b2_3 + c[0][c[1] + j2]
            b2_3 = b1_3
            b1_3 = tmp2
            j2 = (j2 - 1) & 0xffffffffffffffff
        return t * b1_3 - b2_3 + c[0][c[1]]/2.0
    b1_4 = c[0][c[1] + (length - 1)]
    d2 = b1_4
    b2_4 = 0.0
    r2 = (length - 2) & 0xffffffffffffffff
    while r2 >= 1:
        d2 = 2.0 * u * b1_4 + d2 + c[0][c[1] + r2]
        b2_4 = b1_4
        b1_4 = d2 + b1_4
        r2 = (r2 - 1) & 0xffffffffffffffff
    return t * b1_4 - b2_4 + c[0][c[1]]/2.0
def chebyshev_clenshaw_recurrence(c, length, a, b, x):
    if x < a or x > b:
        raise _domain_error('x in [a, b] is required.')
    if length < 2:
        if length == 0:
            return 0.0
        return c[0][c[1]]/2.0
    return unchecked_chebyshev_clenshaw_recurrence(c, length, a, b, x)

# names of other modules; imported last because the modules refer to each other
from ..policies.error_handling import checked_narrowing_cast
