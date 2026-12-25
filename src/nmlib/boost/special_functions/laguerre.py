"""laguerre

(C) Copyright John Maddock 2006.

Translated from boost/math/special_functions/laguerre.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def laguerre_imp(n, x):
    p0 = 1.0
    p1 = 1.0 - x
    if n == 0:
        return p0
    e0 = 0.0
    e1 = two_sum_error(1.0, -x, p1)
    product = two_product().init()
    for c in range(1, n):
        a = float(2 * c + 1) - x
        ea = two_sum_error(float(2 * c + 1), -x, a)
        s1 = [0.0]
        r1 = [0.0]
        s2 = [0.0]
        r2 = [0.0]
        product(a, p1, (s1, 0), (r1, 0))
        product(float(c), p0, (s2, 0), (r2, 0))
        d = s1[0] - s2[0]
        ed = two_sum_error(s1[0], -s2[0], d)
        p2 = _div(d, float(c + 1))
        q = [0.0]
        rq = [0.0]
        product(float(c + 1), p2, (q, 0), (rq, 0))
        rd = d - q[0] - rq[0]
        e2 = _div(a * e1 - float(c) * e0 + rd + ed + r1[0] - r2[0] + ea * p1, float(c + 1))
        p0 = p1
        p1 = p2
        e0 = e1
        e1 = e2
    return p1 + e1
def laguerre(n, x):
    return checked_narrowing_cast(laguerre_imp(n, x), 'boost::math::laguerre<%1%>(unsigned, %1%)')
def laguerre_2(n, m, x):
    return laguerre_4(n, m, x)
def laguerre_3(n, x):
    return laguerre_6(n, x)
def laguerre_next(n, l, x, Pl, Plm1):
    return _div((float(2 * n + l + 1) - x) * Pl - float(n + l) * Plm1, float(n + 1))
def laguerre_imp_2(n, m, x):
    if m == 0:
        return laguerre_6(n, x)
    p0 = 1.0
    if n == 0:
        return p0
    p1 = float(m + 1) - x
    c = 1
    while c < n:
        p0, p1 = p1, p0
        p1 = laguerre_next(c, m, x, p0, p1)
        c += 1
    return p1
def laguerre_4(n, m, x):
    return checked_narrowing_cast(laguerre_imp_2(n, m, x), 'boost::math::laguerre<%1%>(unsigned, unsigned, %1%)')
def laguerre_5(n, m, x):
    return laguerre_2(n, m, x)
def laguerre_6(n, m):
    return laguerre(n, m)

# names of other modules; imported last because the modules refer to each other
from ..policies.error_handling import checked_narrowing_cast
from ..tools.compensated_arithmetic import two_product, two_sum_error
