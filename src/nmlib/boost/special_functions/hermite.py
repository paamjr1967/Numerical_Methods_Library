"""hermite

(C) Copyright John Maddock 2006.
(C) Copyright Matt Borland 2024.

Translated from boost/math/special_functions/hermite.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def hermite_next(n, x, Hn, Hnm1):
    return 2.0 * x * Hn - float(2 * n) * Hnm1
def hermite_imp(n, x):
    p0 = 1.0
    p1 = 2.0 * x
    if n == 0:
        return p0
    c = 1
    while c < n:
        p0, p1 = p1, p0
        p1 = hermite_next(c, x, p0, p1)
        c += 1
    return p1
def hermite(n, x):
    return checked_narrowing_cast(hermite_imp(n, x), 'boost::math::hermite<%1%>(unsigned, %1%)')
def hermite_2(n, x):
    return hermite(n, x)

# names of other modules; imported last because the modules refer to each other
from ..policies.error_handling import checked_narrowing_cast
