"""logsumexp

(C) Copyright Matt Borland 2022.

Translated from boost/math/special_functions/logsumexp.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def logsumexp(first, last):
    elem = _max_element(first, last)
    max_val = elem[0][elem[1]]
    arg = 0.0
    while first[1] != last[1]:
        if first[1] != elem[1]:
            arg += _exp(first[0][first[1]] - max_val)
        first = (first[0], first[1] + 1)
    return max_val + _log1p(arg)
def logsumexp_2(c):
    return logsumexp((c, 0), (c, len(c)))
