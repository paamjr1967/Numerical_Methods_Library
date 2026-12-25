"""hypergeometric_pade

Copyright 2014 Anton Bikineev
Copyright 2014 Christopher Kormanyos
Copyright 2014 John Maddock
Copyright 2014 Paul Bristow

Translated from boost/math/special_functions/detail/hypergeometric_pade.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *

def hypergeometric_1F1_pade(cp, zp):
    z = -zp
    zz = z * z
    b0 = 1.0
    a0 = 1.0
    xi1 = 1.0
    ct1 = cp + 1.0
    cp1 = cp - 1.0
    b1 = 1.0 + _div(z, ct1)
    a1 = b1 - _div(z, cp)
    max_iterations = 1000000
    b2 = 0.0
    a2 = 0.0
    result = 0.0
    prev_result = 0.0
    for k in range(1, 1000000):
        ct2 = ct1 * ct1
        g1 = 1.0 + _div(cp1, ct2 + ct1 + ct1) * z
        g2 = _div(xi1, ct2 - 1.0) * _div(xi1 + cp1, ct2) * zz
        b2 = g1 * b1 + g2 * b0
        a2 = g1 * a1 + g2 * a0
        prev_result = result
        result = _div(a2, b2)
        if abs(result) * 2.220446049250313e-16 > abs(result - prev_result):
            break
        b0 = b1
        b1 = b2
        a0 = a1
        a1 = a2
        ct1 += 2.0
        xi1 += 1.0
    return _div(a2, b2)
