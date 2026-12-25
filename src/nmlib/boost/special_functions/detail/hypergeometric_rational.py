"""hypergeometric_rational

Copyright 2014 Anton Bikineev
Copyright 2014 Christopher Kormanyos
Copyright 2014 John Maddock
Copyright 2014 Paul Bristow

Translated from boost/math/special_functions/detail/hypergeometric_rational.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *

def hypergeometric_1F1_rational(ap, cp, zp):
    z = -zp
    z2 = z/2.0
    ct1 = ap * _div(z, cp)
    ct2 = _div(z2, 1.0 + cp)
    xn3 = 0.0
    xn2 = 1.0
    xn1 = 2.0
    xn0 = 3.0
    b1 = 1.0
    a1 = 1.0
    b2 = 1.0 + (1.0 + ap) * _div(z2, cp)
    a2 = b2 - ct1
    b3 = 1.0 + (2.0 + b2) * ((2.0 + ap)/3.0 * ct2)
    a3 = b3 - (1.0 + ct2) * ct1
    ct1 = 3.0
    max_iterations = 1000000
    a4 = 0.0
    b4 = 0.0
    result = 0.0
    prev_result = _div(a3, b3)
    for k in range(2, 1000000):
        ct2 = _div(_div(z2, ct1), cp + xn1)
        g1 = 1.0 + ct2 * (xn2 - ap)
        ct2 *= _div(ap + xn1, cp + xn2)
        g2 = ct2 * (cp - xn1 + _div(ap + xn0, ct1 + 2.0) * z2)
        g3 = ct2 * z2 * _div(_div(_div(z2, ct1), ct1 - 2.0) * (ap + xn2), cp + xn3) * (ap - xn2)
        b4 = g1 * b3 + g2 * b2 + g3 * b1
        a4 = g1 * a3 + g2 * a2 + g3 * a1
        prev_result = result
        result = _div(a4, b4)
        if abs(result) * 2.220446049250313e-16 > _div(abs(result - prev_result), abs(result)):
            break
        b1 = b2
        b2 = b3
        b3 = b4
        a1 = a2
        a2 = a3
        a3 = a4
        xn3 = xn2
        xn2 = xn1
        xn1 = xn0
        xn0 += 1.0
        ct1 += 2.0
    return result
