"""gegenbauer

(C) Copyright Nick Thompson 2019.
(C) Copyright Matt Borland 2024.

Translated from boost/math/special_functions/gegenbauer.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def gegenbauer(n, lambda_, x):
    if lambda_ <= -0.5:
        raise _domain_error('lambda > -1/2 is required.')
    if n == 0:
        return 1.0
    y0 = 1.0
    y1 = 2.0 * lambda_ * x
    yk = y1
    k = 2.0
    k_max = float(n) * 1.0000000000000002
    gamma = 2.0 * (lambda_ - 1.0)
    while k < k_max:
        yk = (2.0 + _div(gamma, k)) * x * y1 - (1.0 + _div(gamma, k)) * y0
        y0 = y1
        y1 = yk
        k += 1.0
    return yk
def gegenbauer_derivative(n, lambda_, x, k):
    if k > n:
        return 0.0
    gegen = gegenbauer((n - k) & 0xffffffff, lambda_ + float(k), x)
    scale = 1.0
    for j in range(k):
        scale *= 2.0 * lambda_
        lambda_ += 1.0
    return scale * gegen
