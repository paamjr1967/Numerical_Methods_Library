"""jacobi

(C) Copyright Nick Thompson 2019.

Translated from boost/math/special_functions/jacobi.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def jacobi(n, alpha, beta, x):
    if n == 0:
        return 1.0
    y0 = 1.0
    y1 = alpha + 1.0 + ((alpha + beta + 2.0) * (x - 1.0))/2.0
    yk = y1
    k = 2.0
    k_max = float(n) * 1.0000000000000002
    while k < k_max:
        denom = 2.0 * k * (k + alpha + beta) * (2.0 * k + alpha + beta - 2.0)
        gamma1 = (2.0 * k + alpha + beta - 1.0) * ((2.0 * k + alpha + beta) * (2.0 * k + alpha + beta - 2.0) * x + alpha * alpha - beta * beta)
        gamma0 = -2.0 * (k + alpha - 1.0) * (k + beta - 1.0) * (2.0 * k + alpha + beta)
        yk = _div(gamma1 * y1 + gamma0 * y0, denom)
        y0 = y1
        y1 = yk
        k += 1.0
    return yk
def jacobi_derivative(n, alpha, beta, x, k):
    if k > n:
        return 0.0
    scale = 1.0
    for j in range(1, k + 1):
        scale *= (alpha + beta + float(n) + float(j))/2.0
    return scale * jacobi((n - k) & 0xffffffff, alpha + float(k), beta + float(k), x)
