"""estrin

Copyright Thomas Dybdahl Ahle, Nick Thompson, Matt Borland, John Maddock, 2023

Translated from boost/math/tools/estrin.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def evaluate_polynomial_estrin(coeffs, scratch, z):
    n = len(coeffs)
    if n == 0:
        return complex(0.0)
    for i in range(n//2):
        scratch[i] = coeffs[2 * i] + coeffs[2 * i + 1] * z
    if (n & 1) != 0:
        scratch[n//2] = coeffs[n - 1]
    m = (n + 1)//2
    while m != 1:
        z = z * z
        for i2 in range(m//2):
            scratch[i2] = scratch[2 * i2] + scratch[2 * i2 + 1] * z
        if (m & 1) != 0:
            scratch[m//2] = scratch[m - 1]
        m = (m + 1)//2
    return scratch[0]
def evaluate_polynomial_estrin_2(coeffs, z):
    ds = [0j]*1
    return evaluate_polynomial_estrin(coeffs, ds, z)
def evaluate_polynomial_estrin_3(coeffs, z):
    ds = [0j]*2
    return evaluate_polynomial_estrin(coeffs, ds, z)
def evaluate_polynomial_estrin_4(coeffs, z):
    ds = [0j]*3
    return evaluate_polynomial_estrin(coeffs, ds, z)
def evaluate_polynomial_estrin_5(coeffs, z):
    ds = [0j]*4
    return evaluate_polynomial_estrin(coeffs, ds, z)
def evaluate_polynomial_estrin_6(coeffs, z):
    ds = [0j]*5
    return evaluate_polynomial_estrin(coeffs, ds, z)
