"""Translated from cblas/izamax.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _pn

def cblas_izamax(N, X, incX):
    max_ = 0.0
    ix = 0
    result = 0
    if incX <= 0:
        return 0
    for i in range(N):
        a = abs((_t1 := _pn(X, 8, 0.0))[0][_t1[1] + 2 * ix]) + abs((_t2 := _pn(X, 8, 0.0))[0][_t2[1] + (2 * ix + 1)])
        if a > max_:
            max_ = a
            result = i & 18446744073709551615
        ix += incX
    return result
