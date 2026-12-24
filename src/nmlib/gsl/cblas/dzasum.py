"""Translated from cblas/dzasum.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _pn

def cblas_dzasum(N, X, incX):
    r = 0.0
    ix = 0
    if incX <= 0:
        return 0.0
    for i in range(N):
        r += abs((_t1 := _pn(X, 8, 0.0))[0][_t1[1] + 2 * ix]) + abs((_t2 := _pn(X, 8, 0.0))[0][_t2[1] + (2 * ix + 1)])
        ix += incX
    return r
