"""Translated from cblas/zdscal.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _pn

def cblas_zdscal(N, alpha, X, incX):
    ix = 0
    if incX <= 0:
        return
    for i in range(N):
        (_t1 := _pn(X, 8, 0.0))[0][_t1[1] + 2 * ix] *= alpha
        (_t2 := _pn(X, 8, 0.0))[0][_t2[1] + (2 * ix + 1)] *= alpha
        ix += incX
