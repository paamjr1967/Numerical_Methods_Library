"""Translated from cblas/zcopy.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _pn

def cblas_zcopy(N, X, incX, Y, incY):
    ix = 0 if incX > 0 else (N - 1) * -incX
    iy = 0 if incY > 0 else (N - 1) * -incY
    for i in range(N):
        (_t1 := _pn(Y, 8, 0.0))[0][_t1[1] + 2 * iy] = (_t2 := _pn(X, 8, 0.0))[0][_t2[1] + 2 * ix]
        (_t3 := _pn(Y, 8, 0.0))[0][_t3[1] + (2 * iy + 1)] = (_t4 := _pn(X, 8, 0.0))[0][_t4[1] + (2 * ix + 1)]
        ix += incX
        iy += incY
