"""Translated from cblas/zswap.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _pn

def cblas_zswap(N, X, incX, Y, incY):
    ix = 0 if incX > 0 else (N - 1) * -incX
    iy = 0 if incY > 0 else (N - 1) * -incY
    for i in range(N):
        tmp_real = (_t1 := _pn(X, 8, 0.0))[0][_t1[1] + 2 * ix]
        tmp_imag = (_t2 := _pn(X, 8, 0.0))[0][_t2[1] + (2 * ix + 1)]
        (_t3 := _pn(X, 8, 0.0))[0][_t3[1] + 2 * ix] = (_t4 := _pn(Y, 8, 0.0))[0][_t4[1] + 2 * iy]
        (_t5 := _pn(X, 8, 0.0))[0][_t5[1] + (2 * ix + 1)] = (_t6 := _pn(Y, 8, 0.0))[0][_t6[1] + (2 * iy + 1)]
        (_t7 := _pn(Y, 8, 0.0))[0][_t7[1] + 2 * iy] = tmp_real
        (_t8 := _pn(Y, 8, 0.0))[0][_t8[1] + (2 * iy + 1)] = tmp_imag
        ix += incX
        iy += incY
