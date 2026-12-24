"""Translated from cblas/zdotc_sub.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _pn

def cblas_zdotc_sub(N, X, incX, Y, incY, result):
    r_real = 0.0
    r_imag = 0.0
    ix = 0 if incX > 0 else (N - 1) * -incX
    iy = 0 if incY > 0 else (N - 1) * -incY
    for i in range(N):
        x_real = (_t1 := _pn(X, 8, 0.0))[0][_t1[1] + 2 * ix]
        x_imag = (_t2 := _pn(X, 8, 0.0))[0][_t2[1] + (2 * ix + 1)]
        y_real = (_t3 := _pn(Y, 8, 0.0))[0][_t3[1] + 2 * iy]
        y_imag = (_t4 := _pn(Y, 8, 0.0))[0][_t4[1] + (2 * iy + 1)]
        r_real += x_real * y_real - -1.0 * x_imag * y_imag
        r_imag += x_real * y_imag + -1.0 * x_imag * y_real
        ix += incX
        iy += incY
    (_t5 := _pn(result, 8, 0.0))[0][_t5[1]] = r_real
    (_t6 := _pn(result, 8, 0.0))[0][_t6[1] + 1] = r_imag
