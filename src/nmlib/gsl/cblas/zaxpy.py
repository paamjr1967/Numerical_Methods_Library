"""Translated from cblas/zaxpy.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _pn

def cblas_zaxpy(N, alpha, X, incX, Y, incY):
    ix = 0 if incX > 0 else (N - 1) * -incX
    iy = 0 if incY > 0 else (N - 1) * -incY
    alpha_real = (_t1 := _pn(alpha, 8, 0.0))[0][_t1[1]]
    alpha_imag = (_t2 := _pn(alpha, 8, 0.0))[0][_t2[1] + 1]
    if abs(alpha_real) == 0.0 and abs(alpha_imag) == 0.0:
        return
    for i in range(N):
        x_real = (_t3 := _pn(X, 8, 0.0))[0][_t3[1] + 2 * ix]
        x_imag = (_t4 := _pn(X, 8, 0.0))[0][_t4[1] + (2 * ix + 1)]
        (_t5 := _pn(Y, 8, 0.0))[0][_t5[1] + 2 * iy] += alpha_real * x_real - alpha_imag * x_imag
        (_t6 := _pn(Y, 8, 0.0))[0][_t6[1] + (2 * iy + 1)] += alpha_real * x_imag + alpha_imag * x_real
        ix += incX
        iy += incY
