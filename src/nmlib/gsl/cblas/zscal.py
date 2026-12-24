"""Translated from cblas/zscal.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _pn

def cblas_zscal(N, alpha, X, incX):
    ix = 0
    alpha_real = (_t1 := _pn(alpha, 8, 0.0))[0][_t1[1]]
    alpha_imag = (_t2 := _pn(alpha, 8, 0.0))[0][_t2[1] + 1]
    if incX <= 0:
        return
    for i in range(N):
        x_real = (_t3 := _pn(X, 8, 0.0))[0][_t3[1] + 2 * ix]
        x_imag = (_t4 := _pn(X, 8, 0.0))[0][_t4[1] + (2 * ix + 1)]
        (_t5 := _pn(X, 8, 0.0))[0][_t5[1] + 2 * ix] = x_real * alpha_real - x_imag * alpha_imag
        (_t6 := _pn(X, 8, 0.0))[0][_t6[1] + (2 * ix + 1)] = x_real * alpha_imag + x_imag * alpha_real
        ix += incX
