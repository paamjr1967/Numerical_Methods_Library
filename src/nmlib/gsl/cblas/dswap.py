"""Translated from cblas/dswap.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _N

def cblas_dswap(N, X, incX, Y, incY):
    X_b, X_o = X or _N
    Y_b, Y_o = Y or _N
    ix = 0 if incX > 0 else (N - 1) * -incX
    iy = 0 if incY > 0 else (N - 1) * -incY
    for i in range(N):
        tmp = X_b[X_o + ix]
        X_b[X_o + ix] = Y_b[Y_o + iy]
        Y_b[Y_o + iy] = tmp
        ix += incX
        iy += incY
