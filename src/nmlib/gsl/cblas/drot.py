"""Translated from cblas/drot.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _N

def cblas_drot(N, X, incX, Y, incY, c, s):
    X_b, X_o = X or _N
    Y_b, Y_o = Y or _N
    ix = 0 if incX > 0 else (N - 1) * -incX
    iy = 0 if incY > 0 else (N - 1) * -incY
    for i in range(N):
        x = X_b[X_o + ix]
        y = Y_b[Y_o + iy]
        X_b[X_o + ix] = c * x + s * y
        Y_b[Y_o + iy] = -s * x + c * y
        ix += incX
        iy += incY
