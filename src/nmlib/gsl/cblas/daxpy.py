"""Translated from cblas/daxpy.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _imod

def cblas_daxpy(N, alpha, X, incX, Y, incY):
    X_b, X_o = X or _N
    Y_b, Y_o = Y or _N
    if alpha == 0.0:
        return
    if incX == 1 and incY == 1:
        m = _imod(N, 4)
        for i in range(m):
            Y_b[Y_o + i] += alpha * X_b[X_o + i]
        i = m
        while i + 3 < N:
            Y_b[Y_o + i] += alpha * X_b[X_o + i]
            Y_b[Y_o + (i + 1)] += alpha * X_b[X_o + (i + 1)]
            Y_b[Y_o + (i + 2)] += alpha * X_b[X_o + (i + 2)]
            Y_b[Y_o + (i + 3)] += alpha * X_b[X_o + (i + 3)]
            i += 4
    else:
        ix = 0 if incX > 0 else (N - 1) * -incX
        iy = 0 if incY > 0 else (N - 1) * -incY
        for i in range(N):
            Y_b[Y_o + iy] += alpha * X_b[X_o + ix]
            ix += incX
            iy += incY
