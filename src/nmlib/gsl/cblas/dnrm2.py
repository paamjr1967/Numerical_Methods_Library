"""Translated from cblas/dnrm2.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _fdiv, _sqrt

def cblas_dnrm2(N, X, incX):
    X_b, X_o = X or _N
    scale = 0.0
    ssq = 1.0
    ix = 0
    if N <= 0 or incX <= 0:
        return 0.0
    elif N == 1:
        return abs(X_b[X_o])
    for i in range(N):
        x = X_b[X_o + ix]
        if x != 0.0:
            ax = abs(x)
            if scale < ax:
                ssq = 1.0 + ssq * (scale / ax if ax else _fdiv(scale, ax)) * (scale / ax if ax else _fdiv(scale, ax))
                scale = ax
            else:
                ssq += (ax / scale if scale else _fdiv(ax, scale)) * (ax / scale if scale else _fdiv(ax, scale))
        ix += incX
    return scale * _sqrt(ssq)
