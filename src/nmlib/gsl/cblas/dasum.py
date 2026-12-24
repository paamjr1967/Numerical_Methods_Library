"""Translated from cblas/dasum.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _N

def cblas_dasum(N, X, incX):
    X_b, X_o = X or _N
    r = 0.0
    ix = 0
    if incX <= 0:
        return 0.0
    for i in range(N):
        r += abs(X_b[X_o + ix])
        ix += incX
    return r
