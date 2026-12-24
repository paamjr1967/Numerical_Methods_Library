"""Translated from cblas/dscal.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _N

def cblas_dscal(N, alpha, X, incX):
    X_b, X_o = X or _N
    ix = 0
    if incX <= 0:
        return
    for i in range(N):
        X_b[X_o + ix] *= alpha
        ix += incX
