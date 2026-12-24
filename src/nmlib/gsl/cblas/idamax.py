"""Translated from cblas/idamax.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _N

def cblas_idamax(N, X, incX):
    X_b, X_o = X or _N
    max_ = 0.0
    ix = 0
    result = 0
    if incX <= 0:
        return 0
    for i in range(N):
        if abs(X_b[X_o + ix]) > max_:
            max_ = abs(X_b[X_o + ix])
            result = i & 18446744073709551615
        ix += incX
    return result
