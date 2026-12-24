"""Translated from cblas/drotm.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _N

def cblas_drotm(N, X, incX, Y, incY, P):
    X_b, X_o = X or _N
    Y_b, Y_o = Y or _N
    P_b, P_o = P or _N
    i = 0 if incX > 0 else (N - 1) * -incX
    j = 0 if incY > 0 else (N - 1) * -incY
    if P_b[P_o] == -1.0:
        h11 = P_b[P_o + 1]
        h21 = P_b[P_o + 2]
        h12 = P_b[P_o + 3]
        h22 = P_b[P_o + 4]
    elif P_b[P_o] == 0.0:
        h11 = 1.0
        h21 = P_b[P_o + 2]
        h12 = P_b[P_o + 3]
        h22 = 1.0
    elif P_b[P_o] == 1.0:
        h11 = P_b[P_o + 1]
        h21 = -1.0
        h12 = 1.0
        h22 = P_b[P_o + 4]
    elif P_b[P_o] == -2.0:
        return
    else:
        cblas_xerbla(0, 'cblas/source_rotm.h', 'unrecognized value of P[0]')
        return
    for n in range(N):
        w = X_b[X_o + i]
        z = Y_b[Y_o + j]
        X_b[X_o + i] = h11 * w + h12 * z
        Y_b[Y_o + j] = h21 * w + h22 * z
        i += incX
        j += incY
from .._err import cblas_xerbla
