"""Translated from cblas/dsyr2.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _N

def cblas_dsyr2(order, Uplo, N, alpha, X, incX, Y, incY, A, lda):
    X_b, X_o = X or _N
    Y_b, Y_o = Y or _N
    A_b, A_o = A or _N
    pos = 0
    if order != 101 and order != 102:
        pos = 1
    if Uplo != 121 and Uplo != 122:
        pos = 2
    if N < 0:
        pos = 3
    if incX == 0:
        pos = 6
    if incY == 0:
        pos = 8
    if lda < (1 if 1 > N else N):
        pos = 10
    if pos:
        cblas_xerbla(pos, 'cblas/source_syr2.h', '')
    if N == 0:
        return
    if alpha == 0.0:
        return
    if order == 101 and Uplo == 121 or (order == 102 and Uplo == 122):
        ix = 0 if incX > 0 else (N - 1) * -incX
        iy = 0 if incY > 0 else (N - 1) * -incY
        for i in range(N):
            tmp1 = alpha * X_b[X_o + ix]
            tmp2 = alpha * Y_b[Y_o + iy]
            jx = ix
            jy = iy
            for j in range(i, N):
                A_b[A_o + (lda * i + j)] += tmp1 * Y_b[Y_o + jy] + tmp2 * X_b[X_o + jx]
                jx += incX
                jy += incY
            ix += incX
            iy += incY
    elif order == 101 and Uplo == 122 or (order == 102 and Uplo == 121):
        ix = 0 if incX > 0 else (N - 1) * -incX
        iy = 0 if incY > 0 else (N - 1) * -incY
        for i in range(N):
            tmp1 = alpha * X_b[X_o + ix]
            tmp2 = alpha * Y_b[Y_o + iy]
            jx = 0 if incX > 0 else (N - 1) * -incX
            jy = 0 if incY > 0 else (N - 1) * -incY
            for j in range(i + 1):
                A_b[A_o + (lda * i + j)] += tmp1 * Y_b[Y_o + jy] + tmp2 * X_b[X_o + jx]
                jx += incX
                jy += incY
            ix += incX
            iy += incY
    else:
        cblas_xerbla(0, 'cblas/source_syr2.h', 'unrecognized operation')
from .._err import cblas_xerbla
