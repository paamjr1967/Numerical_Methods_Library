"""Translated from cblas/dsbmv.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _N

def cblas_dsbmv(order, Uplo, N, K, alpha, A, lda, X, incX, beta, Y, incY):
    A_b, A_o = A or _N
    X_b, X_o = X or _N
    Y_b, Y_o = Y or _N
    pos = 0
    if order != 101 and order != 102:
        pos = 1
    if Uplo != 121 and Uplo != 122:
        pos = 2
    if N < 0:
        pos = 3
    if K < 0:
        pos = 4
    if lda < (1 if 1 > K + 1 else K + 1):
        pos = 7
    if incX == 0:
        pos = 9
    if incY == 0:
        pos = 12
    if pos:
        cblas_xerbla(pos, 'cblas/source_sbmv.h', '')
    if N == 0:
        return
    if alpha == 0.0 and beta == 1.0:
        return
    if beta == 0.0:
        iy = 0 if incY > 0 else (N - 1) * -incY
        for i in range(N):
            Y_b[Y_o + iy] = 0.0
            iy += incY
    elif beta != 1.0:
        iy = 0 if incY > 0 else (N - 1) * -incY
        for i in range(N):
            Y_b[Y_o + iy] *= beta
            iy += incY
    if alpha == 0.0:
        return
    if order == 101 and Uplo == 121 or (order == 102 and Uplo == 122):
        ix = 0 if incX > 0 else (N - 1) * -incX
        iy = 0 if incY > 0 else (N - 1) * -incY
        for i in range(N):
            tmp1 = alpha * X_b[X_o + ix]
            tmp2 = 0.0
            j_min = i + 1
            j_max = N if N < i + K + 1 else i + K + 1
            jx = (0 if incX > 0 else (N - 1) * -incX) + j_min * incX
            jy = (0 if incY > 0 else (N - 1) * -incY) + j_min * incY
            Y_b[Y_o + iy] += tmp1 * A_b[A_o + (0 + i * lda)]
            for j in range(j_min, j_max):
                Aij = A_b[A_o + (j - i + i * lda)]
                Y_b[Y_o + jy] += tmp1 * Aij
                tmp2 += Aij * X_b[X_o + jx]
                jx += incX
                jy += incY
            Y_b[Y_o + iy] += alpha * tmp2
            ix += incX
            iy += incY
    elif order == 101 and Uplo == 122 or (order == 102 and Uplo == 121):
        ix = 0 if incX > 0 else (N - 1) * -incX
        iy = 0 if incY > 0 else (N - 1) * -incY
        for i in range(N):
            tmp1 = alpha * X_b[X_o + ix]
            tmp2 = 0.0
            j_min = i - K if i > K else 0
            j_max = i
            jx = (0 if incX > 0 else (N - 1) * -incX) + j_min * incX
            jy = (0 if incY > 0 else (N - 1) * -incY) + j_min * incY
            for j in range(j_min, j_max):
                Aij = A_b[A_o + (K - i + j + i * lda)]
                Y_b[Y_o + jy] += tmp1 * Aij
                tmp2 += Aij * X_b[X_o + jx]
                jx += incX
                jy += incY
            Y_b[Y_o + iy] += tmp1 * A_b[A_o + (K + i * lda)] + alpha * tmp2
            ix += incX
            iy += incY
    else:
        cblas_xerbla(0, 'cblas/source_sbmv.h', 'unrecognized operation')
from .._err import cblas_xerbla
