"""Translated from cblas/dsymv.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _N

def cblas_dsymv(order, Uplo, N, alpha, A, lda, X, incX, beta, Y, incY):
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
    if lda < (1 if 1 > N else N):
        pos = 6
    if incX == 0:
        pos = 8
    if incY == 0:
        pos = 11
    if pos:
        cblas_xerbla(pos, 'cblas/source_symv.h', '')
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
            temp1 = alpha * X_b[X_o + ix]
            temp2 = 0.0
            j_min = i + 1
            j_max = N
            jx = (0 if incX > 0 else (N - 1) * -incX) + j_min * incX
            jy = (0 if incY > 0 else (N - 1) * -incY) + j_min * incY
            Y_b[Y_o + iy] += temp1 * A_b[A_o + (lda * i + i)]
            for j in range(j_min, j_max):
                Y_b[Y_o + jy] += temp1 * A_b[A_o + (lda * i + j)]
                temp2 += X_b[X_o + jx] * A_b[A_o + (lda * i + j)]
                jx += incX
                jy += incY
            Y_b[Y_o + iy] += alpha * temp2
            ix += incX
            iy += incY
    elif order == 101 and Uplo == 122 or (order == 102 and Uplo == 121):
        ix = (0 if incX > 0 else (N - 1) * -incX) + (N - 1) * incX
        iy = (0 if incY > 0 else (N - 1) * -incY) + (N - 1) * incY
        for i in range(N - 1, -1, -1):
            temp1 = alpha * X_b[X_o + ix]
            temp2 = 0.0
            j_min = 0
            j_max = i
            jx = (0 if incX > 0 else (N - 1) * -incX) + j_min * incX
            jy = (0 if incY > 0 else (N - 1) * -incY) + j_min * incY
            Y_b[Y_o + iy] += temp1 * A_b[A_o + (lda * i + i)]
            for j in range(j_min, j_max):
                Y_b[Y_o + jy] += temp1 * A_b[A_o + (lda * i + j)]
                temp2 += X_b[X_o + jx] * A_b[A_o + (lda * i + j)]
                jx += incX
                jy += incY
            Y_b[Y_o + iy] += alpha * temp2
            ix -= incX
            iy -= incY
    else:
        cblas_xerbla(0, 'cblas/source_symv.h', 'unrecognized operation')
from .._err import cblas_xerbla
