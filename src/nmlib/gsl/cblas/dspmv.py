"""Translated from cblas/dspmv.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _idiv

def cblas_dspmv(order, Uplo, N, alpha, Ap, X, incX, beta, Y, incY):
    Ap_b, Ap_o = Ap or _N
    X_b, X_o = X or _N
    Y_b, Y_o = Y or _N
    pos = 0
    if order != 101 and order != 102:
        pos = 1
    if Uplo != 121 and Uplo != 122:
        pos = 2
    if N < 0:
        pos = 3
    if incX == 0:
        pos = 7
    if incY == 0:
        pos = 10
    if pos:
        cblas_xerbla(pos, 'cblas/source_spmv.h', '')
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
            j_max = N
            jx = (0 if incX > 0 else (N - 1) * -incX) + j_min * incX
            jy = (0 if incY > 0 else (N - 1) * -incY) + j_min * incY
            Y_b[Y_o + iy] += tmp1 * Ap_b[Ap_o + (_idiv((i - 1 + 1) * (2 * N - (i - 1)), 2) + i - i)]
            for j in range(j_min, j_max):
                apk = Ap_b[Ap_o + (_idiv((i - 1 + 1) * (2 * N - (i - 1)), 2) + j - i)]
                Y_b[Y_o + jy] += tmp1 * apk
                tmp2 += apk * X_b[X_o + jx]
                jy += incY
                jx += incX
            Y_b[Y_o + iy] += alpha * tmp2
            ix += incX
            iy += incY
    elif order == 101 and Uplo == 122 or (order == 102 and Uplo == 121):
        ix = 0 if incX > 0 else (N - 1) * -incX
        iy = 0 if incY > 0 else (N - 1) * -incY
        for i in range(N):
            tmp1 = alpha * X_b[X_o + ix]
            tmp2 = 0.0
            j_min = 0
            j_max = i
            jx = (0 if incX > 0 else (N - 1) * -incX) + j_min * incX
            jy = (0 if incY > 0 else (N - 1) * -incY) + j_min * incY
            Y_b[Y_o + iy] += tmp1 * Ap_b[Ap_o + (_idiv(i * (i + 1), 2) + i)]
            for j in range(j_min, j_max):
                apk = Ap_b[Ap_o + (_idiv(i * (i + 1), 2) + j)]
                Y_b[Y_o + jy] += tmp1 * apk
                tmp2 += apk * X_b[X_o + jx]
                jy += incY
                jx += incX
            Y_b[Y_o + iy] += alpha * tmp2
            ix += incX
            iy += incY
    else:
        cblas_xerbla(0, 'cblas/source_spmv.h', 'unrecognized operation')
from .._err import cblas_xerbla
