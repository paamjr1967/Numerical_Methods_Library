"""Translated from cblas/dtrmv.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _N

def cblas_dtrmv(order, Uplo, TransA, Diag, N, A, lda, X, incX):
    A_b, A_o = A or _N
    X_b, X_o = X or _N
    nonunit = Diag == 131
    Trans = TransA if TransA != 113 else 112
    pos = 0
    if order != 101 and order != 102:
        pos = 1
    if Uplo != 121 and Uplo != 122:
        pos = 2
    if (TransA != 111 and TransA != 112) and TransA != 113:
        pos = 3
    if Diag != 131 and Diag != 132:
        pos = 4
    if N < 0:
        pos = 5
    if lda < (1 if 1 > N else N):
        pos = 7
    if incX == 0:
        pos = 9
    if pos:
        cblas_xerbla(pos, 'cblas/source_trmv_r.h', '')
    if (order == 101 and Trans == 111) and Uplo == 121 or ((order == 102 and Trans == 112) and Uplo == 122):
        ix = 0 if incX > 0 else (N - 1) * -incX
        for i in range(N):
            temp = 0.0
            j_min = i + 1
            j_max = N
            jx = (0 if incX > 0 else (N - 1) * -incX) + j_min * incX
            for j in range(j_min, j_max):
                temp += X_b[X_o + jx] * A_b[A_o + (lda * i + j)]
                jx += incX
            if nonunit:
                X_b[X_o + ix] = temp + X_b[X_o + ix] * A_b[A_o + (lda * i + i)]
            else:
                X_b[X_o + ix] += temp
            ix += incX
    elif (order == 101 and Trans == 111) and Uplo == 122 or ((order == 102 and Trans == 112) and Uplo == 121):
        ix = (0 if incX > 0 else (N - 1) * -incX) + (N - 1) * incX
        for i in range(N - 1, -1, -1):
            temp = 0.0
            j_min = 0
            j_max = i
            jx = (0 if incX > 0 else (N - 1) * -incX) + j_min * incX
            for j in range(j_min, j_max):
                temp += X_b[X_o + jx] * A_b[A_o + (lda * i + j)]
                jx += incX
            if nonunit:
                X_b[X_o + ix] = temp + X_b[X_o + ix] * A_b[A_o + (lda * i + i)]
            else:
                X_b[X_o + ix] += temp
            ix -= incX
    elif (order == 101 and Trans == 112) and Uplo == 121 or ((order == 102 and Trans == 111) and Uplo == 122):
        ix = (0 if incX > 0 else (N - 1) * -incX) + (N - 1) * incX
        for i in range(N - 1, -1, -1):
            temp = 0.0
            j_min = 0
            j_max = i
            jx = (0 if incX > 0 else (N - 1) * -incX) + j_min * incX
            for j in range(j_min, j_max):
                temp += X_b[X_o + jx] * A_b[A_o + (lda * j + i)]
                jx += incX
            if nonunit:
                X_b[X_o + ix] = temp + X_b[X_o + ix] * A_b[A_o + (lda * i + i)]
            else:
                X_b[X_o + ix] += temp
            ix -= incX
    elif (order == 101 and Trans == 112) and Uplo == 122 or ((order == 102 and Trans == 111) and Uplo == 121):
        ix = 0 if incX > 0 else (N - 1) * -incX
        for i in range(N):
            temp = 0.0
            j_min = i + 1
            j_max = N
            jx = (0 if incX > 0 else (N - 1) * -incX) + (i + 1) * incX
            for j in range(j_min, j_max):
                temp += X_b[X_o + jx] * A_b[A_o + (lda * j + i)]
                jx += incX
            if nonunit:
                X_b[X_o + ix] = temp + X_b[X_o + ix] * A_b[A_o + (lda * i + i)]
            else:
                X_b[X_o + ix] += temp
            ix += incX
    else:
        cblas_xerbla(0, 'cblas/source_trmv_r.h', 'unrecognized operation')
from .._err import cblas_xerbla
