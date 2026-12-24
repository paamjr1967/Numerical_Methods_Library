"""Translated from cblas/dtbsv.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _fdiv

def cblas_dtbsv(order, Uplo, TransA, Diag, N, K, A, lda, X, incX):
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
    if K < 0:
        pos = 6
    if lda < (1 if 1 > K + 1 else K + 1):
        pos = 8
    if incX == 0:
        pos = 10
    if pos:
        cblas_xerbla(pos, 'cblas/source_tbsv_r.h', '')
    if N == 0:
        return
    if (order == 101 and Trans == 111) and Uplo == 121 or ((order == 102 and Trans == 112) and Uplo == 122):
        ix = (0 if incX > 0 else (N - 1) * -incX) + incX * (N - 1)
        for i in range(N - 1, -1, -1):
            tmp = X_b[X_o + ix]
            j_min = i + 1
            j_max = N if N < i + K + 1 else i + K + 1
            jx = (0 if incX > 0 else (N - 1) * -incX) + j_min * incX
            for j in range(j_min, j_max):
                Aij = A_b[A_o + (lda * i + (j - i))]
                tmp -= Aij * X_b[X_o + jx]
                jx += incX
            if nonunit:
                X_b[X_o + ix] = _fdiv(tmp, A_b[A_o + (lda * i + 0)])
            else:
                X_b[X_o + ix] = tmp
            ix -= incX
    elif (order == 101 and Trans == 111) and Uplo == 122 or ((order == 102 and Trans == 112) and Uplo == 121):
        ix = 0 if incX > 0 else (N - 1) * -incX
        for i in range(N):
            tmp = X_b[X_o + ix]
            j_min = i - K if i > K else 0
            j_max = i
            jx = (0 if incX > 0 else (N - 1) * -incX) + j_min * incX
            for j in range(j_min, j_max):
                Aij = A_b[A_o + (lda * i + (K + j - i))]
                tmp -= Aij * X_b[X_o + jx]
                jx += incX
            if nonunit:
                X_b[X_o + ix] = _fdiv(tmp, A_b[A_o + (lda * i + K)])
            else:
                X_b[X_o + ix] = tmp
            ix += incX
    elif (order == 101 and Trans == 112) and Uplo == 121 or ((order == 102 and Trans == 111) and Uplo == 122):
        ix = 0 if incX > 0 else (N - 1) * -incX
        for i in range(N):
            tmp = X_b[X_o + ix]
            j_min = 0 if K > i else i - K
            j_max = i
            jx = (0 if incX > 0 else (N - 1) * -incX) + j_min * incX
            for j in range(j_min, j_max):
                Aji = A_b[A_o + (i - j + lda * j)]
                tmp -= Aji * X_b[X_o + jx]
                jx += incX
            if nonunit:
                X_b[X_o + ix] = _fdiv(tmp, A_b[A_o + (0 + lda * i)])
            else:
                X_b[X_o + ix] = tmp
            ix += incX
    elif (order == 101 and Trans == 112) and Uplo == 122 or ((order == 102 and Trans == 111) and Uplo == 121):
        ix = (0 if incX > 0 else (N - 1) * -incX) + (N - 1) * incX
        for i in range(N - 1, -1, -1):
            tmp = X_b[X_o + ix]
            j_min = i + 1
            j_max = N if N < i + K + 1 else i + K + 1
            jx = (0 if incX > 0 else (N - 1) * -incX) + j_min * incX
            for j in range(j_min, j_max):
                Aji = A_b[A_o + (K + i - j + lda * j)]
                tmp -= Aji * X_b[X_o + jx]
                jx += incX
            if nonunit:
                X_b[X_o + ix] = _fdiv(tmp, A_b[A_o + (K + lda * i)])
            else:
                X_b[X_o + ix] = tmp
            ix -= incX
    else:
        cblas_xerbla(0, 'cblas/source_tbsv_r.h', 'unrecognized operation')
from .._err import cblas_xerbla
