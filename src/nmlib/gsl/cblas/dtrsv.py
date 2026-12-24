"""Translated from cblas/dtrsv.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _fdiv

def cblas_dtrsv(order, Uplo, TransA, Diag, N, A, lda, X, incX):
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
        cblas_xerbla(pos, 'cblas/source_trsv_r.h', '')
    if N == 0:
        return
    if (order == 101 and Trans == 111) and Uplo == 121 or ((order == 102 and Trans == 112) and Uplo == 122):
        ix = (0 if incX > 0 else (N - 1) * -incX) + incX * (N - 1)
        if nonunit:
            X_b[X_o + ix] = _fdiv(X_b[X_o + ix], A_b[A_o + (lda * (N - 1) + (N - 1))])
        ix -= incX
        for i in range(N - 1 - 1, -1, -1):
            tmp = X_b[X_o + ix]
            jx = ix + incX
            for j in range(i + 1, N):
                Aij = A_b[A_o + (lda * i + j)]
                tmp -= Aij * X_b[X_o + jx]
                jx += incX
            if nonunit:
                X_b[X_o + ix] = _fdiv(tmp, A_b[A_o + (lda * i + i)])
            else:
                X_b[X_o + ix] = tmp
            ix -= incX
    elif (order == 101 and Trans == 111) and Uplo == 122 or ((order == 102 and Trans == 112) and Uplo == 121):
        ix = 0 if incX > 0 else (N - 1) * -incX
        if nonunit:
            X_b[X_o + ix] = _fdiv(X_b[X_o + ix], A_b[A_o + (lda * 0 + 0)])
        ix += incX
        for i in range(1, N):
            tmp = X_b[X_o + ix]
            jx = 0 if incX > 0 else (N - 1) * -incX
            for j in range(i):
                Aij = A_b[A_o + (lda * i + j)]
                tmp -= Aij * X_b[X_o + jx]
                jx += incX
            if nonunit:
                X_b[X_o + ix] = _fdiv(tmp, A_b[A_o + (lda * i + i)])
            else:
                X_b[X_o + ix] = tmp
            ix += incX
    elif (order == 101 and Trans == 112) and Uplo == 121 or ((order == 102 and Trans == 111) and Uplo == 122):
        ix = 0 if incX > 0 else (N - 1) * -incX
        if nonunit:
            X_b[X_o + ix] = _fdiv(X_b[X_o + ix], A_b[A_o + (lda * 0 + 0)])
        ix += incX
        for i in range(1, N):
            tmp = X_b[X_o + ix]
            jx = 0 if incX > 0 else (N - 1) * -incX
            for j in range(i):
                Aji = A_b[A_o + (lda * j + i)]
                tmp -= Aji * X_b[X_o + jx]
                jx += incX
            if nonunit:
                X_b[X_o + ix] = _fdiv(tmp, A_b[A_o + (lda * i + i)])
            else:
                X_b[X_o + ix] = tmp
            ix += incX
    elif (order == 101 and Trans == 112) and Uplo == 122 or ((order == 102 and Trans == 111) and Uplo == 121):
        ix = (0 if incX > 0 else (N - 1) * -incX) + (N - 1) * incX
        if nonunit:
            X_b[X_o + ix] = _fdiv(X_b[X_o + ix], A_b[A_o + (lda * (N - 1) + (N - 1))])
        ix -= incX
        for i in range(N - 1 - 1, -1, -1):
            tmp = X_b[X_o + ix]
            jx = ix + incX
            for j in range(i + 1, N):
                Aji = A_b[A_o + (lda * j + i)]
                tmp -= Aji * X_b[X_o + jx]
                jx += incX
            if nonunit:
                X_b[X_o + ix] = _fdiv(tmp, A_b[A_o + (lda * i + i)])
            else:
                X_b[X_o + ix] = tmp
            ix -= incX
    else:
        cblas_xerbla(0, 'cblas/source_trsv_r.h', 'unrecognized operation')
from .._err import cblas_xerbla
