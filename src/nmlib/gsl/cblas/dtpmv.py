"""Translated from cblas/dtpmv.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _idiv

def cblas_dtpmv(order, Uplo, TransA, Diag, N, Ap, X, incX):
    Ap_b, Ap_o = Ap or _N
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
    if incX == 0:
        pos = 8
    if pos:
        cblas_xerbla(pos, 'cblas/source_tpmv_r.h', '')
    if N == 0:
        return
    if (order == 101 and Trans == 111) and Uplo == 121 or ((order == 102 and Trans == 112) and Uplo == 122):
        ix = 0 if incX > 0 else (N - 1) * -incX
        for i in range(N):
            atmp = Ap_b[Ap_o + (_idiv((i - 1 + 1) * (2 * N - (i - 1)), 2) + i - i)]
            temp = X_b[X_o + ix] * atmp if nonunit else X_b[X_o + ix]
            jx = (0 if incX > 0 else (N - 1) * -incX) + (i + 1) * incX
            for j in range(i + 1, N):
                atmp = Ap_b[Ap_o + (_idiv((i - 1 + 1) * (2 * N - (i - 1)), 2) + j - i)]
                temp += atmp * X_b[X_o + jx]
                jx += incX
            X_b[X_o + ix] = temp
            ix += incX
    elif (order == 101 and Trans == 111) and Uplo == 122 or ((order == 102 and Trans == 112) and Uplo == 121):
        ix = (0 if incX > 0 else (N - 1) * -incX) + (N - 1) * incX
        for i in range(N - 1, -1, -1):
            atmp = Ap_b[Ap_o + (_idiv(i * (i + 1), 2) + i)]
            temp = X_b[X_o + ix] * atmp if nonunit else X_b[X_o + ix]
            jx = 0 if incX > 0 else (N - 1) * -incX
            for j in range(i):
                atmp = Ap_b[Ap_o + (_idiv(i * (i + 1), 2) + j)]
                temp += atmp * X_b[X_o + jx]
                jx += incX
            X_b[X_o + ix] = temp
            ix -= incX
    elif (order == 101 and Trans == 112) and Uplo == 121 or ((order == 102 and Trans == 111) and Uplo == 122):
        ix = (0 if incX > 0 else (N - 1) * -incX) + (N - 1) * incX
        for i in range(N - 1, -1, -1):
            atmp = Ap_b[Ap_o + (_idiv((i - 1 + 1) * (2 * N - (i - 1)), 2) + i - i)]
            temp = X_b[X_o + ix] * atmp if nonunit else X_b[X_o + ix]
            jx = 0 if incX > 0 else (N - 1) * -incX
            for j in range(i):
                atmp = Ap_b[Ap_o + (_idiv((j - 1 + 1) * (2 * N - (j - 1)), 2) + i - j)]
                temp += atmp * X_b[X_o + jx]
                jx += incX
            X_b[X_o + ix] = temp
            ix -= incX
    elif (order == 101 and Trans == 112) and Uplo == 122 or ((order == 102 and Trans == 111) and Uplo == 121):
        ix = 0 if incX > 0 else (N - 1) * -incX
        for i in range(N):
            atmp = Ap_b[Ap_o + (_idiv(i * (i + 1), 2) + i)]
            temp = X_b[X_o + ix] * atmp if nonunit else X_b[X_o + ix]
            jx = (0 if incX > 0 else (N - 1) * -incX) + (i + 1) * incX
            for j in range(i + 1, N):
                atmp = Ap_b[Ap_o + (_idiv(j * (j + 1), 2) + i)]
                temp += atmp * X_b[X_o + jx]
                jx += incX
            X_b[X_o + ix] = temp
            ix += incX
    else:
        cblas_xerbla(0, 'cblas/source_tpmv_r.h', 'unrecognized operation')
from .._err import cblas_xerbla
