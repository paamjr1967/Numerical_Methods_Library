"""Translated from cblas/dtpsv.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _fdiv, _idiv

def cblas_dtpsv(order, Uplo, TransA, Diag, N, Ap, X, incX):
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
        cblas_xerbla(pos, 'cblas/source_tpsv_r.h', '')
    if N == 0:
        return
    if (order == 101 and Trans == 111) and Uplo == 121 or ((order == 102 and Trans == 112) and Uplo == 122):
        ix = (0 if incX > 0 else (N - 1) * -incX) + incX * (N - 1)
        if nonunit:
            X_b[X_o + ix] = _fdiv(X_b[X_o + ix], Ap_b[Ap_o + (_idiv((N - 1 - 1 + 1) * (2 * N - (N - 1 - 1)), 2) + (N - 1) - (N - 1))])
        ix -= incX
        for i in range(N - 1 - 1, -1, -1):
            tmp = X_b[X_o + ix]
            jx = ix + incX
            for j in range(i + 1, N):
                Aij = Ap_b[Ap_o + (_idiv((i - 1 + 1) * (2 * N - (i - 1)), 2) + j - i)]
                tmp -= Aij * X_b[X_o + jx]
                jx += incX
            else:
                j = max(i + 1, N)
            if nonunit:
                X_b[X_o + ix] = _fdiv(tmp, Ap_b[Ap_o + (_idiv((i - 1 + 1) * (2 * N - (i - 1)), 2) + i - i)])
            else:
                X_b[X_o + ix] = tmp
            ix -= incX
    elif (order == 101 and Trans == 111) and Uplo == 122 or ((order == 102 and Trans == 112) and Uplo == 121):
        ix = 0 if incX > 0 else (N - 1) * -incX
        if nonunit:
            X_b[X_o + ix] = X_b[X_o + ix] / Ap_b[Ap_o] if Ap_b[Ap_o] else _fdiv(X_b[X_o + ix], Ap_b[Ap_o])
        ix += incX
        for i in range(1, N):
            tmp = X_b[X_o + ix]
            jx = 0 if incX > 0 else (N - 1) * -incX
            for j in range(i):
                Aij = Ap_b[Ap_o + (_idiv(i * (i + 1), 2) + j)]
                tmp -= Aij * X_b[X_o + jx]
                jx += incX
            else:
                j = max(0, i)
            if nonunit:
                X_b[X_o + ix] = _fdiv(tmp, Ap_b[Ap_o + (_idiv(i * (i + 1), 2) + j)])
            else:
                X_b[X_o + ix] = tmp
            ix += incX
    elif (order == 101 and Trans == 112) and Uplo == 121 or ((order == 102 and Trans == 111) and Uplo == 122):
        ix = 0 if incX > 0 else (N - 1) * -incX
        if nonunit:
            X_b[X_o + ix] = _fdiv(X_b[X_o + ix], Ap_b[Ap_o + (_idiv(0 * (2 * N - -1), 2) + 0 - 0)])
        ix += incX
        for i in range(1, N):
            tmp = X_b[X_o + ix]
            jx = 0 if incX > 0 else (N - 1) * -incX
            for j in range(i):
                Aji = Ap_b[Ap_o + (_idiv((j - 1 + 1) * (2 * N - (j - 1)), 2) + i - j)]
                tmp -= Aji * X_b[X_o + jx]
                jx += incX
            else:
                j = max(0, i)
            if nonunit:
                X_b[X_o + ix] = _fdiv(tmp, Ap_b[Ap_o + (_idiv((i - 1 + 1) * (2 * N - (i - 1)), 2) + i - i)])
            else:
                X_b[X_o + ix] = tmp
            ix += incX
    elif (order == 101 and Trans == 112) and Uplo == 122 or ((order == 102 and Trans == 111) and Uplo == 121):
        ix = (0 if incX > 0 else (N - 1) * -incX) + (N - 1) * incX
        if nonunit:
            X_b[X_o + ix] = _fdiv(X_b[X_o + ix], Ap_b[Ap_o + (_idiv((N - 1) * (N - 1 + 1), 2) + (N - 1))])
        ix -= incX
        for i in range(N - 1 - 1, -1, -1):
            tmp = X_b[X_o + ix]
            jx = ix + incX
            for j in range(i + 1, N):
                Aji = Ap_b[Ap_o + (_idiv(j * (j + 1), 2) + i)]
                tmp -= Aji * X_b[X_o + jx]
                jx += incX
            else:
                j = max(i + 1, N)
            if nonunit:
                X_b[X_o + ix] = _fdiv(tmp, Ap_b[Ap_o + (_idiv(i * (i + 1), 2) + i)])
            else:
                X_b[X_o + ix] = tmp
            ix -= incX
    else:
        cblas_xerbla(0, 'cblas/source_tpsv_r.h', 'unrecognized operation')
from .._err import cblas_xerbla
