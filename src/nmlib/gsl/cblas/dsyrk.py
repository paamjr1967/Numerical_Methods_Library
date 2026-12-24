"""Translated from cblas/dsyrk.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _N

def cblas_dsyrk(Order, Uplo, Trans, N, K, alpha, A, lda, beta, C, ldc):
    A_b, A_o = A or _N
    C_b, C_o = C or _N
    pos = 0
    __dimA = 0
    if Order == 101:
        if Trans == 111:
            __dimA = K
        else:
            __dimA = N
    elif Trans == 111:
        __dimA = N
    else:
        __dimA = K
    if Order != 101 and Order != 102:
        pos = 1
    if Uplo != 121 and Uplo != 122:
        pos = 2
    if (Trans != 111 and Trans != 112) and Trans != 113:
        pos = 3
    if N < 0:
        pos = 4
    if K < 0:
        pos = 5
    if lda < (1 if 1 > __dimA else __dimA):
        pos = 8
    if ldc < (1 if 1 > N else N):
        pos = 11
    if pos:
        cblas_xerbla(pos, 'cblas/source_syrk_r.h', '')
    if alpha == 0.0 and beta == 1.0:
        return
    if Order == 101:
        uplo = Uplo
        trans = 112 if Trans == 113 else Trans
    else:
        uplo = 122 if Uplo == 121 else 121
        if Trans == 112 or Trans == 113:
            trans = 111
        else:
            trans = 112
    if beta == 0.0:
        if uplo == 121:
            for i in range(N):
                for j in range(i, N):
                    C_b[C_o + (ldc * i + j)] = 0.0
        else:
            for i in range(N):
                for j in range(i + 1):
                    C_b[C_o + (ldc * i + j)] = 0.0
    elif beta != 1.0:
        if uplo == 121:
            for i in range(N):
                for j in range(i, N):
                    C_b[C_o + (ldc * i + j)] *= beta
        else:
            for i in range(N):
                for j in range(i + 1):
                    C_b[C_o + (ldc * i + j)] *= beta
    if alpha == 0.0:
        return
    if uplo == 121 and trans == 111:
        for i in range(N):
            for j in range(i, N):
                temp = 0.0
                for k in range(K):
                    temp += A_b[A_o + (i * lda + k)] * A_b[A_o + (j * lda + k)]
                C_b[C_o + (i * ldc + j)] += alpha * temp
    elif uplo == 121 and trans == 112:
        for i in range(N):
            for j in range(i, N):
                temp = 0.0
                for k in range(K):
                    temp += A_b[A_o + (k * lda + i)] * A_b[A_o + (k * lda + j)]
                C_b[C_o + (i * ldc + j)] += alpha * temp
    elif uplo == 122 and trans == 111:
        for i in range(N):
            for j in range(i + 1):
                temp = 0.0
                for k in range(K):
                    temp += A_b[A_o + (i * lda + k)] * A_b[A_o + (j * lda + k)]
                C_b[C_o + (i * ldc + j)] += alpha * temp
    elif uplo == 122 and trans == 112:
        for i in range(N):
            for j in range(i + 1):
                temp = 0.0
                for k in range(K):
                    temp += A_b[A_o + (k * lda + i)] * A_b[A_o + (k * lda + j)]
                C_b[C_o + (i * ldc + j)] += alpha * temp
    else:
        cblas_xerbla(0, 'cblas/source_syrk_r.h', 'unrecognized operation')
from .._err import cblas_xerbla
