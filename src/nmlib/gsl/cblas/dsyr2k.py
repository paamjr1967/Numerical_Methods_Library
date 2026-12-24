"""Translated from cblas/dsyr2k.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _N

def cblas_dsyr2k(Order, Uplo, Trans, N, K, alpha, A, lda, B, ldb, beta, C, ldc):
    A_b, A_o = A or _N
    B_b, B_o = B or _N
    C_b, C_o = C or _N
    pos = 0
    __dim = 0
    if Order == 101:
        if Trans == 111:
            __dim = K
        else:
            __dim = N
    elif Trans == 111:
        __dim = N
    else:
        __dim = K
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
    if lda < (1 if 1 > __dim else __dim):
        pos = 8
    if ldb < (1 if 1 > __dim else __dim):
        pos = 11
    if ldc < (1 if 1 > N else N):
        pos = 14
    if pos:
        cblas_xerbla(pos, 'cblas/source_syr2k_r.h', '')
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
                    temp += A_b[A_o + (i * lda + k)] * B_b[B_o + (j * ldb + k)] + B_b[B_o + (i * ldb + k)] * A_b[A_o + (j * lda + k)]
                C_b[C_o + (i * ldc + j)] += alpha * temp
    elif uplo == 121 and trans == 112:
        for k in range(K):
            for i in range(N):
                temp1 = alpha * A_b[A_o + (k * lda + i)]
                temp2 = alpha * B_b[B_o + (k * ldb + i)]
                for j in range(i, N):
                    C_b[C_o + (i * lda + j)] += temp1 * B_b[B_o + (k * ldb + j)] + temp2 * A_b[A_o + (k * lda + j)]
    elif uplo == 122 and trans == 111:
        for i in range(N):
            for j in range(i + 1):
                temp = 0.0
                for k in range(K):
                    temp += A_b[A_o + (i * lda + k)] * B_b[B_o + (j * ldb + k)] + B_b[B_o + (i * ldb + k)] * A_b[A_o + (j * lda + k)]
                C_b[C_o + (i * ldc + j)] += alpha * temp
    elif uplo == 122 and trans == 112:
        for k in range(K):
            for i in range(N):
                temp1 = alpha * A_b[A_o + (k * lda + i)]
                temp2 = alpha * B_b[B_o + (k * ldb + i)]
                for j in range(i + 1):
                    C_b[C_o + (i * lda + j)] += temp1 * B_b[B_o + (k * ldb + j)] + temp2 * A_b[A_o + (k * lda + j)]
    else:
        cblas_xerbla(0, 'cblas/source_syr2k_r.h', 'unrecognized operation')
from .._err import cblas_xerbla
