"""Translated from cblas/dsymm.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _N

def cblas_dsymm(Order, Side, Uplo, M, N, alpha, A, lda, B, ldb, beta, C, ldc):
    A_b, A_o = A or _N
    B_b, B_o = B or _N
    C_b, C_o = C or _N
    pos = 0
    __dimA = 0
    if Side == 141:
        __dimA = M
    else:
        __dimA = N
    if Order != 101 and Order != 102:
        pos = 1
    if Side != 141 and Side != 142:
        pos = 2
    if Uplo != 121 and Uplo != 122:
        pos = 3
    if M < 0:
        pos = 4
    if N < 0:
        pos = 5
    if lda < (1 if 1 > __dimA else __dimA):
        pos = 8
    if Order == 101:
        if ldb < (1 if 1 > N else N):
            pos = 10
        if ldc < (1 if 1 > N else N):
            pos = 13
    elif Order == 102:
        if ldb < (1 if 1 > M else M):
            pos = 10
        if ldc < (1 if 1 > M else M):
            pos = 13
    if pos:
        cblas_xerbla(pos, 'cblas/source_symm_r.h', '')
    if alpha == 0.0 and beta == 1.0:
        return
    if Order == 101:
        n1 = M
        n2 = N
        uplo = Uplo
        side = Side
    else:
        n1 = N
        n2 = M
        uplo = 122 if Uplo == 121 else 121
        side = 142 if Side == 141 else 141
    if beta == 0.0:
        for i in range(n1):
            for j in range(n2):
                C_b[C_o + (ldc * i + j)] = 0.0
    elif beta != 1.0:
        for i in range(n1):
            for j in range(n2):
                C_b[C_o + (ldc * i + j)] *= beta
    if alpha == 0.0:
        return
    if side == 141 and uplo == 121:
        for i in range(n1):
            for j in range(n2):
                temp1 = alpha * B_b[B_o + (ldb * i + j)]
                temp2 = 0.0
                C_b[C_o + (i * ldc + j)] += temp1 * A_b[A_o + (i * lda + i)]
                for k in range(i + 1, n1):
                    Aik = A_b[A_o + (i * lda + k)]
                    C_b[C_o + (k * ldc + j)] += Aik * temp1
                    temp2 += Aik * B_b[B_o + (ldb * k + j)]
                C_b[C_o + (i * ldc + j)] += alpha * temp2
    elif side == 141 and uplo == 122:
        for i in range(n1):
            for j in range(n2):
                temp1 = alpha * B_b[B_o + (ldb * i + j)]
                temp2 = 0.0
                for k in range(i):
                    Aik = A_b[A_o + (i * lda + k)]
                    C_b[C_o + (k * ldc + j)] += Aik * temp1
                    temp2 += Aik * B_b[B_o + (ldb * k + j)]
                C_b[C_o + (i * ldc + j)] += temp1 * A_b[A_o + (i * lda + i)] + alpha * temp2
    elif side == 142 and uplo == 121:
        for i in range(n1):
            for j in range(n2):
                temp1 = alpha * B_b[B_o + (ldb * i + j)]
                temp2 = 0.0
                C_b[C_o + (i * ldc + j)] += temp1 * A_b[A_o + (j * lda + j)]
                for k in range(j + 1, n2):
                    Ajk = A_b[A_o + (j * lda + k)]
                    C_b[C_o + (i * ldc + k)] += temp1 * Ajk
                    temp2 += B_b[B_o + (ldb * i + k)] * Ajk
                C_b[C_o + (i * ldc + j)] += alpha * temp2
    elif side == 142 and uplo == 122:
        for i in range(n1):
            for j in range(n2):
                temp1 = alpha * B_b[B_o + (ldb * i + j)]
                temp2 = 0.0
                for k in range(j):
                    Ajk = A_b[A_o + (j * lda + k)]
                    C_b[C_o + (i * ldc + k)] += temp1 * Ajk
                    temp2 += B_b[B_o + (ldb * i + k)] * Ajk
                C_b[C_o + (i * ldc + j)] += temp1 * A_b[A_o + (j * lda + j)] + alpha * temp2
    else:
        cblas_xerbla(0, 'cblas/source_symm_r.h', 'unrecognized operation')
from .._err import cblas_xerbla
