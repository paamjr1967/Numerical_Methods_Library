"""Translated from cblas/dtrmm.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _N

def cblas_dtrmm(Order, Side, Uplo, TransA, Diag, M, N, alpha, A, lda, B, ldb):
    A_b, A_o = A or _N
    B_b, B_o = B or _N
    nonunit = Diag == 131
    pos = 0
    __dim = 0
    if Side == 141:
        __dim = M
    else:
        __dim = N
    if Order != 101 and Order != 102:
        pos = 1
    if Side != 141 and Side != 142:
        pos = 2
    if Uplo != 121 and Uplo != 122:
        pos = 3
    if (TransA != 111 and TransA != 112) and TransA != 113:
        pos = 4
    if Diag != 131 and Diag != 132:
        pos = 5
    if M < 0:
        pos = 6
    if N < 0:
        pos = 7
    if lda < (1 if 1 > __dim else __dim):
        pos = 10
    if Order == 101:
        if ldb < (1 if 1 > N else N):
            pos = 12
    elif ldb < (1 if 1 > M else M):
        pos = 12
    if pos:
        cblas_xerbla(pos, 'cblas/source_trmm_r.h', '')
    if Order == 101:
        n1 = M
        n2 = N
        side = Side
        uplo = Uplo
        trans = 112 if TransA == 113 else TransA
    else:
        n1 = N
        n2 = M
        side = 142 if Side == 141 else 141
        uplo = 122 if Uplo == 121 else 121
        trans = 112 if TransA == 113 else TransA
    if (side == 141 and uplo == 121) and trans == 111:
        for i in range(n1):
            for j in range(n2):
                temp = 0.0
                if nonunit:
                    temp = A_b[A_o + (i * lda + i)] * B_b[B_o + (i * ldb + j)]
                else:
                    temp = B_b[B_o + (i * ldb + j)]
                for k in range(i + 1, n1):
                    temp += A_b[A_o + (lda * i + k)] * B_b[B_o + (k * ldb + j)]
                B_b[B_o + (ldb * i + j)] = alpha * temp
    elif (side == 141 and uplo == 121) and trans == 112:
        for i in range(n1 - 1, -1, -1):
            for j in range(n2):
                temp = 0.0
                for k in range(i):
                    temp += A_b[A_o + (lda * k + i)] * B_b[B_o + (k * ldb + j)]
                if nonunit:
                    temp += A_b[A_o + (i * lda + i)] * B_b[B_o + (i * ldb + j)]
                else:
                    temp += B_b[B_o + (i * ldb + j)]
                B_b[B_o + (ldb * i + j)] = alpha * temp
    elif (side == 141 and uplo == 122) and trans == 111:
        for i in range(n1 - 1, -1, -1):
            for j in range(n2):
                temp = 0.0
                for k in range(i):
                    temp += A_b[A_o + (lda * i + k)] * B_b[B_o + (k * ldb + j)]
                if nonunit:
                    temp += A_b[A_o + (i * lda + i)] * B_b[B_o + (i * ldb + j)]
                else:
                    temp += B_b[B_o + (i * ldb + j)]
                B_b[B_o + (ldb * i + j)] = alpha * temp
    elif (side == 141 and uplo == 122) and trans == 112:
        for i in range(n1):
            for j in range(n2):
                temp = 0.0
                if nonunit:
                    temp = A_b[A_o + (i * lda + i)] * B_b[B_o + (i * ldb + j)]
                else:
                    temp = B_b[B_o + (i * ldb + j)]
                for k in range(i + 1, n1):
                    temp += A_b[A_o + (lda * k + i)] * B_b[B_o + (k * ldb + j)]
                B_b[B_o + (ldb * i + j)] = alpha * temp
    elif (side == 142 and uplo == 121) and trans == 111:
        for i in range(n1):
            for j in range(n2 - 1, -1, -1):
                temp = 0.0
                for k in range(j):
                    temp += A_b[A_o + (lda * k + j)] * B_b[B_o + (i * ldb + k)]
                if nonunit:
                    temp += A_b[A_o + (j * lda + j)] * B_b[B_o + (i * ldb + j)]
                else:
                    temp += B_b[B_o + (i * ldb + j)]
                B_b[B_o + (ldb * i + j)] = alpha * temp
    elif (side == 142 and uplo == 121) and trans == 112:
        for i in range(n1):
            for j in range(n2):
                temp = 0.0
                if nonunit:
                    temp = A_b[A_o + (j * lda + j)] * B_b[B_o + (i * ldb + j)]
                else:
                    temp = B_b[B_o + (i * ldb + j)]
                for k in range(j + 1, n2):
                    temp += A_b[A_o + (lda * j + k)] * B_b[B_o + (i * ldb + k)]
                B_b[B_o + (ldb * i + j)] = alpha * temp
    elif (side == 142 and uplo == 122) and trans == 111:
        for i in range(n1):
            for j in range(n2):
                temp = 0.0
                if nonunit:
                    temp = A_b[A_o + (j * lda + j)] * B_b[B_o + (i * ldb + j)]
                else:
                    temp = B_b[B_o + (i * ldb + j)]
                for k in range(j + 1, n2):
                    temp += A_b[A_o + (lda * k + j)] * B_b[B_o + (i * ldb + k)]
                B_b[B_o + (ldb * i + j)] = alpha * temp
    elif (side == 142 and uplo == 122) and trans == 112:
        for i in range(n1):
            for j in range(n2 - 1, -1, -1):
                temp = 0.0
                for k in range(j):
                    temp += A_b[A_o + (lda * j + k)] * B_b[B_o + (i * ldb + k)]
                if nonunit:
                    temp += A_b[A_o + (j * lda + j)] * B_b[B_o + (i * ldb + j)]
                else:
                    temp += B_b[B_o + (i * ldb + j)]
                B_b[B_o + (ldb * i + j)] = alpha * temp
    else:
        cblas_xerbla(0, 'cblas/source_trmm_r.h', 'unrecognized operation')
from .._err import cblas_xerbla
