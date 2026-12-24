"""Translated from cblas/dgemm.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _N

def cblas_dgemm(Order, TransA, TransB, M, N, K, alpha, A, lda, B, ldb, beta, C, ldc):
    C_b, C_o = C or _N
    pos = 0
    __transF = 111
    __transG = 111
    if Order == 101:
        __transF = TransA if TransA != 113 else 112
        __transG = TransB if TransB != 113 else 112
    else:
        __transF = TransB if TransB != 113 else 112
        __transG = TransA if TransA != 113 else 112
    if Order != 101 and Order != 102:
        pos = 1
    if (TransA != 111 and TransA != 112) and TransA != 113:
        pos = 2
    if (TransB != 111 and TransB != 112) and TransB != 113:
        pos = 3
    if M < 0:
        pos = 4
    if N < 0:
        pos = 5
    if K < 0:
        pos = 6
    if Order == 101:
        if __transF == 111:
            if lda < (1 if 1 > K else K):
                pos = 9
        elif lda < (1 if 1 > M else M):
            pos = 9
        if __transG == 111:
            if ldb < (1 if 1 > N else N):
                pos = 11
        elif ldb < (1 if 1 > K else K):
            pos = 11
        if ldc < (1 if 1 > N else N):
            pos = 14
    elif Order == 102:
        if __transF == 111:
            if ldb < (1 if 1 > K else K):
                pos = 11
        elif ldb < (1 if 1 > N else N):
            pos = 11
        if __transG == 111:
            if lda < (1 if 1 > M else M):
                pos = 9
        elif lda < (1 if 1 > K else K):
            pos = 9
        if ldc < (1 if 1 > M else M):
            pos = 14
    if pos:
        cblas_xerbla(pos, 'cblas/source_gemm_r.h', '')
    if alpha == 0.0 and beta == 1.0:
        return
    if Order == 101:
        n1 = M
        n2 = N
        F = A
        ldf = lda
        TransF = 112 if TransA == 113 else TransA
        G = B
        ldg = ldb
        TransG = 112 if TransB == 113 else TransB
    else:
        n1 = N
        n2 = M
        F = B
        ldf = ldb
        TransF = 112 if TransB == 113 else TransB
        G = A
        ldg = lda
        TransG = 112 if TransA == 113 else TransA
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
    if TransF == 111 and TransG == 111:
        for k in range(K):
            for i in range(n1):
                temp = alpha * F[0][F[1] + (ldf * i + k)]
                if temp != 0.0:
                    for j in range(n2):
                        C_b[C_o + (ldc * i + j)] += temp * G[0][G[1] + (ldg * k + j)]
    elif TransF == 111 and TransG == 112:
        for i in range(n1):
            for j in range(n2):
                temp = 0.0
                for k in range(K):
                    temp += F[0][F[1] + (ldf * i + k)] * G[0][G[1] + (ldg * j + k)]
                C_b[C_o + (ldc * i + j)] += alpha * temp
    elif TransF == 112 and TransG == 111:
        for k in range(K):
            for i in range(n1):
                temp = alpha * F[0][F[1] + (ldf * k + i)]
                if temp != 0.0:
                    for j in range(n2):
                        C_b[C_o + (ldc * i + j)] += temp * G[0][G[1] + (ldg * k + j)]
    elif TransF == 112 and TransG == 112:
        for i in range(n1):
            for j in range(n2):
                temp = 0.0
                for k in range(K):
                    temp += F[0][F[1] + (ldf * k + i)] * G[0][G[1] + (ldg * j + k)]
                C_b[C_o + (ldc * i + j)] += alpha * temp
    else:
        cblas_xerbla(0, 'cblas/source_gemm_r.h', 'unrecognized operation')
from .._err import cblas_xerbla
