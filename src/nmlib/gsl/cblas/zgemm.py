"""Translated from cblas/zgemm.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _pn

def cblas_zgemm(Order, TransA, TransB, M, N, K, alpha, A, lda, B, ldb, beta, C, ldc):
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
        cblas_xerbla(pos, 'cblas/source_gemm_c.h', '')
    alpha_real = (_t1 := _pn(alpha, 8, 0.0))[0][_t1[1]]
    alpha_imag = (_t2 := _pn(alpha, 8, 0.0))[0][_t2[1] + 1]
    beta_real = (_t3 := _pn(beta, 8, 0.0))[0][_t3[1]]
    beta_imag = (_t4 := _pn(beta, 8, 0.0))[0][_t4[1] + 1]
    if (alpha_real == 0.0 and alpha_imag == 0.0) and (beta_real == 1.0 and beta_imag == 0.0):
        return
    if Order == 101:
        n1 = M
        n2 = N
        F = _pn(A, 8, 0.0)
        ldf = lda
        conjF = -1 if TransA == 113 else 1
        TransF = 111 if TransA == 111 else 112
        G = _pn(B, 8, 0.0)
        ldg = ldb
        conjG = -1 if TransB == 113 else 1
        TransG = 111 if TransB == 111 else 112
    else:
        n1 = N
        n2 = M
        F = _pn(B, 8, 0.0)
        ldf = ldb
        conjF = -1 if TransB == 113 else 1
        TransF = 111 if TransB == 111 else 112
        G = _pn(A, 8, 0.0)
        ldg = lda
        conjG = -1 if TransA == 113 else 1
        TransG = 111 if TransA == 111 else 112
    if beta_real == 0.0 and beta_imag == 0.0:
        for i in range(n1):
            for j in range(n2):
                (_t5 := _pn(C, 8, 0.0))[0][_t5[1] + 2 * (ldc * i + j)] = 0.0
                (_t6 := _pn(C, 8, 0.0))[0][_t6[1] + (2 * (ldc * i + j) + 1)] = 0.0
    elif not (beta_real == 1.0 and beta_imag == 0.0):
        for i in range(n1):
            for j in range(n2):
                Cij_real = (_t7 := _pn(C, 8, 0.0))[0][_t7[1] + 2 * (ldc * i + j)]
                Cij_imag = (_t8 := _pn(C, 8, 0.0))[0][_t8[1] + (2 * (ldc * i + j) + 1)]
                (_t9 := _pn(C, 8, 0.0))[0][_t9[1] + 2 * (ldc * i + j)] = beta_real * Cij_real - beta_imag * Cij_imag
                (_t10 := _pn(C, 8, 0.0))[0][_t10[1] + (2 * (ldc * i + j) + 1)] = beta_real * Cij_imag + beta_imag * Cij_real
    if alpha_real == 0.0 and alpha_imag == 0.0:
        return
    if TransF == 111 and TransG == 111:
        for k in range(K):
            for i in range(n1):
                Fik_real = F[0][F[1] + 2 * (ldf * i + k)]
                Fik_imag = conjF * F[0][F[1] + (2 * (ldf * i + k) + 1)]
                temp_real = alpha_real * Fik_real - alpha_imag * Fik_imag
                temp_imag = alpha_real * Fik_imag + alpha_imag * Fik_real
                if not (temp_real == 0.0 and temp_imag == 0.0):
                    for j in range(n2):
                        Gkj_real = G[0][G[1] + 2 * (ldg * k + j)]
                        Gkj_imag = conjG * G[0][G[1] + (2 * (ldg * k + j) + 1)]
                        (_t11 := _pn(C, 8, 0.0))[0][_t11[1] + 2 * (ldc * i + j)] += temp_real * Gkj_real - temp_imag * Gkj_imag
                        (_t12 := _pn(C, 8, 0.0))[0][_t12[1] + (2 * (ldc * i + j) + 1)] += temp_real * Gkj_imag + temp_imag * Gkj_real
    elif TransF == 111 and TransG == 112:
        for i in range(n1):
            for j in range(n2):
                temp_real = 0.0
                temp_imag = 0.0
                for k in range(K):
                    Fik_real = F[0][F[1] + 2 * (ldf * i + k)]
                    Fik_imag = conjF * F[0][F[1] + (2 * (ldf * i + k) + 1)]
                    Gjk_real = G[0][G[1] + 2 * (ldg * j + k)]
                    Gjk_imag = conjG * G[0][G[1] + (2 * (ldg * j + k) + 1)]
                    temp_real += Fik_real * Gjk_real - Fik_imag * Gjk_imag
                    temp_imag += Fik_real * Gjk_imag + Fik_imag * Gjk_real
                (_t13 := _pn(C, 8, 0.0))[0][_t13[1] + 2 * (ldc * i + j)] += alpha_real * temp_real - alpha_imag * temp_imag
                (_t14 := _pn(C, 8, 0.0))[0][_t14[1] + (2 * (ldc * i + j) + 1)] += alpha_real * temp_imag + alpha_imag * temp_real
    elif TransF == 112 and TransG == 111:
        for k in range(K):
            for i in range(n1):
                Fki_real = F[0][F[1] + 2 * (ldf * k + i)]
                Fki_imag = conjF * F[0][F[1] + (2 * (ldf * k + i) + 1)]
                temp_real = alpha_real * Fki_real - alpha_imag * Fki_imag
                temp_imag = alpha_real * Fki_imag + alpha_imag * Fki_real
                if not (temp_real == 0.0 and temp_imag == 0.0):
                    for j in range(n2):
                        Gkj_real = G[0][G[1] + 2 * (ldg * k + j)]
                        Gkj_imag = conjG * G[0][G[1] + (2 * (ldg * k + j) + 1)]
                        (_t15 := _pn(C, 8, 0.0))[0][_t15[1] + 2 * (ldc * i + j)] += temp_real * Gkj_real - temp_imag * Gkj_imag
                        (_t16 := _pn(C, 8, 0.0))[0][_t16[1] + (2 * (ldc * i + j) + 1)] += temp_real * Gkj_imag + temp_imag * Gkj_real
    elif TransF == 112 and TransG == 112:
        for i in range(n1):
            for j in range(n2):
                temp_real = 0.0
                temp_imag = 0.0
                for k in range(K):
                    Fki_real = F[0][F[1] + 2 * (ldf * k + i)]
                    Fki_imag = conjF * F[0][F[1] + (2 * (ldf * k + i) + 1)]
                    Gjk_real = G[0][G[1] + 2 * (ldg * j + k)]
                    Gjk_imag = conjG * G[0][G[1] + (2 * (ldg * j + k) + 1)]
                    temp_real += Fki_real * Gjk_real - Fki_imag * Gjk_imag
                    temp_imag += Fki_real * Gjk_imag + Fki_imag * Gjk_real
                (_t17 := _pn(C, 8, 0.0))[0][_t17[1] + 2 * (ldc * i + j)] += alpha_real * temp_real - alpha_imag * temp_imag
                (_t18 := _pn(C, 8, 0.0))[0][_t18[1] + (2 * (ldc * i + j) + 1)] += alpha_real * temp_imag + alpha_imag * temp_real
    else:
        cblas_xerbla(0, 'cblas/source_gemm_c.h', 'unrecognized operation')
from .._err import cblas_xerbla
