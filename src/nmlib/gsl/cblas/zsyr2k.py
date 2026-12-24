"""Translated from cblas/zsyr2k.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _pn

def cblas_zsyr2k(Order, Uplo, Trans, N, K, alpha, A, lda, B, ldb, beta, C, ldc):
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
        cblas_xerbla(pos, 'cblas/source_syr2k_c.h', '')
    alpha_real = (_t1 := _pn(alpha, 8, 0.0))[0][_t1[1]]
    alpha_imag = (_t2 := _pn(alpha, 8, 0.0))[0][_t2[1] + 1]
    beta_real = (_t3 := _pn(beta, 8, 0.0))[0][_t3[1]]
    beta_imag = (_t4 := _pn(beta, 8, 0.0))[0][_t4[1] + 1]
    if (alpha_real == 0.0 and alpha_imag == 0.0) and (beta_real == 1.0 and beta_imag == 0.0):
        return
    if Order == 101:
        uplo = Uplo
        trans = Trans
    else:
        uplo = 122 if Uplo == 121 else 121
        trans = 112 if Trans == 111 else 111
    if beta_real == 0.0 and beta_imag == 0.0:
        if uplo == 121:
            for i in range(N):
                for j in range(i, N):
                    (_t5 := _pn(C, 8, 0.0))[0][_t5[1] + 2 * (ldc * i + j)] = 0.0
                    (_t6 := _pn(C, 8, 0.0))[0][_t6[1] + (2 * (ldc * i + j) + 1)] = 0.0
        else:
            for i in range(N):
                for j in range(i + 1):
                    (_t7 := _pn(C, 8, 0.0))[0][_t7[1] + 2 * (ldc * i + j)] = 0.0
                    (_t8 := _pn(C, 8, 0.0))[0][_t8[1] + (2 * (ldc * i + j) + 1)] = 0.0
    elif not (beta_real == 1.0 and beta_imag == 0.0):
        if uplo == 121:
            for i in range(N):
                for j in range(i, N):
                    Cij_real = (_t9 := _pn(C, 8, 0.0))[0][_t9[1] + 2 * (ldc * i + j)]
                    Cij_imag = (_t10 := _pn(C, 8, 0.0))[0][_t10[1] + (2 * (ldc * i + j) + 1)]
                    (_t11 := _pn(C, 8, 0.0))[0][_t11[1] + 2 * (ldc * i + j)] = beta_real * Cij_real - beta_imag * Cij_imag
                    (_t12 := _pn(C, 8, 0.0))[0][_t12[1] + (2 * (ldc * i + j) + 1)] = beta_real * Cij_imag + beta_imag * Cij_real
        else:
            for i in range(N):
                for j in range(i + 1):
                    Cij_real = (_t13 := _pn(C, 8, 0.0))[0][_t13[1] + 2 * (ldc * i + j)]
                    Cij_imag = (_t14 := _pn(C, 8, 0.0))[0][_t14[1] + (2 * (ldc * i + j) + 1)]
                    (_t15 := _pn(C, 8, 0.0))[0][_t15[1] + 2 * (ldc * i + j)] = beta_real * Cij_real - beta_imag * Cij_imag
                    (_t16 := _pn(C, 8, 0.0))[0][_t16[1] + (2 * (ldc * i + j) + 1)] = beta_real * Cij_imag + beta_imag * Cij_real
    if alpha_real == 0.0 and alpha_imag == 0.0:
        return
    if uplo == 121 and trans == 111:
        for i in range(N):
            for j in range(i, N):
                temp_real = 0.0
                temp_imag = 0.0
                for k in range(K):
                    Aik_real = (_t17 := _pn(A, 8, 0.0))[0][_t17[1] + 2 * (i * lda + k)]
                    Aik_imag = (_t18 := _pn(A, 8, 0.0))[0][_t18[1] + (2 * (i * lda + k) + 1)]
                    Bik_real = (_t19 := _pn(B, 8, 0.0))[0][_t19[1] + 2 * (i * ldb + k)]
                    Bik_imag = (_t20 := _pn(B, 8, 0.0))[0][_t20[1] + (2 * (i * ldb + k) + 1)]
                    Ajk_real = (_t21 := _pn(A, 8, 0.0))[0][_t21[1] + 2 * (j * lda + k)]
                    Ajk_imag = (_t22 := _pn(A, 8, 0.0))[0][_t22[1] + (2 * (j * lda + k) + 1)]
                    Bjk_real = (_t23 := _pn(B, 8, 0.0))[0][_t23[1] + 2 * (j * ldb + k)]
                    Bjk_imag = (_t24 := _pn(B, 8, 0.0))[0][_t24[1] + (2 * (j * ldb + k) + 1)]
                    temp_real += Aik_real * Bjk_real - Aik_imag * Bjk_imag + (Bik_real * Ajk_real - Bik_imag * Ajk_imag)
                    temp_imag += Aik_real * Bjk_imag + Aik_imag * Bjk_real + (Bik_real * Ajk_imag + Bik_imag * Ajk_real)
                (_t25 := _pn(C, 8, 0.0))[0][_t25[1] + 2 * (i * ldc + j)] += alpha_real * temp_real - alpha_imag * temp_imag
                (_t26 := _pn(C, 8, 0.0))[0][_t26[1] + (2 * (i * ldc + j) + 1)] += alpha_real * temp_imag + alpha_imag * temp_real
    elif uplo == 121 and trans == 112:
        for k in range(K):
            for i in range(N):
                Aki_real = (_t27 := _pn(A, 8, 0.0))[0][_t27[1] + 2 * (k * lda + i)]
                Aki_imag = (_t28 := _pn(A, 8, 0.0))[0][_t28[1] + (2 * (k * lda + i) + 1)]
                Bki_real = (_t29 := _pn(B, 8, 0.0))[0][_t29[1] + 2 * (k * ldb + i)]
                Bki_imag = (_t30 := _pn(B, 8, 0.0))[0][_t30[1] + (2 * (k * ldb + i) + 1)]
                temp1_real = alpha_real * Aki_real - alpha_imag * Aki_imag
                temp1_imag = alpha_real * Aki_imag + alpha_imag * Aki_real
                temp2_real = alpha_real * Bki_real - alpha_imag * Bki_imag
                temp2_imag = alpha_real * Bki_imag + alpha_imag * Bki_real
                for j in range(i, N):
                    Akj_real = (_t31 := _pn(A, 8, 0.0))[0][_t31[1] + 2 * (k * lda + j)]
                    Akj_imag = (_t32 := _pn(A, 8, 0.0))[0][_t32[1] + (2 * (k * lda + j) + 1)]
                    Bkj_real = (_t33 := _pn(B, 8, 0.0))[0][_t33[1] + 2 * (k * ldb + j)]
                    Bkj_imag = (_t34 := _pn(B, 8, 0.0))[0][_t34[1] + (2 * (k * ldb + j) + 1)]
                    (_t35 := _pn(C, 8, 0.0))[0][_t35[1] + 2 * (i * lda + j)] += temp1_real * Bkj_real - temp1_imag * Bkj_imag + (temp2_real * Akj_real - temp2_imag * Akj_imag)
                    (_t36 := _pn(C, 8, 0.0))[0][_t36[1] + (2 * (i * lda + j) + 1)] += temp1_real * Bkj_imag + temp1_imag * Bkj_real + (temp2_real * Akj_imag + temp2_imag * Akj_real)
    elif uplo == 122 and trans == 111:
        for i in range(N):
            for j in range(i + 1):
                temp_real = 0.0
                temp_imag = 0.0
                for k in range(K):
                    Aik_real = (_t37 := _pn(A, 8, 0.0))[0][_t37[1] + 2 * (i * lda + k)]
                    Aik_imag = (_t38 := _pn(A, 8, 0.0))[0][_t38[1] + (2 * (i * lda + k) + 1)]
                    Bik_real = (_t39 := _pn(B, 8, 0.0))[0][_t39[1] + 2 * (i * ldb + k)]
                    Bik_imag = (_t40 := _pn(B, 8, 0.0))[0][_t40[1] + (2 * (i * ldb + k) + 1)]
                    Ajk_real = (_t41 := _pn(A, 8, 0.0))[0][_t41[1] + 2 * (j * lda + k)]
                    Ajk_imag = (_t42 := _pn(A, 8, 0.0))[0][_t42[1] + (2 * (j * lda + k) + 1)]
                    Bjk_real = (_t43 := _pn(B, 8, 0.0))[0][_t43[1] + 2 * (j * ldb + k)]
                    Bjk_imag = (_t44 := _pn(B, 8, 0.0))[0][_t44[1] + (2 * (j * ldb + k) + 1)]
                    temp_real += Aik_real * Bjk_real - Aik_imag * Bjk_imag + (Bik_real * Ajk_real - Bik_imag * Ajk_imag)
                    temp_imag += Aik_real * Bjk_imag + Aik_imag * Bjk_real + (Bik_real * Ajk_imag + Bik_imag * Ajk_real)
                (_t45 := _pn(C, 8, 0.0))[0][_t45[1] + 2 * (i * ldc + j)] += alpha_real * temp_real - alpha_imag * temp_imag
                (_t46 := _pn(C, 8, 0.0))[0][_t46[1] + (2 * (i * ldc + j) + 1)] += alpha_real * temp_imag + alpha_imag * temp_real
    elif uplo == 122 and trans == 112:
        for k in range(K):
            for i in range(N):
                Aki_real = (_t47 := _pn(A, 8, 0.0))[0][_t47[1] + 2 * (k * lda + i)]
                Aki_imag = (_t48 := _pn(A, 8, 0.0))[0][_t48[1] + (2 * (k * lda + i) + 1)]
                Bki_real = (_t49 := _pn(B, 8, 0.0))[0][_t49[1] + 2 * (k * ldb + i)]
                Bki_imag = (_t50 := _pn(B, 8, 0.0))[0][_t50[1] + (2 * (k * ldb + i) + 1)]
                temp1_real = alpha_real * Aki_real - alpha_imag * Aki_imag
                temp1_imag = alpha_real * Aki_imag + alpha_imag * Aki_real
                temp2_real = alpha_real * Bki_real - alpha_imag * Bki_imag
                temp2_imag = alpha_real * Bki_imag + alpha_imag * Bki_real
                for j in range(i + 1):
                    Akj_real = (_t51 := _pn(A, 8, 0.0))[0][_t51[1] + 2 * (k * lda + j)]
                    Akj_imag = (_t52 := _pn(A, 8, 0.0))[0][_t52[1] + (2 * (k * lda + j) + 1)]
                    Bkj_real = (_t53 := _pn(B, 8, 0.0))[0][_t53[1] + 2 * (k * ldb + j)]
                    Bkj_imag = (_t54 := _pn(B, 8, 0.0))[0][_t54[1] + (2 * (k * ldb + j) + 1)]
                    (_t55 := _pn(C, 8, 0.0))[0][_t55[1] + 2 * (i * lda + j)] += temp1_real * Bkj_real - temp1_imag * Bkj_imag + (temp2_real * Akj_real - temp2_imag * Akj_imag)
                    (_t56 := _pn(C, 8, 0.0))[0][_t56[1] + (2 * (i * lda + j) + 1)] += temp1_real * Bkj_imag + temp1_imag * Bkj_real + (temp2_real * Akj_imag + temp2_imag * Akj_real)
    else:
        cblas_xerbla(0, 'cblas/source_syr2k_c.h', 'unrecognized operation')
from .._err import cblas_xerbla
