"""Translated from cblas/zher2k.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _pn

def cblas_zher2k(Order, Uplo, Trans, N, K, alpha, A, lda, B, ldb, beta, C, ldc):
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
        cblas_xerbla(pos, 'cblas/source_her2k.h', '')
    alpha_real = (_t1 := _pn(alpha, 8, 0.0))[0][_t1[1]]
    alpha_imag = (_t2 := _pn(alpha, 8, 0.0))[0][_t2[1] + 1]
    if beta == 1.0 and (alpha_real == 0.0 and alpha_imag == 0.0 or K == 0):
        return
    if Order == 101:
        uplo = Uplo
        trans = Trans
    else:
        uplo = 122 if Uplo == 121 else 121
        trans = 113 if Trans == 111 else 111
        alpha_imag *= -1.0
    if beta == 0.0:
        if uplo == 121:
            for i in range(N):
                for j in range(i, N):
                    (_t3 := _pn(C, 8, 0.0))[0][_t3[1] + 2 * (ldc * i + j)] = 0.0
                    (_t4 := _pn(C, 8, 0.0))[0][_t4[1] + (2 * (ldc * i + j) + 1)] = 0.0
        else:
            for i in range(N):
                for j in range(i + 1):
                    (_t5 := _pn(C, 8, 0.0))[0][_t5[1] + 2 * (ldc * i + j)] = 0.0
                    (_t6 := _pn(C, 8, 0.0))[0][_t6[1] + (2 * (ldc * i + j) + 1)] = 0.0
    elif beta != 1.0:
        if uplo == 121:
            for i in range(N):
                (_t7 := _pn(C, 8, 0.0))[0][_t7[1] + 2 * (ldc * i + i)] *= beta
                (_t8 := _pn(C, 8, 0.0))[0][_t8[1] + (2 * (ldc * i + i) + 1)] = 0.0
                for j in range(i + 1, N):
                    (_t9 := _pn(C, 8, 0.0))[0][_t9[1] + 2 * (ldc * i + j)] *= beta
                    (_t10 := _pn(C, 8, 0.0))[0][_t10[1] + (2 * (ldc * i + j) + 1)] *= beta
        else:
            for i in range(N):
                for j in range(i):
                    (_t11 := _pn(C, 8, 0.0))[0][_t11[1] + 2 * (ldc * i + j)] *= beta
                    (_t12 := _pn(C, 8, 0.0))[0][_t12[1] + (2 * (ldc * i + j) + 1)] *= beta
                (_t13 := _pn(C, 8, 0.0))[0][_t13[1] + 2 * (ldc * i + i)] *= beta
                (_t14 := _pn(C, 8, 0.0))[0][_t14[1] + (2 * (ldc * i + i) + 1)] = 0.0
    else:
        for i in range(N):
            (_t15 := _pn(C, 8, 0.0))[0][_t15[1] + (2 * (ldc * i + i) + 1)] = 0.0
    if alpha_real == 0.0 and alpha_imag == 0.0:
        return
    if uplo == 121 and trans == 111:
        for i in range(N):
            temp_real = 0.0
            for k in range(K):
                Aik_real = (_t16 := _pn(A, 8, 0.0))[0][_t16[1] + 2 * (i * lda + k)]
                Aik_imag = (_t17 := _pn(A, 8, 0.0))[0][_t17[1] + (2 * (i * lda + k) + 1)]
                temp1_real = alpha_real * Aik_real - alpha_imag * Aik_imag
                temp1_imag = alpha_real * Aik_imag + alpha_imag * Aik_real
                Bik_real = (_t18 := _pn(B, 8, 0.0))[0][_t18[1] + 2 * (i * ldb + k)]
                Bik_imag = (_t19 := _pn(B, 8, 0.0))[0][_t19[1] + (2 * (i * ldb + k) + 1)]
                temp_real += temp1_real * Bik_real + temp1_imag * Bik_imag
            (_t20 := _pn(C, 8, 0.0))[0][_t20[1] + 2 * (i * ldc + i)] += 2.0 * temp_real
            (_t21 := _pn(C, 8, 0.0))[0][_t21[1] + (2 * (i * ldc + i) + 1)] = 0.0
            for j in range(i + 1, N):
                temp_real = 0.0
                temp_imag = 0.0
                for k in range(K):
                    Aik_real = (_t22 := _pn(A, 8, 0.0))[0][_t22[1] + 2 * (i * lda + k)]
                    Aik_imag = (_t23 := _pn(A, 8, 0.0))[0][_t23[1] + (2 * (i * lda + k) + 1)]
                    temp1_real = alpha_real * Aik_real - alpha_imag * Aik_imag
                    temp1_imag = alpha_real * Aik_imag + alpha_imag * Aik_real
                    Bik_real = (_t24 := _pn(B, 8, 0.0))[0][_t24[1] + 2 * (i * ldb + k)]
                    Bik_imag = (_t25 := _pn(B, 8, 0.0))[0][_t25[1] + (2 * (i * ldb + k) + 1)]
                    Ajk_real = (_t26 := _pn(A, 8, 0.0))[0][_t26[1] + 2 * (j * lda + k)]
                    Ajk_imag = (_t27 := _pn(A, 8, 0.0))[0][_t27[1] + (2 * (j * lda + k) + 1)]
                    temp2_real = alpha_real * Ajk_real - alpha_imag * Ajk_imag
                    temp2_imag = alpha_real * Ajk_imag + alpha_imag * Ajk_real
                    Bjk_real = (_t28 := _pn(B, 8, 0.0))[0][_t28[1] + 2 * (j * ldb + k)]
                    Bjk_imag = (_t29 := _pn(B, 8, 0.0))[0][_t29[1] + (2 * (j * ldb + k) + 1)]
                    temp_real += temp1_real * Bjk_real + temp1_imag * Bjk_imag + (Bik_real * temp2_real + Bik_imag * temp2_imag)
                    temp_imag += temp1_real * -Bjk_imag + temp1_imag * Bjk_real + (Bik_real * -temp2_imag + Bik_imag * temp2_real)
                (_t30 := _pn(C, 8, 0.0))[0][_t30[1] + 2 * (i * ldc + j)] += temp_real
                (_t31 := _pn(C, 8, 0.0))[0][_t31[1] + (2 * (i * ldc + j) + 1)] += temp_imag
    elif uplo == 121 and trans == 113:
        for k in range(K):
            for i in range(N):
                Aki_real = (_t32 := _pn(A, 8, 0.0))[0][_t32[1] + 2 * (k * lda + i)]
                Aki_imag = (_t33 := _pn(A, 8, 0.0))[0][_t33[1] + (2 * (k * lda + i) + 1)]
                Bki_real = (_t34 := _pn(B, 8, 0.0))[0][_t34[1] + 2 * (k * ldb + i)]
                Bki_imag = (_t35 := _pn(B, 8, 0.0))[0][_t35[1] + (2 * (k * ldb + i) + 1)]
                temp1_real = alpha_real * Aki_real - alpha_imag * -Aki_imag
                temp1_imag = alpha_real * -Aki_imag + alpha_imag * Aki_real
                temp2_real = alpha_real * Bki_real - alpha_imag * Bki_imag
                temp2_imag = -(alpha_real * Bki_imag + alpha_imag * Bki_real)
                (_t36 := _pn(C, 8, 0.0))[0][_t36[1] + 2 * (i * lda + i)] += 2.0 * (temp1_real * Bki_real - temp1_imag * Bki_imag)
                (_t37 := _pn(C, 8, 0.0))[0][_t37[1] + (2 * (i * lda + i) + 1)] = 0.0
                for j in range(i + 1, N):
                    Akj_real = (_t38 := _pn(A, 8, 0.0))[0][_t38[1] + 2 * (k * lda + j)]
                    Akj_imag = (_t39 := _pn(A, 8, 0.0))[0][_t39[1] + (2 * (k * lda + j) + 1)]
                    Bkj_real = (_t40 := _pn(B, 8, 0.0))[0][_t40[1] + 2 * (k * ldb + j)]
                    Bkj_imag = (_t41 := _pn(B, 8, 0.0))[0][_t41[1] + (2 * (k * ldb + j) + 1)]
                    (_t42 := _pn(C, 8, 0.0))[0][_t42[1] + 2 * (i * lda + j)] += temp1_real * Bkj_real - temp1_imag * Bkj_imag + (temp2_real * Akj_real - temp2_imag * Akj_imag)
                    (_t43 := _pn(C, 8, 0.0))[0][_t43[1] + (2 * (i * lda + j) + 1)] += temp1_real * Bkj_imag + temp1_imag * Bkj_real + (temp2_real * Akj_imag + temp2_imag * Akj_real)
    elif uplo == 122 and trans == 111:
        for i in range(N):
            for j in range(i):
                temp_real = 0.0
                temp_imag = 0.0
                for k in range(K):
                    Aik_real = (_t44 := _pn(A, 8, 0.0))[0][_t44[1] + 2 * (i * lda + k)]
                    Aik_imag = (_t45 := _pn(A, 8, 0.0))[0][_t45[1] + (2 * (i * lda + k) + 1)]
                    temp1_real = alpha_real * Aik_real - alpha_imag * Aik_imag
                    temp1_imag = alpha_real * Aik_imag + alpha_imag * Aik_real
                    Bik_real = (_t46 := _pn(B, 8, 0.0))[0][_t46[1] + 2 * (i * ldb + k)]
                    Bik_imag = (_t47 := _pn(B, 8, 0.0))[0][_t47[1] + (2 * (i * ldb + k) + 1)]
                    Ajk_real = (_t48 := _pn(A, 8, 0.0))[0][_t48[1] + 2 * (j * lda + k)]
                    Ajk_imag = (_t49 := _pn(A, 8, 0.0))[0][_t49[1] + (2 * (j * lda + k) + 1)]
                    temp2_real = alpha_real * Ajk_real - alpha_imag * Ajk_imag
                    temp2_imag = alpha_real * Ajk_imag + alpha_imag * Ajk_real
                    Bjk_real = (_t50 := _pn(B, 8, 0.0))[0][_t50[1] + 2 * (j * ldb + k)]
                    Bjk_imag = (_t51 := _pn(B, 8, 0.0))[0][_t51[1] + (2 * (j * ldb + k) + 1)]
                    temp_real += temp1_real * Bjk_real + temp1_imag * Bjk_imag + (Bik_real * temp2_real + Bik_imag * temp2_imag)
                    temp_imag += temp1_real * -Bjk_imag + temp1_imag * Bjk_real + (Bik_real * -temp2_imag + Bik_imag * temp2_real)
                (_t52 := _pn(C, 8, 0.0))[0][_t52[1] + 2 * (i * ldc + j)] += temp_real
                (_t53 := _pn(C, 8, 0.0))[0][_t53[1] + (2 * (i * ldc + j) + 1)] += temp_imag
            temp_real = 0.0
            for k in range(K):
                Aik_real = (_t54 := _pn(A, 8, 0.0))[0][_t54[1] + 2 * (i * lda + k)]
                Aik_imag = (_t55 := _pn(A, 8, 0.0))[0][_t55[1] + (2 * (i * lda + k) + 1)]
                temp1_real = alpha_real * Aik_real - alpha_imag * Aik_imag
                temp1_imag = alpha_real * Aik_imag + alpha_imag * Aik_real
                Bik_real = (_t56 := _pn(B, 8, 0.0))[0][_t56[1] + 2 * (i * ldb + k)]
                Bik_imag = (_t57 := _pn(B, 8, 0.0))[0][_t57[1] + (2 * (i * ldb + k) + 1)]
                temp_real += temp1_real * Bik_real + temp1_imag * Bik_imag
            (_t58 := _pn(C, 8, 0.0))[0][_t58[1] + 2 * (i * ldc + i)] += 2.0 * temp_real
            (_t59 := _pn(C, 8, 0.0))[0][_t59[1] + (2 * (i * ldc + i) + 1)] = 0.0
    elif uplo == 122 and trans == 113:
        for k in range(K):
            for i in range(N):
                Aki_real = (_t60 := _pn(A, 8, 0.0))[0][_t60[1] + 2 * (k * lda + i)]
                Aki_imag = (_t61 := _pn(A, 8, 0.0))[0][_t61[1] + (2 * (k * lda + i) + 1)]
                Bki_real = (_t62 := _pn(B, 8, 0.0))[0][_t62[1] + 2 * (k * ldb + i)]
                Bki_imag = (_t63 := _pn(B, 8, 0.0))[0][_t63[1] + (2 * (k * ldb + i) + 1)]
                temp1_real = alpha_real * Aki_real - alpha_imag * -Aki_imag
                temp1_imag = alpha_real * -Aki_imag + alpha_imag * Aki_real
                temp2_real = alpha_real * Bki_real - alpha_imag * Bki_imag
                temp2_imag = -(alpha_real * Bki_imag + alpha_imag * Bki_real)
                for j in range(i):
                    Akj_real = (_t64 := _pn(A, 8, 0.0))[0][_t64[1] + 2 * (k * lda + j)]
                    Akj_imag = (_t65 := _pn(A, 8, 0.0))[0][_t65[1] + (2 * (k * lda + j) + 1)]
                    Bkj_real = (_t66 := _pn(B, 8, 0.0))[0][_t66[1] + 2 * (k * ldb + j)]
                    Bkj_imag = (_t67 := _pn(B, 8, 0.0))[0][_t67[1] + (2 * (k * ldb + j) + 1)]
                    (_t68 := _pn(C, 8, 0.0))[0][_t68[1] + 2 * (i * lda + j)] += temp1_real * Bkj_real - temp1_imag * Bkj_imag + (temp2_real * Akj_real - temp2_imag * Akj_imag)
                    (_t69 := _pn(C, 8, 0.0))[0][_t69[1] + (2 * (i * lda + j) + 1)] += temp1_real * Bkj_imag + temp1_imag * Bkj_real + (temp2_real * Akj_imag + temp2_imag * Akj_real)
                (_t70 := _pn(C, 8, 0.0))[0][_t70[1] + 2 * (i * lda + i)] += 2.0 * (temp1_real * Bki_real - temp1_imag * Bki_imag)
                (_t71 := _pn(C, 8, 0.0))[0][_t71[1] + (2 * (i * lda + i) + 1)] = 0.0
    else:
        cblas_xerbla(0, 'cblas/source_her2k.h', 'unrecognized operation')
from .._err import cblas_xerbla
