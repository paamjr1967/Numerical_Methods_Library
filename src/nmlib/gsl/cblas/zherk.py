"""Translated from cblas/zherk.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _pn

def cblas_zherk(Order, Uplo, Trans, N, K, alpha, A, lda, beta, C, ldc):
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
        cblas_xerbla(pos, 'cblas/source_herk.h', '')
    if beta == 1.0 and (alpha == 0.0 or K == 0):
        return
    if Order == 101:
        uplo = Uplo
        trans = Trans
    else:
        uplo = 122 if Uplo == 121 else 121
        trans = 113 if Trans == 111 else 111
    if beta == 0.0:
        if uplo == 121:
            for i in range(N):
                for j in range(i, N):
                    (_t1 := _pn(C, 8, 0.0))[0][_t1[1] + 2 * (ldc * i + j)] = 0.0
                    (_t2 := _pn(C, 8, 0.0))[0][_t2[1] + (2 * (ldc * i + j) + 1)] = 0.0
        else:
            for i in range(N):
                for j in range(i + 1):
                    (_t3 := _pn(C, 8, 0.0))[0][_t3[1] + 2 * (ldc * i + j)] = 0.0
                    (_t4 := _pn(C, 8, 0.0))[0][_t4[1] + (2 * (ldc * i + j) + 1)] = 0.0
    elif beta != 1.0:
        if uplo == 121:
            for i in range(N):
                (_t5 := _pn(C, 8, 0.0))[0][_t5[1] + 2 * (ldc * i + i)] *= beta
                (_t6 := _pn(C, 8, 0.0))[0][_t6[1] + (2 * (ldc * i + i) + 1)] = 0.0
                for j in range(i + 1, N):
                    (_t7 := _pn(C, 8, 0.0))[0][_t7[1] + 2 * (ldc * i + j)] *= beta
                    (_t8 := _pn(C, 8, 0.0))[0][_t8[1] + (2 * (ldc * i + j) + 1)] *= beta
        else:
            for i in range(N):
                for j in range(i):
                    (_t9 := _pn(C, 8, 0.0))[0][_t9[1] + 2 * (ldc * i + j)] *= beta
                    (_t10 := _pn(C, 8, 0.0))[0][_t10[1] + (2 * (ldc * i + j) + 1)] *= beta
                (_t11 := _pn(C, 8, 0.0))[0][_t11[1] + 2 * (ldc * i + i)] *= beta
                (_t12 := _pn(C, 8, 0.0))[0][_t12[1] + (2 * (ldc * i + i) + 1)] = 0.0
    else:
        for i in range(N):
            (_t13 := _pn(C, 8, 0.0))[0][_t13[1] + (2 * (ldc * i + i) + 1)] = 0.0
    if alpha == 0.0:
        return
    if uplo == 121 and trans == 111:
        for i in range(N):
            for j in range(i, N):
                temp_real = 0.0
                temp_imag = 0.0
                for k in range(K):
                    Aik_real = (_t14 := _pn(A, 8, 0.0))[0][_t14[1] + 2 * (i * lda + k)]
                    Aik_imag = (_t15 := _pn(A, 8, 0.0))[0][_t15[1] + (2 * (i * lda + k) + 1)]
                    Ajk_real = (_t16 := _pn(A, 8, 0.0))[0][_t16[1] + 2 * (j * lda + k)]
                    Ajk_imag = -(_t17 := _pn(A, 8, 0.0))[0][_t17[1] + (2 * (j * lda + k) + 1)]
                    temp_real += Aik_real * Ajk_real - Aik_imag * Ajk_imag
                    temp_imag += Aik_real * Ajk_imag + Aik_imag * Ajk_real
                (_t18 := _pn(C, 8, 0.0))[0][_t18[1] + 2 * (i * ldc + j)] += alpha * temp_real
                (_t19 := _pn(C, 8, 0.0))[0][_t19[1] + (2 * (i * ldc + j) + 1)] += alpha * temp_imag
    elif uplo == 121 and trans == 113:
        for i in range(N):
            for j in range(i, N):
                temp_real = 0.0
                temp_imag = 0.0
                for k in range(K):
                    Aki_real = (_t20 := _pn(A, 8, 0.0))[0][_t20[1] + 2 * (k * lda + i)]
                    Aki_imag = -(_t21 := _pn(A, 8, 0.0))[0][_t21[1] + (2 * (k * lda + i) + 1)]
                    Akj_real = (_t22 := _pn(A, 8, 0.0))[0][_t22[1] + 2 * (k * lda + j)]
                    Akj_imag = (_t23 := _pn(A, 8, 0.0))[0][_t23[1] + (2 * (k * lda + j) + 1)]
                    temp_real += Aki_real * Akj_real - Aki_imag * Akj_imag
                    temp_imag += Aki_real * Akj_imag + Aki_imag * Akj_real
                (_t24 := _pn(C, 8, 0.0))[0][_t24[1] + 2 * (i * ldc + j)] += alpha * temp_real
                (_t25 := _pn(C, 8, 0.0))[0][_t25[1] + (2 * (i * ldc + j) + 1)] += alpha * temp_imag
    elif uplo == 122 and trans == 111:
        for i in range(N):
            for j in range(i + 1):
                temp_real = 0.0
                temp_imag = 0.0
                for k in range(K):
                    Aik_real = (_t26 := _pn(A, 8, 0.0))[0][_t26[1] + 2 * (i * lda + k)]
                    Aik_imag = (_t27 := _pn(A, 8, 0.0))[0][_t27[1] + (2 * (i * lda + k) + 1)]
                    Ajk_real = (_t28 := _pn(A, 8, 0.0))[0][_t28[1] + 2 * (j * lda + k)]
                    Ajk_imag = -(_t29 := _pn(A, 8, 0.0))[0][_t29[1] + (2 * (j * lda + k) + 1)]
                    temp_real += Aik_real * Ajk_real - Aik_imag * Ajk_imag
                    temp_imag += Aik_real * Ajk_imag + Aik_imag * Ajk_real
                (_t30 := _pn(C, 8, 0.0))[0][_t30[1] + 2 * (i * ldc + j)] += alpha * temp_real
                (_t31 := _pn(C, 8, 0.0))[0][_t31[1] + (2 * (i * ldc + j) + 1)] += alpha * temp_imag
    elif uplo == 122 and trans == 113:
        for i in range(N):
            for j in range(i + 1):
                temp_real = 0.0
                temp_imag = 0.0
                for k in range(K):
                    Aki_real = (_t32 := _pn(A, 8, 0.0))[0][_t32[1] + 2 * (k * lda + i)]
                    Aki_imag = -(_t33 := _pn(A, 8, 0.0))[0][_t33[1] + (2 * (k * lda + i) + 1)]
                    Akj_real = (_t34 := _pn(A, 8, 0.0))[0][_t34[1] + 2 * (k * lda + j)]
                    Akj_imag = (_t35 := _pn(A, 8, 0.0))[0][_t35[1] + (2 * (k * lda + j) + 1)]
                    temp_real += Aki_real * Akj_real - Aki_imag * Akj_imag
                    temp_imag += Aki_real * Akj_imag + Aki_imag * Akj_real
                (_t36 := _pn(C, 8, 0.0))[0][_t36[1] + 2 * (i * ldc + j)] += alpha * temp_real
                (_t37 := _pn(C, 8, 0.0))[0][_t37[1] + (2 * (i * ldc + j) + 1)] += alpha * temp_imag
    else:
        cblas_xerbla(0, 'cblas/source_herk.h', 'unrecognized operation')
from .._err import cblas_xerbla
