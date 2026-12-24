"""Translated from cblas/zsymm.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _pn

def cblas_zsymm(Order, Side, Uplo, M, N, alpha, A, lda, B, ldb, beta, C, ldc):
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
        cblas_xerbla(pos, 'cblas/source_symm_c.h', '')
    alpha_real = (_t1 := _pn(alpha, 8, 0.0))[0][_t1[1]]
    alpha_imag = (_t2 := _pn(alpha, 8, 0.0))[0][_t2[1] + 1]
    beta_real = (_t3 := _pn(beta, 8, 0.0))[0][_t3[1]]
    beta_imag = (_t4 := _pn(beta, 8, 0.0))[0][_t4[1] + 1]
    if (alpha_real == 0.0 and alpha_imag == 0.0) and (beta_real == 1.0 and beta_imag == 0.0):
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
    if side == 141 and uplo == 121:
        for i in range(n1):
            for j in range(n2):
                Bij_real = (_t11 := _pn(B, 8, 0.0))[0][_t11[1] + 2 * (ldb * i + j)]
                Bij_imag = (_t12 := _pn(B, 8, 0.0))[0][_t12[1] + (2 * (ldb * i + j) + 1)]
                temp1_real = alpha_real * Bij_real - alpha_imag * Bij_imag
                temp1_imag = alpha_real * Bij_imag + alpha_imag * Bij_real
                temp2_real = 0.0
                temp2_imag = 0.0
                Aii_real = (_t13 := _pn(A, 8, 0.0))[0][_t13[1] + 2 * (i * lda + i)]
                Aii_imag = (_t14 := _pn(A, 8, 0.0))[0][_t14[1] + (2 * (i * lda + i) + 1)]
                (_t15 := _pn(C, 8, 0.0))[0][_t15[1] + 2 * (i * ldc + j)] += temp1_real * Aii_real - temp1_imag * Aii_imag
                (_t16 := _pn(C, 8, 0.0))[0][_t16[1] + (2 * (i * ldc + j) + 1)] += temp1_real * Aii_imag + temp1_imag * Aii_real
                for k in range(i + 1, n1):
                    Aik_real = (_t17 := _pn(A, 8, 0.0))[0][_t17[1] + 2 * (i * lda + k)]
                    Aik_imag = (_t18 := _pn(A, 8, 0.0))[0][_t18[1] + (2 * (i * lda + k) + 1)]
                    Bkj_real = (_t19 := _pn(B, 8, 0.0))[0][_t19[1] + 2 * (ldb * k + j)]
                    Bkj_imag = (_t20 := _pn(B, 8, 0.0))[0][_t20[1] + (2 * (ldb * k + j) + 1)]
                    (_t21 := _pn(C, 8, 0.0))[0][_t21[1] + 2 * (k * ldc + j)] += Aik_real * temp1_real - Aik_imag * temp1_imag
                    (_t22 := _pn(C, 8, 0.0))[0][_t22[1] + (2 * (k * ldc + j) + 1)] += Aik_real * temp1_imag + Aik_imag * temp1_real
                    temp2_real += Aik_real * Bkj_real - Aik_imag * Bkj_imag
                    temp2_imag += Aik_real * Bkj_imag + Aik_imag * Bkj_real
                (_t23 := _pn(C, 8, 0.0))[0][_t23[1] + 2 * (i * ldc + j)] += alpha_real * temp2_real - alpha_imag * temp2_imag
                (_t24 := _pn(C, 8, 0.0))[0][_t24[1] + (2 * (i * ldc + j) + 1)] += alpha_real * temp2_imag + alpha_imag * temp2_real
    elif side == 141 and uplo == 122:
        for i in range(n1):
            for j in range(n2):
                Bij_real = (_t25 := _pn(B, 8, 0.0))[0][_t25[1] + 2 * (ldb * i + j)]
                Bij_imag = (_t26 := _pn(B, 8, 0.0))[0][_t26[1] + (2 * (ldb * i + j) + 1)]
                temp1_real = alpha_real * Bij_real - alpha_imag * Bij_imag
                temp1_imag = alpha_real * Bij_imag + alpha_imag * Bij_real
                temp2_real = 0.0
                temp2_imag = 0.0
                for k in range(i):
                    Aik_real = (_t27 := _pn(A, 8, 0.0))[0][_t27[1] + 2 * (i * lda + k)]
                    Aik_imag = (_t28 := _pn(A, 8, 0.0))[0][_t28[1] + (2 * (i * lda + k) + 1)]
                    Bkj_real = (_t29 := _pn(B, 8, 0.0))[0][_t29[1] + 2 * (ldb * k + j)]
                    Bkj_imag = (_t30 := _pn(B, 8, 0.0))[0][_t30[1] + (2 * (ldb * k + j) + 1)]
                    (_t31 := _pn(C, 8, 0.0))[0][_t31[1] + 2 * (k * ldc + j)] += Aik_real * temp1_real - Aik_imag * temp1_imag
                    (_t32 := _pn(C, 8, 0.0))[0][_t32[1] + (2 * (k * ldc + j) + 1)] += Aik_real * temp1_imag + Aik_imag * temp1_real
                    temp2_real += Aik_real * Bkj_real - Aik_imag * Bkj_imag
                    temp2_imag += Aik_real * Bkj_imag + Aik_imag * Bkj_real
                Aii_real = (_t33 := _pn(A, 8, 0.0))[0][_t33[1] + 2 * (i * lda + i)]
                Aii_imag = (_t34 := _pn(A, 8, 0.0))[0][_t34[1] + (2 * (i * lda + i) + 1)]
                (_t35 := _pn(C, 8, 0.0))[0][_t35[1] + 2 * (i * ldc + j)] += temp1_real * Aii_real - temp1_imag * Aii_imag
                (_t36 := _pn(C, 8, 0.0))[0][_t36[1] + (2 * (i * ldc + j) + 1)] += temp1_real * Aii_imag + temp1_imag * Aii_real
                (_t37 := _pn(C, 8, 0.0))[0][_t37[1] + 2 * (i * ldc + j)] += alpha_real * temp2_real - alpha_imag * temp2_imag
                (_t38 := _pn(C, 8, 0.0))[0][_t38[1] + (2 * (i * ldc + j) + 1)] += alpha_real * temp2_imag + alpha_imag * temp2_real
    elif side == 142 and uplo == 121:
        for i in range(n1):
            for j in range(n2):
                Bij_real = (_t39 := _pn(B, 8, 0.0))[0][_t39[1] + 2 * (ldb * i + j)]
                Bij_imag = (_t40 := _pn(B, 8, 0.0))[0][_t40[1] + (2 * (ldb * i + j) + 1)]
                temp1_real = alpha_real * Bij_real - alpha_imag * Bij_imag
                temp1_imag = alpha_real * Bij_imag + alpha_imag * Bij_real
                temp2_real = 0.0
                temp2_imag = 0.0
                Ajj_real = (_t41 := _pn(A, 8, 0.0))[0][_t41[1] + 2 * (j * lda + j)]
                Ajj_imag = (_t42 := _pn(A, 8, 0.0))[0][_t42[1] + (2 * (j * lda + j) + 1)]
                (_t43 := _pn(C, 8, 0.0))[0][_t43[1] + 2 * (i * ldc + j)] += temp1_real * Ajj_real - temp1_imag * Ajj_imag
                (_t44 := _pn(C, 8, 0.0))[0][_t44[1] + (2 * (i * ldc + j) + 1)] += temp1_real * Ajj_imag + temp1_imag * Ajj_real
                for k in range(j + 1, n2):
                    Ajk_real = (_t45 := _pn(A, 8, 0.0))[0][_t45[1] + 2 * (j * lda + k)]
                    Ajk_imag = (_t46 := _pn(A, 8, 0.0))[0][_t46[1] + (2 * (j * lda + k) + 1)]
                    Bik_real = (_t47 := _pn(B, 8, 0.0))[0][_t47[1] + 2 * (ldb * i + k)]
                    Bik_imag = (_t48 := _pn(B, 8, 0.0))[0][_t48[1] + (2 * (ldb * i + k) + 1)]
                    (_t49 := _pn(C, 8, 0.0))[0][_t49[1] + 2 * (i * ldc + k)] += temp1_real * Ajk_real - temp1_imag * Ajk_imag
                    (_t50 := _pn(C, 8, 0.0))[0][_t50[1] + (2 * (i * ldc + k) + 1)] += temp1_real * Ajk_imag + temp1_imag * Ajk_real
                    temp2_real += Bik_real * Ajk_real - Bik_imag * Ajk_imag
                    temp2_imag += Bik_real * Ajk_imag + Bik_imag * Ajk_real
                (_t51 := _pn(C, 8, 0.0))[0][_t51[1] + 2 * (i * ldc + j)] += alpha_real * temp2_real - alpha_imag * temp2_imag
                (_t52 := _pn(C, 8, 0.0))[0][_t52[1] + (2 * (i * ldc + j) + 1)] += alpha_real * temp2_imag + alpha_imag * temp2_real
    elif side == 142 and uplo == 122:
        for i in range(n1):
            for j in range(n2):
                Bij_real = (_t53 := _pn(B, 8, 0.0))[0][_t53[1] + 2 * (ldb * i + j)]
                Bij_imag = (_t54 := _pn(B, 8, 0.0))[0][_t54[1] + (2 * (ldb * i + j) + 1)]
                temp1_real = alpha_real * Bij_real - alpha_imag * Bij_imag
                temp1_imag = alpha_real * Bij_imag + alpha_imag * Bij_real
                temp2_real = 0.0
                temp2_imag = 0.0
                for k in range(j):
                    Ajk_real = (_t55 := _pn(A, 8, 0.0))[0][_t55[1] + 2 * (j * lda + k)]
                    Ajk_imag = (_t56 := _pn(A, 8, 0.0))[0][_t56[1] + (2 * (j * lda + k) + 1)]
                    Bik_real = (_t57 := _pn(B, 8, 0.0))[0][_t57[1] + 2 * (ldb * i + k)]
                    Bik_imag = (_t58 := _pn(B, 8, 0.0))[0][_t58[1] + (2 * (ldb * i + k) + 1)]
                    (_t59 := _pn(C, 8, 0.0))[0][_t59[1] + 2 * (i * ldc + k)] += temp1_real * Ajk_real - temp1_imag * Ajk_imag
                    (_t60 := _pn(C, 8, 0.0))[0][_t60[1] + (2 * (i * ldc + k) + 1)] += temp1_real * Ajk_imag + temp1_imag * Ajk_real
                    temp2_real += Bik_real * Ajk_real - Bik_imag * Ajk_imag
                    temp2_imag += Bik_real * Ajk_imag + Bik_imag * Ajk_real
                Ajj_real = (_t61 := _pn(A, 8, 0.0))[0][_t61[1] + 2 * (j * lda + j)]
                Ajj_imag = (_t62 := _pn(A, 8, 0.0))[0][_t62[1] + (2 * (j * lda + j) + 1)]
                (_t63 := _pn(C, 8, 0.0))[0][_t63[1] + 2 * (i * ldc + j)] += temp1_real * Ajj_real - temp1_imag * Ajj_imag
                (_t64 := _pn(C, 8, 0.0))[0][_t64[1] + (2 * (i * ldc + j) + 1)] += temp1_real * Ajj_imag + temp1_imag * Ajj_real
                (_t65 := _pn(C, 8, 0.0))[0][_t65[1] + 2 * (i * ldc + j)] += alpha_real * temp2_real - alpha_imag * temp2_imag
                (_t66 := _pn(C, 8, 0.0))[0][_t66[1] + (2 * (i * ldc + j) + 1)] += alpha_real * temp2_imag + alpha_imag * temp2_real
    else:
        cblas_xerbla(0, 'cblas/source_symm_c.h', 'unrecognized operation')
from .._err import cblas_xerbla
