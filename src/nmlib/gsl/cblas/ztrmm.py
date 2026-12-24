"""Translated from cblas/ztrmm.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _pn

def cblas_ztrmm(Order, Side, Uplo, TransA, Diag, M, N, alpha, A, lda, B, ldb):
    nonunit = Diag == 131
    conj = -1 if TransA == 113 else 1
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
        cblas_xerbla(pos, 'cblas/source_trmm_c.h', '')
    alpha_real = (_t1 := _pn(alpha, 8, 0.0))[0][_t1[1]]
    alpha_imag = (_t2 := _pn(alpha, 8, 0.0))[0][_t2[1] + 1]
    if Order == 101:
        n1 = M
        n2 = N
        side = Side
        uplo = Uplo
        trans = 111 if TransA == 111 else 112
    else:
        n1 = N
        n2 = M
        side = 142 if Side == 141 else 141
        uplo = 122 if Uplo == 121 else 121
        trans = 111 if TransA == 111 else 112
    if (side == 141 and uplo == 121) and trans == 111:
        for i in range(n1):
            for j in range(n2):
                temp_real = 0.0
                temp_imag = 0.0
                if nonunit:
                    Aii_real = (_t3 := _pn(A, 8, 0.0))[0][_t3[1] + 2 * (i * lda + i)]
                    Aii_imag = conj * (_t4 := _pn(A, 8, 0.0))[0][_t4[1] + (2 * (i * lda + i) + 1)]
                    Bij_real = (_t5 := _pn(B, 8, 0.0))[0][_t5[1] + 2 * (i * ldb + j)]
                    Bij_imag = (_t6 := _pn(B, 8, 0.0))[0][_t6[1] + (2 * (i * ldb + j) + 1)]
                    temp_real = Aii_real * Bij_real - Aii_imag * Bij_imag
                    temp_imag = Aii_real * Bij_imag + Aii_imag * Bij_real
                else:
                    temp_real = (_t7 := _pn(B, 8, 0.0))[0][_t7[1] + 2 * (i * ldb + j)]
                    temp_imag = (_t8 := _pn(B, 8, 0.0))[0][_t8[1] + (2 * (i * ldb + j) + 1)]
                for k in range(i + 1, n1):
                    Aik_real = (_t9 := _pn(A, 8, 0.0))[0][_t9[1] + 2 * (i * lda + k)]
                    Aik_imag = conj * (_t10 := _pn(A, 8, 0.0))[0][_t10[1] + (2 * (i * lda + k) + 1)]
                    Bkj_real = (_t11 := _pn(B, 8, 0.0))[0][_t11[1] + 2 * (k * ldb + j)]
                    Bkj_imag = (_t12 := _pn(B, 8, 0.0))[0][_t12[1] + (2 * (k * ldb + j) + 1)]
                    temp_real += Aik_real * Bkj_real - Aik_imag * Bkj_imag
                    temp_imag += Aik_real * Bkj_imag + Aik_imag * Bkj_real
                (_t13 := _pn(B, 8, 0.0))[0][_t13[1] + 2 * (ldb * i + j)] = alpha_real * temp_real - alpha_imag * temp_imag
                (_t14 := _pn(B, 8, 0.0))[0][_t14[1] + (2 * (ldb * i + j) + 1)] = alpha_real * temp_imag + alpha_imag * temp_real
    elif (side == 141 and uplo == 121) and trans == 112:
        for i in range(n1 - 1, -1, -1):
            for j in range(n2):
                temp_real = 0.0
                temp_imag = 0.0
                for k in range(i):
                    Aki_real = (_t15 := _pn(A, 8, 0.0))[0][_t15[1] + 2 * (k * lda + i)]
                    Aki_imag = conj * (_t16 := _pn(A, 8, 0.0))[0][_t16[1] + (2 * (k * lda + i) + 1)]
                    Bkj_real = (_t17 := _pn(B, 8, 0.0))[0][_t17[1] + 2 * (k * ldb + j)]
                    Bkj_imag = (_t18 := _pn(B, 8, 0.0))[0][_t18[1] + (2 * (k * ldb + j) + 1)]
                    temp_real += Aki_real * Bkj_real - Aki_imag * Bkj_imag
                    temp_imag += Aki_real * Bkj_imag + Aki_imag * Bkj_real
                if nonunit:
                    Aii_real = (_t19 := _pn(A, 8, 0.0))[0][_t19[1] + 2 * (i * lda + i)]
                    Aii_imag = conj * (_t20 := _pn(A, 8, 0.0))[0][_t20[1] + (2 * (i * lda + i) + 1)]
                    Bij_real = (_t21 := _pn(B, 8, 0.0))[0][_t21[1] + 2 * (i * ldb + j)]
                    Bij_imag = (_t22 := _pn(B, 8, 0.0))[0][_t22[1] + (2 * (i * ldb + j) + 1)]
                    temp_real += Aii_real * Bij_real - Aii_imag * Bij_imag
                    temp_imag += Aii_real * Bij_imag + Aii_imag * Bij_real
                else:
                    temp_real += (_t23 := _pn(B, 8, 0.0))[0][_t23[1] + 2 * (i * ldb + j)]
                    temp_imag += (_t24 := _pn(B, 8, 0.0))[0][_t24[1] + (2 * (i * ldb + j) + 1)]
                (_t25 := _pn(B, 8, 0.0))[0][_t25[1] + 2 * (ldb * i + j)] = alpha_real * temp_real - alpha_imag * temp_imag
                (_t26 := _pn(B, 8, 0.0))[0][_t26[1] + (2 * (ldb * i + j) + 1)] = alpha_real * temp_imag + alpha_imag * temp_real
    elif (side == 141 and uplo == 122) and trans == 111:
        for i in range(n1 - 1, -1, -1):
            for j in range(n2):
                temp_real = 0.0
                temp_imag = 0.0
                for k in range(i):
                    Aik_real = (_t27 := _pn(A, 8, 0.0))[0][_t27[1] + 2 * (i * lda + k)]
                    Aik_imag = conj * (_t28 := _pn(A, 8, 0.0))[0][_t28[1] + (2 * (i * lda + k) + 1)]
                    Bkj_real = (_t29 := _pn(B, 8, 0.0))[0][_t29[1] + 2 * (k * ldb + j)]
                    Bkj_imag = (_t30 := _pn(B, 8, 0.0))[0][_t30[1] + (2 * (k * ldb + j) + 1)]
                    temp_real += Aik_real * Bkj_real - Aik_imag * Bkj_imag
                    temp_imag += Aik_real * Bkj_imag + Aik_imag * Bkj_real
                if nonunit:
                    Aii_real = (_t31 := _pn(A, 8, 0.0))[0][_t31[1] + 2 * (i * lda + i)]
                    Aii_imag = conj * (_t32 := _pn(A, 8, 0.0))[0][_t32[1] + (2 * (i * lda + i) + 1)]
                    Bij_real = (_t33 := _pn(B, 8, 0.0))[0][_t33[1] + 2 * (i * ldb + j)]
                    Bij_imag = (_t34 := _pn(B, 8, 0.0))[0][_t34[1] + (2 * (i * ldb + j) + 1)]
                    temp_real += Aii_real * Bij_real - Aii_imag * Bij_imag
                    temp_imag += Aii_real * Bij_imag + Aii_imag * Bij_real
                else:
                    temp_real += (_t35 := _pn(B, 8, 0.0))[0][_t35[1] + 2 * (i * ldb + j)]
                    temp_imag += (_t36 := _pn(B, 8, 0.0))[0][_t36[1] + (2 * (i * ldb + j) + 1)]
                (_t37 := _pn(B, 8, 0.0))[0][_t37[1] + 2 * (ldb * i + j)] = alpha_real * temp_real - alpha_imag * temp_imag
                (_t38 := _pn(B, 8, 0.0))[0][_t38[1] + (2 * (ldb * i + j) + 1)] = alpha_real * temp_imag + alpha_imag * temp_real
    elif (side == 141 and uplo == 122) and trans == 112:
        for i in range(n1):
            for j in range(n2):
                temp_real = 0.0
                temp_imag = 0.0
                if nonunit:
                    Aii_real = (_t39 := _pn(A, 8, 0.0))[0][_t39[1] + 2 * (i * lda + i)]
                    Aii_imag = conj * (_t40 := _pn(A, 8, 0.0))[0][_t40[1] + (2 * (i * lda + i) + 1)]
                    Bij_real = (_t41 := _pn(B, 8, 0.0))[0][_t41[1] + 2 * (i * ldb + j)]
                    Bij_imag = (_t42 := _pn(B, 8, 0.0))[0][_t42[1] + (2 * (i * ldb + j) + 1)]
                    temp_real = Aii_real * Bij_real - Aii_imag * Bij_imag
                    temp_imag = Aii_real * Bij_imag + Aii_imag * Bij_real
                else:
                    temp_real = (_t43 := _pn(B, 8, 0.0))[0][_t43[1] + 2 * (i * ldb + j)]
                    temp_imag = (_t44 := _pn(B, 8, 0.0))[0][_t44[1] + (2 * (i * ldb + j) + 1)]
                for k in range(i + 1, n1):
                    Aki_real = (_t45 := _pn(A, 8, 0.0))[0][_t45[1] + 2 * (k * lda + i)]
                    Aki_imag = conj * (_t46 := _pn(A, 8, 0.0))[0][_t46[1] + (2 * (k * lda + i) + 1)]
                    Bkj_real = (_t47 := _pn(B, 8, 0.0))[0][_t47[1] + 2 * (k * ldb + j)]
                    Bkj_imag = (_t48 := _pn(B, 8, 0.0))[0][_t48[1] + (2 * (k * ldb + j) + 1)]
                    temp_real += Aki_real * Bkj_real - Aki_imag * Bkj_imag
                    temp_imag += Aki_real * Bkj_imag + Aki_imag * Bkj_real
                (_t49 := _pn(B, 8, 0.0))[0][_t49[1] + 2 * (ldb * i + j)] = alpha_real * temp_real - alpha_imag * temp_imag
                (_t50 := _pn(B, 8, 0.0))[0][_t50[1] + (2 * (ldb * i + j) + 1)] = alpha_real * temp_imag + alpha_imag * temp_real
    elif (side == 142 and uplo == 121) and trans == 111:
        for i in range(n1):
            for j in range(n2 - 1, -1, -1):
                temp_real = 0.0
                temp_imag = 0.0
                for k in range(j):
                    Akj_real = (_t51 := _pn(A, 8, 0.0))[0][_t51[1] + 2 * (k * lda + j)]
                    Akj_imag = conj * (_t52 := _pn(A, 8, 0.0))[0][_t52[1] + (2 * (k * lda + j) + 1)]
                    Bik_real = (_t53 := _pn(B, 8, 0.0))[0][_t53[1] + 2 * (i * ldb + k)]
                    Bik_imag = (_t54 := _pn(B, 8, 0.0))[0][_t54[1] + (2 * (i * ldb + k) + 1)]
                    temp_real += Akj_real * Bik_real - Akj_imag * Bik_imag
                    temp_imag += Akj_real * Bik_imag + Akj_imag * Bik_real
                if nonunit:
                    Ajj_real = (_t55 := _pn(A, 8, 0.0))[0][_t55[1] + 2 * (j * lda + j)]
                    Ajj_imag = conj * (_t56 := _pn(A, 8, 0.0))[0][_t56[1] + (2 * (j * lda + j) + 1)]
                    Bij_real = (_t57 := _pn(B, 8, 0.0))[0][_t57[1] + 2 * (i * ldb + j)]
                    Bij_imag = (_t58 := _pn(B, 8, 0.0))[0][_t58[1] + (2 * (i * ldb + j) + 1)]
                    temp_real += Ajj_real * Bij_real - Ajj_imag * Bij_imag
                    temp_imag += Ajj_real * Bij_imag + Ajj_imag * Bij_real
                else:
                    temp_real += (_t59 := _pn(B, 8, 0.0))[0][_t59[1] + 2 * (i * ldb + j)]
                    temp_imag += (_t60 := _pn(B, 8, 0.0))[0][_t60[1] + (2 * (i * ldb + j) + 1)]
                (_t61 := _pn(B, 8, 0.0))[0][_t61[1] + 2 * (ldb * i + j)] = alpha_real * temp_real - alpha_imag * temp_imag
                (_t62 := _pn(B, 8, 0.0))[0][_t62[1] + (2 * (ldb * i + j) + 1)] = alpha_real * temp_imag + alpha_imag * temp_real
    elif (side == 142 and uplo == 121) and trans == 112:
        for i in range(n1):
            for j in range(n2):
                temp_real = 0.0
                temp_imag = 0.0
                if nonunit:
                    Ajj_real = (_t63 := _pn(A, 8, 0.0))[0][_t63[1] + 2 * (j * lda + j)]
                    Ajj_imag = conj * (_t64 := _pn(A, 8, 0.0))[0][_t64[1] + (2 * (j * lda + j) + 1)]
                    Bij_real = (_t65 := _pn(B, 8, 0.0))[0][_t65[1] + 2 * (i * ldb + j)]
                    Bij_imag = (_t66 := _pn(B, 8, 0.0))[0][_t66[1] + (2 * (i * ldb + j) + 1)]
                    temp_real = Ajj_real * Bij_real - Ajj_imag * Bij_imag
                    temp_imag = Ajj_real * Bij_imag + Ajj_imag * Bij_real
                else:
                    temp_real = (_t67 := _pn(B, 8, 0.0))[0][_t67[1] + 2 * (i * ldb + j)]
                    temp_imag = (_t68 := _pn(B, 8, 0.0))[0][_t68[1] + (2 * (i * ldb + j) + 1)]
                for k in range(j + 1, n2):
                    Ajk_real = (_t69 := _pn(A, 8, 0.0))[0][_t69[1] + 2 * (j * lda + k)]
                    Ajk_imag = conj * (_t70 := _pn(A, 8, 0.0))[0][_t70[1] + (2 * (j * lda + k) + 1)]
                    Bik_real = (_t71 := _pn(B, 8, 0.0))[0][_t71[1] + 2 * (i * ldb + k)]
                    Bik_imag = (_t72 := _pn(B, 8, 0.0))[0][_t72[1] + (2 * (i * ldb + k) + 1)]
                    temp_real += Ajk_real * Bik_real - Ajk_imag * Bik_imag
                    temp_imag += Ajk_real * Bik_imag + Ajk_imag * Bik_real
                (_t73 := _pn(B, 8, 0.0))[0][_t73[1] + 2 * (ldb * i + j)] = alpha_real * temp_real - alpha_imag * temp_imag
                (_t74 := _pn(B, 8, 0.0))[0][_t74[1] + (2 * (ldb * i + j) + 1)] = alpha_real * temp_imag + alpha_imag * temp_real
    elif (side == 142 and uplo == 122) and trans == 111:
        for i in range(n1):
            for j in range(n2):
                temp_real = 0.0
                temp_imag = 0.0
                if nonunit:
                    Ajj_real = (_t75 := _pn(A, 8, 0.0))[0][_t75[1] + 2 * (j * lda + j)]
                    Ajj_imag = conj * (_t76 := _pn(A, 8, 0.0))[0][_t76[1] + (2 * (j * lda + j) + 1)]
                    Bij_real = (_t77 := _pn(B, 8, 0.0))[0][_t77[1] + 2 * (i * ldb + j)]
                    Bij_imag = (_t78 := _pn(B, 8, 0.0))[0][_t78[1] + (2 * (i * ldb + j) + 1)]
                    temp_real = Ajj_real * Bij_real - Ajj_imag * Bij_imag
                    temp_imag = Ajj_real * Bij_imag + Ajj_imag * Bij_real
                else:
                    temp_real = (_t79 := _pn(B, 8, 0.0))[0][_t79[1] + 2 * (i * ldb + j)]
                    temp_imag = (_t80 := _pn(B, 8, 0.0))[0][_t80[1] + (2 * (i * ldb + j) + 1)]
                for k in range(j + 1, n2):
                    Akj_real = (_t81 := _pn(A, 8, 0.0))[0][_t81[1] + 2 * (k * lda + j)]
                    Akj_imag = conj * (_t82 := _pn(A, 8, 0.0))[0][_t82[1] + (2 * (k * lda + j) + 1)]
                    Bik_real = (_t83 := _pn(B, 8, 0.0))[0][_t83[1] + 2 * (i * ldb + k)]
                    Bik_imag = (_t84 := _pn(B, 8, 0.0))[0][_t84[1] + (2 * (i * ldb + k) + 1)]
                    temp_real += Akj_real * Bik_real - Akj_imag * Bik_imag
                    temp_imag += Akj_real * Bik_imag + Akj_imag * Bik_real
                (_t85 := _pn(B, 8, 0.0))[0][_t85[1] + 2 * (ldb * i + j)] = alpha_real * temp_real - alpha_imag * temp_imag
                (_t86 := _pn(B, 8, 0.0))[0][_t86[1] + (2 * (ldb * i + j) + 1)] = alpha_real * temp_imag + alpha_imag * temp_real
    elif (side == 142 and uplo == 122) and trans == 112:
        for i in range(n1):
            for j in range(n2 - 1, -1, -1):
                temp_real = 0.0
                temp_imag = 0.0
                for k in range(j):
                    Ajk_real = (_t87 := _pn(A, 8, 0.0))[0][_t87[1] + 2 * (j * lda + k)]
                    Ajk_imag = conj * (_t88 := _pn(A, 8, 0.0))[0][_t88[1] + (2 * (j * lda + k) + 1)]
                    Bik_real = (_t89 := _pn(B, 8, 0.0))[0][_t89[1] + 2 * (i * ldb + k)]
                    Bik_imag = (_t90 := _pn(B, 8, 0.0))[0][_t90[1] + (2 * (i * ldb + k) + 1)]
                    temp_real += Ajk_real * Bik_real - Ajk_imag * Bik_imag
                    temp_imag += Ajk_real * Bik_imag + Ajk_imag * Bik_real
                if nonunit:
                    Ajj_real = (_t91 := _pn(A, 8, 0.0))[0][_t91[1] + 2 * (j * lda + j)]
                    Ajj_imag = conj * (_t92 := _pn(A, 8, 0.0))[0][_t92[1] + (2 * (j * lda + j) + 1)]
                    Bij_real = (_t93 := _pn(B, 8, 0.0))[0][_t93[1] + 2 * (i * ldb + j)]
                    Bij_imag = (_t94 := _pn(B, 8, 0.0))[0][_t94[1] + (2 * (i * ldb + j) + 1)]
                    temp_real += Ajj_real * Bij_real - Ajj_imag * Bij_imag
                    temp_imag += Ajj_real * Bij_imag + Ajj_imag * Bij_real
                else:
                    temp_real += (_t95 := _pn(B, 8, 0.0))[0][_t95[1] + 2 * (i * ldb + j)]
                    temp_imag += (_t96 := _pn(B, 8, 0.0))[0][_t96[1] + (2 * (i * ldb + j) + 1)]
                (_t97 := _pn(B, 8, 0.0))[0][_t97[1] + 2 * (ldb * i + j)] = alpha_real * temp_real - alpha_imag * temp_imag
                (_t98 := _pn(B, 8, 0.0))[0][_t98[1] + (2 * (ldb * i + j) + 1)] = alpha_real * temp_imag + alpha_imag * temp_real
    else:
        cblas_xerbla(0, 'cblas/source_trmm_c.h', 'unrecognized operation')
from .._err import cblas_xerbla
