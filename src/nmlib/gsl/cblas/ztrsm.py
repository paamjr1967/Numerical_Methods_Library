"""Translated from cblas/ztrsm.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _pn, _sqrt

def xhypot(x, y):
    xabs = abs(x)
    yabs = abs(y)
    if xabs < yabs:
        min_ = xabs
        max_ = yabs
    else:
        min_ = yabs
        max_ = xabs
    if min_ == 0.0:
        return max_
    u = min_ / max_ if max_ else _fdiv(min_, max_)
    return max_ * _sqrt(1.0 + u * u)

def cblas_ztrsm(Order, Side, Uplo, TransA, Diag, M, N, alpha, A, lda, B, ldb):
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
        cblas_xerbla(pos, 'cblas/source_trsm_c.h', '')
    alpha_real = (_t1 := _pn(alpha, 8, 0.0))[0][_t1[1]]
    alpha_imag = (_t2 := _pn(alpha, 8, 0.0))[0][_t2[1] + 1]
    if Order == 101:
        n1 = M
        n2 = N
        side = Side
        uplo = Uplo
        trans = TransA
        trans = 111 if TransA == 111 else 112
    else:
        n1 = N
        n2 = M
        side = 142 if Side == 141 else 141
        uplo = 122 if Uplo == 121 else 121
        trans = 111 if TransA == 111 else 112
    if (side == 141 and uplo == 121) and trans == 111:
        if not (alpha_real == 1.0 and alpha_imag == 0.0):
            for i in range(n1):
                for j in range(n2):
                    Bij_real = (_t3 := _pn(B, 8, 0.0))[0][_t3[1] + 2 * (ldb * i + j)]
                    Bij_imag = (_t4 := _pn(B, 8, 0.0))[0][_t4[1] + (2 * (ldb * i + j) + 1)]
                    (_t5 := _pn(B, 8, 0.0))[0][_t5[1] + 2 * (ldb * i + j)] = alpha_real * Bij_real - alpha_imag * Bij_imag
                    (_t6 := _pn(B, 8, 0.0))[0][_t6[1] + (2 * (ldb * i + j) + 1)] = alpha_real * Bij_imag + alpha_imag * Bij_real
        for i in range(n1 - 1, -1, -1):
            if nonunit:
                Aii_real = (_t7 := _pn(A, 8, 0.0))[0][_t7[1] + 2 * (lda * i + i)]
                Aii_imag = conj * (_t8 := _pn(A, 8, 0.0))[0][_t8[1] + (2 * (lda * i + i) + 1)]
                s = xhypot(Aii_real, Aii_imag)
                a_real = Aii_real / s if s else _fdiv(Aii_real, s)
                a_imag = Aii_imag / s if s else _fdiv(Aii_imag, s)
                for j in range(n2):
                    Bij_real = (_t9 := _pn(B, 8, 0.0))[0][_t9[1] + 2 * (ldb * i + j)]
                    Bij_imag = (_t10 := _pn(B, 8, 0.0))[0][_t10[1] + (2 * (ldb * i + j) + 1)]
                    (_t11 := _pn(B, 8, 0.0))[0][_t11[1] + 2 * (ldb * i + j)] = (Bij_real * a_real + Bij_imag * a_imag) / s if s else _fdiv(Bij_real * a_real + Bij_imag * a_imag, s)
                    (_t12 := _pn(B, 8, 0.0))[0][_t12[1] + (2 * (ldb * i + j) + 1)] = (Bij_imag * a_real - Bij_real * a_imag) / s if s else _fdiv(Bij_imag * a_real - Bij_real * a_imag, s)
            for k in range(i):
                Aki_real = (_t13 := _pn(A, 8, 0.0))[0][_t13[1] + 2 * (k * lda + i)]
                Aki_imag = conj * (_t14 := _pn(A, 8, 0.0))[0][_t14[1] + (2 * (k * lda + i) + 1)]
                for j in range(n2):
                    Bij_real = (_t15 := _pn(B, 8, 0.0))[0][_t15[1] + 2 * (ldb * i + j)]
                    Bij_imag = (_t16 := _pn(B, 8, 0.0))[0][_t16[1] + (2 * (ldb * i + j) + 1)]
                    (_t17 := _pn(B, 8, 0.0))[0][_t17[1] + 2 * (ldb * k + j)] -= Aki_real * Bij_real - Aki_imag * Bij_imag
                    (_t18 := _pn(B, 8, 0.0))[0][_t18[1] + (2 * (ldb * k + j) + 1)] -= Aki_real * Bij_imag + Aki_imag * Bij_real
    elif (side == 141 and uplo == 121) and trans == 112:
        if not (alpha_real == 1.0 and alpha_imag == 0.0):
            for i in range(n1):
                for j in range(n2):
                    Bij_real = (_t19 := _pn(B, 8, 0.0))[0][_t19[1] + 2 * (ldb * i + j)]
                    Bij_imag = (_t20 := _pn(B, 8, 0.0))[0][_t20[1] + (2 * (ldb * i + j) + 1)]
                    (_t21 := _pn(B, 8, 0.0))[0][_t21[1] + 2 * (ldb * i + j)] = alpha_real * Bij_real - alpha_imag * Bij_imag
                    (_t22 := _pn(B, 8, 0.0))[0][_t22[1] + (2 * (ldb * i + j) + 1)] = alpha_real * Bij_imag + alpha_imag * Bij_real
        for i in range(n1):
            if nonunit:
                Aii_real = (_t23 := _pn(A, 8, 0.0))[0][_t23[1] + 2 * (lda * i + i)]
                Aii_imag = conj * (_t24 := _pn(A, 8, 0.0))[0][_t24[1] + (2 * (lda * i + i) + 1)]
                s = xhypot(Aii_real, Aii_imag)
                a_real = Aii_real / s if s else _fdiv(Aii_real, s)
                a_imag = Aii_imag / s if s else _fdiv(Aii_imag, s)
                for j in range(n2):
                    Bij_real = (_t25 := _pn(B, 8, 0.0))[0][_t25[1] + 2 * (ldb * i + j)]
                    Bij_imag = (_t26 := _pn(B, 8, 0.0))[0][_t26[1] + (2 * (ldb * i + j) + 1)]
                    (_t27 := _pn(B, 8, 0.0))[0][_t27[1] + 2 * (ldb * i + j)] = (Bij_real * a_real + Bij_imag * a_imag) / s if s else _fdiv(Bij_real * a_real + Bij_imag * a_imag, s)
                    (_t28 := _pn(B, 8, 0.0))[0][_t28[1] + (2 * (ldb * i + j) + 1)] = (Bij_imag * a_real - Bij_real * a_imag) / s if s else _fdiv(Bij_imag * a_real - Bij_real * a_imag, s)
            for k in range(i + 1, n1):
                Aik_real = (_t29 := _pn(A, 8, 0.0))[0][_t29[1] + 2 * (i * lda + k)]
                Aik_imag = conj * (_t30 := _pn(A, 8, 0.0))[0][_t30[1] + (2 * (i * lda + k) + 1)]
                for j in range(n2):
                    Bij_real = (_t31 := _pn(B, 8, 0.0))[0][_t31[1] + 2 * (ldb * i + j)]
                    Bij_imag = (_t32 := _pn(B, 8, 0.0))[0][_t32[1] + (2 * (ldb * i + j) + 1)]
                    (_t33 := _pn(B, 8, 0.0))[0][_t33[1] + 2 * (ldb * k + j)] -= Aik_real * Bij_real - Aik_imag * Bij_imag
                    (_t34 := _pn(B, 8, 0.0))[0][_t34[1] + (2 * (ldb * k + j) + 1)] -= Aik_real * Bij_imag + Aik_imag * Bij_real
    elif (side == 141 and uplo == 122) and trans == 111:
        if not (alpha_real == 1.0 and alpha_imag == 0.0):
            for i in range(n1):
                for j in range(n2):
                    Bij_real = (_t35 := _pn(B, 8, 0.0))[0][_t35[1] + 2 * (ldb * i + j)]
                    Bij_imag = (_t36 := _pn(B, 8, 0.0))[0][_t36[1] + (2 * (ldb * i + j) + 1)]
                    (_t37 := _pn(B, 8, 0.0))[0][_t37[1] + 2 * (ldb * i + j)] = alpha_real * Bij_real - alpha_imag * Bij_imag
                    (_t38 := _pn(B, 8, 0.0))[0][_t38[1] + (2 * (ldb * i + j) + 1)] = alpha_real * Bij_imag + alpha_imag * Bij_real
        for i in range(n1):
            if nonunit:
                Aii_real = (_t39 := _pn(A, 8, 0.0))[0][_t39[1] + 2 * (lda * i + i)]
                Aii_imag = conj * (_t40 := _pn(A, 8, 0.0))[0][_t40[1] + (2 * (lda * i + i) + 1)]
                s = xhypot(Aii_real, Aii_imag)
                a_real = Aii_real / s if s else _fdiv(Aii_real, s)
                a_imag = Aii_imag / s if s else _fdiv(Aii_imag, s)
                for j in range(n2):
                    Bij_real = (_t41 := _pn(B, 8, 0.0))[0][_t41[1] + 2 * (ldb * i + j)]
                    Bij_imag = (_t42 := _pn(B, 8, 0.0))[0][_t42[1] + (2 * (ldb * i + j) + 1)]
                    (_t43 := _pn(B, 8, 0.0))[0][_t43[1] + 2 * (ldb * i + j)] = (Bij_real * a_real + Bij_imag * a_imag) / s if s else _fdiv(Bij_real * a_real + Bij_imag * a_imag, s)
                    (_t44 := _pn(B, 8, 0.0))[0][_t44[1] + (2 * (ldb * i + j) + 1)] = (Bij_imag * a_real - Bij_real * a_imag) / s if s else _fdiv(Bij_imag * a_real - Bij_real * a_imag, s)
            for k in range(i + 1, n1):
                Aki_real = (_t45 := _pn(A, 8, 0.0))[0][_t45[1] + 2 * (k * lda + i)]
                Aki_imag = conj * (_t46 := _pn(A, 8, 0.0))[0][_t46[1] + (2 * (k * lda + i) + 1)]
                for j in range(n2):
                    Bij_real = (_t47 := _pn(B, 8, 0.0))[0][_t47[1] + 2 * (ldb * i + j)]
                    Bij_imag = (_t48 := _pn(B, 8, 0.0))[0][_t48[1] + (2 * (ldb * i + j) + 1)]
                    (_t49 := _pn(B, 8, 0.0))[0][_t49[1] + 2 * (ldb * k + j)] -= Aki_real * Bij_real - Aki_imag * Bij_imag
                    (_t50 := _pn(B, 8, 0.0))[0][_t50[1] + (2 * (ldb * k + j) + 1)] -= Aki_real * Bij_imag + Aki_imag * Bij_real
    elif (side == 141 and uplo == 122) and trans == 112:
        if not (alpha_real == 1.0 and alpha_imag == 0.0):
            for i in range(n1):
                for j in range(n2):
                    Bij_real = (_t51 := _pn(B, 8, 0.0))[0][_t51[1] + 2 * (ldb * i + j)]
                    Bij_imag = (_t52 := _pn(B, 8, 0.0))[0][_t52[1] + (2 * (ldb * i + j) + 1)]
                    (_t53 := _pn(B, 8, 0.0))[0][_t53[1] + 2 * (ldb * i + j)] = alpha_real * Bij_real - alpha_imag * Bij_imag
                    (_t54 := _pn(B, 8, 0.0))[0][_t54[1] + (2 * (ldb * i + j) + 1)] = alpha_real * Bij_imag + alpha_imag * Bij_real
        for i in range(n1 - 1, -1, -1):
            if nonunit:
                Aii_real = (_t55 := _pn(A, 8, 0.0))[0][_t55[1] + 2 * (lda * i + i)]
                Aii_imag = conj * (_t56 := _pn(A, 8, 0.0))[0][_t56[1] + (2 * (lda * i + i) + 1)]
                s = xhypot(Aii_real, Aii_imag)
                a_real = Aii_real / s if s else _fdiv(Aii_real, s)
                a_imag = Aii_imag / s if s else _fdiv(Aii_imag, s)
                for j in range(n2):
                    Bij_real = (_t57 := _pn(B, 8, 0.0))[0][_t57[1] + 2 * (ldb * i + j)]
                    Bij_imag = (_t58 := _pn(B, 8, 0.0))[0][_t58[1] + (2 * (ldb * i + j) + 1)]
                    (_t59 := _pn(B, 8, 0.0))[0][_t59[1] + 2 * (ldb * i + j)] = (Bij_real * a_real + Bij_imag * a_imag) / s if s else _fdiv(Bij_real * a_real + Bij_imag * a_imag, s)
                    (_t60 := _pn(B, 8, 0.0))[0][_t60[1] + (2 * (ldb * i + j) + 1)] = (Bij_imag * a_real - Bij_real * a_imag) / s if s else _fdiv(Bij_imag * a_real - Bij_real * a_imag, s)
            for k in range(i):
                Aik_real = (_t61 := _pn(A, 8, 0.0))[0][_t61[1] + 2 * (i * lda + k)]
                Aik_imag = conj * (_t62 := _pn(A, 8, 0.0))[0][_t62[1] + (2 * (i * lda + k) + 1)]
                for j in range(n2):
                    Bij_real = (_t63 := _pn(B, 8, 0.0))[0][_t63[1] + 2 * (ldb * i + j)]
                    Bij_imag = (_t64 := _pn(B, 8, 0.0))[0][_t64[1] + (2 * (ldb * i + j) + 1)]
                    (_t65 := _pn(B, 8, 0.0))[0][_t65[1] + 2 * (ldb * k + j)] -= Aik_real * Bij_real - Aik_imag * Bij_imag
                    (_t66 := _pn(B, 8, 0.0))[0][_t66[1] + (2 * (ldb * k + j) + 1)] -= Aik_real * Bij_imag + Aik_imag * Bij_real
    elif (side == 142 and uplo == 121) and trans == 111:
        if not (alpha_real == 1.0 and alpha_imag == 0.0):
            for i in range(n1):
                for j in range(n2):
                    Bij_real = (_t67 := _pn(B, 8, 0.0))[0][_t67[1] + 2 * (ldb * i + j)]
                    Bij_imag = (_t68 := _pn(B, 8, 0.0))[0][_t68[1] + (2 * (ldb * i + j) + 1)]
                    (_t69 := _pn(B, 8, 0.0))[0][_t69[1] + 2 * (ldb * i + j)] = alpha_real * Bij_real - alpha_imag * Bij_imag
                    (_t70 := _pn(B, 8, 0.0))[0][_t70[1] + (2 * (ldb * i + j) + 1)] = alpha_real * Bij_imag + alpha_imag * Bij_real
        for i in range(n1):
            for j in range(n2):
                if nonunit:
                    Ajj_real = (_t71 := _pn(A, 8, 0.0))[0][_t71[1] + 2 * (lda * j + j)]
                    Ajj_imag = conj * (_t72 := _pn(A, 8, 0.0))[0][_t72[1] + (2 * (lda * j + j) + 1)]
                    s = xhypot(Ajj_real, Ajj_imag)
                    a_real = Ajj_real / s if s else _fdiv(Ajj_real, s)
                    a_imag = Ajj_imag / s if s else _fdiv(Ajj_imag, s)
                    Bij_real = (_t73 := _pn(B, 8, 0.0))[0][_t73[1] + 2 * (ldb * i + j)]
                    Bij_imag = (_t74 := _pn(B, 8, 0.0))[0][_t74[1] + (2 * (ldb * i + j) + 1)]
                    (_t75 := _pn(B, 8, 0.0))[0][_t75[1] + 2 * (ldb * i + j)] = (Bij_real * a_real + Bij_imag * a_imag) / s if s else _fdiv(Bij_real * a_real + Bij_imag * a_imag, s)
                    (_t76 := _pn(B, 8, 0.0))[0][_t76[1] + (2 * (ldb * i + j) + 1)] = (Bij_imag * a_real - Bij_real * a_imag) / s if s else _fdiv(Bij_imag * a_real - Bij_real * a_imag, s)
                Bij_real = (_t77 := _pn(B, 8, 0.0))[0][_t77[1] + 2 * (ldb * i + j)]
                Bij_imag = (_t78 := _pn(B, 8, 0.0))[0][_t78[1] + (2 * (ldb * i + j) + 1)]
                for k in range(j + 1, n2):
                    Ajk_real = (_t79 := _pn(A, 8, 0.0))[0][_t79[1] + 2 * (j * lda + k)]
                    Ajk_imag = conj * (_t80 := _pn(A, 8, 0.0))[0][_t80[1] + (2 * (j * lda + k) + 1)]
                    (_t81 := _pn(B, 8, 0.0))[0][_t81[1] + 2 * (ldb * i + k)] -= Ajk_real * Bij_real - Ajk_imag * Bij_imag
                    (_t82 := _pn(B, 8, 0.0))[0][_t82[1] + (2 * (ldb * i + k) + 1)] -= Ajk_real * Bij_imag + Ajk_imag * Bij_real
    elif (side == 142 and uplo == 121) and trans == 112:
        if not (alpha_real == 1.0 and alpha_imag == 0.0):
            for i in range(n1):
                for j in range(n2):
                    Bij_real = (_t83 := _pn(B, 8, 0.0))[0][_t83[1] + 2 * (ldb * i + j)]
                    Bij_imag = (_t84 := _pn(B, 8, 0.0))[0][_t84[1] + (2 * (ldb * i + j) + 1)]
                    (_t85 := _pn(B, 8, 0.0))[0][_t85[1] + 2 * (ldb * i + j)] = alpha_real * Bij_real - alpha_imag * Bij_imag
                    (_t86 := _pn(B, 8, 0.0))[0][_t86[1] + (2 * (ldb * i + j) + 1)] = alpha_real * Bij_imag + alpha_imag * Bij_real
        for i in range(n1):
            for j in range(n2 - 1, -1, -1):
                if nonunit:
                    Ajj_real = (_t87 := _pn(A, 8, 0.0))[0][_t87[1] + 2 * (lda * j + j)]
                    Ajj_imag = conj * (_t88 := _pn(A, 8, 0.0))[0][_t88[1] + (2 * (lda * j + j) + 1)]
                    s = xhypot(Ajj_real, Ajj_imag)
                    a_real = Ajj_real / s if s else _fdiv(Ajj_real, s)
                    a_imag = Ajj_imag / s if s else _fdiv(Ajj_imag, s)
                    Bij_real = (_t89 := _pn(B, 8, 0.0))[0][_t89[1] + 2 * (ldb * i + j)]
                    Bij_imag = (_t90 := _pn(B, 8, 0.0))[0][_t90[1] + (2 * (ldb * i + j) + 1)]
                    (_t91 := _pn(B, 8, 0.0))[0][_t91[1] + 2 * (ldb * i + j)] = (Bij_real * a_real + Bij_imag * a_imag) / s if s else _fdiv(Bij_real * a_real + Bij_imag * a_imag, s)
                    (_t92 := _pn(B, 8, 0.0))[0][_t92[1] + (2 * (ldb * i + j) + 1)] = (Bij_imag * a_real - Bij_real * a_imag) / s if s else _fdiv(Bij_imag * a_real - Bij_real * a_imag, s)
                Bij_real = (_t93 := _pn(B, 8, 0.0))[0][_t93[1] + 2 * (ldb * i + j)]
                Bij_imag = (_t94 := _pn(B, 8, 0.0))[0][_t94[1] + (2 * (ldb * i + j) + 1)]
                for k in range(j):
                    Akj_real = (_t95 := _pn(A, 8, 0.0))[0][_t95[1] + 2 * (k * lda + j)]
                    Akj_imag = conj * (_t96 := _pn(A, 8, 0.0))[0][_t96[1] + (2 * (k * lda + j) + 1)]
                    (_t97 := _pn(B, 8, 0.0))[0][_t97[1] + 2 * (ldb * i + k)] -= Akj_real * Bij_real - Akj_imag * Bij_imag
                    (_t98 := _pn(B, 8, 0.0))[0][_t98[1] + (2 * (ldb * i + k) + 1)] -= Akj_real * Bij_imag + Akj_imag * Bij_real
    elif (side == 142 and uplo == 122) and trans == 111:
        if not (alpha_real == 1.0 and alpha_imag == 0.0):
            for i in range(n1):
                for j in range(n2):
                    Bij_real = (_t99 := _pn(B, 8, 0.0))[0][_t99[1] + 2 * (ldb * i + j)]
                    Bij_imag = (_t100 := _pn(B, 8, 0.0))[0][_t100[1] + (2 * (ldb * i + j) + 1)]
                    (_t101 := _pn(B, 8, 0.0))[0][_t101[1] + 2 * (ldb * i + j)] = alpha_real * Bij_real - alpha_imag * Bij_imag
                    (_t102 := _pn(B, 8, 0.0))[0][_t102[1] + (2 * (ldb * i + j) + 1)] = alpha_real * Bij_imag + alpha_imag * Bij_real
        for i in range(n1):
            for j in range(n2 - 1, -1, -1):
                if nonunit:
                    Ajj_real = (_t103 := _pn(A, 8, 0.0))[0][_t103[1] + 2 * (lda * j + j)]
                    Ajj_imag = conj * (_t104 := _pn(A, 8, 0.0))[0][_t104[1] + (2 * (lda * j + j) + 1)]
                    s = xhypot(Ajj_real, Ajj_imag)
                    a_real = Ajj_real / s if s else _fdiv(Ajj_real, s)
                    a_imag = Ajj_imag / s if s else _fdiv(Ajj_imag, s)
                    Bij_real = (_t105 := _pn(B, 8, 0.0))[0][_t105[1] + 2 * (ldb * i + j)]
                    Bij_imag = (_t106 := _pn(B, 8, 0.0))[0][_t106[1] + (2 * (ldb * i + j) + 1)]
                    (_t107 := _pn(B, 8, 0.0))[0][_t107[1] + 2 * (ldb * i + j)] = (Bij_real * a_real + Bij_imag * a_imag) / s if s else _fdiv(Bij_real * a_real + Bij_imag * a_imag, s)
                    (_t108 := _pn(B, 8, 0.0))[0][_t108[1] + (2 * (ldb * i + j) + 1)] = (Bij_imag * a_real - Bij_real * a_imag) / s if s else _fdiv(Bij_imag * a_real - Bij_real * a_imag, s)
                Bij_real = (_t109 := _pn(B, 8, 0.0))[0][_t109[1] + 2 * (ldb * i + j)]
                Bij_imag = (_t110 := _pn(B, 8, 0.0))[0][_t110[1] + (2 * (ldb * i + j) + 1)]
                for k in range(j):
                    Ajk_real = (_t111 := _pn(A, 8, 0.0))[0][_t111[1] + 2 * (j * lda + k)]
                    Ajk_imag = conj * (_t112 := _pn(A, 8, 0.0))[0][_t112[1] + (2 * (j * lda + k) + 1)]
                    (_t113 := _pn(B, 8, 0.0))[0][_t113[1] + 2 * (ldb * i + k)] -= Ajk_real * Bij_real - Ajk_imag * Bij_imag
                    (_t114 := _pn(B, 8, 0.0))[0][_t114[1] + (2 * (ldb * i + k) + 1)] -= Ajk_real * Bij_imag + Ajk_imag * Bij_real
    elif (side == 142 and uplo == 122) and trans == 112:
        if not (alpha_real == 1.0 and alpha_imag == 0.0):
            for i in range(n1):
                for j in range(n2):
                    Bij_real = (_t115 := _pn(B, 8, 0.0))[0][_t115[1] + 2 * (ldb * i + j)]
                    Bij_imag = (_t116 := _pn(B, 8, 0.0))[0][_t116[1] + (2 * (ldb * i + j) + 1)]
                    (_t117 := _pn(B, 8, 0.0))[0][_t117[1] + 2 * (ldb * i + j)] = alpha_real * Bij_real - alpha_imag * Bij_imag
                    (_t118 := _pn(B, 8, 0.0))[0][_t118[1] + (2 * (ldb * i + j) + 1)] = alpha_real * Bij_imag + alpha_imag * Bij_real
        for i in range(n1):
            for j in range(n2):
                if nonunit:
                    Ajj_real = (_t119 := _pn(A, 8, 0.0))[0][_t119[1] + 2 * (lda * j + j)]
                    Ajj_imag = conj * (_t120 := _pn(A, 8, 0.0))[0][_t120[1] + (2 * (lda * j + j) + 1)]
                    s = xhypot(Ajj_real, Ajj_imag)
                    a_real = Ajj_real / s if s else _fdiv(Ajj_real, s)
                    a_imag = Ajj_imag / s if s else _fdiv(Ajj_imag, s)
                    Bij_real = (_t121 := _pn(B, 8, 0.0))[0][_t121[1] + 2 * (ldb * i + j)]
                    Bij_imag = (_t122 := _pn(B, 8, 0.0))[0][_t122[1] + (2 * (ldb * i + j) + 1)]
                    (_t123 := _pn(B, 8, 0.0))[0][_t123[1] + 2 * (ldb * i + j)] = (Bij_real * a_real + Bij_imag * a_imag) / s if s else _fdiv(Bij_real * a_real + Bij_imag * a_imag, s)
                    (_t124 := _pn(B, 8, 0.0))[0][_t124[1] + (2 * (ldb * i + j) + 1)] = (Bij_imag * a_real - Bij_real * a_imag) / s if s else _fdiv(Bij_imag * a_real - Bij_real * a_imag, s)
                Bij_real = (_t125 := _pn(B, 8, 0.0))[0][_t125[1] + 2 * (ldb * i + j)]
                Bij_imag = (_t126 := _pn(B, 8, 0.0))[0][_t126[1] + (2 * (ldb * i + j) + 1)]
                for k in range(j + 1, n2):
                    Akj_real = (_t127 := _pn(A, 8, 0.0))[0][_t127[1] + 2 * (k * lda + j)]
                    Akj_imag = conj * (_t128 := _pn(A, 8, 0.0))[0][_t128[1] + (2 * (k * lda + j) + 1)]
                    (_t129 := _pn(B, 8, 0.0))[0][_t129[1] + 2 * (ldb * i + k)] -= Akj_real * Bij_real - Akj_imag * Bij_imag
                    (_t130 := _pn(B, 8, 0.0))[0][_t130[1] + (2 * (ldb * i + k) + 1)] -= Akj_real * Bij_imag + Akj_imag * Bij_real
    else:
        cblas_xerbla(0, 'cblas/source_trsm_c.h', 'unrecognized operation')
from .._err import cblas_xerbla
