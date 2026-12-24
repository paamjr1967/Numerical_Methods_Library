"""Translated from cblas/ztpsv.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _idiv, _pn, _sqrt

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

def cblas_ztpsv(order, Uplo, TransA, Diag, N, Ap, X, incX):
    conj = -1 if TransA == 113 else 1
    Trans = TransA if TransA != 113 else 112
    nonunit = Diag == 131
    pos = 0
    if order != 101 and order != 102:
        pos = 1
    if Uplo != 121 and Uplo != 122:
        pos = 2
    if (TransA != 111 and TransA != 112) and TransA != 113:
        pos = 3
    if Diag != 131 and Diag != 132:
        pos = 4
    if N < 0:
        pos = 5
    if incX == 0:
        pos = 8
    if pos:
        cblas_xerbla(pos, 'cblas/source_tpsv_c.h', '')
    if N == 0:
        return
    if (order == 101 and Trans == 111) and Uplo == 121 or ((order == 102 and Trans == 112) and Uplo == 122):
        ix = (0 if incX > 0 else (N - 1) * -incX) + incX * (N - 1)
        if nonunit:
            a_real = (_t1 := _pn(Ap, 8, 0.0))[0][_t1[1] + 2 * (_idiv((N - 1 - 1 + 1) * (2 * N - (N - 1 - 1)), 2) + (N - 1) - (N - 1))]
            a_imag = conj * (_t2 := _pn(Ap, 8, 0.0))[0][_t2[1] + (2 * (_idiv((N - 1 - 1 + 1) * (2 * N - (N - 1 - 1)), 2) + (N - 1) - (N - 1)) + 1)]
            x_real = (_t3 := _pn(X, 8, 0.0))[0][_t3[1] + 2 * ix]
            x_imag = (_t4 := _pn(X, 8, 0.0))[0][_t4[1] + (2 * ix + 1)]
            s = xhypot(a_real, a_imag)
            b_real = a_real / s if s else _fdiv(a_real, s)
            b_imag = a_imag / s if s else _fdiv(a_imag, s)
            (_t5 := _pn(X, 8, 0.0))[0][_t5[1] + 2 * ix] = (x_real * b_real + x_imag * b_imag) / s if s else _fdiv(x_real * b_real + x_imag * b_imag, s)
            (_t6 := _pn(X, 8, 0.0))[0][_t6[1] + (2 * ix + 1)] = (x_imag * b_real - b_imag * x_real) / s if s else _fdiv(x_imag * b_real - b_imag * x_real, s)
        ix -= incX
        for i in range(N - 1 - 1, -1, -1):
            tmp_real = (_t7 := _pn(X, 8, 0.0))[0][_t7[1] + 2 * ix]
            tmp_imag = (_t8 := _pn(X, 8, 0.0))[0][_t8[1] + (2 * ix + 1)]
            jx = ix + incX
            for j in range(i + 1, N):
                Aij_real = (_t9 := _pn(Ap, 8, 0.0))[0][_t9[1] + 2 * (_idiv((i - 1 + 1) * (2 * N - (i - 1)), 2) + j - i)]
                Aij_imag = conj * (_t10 := _pn(Ap, 8, 0.0))[0][_t10[1] + (2 * (_idiv((i - 1 + 1) * (2 * N - (i - 1)), 2) + j - i) + 1)]
                x_real = (_t11 := _pn(X, 8, 0.0))[0][_t11[1] + 2 * jx]
                x_imag = (_t12 := _pn(X, 8, 0.0))[0][_t12[1] + (2 * jx + 1)]
                tmp_real -= Aij_real * x_real - Aij_imag * x_imag
                tmp_imag -= Aij_real * x_imag + Aij_imag * x_real
                jx += incX
            if nonunit:
                a_real = (_t13 := _pn(Ap, 8, 0.0))[0][_t13[1] + 2 * (_idiv((i - 1 + 1) * (2 * N - (i - 1)), 2) + i - i)]
                a_imag = conj * (_t14 := _pn(Ap, 8, 0.0))[0][_t14[1] + (2 * (_idiv((i - 1 + 1) * (2 * N - (i - 1)), 2) + i - i) + 1)]
                s = xhypot(a_real, a_imag)
                b_real = a_real / s if s else _fdiv(a_real, s)
                b_imag = a_imag / s if s else _fdiv(a_imag, s)
                (_t15 := _pn(X, 8, 0.0))[0][_t15[1] + 2 * ix] = (tmp_real * b_real + tmp_imag * b_imag) / s if s else _fdiv(tmp_real * b_real + tmp_imag * b_imag, s)
                (_t16 := _pn(X, 8, 0.0))[0][_t16[1] + (2 * ix + 1)] = (tmp_imag * b_real - tmp_real * b_imag) / s if s else _fdiv(tmp_imag * b_real - tmp_real * b_imag, s)
            else:
                (_t17 := _pn(X, 8, 0.0))[0][_t17[1] + 2 * ix] = tmp_real
                (_t18 := _pn(X, 8, 0.0))[0][_t18[1] + (2 * ix + 1)] = tmp_imag
            ix -= incX
    elif (order == 101 and Trans == 111) and Uplo == 122 or ((order == 102 and Trans == 112) and Uplo == 121):
        ix = 0 if incX > 0 else (N - 1) * -incX
        if nonunit:
            a_real = (_t19 := _pn(Ap, 8, 0.0))[0][_t19[1]]
            a_imag = conj * (_t20 := _pn(Ap, 8, 0.0))[0][_t20[1] + 1]
            x_real = (_t21 := _pn(X, 8, 0.0))[0][_t21[1] + 2 * ix]
            x_imag = (_t22 := _pn(X, 8, 0.0))[0][_t22[1] + (2 * ix + 1)]
            s = xhypot(a_real, a_imag)
            b_real = a_real / s if s else _fdiv(a_real, s)
            b_imag = a_imag / s if s else _fdiv(a_imag, s)
            (_t23 := _pn(X, 8, 0.0))[0][_t23[1] + 2 * ix] = (x_real * b_real + x_imag * b_imag) / s if s else _fdiv(x_real * b_real + x_imag * b_imag, s)
            (_t24 := _pn(X, 8, 0.0))[0][_t24[1] + (2 * ix + 1)] = (x_imag * b_real - b_imag * x_real) / s if s else _fdiv(x_imag * b_real - b_imag * x_real, s)
        ix += incX
        for i in range(1, N):
            tmp_real = (_t25 := _pn(X, 8, 0.0))[0][_t25[1] + 2 * ix]
            tmp_imag = (_t26 := _pn(X, 8, 0.0))[0][_t26[1] + (2 * ix + 1)]
            jx = 0 if incX > 0 else (N - 1) * -incX
            for j in range(i):
                Aij_real = (_t27 := _pn(Ap, 8, 0.0))[0][_t27[1] + 2 * (_idiv(i * (i + 1), 2) + j)]
                Aij_imag = conj * (_t28 := _pn(Ap, 8, 0.0))[0][_t28[1] + (2 * (_idiv(i * (i + 1), 2) + j) + 1)]
                x_real = (_t29 := _pn(X, 8, 0.0))[0][_t29[1] + 2 * jx]
                x_imag = (_t30 := _pn(X, 8, 0.0))[0][_t30[1] + (2 * jx + 1)]
                tmp_real -= Aij_real * x_real - Aij_imag * x_imag
                tmp_imag -= Aij_real * x_imag + Aij_imag * x_real
                jx += incX
            if nonunit:
                a_real = (_t31 := _pn(Ap, 8, 0.0))[0][_t31[1] + 2 * (_idiv(i * (i + 1), 2) + i)]
                a_imag = conj * (_t32 := _pn(Ap, 8, 0.0))[0][_t32[1] + (2 * (_idiv(i * (i + 1), 2) + i) + 1)]
                s = xhypot(a_real, a_imag)
                b_real = a_real / s if s else _fdiv(a_real, s)
                b_imag = a_imag / s if s else _fdiv(a_imag, s)
                (_t33 := _pn(X, 8, 0.0))[0][_t33[1] + 2 * ix] = (tmp_real * b_real + tmp_imag * b_imag) / s if s else _fdiv(tmp_real * b_real + tmp_imag * b_imag, s)
                (_t34 := _pn(X, 8, 0.0))[0][_t34[1] + (2 * ix + 1)] = (tmp_imag * b_real - tmp_real * b_imag) / s if s else _fdiv(tmp_imag * b_real - tmp_real * b_imag, s)
            else:
                (_t35 := _pn(X, 8, 0.0))[0][_t35[1] + 2 * ix] = tmp_real
                (_t36 := _pn(X, 8, 0.0))[0][_t36[1] + (2 * ix + 1)] = tmp_imag
            ix += incX
    elif (order == 101 and Trans == 112) and Uplo == 121 or ((order == 102 and Trans == 111) and Uplo == 122):
        ix = 0 if incX > 0 else (N - 1) * -incX
        if nonunit:
            a_real = (_t37 := _pn(Ap, 8, 0.0))[0][_t37[1] + 2 * (_idiv(0 * (2 * N - -1), 2) + 0 - 0)]
            a_imag = conj * (_t38 := _pn(Ap, 8, 0.0))[0][_t38[1] + (2 * (_idiv(0 * (2 * N - -1), 2) + 0 - 0) + 1)]
            x_real = (_t39 := _pn(X, 8, 0.0))[0][_t39[1] + 2 * ix]
            x_imag = (_t40 := _pn(X, 8, 0.0))[0][_t40[1] + (2 * ix + 1)]
            s = xhypot(a_real, a_imag)
            b_real = a_real / s if s else _fdiv(a_real, s)
            b_imag = a_imag / s if s else _fdiv(a_imag, s)
            (_t41 := _pn(X, 8, 0.0))[0][_t41[1] + 2 * ix] = (x_real * b_real + x_imag * b_imag) / s if s else _fdiv(x_real * b_real + x_imag * b_imag, s)
            (_t42 := _pn(X, 8, 0.0))[0][_t42[1] + (2 * ix + 1)] = (x_imag * b_real - b_imag * x_real) / s if s else _fdiv(x_imag * b_real - b_imag * x_real, s)
        ix += incX
        for i in range(1, N):
            tmp_real = (_t43 := _pn(X, 8, 0.0))[0][_t43[1] + 2 * ix]
            tmp_imag = (_t44 := _pn(X, 8, 0.0))[0][_t44[1] + (2 * ix + 1)]
            jx = 0 if incX > 0 else (N - 1) * -incX
            for j in range(i):
                Aij_real = (_t45 := _pn(Ap, 8, 0.0))[0][_t45[1] + 2 * (_idiv((j - 1 + 1) * (2 * N - (j - 1)), 2) + i - j)]
                Aij_imag = conj * (_t46 := _pn(Ap, 8, 0.0))[0][_t46[1] + (2 * (_idiv((j - 1 + 1) * (2 * N - (j - 1)), 2) + i - j) + 1)]
                x_real = (_t47 := _pn(X, 8, 0.0))[0][_t47[1] + 2 * jx]
                x_imag = (_t48 := _pn(X, 8, 0.0))[0][_t48[1] + (2 * jx + 1)]
                tmp_real -= Aij_real * x_real - Aij_imag * x_imag
                tmp_imag -= Aij_real * x_imag + Aij_imag * x_real
                jx += incX
            if nonunit:
                a_real = (_t49 := _pn(Ap, 8, 0.0))[0][_t49[1] + 2 * (_idiv((i - 1 + 1) * (2 * N - (i - 1)), 2) + i - i)]
                a_imag = conj * (_t50 := _pn(Ap, 8, 0.0))[0][_t50[1] + (2 * (_idiv((i - 1 + 1) * (2 * N - (i - 1)), 2) + i - i) + 1)]
                s = xhypot(a_real, a_imag)
                b_real = a_real / s if s else _fdiv(a_real, s)
                b_imag = a_imag / s if s else _fdiv(a_imag, s)
                (_t51 := _pn(X, 8, 0.0))[0][_t51[1] + 2 * ix] = (tmp_real * b_real + tmp_imag * b_imag) / s if s else _fdiv(tmp_real * b_real + tmp_imag * b_imag, s)
                (_t52 := _pn(X, 8, 0.0))[0][_t52[1] + (2 * ix + 1)] = (tmp_imag * b_real - tmp_real * b_imag) / s if s else _fdiv(tmp_imag * b_real - tmp_real * b_imag, s)
            else:
                (_t53 := _pn(X, 8, 0.0))[0][_t53[1] + 2 * ix] = tmp_real
                (_t54 := _pn(X, 8, 0.0))[0][_t54[1] + (2 * ix + 1)] = tmp_imag
            ix += incX
    elif (order == 101 and Trans == 112) and Uplo == 122 or ((order == 102 and Trans == 111) and Uplo == 121):
        ix = (0 if incX > 0 else (N - 1) * -incX) + incX * (N - 1)
        if nonunit:
            a_real = (_t55 := _pn(Ap, 8, 0.0))[0][_t55[1] + 2 * (_idiv((N - 1) * (N - 1 + 1), 2) + (N - 1))]
            a_imag = conj * (_t56 := _pn(Ap, 8, 0.0))[0][_t56[1] + (2 * (_idiv((N - 1) * (N - 1 + 1), 2) + (N - 1)) + 1)]
            x_real = (_t57 := _pn(X, 8, 0.0))[0][_t57[1] + 2 * ix]
            x_imag = (_t58 := _pn(X, 8, 0.0))[0][_t58[1] + (2 * ix + 1)]
            s = xhypot(a_real, a_imag)
            b_real = a_real / s if s else _fdiv(a_real, s)
            b_imag = a_imag / s if s else _fdiv(a_imag, s)
            (_t59 := _pn(X, 8, 0.0))[0][_t59[1] + 2 * ix] = (x_real * b_real + x_imag * b_imag) / s if s else _fdiv(x_real * b_real + x_imag * b_imag, s)
            (_t60 := _pn(X, 8, 0.0))[0][_t60[1] + (2 * ix + 1)] = (x_imag * b_real - b_imag * x_real) / s if s else _fdiv(x_imag * b_real - b_imag * x_real, s)
        ix -= incX
        for i in range(N - 1 - 1, -1, -1):
            tmp_real = (_t61 := _pn(X, 8, 0.0))[0][_t61[1] + 2 * ix]
            tmp_imag = (_t62 := _pn(X, 8, 0.0))[0][_t62[1] + (2 * ix + 1)]
            jx = ix + incX
            for j in range(i + 1, N):
                Aij_real = (_t63 := _pn(Ap, 8, 0.0))[0][_t63[1] + 2 * (_idiv(j * (j + 1), 2) + i)]
                Aij_imag = conj * (_t64 := _pn(Ap, 8, 0.0))[0][_t64[1] + (2 * (_idiv(j * (j + 1), 2) + i) + 1)]
                x_real = (_t65 := _pn(X, 8, 0.0))[0][_t65[1] + 2 * jx]
                x_imag = (_t66 := _pn(X, 8, 0.0))[0][_t66[1] + (2 * jx + 1)]
                tmp_real -= Aij_real * x_real - Aij_imag * x_imag
                tmp_imag -= Aij_real * x_imag + Aij_imag * x_real
                jx += incX
            if nonunit:
                a_real = (_t67 := _pn(Ap, 8, 0.0))[0][_t67[1] + 2 * (_idiv(i * (i + 1), 2) + i)]
                a_imag = conj * (_t68 := _pn(Ap, 8, 0.0))[0][_t68[1] + (2 * (_idiv(i * (i + 1), 2) + i) + 1)]
                s = xhypot(a_real, a_imag)
                b_real = a_real / s if s else _fdiv(a_real, s)
                b_imag = a_imag / s if s else _fdiv(a_imag, s)
                (_t69 := _pn(X, 8, 0.0))[0][_t69[1] + 2 * ix] = (tmp_real * b_real + tmp_imag * b_imag) / s if s else _fdiv(tmp_real * b_real + tmp_imag * b_imag, s)
                (_t70 := _pn(X, 8, 0.0))[0][_t70[1] + (2 * ix + 1)] = (tmp_imag * b_real - tmp_real * b_imag) / s if s else _fdiv(tmp_imag * b_real - tmp_real * b_imag, s)
            else:
                (_t71 := _pn(X, 8, 0.0))[0][_t71[1] + 2 * ix] = tmp_real
                (_t72 := _pn(X, 8, 0.0))[0][_t72[1] + (2 * ix + 1)] = tmp_imag
            ix -= incX
    else:
        cblas_xerbla(0, 'cblas/source_tpsv_c.h', 'unrecognized operation')
from .._err import cblas_xerbla
