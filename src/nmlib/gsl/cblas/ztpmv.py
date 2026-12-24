"""Translated from cblas/ztpmv.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _idiv, _pn

def cblas_ztpmv(order, Uplo, TransA, Diag, N, Ap, X, incX):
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
        cblas_xerbla(pos, 'cblas/source_tpmv_c.h', '')
    if (order == 101 and Trans == 111) and Uplo == 121 or ((order == 102 and Trans == 112) and Uplo == 122):
        ix = 0 if incX > 0 else (N - 1) * -incX
        for i in range(N):
            Aii_real = (_t1 := _pn(Ap, 8, 0.0))[0][_t1[1] + 2 * (_idiv((i - 1 + 1) * (2 * N - (i - 1)), 2) + i - i)]
            Aii_imag = conj * (_t2 := _pn(Ap, 8, 0.0))[0][_t2[1] + (2 * (_idiv((i - 1 + 1) * (2 * N - (i - 1)), 2) + i - i) + 1)]
            if nonunit:
                x_real = (_t3 := _pn(X, 8, 0.0))[0][_t3[1] + 2 * ix]
                x_imag = (_t4 := _pn(X, 8, 0.0))[0][_t4[1] + (2 * ix + 1)]
                temp_r = Aii_real * x_real - Aii_imag * x_imag
                temp_i = Aii_real * x_imag + Aii_imag * x_real
            else:
                temp_r = (_t5 := _pn(X, 8, 0.0))[0][_t5[1] + 2 * ix]
                temp_i = (_t6 := _pn(X, 8, 0.0))[0][_t6[1] + (2 * ix + 1)]
            jx = (0 if incX > 0 else (N - 1) * -incX) + (i + 1) * incX
            for j in range(i + 1, N):
                Aij_real = (_t7 := _pn(Ap, 8, 0.0))[0][_t7[1] + 2 * (_idiv((i - 1 + 1) * (2 * N - (i - 1)), 2) + j - i)]
                Aij_imag = conj * (_t8 := _pn(Ap, 8, 0.0))[0][_t8[1] + (2 * (_idiv((i - 1 + 1) * (2 * N - (i - 1)), 2) + j - i) + 1)]
                x_real = (_t9 := _pn(X, 8, 0.0))[0][_t9[1] + 2 * jx]
                x_imag = (_t10 := _pn(X, 8, 0.0))[0][_t10[1] + (2 * jx + 1)]
                temp_r += Aij_real * x_real - Aij_imag * x_imag
                temp_i += Aij_real * x_imag + Aij_imag * x_real
                jx += incX
            (_t11 := _pn(X, 8, 0.0))[0][_t11[1] + 2 * ix] = temp_r
            (_t12 := _pn(X, 8, 0.0))[0][_t12[1] + (2 * ix + 1)] = temp_i
            ix += incX
    elif (order == 101 and Trans == 111) and Uplo == 122 or ((order == 102 and Trans == 112) and Uplo == 121):
        ix = (0 if incX > 0 else (N - 1) * -incX) + incX * (N - 1)
        for i in range(N - 1, -1, -1):
            Aii_real = (_t13 := _pn(Ap, 8, 0.0))[0][_t13[1] + 2 * (_idiv(i * (i + 1), 2) + i)]
            Aii_imag = conj * (_t14 := _pn(Ap, 8, 0.0))[0][_t14[1] + (2 * (_idiv(i * (i + 1), 2) + i) + 1)]
            if nonunit:
                x_real = (_t15 := _pn(X, 8, 0.0))[0][_t15[1] + 2 * ix]
                x_imag = (_t16 := _pn(X, 8, 0.0))[0][_t16[1] + (2 * ix + 1)]
                temp_r = Aii_real * x_real - Aii_imag * x_imag
                temp_i = Aii_real * x_imag + Aii_imag * x_real
            else:
                temp_r = (_t17 := _pn(X, 8, 0.0))[0][_t17[1] + 2 * ix]
                temp_i = (_t18 := _pn(X, 8, 0.0))[0][_t18[1] + (2 * ix + 1)]
            jx = 0 if incX > 0 else (N - 1) * -incX
            for j in range(i):
                Aij_real = (_t19 := _pn(Ap, 8, 0.0))[0][_t19[1] + 2 * (_idiv(i * (i + 1), 2) + j)]
                Aij_imag = conj * (_t20 := _pn(Ap, 8, 0.0))[0][_t20[1] + (2 * (_idiv(i * (i + 1), 2) + j) + 1)]
                x_real = (_t21 := _pn(X, 8, 0.0))[0][_t21[1] + 2 * jx]
                x_imag = (_t22 := _pn(X, 8, 0.0))[0][_t22[1] + (2 * jx + 1)]
                temp_r += Aij_real * x_real - Aij_imag * x_imag
                temp_i += Aij_real * x_imag + Aij_imag * x_real
                jx += incX
            (_t23 := _pn(X, 8, 0.0))[0][_t23[1] + 2 * ix] = temp_r
            (_t24 := _pn(X, 8, 0.0))[0][_t24[1] + (2 * ix + 1)] = temp_i
            ix -= incX
    elif (order == 101 and Trans == 112) and Uplo == 121 or ((order == 102 and Trans == 111) and Uplo == 122):
        ix = (0 if incX > 0 else (N - 1) * -incX) + incX * (N - 1)
        for i in range(N - 1, -1, -1):
            Aii_real = (_t25 := _pn(Ap, 8, 0.0))[0][_t25[1] + 2 * (_idiv((i - 1 + 1) * (2 * N - (i - 1)), 2) + i - i)]
            Aii_imag = conj * (_t26 := _pn(Ap, 8, 0.0))[0][_t26[1] + (2 * (_idiv((i - 1 + 1) * (2 * N - (i - 1)), 2) + i - i) + 1)]
            if nonunit:
                x_real = (_t27 := _pn(X, 8, 0.0))[0][_t27[1] + 2 * ix]
                x_imag = (_t28 := _pn(X, 8, 0.0))[0][_t28[1] + (2 * ix + 1)]
                temp_r = Aii_real * x_real - Aii_imag * x_imag
                temp_i = Aii_real * x_imag + Aii_imag * x_real
            else:
                temp_r = (_t29 := _pn(X, 8, 0.0))[0][_t29[1] + 2 * ix]
                temp_i = (_t30 := _pn(X, 8, 0.0))[0][_t30[1] + (2 * ix + 1)]
            jx = 0 if incX > 0 else (N - 1) * -incX
            for j in range(i):
                x_real = (_t31 := _pn(X, 8, 0.0))[0][_t31[1] + 2 * jx]
                x_imag = (_t32 := _pn(X, 8, 0.0))[0][_t32[1] + (2 * jx + 1)]
                Aji_real = (_t33 := _pn(Ap, 8, 0.0))[0][_t33[1] + 2 * (_idiv((j - 1 + 1) * (2 * N - (j - 1)), 2) + i - j)]
                Aji_imag = conj * (_t34 := _pn(Ap, 8, 0.0))[0][_t34[1] + (2 * (_idiv((j - 1 + 1) * (2 * N - (j - 1)), 2) + i - j) + 1)]
                temp_r += Aji_real * x_real - Aji_imag * x_imag
                temp_i += Aji_real * x_imag + Aji_imag * x_real
                jx += incX
            (_t35 := _pn(X, 8, 0.0))[0][_t35[1] + 2 * ix] = temp_r
            (_t36 := _pn(X, 8, 0.0))[0][_t36[1] + (2 * ix + 1)] = temp_i
            ix -= incX
    elif (order == 101 and Trans == 112) and Uplo == 122 or ((order == 102 and Trans == 111) and Uplo == 121):
        ix = 0 if incX > 0 else (N - 1) * -incX
        for i in range(N):
            Aii_real = (_t37 := _pn(Ap, 8, 0.0))[0][_t37[1] + 2 * (_idiv(i * (i + 1), 2) + i)]
            Aii_imag = conj * (_t38 := _pn(Ap, 8, 0.0))[0][_t38[1] + (2 * (_idiv(i * (i + 1), 2) + i) + 1)]
            if nonunit:
                x_real = (_t39 := _pn(X, 8, 0.0))[0][_t39[1] + 2 * ix]
                x_imag = (_t40 := _pn(X, 8, 0.0))[0][_t40[1] + (2 * ix + 1)]
                temp_r = Aii_real * x_real - Aii_imag * x_imag
                temp_i = Aii_real * x_imag + Aii_imag * x_real
            else:
                temp_r = (_t41 := _pn(X, 8, 0.0))[0][_t41[1] + 2 * ix]
                temp_i = (_t42 := _pn(X, 8, 0.0))[0][_t42[1] + (2 * ix + 1)]
            jx = (0 if incX > 0 else (N - 1) * -incX) + (i + 1) * incX
            for j in range(i + 1, N):
                x_real = (_t43 := _pn(X, 8, 0.0))[0][_t43[1] + 2 * jx]
                x_imag = (_t44 := _pn(X, 8, 0.0))[0][_t44[1] + (2 * jx + 1)]
                Aji_real = (_t45 := _pn(Ap, 8, 0.0))[0][_t45[1] + 2 * (_idiv(j * (j + 1), 2) + i)]
                Aji_imag = conj * (_t46 := _pn(Ap, 8, 0.0))[0][_t46[1] + (2 * (_idiv(j * (j + 1), 2) + i) + 1)]
                temp_r += Aji_real * x_real - Aji_imag * x_imag
                temp_i += Aji_real * x_imag + Aji_imag * x_real
                jx += incX
            (_t47 := _pn(X, 8, 0.0))[0][_t47[1] + 2 * ix] = temp_r
            (_t48 := _pn(X, 8, 0.0))[0][_t48[1] + (2 * ix + 1)] = temp_i
            ix += incX
    else:
        cblas_xerbla(0, 'cblas/source_tpmv_c.h', 'unrecognized operation')
from .._err import cblas_xerbla
