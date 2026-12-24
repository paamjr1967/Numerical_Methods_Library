"""Translated from cblas/ztbmv.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _pn

def cblas_ztbmv(order, Uplo, TransA, Diag, N, K, A, lda, X, incX):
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
    if K < 0:
        pos = 6
    if lda < (1 if 1 > K + 1 else K + 1):
        pos = 8
    if incX == 0:
        pos = 10
    if pos:
        cblas_xerbla(pos, 'cblas/source_tbmv_c.h', '')
    if (order == 101 and Trans == 111) and Uplo == 121 or ((order == 102 and Trans == 112) and Uplo == 122):
        ix = 0 if incX > 0 else (N - 1) * -incX
        for i in range(N):
            temp_r = 0.0
            temp_i = 0.0
            j_min = i + 1
            j_max = N if N < i + K + 1 else i + K + 1
            jx = (0 if incX > 0 else (N - 1) * -incX) + incX * j_min
            for j in range(j_min, j_max):
                x_real = (_t1 := _pn(X, 8, 0.0))[0][_t1[1] + 2 * jx]
                x_imag = (_t2 := _pn(X, 8, 0.0))[0][_t2[1] + (2 * jx + 1)]
                A_real = (_t3 := _pn(A, 8, 0.0))[0][_t3[1] + 2 * (lda * i + (j - i))]
                A_imag = conj * (_t4 := _pn(A, 8, 0.0))[0][_t4[1] + (2 * (lda * i + (j - i)) + 1)]
                temp_r += A_real * x_real - A_imag * x_imag
                temp_i += A_real * x_imag + A_imag * x_real
                jx += incX
            if nonunit:
                x_real = (_t5 := _pn(X, 8, 0.0))[0][_t5[1] + 2 * ix]
                x_imag = (_t6 := _pn(X, 8, 0.0))[0][_t6[1] + (2 * ix + 1)]
                A_real = (_t7 := _pn(A, 8, 0.0))[0][_t7[1] + 2 * (lda * i + 0)]
                A_imag = conj * (_t8 := _pn(A, 8, 0.0))[0][_t8[1] + (2 * (lda * i + 0) + 1)]
                (_t9 := _pn(X, 8, 0.0))[0][_t9[1] + 2 * ix] = temp_r + (A_real * x_real - A_imag * x_imag)
                (_t10 := _pn(X, 8, 0.0))[0][_t10[1] + (2 * ix + 1)] = temp_i + (A_real * x_imag + A_imag * x_real)
            else:
                (_t11 := _pn(X, 8, 0.0))[0][_t11[1] + 2 * ix] += temp_r
                (_t12 := _pn(X, 8, 0.0))[0][_t12[1] + (2 * ix + 1)] += temp_i
            ix += incX
    elif (order == 101 and Trans == 111) and Uplo == 122 or ((order == 102 and Trans == 112) and Uplo == 121):
        ix = (0 if incX > 0 else (N - 1) * -incX) + (N - 1) * incX
        for i in range(N - 1, -1, -1):
            temp_r = 0.0
            temp_i = 0.0
            j_min = 0 if K > i else i - K
            j_max = i
            jx = (0 if incX > 0 else (N - 1) * -incX) + j_min * incX
            for j in range(j_min, j_max):
                x_real = (_t13 := _pn(X, 8, 0.0))[0][_t13[1] + 2 * jx]
                x_imag = (_t14 := _pn(X, 8, 0.0))[0][_t14[1] + (2 * jx + 1)]
                A_real = (_t15 := _pn(A, 8, 0.0))[0][_t15[1] + 2 * (lda * i + (K - i + j))]
                A_imag = conj * (_t16 := _pn(A, 8, 0.0))[0][_t16[1] + (2 * (lda * i + (K - i + j)) + 1)]
                temp_r += A_real * x_real - A_imag * x_imag
                temp_i += A_real * x_imag + A_imag * x_real
                jx += incX
            if nonunit:
                x_real = (_t17 := _pn(X, 8, 0.0))[0][_t17[1] + 2 * ix]
                x_imag = (_t18 := _pn(X, 8, 0.0))[0][_t18[1] + (2 * ix + 1)]
                A_real = (_t19 := _pn(A, 8, 0.0))[0][_t19[1] + 2 * (lda * i + K)]
                A_imag = conj * (_t20 := _pn(A, 8, 0.0))[0][_t20[1] + (2 * (lda * i + K) + 1)]
                (_t21 := _pn(X, 8, 0.0))[0][_t21[1] + 2 * ix] = temp_r + (A_real * x_real - A_imag * x_imag)
                (_t22 := _pn(X, 8, 0.0))[0][_t22[1] + (2 * ix + 1)] = temp_i + (A_real * x_imag + A_imag * x_real)
            else:
                (_t23 := _pn(X, 8, 0.0))[0][_t23[1] + 2 * ix] += temp_r
                (_t24 := _pn(X, 8, 0.0))[0][_t24[1] + (2 * ix + 1)] += temp_i
            ix -= incX
    elif (order == 101 and Trans == 112) and Uplo == 121 or ((order == 102 and Trans == 111) and Uplo == 122):
        ix = (0 if incX > 0 else (N - 1) * -incX) + (N - 1) * incX
        for i in range(N - 1, -1, -1):
            temp_r = 0.0
            temp_i = 0.0
            j_min = 0 if K > i else i - K
            j_max = i
            jx = (0 if incX > 0 else (N - 1) * -incX) + j_min * incX
            for j in range(j_min, j_max):
                x_real = (_t25 := _pn(X, 8, 0.0))[0][_t25[1] + 2 * jx]
                x_imag = (_t26 := _pn(X, 8, 0.0))[0][_t26[1] + (2 * jx + 1)]
                A_real = (_t27 := _pn(A, 8, 0.0))[0][_t27[1] + 2 * (lda * j + (i - j))]
                A_imag = conj * (_t28 := _pn(A, 8, 0.0))[0][_t28[1] + (2 * (lda * j + (i - j)) + 1)]
                temp_r += A_real * x_real - A_imag * x_imag
                temp_i += A_real * x_imag + A_imag * x_real
                jx += incX
            if nonunit:
                x_real = (_t29 := _pn(X, 8, 0.0))[0][_t29[1] + 2 * ix]
                x_imag = (_t30 := _pn(X, 8, 0.0))[0][_t30[1] + (2 * ix + 1)]
                A_real = (_t31 := _pn(A, 8, 0.0))[0][_t31[1] + 2 * (lda * i + 0)]
                A_imag = conj * (_t32 := _pn(A, 8, 0.0))[0][_t32[1] + (2 * (lda * i + 0) + 1)]
                (_t33 := _pn(X, 8, 0.0))[0][_t33[1] + 2 * ix] = temp_r + (A_real * x_real - A_imag * x_imag)
                (_t34 := _pn(X, 8, 0.0))[0][_t34[1] + (2 * ix + 1)] = temp_i + (A_real * x_imag + A_imag * x_real)
            else:
                (_t35 := _pn(X, 8, 0.0))[0][_t35[1] + 2 * ix] += temp_r
                (_t36 := _pn(X, 8, 0.0))[0][_t36[1] + (2 * ix + 1)] += temp_i
            ix -= incX
    elif (order == 101 and Trans == 112) and Uplo == 122 or ((order == 102 and Trans == 111) and Uplo == 121):
        ix = 0 if incX > 0 else (N - 1) * -incX
        for i in range(N):
            temp_r = 0.0
            temp_i = 0.0
            j_min = i + 1
            j_max = N if N < i + K + 1 else i + K + 1
            jx = (0 if incX > 0 else (N - 1) * -incX) + j_min * incX
            for j in range(j_min, j_max):
                x_real = (_t37 := _pn(X, 8, 0.0))[0][_t37[1] + 2 * jx]
                x_imag = (_t38 := _pn(X, 8, 0.0))[0][_t38[1] + (2 * jx + 1)]
                A_real = (_t39 := _pn(A, 8, 0.0))[0][_t39[1] + 2 * (lda * j + (K - j + i))]
                A_imag = conj * (_t40 := _pn(A, 8, 0.0))[0][_t40[1] + (2 * (lda * j + (K - j + i)) + 1)]
                temp_r += A_real * x_real - A_imag * x_imag
                temp_i += A_real * x_imag + A_imag * x_real
                jx += incX
            if nonunit:
                x_real = (_t41 := _pn(X, 8, 0.0))[0][_t41[1] + 2 * ix]
                x_imag = (_t42 := _pn(X, 8, 0.0))[0][_t42[1] + (2 * ix + 1)]
                A_real = (_t43 := _pn(A, 8, 0.0))[0][_t43[1] + 2 * (lda * i + K)]
                A_imag = conj * (_t44 := _pn(A, 8, 0.0))[0][_t44[1] + (2 * (lda * i + K) + 1)]
                (_t45 := _pn(X, 8, 0.0))[0][_t45[1] + 2 * ix] = temp_r + (A_real * x_real - A_imag * x_imag)
                (_t46 := _pn(X, 8, 0.0))[0][_t46[1] + (2 * ix + 1)] = temp_i + (A_real * x_imag + A_imag * x_real)
            else:
                (_t47 := _pn(X, 8, 0.0))[0][_t47[1] + 2 * ix] += temp_r
                (_t48 := _pn(X, 8, 0.0))[0][_t48[1] + (2 * ix + 1)] += temp_i
            ix += incX
    else:
        cblas_xerbla(0, 'cblas/source_tbmv_c.h', 'unrecognized operation')
from .._err import cblas_xerbla
