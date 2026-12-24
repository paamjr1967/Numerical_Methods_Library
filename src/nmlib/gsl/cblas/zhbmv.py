"""Translated from cblas/zhbmv.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _pn

def cblas_zhbmv(order, Uplo, N, K, alpha, A, lda, X, incX, beta, Y, incY):
    conj = -1 if order == 102 else 1
    pos = 0
    if order != 101 and order != 102:
        pos = 1
    if Uplo != 121 and Uplo != 122:
        pos = 2
    if N < 0:
        pos = 3
    if K < 0:
        pos = 4
    if lda < (1 if 1 > K + 1 else K + 1):
        pos = 7
    if incX == 0:
        pos = 9
    if incY == 0:
        pos = 12
    if pos:
        cblas_xerbla(pos, 'cblas/source_hbmv.h', '')
    alpha_real = (_t1 := _pn(alpha, 8, 0.0))[0][_t1[1]]
    alpha_imag = (_t2 := _pn(alpha, 8, 0.0))[0][_t2[1] + 1]
    beta_real = (_t3 := _pn(beta, 8, 0.0))[0][_t3[1]]
    beta_imag = (_t4 := _pn(beta, 8, 0.0))[0][_t4[1] + 1]
    if N == 0:
        return
    if (alpha_real == 0.0 and alpha_imag == 0.0) and (beta_real == 1.0 and beta_imag == 0.0):
        return
    if beta_real == 0.0 and beta_imag == 0.0:
        iy = 0 if incY > 0 else (N - 1) * -incY
        for i in range(N):
            (_t5 := _pn(Y, 8, 0.0))[0][_t5[1] + 2 * iy] = 0.0
            (_t6 := _pn(Y, 8, 0.0))[0][_t6[1] + (2 * iy + 1)] = 0.0
            iy += incY
    elif not (beta_real == 1.0 and beta_imag == 0.0):
        iy = 0 if incY > 0 else (N - 1) * -incY
        for i in range(N):
            y_real = (_t7 := _pn(Y, 8, 0.0))[0][_t7[1] + 2 * iy]
            y_imag = (_t8 := _pn(Y, 8, 0.0))[0][_t8[1] + (2 * iy + 1)]
            tmpR = y_real * beta_real - y_imag * beta_imag
            tmpI = y_real * beta_imag + y_imag * beta_real
            (_t9 := _pn(Y, 8, 0.0))[0][_t9[1] + 2 * iy] = tmpR
            (_t10 := _pn(Y, 8, 0.0))[0][_t10[1] + (2 * iy + 1)] = tmpI
            iy += incY
    if alpha_real == 0.0 and alpha_imag == 0.0:
        return
    if order == 101 and Uplo == 121 or (order == 102 and Uplo == 122):
        ix = 0 if incX > 0 else (N - 1) * -incX
        iy = 0 if incY > 0 else (N - 1) * -incY
        for i in range(N):
            x_real = (_t11 := _pn(X, 8, 0.0))[0][_t11[1] + 2 * ix]
            x_imag = (_t12 := _pn(X, 8, 0.0))[0][_t12[1] + (2 * ix + 1)]
            temp1_real = alpha_real * x_real - alpha_imag * x_imag
            temp1_imag = alpha_real * x_imag + alpha_imag * x_real
            temp2_real = 0.0
            temp2_imag = 0.0
            j_min = i + 1
            j_max = N if N < i + K + 1 else i + K + 1
            jx = (0 if incX > 0 else (N - 1) * -incX) + j_min * incX
            jy = (0 if incY > 0 else (N - 1) * -incY) + j_min * incY
            Aii_real = (_t13 := _pn(A, 8, 0.0))[0][_t13[1] + 2 * (lda * i + 0)]
            (_t14 := _pn(Y, 8, 0.0))[0][_t14[1] + 2 * iy] += temp1_real * Aii_real
            (_t15 := _pn(Y, 8, 0.0))[0][_t15[1] + (2 * iy + 1)] += temp1_imag * Aii_real
            for j in range(j_min, j_max):
                Aij_real = (_t16 := _pn(A, 8, 0.0))[0][_t16[1] + 2 * (lda * i + (j - i))]
                Aij_imag = conj * (_t17 := _pn(A, 8, 0.0))[0][_t17[1] + (2 * (lda * i + (j - i)) + 1)]
                (_t18 := _pn(Y, 8, 0.0))[0][_t18[1] + 2 * jy] += temp1_real * Aij_real - temp1_imag * -Aij_imag
                (_t19 := _pn(Y, 8, 0.0))[0][_t19[1] + (2 * jy + 1)] += temp1_real * -Aij_imag + temp1_imag * Aij_real
                x_real = (_t20 := _pn(X, 8, 0.0))[0][_t20[1] + 2 * jx]
                x_imag = (_t21 := _pn(X, 8, 0.0))[0][_t21[1] + (2 * jx + 1)]
                temp2_real += x_real * Aij_real - x_imag * Aij_imag
                temp2_imag += x_real * Aij_imag + x_imag * Aij_real
                jx += incX
                jy += incY
            (_t22 := _pn(Y, 8, 0.0))[0][_t22[1] + 2 * iy] += alpha_real * temp2_real - alpha_imag * temp2_imag
            (_t23 := _pn(Y, 8, 0.0))[0][_t23[1] + (2 * iy + 1)] += alpha_real * temp2_imag + alpha_imag * temp2_real
            ix += incX
            iy += incY
    elif order == 101 and Uplo == 122 or (order == 102 and Uplo == 121):
        ix = 0 if incX > 0 else (N - 1) * -incX
        iy = 0 if incY > 0 else (N - 1) * -incY
        for i in range(N):
            x_real = (_t24 := _pn(X, 8, 0.0))[0][_t24[1] + 2 * ix]
            x_imag = (_t25 := _pn(X, 8, 0.0))[0][_t25[1] + (2 * ix + 1)]
            temp1_real = alpha_real * x_real - alpha_imag * x_imag
            temp1_imag = alpha_real * x_imag + alpha_imag * x_real
            temp2_real = 0.0
            temp2_imag = 0.0
            j_min = 0 if K > i else i - K
            j_max = i
            jx = (0 if incX > 0 else (N - 1) * -incX) + j_min * incX
            jy = (0 if incY > 0 else (N - 1) * -incY) + j_min * incY
            for j in range(j_min, j_max):
                Aij_real = (_t26 := _pn(A, 8, 0.0))[0][_t26[1] + 2 * (i * lda + (K - i + j))]
                Aij_imag = conj * (_t27 := _pn(A, 8, 0.0))[0][_t27[1] + (2 * (i * lda + (K - i + j)) + 1)]
                (_t28 := _pn(Y, 8, 0.0))[0][_t28[1] + 2 * jy] += temp1_real * Aij_real - temp1_imag * -Aij_imag
                (_t29 := _pn(Y, 8, 0.0))[0][_t29[1] + (2 * jy + 1)] += temp1_real * -Aij_imag + temp1_imag * Aij_real
                x_real = (_t30 := _pn(X, 8, 0.0))[0][_t30[1] + 2 * jx]
                x_imag = (_t31 := _pn(X, 8, 0.0))[0][_t31[1] + (2 * jx + 1)]
                temp2_real += x_real * Aij_real - x_imag * Aij_imag
                temp2_imag += x_real * Aij_imag + x_imag * Aij_real
                jx += incX
                jy += incY
            Aii_real = (_t32 := _pn(A, 8, 0.0))[0][_t32[1] + 2 * (lda * i + K)]
            (_t33 := _pn(Y, 8, 0.0))[0][_t33[1] + 2 * iy] += temp1_real * Aii_real
            (_t34 := _pn(Y, 8, 0.0))[0][_t34[1] + (2 * iy + 1)] += temp1_imag * Aii_real
            (_t35 := _pn(Y, 8, 0.0))[0][_t35[1] + 2 * iy] += alpha_real * temp2_real - alpha_imag * temp2_imag
            (_t36 := _pn(Y, 8, 0.0))[0][_t36[1] + (2 * iy + 1)] += alpha_real * temp2_imag + alpha_imag * temp2_real
            ix += incX
            iy += incY
    else:
        cblas_xerbla(0, 'cblas/source_hbmv.h', 'unrecognized operation')
from .._err import cblas_xerbla
