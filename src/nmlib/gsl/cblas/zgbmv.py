"""Translated from cblas/zgbmv.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _pn

def cblas_zgbmv(order, TransA, M, N, KL, KU, alpha, A, lda, X, incX, beta, Y, incY):
    alpha_real = (_t1 := _pn(alpha, 8, 0.0))[0][_t1[1]]
    alpha_imag = (_t2 := _pn(alpha, 8, 0.0))[0][_t2[1] + 1]
    beta_real = (_t3 := _pn(beta, 8, 0.0))[0][_t3[1]]
    beta_imag = (_t4 := _pn(beta, 8, 0.0))[0][_t4[1] + 1]
    pos = 0
    if order != 101 and order != 102:
        pos = 1
    if (TransA != 111 and TransA != 112) and TransA != 113:
        pos = 2
    if M < 0:
        pos = 3
    if N < 0:
        pos = 4
    if KL < 0:
        pos = 5
    if KU < 0:
        pos = 6
    if lda < (1 if 1 > KL + KU + 1 else KL + KU + 1):
        pos = 9
    if incX == 0:
        pos = 11
    if incY == 0:
        pos = 14
    if pos:
        cblas_xerbla(pos, 'cblas/source_gbmv_c.h', '')
    if M == 0 or N == 0:
        return
    if (alpha_real == 0.0 and alpha_imag == 0.0) and (beta_real == 1.0 and beta_imag == 0.0):
        return
    if TransA == 111:
        lenX = N
        lenY = M
        L = KL
        U = KU
    else:
        lenX = M
        lenY = N
        L = KU
        U = KL
    if beta_real == 0.0 and beta_imag == 0.0:
        iy = 0 if incY > 0 else (lenY - 1) * -incY
        for i in range(lenY):
            (_t5 := _pn(Y, 8, 0.0))[0][_t5[1] + 2 * iy] = 0.0
            (_t6 := _pn(Y, 8, 0.0))[0][_t6[1] + (2 * iy + 1)] = 0.0
            iy += incY
    elif not (beta_real == 1.0 and beta_imag == 0.0):
        iy = 0 if incY > 0 else (lenY - 1) * -incY
        for i in range(lenY):
            y_real = (_t7 := _pn(Y, 8, 0.0))[0][_t7[1] + 2 * iy]
            y_imag = (_t8 := _pn(Y, 8, 0.0))[0][_t8[1] + (2 * iy + 1)]
            tmpR = y_real * beta_real - y_imag * beta_imag
            tmpI = y_real * beta_imag + y_imag * beta_real
            (_t9 := _pn(Y, 8, 0.0))[0][_t9[1] + 2 * iy] = tmpR
            (_t10 := _pn(Y, 8, 0.0))[0][_t10[1] + (2 * iy + 1)] = tmpI
            iy += incY
    if alpha_real == 0.0 and alpha_imag == 0.0:
        return
    if order == 101 and TransA == 111 or (order == 102 and TransA == 112):
        iy = 0 if incY > 0 else (lenY - 1) * -incY
        for i in range(lenY):
            dotR = 0.0
            dotI = 0.0
            j_min = i - L if i > L else 0
            j_max = lenX if lenX < i + U + 1 else i + U + 1
            ix = (0 if incX > 0 else (lenX - 1) * -incX) + j_min * incX
            for j in range(j_min, j_max):
                x_real = (_t11 := _pn(X, 8, 0.0))[0][_t11[1] + 2 * ix]
                x_imag = (_t12 := _pn(X, 8, 0.0))[0][_t12[1] + (2 * ix + 1)]
                A_real = (_t13 := _pn(A, 8, 0.0))[0][_t13[1] + 2 * (lda * i + (L + j - i))]
                A_imag = (_t14 := _pn(A, 8, 0.0))[0][_t14[1] + (2 * (lda * i + (L + j - i)) + 1)]
                dotR += A_real * x_real - A_imag * x_imag
                dotI += A_real * x_imag + A_imag * x_real
                ix += incX
            (_t15 := _pn(Y, 8, 0.0))[0][_t15[1] + 2 * iy] += alpha_real * dotR - alpha_imag * dotI
            (_t16 := _pn(Y, 8, 0.0))[0][_t16[1] + (2 * iy + 1)] += alpha_real * dotI + alpha_imag * dotR
            iy += incY
    elif order == 101 and TransA == 112 or (order == 102 and TransA == 111):
        ix = 0 if incX > 0 else (lenX - 1) * -incX
        for j in range(lenX):
            x_real = (_t17 := _pn(X, 8, 0.0))[0][_t17[1] + 2 * ix]
            x_imag = (_t18 := _pn(X, 8, 0.0))[0][_t18[1] + (2 * ix + 1)]
            tmpR = alpha_real * x_real - alpha_imag * x_imag
            tmpI = alpha_real * x_imag + alpha_imag * x_real
            if not (tmpR == 0.0 and tmpI == 0.0):
                i_min = j - U if j > U else 0
                i_max = lenY if lenY < j + L + 1 else j + L + 1
                iy = (0 if incY > 0 else (lenY - 1) * -incY) + i_min * incY
                for i in range(i_min, i_max):
                    A_real = (_t19 := _pn(A, 8, 0.0))[0][_t19[1] + 2 * (lda * j + (U + i - j))]
                    A_imag = (_t20 := _pn(A, 8, 0.0))[0][_t20[1] + (2 * (lda * j + (U + i - j)) + 1)]
                    (_t21 := _pn(Y, 8, 0.0))[0][_t21[1] + 2 * iy] += A_real * tmpR - A_imag * tmpI
                    (_t22 := _pn(Y, 8, 0.0))[0][_t22[1] + (2 * iy + 1)] += A_real * tmpI + A_imag * tmpR
                    iy += incY
            ix += incX
    elif order == 101 and TransA == 113:
        ix = 0 if incX > 0 else (lenX - 1) * -incX
        for j in range(lenX):
            x_real = (_t23 := _pn(X, 8, 0.0))[0][_t23[1] + 2 * ix]
            x_imag = (_t24 := _pn(X, 8, 0.0))[0][_t24[1] + (2 * ix + 1)]
            tmpR = alpha_real * x_real - alpha_imag * x_imag
            tmpI = alpha_real * x_imag + alpha_imag * x_real
            if not (tmpR == 0.0 and tmpI == 0.0):
                i_min = j - U if j > U else 0
                i_max = lenY if lenY < j + L + 1 else j + L + 1
                iy = (0 if incY > 0 else (lenY - 1) * -incY) + i_min * incY
                for i in range(i_min, i_max):
                    A_real = (_t25 := _pn(A, 8, 0.0))[0][_t25[1] + 2 * (lda * j + (U + i - j))]
                    A_imag = (_t26 := _pn(A, 8, 0.0))[0][_t26[1] + (2 * (lda * j + (U + i - j)) + 1)]
                    (_t27 := _pn(Y, 8, 0.0))[0][_t27[1] + 2 * iy] += A_real * tmpR - -A_imag * tmpI
                    (_t28 := _pn(Y, 8, 0.0))[0][_t28[1] + (2 * iy + 1)] += A_real * tmpI + -A_imag * tmpR
                    iy += incY
            ix += incX
    elif order == 102 and TransA == 113:
        iy = 0 if incY > 0 else (lenY - 1) * -incY
        for i in range(lenY):
            dotR = 0.0
            dotI = 0.0
            j_min = i - L if i > L else 0
            j_max = lenX if lenX < i + U + 1 else i + U + 1
            ix = (0 if incX > 0 else (lenX - 1) * -incX) + j_min * incX
            for j in range(j_min, j_max):
                x_real = (_t29 := _pn(X, 8, 0.0))[0][_t29[1] + 2 * ix]
                x_imag = (_t30 := _pn(X, 8, 0.0))[0][_t30[1] + (2 * ix + 1)]
                A_real = (_t31 := _pn(A, 8, 0.0))[0][_t31[1] + 2 * (lda * i + (L + j - i))]
                A_imag = (_t32 := _pn(A, 8, 0.0))[0][_t32[1] + (2 * (lda * i + (L + j - i)) + 1)]
                dotR += A_real * x_real - -A_imag * x_imag
                dotI += A_real * x_imag + -A_imag * x_real
                ix += incX
            (_t33 := _pn(Y, 8, 0.0))[0][_t33[1] + 2 * iy] += alpha_real * dotR - alpha_imag * dotI
            (_t34 := _pn(Y, 8, 0.0))[0][_t34[1] + (2 * iy + 1)] += alpha_real * dotI + alpha_imag * dotR
            iy += incY
    else:
        cblas_xerbla(0, 'cblas/source_gbmv_c.h', 'unrecognized operation')
from .._err import cblas_xerbla
