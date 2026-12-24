"""Translated from cblas/zhpr2.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _idiv, _pn

def cblas_zhpr2(order, Uplo, N, alpha, X, incX, Y, incY, Ap):
    conj = -1 if order == 102 else 1
    pos = 0
    if order != 101 and order != 102:
        pos = 1
    if Uplo != 121 and Uplo != 122:
        pos = 2
    if N < 0:
        pos = 3
    if incX == 0:
        pos = 6
    if incY == 0:
        pos = 8
    if pos:
        cblas_xerbla(pos, 'cblas/source_hpr2.h', '')
    alpha_real = (_t1 := _pn(alpha, 8, 0.0))[0][_t1[1]]
    alpha_imag = (_t2 := _pn(alpha, 8, 0.0))[0][_t2[1] + 1]
    if alpha_real == 0.0 and alpha_imag == 0.0:
        return
    if order == 101 and Uplo == 121 or (order == 102 and Uplo == 122):
        ix = 0 if incX > 0 else (N - 1) * -incX
        iy = 0 if incY > 0 else (N - 1) * -incY
        for i in range(N):
            Xi_real = (_t3 := _pn(X, 8, 0.0))[0][_t3[1] + 2 * ix]
            Xi_imag = (_t4 := _pn(X, 8, 0.0))[0][_t4[1] + (2 * ix + 1)]
            tmp1_real = alpha_real * Xi_real - alpha_imag * Xi_imag
            tmp1_imag = alpha_imag * Xi_real + alpha_real * Xi_imag
            Yi_real = (_t5 := _pn(Y, 8, 0.0))[0][_t5[1] + 2 * iy]
            Yi_imag = (_t6 := _pn(Y, 8, 0.0))[0][_t6[1] + (2 * iy + 1)]
            tmp2_real = alpha_real * Yi_real + alpha_imag * Yi_imag
            tmp2_imag = -alpha_imag * Yi_real + alpha_real * Yi_imag
            jx = ix + incX
            jy = iy + incY
            (_t7 := _pn(Ap, 8, 0.0))[0][_t7[1] + 2 * (_idiv((i - 1 + 1) * (2 * N - (i - 1)), 2) + i - i)] += 2.0 * (tmp1_real * Yi_real + tmp1_imag * Yi_imag)
            (_t8 := _pn(Ap, 8, 0.0))[0][_t8[1] + (2 * (_idiv((i - 1 + 1) * (2 * N - (i - 1)), 2) + i - i) + 1)] = 0.0
            for j in range(i + 1, N):
                Xj_real = (_t9 := _pn(X, 8, 0.0))[0][_t9[1] + 2 * jx]
                Xj_imag = (_t10 := _pn(X, 8, 0.0))[0][_t10[1] + (2 * jx + 1)]
                Yj_real = (_t11 := _pn(Y, 8, 0.0))[0][_t11[1] + 2 * jy]
                Yj_imag = (_t12 := _pn(Y, 8, 0.0))[0][_t12[1] + (2 * jy + 1)]
                (_t13 := _pn(Ap, 8, 0.0))[0][_t13[1] + 2 * (_idiv((i - 1 + 1) * (2 * N - (i - 1)), 2) + j - i)] += tmp1_real * Yj_real + tmp1_imag * Yj_imag + (tmp2_real * Xj_real + tmp2_imag * Xj_imag)
                (_t14 := _pn(Ap, 8, 0.0))[0][_t14[1] + (2 * (_idiv((i - 1 + 1) * (2 * N - (i - 1)), 2) + j - i) + 1)] += conj * (tmp1_imag * Yj_real - tmp1_real * Yj_imag + (tmp2_imag * Xj_real - tmp2_real * Xj_imag))
                jx += incX
                jy += incY
            ix += incX
            iy += incY
    elif order == 101 and Uplo == 122 or (order == 102 and Uplo == 121):
        ix = 0 if incX > 0 else (N - 1) * -incX
        iy = 0 if incY > 0 else (N - 1) * -incY
        for i in range(N):
            Xi_real = (_t15 := _pn(X, 8, 0.0))[0][_t15[1] + 2 * ix]
            Xi_imag = (_t16 := _pn(X, 8, 0.0))[0][_t16[1] + (2 * ix + 1)]
            tmp1_real = alpha_real * Xi_real - alpha_imag * Xi_imag
            tmp1_imag = alpha_imag * Xi_real + alpha_real * Xi_imag
            Yi_real = (_t17 := _pn(Y, 8, 0.0))[0][_t17[1] + 2 * iy]
            Yi_imag = (_t18 := _pn(Y, 8, 0.0))[0][_t18[1] + (2 * iy + 1)]
            tmp2_real = alpha_real * Yi_real + alpha_imag * Yi_imag
            tmp2_imag = -alpha_imag * Yi_real + alpha_real * Yi_imag
            jx = 0 if incX > 0 else (N - 1) * -incX
            jy = 0 if incY > 0 else (N - 1) * -incY
            for j in range(i):
                Xj_real = (_t19 := _pn(X, 8, 0.0))[0][_t19[1] + 2 * jx]
                Xj_imag = (_t20 := _pn(X, 8, 0.0))[0][_t20[1] + (2 * jx + 1)]
                Yj_real = (_t21 := _pn(Y, 8, 0.0))[0][_t21[1] + 2 * jy]
                Yj_imag = (_t22 := _pn(Y, 8, 0.0))[0][_t22[1] + (2 * jy + 1)]
                (_t23 := _pn(Ap, 8, 0.0))[0][_t23[1] + 2 * (_idiv(i * (i + 1), 2) + j)] += tmp1_real * Yj_real + tmp1_imag * Yj_imag + (tmp2_real * Xj_real + tmp2_imag * Xj_imag)
                (_t24 := _pn(Ap, 8, 0.0))[0][_t24[1] + (2 * (_idiv(i * (i + 1), 2) + j) + 1)] += conj * (tmp1_imag * Yj_real - tmp1_real * Yj_imag + (tmp2_imag * Xj_real - tmp2_real * Xj_imag))
                jx += incX
                jy += incY
            (_t25 := _pn(Ap, 8, 0.0))[0][_t25[1] + 2 * (_idiv(i * (i + 1), 2) + i)] += 2.0 * (tmp1_real * Yi_real + tmp1_imag * Yi_imag)
            (_t26 := _pn(Ap, 8, 0.0))[0][_t26[1] + (2 * (_idiv(i * (i + 1), 2) + i) + 1)] = 0.0
            ix += incX
            iy += incY
    else:
        cblas_xerbla(0, 'cblas/source_hpr2.h', 'unrecognized operation')
from .._err import cblas_xerbla
