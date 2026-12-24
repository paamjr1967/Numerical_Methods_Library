"""Translated from cblas/zhpr.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _idiv, _pn

def cblas_zhpr(order, Uplo, N, alpha, X, incX, Ap):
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
    if pos:
        cblas_xerbla(pos, 'cblas/source_hpr.h', '')
    if alpha == 0.0:
        return
    if order == 101 and Uplo == 121 or (order == 102 and Uplo == 122):
        ix = 0 if incX > 0 else (N - 1) * -incX
        for i in range(N):
            tmp_real = alpha * (_t1 := _pn(X, 8, 0.0))[0][_t1[1] + 2 * ix]
            tmp_imag = alpha * conj * (_t2 := _pn(X, 8, 0.0))[0][_t2[1] + (2 * ix + 1)]
            jx = ix
            X_real = (_t3 := _pn(X, 8, 0.0))[0][_t3[1] + 2 * jx]
            X_imag = -conj * (_t4 := _pn(X, 8, 0.0))[0][_t4[1] + (2 * jx + 1)]
            (_t5 := _pn(Ap, 8, 0.0))[0][_t5[1] + 2 * (_idiv((i - 1 + 1) * (2 * N - (i - 1)), 2) + i - i)] += X_real * tmp_real - X_imag * tmp_imag
            (_t6 := _pn(Ap, 8, 0.0))[0][_t6[1] + (2 * (_idiv((i - 1 + 1) * (2 * N - (i - 1)), 2) + i - i) + 1)] = 0.0
            jx += incX
            for j in range(i + 1, N):
                X_real = (_t7 := _pn(X, 8, 0.0))[0][_t7[1] + 2 * jx]
                X_imag = -conj * (_t8 := _pn(X, 8, 0.0))[0][_t8[1] + (2 * jx + 1)]
                (_t9 := _pn(Ap, 8, 0.0))[0][_t9[1] + 2 * (_idiv((i - 1 + 1) * (2 * N - (i - 1)), 2) + j - i)] += X_real * tmp_real - X_imag * tmp_imag
                (_t10 := _pn(Ap, 8, 0.0))[0][_t10[1] + (2 * (_idiv((i - 1 + 1) * (2 * N - (i - 1)), 2) + j - i) + 1)] += X_imag * tmp_real + X_real * tmp_imag
                jx += incX
            ix += incX
    elif order == 101 and Uplo == 122 or (order == 102 and Uplo == 121):
        ix = 0 if incX > 0 else (N - 1) * -incX
        for i in range(N):
            tmp_real = alpha * (_t11 := _pn(X, 8, 0.0))[0][_t11[1] + 2 * ix]
            tmp_imag = alpha * conj * (_t12 := _pn(X, 8, 0.0))[0][_t12[1] + (2 * ix + 1)]
            jx = 0 if incX > 0 else (N - 1) * -incX
            for j in range(i):
                X_real = (_t13 := _pn(X, 8, 0.0))[0][_t13[1] + 2 * jx]
                X_imag = -conj * (_t14 := _pn(X, 8, 0.0))[0][_t14[1] + (2 * jx + 1)]
                (_t15 := _pn(Ap, 8, 0.0))[0][_t15[1] + 2 * (_idiv(i * (i + 1), 2) + j)] += X_real * tmp_real - X_imag * tmp_imag
                (_t16 := _pn(Ap, 8, 0.0))[0][_t16[1] + (2 * (_idiv(i * (i + 1), 2) + j) + 1)] += X_imag * tmp_real + X_real * tmp_imag
                jx += incX
            X_real = (_t17 := _pn(X, 8, 0.0))[0][_t17[1] + 2 * jx]
            X_imag = -conj * (_t18 := _pn(X, 8, 0.0))[0][_t18[1] + (2 * jx + 1)]
            (_t19 := _pn(Ap, 8, 0.0))[0][_t19[1] + 2 * (_idiv(i * (i + 1), 2) + i)] += X_real * tmp_real - X_imag * tmp_imag
            (_t20 := _pn(Ap, 8, 0.0))[0][_t20[1] + (2 * (_idiv(i * (i + 1), 2) + i) + 1)] = 0.0
            jx += incX
            ix += incX
    else:
        cblas_xerbla(0, 'cblas/source_hpr.h', 'unrecognized operation')
from .._err import cblas_xerbla
