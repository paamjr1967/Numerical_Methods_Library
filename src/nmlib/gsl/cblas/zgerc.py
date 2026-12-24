"""Translated from cblas/zgerc.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _pn

def cblas_zgerc(order, M, N, alpha, X, incX, Y, incY, A, lda):
    pos = 0
    if order != 101 and order != 102:
        pos = 1
    if M < 0:
        pos = 2
    if N < 0:
        pos = 3
    if incX == 0:
        pos = 6
    if incY == 0:
        pos = 8
    if order == 101:
        if lda < (1 if 1 > N else N):
            pos = 10
    elif order == 102:
        if lda < (1 if 1 > M else M):
            pos = 10
    if pos:
        cblas_xerbla(pos, 'cblas/source_gerc.h', '')
    alpha_real = (_t1 := _pn(alpha, 8, 0.0))[0][_t1[1]]
    alpha_imag = (_t2 := _pn(alpha, 8, 0.0))[0][_t2[1] + 1]
    if order == 101:
        ix = 0 if incX > 0 else (M - 1) * -incX
        for i in range(M):
            X_real = (_t3 := _pn(X, 8, 0.0))[0][_t3[1] + 2 * ix]
            X_imag = (_t4 := _pn(X, 8, 0.0))[0][_t4[1] + (2 * ix + 1)]
            tmp_real = alpha_real * X_real - alpha_imag * X_imag
            tmp_imag = alpha_imag * X_real + alpha_real * X_imag
            jy = 0 if incY > 0 else (N - 1) * -incY
            for j in range(N):
                Y_real = (_t5 := _pn(Y, 8, 0.0))[0][_t5[1] + 2 * jy]
                Y_imag = -(_t6 := _pn(Y, 8, 0.0))[0][_t6[1] + (2 * jy + 1)]
                (_t7 := _pn(A, 8, 0.0))[0][_t7[1] + 2 * (lda * i + j)] += Y_real * tmp_real - Y_imag * tmp_imag
                (_t8 := _pn(A, 8, 0.0))[0][_t8[1] + (2 * (lda * i + j) + 1)] += Y_imag * tmp_real + Y_real * tmp_imag
                jy += incY
            ix += incX
    elif order == 102:
        jy = 0 if incY > 0 else (N - 1) * -incY
        for j in range(N):
            Y_real = (_t9 := _pn(Y, 8, 0.0))[0][_t9[1] + 2 * jy]
            Y_imag = -(_t10 := _pn(Y, 8, 0.0))[0][_t10[1] + (2 * jy + 1)]
            tmp_real = alpha_real * Y_real - alpha_imag * Y_imag
            tmp_imag = alpha_imag * Y_real + alpha_real * Y_imag
            ix = 0 if incX > 0 else (M - 1) * -incX
            for i in range(M):
                X_real = (_t11 := _pn(X, 8, 0.0))[0][_t11[1] + 2 * ix]
                X_imag = (_t12 := _pn(X, 8, 0.0))[0][_t12[1] + (2 * ix + 1)]
                (_t13 := _pn(A, 8, 0.0))[0][_t13[1] + 2 * (i + lda * j)] += X_real * tmp_real - X_imag * tmp_imag
                (_t14 := _pn(A, 8, 0.0))[0][_t14[1] + (2 * (i + lda * j) + 1)] += X_imag * tmp_real + X_real * tmp_imag
                ix += incX
            jy += incY
    else:
        cblas_xerbla(0, 'cblas/source_gerc.h', 'unrecognized operation')
from .._err import cblas_xerbla
