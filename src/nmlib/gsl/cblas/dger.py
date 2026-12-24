"""Translated from cblas/dger.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _N

def cblas_dger(order, M, N, alpha, X, incX, Y, incY, A, lda):
    X_b, X_o = X or _N
    Y_b, Y_o = Y or _N
    A_b, A_o = A or _N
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
        cblas_xerbla(pos, 'cblas/source_ger.h', '')
    if order == 101:
        ix = 0 if incX > 0 else (M - 1) * -incX
        for i in range(M):
            tmp = alpha * X_b[X_o + ix]
            jy = 0 if incY > 0 else (N - 1) * -incY
            for j in range(N):
                A_b[A_o + (lda * i + j)] += Y_b[Y_o + jy] * tmp
                jy += incY
            ix += incX
    elif order == 102:
        jy = 0 if incY > 0 else (N - 1) * -incY
        for j in range(N):
            tmp = alpha * Y_b[Y_o + jy]
            ix = 0 if incX > 0 else (M - 1) * -incX
            for i in range(M):
                A_b[A_o + (i + lda * j)] += X_b[X_o + ix] * tmp
                ix += incX
            jy += incY
    else:
        cblas_xerbla(0, 'cblas/source_ger.h', 'unrecognized operation')
from .._err import cblas_xerbla
