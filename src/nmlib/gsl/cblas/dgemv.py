"""Translated from cblas/dgemv.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _N

def cblas_dgemv(order, TransA, M, N, alpha, A, lda, X, incX, beta, Y, incY):
    A_b, A_o = A or _N
    X_b, X_o = X or _N
    Y_b, Y_o = Y or _N
    Trans = TransA if TransA != 113 else 112
    pos = 0
    if order != 101 and order != 102:
        pos = 1
    if (TransA != 111 and TransA != 112) and TransA != 113:
        pos = 2
    if M < 0:
        pos = 3
    if N < 0:
        pos = 4
    if order == 101:
        if lda < (1 if 1 > N else N):
            pos = 7
    elif order == 102:
        if lda < (1 if 1 > M else M):
            pos = 7
    if incX == 0:
        pos = 9
    if incY == 0:
        pos = 12
    if pos:
        cblas_xerbla(pos, 'cblas/source_gemv_r.h', '')
    if M == 0 or N == 0:
        return
    if alpha == 0.0 and beta == 1.0:
        return
    if Trans == 111:
        lenX = N
        lenY = M
    else:
        lenX = M
        lenY = N
    if beta == 0.0:
        iy = 0 if incY > 0 else (lenY - 1) * -incY
        for i in range(lenY):
            Y_b[Y_o + iy] = 0.0
            iy += incY
    elif beta != 1.0:
        iy = 0 if incY > 0 else (lenY - 1) * -incY
        for i in range(lenY):
            Y_b[Y_o + iy] *= beta
            iy += incY
    if alpha == 0.0:
        return
    if order == 101 and Trans == 111 or (order == 102 and Trans == 112):
        iy = 0 if incY > 0 else (lenY - 1) * -incY
        for i in range(lenY):
            temp = 0.0
            ix = 0 if incX > 0 else (lenX - 1) * -incX
            for j in range(lenX):
                temp += X_b[X_o + ix] * A_b[A_o + (lda * i + j)]
                ix += incX
            Y_b[Y_o + iy] += alpha * temp
            iy += incY
    elif order == 101 and Trans == 112 or (order == 102 and Trans == 111):
        ix = 0 if incX > 0 else (lenX - 1) * -incX
        for j in range(lenX):
            temp = alpha * X_b[X_o + ix]
            if temp != 0.0:
                iy = 0 if incY > 0 else (lenY - 1) * -incY
                for i in range(lenY):
                    Y_b[Y_o + iy] += temp * A_b[A_o + (lda * j + i)]
                    iy += incY
            ix += incX
    else:
        cblas_xerbla(0, 'cblas/source_gemv_r.h', 'unrecognized operation')
from .._err import cblas_xerbla
