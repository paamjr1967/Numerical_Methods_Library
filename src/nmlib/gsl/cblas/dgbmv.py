"""Translated from cblas/dgbmv.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _N

def cblas_dgbmv(order, TransA, M, N, KL, KU, alpha, A, lda, X, incX, beta, Y, incY):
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
        cblas_xerbla(pos, 'cblas/source_gbmv_r.h', '')
    if M == 0 or N == 0:
        return
    if alpha == 0.0 and beta == 1.0:
        return
    if Trans == 111:
        lenX = N
        lenY = M
        L = KL
        U = KU
    else:
        lenX = M
        lenY = N
        L = KU
        U = KL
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
            j_min = i - L if i > L else 0
            j_max = lenX if lenX < i + U + 1 else i + U + 1
            jx = (0 if incX > 0 else (lenX - 1) * -incX) + j_min * incX
            for j in range(j_min, j_max):
                temp += X_b[X_o + jx] * A_b[A_o + (L - i + j + i * lda)]
                jx += incX
            Y_b[Y_o + iy] += alpha * temp
            iy += incY
    elif order == 101 and Trans == 112 or (order == 102 and Trans == 111):
        jx = 0 if incX > 0 else (lenX - 1) * -incX
        for j in range(lenX):
            temp = alpha * X_b[X_o + jx]
            if temp != 0.0:
                i_min = j - U if j > U else 0
                i_max = lenY if lenY < j + L + 1 else j + L + 1
                iy = (0 if incY > 0 else (lenY - 1) * -incY) + i_min * incY
                for i in range(i_min, i_max):
                    Y_b[Y_o + iy] += temp * A_b[A_o + (lda * j + (U + i - j))]
                    iy += incY
            jx += incX
    else:
        cblas_xerbla(0, 'cblas/source_gbmv_r.h', 'unrecognized operation')
from .._err import cblas_xerbla
