"""Translated from spblas/spdgemv.c of the GNU Scientific Library 2.9.
Copyright (C) 2012-2014 Patrick Alken
GNU General Public License, version 3 or later.
"""

def gsl_spblas_dgemv(TransA, alpha, A, x, beta, y):
    M = A.size1
    N = A.size2
    if TransA == 111 and N != x.size or (TransA == 112 and M != x.size):
        gsl_error('invalid length of x vector', 19)
        return 19
    elif TransA == 111 and M != y.size or (TransA == 112 and N != y.size):
        gsl_error('invalid length of y vector', 19)
        return 19
    else:
        if TransA == 111:
            lenX = N
            lenY = M
        else:
            lenX = M
            lenY = N
        Y = y.data
        incY = y.stride
        if beta == 0.0:
            jy = 0
            for j in range(lenY):
                Y[0][Y[1] + jy] = 0.0
                jy += incY
        elif beta != 1.0:
            jy = 0
            for j in range(lenY):
                Y[0][Y[1] + jy] *= beta
                jy += incY
        if alpha == 0.0:
            return 0
        Ap = A.p
        Ad = A.data
        X = x.data
        incX = x.stride
        if A.sptype == 1 and TransA == 111 or (A.sptype == 2 and TransA == 112):
            Ai = A.i
            for j in range(lenX):
                p = Ap[0][Ap[1] + j]
                while p < Ap[0][Ap[1] + (j + 1)]:
                    Y[0][Y[1] + Ai[0][Ai[1] + p] * incY] += alpha * Ad[0][Ad[1] + p] * X[0][X[1] + j * incX]
                    p += 1
        elif A.sptype == 1 and TransA == 112 or (A.sptype == 2 and TransA == 111):
            Ai = A.i
            for j in range(lenY):
                p = Ap[0][Ap[1] + j]
                while p < Ap[0][Ap[1] + (j + 1)]:
                    Y[0][Y[1] + j * incY] += alpha * Ad[0][Ad[1] + p] * X[0][X[1] + Ai[0][Ai[1] + p] * incX]
                    p += 1
        elif A.sptype == 0:
            if TransA == 111:
                Ai = A.i
                Aj = A.p
            else:
                Ai = A.p
                Aj = A.i
            for p in range(A.nz):
                Y[0][Y[1] + Ai[0][Ai[1] + p] * incY] += alpha * Ad[0][Ad[1] + p] * X[0][X[1] + Aj[0][Aj[1] + p] * incX]
        else:
            gsl_error('unsupported matrix type', 4)
            return 4
        return 0
from .._err import gsl_error
