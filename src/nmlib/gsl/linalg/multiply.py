"""Translated from linalg/multiply.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 Gerard Jungman, Brian Gough
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""

def gsl_linalg_matmult(A, B, C):
    if (A.size2 != B.size1 or A.size1 != C.size1) or B.size2 != C.size2:
        gsl_error('matrix sizes are not conformant', 19)
        return 19
    else:
        for i in range(C.size1):
            for j in range(C.size2):
                a = A.data[0][A.data[1] + i * A.tda + 0]
                b = B.data[0][B.data[1] + 0 * B.tda + j]
                temp = a * b
                for k in range(1, A.size2):
                    a = A.data[0][A.data[1] + i * A.tda + k]
                    b = B.data[0][B.data[1] + k * B.tda + j]
                    temp += a * b
                gsl_matrix_set(C, i, j, temp)
        return 0

def gsl_linalg_matmult_mod(A, modA, B, modB, C):
    if modA == 0 and modB == 0:
        return gsl_linalg_matmult(A, B, C)
    else:
        dim1_A = A.size1
        dim2_A = A.size2
        dim1_B = B.size1
        dim2_B = B.size2
        dim1_C = C.size1
        dim2_C = C.size2
        if modA & 1:
            swap_tmp = dim1_A
            dim1_A = dim2_A
            dim2_A = swap_tmp
        if modB & 1:
            swap_tmp = dim1_B
            dim1_B = dim2_B
            dim2_B = swap_tmp
        if (dim2_A != dim1_B or dim1_A != dim1_C) or dim2_B != dim2_C:
            gsl_error('matrix sizes are not conformant', 19)
            return 19
        else:
            for i in range(dim1_C):
                for j in range(dim2_C):
                    a1 = i
                    a2 = 0
                    b1 = 0
                    b2 = j
                    if modA & 1:
                        swap_tmp = a1
                        a1 = a2
                        a2 = swap_tmp
                    if modB & 1:
                        swap_tmp = b1
                        b1 = b2
                        b2 = swap_tmp
                    a = A.data[0][A.data[1] + a1 * A.tda + a2]
                    b = B.data[0][B.data[1] + b1 * B.tda + b2]
                    temp = a * b
                    for k in range(1, dim2_A):
                        a1 = i
                        a2 = k
                        b1 = k
                        b2 = j
                        if modA & 1:
                            swap_tmp = a1
                            a1 = a2
                            a2 = swap_tmp
                        if modB & 1:
                            swap_tmp = b1
                            b1 = b2
                            b2 = swap_tmp
                        a = A.data[0][A.data[1] + a1 * A.tda + a2]
                        b = B.data[0][B.data[1] + b1 * B.tda + b2]
                        temp += a * b
                    gsl_matrix_set(C, i, j, temp)
            return 0
from .._err import gsl_error
from ..matrix.matrix import gsl_matrix_get, gsl_matrix_set
