"""Translated from matrix/prop.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""

def gsl_matrix_complex_equal(a, b):
    M = a.size1
    N = a.size2
    if b.size1 != M or b.size2 != N:
        gsl_error('matrices must have same dimensions', 19)
        return 0
    else:
        tda_a = a.tda
        tda_b = b.tda
        for i in range(M):
            for j in range(N):
                for k in range(2):
                    if a.data[0][a.data[1] + ((i * tda_a + j) * 2 + k)] != b.data[0][b.data[1] + ((i * tda_b + j) * 2 + k)]:
                        return 0
    return 1

def gsl_matrix_complex_isnull(m):
    size1 = m.size1
    size2 = m.size2
    tda = m.tda
    for i in range(size1):
        for j in range(size2):
            for k in range(2):
                if m.data[0][m.data[1] + ((i * tda + j) * 2 + k)] != 0.0:
                    return 0
    return 1

def gsl_matrix_complex_ispos(m):
    size1 = m.size1
    size2 = m.size2
    tda = m.tda
    for i in range(size1):
        for j in range(size2):
            for k in range(2):
                if m.data[0][m.data[1] + ((i * tda + j) * 2 + k)] <= 0.0:
                    return 0
    return 1

def gsl_matrix_complex_isneg(m):
    size1 = m.size1
    size2 = m.size2
    tda = m.tda
    for i in range(size1):
        for j in range(size2):
            for k in range(2):
                if m.data[0][m.data[1] + ((i * tda + j) * 2 + k)] >= 0.0:
                    return 0
    return 1

def gsl_matrix_complex_isnonneg(m):
    size1 = m.size1
    size2 = m.size2
    tda = m.tda
    for i in range(size1):
        for j in range(size2):
            for k in range(2):
                if m.data[0][m.data[1] + ((i * tda + j) * 2 + k)] < 0.0:
                    return 0
    return 1

def gsl_matrix_equal(a, b):
    M = a.size1
    N = a.size2
    if b.size1 != M or b.size2 != N:
        gsl_error('matrices must have same dimensions', 19)
        return 0
    else:
        tda_a = a.tda
        tda_b = b.tda
        for i in range(M):
            for j in range(N):
                for k in range(1):
                    if a.data[0][a.data[1] + (i * tda_a + j + k)] != b.data[0][b.data[1] + (i * tda_b + j + k)]:
                        return 0
    return 1

def gsl_matrix_isnull(m):
    size1 = m.size1
    size2 = m.size2
    tda = m.tda
    for i in range(size1):
        for j in range(size2):
            for k in range(1):
                if m.data[0][m.data[1] + (i * tda + j + k)] != 0.0:
                    return 0
    return 1

def gsl_matrix_ispos(m):
    size1 = m.size1
    size2 = m.size2
    tda = m.tda
    for i in range(size1):
        for j in range(size2):
            for k in range(1):
                if m.data[0][m.data[1] + (i * tda + j + k)] <= 0.0:
                    return 0
    return 1

def gsl_matrix_isneg(m):
    size1 = m.size1
    size2 = m.size2
    tda = m.tda
    for i in range(size1):
        for j in range(size2):
            for k in range(1):
                if m.data[0][m.data[1] + (i * tda + j + k)] >= 0.0:
                    return 0
    return 1

def gsl_matrix_isnonneg(m):
    size1 = m.size1
    size2 = m.size2
    tda = m.tda
    for i in range(size1):
        for j in range(size2):
            for k in range(1):
                if m.data[0][m.data[1] + (i * tda + j + k)] < 0.0:
                    return 0
    return 1

def gsl_matrix_norm1(m):
    value = 0.0
    for j in range(m.size2):
        mj = gsl_matrix_const_column(m, j)
        sum = gsl_blas_dasum(mj.vector)
        if sum > value:
            value = sum
    return value

def gsl_matrix_int_equal(a, b):
    M = a.size1
    N = a.size2
    if b.size1 != M or b.size2 != N:
        gsl_error('matrices must have same dimensions', 19)
        return 0
    else:
        tda_a = a.tda
        tda_b = b.tda
        for i in range(M):
            for j in range(N):
                for k in range(1):
                    if a.data[0][a.data[1] + (i * tda_a + j + k)] != b.data[0][b.data[1] + (i * tda_b + j + k)]:
                        return 0
    return 1

def gsl_matrix_int_isnull(m):
    size1 = m.size1
    size2 = m.size2
    tda = m.tda
    for i in range(size1):
        for j in range(size2):
            for k in range(1):
                if m.data[0][m.data[1] + (i * tda + j + k)] != 0.0:
                    return 0
    return 1

def gsl_matrix_int_ispos(m):
    size1 = m.size1
    size2 = m.size2
    tda = m.tda
    for i in range(size1):
        for j in range(size2):
            for k in range(1):
                if m.data[0][m.data[1] + (i * tda + j + k)] <= 0.0:
                    return 0
    return 1

def gsl_matrix_int_isneg(m):
    size1 = m.size1
    size2 = m.size2
    tda = m.tda
    for i in range(size1):
        for j in range(size2):
            for k in range(1):
                if m.data[0][m.data[1] + (i * tda + j + k)] >= 0.0:
                    return 0
    return 1

def gsl_matrix_int_isnonneg(m):
    size1 = m.size1
    size2 = m.size2
    tda = m.tda
    for i in range(size1):
        for j in range(size2):
            for k in range(1):
                if m.data[0][m.data[1] + (i * tda + j + k)] < 0.0:
                    return 0
    return 1

def gsl_matrix_int_norm1(m):
    value = 0
    for j in range(m.size2):
        mj = gsl_matrix_int_const_column(m, j)
        sum = 0
        for i in range(m.size1):
            mij = mj.vector.data[0][mj.vector.data[1] + i * mj.vector.stride]
            if mij >= 0:
                sum += mij
            else:
                sum += -mij
        if sum > value:
            value = sum
    return value
from ..blas.blas import gsl_blas_dasum
from .._err import gsl_error
from ..matrix.rowcol import gsl_matrix_const_column, gsl_matrix_int_const_column
from ..vector.vector import gsl_vector_int_get
