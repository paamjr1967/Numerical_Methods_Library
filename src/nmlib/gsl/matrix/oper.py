"""Translated from matrix/oper.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _hypot, _idiv

def gsl_matrix_complex_add(a, b):
    M = a.size1
    N = a.size2
    if b.size1 != M or b.size2 != N:
        gsl_error('matrices must have same dimensions', 19)
        return 19
    else:
        tda_a = a.tda
        tda_b = b.tda
        for i in range(M):
            for j in range(N):
                aij = 2 * (i * tda_a + j)
                bij = 2 * (i * tda_b + j)
                a.data[0][a.data[1] + aij] += b.data[0][b.data[1] + bij]
                a.data[0][a.data[1] + (aij + 1)] += b.data[0][b.data[1] + (bij + 1)]
        return 0

def gsl_matrix_complex_sub(a, b):
    M = a.size1
    N = a.size2
    if b.size1 != M or b.size2 != N:
        gsl_error('matrices must have same dimensions', 19)
        return 19
    else:
        tda_a = a.tda
        tda_b = b.tda
        for i in range(M):
            for j in range(N):
                aij = 2 * (i * tda_a + j)
                bij = 2 * (i * tda_b + j)
                a.data[0][a.data[1] + aij] -= b.data[0][b.data[1] + bij]
                a.data[0][a.data[1] + (aij + 1)] -= b.data[0][b.data[1] + (bij + 1)]
        return 0

def gsl_matrix_complex_mul_elements(a, b):
    M = a.size1
    N = a.size2
    if b.size1 != M or b.size2 != N:
        gsl_error('matrices must have same dimensions', 19)
        return 19
    else:
        tda_a = a.tda
        tda_b = b.tda
        for i in range(M):
            for j in range(N):
                aij = 2 * (i * tda_a + j)
                bij = 2 * (i * tda_b + j)
                ar = a.data[0][a.data[1] + aij]
                ai = a.data[0][a.data[1] + (aij + 1)]
                br = b.data[0][b.data[1] + bij]
                bi = b.data[0][b.data[1] + (bij + 1)]
                a.data[0][a.data[1] + aij] = ar * br - ai * bi
                a.data[0][a.data[1] + (aij + 1)] = ar * bi + ai * br
        return 0

def gsl_matrix_complex_div_elements(a, b):
    M = a.size1
    N = a.size2
    if b.size1 != M or b.size2 != N:
        gsl_error('matrices must have same dimensions', 19)
        return 19
    else:
        tda_a = a.tda
        tda_b = b.tda
        for i in range(M):
            for j in range(N):
                aij = 2 * (i * tda_a + j)
                bij = 2 * (i * tda_b + j)
                ar = a.data[0][a.data[1] + aij]
                ai = a.data[0][a.data[1] + (aij + 1)]
                br = b.data[0][b.data[1] + bij]
                bi = b.data[0][b.data[1] + (bij + 1)]
                s = _fdiv(1.0, _hypot(br, bi))
                sbr = s * br
                sbi = s * bi
                a.data[0][a.data[1] + aij] = (ar * sbr + ai * sbi) * s
                a.data[0][a.data[1] + (aij + 1)] = (ai * sbr - ar * sbi) * s
        return 0

def gsl_matrix_complex_scale(a, x):
    M = a.size1
    N = a.size2
    tda = a.tda
    xr = x[0]
    xi = x[1]
    for i in range(M):
        for j in range(N):
            aij = 2 * (i * tda + j)
            ar = a.data[0][a.data[1] + aij]
            ai = a.data[0][a.data[1] + (aij + 1)]
            a.data[0][a.data[1] + aij] = ar * xr - ai * xi
            a.data[0][a.data[1] + (aij + 1)] = ar * xi + ai * xr
    return 0

def gsl_matrix_complex_scale_rows(a, x):
    M = a.size1
    if x.size != M:
        gsl_error('x must match number of rows of A', 19)
        return 19
    else:
        for i in range(M):
            xi = gsl_vector_complex_get(x, i)
            v = gsl_matrix_complex_row(a, i)
            gsl_vector_complex_scale(v.vector, xi)
        return 0

def gsl_matrix_complex_scale_columns(a, x):
    N = a.size2
    if x.size != N:
        gsl_error('x must match number of columns of A', 19)
        return 19
    else:
        for i in range(N):
            xi = gsl_vector_complex_get(x, i)
            v = gsl_matrix_complex_column(a, i)
            gsl_vector_complex_scale(v.vector, xi)
        return 0

def gsl_matrix_complex_add_constant(a, x):
    M = a.size1
    N = a.size2
    tda = a.tda
    for i in range(M):
        for j in range(N):
            a.data[0][a.data[1] + 2 * (i * tda + j)] += x[0]
            a.data[0][a.data[1] + (2 * (i * tda + j) + 1)] += x[1]
    return 0

def gsl_matrix_complex_add_diagonal(a, x):
    M = a.size1
    N = a.size2
    tda = a.tda
    loop_lim = M if M < N else N
    for i in range(loop_lim):
        a.data[0][a.data[1] + 2 * (i * tda + i)] += x[0]
        a.data[0][a.data[1] + (2 * (i * tda + i) + 1)] += x[1]
    return 0

def gsl_matrix_complex_conjugate(a):
    M = a.size1
    N = a.size2
    tda = a.tda
    for i in range(M):
        for j in range(N):
            k = 2 * (i * tda + j) + 1
            a.data[0][a.data[1] + k] = -a.data[0][a.data[1] + k]
    return 0

def gsl_matrix_complex_axpby(alpha, X, beta, Y):
    M = X.size1
    if M != Y.size1 or X.size2 != Y.size2:
        gsl_error('X and Y must have same dimensions', 19)
        return 19
    else:
        for i in range(M):
            Xi = gsl_matrix_complex_const_row(X, i)
            Yi = gsl_matrix_complex_row(Y, i)
            gsl_vector_complex_axpby(alpha, Xi.vector, beta, Yi.vector)
        return 0

def gsl_matrix_add(a, b):
    M = a.size1
    N = a.size2
    if b.size1 != M or b.size2 != N:
        gsl_error('matrices must have same dimensions', 19)
        return 19
    else:
        tda_a = a.tda
        tda_b = b.tda
        for i in range(M):
            for j in range(N):
                a.data[0][a.data[1] + (i * tda_a + j)] += b.data[0][b.data[1] + (i * tda_b + j)]
        return 0

def gsl_matrix_sub(a, b):
    M = a.size1
    N = a.size2
    if b.size1 != M or b.size2 != N:
        gsl_error('matrices must have same dimensions', 19)
        return 19
    else:
        tda_a = a.tda
        tda_b = b.tda
        for i in range(M):
            for j in range(N):
                a.data[0][a.data[1] + (i * tda_a + j)] -= b.data[0][b.data[1] + (i * tda_b + j)]
        return 0

def gsl_matrix_mul_elements(a, b):
    M = a.size1
    N = a.size2
    if b.size1 != M or b.size2 != N:
        gsl_error('matrices must have same dimensions', 19)
        return 19
    else:
        tda_a = a.tda
        tda_b = b.tda
        for i in range(M):
            for j in range(N):
                a.data[0][a.data[1] + (i * tda_a + j)] *= b.data[0][b.data[1] + (i * tda_b + j)]
        return 0

def gsl_matrix_div_elements(a, b):
    M = a.size1
    N = a.size2
    if b.size1 != M or b.size2 != N:
        gsl_error('matrices must have same dimensions', 19)
        return 19
    else:
        tda_a = a.tda
        tda_b = b.tda
        for i in range(M):
            for j in range(N):
                a.data[0][a.data[1] + (i * tda_a + j)] = _fdiv(a.data[0][a.data[1] + (i * tda_a + j)], b.data[0][b.data[1] + (i * tda_b + j)])
        return 0

def gsl_matrix_scale(a, x):
    M = a.size1
    N = a.size2
    tda = a.tda
    for i in range(M):
        for j in range(N):
            a.data[0][a.data[1] + (i * tda + j)] *= x
    return 0

def gsl_matrix_scale_rows(a, x):
    M = a.size1
    if x.size != M:
        gsl_error('x must match number of rows of A', 19)
        return 19
    else:
        for i in range(M):
            xi = x.data[0][x.data[1] + i * x.stride]
            v = gsl_matrix_row(a, i)
            gsl_vector_scale(v.vector, xi)
        return 0

def gsl_matrix_scale_columns(a, x):
    N = a.size2
    if x.size != N:
        gsl_error('x must match number of columns of A', 19)
        return 19
    else:
        for i in range(N):
            xi = x.data[0][x.data[1] + i * x.stride]
            v = gsl_matrix_column(a, i)
            gsl_vector_scale(v.vector, xi)
        return 0

def gsl_matrix_add_constant(a, x):
    M = a.size1
    N = a.size2
    tda = a.tda
    for i in range(M):
        for j in range(N):
            a.data[0][a.data[1] + (i * tda + j)] += x
    return 0

def gsl_matrix_add_diagonal(a, x):
    M = a.size1
    N = a.size2
    tda = a.tda
    loop_lim = M if M < N else N
    for i in range(loop_lim):
        a.data[0][a.data[1] + (i * tda + i)] += x
    return 0

def gsl_matrix_axpby(alpha, X, beta, Y):
    M = X.size1
    if M != Y.size1 or X.size2 != Y.size2:
        gsl_error('X and Y must have same dimensions', 19)
        return 19
    else:
        for i in range(M):
            Xi = gsl_matrix_const_row(X, i)
            Yi = gsl_matrix_row(Y, i)
            gsl_vector_axpby(alpha, Xi.vector, beta, Yi.vector)
        return 0

def gsl_matrix_int_add(a, b):
    M = a.size1
    N = a.size2
    if b.size1 != M or b.size2 != N:
        gsl_error('matrices must have same dimensions', 19)
        return 19
    else:
        tda_a = a.tda
        tda_b = b.tda
        for i in range(M):
            for j in range(N):
                a.data[0][a.data[1] + (i * tda_a + j)] += b.data[0][b.data[1] + (i * tda_b + j)]
        return 0

def gsl_matrix_int_sub(a, b):
    M = a.size1
    N = a.size2
    if b.size1 != M or b.size2 != N:
        gsl_error('matrices must have same dimensions', 19)
        return 19
    else:
        tda_a = a.tda
        tda_b = b.tda
        for i in range(M):
            for j in range(N):
                a.data[0][a.data[1] + (i * tda_a + j)] -= b.data[0][b.data[1] + (i * tda_b + j)]
        return 0

def gsl_matrix_int_mul_elements(a, b):
    M = a.size1
    N = a.size2
    if b.size1 != M or b.size2 != N:
        gsl_error('matrices must have same dimensions', 19)
        return 19
    else:
        tda_a = a.tda
        tda_b = b.tda
        for i in range(M):
            for j in range(N):
                a.data[0][a.data[1] + (i * tda_a + j)] *= b.data[0][b.data[1] + (i * tda_b + j)]
        return 0

def gsl_matrix_int_div_elements(a, b):
    M = a.size1
    N = a.size2
    if b.size1 != M or b.size2 != N:
        gsl_error('matrices must have same dimensions', 19)
        return 19
    else:
        tda_a = a.tda
        tda_b = b.tda
        for i in range(M):
            for j in range(N):
                a.data[0][a.data[1] + (i * tda_a + j)] = _idiv(a.data[0][a.data[1] + (i * tda_a + j)], b.data[0][b.data[1] + (i * tda_b + j)])
        return 0

def gsl_matrix_int_scale(a, x):
    M = a.size1
    N = a.size2
    tda = a.tda
    for i in range(M):
        for j in range(N):
            a.data[0][a.data[1] + (i * tda + j)] *= x
    return 0

def gsl_matrix_int_scale_rows(a, x):
    M = a.size1
    if x.size != M:
        gsl_error('x must match number of rows of A', 19)
        return 19
    else:
        for i in range(M):
            xi = x.data[0][x.data[1] + i * x.stride]
            v = gsl_matrix_int_row(a, i)
            gsl_vector_int_scale(v.vector, xi)
        return 0

def gsl_matrix_int_scale_columns(a, x):
    N = a.size2
    if x.size != N:
        gsl_error('x must match number of columns of A', 19)
        return 19
    else:
        for i in range(N):
            xi = x.data[0][x.data[1] + i * x.stride]
            v = gsl_matrix_int_column(a, i)
            gsl_vector_int_scale(v.vector, xi)
        return 0

def gsl_matrix_int_add_constant(a, x):
    M = a.size1
    N = a.size2
    tda = a.tda
    for i in range(M):
        for j in range(N):
            a.data[0][a.data[1] + (i * tda + j)] += x
    return 0

def gsl_matrix_int_add_diagonal(a, x):
    M = a.size1
    N = a.size2
    tda = a.tda
    loop_lim = M if M < N else N
    for i in range(loop_lim):
        a.data[0][a.data[1] + (i * tda + i)] += x
    return 0

def gsl_matrix_int_axpby(alpha, X, beta, Y):
    M = X.size1
    if M != Y.size1 or X.size2 != Y.size2:
        gsl_error('X and Y must have same dimensions', 19)
        return 19
    else:
        for i in range(M):
            Xi = gsl_matrix_int_const_row(X, i)
            Yi = gsl_matrix_int_row(Y, i)
            gsl_vector_int_axpby(alpha, Xi.vector, beta, Yi.vector)
        return 0
from .._err import gsl_error
from ..matrix.rowcol import gsl_matrix_column, gsl_matrix_complex_column, gsl_matrix_complex_const_row, gsl_matrix_complex_row, gsl_matrix_const_row, gsl_matrix_int_column, gsl_matrix_int_const_row, gsl_matrix_int_row, gsl_matrix_row
from ..vector.oper import gsl_vector_axpby, gsl_vector_complex_axpby, gsl_vector_complex_scale, gsl_vector_int_axpby, gsl_vector_int_scale, gsl_vector_scale
from ..vector.vector import gsl_vector_complex_get, gsl_vector_get, gsl_vector_int_get
