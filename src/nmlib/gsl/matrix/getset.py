"""Translated from matrix/getset.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _N
from .._types import gsl_vector, gsl_vector_complex, gsl_vector_int, gsl_vector_uint

def gsl_matrix_complex_get_row(v, m, i):
    M = m.size1
    N = m.size2
    tda = m.tda
    if i >= M:
        gsl_error('row index is out of range', 4)
        return 4
    if v.size != N:
        gsl_error('matrix row size and vector length are not equal', 19)
        return 19
    v_data = v.data
    v_data_b, v_data_o = v_data or _N
    row_data = (m.data[0], m.data[1] + 2 * i * tda)
    row_data_b, row_data_o = row_data or _N
    stride = v.stride
    for j in range(N):
        for k in range(2):
            v_data_b[v_data_o + (2 * stride * j + k)] = row_data_b[row_data_o + (2 * j + k)]
    return 0

def gsl_matrix_complex_get_col(v, m, j):
    M = m.size1
    N = m.size2
    tda = m.tda
    if j >= N:
        gsl_error('column index is out of range', 4)
        return 4
    if v.size != M:
        gsl_error('matrix column size and vector length are not equal', 19)
        return 19
    v_data = v.data
    v_data_b, v_data_o = v_data or _N
    column_data = (m.data[0], m.data[1] + 2 * j)
    column_data_b, column_data_o = column_data or _N
    stride = v.stride
    for i in range(M):
        for k in range(2):
            v_data_b[v_data_o + (stride * 2 * i + k)] = column_data_b[column_data_o + (2 * i * tda + k)]
    return 0

def gsl_matrix_complex_set_row(m, i, v):
    M = m.size1
    N = m.size2
    tda = m.tda
    if i >= M:
        gsl_error('row index is out of range', 4)
        return 4
    if v.size != N:
        gsl_error('matrix row size and vector length are not equal', 19)
        return 19
    v_data = v.data
    v_data_b, v_data_o = v_data or _N
    row_data = (m.data[0], m.data[1] + 2 * i * tda)
    row_data_b, row_data_o = row_data or _N
    stride = v.stride
    for j in range(N):
        for k in range(2):
            row_data_b[row_data_o + (2 * j + k)] = v_data_b[v_data_o + (2 * stride * j + k)]
    return 0

def gsl_matrix_complex_set_col(m, j, v):
    M = m.size1
    N = m.size2
    tda = m.tda
    if j >= N:
        gsl_error('column index is out of range', 4)
        return 4
    if v.size != M:
        gsl_error('matrix column size and vector length are not equal', 19)
        return 19
    v_data = v.data
    v_data_b, v_data_o = v_data or _N
    column_data = (m.data[0], m.data[1] + 2 * j)
    column_data_b, column_data_o = column_data or _N
    stride = v.stride
    for i in range(M):
        for k in range(2):
            column_data_b[column_data_o + (2 * i * tda + k)] = v_data_b[v_data_o + (2 * stride * i + k)]
    return 0

def gsl_vector_complex_alloc_row_from_matrix(m, i):
    M = m.size1
    if i >= M:
        gsl_error('row index is out of range', 4)
        return None
    v = gsl_vector_complex()
    if v is None:
        gsl_error('failed to allocate space for vector struct', 8)
        return None
    v.data = (m.data[0], m.data[1] + 2 * i * m.tda)
    v.size = m.size2
    v.stride = 1
    v.block = None
    return v

def gsl_vector_complex_alloc_col_from_matrix(m, j):
    N = m.size2
    if j >= N:
        gsl_error('column index is out of range', 4)
        return None
    v = gsl_vector_complex()
    if v is None:
        gsl_error('failed to allocate space for vector struct', 8)
        return None
    v.data = (m.data[0], m.data[1] + 2 * j)
    v.size = m.size1
    v.stride = m.tda
    v.block = None
    return v

def gsl_matrix_get_row(v, m, i):
    M = m.size1
    N = m.size2
    tda = m.tda
    if i >= M:
        gsl_error('row index is out of range', 4)
        return 4
    if v.size != N:
        gsl_error('matrix row size and vector length are not equal', 19)
        return 19
    v_data = v.data
    v_data_b, v_data_o = v_data or _N
    row_data = (m.data[0], m.data[1] + i * tda)
    row_data_b, row_data_o = row_data or _N
    stride = v.stride
    for j in range(N):
        for k in range(1):
            v_data_b[v_data_o + (stride * j + k)] = row_data_b[row_data_o + (j + k)]
    return 0

def gsl_matrix_get_col(v, m, j):
    M = m.size1
    N = m.size2
    tda = m.tda
    if j >= N:
        gsl_error('column index is out of range', 4)
        return 4
    if v.size != M:
        gsl_error('matrix column size and vector length are not equal', 19)
        return 19
    v_data = v.data
    v_data_b, v_data_o = v_data or _N
    column_data = (m.data[0], m.data[1] + j)
    column_data_b, column_data_o = column_data or _N
    stride = v.stride
    for i in range(M):
        for k in range(1):
            v_data_b[v_data_o + (stride * i + k)] = column_data_b[column_data_o + (i * tda + k)]
    return 0

def gsl_matrix_set_row(m, i, v):
    M = m.size1
    N = m.size2
    tda = m.tda
    if i >= M:
        gsl_error('row index is out of range', 4)
        return 4
    if v.size != N:
        gsl_error('matrix row size and vector length are not equal', 19)
        return 19
    v_data = v.data
    v_data_b, v_data_o = v_data or _N
    row_data = (m.data[0], m.data[1] + i * tda)
    row_data_b, row_data_o = row_data or _N
    stride = v.stride
    for j in range(N):
        for k in range(1):
            row_data_b[row_data_o + (j + k)] = v_data_b[v_data_o + (stride * j + k)]
    return 0

def gsl_matrix_set_col(m, j, v):
    M = m.size1
    N = m.size2
    tda = m.tda
    if j >= N:
        gsl_error('column index is out of range', 4)
        return 4
    if v.size != M:
        gsl_error('matrix column size and vector length are not equal', 19)
        return 19
    v_data = v.data
    v_data_b, v_data_o = v_data or _N
    column_data = (m.data[0], m.data[1] + j)
    column_data_b, column_data_o = column_data or _N
    stride = v.stride
    for i in range(M):
        for k in range(1):
            column_data_b[column_data_o + (i * tda + k)] = v_data_b[v_data_o + (stride * i + k)]
    return 0

def gsl_vector_alloc_row_from_matrix(m, i):
    M = m.size1
    if i >= M:
        gsl_error('row index is out of range', 4)
        return None
    v = gsl_vector()
    if v is None:
        gsl_error('failed to allocate space for vector struct', 8)
        return None
    v.data = (m.data[0], m.data[1] + i * m.tda)
    v.size = m.size2
    v.stride = 1
    v.block = None
    return v

def gsl_vector_alloc_col_from_matrix(m, j):
    N = m.size2
    if j >= N:
        gsl_error('column index is out of range', 4)
        return None
    v = gsl_vector()
    if v is None:
        gsl_error('failed to allocate space for vector struct', 8)
        return None
    v.data = (m.data[0], m.data[1] + j)
    v.size = m.size1
    v.stride = m.tda
    v.block = None
    return v

def gsl_vector_uint_alloc_row_from_matrix(m, i):
    M = m.size1
    if i >= M:
        gsl_error('row index is out of range', 4)
        return None
    v = gsl_vector_uint()
    if v is None:
        gsl_error('failed to allocate space for vector struct', 8)
        return None
    v.data = (m.data[0], m.data[1] + i * m.tda)
    v.size = m.size2
    v.stride = 1
    v.block = None
    return v

def gsl_vector_uint_alloc_col_from_matrix(m, j):
    N = m.size2
    if j >= N:
        gsl_error('column index is out of range', 4)
        return None
    v = gsl_vector_uint()
    if v is None:
        gsl_error('failed to allocate space for vector struct', 8)
        return None
    v.data = (m.data[0], m.data[1] + j)
    v.size = m.size1
    v.stride = m.tda
    v.block = None
    return v

def gsl_matrix_int_get_row(v, m, i):
    M = m.size1
    N = m.size2
    tda = m.tda
    if i >= M:
        gsl_error('row index is out of range', 4)
        return 4
    if v.size != N:
        gsl_error('matrix row size and vector length are not equal', 19)
        return 19
    v_data = v.data
    v_data_b, v_data_o = v_data or _N
    row_data = (m.data[0], m.data[1] + i * tda)
    row_data_b, row_data_o = row_data or _N
    stride = v.stride
    for j in range(N):
        for k in range(1):
            v_data_b[v_data_o + (stride * j + k)] = row_data_b[row_data_o + (j + k)]
    return 0

def gsl_matrix_int_get_col(v, m, j):
    M = m.size1
    N = m.size2
    tda = m.tda
    if j >= N:
        gsl_error('column index is out of range', 4)
        return 4
    if v.size != M:
        gsl_error('matrix column size and vector length are not equal', 19)
        return 19
    v_data = v.data
    v_data_b, v_data_o = v_data or _N
    column_data = (m.data[0], m.data[1] + j)
    column_data_b, column_data_o = column_data or _N
    stride = v.stride
    for i in range(M):
        for k in range(1):
            v_data_b[v_data_o + (stride * i + k)] = column_data_b[column_data_o + (i * tda + k)]
    return 0

def gsl_matrix_int_set_row(m, i, v):
    M = m.size1
    N = m.size2
    tda = m.tda
    if i >= M:
        gsl_error('row index is out of range', 4)
        return 4
    if v.size != N:
        gsl_error('matrix row size and vector length are not equal', 19)
        return 19
    v_data = v.data
    v_data_b, v_data_o = v_data or _N
    row_data = (m.data[0], m.data[1] + i * tda)
    row_data_b, row_data_o = row_data or _N
    stride = v.stride
    for j in range(N):
        for k in range(1):
            row_data_b[row_data_o + (j + k)] = v_data_b[v_data_o + (stride * j + k)]
    return 0

def gsl_matrix_int_set_col(m, j, v):
    M = m.size1
    N = m.size2
    tda = m.tda
    if j >= N:
        gsl_error('column index is out of range', 4)
        return 4
    if v.size != M:
        gsl_error('matrix column size and vector length are not equal', 19)
        return 19
    v_data = v.data
    v_data_b, v_data_o = v_data or _N
    column_data = (m.data[0], m.data[1] + j)
    column_data_b, column_data_o = column_data or _N
    stride = v.stride
    for i in range(M):
        for k in range(1):
            column_data_b[column_data_o + (i * tda + k)] = v_data_b[v_data_o + (stride * i + k)]
    return 0

def gsl_vector_int_alloc_row_from_matrix(m, i):
    M = m.size1
    if i >= M:
        gsl_error('row index is out of range', 4)
        return None
    v = gsl_vector_int()
    if v is None:
        gsl_error('failed to allocate space for vector struct', 8)
        return None
    v.data = (m.data[0], m.data[1] + i * m.tda)
    v.size = m.size2
    v.stride = 1
    v.block = None
    return v

def gsl_vector_int_alloc_col_from_matrix(m, j):
    N = m.size2
    if j >= N:
        gsl_error('column index is out of range', 4)
        return None
    v = gsl_vector_int()
    if v is None:
        gsl_error('failed to allocate space for vector struct', 8)
        return None
    v.data = (m.data[0], m.data[1] + j)
    v.size = m.size1
    v.stride = m.tda
    v.block = None
    return v
from .._err import gsl_error
