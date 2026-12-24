"""Translated from matrix/swap.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _N

def gsl_matrix_complex_swap_rows(m, i, j):
    size1 = m.size1
    size2 = m.size2
    if i >= size1:
        gsl_error('first row index is out of range', 4)
        return 4
    if j >= size1:
        gsl_error('second row index is out of range', 4)
        return 4
    if i != j:
        row1 = (m.data[0], m.data[1] + 2 * i * m.tda)
        row1_b, row1_o = row1 or _N
        row2 = (m.data[0], m.data[1] + 2 * j * m.tda)
        row2_b, row2_o = row2 or _N
        for k in range(2 * size2):
            tmp = row1_b[row1_o + k]
            row1_b[row1_o + k] = row2_b[row2_o + k]
            row2_b[row2_o + k] = tmp
    return 0

def gsl_matrix_complex_swap_columns(m, i, j):
    size1 = m.size1
    size2 = m.size2
    if i >= size2:
        gsl_error('first column index is out of range', 4)
        return 4
    if j >= size2:
        gsl_error('second column index is out of range', 4)
        return 4
    if i != j:
        col1 = (m.data[0], m.data[1] + 2 * i)
        col1_b, col1_o = col1 or _N
        col2 = (m.data[0], m.data[1] + 2 * j)
        col2_b, col2_o = col2 or _N
        for p in range(size1):
            n = p * 2 * m.tda
            for k in range(2):
                tmp = col1_b[col1_o + (n + k)]
                col1_b[col1_o + (n + k)] = col2_b[col2_o + (n + k)]
                col2_b[col2_o + (n + k)] = tmp
    return 0

def gsl_matrix_complex_swap_rowcol(m, i, j):
    size1 = m.size1
    size2 = m.size2
    if size1 != size2:
        gsl_error('matrix must be square to swap row and column', 20)
        return 20
    if i >= size1:
        gsl_error('row index is out of range', 4)
        return 4
    if j >= size2:
        gsl_error('column index is out of range', 4)
        return 4
    row = (m.data[0], m.data[1] + 2 * i * m.tda)
    row_b, row_o = row or _N
    col = (m.data[0], m.data[1] + 2 * j)
    col_b, col_o = col or _N
    for p in range(size1):
        r = p * 2
        c = p * 2 * m.tda
        for k in range(2):
            tmp = col_b[col_o + (c + k)]
            col_b[col_o + (c + k)] = row_b[row_o + (r + k)]
            row_b[row_o + (r + k)] = tmp
    return 0

def gsl_matrix_complex_transpose(m):
    size1 = m.size1
    size2 = m.size2
    if size1 != size2:
        gsl_error('matrix must be square to take transpose', 20)
        return 20
    for i in range(size1):
        for j in range(i + 1, size2):
            for k in range(2):
                e1 = (i * m.tda + j) * 2 + k
                e2 = (j * m.tda + i) * 2 + k
                tmp = m.data[0][m.data[1] + e1]
                m.data[0][m.data[1] + e1] = m.data[0][m.data[1] + e2]
                m.data[0][m.data[1] + e2] = tmp
    return 0

def gsl_matrix_complex_transpose_memcpy(dest, src):
    src_size1 = src.size1
    src_size2 = src.size2
    dest_size1 = dest.size1
    dest_size2 = dest.size2
    if dest_size2 != src_size1 or dest_size1 != src_size2:
        gsl_error('dimensions of dest matrix must be transpose of src matrix', 19)
        return 19
    for i in range(src_size1):
        a = gsl_matrix_complex_const_row(src, i)
        b = gsl_matrix_complex_column(dest, i)
        gsl_blas_zcopy(a.vector, b.vector)
    return 0

def gsl_matrix_complex_transpose_tricpy(Uplo_src, Diag, dest, src):
    M = src.size1
    N = src.size2
    K = M if M < N else N
    if M != dest.size2 or N != dest.size1:
        gsl_error('matrix sizes are different', 19)
        return 19
    if Uplo_src == 122:
        for i in range(1, K):
            a = gsl_matrix_complex_const_subrow(src, i, 0, i)
            b = gsl_matrix_complex_subcolumn(dest, i, 0, i)
            gsl_blas_zcopy(a.vector, b.vector)
    elif Uplo_src == 121:
        for i in range(K - 1 & 18446744073709551615):
            a = gsl_matrix_complex_const_subrow(src, i, i + 1, K - i - 1 & 18446744073709551615)
            b = gsl_matrix_complex_subcolumn(dest, i, i + 1, K - i - 1 & 18446744073709551615)
            gsl_blas_zcopy(a.vector, b.vector)
    if Diag == 131:
        a = gsl_matrix_complex_const_diagonal(src)
        b = gsl_matrix_complex_diagonal(dest)
        gsl_blas_zcopy(a.vector, b.vector)
    return 0

def gsl_matrix_complex_conjtrans_memcpy(dest, src):
    src_size1 = src.size1
    src_size2 = src.size2
    dest_size1 = dest.size1
    dest_size2 = dest.size2
    if dest_size2 != src_size1 or dest_size1 != src_size2:
        gsl_error('dimensions of dest matrix must be transpose of src matrix', 19)
        return 19
    for i in range(dest_size1):
        for j in range(dest_size2):
            e1 = (i * dest.tda + j) * 2
            e2 = (j * src.tda + i) * 2
            dest.data[0][dest.data[1] + e1] = src.data[0][src.data[1] + e2]
            dest.data[0][dest.data[1] + (e1 + 1)] = -src.data[0][src.data[1] + (e2 + 1)]
    return 0

def gsl_matrix_swap_rows(m, i, j):
    size1 = m.size1
    size2 = m.size2
    if i >= size1:
        gsl_error('first row index is out of range', 4)
        return 4
    if j >= size1:
        gsl_error('second row index is out of range', 4)
        return 4
    if i != j:
        row1 = (m.data[0], m.data[1] + i * m.tda)
        row1_b, row1_o = row1 or _N
        row2 = (m.data[0], m.data[1] + j * m.tda)
        row2_b, row2_o = row2 or _N
        for k in range(size2):
            tmp = row1_b[row1_o + k]
            row1_b[row1_o + k] = row2_b[row2_o + k]
            row2_b[row2_o + k] = tmp
    return 0

def gsl_matrix_swap_columns(m, i, j):
    size1 = m.size1
    size2 = m.size2
    if i >= size2:
        gsl_error('first column index is out of range', 4)
        return 4
    if j >= size2:
        gsl_error('second column index is out of range', 4)
        return 4
    if i != j:
        col1 = (m.data[0], m.data[1] + i)
        col1_b, col1_o = col1 or _N
        col2 = (m.data[0], m.data[1] + j)
        col2_b, col2_o = col2 or _N
        for p in range(size1):
            n = p * m.tda
            for k in range(1):
                tmp = col1_b[col1_o + (n + k)]
                col1_b[col1_o + (n + k)] = col2_b[col2_o + (n + k)]
                col2_b[col2_o + (n + k)] = tmp
    return 0

def gsl_matrix_swap_rowcol(m, i, j):
    size1 = m.size1
    size2 = m.size2
    if size1 != size2:
        gsl_error('matrix must be square to swap row and column', 20)
        return 20
    if i >= size1:
        gsl_error('row index is out of range', 4)
        return 4
    if j >= size2:
        gsl_error('column index is out of range', 4)
        return 4
    row = (m.data[0], m.data[1] + i * m.tda)
    row_b, row_o = row or _N
    col = (m.data[0], m.data[1] + j)
    col_b, col_o = col or _N
    for p in range(size1):
        r = p
        c = p * m.tda
        for k in range(1):
            tmp = col_b[col_o + (c + k)]
            col_b[col_o + (c + k)] = row_b[row_o + (r + k)]
            row_b[row_o + (r + k)] = tmp
    return 0

def gsl_matrix_transpose(m):
    size1 = m.size1
    size2 = m.size2
    if size1 != size2:
        gsl_error('matrix must be square to take transpose', 20)
        return 20
    for i in range(size1):
        for j in range(i + 1, size2):
            for k in range(1):
                e1 = i * m.tda + j + k
                e2 = j * m.tda + i + k
                tmp = m.data[0][m.data[1] + e1]
                m.data[0][m.data[1] + e1] = m.data[0][m.data[1] + e2]
                m.data[0][m.data[1] + e2] = tmp
    return 0

def gsl_matrix_transpose_memcpy(dest, src):
    src_size1 = src.size1
    src_size2 = src.size2
    dest_size1 = dest.size1
    dest_size2 = dest.size2
    if dest_size2 != src_size1 or dest_size1 != src_size2:
        gsl_error('dimensions of dest matrix must be transpose of src matrix', 19)
        return 19
    for i in range(src_size1):
        a = gsl_matrix_const_row(src, i)
        b = gsl_matrix_column(dest, i)
        gsl_blas_dcopy(a.vector, b.vector)
    return 0

def gsl_matrix_transpose_tricpy(Uplo_src, Diag, dest, src):
    M = src.size1
    N = src.size2
    K = M if M < N else N
    if M != dest.size2 or N != dest.size1:
        gsl_error('matrix sizes are different', 19)
        return 19
    if Uplo_src == 122:
        for i in range(1, K):
            a = gsl_matrix_const_subrow(src, i, 0, i)
            b = gsl_matrix_subcolumn(dest, i, 0, i)
            gsl_blas_dcopy(a.vector, b.vector)
    elif Uplo_src == 121:
        for i in range(K - 1 & 18446744073709551615):
            a = gsl_matrix_const_subrow(src, i, i + 1, K - i - 1 & 18446744073709551615)
            b = gsl_matrix_subcolumn(dest, i, i + 1, K - i - 1 & 18446744073709551615)
            gsl_blas_dcopy(a.vector, b.vector)
    if Diag == 131:
        a = gsl_matrix_const_diagonal(src)
        b = gsl_matrix_diagonal(dest)
        gsl_blas_dcopy(a.vector, b.vector)
    return 0

def gsl_matrix_int_swap_rows(m, i, j):
    size1 = m.size1
    size2 = m.size2
    if i >= size1:
        gsl_error('first row index is out of range', 4)
        return 4
    if j >= size1:
        gsl_error('second row index is out of range', 4)
        return 4
    if i != j:
        row1 = (m.data[0], m.data[1] + i * m.tda)
        row1_b, row1_o = row1 or _N
        row2 = (m.data[0], m.data[1] + j * m.tda)
        row2_b, row2_o = row2 or _N
        for k in range(size2):
            tmp = row1_b[row1_o + k]
            row1_b[row1_o + k] = row2_b[row2_o + k]
            row2_b[row2_o + k] = tmp
    return 0

def gsl_matrix_int_swap_columns(m, i, j):
    size1 = m.size1
    size2 = m.size2
    if i >= size2:
        gsl_error('first column index is out of range', 4)
        return 4
    if j >= size2:
        gsl_error('second column index is out of range', 4)
        return 4
    if i != j:
        col1 = (m.data[0], m.data[1] + i)
        col1_b, col1_o = col1 or _N
        col2 = (m.data[0], m.data[1] + j)
        col2_b, col2_o = col2 or _N
        for p in range(size1):
            n = p * m.tda
            for k in range(1):
                tmp = col1_b[col1_o + (n + k)]
                col1_b[col1_o + (n + k)] = col2_b[col2_o + (n + k)]
                col2_b[col2_o + (n + k)] = tmp
    return 0

def gsl_matrix_int_swap_rowcol(m, i, j):
    size1 = m.size1
    size2 = m.size2
    if size1 != size2:
        gsl_error('matrix must be square to swap row and column', 20)
        return 20
    if i >= size1:
        gsl_error('row index is out of range', 4)
        return 4
    if j >= size2:
        gsl_error('column index is out of range', 4)
        return 4
    row = (m.data[0], m.data[1] + i * m.tda)
    row_b, row_o = row or _N
    col = (m.data[0], m.data[1] + j)
    col_b, col_o = col or _N
    for p in range(size1):
        r = p
        c = p * m.tda
        for k in range(1):
            tmp = col_b[col_o + (c + k)]
            col_b[col_o + (c + k)] = row_b[row_o + (r + k)]
            row_b[row_o + (r + k)] = tmp
    return 0

def gsl_matrix_int_transpose(m):
    size1 = m.size1
    size2 = m.size2
    if size1 != size2:
        gsl_error('matrix must be square to take transpose', 20)
        return 20
    for i in range(size1):
        for j in range(i + 1, size2):
            for k in range(1):
                e1 = i * m.tda + j + k
                e2 = j * m.tda + i + k
                tmp = m.data[0][m.data[1] + e1]
                m.data[0][m.data[1] + e1] = m.data[0][m.data[1] + e2]
                m.data[0][m.data[1] + e2] = tmp
    return 0

def gsl_matrix_int_transpose_memcpy(dest, src):
    src_size1 = src.size1
    src_size2 = src.size2
    dest_size1 = dest.size1
    dest_size2 = dest.size2
    if dest_size2 != src_size1 or dest_size1 != src_size2:
        gsl_error('dimensions of dest matrix must be transpose of src matrix', 19)
        return 19
    for i in range(dest_size1):
        for j in range(dest_size2):
            for k in range(1):
                e1 = i * dest.tda + j + k
                e2 = j * src.tda + i + k
                dest.data[0][dest.data[1] + e1] = src.data[0][src.data[1] + e2]
    return 0

def gsl_matrix_int_transpose_tricpy(Uplo_src, Diag, dest, src):
    M = src.size1
    N = src.size2
    K = M if M < N else N
    if M != dest.size2 or N != dest.size1:
        gsl_error('matrix sizes are different', 19)
        return 19
    src_tda = src.tda
    dest_tda = dest.tda
    if Uplo_src == 122:
        for i in range(K):
            for j in range(i):
                for k in range(1):
                    e1 = j * dest_tda + i + k
                    e2 = i * src_tda + j + k
                    dest.data[0][dest.data[1] + e1] = src.data[0][src.data[1] + e2]
    elif Uplo_src == 121:
        for i in range(K):
            for j in range(i + 1, K):
                for k in range(1):
                    e1 = j * dest_tda + i + k
                    e2 = i * src_tda + j + k
                    dest.data[0][dest.data[1] + e1] = src.data[0][src.data[1] + e2]
    else:
        gsl_error('invalid Uplo_src parameter', 4)
        return 4
    if Diag == 131:
        for i in range(K):
            for k in range(1):
                e1 = i * dest_tda + i + k
                e2 = i * src_tda + i + k
                dest.data[0][dest.data[1] + e1] = src.data[0][src.data[1] + e2]
    return 0
from ..blas.blas import gsl_blas_dcopy, gsl_blas_zcopy
from .._err import gsl_error
from ..matrix.rowcol import gsl_matrix_column, gsl_matrix_complex_column, gsl_matrix_complex_const_diagonal, gsl_matrix_complex_const_row, gsl_matrix_complex_const_subrow, gsl_matrix_complex_diagonal, gsl_matrix_complex_subcolumn, gsl_matrix_const_diagonal, gsl_matrix_const_row, gsl_matrix_const_subrow, gsl_matrix_diagonal, gsl_matrix_subcolumn
