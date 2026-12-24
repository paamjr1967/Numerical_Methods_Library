"""Translated from matrix/copy.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""

def gsl_matrix_complex_memcpy(dest, src):
    src_size1 = src.size1
    src_size2 = src.size2
    dest_size1 = dest.size1
    dest_size2 = dest.size2
    if src_size1 != dest_size1 or src_size2 != dest_size2:
        gsl_error('matrix sizes are different', 19)
        return 19
    for i in range(src_size1):
        sv = gsl_matrix_complex_const_row(src, i)
        dv = gsl_matrix_complex_row(dest, i)
        gsl_blas_zcopy(sv.vector, dv.vector)
    return 0

def gsl_matrix_complex_swap(dest, src):
    src_size1 = src.size1
    src_size2 = src.size2
    dest_size1 = dest.size1
    dest_size2 = dest.size2
    if src_size1 != dest_size1 or src_size2 != dest_size2:
        gsl_error('matrix sizes are different', 19)
        return 19
    for i in range(src_size1):
        sv = gsl_matrix_complex_row(src, i)
        dv = gsl_matrix_complex_row(dest, i)
        gsl_blas_zswap(sv.vector, dv.vector)
    return 0

def gsl_matrix_complex_tricpy(Uplo, Diag, dest, src):
    M = src.size1
    N = src.size2
    if M != dest.size1 or N != dest.size2:
        gsl_error('matrix sizes are different', 19)
        return 19
    if Uplo == 122:
        for i in range(1, M):
            k = i if i < N else N
            a = gsl_matrix_complex_const_subrow(src, i, 0, k)
            b = gsl_matrix_complex_subrow(dest, i, 0, k)
            gsl_blas_zcopy(a.vector, b.vector)
    elif Uplo == 121:
        for i in range(M if M < N - 1 & 18446744073709551615 else N - 1 & 18446744073709551615):
            a = gsl_matrix_complex_const_subrow(src, i, i + 1, N - i - 1 & 18446744073709551615)
            b = gsl_matrix_complex_subrow(dest, i, i + 1, N - i - 1 & 18446744073709551615)
            gsl_blas_zcopy(a.vector, b.vector)
    if Diag == 131:
        a = gsl_matrix_complex_const_diagonal(src)
        b = gsl_matrix_complex_diagonal(dest)
        gsl_blas_zcopy(a.vector, b.vector)
    return 0

def gsl_matrix_memcpy(dest, src):
    src_size1 = src.size1
    src_size2 = src.size2
    dest_size1 = dest.size1
    dest_size2 = dest.size2
    if src_size1 != dest_size1 or src_size2 != dest_size2:
        gsl_error('matrix sizes are different', 19)
        return 19
    for i in range(src_size1):
        sv = gsl_matrix_const_row(src, i)
        dv = gsl_matrix_row(dest, i)
        gsl_blas_dcopy(sv.vector, dv.vector)
    return 0

def gsl_matrix_swap(dest, src):
    src_size1 = src.size1
    src_size2 = src.size2
    dest_size1 = dest.size1
    dest_size2 = dest.size2
    if src_size1 != dest_size1 or src_size2 != dest_size2:
        gsl_error('matrix sizes are different', 19)
        return 19
    for i in range(src_size1):
        sv = gsl_matrix_row(src, i)
        dv = gsl_matrix_row(dest, i)
        gsl_blas_dswap(sv.vector, dv.vector)
    return 0

def gsl_matrix_tricpy(Uplo, Diag, dest, src):
    M = src.size1
    N = src.size2
    if M != dest.size1 or N != dest.size2:
        gsl_error('matrix sizes are different', 19)
        return 19
    if Uplo == 122:
        for i in range(1, M):
            k = i if i < N else N
            a = gsl_matrix_const_subrow(src, i, 0, k)
            b = gsl_matrix_subrow(dest, i, 0, k)
            gsl_blas_dcopy(a.vector, b.vector)
    elif Uplo == 121:
        for i in range(M if M < N - 1 & 18446744073709551615 else N - 1 & 18446744073709551615):
            a = gsl_matrix_const_subrow(src, i, i + 1, N - i - 1 & 18446744073709551615)
            b = gsl_matrix_subrow(dest, i, i + 1, N - i - 1 & 18446744073709551615)
            gsl_blas_dcopy(a.vector, b.vector)
    if Diag == 131:
        a = gsl_matrix_const_diagonal(src)
        b = gsl_matrix_diagonal(dest)
        gsl_blas_dcopy(a.vector, b.vector)
    return 0

def gsl_matrix_int_memcpy(dest, src):
    src_size1 = src.size1
    src_size2 = src.size2
    dest_size1 = dest.size1
    dest_size2 = dest.size2
    if src_size1 != dest_size1 or src_size2 != dest_size2:
        gsl_error('matrix sizes are different', 19)
        return 19
    src_tda = src.tda
    dest_tda = dest.tda
    for i in range(src_size1):
        for j in range(src_size2):
            dest.data[0][dest.data[1] + (dest_tda * i + j)] = src.data[0][src.data[1] + (src_tda * i + j)]
    return 0

def gsl_matrix_int_swap(dest, src):
    src_size1 = src.size1
    src_size2 = src.size2
    dest_size1 = dest.size1
    dest_size2 = dest.size2
    if src_size1 != dest_size1 or src_size2 != dest_size2:
        gsl_error('matrix sizes are different', 19)
        return 19
    src_tda = src.tda
    dest_tda = dest.tda
    for i in range(src_size1):
        for j in range(src_size2):
            tmp = src.data[0][src.data[1] + (src_tda * i + j)]
            src.data[0][src.data[1] + (src_tda * i + j)] = dest.data[0][dest.data[1] + (dest_tda * i + j)]
            dest.data[0][dest.data[1] + (dest_tda * i + j)] = tmp
    return 0

def gsl_matrix_int_tricpy(Uplo, Diag, dest, src):
    M = src.size1
    N = src.size2
    if M != dest.size1 or N != dest.size2:
        gsl_error('matrix sizes are different', 19)
        return 19
    src_tda = src.tda
    dest_tda = dest.tda
    if Uplo == 122:
        for i in range(1, M):
            for j in range(i if i < N else N):
                for k in range(1):
                    e1 = i * dest_tda + j + k
                    e2 = i * src_tda + j + k
                    dest.data[0][dest.data[1] + e1] = src.data[0][src.data[1] + e2]
    elif Uplo == 121:
        for i in range(M):
            for j in range(i + 1, N):
                for k in range(1):
                    e1 = i * dest_tda + j + k
                    e2 = i * src_tda + j + k
                    dest.data[0][dest.data[1] + e1] = src.data[0][src.data[1] + e2]
    else:
        gsl_error('invalid Uplo parameter', 4)
        return 4
    if Diag == 131:
        for i in range(M if M < N else N):
            for k in range(1):
                e1 = i * dest_tda + i + k
                e2 = i * src_tda + i + k
                dest.data[0][dest.data[1] + e1] = src.data[0][src.data[1] + e2]
    return 0
from ..blas.blas import gsl_blas_dcopy, gsl_blas_dswap, gsl_blas_zcopy, gsl_blas_zswap
from .._err import gsl_error
from ..matrix.rowcol import gsl_matrix_complex_const_diagonal, gsl_matrix_complex_const_row, gsl_matrix_complex_const_subrow, gsl_matrix_complex_diagonal, gsl_matrix_complex_row, gsl_matrix_complex_subrow, gsl_matrix_const_diagonal, gsl_matrix_const_row, gsl_matrix_const_subrow, gsl_matrix_diagonal, gsl_matrix_row, gsl_matrix_subrow
