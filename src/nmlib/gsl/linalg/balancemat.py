"""Translated from linalg/balancemat.c of the GNU Scientific Library 2.9.
Copyright (C) 2006 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv
from .._types import _gsl_vector_view

def gsl_linalg_balance_matrix(A, D):
    N = A.size1
    if N != D.size:
        gsl_error('vector must match matrix size', 19)
        return 19
    else:
        v = _gsl_vector_view()
        gsl_vector_set_all(D, 1.0)
        not_converged = 1
        while not_converged:
            not_converged = 0
            for i in range(N):
                row_norm = 0.0
                col_norm = 0.0
                for j in range(N):
                    if j != i:
                        col_norm += abs(A.data[0][A.data[1] + j * A.tda + i])
                        row_norm += abs(A.data[0][A.data[1] + i * A.tda + j])
                if col_norm == 0.0 or row_norm == 0.0:
                    continue
                g = row_norm / 2.0
                f = 1.0
                s = col_norm + row_norm
                while col_norm < g:
                    f *= 2.0
                    col_norm *= 4.0
                g = row_norm * 2.0
                while col_norm > g:
                    f = f / 2.0
                    col_norm = col_norm / 4.0
                if row_norm + col_norm < 0.95 * s * f:
                    not_converged = 1
                    g = 1.0 / f if f else _fdiv(1.0, f)
                    v = gsl_matrix_row(A, i)
                    gsl_blas_dscal(g, v.vector)
                    v = gsl_matrix_column(A, i)
                    gsl_blas_dscal(f, v.vector)
                    gsl_vector_set(D, i, D.data[0][D.data[1] + i * D.stride] * f)
        return 0

def gsl_linalg_balance_accum(A, D):
    N = A.size1
    if N != D.size:
        gsl_error('vector must match matrix size', 19)
        return 19
    else:
        r = _gsl_vector_view()
        for i in range(N):
            s = D.data[0][D.data[1] + i * D.stride]
            r = gsl_matrix_row(A, i)
            gsl_blas_dscal(s, r.vector)
        return 0
from ..blas.blas import gsl_blas_dscal
from .._err import gsl_error
from ..matrix.rowcol import gsl_matrix_column, gsl_matrix_row
from ..matrix.matrix import gsl_matrix_get
from ..vector.vector import gsl_vector_get, gsl_vector_set
from ..vector.init import gsl_vector_set_all
