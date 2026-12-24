"""Translated from linalg/balance.c of the GNU Scientific Library 2.9.
Copyright (C) 2001, 2004, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv

def gsl_linalg_balance_columns(A, D):
    N = A.size2
    if D.size != A.size2:
        gsl_error('length of D must match second dimension of A', 4)
        return 4
    gsl_vector_set_all(D, 1.0)
    for j in range(N):
        A_j = gsl_matrix_column(A, j)
        s = gsl_blas_dasum(A_j.vector)
        f = 1.0
        if s == 0.0 or not gsl_finite(s):
            gsl_vector_set(D, j, f)
            continue
        while s > 1.0:
            s = s / 2.0
            f *= 2.0
        while s < 0.5:
            s *= 2.0
            f = f / 2.0
        gsl_vector_set(D, j, f)
        if f != 1.0:
            gsl_blas_dscal(1.0 / f if f else _fdiv(1.0, f), A_j.vector)
    return 0
from ..blas.blas import gsl_blas_dasum, gsl_blas_dscal
from .._err import gsl_error
from ..sys.infnan import gsl_finite
from ..matrix.rowcol import gsl_matrix_column
from ..vector.vector import gsl_vector_set
from ..vector.init import gsl_vector_set_all
