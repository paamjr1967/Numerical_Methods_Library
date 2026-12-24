"""Translated from linalg/hesstri.c of the GNU Scientific Library 2.9.
Copyright (C) 2006, 2007 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._types import _gsl_vector_view

def gsl_linalg_hesstri_decomp(A, B, U, V, work):
    N = A.size1
    if (N != A.size2 or N != B.size1) or N != B.size2:
        gsl_error('Hessenberg-triangular reduction requires square matrices', 20)
        return 20
    elif N != work.size:
        gsl_error('length of workspace must match matrix dimension', 19)
        return 19
    else:
        cs = [0.0]
        sn = [0.0]
        xv = _gsl_vector_view()
        yv = _gsl_vector_view()
        gsl_linalg_QR_decomp(B, work)
        gsl_linalg_QR_QTmat(B, work, A)
        if U is not None:
            gsl_linalg_QR_unpack(B, work, U, B)
        else:
            for j in range(N - 1 & 18446744073709551615):
                for i in range(j + 1, N):
                    gsl_matrix_set(B, i, j, 0.0)
        if V is not None:
            gsl_matrix_set_identity(V)
        if N < 3:
            return 0
        for j in range(N - 2 & 18446744073709551615):
            i = N - 1 & 18446744073709551615
            while i >= j + 2:
                gsl_linalg_givens(A.data[0][A.data[1] + (i - 1 & 18446744073709551615) * A.tda + j], A.data[0][A.data[1] + i * A.tda + j], (cs, 0), (sn, 0))
                sn[0] = -sn[0]
                xv = gsl_matrix_subrow(A, i - 1 & 18446744073709551615, j, N - j & 18446744073709551615)
                yv = gsl_matrix_subrow(A, i, j, N - j & 18446744073709551615)
                gsl_blas_drot(xv.vector, yv.vector, cs[0], sn[0])
                xv = gsl_matrix_subrow(B, i - 1 & 18446744073709551615, i - 1 & 18446744073709551615, N - i + 1 & 18446744073709551615)
                yv = gsl_matrix_subrow(B, i, i - 1 & 18446744073709551615, N - i + 1 & 18446744073709551615)
                gsl_blas_drot(xv.vector, yv.vector, cs[0], sn[0])
                if U is not None:
                    xv = gsl_matrix_column(U, i - 1 & 18446744073709551615)
                    yv = gsl_matrix_column(U, i)
                    gsl_blas_drot(xv.vector, yv.vector, cs[0], sn[0])
                gsl_linalg_givens(-B.data[0][B.data[1] + i * B.tda + i], B.data[0][B.data[1] + i * B.tda + (i - 1 & 18446744073709551615)], (cs, 0), (sn, 0))
                sn[0] = -sn[0]
                xv = gsl_matrix_subcolumn(B, i - 1 & 18446744073709551615, 0, i + 1)
                yv = gsl_matrix_subcolumn(B, i, 0, i + 1)
                gsl_blas_drot(xv.vector, yv.vector, cs[0], sn[0])
                xv = gsl_matrix_column(A, i - 1 & 18446744073709551615)
                yv = gsl_matrix_column(A, i)
                gsl_blas_drot(xv.vector, yv.vector, cs[0], sn[0])
                if V is not None:
                    xv = gsl_matrix_column(V, i - 1 & 18446744073709551615)
                    yv = gsl_matrix_column(V, i)
                    gsl_blas_drot(xv.vector, yv.vector, cs[0], sn[0])
                i = i - 1 & 18446744073709551615
        return 0
from ..blas.blas import gsl_blas_drot
from .._err import gsl_error
from ..linalg.qr import gsl_linalg_QR_QTmat, gsl_linalg_QR_decomp, gsl_linalg_QR_unpack
from ..linalg.inline import gsl_linalg_givens
from ..matrix.rowcol import gsl_matrix_column, gsl_matrix_subcolumn, gsl_matrix_subrow
from ..matrix.matrix import gsl_matrix_get, gsl_matrix_set
from ..matrix.init import gsl_matrix_set_identity
