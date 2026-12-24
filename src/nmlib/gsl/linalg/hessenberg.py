"""Translated from linalg/hessenberg.c of the GNU Scientific Library 2.9.
Copyright (C) 2006 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._types import _gsl_matrix_view, _gsl_vector_view

def gsl_linalg_hessenberg_decomp(A, tau):
    N = A.size1
    if N != A.size2:
        gsl_error('Hessenberg reduction requires square matrix', 20)
        return 20
    elif N != tau.size:
        gsl_error('tau vector must match matrix size', 19)
        return 19
    elif N < 3:
        return 0
    else:
        c = _gsl_vector_view()
        hv = _gsl_vector_view()
        m = _gsl_matrix_view()
        for i in range(N - 2 & 18446744073709551615):
            c = gsl_matrix_subcolumn(A, i, i + 1, N - i - 1 & 18446744073709551615)
            hv = gsl_vector_subvector(tau, i + 1, N - (i + 1) & 18446744073709551615)
            gsl_vector_memcpy(hv.vector, c.vector)
            tau_i = gsl_linalg_householder_transform(hv.vector)
            m = gsl_matrix_submatrix(A, i + 1, i, N - (i + 1) & 18446744073709551615, N - i & 18446744073709551615)
            gsl_linalg_householder_hm(tau_i, hv.vector, m.matrix)
            m = gsl_matrix_submatrix(A, 0, i + 1, N, N - (i + 1) & 18446744073709551615)
            gsl_linalg_householder_mh(tau_i, hv.vector, m.matrix)
            gsl_vector_set(tau, i, tau_i)
            c = gsl_vector_subvector(c.vector, 1, c.vector.size - 1 & 18446744073709551615)
            hv = gsl_vector_subvector(hv.vector, 1, hv.vector.size - 1 & 18446744073709551615)
            gsl_vector_memcpy(c.vector, hv.vector)
        return 0

def gsl_linalg_hessenberg_unpack(H, tau, U):
    gsl_matrix_set_identity(U)
    s = gsl_linalg_hessenberg_unpack_accum(H, tau, U)
    return s

def gsl_linalg_hessenberg_unpack_accum(H, tau, V):
    N = H.size1
    if N != H.size2:
        gsl_error('Hessenberg reduction requires square matrix', 20)
        return 20
    elif N != tau.size:
        gsl_error('tau vector must match matrix size', 19)
        return 19
    elif N != V.size2:
        gsl_error('V matrix has wrong dimension', 19)
        return 19
    else:
        c = _gsl_vector_view()
        hv = _gsl_vector_view()
        m = _gsl_matrix_view()
        if N < 3:
            return 0
        for j in range(N - 2 & 18446744073709551615):
            c = gsl_matrix_column(H, j)
            tau_j = tau.data[0][tau.data[1] + j * tau.stride]
            hv = gsl_vector_subvector(c.vector, j + 1, N - (j + 1) & 18446744073709551615)
            m = gsl_matrix_submatrix(V, 0, j + 1, V.size1, N - (j + 1) & 18446744073709551615)
            gsl_linalg_householder_mh(tau_j, hv.vector, m.matrix)
        return 0

def gsl_linalg_hessenberg_set_zero(H):
    N = H.size1
    if N < 3:
        return 0
    for j in range(N - 2 & 18446744073709551615):
        for i in range(j + 2, N):
            gsl_matrix_set(H, i, j, 0.0)
    return 0

def gsl_linalg_hessenberg_submatrix(M, A, top, tau):
    N = A.size1
    N_M = M.size1
    if N != A.size2:
        gsl_error('Hessenberg reduction requires square matrix', 20)
        return 20
    elif N != tau.size:
        gsl_error('tau vector must match matrix size', 19)
        return 19
    elif N < 3:
        return 0
    else:
        c = _gsl_vector_view()
        hv = _gsl_vector_view()
        m = _gsl_matrix_view()
        for i in range(N - 2 & 18446744073709551615):
            c = gsl_matrix_subcolumn(A, i, i + 1, N - i - 1 & 18446744073709551615)
            hv = gsl_vector_subvector(tau, i + 1, N - (i + 1) & 18446744073709551615)
            gsl_vector_memcpy(hv.vector, c.vector)
            tau_i = gsl_linalg_householder_transform(hv.vector)
            m = gsl_matrix_submatrix(M, top + i + 1, top + i, N - (i + 1) & 18446744073709551615, N_M - top - i & 18446744073709551615)
            gsl_linalg_householder_hm(tau_i, hv.vector, m.matrix)
            m = gsl_matrix_submatrix(M, 0, top + i + 1, top + N, N - (i + 1) & 18446744073709551615)
            gsl_linalg_householder_mh(tau_i, hv.vector, m.matrix)
            gsl_vector_set(tau, i, tau_i)
            c = gsl_vector_subvector(c.vector, 1, c.vector.size - 1 & 18446744073709551615)
            hv = gsl_vector_subvector(hv.vector, 1, hv.vector.size - 1 & 18446744073709551615)
            gsl_vector_memcpy(c.vector, hv.vector)
        return 0
from .._err import gsl_error
from ..linalg.householder import gsl_linalg_householder_hm, gsl_linalg_householder_mh, gsl_linalg_householder_transform
from ..matrix.rowcol import gsl_matrix_column, gsl_matrix_subcolumn
from ..matrix.matrix import gsl_matrix_set
from ..matrix.init import gsl_matrix_set_identity
from ..matrix.submatrix import gsl_matrix_submatrix
from ..vector.vector import gsl_vector_get, gsl_vector_set
from ..vector.copy import gsl_vector_memcpy
from ..vector.subvector import gsl_vector_subvector
