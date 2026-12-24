"""Translated from eigen/gensymmv.c of the GNU Scientific Library 2.9.
Copyright (C) 2007 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv
from .._types import gsl_eigen_gensymmv_workspace

def gsl_eigen_gensymmv_alloc(n):
    if n == 0:
        gsl_error('matrix dimension must be positive integer', 4)
        return None
    w = gsl_eigen_gensymmv_workspace()
    if w is None:
        gsl_error('failed to allocate space for workspace', 8)
        return None
    w.size = n
    w.symmv_workspace_p = gsl_eigen_symmv_alloc(n)
    if not w.symmv_workspace_p is not None:
        gsl_eigen_gensymmv_free(w)
        gsl_error('failed to allocate space for symmv workspace', 8)
        return None
    return w

def gsl_eigen_gensymmv_free(w):
    if not w is not None:
        return
    if w.symmv_workspace_p is not None:
        gsl_eigen_symmv_free(w.symmv_workspace_p)

def gsl_eigen_gensymmv(A, B, eval, evec, w):
    N = A.size1
    if N != A.size2:
        gsl_error('matrix must be square to compute eigenvalues', 20)
        return 20
    elif N != B.size1 or N != B.size2:
        gsl_error('B matrix dimensions must match A', 19)
        return 19
    elif eval.size != N:
        gsl_error('eigenvalue vector must match matrix size', 19)
        return 19
    elif evec.size1 != evec.size2:
        gsl_error('eigenvector matrix must be square', 20)
        return 20
    elif evec.size1 != N:
        gsl_error('eigenvector matrix has wrong size', 19)
        return 19
    elif w.size != N:
        gsl_error('matrix size does not match workspace', 19)
        return 19
    else:
        s = gsl_linalg_cholesky_decomp1(B)
        if s != 0:
            return s
        gsl_eigen_gensymm_standardize(A, B)
        s = gsl_eigen_symmv(A, eval, evec, w.symmv_workspace_p)
        if s != 0:
            return s
        gsl_blas_dtrsm(141, 122, 112, 131, 1.0, B, evec)
        gensymmv_normalize_eigenvectors(evec)
        return 0

def gensymmv_normalize_eigenvectors(evec):
    N = evec.size1
    for i in range(N):
        vi = gsl_matrix_column(evec, i)
        scale = _fdiv(1.0, gsl_blas_dnrm2(vi.vector))
        gsl_blas_dscal(scale, vi.vector)
from ..blas.blas import gsl_blas_dnrm2, gsl_blas_dscal, gsl_blas_dtrsm
from ..eigen.gensymm import gsl_eigen_gensymm_standardize
from ..eigen.symmv import gsl_eigen_symmv, gsl_eigen_symmv_alloc, gsl_eigen_symmv_free
from .._err import gsl_error
from ..linalg.cholesky import gsl_linalg_cholesky_decomp1
from ..matrix.rowcol import gsl_matrix_column
