"""Translated from eigen/genhermv.c of the GNU Scientific Library 2.9.
Copyright (C) 2007 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv
from .._types import gsl_eigen_genhermv_workspace

def gsl_eigen_genhermv_alloc(n):
    if n == 0:
        gsl_error('matrix dimension must be positive integer', 4)
        return None
    w = gsl_eigen_genhermv_workspace()
    if w is None:
        gsl_error('failed to allocate space for workspace', 8)
        return None
    w.size = n
    w.hermv_workspace_p = gsl_eigen_hermv_alloc(n)
    if not w.hermv_workspace_p is not None:
        gsl_eigen_genhermv_free(w)
        gsl_error('failed to allocate space for hermv workspace', 8)
        return None
    return w

def gsl_eigen_genhermv_free(w):
    if not w is not None:
        return
    if w.hermv_workspace_p is not None:
        gsl_eigen_hermv_free(w.hermv_workspace_p)

def gsl_eigen_genhermv(A, B, eval, evec, w):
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
        s = gsl_linalg_complex_cholesky_decomp(B)
        if s != 0:
            return s
        gsl_eigen_genherm_standardize(A, B)
        s = gsl_eigen_hermv(A, eval, evec, w.hermv_workspace_p)
        if s != 0:
            return s
        gsl_blas_ztrsm(141, 122, 113, 131, gsl_complex_rect(1.0, 0.0), B, evec)
        genhermv_normalize_eigenvectors(evec)
        return 0

def genhermv_normalize_eigenvectors(evec):
    N = evec.size1
    for i in range(N):
        vi = gsl_matrix_complex_column(evec, i)
        scale = _fdiv(1.0, gsl_blas_dznrm2(vi.vector))
        gsl_blas_zdscal(scale, vi.vector)
from ..blas.blas import gsl_blas_dznrm2, gsl_blas_zdscal, gsl_blas_ztrsm
from ..complex.inline import gsl_complex_rect
from ..eigen.genherm import gsl_eigen_genherm_standardize
from ..eigen.hermv import gsl_eigen_hermv, gsl_eigen_hermv_alloc, gsl_eigen_hermv_free
from .._err import gsl_error
from ..linalg.choleskyc import gsl_linalg_complex_cholesky_decomp
from ..matrix.rowcol import gsl_matrix_complex_column
