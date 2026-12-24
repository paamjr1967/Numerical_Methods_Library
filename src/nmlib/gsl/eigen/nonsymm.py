"""Translated from eigen/nonsymm.c of the GNU Scientific Library 2.9.
Copyright (C) 2006 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._types import gsl_eigen_nonsymm_workspace

def gsl_eigen_nonsymm_alloc(n):
    if n == 0:
        gsl_error('matrix dimension must be positive integer', 4)
        return None
    w = gsl_eigen_nonsymm_workspace()
    if w is None:
        gsl_error('failed to allocate space for workspace', 8)
        return None
    w.size = n
    w.Z = None
    w.do_balance = 0
    w.diag = gsl_vector_alloc(n)
    if w.diag is None:
        gsl_eigen_nonsymm_free(w)
        gsl_error('failed to allocate space for balancing vector', 8)
        return None
    w.tau = gsl_vector_alloc(n)
    if w.tau is None:
        gsl_eigen_nonsymm_free(w)
        gsl_error('failed to allocate space for hessenberg coefficients', 8)
        return None
    w.francis_workspace_p = gsl_eigen_francis_alloc()
    if w.francis_workspace_p is None:
        gsl_eigen_nonsymm_free(w)
        gsl_error('failed to allocate space for francis workspace', 8)
        return None
    return w

def gsl_eigen_nonsymm_free(w):
    if not w is not None:
        return
    if w.tau is not None:
        gsl_vector_free(w.tau)
    if w.diag is not None:
        gsl_vector_free(w.diag)
    if w.francis_workspace_p is not None:
        gsl_eigen_francis_free(w.francis_workspace_p)

def gsl_eigen_nonsymm_params(compute_t, balance, w):
    gsl_eigen_francis_T(compute_t, w.francis_workspace_p)
    w.do_balance = balance

def gsl_eigen_nonsymm(A, eval, w):
    N = A.size1
    if N != A.size2:
        gsl_error('matrix must be square to compute eigenvalues', 20)
        return 20
    elif eval.size != N:
        gsl_error('eigenvalue vector must match matrix size', 19)
        return 19
    else:
        if w.do_balance:
            gsl_linalg_balance_matrix(A, w.diag)
        gsl_linalg_hessenberg_decomp(A, w.tau)
        if w.Z is not None:
            gsl_linalg_hessenberg_unpack(A, w.tau, w.Z)
            s = gsl_eigen_francis_Z(A, eval, w.Z, w.francis_workspace_p)
            if w.do_balance:
                gsl_linalg_balance_accum(w.Z, w.diag)
        else:
            s = gsl_eigen_francis(A, eval, w.francis_workspace_p)
        w.n_evals = w.francis_workspace_p.n_evals
        return s

def gsl_eigen_nonsymm_Z(A, eval, Z, w):
    if A.size1 != A.size2:
        gsl_error('matrix must be square to compute eigenvalues', 20)
        return 20
    elif eval.size != A.size1:
        gsl_error('eigenvalue vector must match matrix size', 19)
        return 19
    elif Z.size1 != Z.size2 or Z.size1 != A.size1:
        gsl_error('Z matrix has wrong dimensions', 19)
        return 19
    else:
        w.Z = Z
        s = gsl_eigen_nonsymm(A, eval, w)
        w.Z = None
        return s
from ..eigen.francis import gsl_eigen_francis, gsl_eigen_francis_T, gsl_eigen_francis_Z, gsl_eigen_francis_alloc, gsl_eigen_francis_free
from .._err import gsl_error
from ..linalg.balancemat import gsl_linalg_balance_accum, gsl_linalg_balance_matrix
from ..linalg.hessenberg import gsl_linalg_hessenberg_decomp, gsl_linalg_hessenberg_unpack
from ..vector.init import gsl_vector_alloc, gsl_vector_free
