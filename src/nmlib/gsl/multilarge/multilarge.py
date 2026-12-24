"""Translated from multilarge/multilarge.c of the GNU Scientific Library 2.9.
Copyright (C) 2015 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv
from .._types import gsl_multilarge_linear_workspace

def gsl_multilarge_linear_alloc(T, p):
    w = gsl_multilarge_linear_workspace()
    if w is None:
        gsl_error('failed to allocate space for workspace', 8)
        return None
    w.type_ = T
    w.state = w.type_.alloc(p)
    if w.state is None:
        gsl_multilarge_linear_free(w)
        gsl_error('failed to allocate space for multilarge state', 8)
        return None
    w.p = p
    gsl_multilarge_linear_reset(w)
    return w

def gsl_multilarge_linear_free(w):
    if not w is not None:
        return
    if w.state is not None:
        w.type_.free(w.state)

def gsl_multilarge_linear_name(w):
    return w.type_.name

def gsl_multilarge_linear_reset(w):
    status = w.type_.reset(w.state)
    return status

def gsl_multilarge_linear_accumulate(X, y, w):
    status = w.type_.accumulate(X, y, w.state)
    return status

def gsl_multilarge_linear_solve(lambda_, c, rnorm, snorm, w):
    status = w.type_.solve(lambda_, c, rnorm, snorm, w.state)
    return status

def gsl_multilarge_linear_rcond(rcond, w):
    status = w.type_.rcond(rcond, w.state)
    return status

def gsl_multilarge_linear_lcurve(reg_param, rho, eta, w):
    len_ = reg_param.size
    if len_ != rho.size:
        gsl_error('reg_param and rho have different sizes', 19)
        return 19
    elif len_ != eta.size:
        gsl_error('reg_param and eta have different sizes', 19)
        return 19
    else:
        status = w.type_.lcurve(reg_param, rho, eta, w.state)
        return status

def gsl_multilarge_linear_wstdform1(L, X, w, y, Xs, ys, work):
    n = X.size1
    p = X.size2
    if L is not None and p != L.size:
        gsl_error('L vector does not match X', 19)
        return 19
    elif n != y.size:
        gsl_error('y vector does not match X', 19)
        return 19
    elif w is not None and n != w.size:
        gsl_error('weight vector does not match X', 19)
        return 19
    elif n != Xs.size1 or p != Xs.size2:
        gsl_error('Xs matrix dimensions do not match X', 19)
        return 19
    elif n != ys.size:
        gsl_error('ys vector must be length n', 19)
        return 19
    else:
        status = 0
        status = gsl_multifit_linear_applyW(X, w, y, Xs, ys)
        if status:
            return status
        if L is not None:
            for j in range(p):
                Xj = gsl_matrix_column(Xs, j)
                lj = L.data[0][L.data[1] + j * L.stride]
                if lj == 0.0:
                    gsl_error('L matrix is singular', 1)
                    return 1
                gsl_vector_scale(Xj.vector, 1.0 / lj if lj else _fdiv(1.0, lj))
        return status

def gsl_multilarge_linear_stdform1(L, X, y, Xs, ys, work):
    status = gsl_multilarge_linear_wstdform1(L, X, None, y, Xs, ys, work)
    return status

def gsl_multilarge_linear_L_decomp(L, tau):
    m = L.size1
    p = L.size2
    if m < p:
        gsl_error('m < p not yet supported', 19)
        return 19
    else:
        status = gsl_multifit_linear_L_decomp(L, tau)
        return status

def gsl_multilarge_linear_wstdform2(LQR, Ltau, X, w, y, Xs, ys, work):
    m = LQR.size1
    n = X.size1
    p = X.size2
    if p != work.p:
        gsl_error('X has wrong number of columns', 19)
        return 19
    elif p != LQR.size2:
        gsl_error('LQR and X matrices have different numbers of columns', 19)
        return 19
    elif n != y.size:
        gsl_error('y vector does not match X', 19)
        return 19
    elif w is not None and n != w.size:
        gsl_error('weights vector must be length n', 19)
        return 19
    elif m < p:
        gsl_error('m < p not yet supported', 19)
        return 19
    elif n != Xs.size1 or p != Xs.size2:
        gsl_error('Xs matrix must be n-by-p', 19)
        return 19
    elif n != ys.size:
        gsl_error('ys vector must have length n', 19)
        return 19
    else:
        R = gsl_matrix_const_submatrix(LQR, 0, 0, p, p)
        status = gsl_multifit_linear_applyW(X, w, y, Xs, ys)
        if status:
            return status
        for i in range(n):
            v = gsl_matrix_row(Xs, i)
            gsl_blas_dtrsv(121, 112, 131, R.matrix, v.vector)
        return 0

def gsl_multilarge_linear_stdform2(LQR, Ltau, X, y, Xs, ys, work):
    status = gsl_multilarge_linear_wstdform2(LQR, Ltau, X, None, y, Xs, ys, work)
    return status

def gsl_multilarge_linear_genform1(L, cs, c, work):
    if L.size != work.p:
        gsl_error('L vector does not match workspace', 19)
        return 19
    elif L.size != cs.size:
        gsl_error('cs vector does not match L', 19)
        return 19
    elif L.size != c.size:
        gsl_error('c vector does not match L', 19)
        return 19
    else:
        gsl_vector_memcpy(c, cs)
        gsl_vector_div(c, L)
        return 0

def gsl_multilarge_linear_genform2(LQR, Ltau, cs, c, work):
    m = LQR.size1
    p = LQR.size2
    if p != c.size:
        gsl_error('c vector does not match LQR', 19)
        return 19
    elif m < p:
        gsl_error('m < p not yet supported', 19)
        return 19
    elif p != cs.size:
        gsl_error('cs vector size does not match c', 19)
        return 19
    else:
        R = gsl_matrix_const_submatrix(LQR, 0, 0, p, p)
        gsl_vector_memcpy(c, cs)
        s = gsl_blas_dtrsv(121, 111, 131, R.matrix, c)
        return s

def gsl_multilarge_linear_matrix_ptr(work):
    return work.type_.matrix_ptr(work.state)

def gsl_multilarge_linear_rhs_ptr(work):
    return work.type_.rhs_ptr(work.state)
from ..blas.blas import gsl_blas_dtrsv
from .._err import gsl_error
from ..matrix.rowcol import gsl_matrix_column, gsl_matrix_row
from ..matrix.submatrix import gsl_matrix_const_submatrix
from ..multifit.multireg import gsl_multifit_linear_L_decomp, gsl_multifit_linear_applyW
from ..vector.oper import gsl_vector_div, gsl_vector_scale
from ..vector.vector import gsl_vector_get
from ..vector.copy import gsl_vector_memcpy
