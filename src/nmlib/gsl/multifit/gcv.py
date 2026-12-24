"""Translated from multifit/gcv.c of the GNU Scientific Library 2.9.
Copyright (C) 2016 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _fdiv, _ps
from .._types import gsl_function_struct

class gcv_params(_Struct):
    __slots__ = ('S', 'UTy', 'delta0', 'np', 'workp')

    def __init__(self, S=None, UTy=None, delta0=0.0, np=0, workp=None):
        self.S = S
        self.UTy = UTy
        self.delta0 = delta0
        self.np = np
        self.workp = workp

    def copy(self):
        return gcv_params(self.S, self.UTy, self.delta0, self.np, self.workp)

def gsl_multifit_linear_gcv_init(y, reg_param, UTy, delta0, work):
    n = y.size
    if n != work.n:
        gsl_error('y vector does not match workspace', 19)
        return 19
    elif UTy.size != work.p:
        gsl_error('UTy vector does not match workspace', 19)
        return 19
    else:
        p = work.p
        U = gsl_matrix_submatrix(work.A, 0, 0, n, p)
        S = gsl_vector_subvector(work.S, 0, p)
        smax = S.vector.data[0][S.vector.data[1] + 0 * S.vector.stride]
        smin = S.vector.data[0][S.vector.data[1] + (p - 1 & 18446744073709551615) * S.vector.stride]
        normy = gsl_blas_dnrm2(y)
        gsl_blas_dgemv(112, 1.0, U.matrix, y, 0.0, UTy)
        normUTy = gsl_blas_dnrm2(UTy)
        dr = (normy + normUTy) * (normy - normUTy)
        gsl_multifit_linear_lreg(smin, smax, reg_param)
        if n > p and dr > 0.0:
            delta0[0][delta0[1]] = dr
        else:
            delta0[0][delta0[1]] = 0.0
        return 0

def gsl_multifit_linear_gcv_curve(reg_param, UTy, delta0, G, work):
    n = work.n
    p = work.p
    N = reg_param.size
    if UTy.size != p:
        gsl_error('UTy vector does not match workspace', 19)
        return 19
    elif G.size != N:
        gsl_error('size of reg_param and G vectors do not match', 19)
        return 19
    else:
        S = gsl_vector_subvector(work.S, 0, p)
        workp = gsl_matrix_subcolumn(work.QSI, 0, 0, p)
        params = gcv_params()
        params.S = S.vector
        params.UTy = UTy
        params.delta0 = delta0
        params.np = n - p & 18446744073709551615
        params.workp = workp.vector
        for i in range(N):
            lambdai = reg_param.data[0][reg_param.data[1] + i * reg_param.stride]
            Gi = gcv_func(lambdai, params)
            gsl_vector_set(G, i, Gi)
        return 0

def gsl_multifit_linear_gcv_min(reg_param, UTy, G, delta0, lambda_, work):
    n = work.n
    p = work.p
    npts = reg_param.size
    if UTy.size != p:
        gsl_error('UTy vector does not match workspace', 19)
        return 19
    elif G.size != npts:
        gsl_error('size of reg_param and G vectors do not match', 19)
        return 19
    else:
        max_iter = 500
        tol = 0.0001
        S = gsl_vector_subvector(work.S, 0, p)
        workp = gsl_matrix_subcolumn(work.QSI, 0, 0, p)
        params = gcv_params()
        idxG = gsl_vector_min_index(G)
        a = reg_param.data[0][reg_param.data[1] + (idxG - 1 if idxG - 1 > 0 else 0) * reg_param.stride]
        b = reg_param.data[0][reg_param.data[1] + (idxG + 1 if idxG + 1 < npts - 1 else npts - 1) * reg_param.stride]
        m = reg_param.data[0][reg_param.data[1] + idxG * reg_param.stride]
        iter = 0
        F = gsl_function_struct()
        if idxG == 0 or idxG == npts - 1:
            lambda_[0][lambda_[1]] = m
            return 0
        min_workspace_p = gsl_min_fminimizer_alloc(gsl_min_fminimizer_brent)
        params.S = S.vector
        params.UTy = UTy
        params.delta0 = delta0
        params.np = n - p & 18446744073709551615
        params.workp = workp.vector
        F.function = gcv_func
        F.params = params
        gsl_min_fminimizer_set(min_workspace_p, F, m, a, b)
        while True:
            iter += 1
            status = gsl_min_fminimizer_iterate(min_workspace_p)
            a = gsl_min_fminimizer_x_lower(min_workspace_p)
            b = gsl_min_fminimizer_x_upper(min_workspace_p)
            status = gsl_min_test_interval(a, b, 0.0, tol)
            if not (status == -2 and iter < max_iter):
                break
        if status == 0:
            lambda_[0][lambda_[1]] = gsl_min_fminimizer_minimum(min_workspace_p)
        else:
            status = 11
        gsl_min_fminimizer_free(min_workspace_p)
        return status

def gsl_multifit_linear_gcv_calc(lambda_, UTy, delta0, work):
    n = work.n
    p = work.p
    if UTy.size != p:
        gsl_error('UTy vector does not match workspace', 19)
        return 0.0
    else:
        S = gsl_vector_subvector(work.S, 0, p)
        workp = gsl_matrix_subcolumn(work.QSI, 0, 0, p)
        params = gcv_params()
        params.S = S.vector
        params.UTy = UTy
        params.delta0 = delta0
        params.np = n - p & 18446744073709551615
        params.workp = workp.vector
        G = gcv_func(lambda_, params)
        return G

def gsl_multifit_linear_gcv(y, reg_param, G, lambda_, G_lambda, work):
    n = y.size
    N = G.size
    if n != work.n:
        gsl_error('y vector does not match workspace', 19)
        return 19
    elif reg_param.size != N:
        gsl_error('size of reg_param and G vectors do not match', 19)
        return 19
    else:
        p = work.p
        UTy = gsl_vector_subvector(work.xt, 0, p)
        delta0 = [0.0]
        status = gsl_multifit_linear_gcv_init(y, reg_param, UTy.vector, (delta0, 0), work)
        if status:
            return status
        status = gsl_multifit_linear_gcv_curve(reg_param, UTy.vector, delta0[0], G, work)
        if status:
            return status
        status = gsl_multifit_linear_gcv_min(reg_param, UTy.vector, G, delta0[0], lambda_, work)
        if status:
            return status
        G_lambda[0][G_lambda[1]] = gsl_multifit_linear_gcv_calc(lambda_[0][lambda_[1]], UTy.vector, delta0[0], work)
        return 0

def gcv_func(lambda_, params):
    par = _ps(params, gcv_params)
    S = par.S
    UTy = par.UTy
    delta0 = par.delta0
    np = par.np
    workp = par.workp
    p = S.size
    lambda_sq = lambda_ * lambda_
    sumf = 0.0
    for i in range(p):
        si = S.data[0][S.data[1] + i * S.stride]
        fi = _fdiv(lambda_sq, si * si + lambda_sq)
        gsl_vector_set(workp, i, fi)
        sumf += fi
    d = float(np) + sumf
    gsl_vector_mul(workp, UTy)
    norm = gsl_blas_dnrm2(workp)
    G = _fdiv(norm * norm + delta0, d * d)
    return G
from ..blas.blas import gsl_blas_dgemv, gsl_blas_dnrm2
from .._err import gsl_error
from ..matrix.rowcol import gsl_matrix_subcolumn
from ..matrix.submatrix import gsl_matrix_submatrix
from ..min.fsolver import gsl_min_fminimizer_alloc, gsl_min_fminimizer_free, gsl_min_fminimizer_iterate, gsl_min_fminimizer_minimum, gsl_min_fminimizer_set, gsl_min_fminimizer_x_lower, gsl_min_fminimizer_x_upper
from ..min.brent import gsl_min_fminimizer_brent
from ..min.convergence import gsl_min_test_interval
from ..multifit.multireg import gsl_multifit_linear_lreg
from ..vector.vector import gsl_vector_get, gsl_vector_set
from ..vector.minmax import gsl_vector_min_index
from ..vector.oper import gsl_vector_mul
from ..vector.subvector import gsl_vector_subvector
