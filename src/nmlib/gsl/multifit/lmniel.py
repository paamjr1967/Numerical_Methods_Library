"""Translated from multifit/lmniel.c of the GNU Scientific Library 2.9.
Copyright (C) 2014 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _fdiv, _ps
from .._types import gsl_multifit_fdfsolver_type

class lmniel_state_t(_Struct):
    __slots__ = ('A', 'A_copy', 'J', 'diag', 'rhs', 'x_trial', 'f_trial', 'work', 'nu', 'mu', 'tau')

    def __init__(self, A=None, A_copy=None, J=None, diag=None, rhs=None, x_trial=None, f_trial=None, work=None, nu=0, mu=0.0, tau=0.0):
        self.A = A
        self.A_copy = A_copy
        self.J = J
        self.diag = diag
        self.rhs = rhs
        self.x_trial = x_trial
        self.f_trial = f_trial
        self.work = work
        self.nu = nu
        self.mu = mu
        self.tau = tau

    def copy(self):
        return lmniel_state_t(self.A, self.A_copy, self.J, self.diag, self.rhs, self.x_trial, self.f_trial, self.work, self.nu, self.mu, self.tau)

def lmniel_calc_dx(mu, A, rhs, dx, state):
    A_copy = state.A_copy
    diag = gsl_matrix_diagonal(A_copy)
    gsl_matrix_memcpy(A_copy, A)
    gsl_vector_add_constant(diag.vector, mu)
    status = gsl_linalg_QR_decomp(A_copy, state.work)
    if status:
        return status
    status = gsl_linalg_QR_solve(A_copy, state.work, rhs, dx)
    if status:
        return status
    return 0

def lmniel_trial_step(x, dx, x_trial):
    N = x.size
    for i in range(N):
        dxi = dx.data[0][dx.data[1] + i * dx.stride]
        xi = x.data[0][x.data[1] + i * x.stride]
        gsl_vector_set(x_trial, i, xi + dxi)

def lmniel_calc_dF(f, f_new):
    N = f.size
    dF = 0.0
    for i in range(N):
        fi = f.data[0][f.data[1] + i * f.stride]
        fnewi = f_new.data[0][f_new.data[1] + i * f_new.stride]
        dF += (fi - fnewi) * (fi + fnewi)
    dF *= 0.5
    return dF

def lmniel_calc_dL(mu, diag, dx, mg):
    p = dx.size
    dL = 0.0
    for i in range(p):
        dxi = dx.data[0][dx.data[1] + i * dx.stride]
        di = diag.data[0][diag.data[1] + i * diag.stride]
        mgi = mg.data[0][mg.data[1] + i * mg.stride]
        dL += dxi * (mu * di * di * dxi + mgi)
    dL *= 0.5
    return dL

def lmniel_alloc(vstate, n, p):
    state = _ps(vstate, lmniel_state_t)
    state.A = gsl_matrix_alloc(p, p)
    if state.A is None:
        gsl_error('failed to allocate space for A', 8)
        return 8
    state.J = gsl_matrix_alloc(n, p)
    if state.J is None:
        gsl_error('failed to allocate space for J', 8)
        return 8
    state.diag = gsl_vector_alloc(p)
    if state.diag is None:
        gsl_error('failed to allocate space for diag', 8)
        return 8
    state.rhs = gsl_vector_alloc(p)
    if state.rhs is None:
        gsl_error('failed to allocate space for rhs', 8)
        return 8
    state.work = gsl_vector_alloc(p)
    if state.work is None:
        gsl_error('failed to allocate space for work', 8)
        return 8
    state.A_copy = gsl_matrix_alloc(p, p)
    if state.A_copy is None:
        gsl_error('failed to allocate space for A_copy', 8)
        return 8
    state.x_trial = gsl_vector_alloc(p)
    if state.x_trial is None:
        gsl_error('failed to allocate space for x_trial', 8)
        return 8
    state.f_trial = gsl_vector_alloc(n)
    if state.f_trial is None:
        gsl_error('failed to allocate space for f_trial', 8)
        return 8
    state.tau = 0.001
    return 0

def lmniel_free(vstate):
    state = _ps(vstate, lmniel_state_t)
    if state.A is not None:
        gsl_matrix_free(state.A)
    if state.J is not None:
        gsl_matrix_free(state.J)
    if state.diag is not None:
        gsl_vector_free(state.diag)
    if state.rhs is not None:
        gsl_vector_free(state.rhs)
    if state.work is not None:
        gsl_vector_free(state.work)
    if state.A_copy is not None:
        gsl_matrix_free(state.A_copy)
    if state.x_trial is not None:
        gsl_vector_free(state.x_trial)
    if state.f_trial is not None:
        gsl_vector_free(state.f_trial)

def lmniel_set(vstate, swts, fdf, x, f, dx):
    state = _ps(vstate, lmniel_state_t)
    p = x.size
    fdf.nevalf = 0
    fdf.nevaldf = 0
    status = gsl_multifit_eval_wf(fdf, x, swts, f)
    if status:
        return status
    if fdf.df is not None:
        status = gsl_multifit_eval_wdf(fdf, x, swts, state.J)
    else:
        status = gsl_multifit_fdfsolver_dif_df(x, swts, fdf, f, state.J)
    if status:
        return status
    gsl_blas_dgemv(112, -1.0, state.J, f, 0.0, state.rhs)
    gsl_vector_set_all(state.diag, 1.0)
    state.nu = 2
    state.mu = -1.0
    for i in range(p):
        c = gsl_matrix_column(state.J, i)
        result = [0.0]
        gsl_blas_ddot(c.vector, c.vector, (result, 0))
        state.mu = state.mu if state.mu > result[0] else result[0]
    state.mu *= state.tau
    return 0

def lmniel_iterate(vstate, swts, fdf, x, f, dx):
    state = _ps(vstate, lmniel_state_t)
    J = state.J
    A = state.A
    rhs = state.rhs
    x_trial = state.x_trial
    f_trial = state.f_trial
    diag = state.diag
    foundstep = 0
    status = gsl_blas_dsyrk(122, 112, 1.0, J, 0.0, A)
    if status:
        return status
    gsl_matrix_transpose_tricpy(122, 132, A, A)
    while not foundstep:
        status = lmniel_calc_dx(state.mu, A, rhs, dx, state)
        if status:
            return status
        lmniel_trial_step(x, dx, x_trial)
        status = gsl_multifit_eval_wf(fdf, x_trial, swts, f_trial)
        if status:
            return status
        dF = lmniel_calc_dF(f, f_trial)
        dL = lmniel_calc_dL(state.mu, diag, dx, rhs)
        if dL > 0.0 and dF >= 0.0:
            tmp = 2.0 * (dF / dL if dL else _fdiv(dF, dL)) - 1.0
            tmp = 1.0 - tmp * tmp * tmp
            state.mu *= 0.333333333333333 if 0.333333333333333 > tmp else tmp
            state.nu = 2
            if fdf.df is not None:
                status = gsl_multifit_eval_wdf(fdf, x_trial, swts, J)
            else:
                status = gsl_multifit_fdfsolver_dif_df(x_trial, swts, fdf, f_trial, J)
            if status:
                return status
            gsl_vector_memcpy(x, x_trial)
            gsl_vector_memcpy(f, f_trial)
            gsl_blas_dgemv(112, -1.0, J, f, 0.0, rhs)
            foundstep = 1
        else:
            state.mu *= float(state.nu)
            nu2 = state.nu << 1
            if nu2 <= state.nu:
                d = gsl_matrix_diagonal(A)
                state.nu = 2
                state.mu = state.tau * gsl_vector_max(d.vector)
                break
            state.nu = nu2
    return 0

def lmniel_gradient(vstate, g):
    state = _ps(vstate, lmniel_state_t)
    gsl_vector_memcpy(g, state.rhs)
    gsl_vector_scale(g, -1.0)
    return 0

def lmniel_jac(vstate, J):
    state = _ps(vstate, lmniel_state_t)
    s = gsl_matrix_memcpy(J, state.J)
    return s
lmniel_type = gsl_multifit_fdfsolver_type('lmniel', 88, lmniel_alloc, lmniel_set, lmniel_iterate, lmniel_gradient, lmniel_jac, lmniel_free)
gsl_multifit_fdfsolver_lmniel = lmniel_type
from ..blas.blas import gsl_blas_ddot, gsl_blas_dgemv, gsl_blas_dsyrk
from .._err import gsl_error
from ..linalg.qr import gsl_linalg_QR_decomp, gsl_linalg_QR_solve
from ..matrix.init import gsl_matrix_alloc, gsl_matrix_free
from ..matrix.rowcol import gsl_matrix_column, gsl_matrix_diagonal
from ..matrix.copy import gsl_matrix_memcpy
from ..matrix.swap import gsl_matrix_transpose_tricpy
from ..multifit.fdfsolver import gsl_multifit_eval_wdf, gsl_multifit_eval_wf
from ..multifit.fdjac import gsl_multifit_fdfsolver_dif_df
from ..vector.oper import gsl_vector_add_constant, gsl_vector_scale
from ..vector.init import gsl_vector_alloc, gsl_vector_free, gsl_vector_set_all
from ..vector.vector import gsl_vector_get, gsl_vector_set
from ..vector.minmax import gsl_vector_max
from ..vector.copy import gsl_vector_memcpy
