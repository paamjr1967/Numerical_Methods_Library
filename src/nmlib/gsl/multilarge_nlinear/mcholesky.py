"""Translated from multilarge_nlinear/mcholesky.c of the GNU Scientific Library 2.9.
Copyright (C) 2016, 2017, 2018, 2019 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _fdiv, _ps, _sqrt
from .._types import gsl_multilarge_nlinear_solver, gsl_multilarge_nlinear_trust_state

class mcholesky_state_t(_Struct):
    __slots__ = ('JTJ', 'work_JTJ', 'rhs', 'perm', 'work3p', 'workn', 'mu')

    def __init__(self, JTJ=None, work_JTJ=None, rhs=None, perm=None, work3p=None, workn=None, mu=0.0):
        self.JTJ = JTJ
        self.work_JTJ = work_JTJ
        self.rhs = rhs
        self.perm = perm
        self.work3p = work3p
        self.workn = workn
        self.mu = mu

    def copy(self):
        return mcholesky_state_t(self.JTJ, self.work_JTJ, self.rhs, self.perm, self.work3p, self.workn, self.mu)

def scaled_enorm(d, f):
    e2 = 0.0
    n = f.size
    for i in range(n):
        fi = f.data[0][f.data[1] + i * f.stride]
        di = d.data[0][d.data[1] + i * d.stride]
        u = di * fi
        e2 += u * u
    return _sqrt(e2)

def scaled_addition(alpha, x, beta, y, z):
    N = z.size
    for i in range(N):
        xi = x.data[0][x.data[1] + i * x.stride]
        yi = y.data[0][y.data[1] + i * y.stride]
        gsl_vector_set(z, i, alpha * xi + beta * yi)

def quadratic_preduction(trust_state, dx, work):
    f = trust_state.f
    params = trust_state.params
    normf = gsl_blas_dnrm2(f)
    gTdx = [0.0]
    fdf = trust_state.fdf
    u = [0.0]
    gsl_blas_ddot(trust_state.g, dx, (gTdx, 0))
    pred_reduction = _fdiv(-2.0 * gTdx[0], normf * normf)
    if params.solver is gsl_multilarge_nlinear_solver_cholesky or params.solver is gsl_multilarge_nlinear_solver_mcholesky:
        p = fdf.p
        workp = gsl_vector_subvector(work, 0, p)
        gsl_blas_dsymv(122, 1.0, trust_state.JTJ, dx, 0.0, workp.vector)
        gsl_blas_ddot(workp.vector, dx, (u, 0))
        pred_reduction -= _fdiv(u[0], normf * normf)
    else:
        x = trust_state.x
        swts = trust_state.sqrt_wts
        status = gsl_multilarge_nlinear_eval_df(111, x, f, dx, swts, params.h_df, params.fdtype, fdf, work, None, None)
        if status:
            gsl_error('error computing preduction', status)
            return 0.0
        u[0] = gsl_blas_dnrm2(work) / normf if normf else _fdiv(gsl_blas_dnrm2(work), normf)
        pred_reduction -= u[0] * u[0]
    return pred_reduction

def mcholesky_alloc(n, p):
    state = mcholesky_state_t()
    if state is None:
        gsl_error('failed to allocate cholesky state', 8)
        return None
    state.JTJ = gsl_matrix_alloc(p, p)
    if state.JTJ is None:
        gsl_error('failed to allocate space for JTJ', 8)
        return None
    state.work_JTJ = gsl_matrix_alloc(p, p)
    if state.work_JTJ is None:
        gsl_error('failed to allocate space for JTJ workspace', 8)
        return None
    state.rhs = gsl_vector_alloc(p)
    if state.rhs is None:
        gsl_error('failed to allocate space for rhs', 8)
        return None
    state.perm = gsl_permutation_alloc(p)
    if state.perm is None:
        gsl_error('failed to allocate space for perm', 8)
        return None
    state.work3p = gsl_vector_alloc(3 * p)
    if state.work3p is None:
        gsl_error('failed to allocate space for work3p', 8)
        return None
    state.workn = gsl_vector_alloc(n)
    if state.workn is None:
        gsl_error('failed to allocate space for workn', 8)
        return None
    state.mu = -1.0
    return state

def mcholesky_free(vstate):
    state = _ps(vstate, mcholesky_state_t)
    if state.JTJ is not None:
        gsl_matrix_free(state.JTJ)
    if state.work_JTJ is not None:
        gsl_matrix_free(state.work_JTJ)
    if state.rhs is not None:
        gsl_vector_free(state.rhs)
    if state.perm is not None:
        gsl_permutation_free(state.perm)
    if state.work3p is not None:
        gsl_vector_free(state.work3p)
    if state.workn is not None:
        gsl_vector_free(state.workn)

def mcholesky_init(vtrust_state, vstate):
    trust_state = _ps(vtrust_state, gsl_multilarge_nlinear_trust_state)
    state = _ps(vstate, mcholesky_state_t)
    gsl_matrix_tricpy(122, 131, state.JTJ, trust_state.JTJ)
    return 0

def mcholesky_presolve(mu, vtrust_state, vstate):
    trust_state = _ps(vtrust_state, gsl_multilarge_nlinear_trust_state)
    state = _ps(vstate, mcholesky_state_t)
    JTJ = state.work_JTJ
    diag = trust_state.diag
    gsl_matrix_tricpy(122, 131, JTJ, state.JTJ)
    status = mcholesky_regularize(mu, diag, JTJ, state)
    if status:
        return status
    status = gsl_linalg_mcholesky_decomp(JTJ, state.perm, None)
    if status:
        return status
    state.mu = mu
    return 0

def mcholesky_solve(g, x, vtrust_state, vstate):
    state = _ps(vstate, mcholesky_state_t)
    status = mcholesky_solve_rhs(g, x, state)
    if status:
        return status
    gsl_vector_scale(x, -1.0)
    return 0

def mcholesky_rcond(rcond, JTJ, vstate):
    state = _ps(vstate, mcholesky_state_t)
    rcond_JTJ = [0.0]
    gsl_matrix_tricpy(122, 131, state.work_JTJ, JTJ)
    status = gsl_linalg_mcholesky_decomp(state.work_JTJ, state.perm, None)
    if status:
        return status
    status = gsl_linalg_mcholesky_rcond(state.work_JTJ, state.perm, (rcond_JTJ, 0), state.work3p)
    if status == 0:
        rcond[0][rcond[1]] = _sqrt(rcond_JTJ[0])
    return status

def mcholesky_covar(JTJ, covar, vstate):
    state = _ps(vstate, mcholesky_state_t)
    gsl_matrix_tricpy(122, 131, state.work_JTJ, JTJ)
    status = gsl_linalg_mcholesky_decomp(state.work_JTJ, state.perm, None)
    if status:
        return status
    status = gsl_linalg_mcholesky_invert(state.work_JTJ, state.perm, covar)
    if status:
        return status
    return 0

def mcholesky_solve_rhs(b, x, state):
    JTJ = state.work_JTJ
    status = gsl_linalg_mcholesky_solve(JTJ, state.perm, b, x)
    if status:
        return status
    return 0

def mcholesky_regularize(mu, diag, A, state):
    if mu != 0.0:
        for i in range(diag.size):
            di = diag.data[0][diag.data[1] + i * diag.stride]
            Aii = gsl_matrix_ptr(A, i, i)
            Aii[0][Aii[1]] += mu * di * di
    return 0
mcholesky_type = gsl_multilarge_nlinear_solver('mcholesky', mcholesky_alloc, mcholesky_init, mcholesky_presolve, mcholesky_solve, mcholesky_rcond, mcholesky_covar, mcholesky_free)
gsl_multilarge_nlinear_solver_mcholesky = mcholesky_type
from ..blas.blas import gsl_blas_ddot, gsl_blas_dnrm2, gsl_blas_dsymv
from .._err import gsl_error
from ..linalg.mcholesky import gsl_linalg_mcholesky_decomp, gsl_linalg_mcholesky_invert, gsl_linalg_mcholesky_rcond, gsl_linalg_mcholesky_solve
from ..matrix.init import gsl_matrix_alloc, gsl_matrix_free
from ..matrix.matrix import gsl_matrix_ptr
from ..matrix.copy import gsl_matrix_tricpy
from ..multilarge_nlinear.fdf import gsl_multilarge_nlinear_eval_df
from ..multilarge_nlinear.cholesky import gsl_multilarge_nlinear_solver_cholesky
from ..permutation.init import gsl_permutation_alloc, gsl_permutation_free
from ..vector.init import gsl_vector_alloc, gsl_vector_free
from ..vector.vector import gsl_vector_get, gsl_vector_set
from ..vector.oper import gsl_vector_scale
from ..vector.subvector import gsl_vector_subvector
