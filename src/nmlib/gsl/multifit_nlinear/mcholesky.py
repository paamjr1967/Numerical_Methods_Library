"""Translated from multifit_nlinear/mcholesky.c of the GNU Scientific Library 2.9.
Copyright (C) 2015, 2016 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _fdiv, _ps, _sqrt
from .._types import gsl_multifit_nlinear_solver, gsl_multifit_nlinear_trust_state

class mcholesky_state_t(_Struct):
    __slots__ = ('JTJ', 'work_JTJ', 'rhs', 'perm', 'work3p', 'mu')

    def __init__(self, JTJ=None, work_JTJ=None, rhs=None, perm=None, work3p=None, mu=0.0):
        self.JTJ = JTJ
        self.work_JTJ = work_JTJ
        self.rhs = rhs
        self.perm = perm
        self.work3p = work3p
        self.mu = mu

    def copy(self):
        return mcholesky_state_t(self.JTJ, self.work_JTJ, self.rhs, self.perm, self.work3p, self.mu)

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

def quadratic_preduction(f, J, dx, work):
    n = f.size
    normf = gsl_blas_dnrm2(f)
    gsl_blas_dgemv(111, 1.0 / normf if normf else _fdiv(1.0, normf), J, dx, 0.0, work)
    norm_beta = gsl_blas_dnrm2(work)
    pred_reduction = -norm_beta * norm_beta
    for i in range(n):
        fi = f.data[0][f.data[1] + i * f.stride]
        betai = work.data[0][work.data[1] + i * work.stride]
        pred_reduction -= 2.0 * (fi / normf if normf else _fdiv(fi, normf)) * betai
    return pred_reduction

def mcholesky_alloc(n, p):
    state = mcholesky_state_t()
    if state is None:
        gsl_error('failed to allocate mcholesky state', 8)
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

def mcholesky_init(vtrust_state, vstate):
    trust_state = _ps(vtrust_state, gsl_multifit_nlinear_trust_state)
    state = _ps(vstate, mcholesky_state_t)
    gsl_blas_dsyrk(122, 112, 1.0, trust_state.J, 0.0, state.JTJ)
    return 0

def mcholesky_presolve(mu, vtrust_state, vstate):
    trust_state = _ps(vtrust_state, gsl_multifit_nlinear_trust_state)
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

def mcholesky_solve(f, x, vtrust_state, vstate):
    trust_state = _ps(vtrust_state, gsl_multifit_nlinear_trust_state)
    state = _ps(vstate, mcholesky_state_t)
    gsl_blas_dgemv(112, -1.0, trust_state.J, f, 0.0, state.rhs)
    status = mcholesky_solve_rhs(state.rhs, x, state)
    if status:
        return status
    return 0

def mcholesky_rcond(rcond, vstate):
    state = _ps(vstate, mcholesky_state_t)
    rcond_JTJ = [0.0]
    if state.mu != 0.0:
        gsl_matrix_tricpy(122, 131, state.work_JTJ, state.JTJ)
        status = gsl_linalg_mcholesky_decomp(state.work_JTJ, state.perm, None)
        if status:
            return status
    status = gsl_linalg_mcholesky_rcond(state.work_JTJ, state.perm, (rcond_JTJ, 0), state.work3p)
    if status == 0:
        rcond[0][rcond[1]] = _sqrt(rcond_JTJ[0])
    return status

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
mcholesky_type = gsl_multifit_nlinear_solver('mcholesky', mcholesky_alloc, mcholesky_init, mcholesky_presolve, mcholesky_solve, mcholesky_rcond, mcholesky_free)
gsl_multifit_nlinear_solver_mcholesky = mcholesky_type
from ..blas.blas import gsl_blas_dgemv, gsl_blas_dnrm2, gsl_blas_dsyrk
from .._err import gsl_error
from ..linalg.mcholesky import gsl_linalg_mcholesky_decomp, gsl_linalg_mcholesky_rcond, gsl_linalg_mcholesky_solve
from ..matrix.init import gsl_matrix_alloc, gsl_matrix_free
from ..matrix.matrix import gsl_matrix_ptr
from ..matrix.copy import gsl_matrix_tricpy
from ..permutation.init import gsl_permutation_alloc, gsl_permutation_free
from ..vector.init import gsl_vector_alloc, gsl_vector_free
from ..vector.vector import gsl_vector_get, gsl_vector_set
