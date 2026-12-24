"""Translated from multifit_nlinear/svd.c of the GNU Scientific Library 2.9.
Copyright (C) 2016 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _fdiv, _ps
from .._types import gsl_multifit_nlinear_solver, gsl_multifit_nlinear_trust_state

class svd_state_t(_Struct):
    __slots__ = ('n', 'p', 'U', 'V', 'S', 'workp', 'mu')

    def __init__(self, n=0, p=0, U=None, V=None, S=None, workp=None, mu=0.0):
        self.n = n
        self.p = p
        self.U = U
        self.V = V
        self.S = S
        self.workp = workp
        self.mu = mu

    def copy(self):
        return svd_state_t(self.n, self.p, self.U, self.V, self.S, self.workp, self.mu)

def svd_alloc(n, p):
    state = svd_state_t()
    if state is None:
        gsl_error('failed to allocate svd state', 8)
        return None
    state.U = gsl_matrix_alloc(n, p)
    if state.U is None:
        gsl_error('failed to allocate space for U', 8)
        return None
    state.V = gsl_matrix_alloc(p, p)
    if state.V is None:
        gsl_error('failed to allocate space for V', 8)
        return None
    state.S = gsl_vector_alloc(p)
    if state.S is None:
        gsl_error('failed to allocate space for S', 8)
        return None
    state.workp = gsl_vector_alloc(p)
    if state.workp is None:
        gsl_error('failed to allocate space for workp', 8)
        return None
    state.mu = 0.0
    state.n = n
    state.p = p
    return state

def svd_free(vstate):
    state = _ps(vstate, svd_state_t)
    if state.U is not None:
        gsl_matrix_free(state.U)
    if state.V is not None:
        gsl_matrix_free(state.V)
    if state.S is not None:
        gsl_vector_free(state.S)
    if state.workp is not None:
        gsl_vector_free(state.workp)

def svd_init(vtrust_state, vstate):
    trust_state = _ps(vtrust_state, gsl_multifit_nlinear_trust_state)
    state = _ps(vstate, svd_state_t)
    gsl_matrix_set_zero(state.U)
    for i in range(state.p):
        Ji = gsl_matrix_const_column(trust_state.J, i)
        ui = gsl_matrix_column(state.U, i)
        di = trust_state.diag.data[0][trust_state.diag.data[1] + i * trust_state.diag.stride]
        gsl_blas_daxpy(1.0 / di if di else _fdiv(1.0, di), Ji.vector, ui.vector)
    status = gsl_linalg_SV_decomp(state.U, state.V, state.S, state.workp)
    return status

def svd_presolve(mu, vtrust_state, vstate):
    state = _ps(vstate, svd_state_t)
    state.mu = mu
    return 0

def svd_solve(f, x, vtrust_state, vstate):
    status = 0
    trust_state = _ps(vtrust_state, gsl_multifit_nlinear_trust_state)
    state = _ps(vstate, svd_state_t)
    p = state.p
    tol = 2.220446049250313e-16
    s0 = state.S.data[0][state.S.data[1] + 0 * state.S.stride]
    gsl_blas_dgemv(112, -1.0, state.U, f, 0.0, state.workp)
    if state.mu == 0.0:
        for j in range(p):
            sj = state.S.data[0][state.S.data[1] + j * state.S.stride]
            ptr = gsl_vector_ptr(state.workp, j)
            if sj <= tol * s0:
                alpha = 0.0
            else:
                alpha = 1.0 / sj if sj else _fdiv(1.0, sj)
            ptr[0][ptr[1]] *= alpha
    else:
        for j in range(p):
            sj = state.S.data[0][state.S.data[1] + j * state.S.stride]
            ptr = gsl_vector_ptr(state.workp, j)
            ptr[0][ptr[1]] *= _fdiv(sj, sj * sj + state.mu)
    gsl_blas_dgemv(111, 1.0, state.V, state.workp, 0.0, x)
    gsl_vector_div(x, trust_state.diag)
    return status

def svd_rcond(rcond, vstate):
    status = 0
    state = _ps(vstate, svd_state_t)
    smax = state.S.data[0][state.S.data[1] + 0 * state.S.stride]
    smin = state.S.data[0][state.S.data[1] + (state.p - 1 & 18446744073709551615) * state.S.stride]
    rcond[0][rcond[1]] = smin / smax if smax else _fdiv(smin, smax)
    return status
svd_type = gsl_multifit_nlinear_solver('svd', svd_alloc, svd_init, svd_presolve, svd_solve, svd_rcond, svd_free)
gsl_multifit_nlinear_solver_svd = svd_type
from ..blas.blas import gsl_blas_daxpy, gsl_blas_dgemv
from .._err import gsl_error
from ..linalg.svd import gsl_linalg_SV_decomp
from ..matrix.init import gsl_matrix_alloc, gsl_matrix_free, gsl_matrix_set_zero
from ..matrix.rowcol import gsl_matrix_column, gsl_matrix_const_column
from ..vector.init import gsl_vector_alloc, gsl_vector_free
from ..vector.oper import gsl_vector_div
from ..vector.vector import gsl_vector_get, gsl_vector_ptr
