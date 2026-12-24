"""Translated from multilarge/normal.c of the GNU Scientific Library 2.9.
Copyright (C) 2015, 2016 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _Field, _Struct, _ps, _sqrt
from .._types import gsl_multilarge_linear_type

class normal_state_t(_Struct):
    __slots__ = ('p', 'ATA', 'ATb', 'normb', 'work_ATA', 'workp', 'work3p', 'D', 'c', 'eigen', 'eval_min', 'eval_max', 'eigen_p')

    def __init__(self, p=0, ATA=None, ATb=None, normb=0.0, work_ATA=None, workp=None, work3p=None, D=None, c=None, eigen=0, eval_min=0.0, eval_max=0.0, eigen_p=None):
        self.p = p
        self.ATA = ATA
        self.ATb = ATb
        self.normb = normb
        self.work_ATA = work_ATA
        self.workp = workp
        self.work3p = work3p
        self.D = D
        self.c = c
        self.eigen = eigen
        self.eval_min = eval_min
        self.eval_max = eval_max
        self.eigen_p = eigen_p

    def copy(self):
        return normal_state_t(self.p, self.ATA, self.ATb, self.normb, self.work_ATA, self.workp, self.work3p, self.D, self.c, self.eigen, self.eval_min, self.eval_max, self.eigen_p)

def normal_alloc(p):
    if p == 0:
        gsl_error('p must be a positive integer', 4)
        return None
    state = normal_state_t()
    if not state is not None:
        gsl_error('failed to allocate normal state', 8)
        return None
    state.p = p
    state.ATA = gsl_matrix_alloc(p, p)
    if state.ATA is None:
        normal_free(state)
        gsl_error('failed to allocate ATA matrix', 8)
        return None
    state.work_ATA = gsl_matrix_alloc(p, p)
    if state.work_ATA is None:
        normal_free(state)
        gsl_error('failed to allocate temporary ATA matrix', 8)
        return None
    state.ATb = gsl_vector_alloc(p)
    if state.ATb is None:
        normal_free(state)
        gsl_error('failed to allocate ATb vector', 8)
        return None
    state.D = gsl_vector_alloc(p)
    if state.D is None:
        normal_free(state)
        gsl_error('failed to allocate D vector', 8)
        return None
    state.workp = gsl_vector_alloc(p)
    if state.workp is None:
        normal_free(state)
        gsl_error('failed to allocate temporary ATb vector', 8)
        return None
    state.work3p = gsl_vector_alloc(3 * p)
    if state.work3p is None:
        normal_free(state)
        gsl_error('failed to allocate work3p', 8)
        return None
    state.c = gsl_vector_alloc(p)
    if state.c is None:
        normal_free(state)
        gsl_error('failed to allocate c vector', 8)
        return None
    state.eigen_p = gsl_eigen_symm_alloc(p)
    if state.eigen_p is None:
        normal_free(state)
        gsl_error('failed to allocate eigen workspace', 8)
        return None
    normal_reset(state)
    return state

def normal_free(vstate):
    state = _ps(vstate, normal_state_t)
    if state.ATA is not None:
        gsl_matrix_free(state.ATA)
    if state.work_ATA is not None:
        gsl_matrix_free(state.work_ATA)
    if state.ATb is not None:
        gsl_vector_free(state.ATb)
    if state.D is not None:
        gsl_vector_free(state.D)
    if state.workp is not None:
        gsl_vector_free(state.workp)
    if state.work3p is not None:
        gsl_vector_free(state.work3p)
    if state.c is not None:
        gsl_vector_free(state.c)
    if state.eigen_p is not None:
        gsl_eigen_symm_free(state.eigen_p)

def normal_reset(vstate):
    state = _ps(vstate, normal_state_t)
    gsl_matrix_set_zero(state.ATA)
    gsl_vector_set_zero(state.ATb)
    state.normb = 0.0
    state.eigen = 0
    state.eval_min = 0.0
    state.eval_max = 0.0
    return 0

def normal_accumulate(A, b, vstate):
    state = _ps(vstate, normal_state_t)
    n = A.size1
    if A.size2 != state.p:
        gsl_error('columns of A do not match workspace', 19)
        return 19
    elif n != b.size:
        gsl_error('A and b have different numbers of rows', 19)
        return 19
    else:
        s = gsl_blas_dsyrk(122, 112, 1.0, A, 1.0, state.ATA)
        if s:
            return s
        s = gsl_blas_dgemv(112, 1.0, A, b, 1.0, state.ATb)
        if s:
            return s
        state.normb = gsl_hypot(state.normb, gsl_blas_dnrm2(b))
        return 0

def normal_solve(lambda_, x, rnorm, snorm, vstate):
    state = _ps(vstate, normal_state_t)
    if x.size != state.p:
        gsl_error('solution vector does not match workspace', 19)
        return 19
    else:
        status = normal_solve_system(lambda_, x, state)
        if status:
            gsl_error('failed to solve normal equations', status)
            return status
        normal_calc_norms(x, rnorm, snorm, state)
        return 0

def normal_rcond(rcond, vstate):
    state = _ps(vstate, normal_state_t)
    status = 0
    rcond_ATA = [0.0]
    status = gsl_linalg_cholesky_rcond(state.work_ATA, (rcond_ATA, 0), state.work3p)
    if status == 0:
        rcond[0][rcond[1]] = _sqrt(rcond_ATA[0])
    return status

def normal_lcurve(reg_param, rho, eta, vstate):
    state = _ps(vstate, normal_state_t)
    if state.eigen == 0:
        status = normal_eigen(state)
        if status:
            return status
    if state.eval_max < 0.0:
        gsl_error('matrix is not positive definite', 1)
        return 1
    smax = _sqrt(state.eval_max)
    if state.eval_min > 0.0:
        smin = _sqrt(state.eval_min)
    else:
        smin = 0.0
    gsl_multifit_linear_lreg(smin, smax, reg_param)
    for i in range(reg_param.size):
        lambda_ = reg_param.data[0][reg_param.data[1] + i * reg_param.stride]
        rnorm = [0.0]
        snorm = [0.0]
        status = normal_solve_system(lambda_, state.c, state)
        if status:
            return status
        normal_calc_norms(state.c, (rnorm, 0), (snorm, 0), state)
        gsl_vector_set(rho, i, rnorm[0])
        gsl_vector_set(eta, i, snorm[0])
    return 0

def normal_ATA(vstate):
    state = _ps(vstate, normal_state_t)
    return state.ATA

def normal_ATb(vstate):
    state = _ps(vstate, normal_state_t)
    return state.ATb

def normal_solve_system(lambda_, x, state):
    lambda_sq = lambda_ * lambda_
    d = gsl_matrix_diagonal(state.work_ATA)
    gsl_matrix_tricpy(122, 131, state.work_ATA, state.ATA)
    gsl_vector_add_constant(d.vector, lambda_sq)
    status = normal_solve_cholesky(state.work_ATA, state.ATb, x, state)
    if status:
        return status
    return status

def normal_solve_cholesky(ATA, ATb, x, state):
    status = gsl_linalg_cholesky_decomp2(ATA, state.D)
    if status:
        return status
    status = gsl_linalg_cholesky_solve2(ATA, state.D, ATb, x)
    if status:
        return status
    return 0

def normal_calc_norms(x, rnorm, snorm, state):
    r2 = [0.0]
    snorm[0][snorm[1]] = gsl_blas_dnrm2(x)
    gsl_vector_memcpy(state.workp, state.ATb)
    gsl_blas_dsymv(122, 1.0, state.ATA, x, -2.0, state.workp)
    gsl_blas_ddot(x, state.workp, (r2, 0))
    r2[0] += state.normb * state.normb
    rnorm[0][rnorm[1]] = _sqrt(r2[0])
    return 0

def normal_eigen(state):
    gsl_matrix_tricpy(122, 131, state.work_ATA, state.ATA)
    status = gsl_eigen_symm(state.work_ATA, state.workp, state.eigen_p)
    if status:
        return status
    gsl_vector_minmax(state.workp, (_Field(state, 'eval_min'), 0), (_Field(state, 'eval_max'), 0))
    state.eigen = 1
    return 0
normal_type = gsl_multilarge_linear_type('normal', normal_alloc, normal_reset, normal_accumulate, normal_solve, normal_rcond, normal_lcurve, normal_ATA, normal_ATb, normal_free)
gsl_multilarge_linear_normal = normal_type
from ..blas.blas import gsl_blas_ddot, gsl_blas_dgemv, gsl_blas_dnrm2, gsl_blas_dsymv, gsl_blas_dsyrk
from ..eigen.symm import gsl_eigen_symm, gsl_eigen_symm_alloc, gsl_eigen_symm_free
from .._err import gsl_error
from ..sys.hypot import gsl_hypot
from ..linalg.cholesky import gsl_linalg_cholesky_decomp2, gsl_linalg_cholesky_rcond, gsl_linalg_cholesky_solve2
from ..matrix.init import gsl_matrix_alloc, gsl_matrix_free, gsl_matrix_set_zero
from ..matrix.rowcol import gsl_matrix_diagonal
from ..matrix.copy import gsl_matrix_tricpy
from ..multifit.multireg import gsl_multifit_linear_lreg
from ..vector.oper import gsl_vector_add_constant
from ..vector.init import gsl_vector_alloc, gsl_vector_free, gsl_vector_set_zero
from ..vector.vector import gsl_vector_get, gsl_vector_set
from ..vector.copy import gsl_vector_memcpy
from ..vector.minmax import gsl_vector_minmax
