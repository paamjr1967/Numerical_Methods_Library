"""Translated from multifit_nlinear/lm.c of the GNU Scientific Library 2.9.
Copyright (C) 2014, 2015, 2016 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _fdiv, _ps, _sqrt
from .._types import gsl_multifit_nlinear_parameters, gsl_multifit_nlinear_trs, gsl_multifit_nlinear_trust_state

class lm_state_t(_Struct):
    __slots__ = ('n', 'p', 'fvv', 'vel', 'acc', 'workp', 'workn', 'accel', 'params')

    def __init__(self, n=0, p=0, fvv=None, vel=None, acc=None, workp=None, workn=None, accel=0, params=None):
        self.n = n
        self.p = p
        self.fvv = fvv
        self.vel = vel
        self.acc = acc
        self.workp = workp
        self.workn = workn
        self.accel = accel
        self.params = gsl_multifit_nlinear_parameters() if params is None else params

    def copy(self):
        return lm_state_t(self.n, self.p, self.fvv, self.vel, self.acc, self.workp, self.workn, self.accel, self.params.copy())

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

def lm_alloc(accel, params, n, p):
    mparams = _ps(params, gsl_multifit_nlinear_parameters)
    state = lm_state_t()
    if state is None:
        gsl_error('failed to allocate lm state', 8)
        return None
    state.workp = gsl_vector_alloc(p)
    if state.workp is None:
        gsl_error('failed to allocate space for workp', 8)
        return None
    state.workn = gsl_vector_alloc(n)
    if state.workn is None:
        gsl_error('failed to allocate space for workn', 8)
        return None
    state.fvv = gsl_vector_alloc(n)
    if state.fvv is None:
        gsl_error('failed to allocate space for fvv', 8)
        return None
    state.vel = gsl_vector_alloc(p)
    if state.vel is None:
        gsl_error('failed to allocate space for vel', 8)
        return None
    state.acc = gsl_vector_alloc(p)
    if state.acc is None:
        gsl_error('failed to allocate space for acc', 8)
        return None
    state.n = n
    state.p = p
    state.params._set(mparams)
    state.accel = accel
    return state

def lm_alloc_noaccel(params, n, p):
    return lm_alloc(0, params, n, p)

def lm_alloc_accel(params, n, p):
    return lm_alloc(1, params, n, p)

def lm_free(vstate):
    state = _ps(vstate, lm_state_t)
    if state.workp is not None:
        gsl_vector_free(state.workp)
    if state.workn is not None:
        gsl_vector_free(state.workn)
    if state.fvv is not None:
        gsl_vector_free(state.fvv)
    if state.vel is not None:
        gsl_vector_free(state.vel)
    if state.acc is not None:
        gsl_vector_free(state.acc)

def lm_init(vtrust_state, vstate):
    trust_state = _ps(vtrust_state, gsl_multifit_nlinear_trust_state)
    state = _ps(vstate, lm_state_t)
    gsl_vector_set_zero(state.vel)
    gsl_vector_set_zero(state.acc)
    trust_state.avratio[0][trust_state.avratio[1]] = 0.0
    return 0

def lm_preloop(vtrust_state, vstate):
    trust_state = _ps(vtrust_state, gsl_multifit_nlinear_trust_state)
    params = trust_state.params
    status = params.solver.init(trust_state, trust_state.solver_state)
    if status:
        return status
    return 0

def lm_step(vtrust_state, delta, dx, vstate):
    trust_state = _ps(vtrust_state, gsl_multifit_nlinear_trust_state)
    state = _ps(vstate, lm_state_t)
    params = trust_state.params
    mu = trust_state.mu[0][trust_state.mu[1]]
    status = params.solver.presolve(mu, trust_state, trust_state.solver_state)
    if status:
        return status
    status = params.solver.solve(trust_state.f, state.vel, trust_state, trust_state.solver_state)
    if status:
        return status
    if state.accel:
        status = gsl_multifit_nlinear_eval_fvv(params.h_fvv, trust_state.x, state.vel, trust_state.f, trust_state.J, trust_state.sqrt_wts, trust_state.fdf, state.fvv, state.workp)
        if status:
            return status
        status = params.solver.solve(state.fvv, state.acc, trust_state, trust_state.solver_state)
        if status:
            return status
        anorm = gsl_blas_dnrm2(state.acc)
        vnorm = gsl_blas_dnrm2(state.vel)
        trust_state.avratio[0][trust_state.avratio[1]] = anorm / vnorm if vnorm else _fdiv(anorm, vnorm)
    scaled_addition(1.0, state.vel, 0.5, state.acc, dx)
    return 0

def lm_preduction(vtrust_state, dx, pred, vstate):
    trust_state = _ps(vtrust_state, gsl_multifit_nlinear_trust_state)
    state = _ps(vstate, lm_state_t)
    diag = trust_state.diag
    p = state.vel
    norm_Dp = scaled_enorm(diag, p)
    normf = gsl_blas_dnrm2(trust_state.f)
    mu = trust_state.mu[0][trust_state.mu[1]]
    gsl_blas_dgemv(111, 1.0, trust_state.J, p, 0.0, state.workn)
    norm_Jp = gsl_blas_dnrm2(state.workn)
    u = norm_Jp / normf if normf else _fdiv(norm_Jp, normf)
    v = norm_Dp / normf if normf else _fdiv(norm_Dp, normf)
    pred[0][pred[1]] = u * u + 2.0 * mu * v * v
    return 0
lm_type = gsl_multifit_nlinear_trs('levenberg-marquardt', lm_alloc_noaccel, lm_init, lm_preloop, lm_step, lm_preduction, lm_free)
gsl_multifit_nlinear_trs_lm = lm_type
lmaccel_type = gsl_multifit_nlinear_trs('levenberg-marquardt+accel', lm_alloc_accel, lm_init, lm_preloop, lm_step, lm_preduction, lm_free)
gsl_multifit_nlinear_trs_lmaccel = lmaccel_type
from ..blas.blas import gsl_blas_dgemv, gsl_blas_dnrm2
from .._err import gsl_error
from ..multifit_nlinear.fdf import gsl_multifit_nlinear_eval_fvv
from ..vector.init import gsl_vector_alloc, gsl_vector_free, gsl_vector_set_zero
from ..vector.vector import gsl_vector_get, gsl_vector_set
