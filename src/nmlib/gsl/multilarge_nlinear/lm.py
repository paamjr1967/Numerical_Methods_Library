"""Translated from multilarge_nlinear/lm.c of the GNU Scientific Library 2.9.
Copyright (C) 2014, 2015, 2016 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _fdiv, _ps, _sqrt
from .._types import gsl_multilarge_nlinear_parameters, gsl_multilarge_nlinear_trs, gsl_multilarge_nlinear_trust_state

class lm_state_t(_Struct):
    __slots__ = ('n', 'p', 'fvv', 'vel', 'acc', 'JTfvv', 'workp', 'workn', 'accel', 'params')

    def __init__(self, n=0, p=0, fvv=None, vel=None, acc=None, JTfvv=None, workp=None, workn=None, accel=0, params=None):
        self.n = n
        self.p = p
        self.fvv = fvv
        self.vel = vel
        self.acc = acc
        self.JTfvv = JTfvv
        self.workp = workp
        self.workn = workn
        self.accel = accel
        self.params = gsl_multilarge_nlinear_parameters() if params is None else params

    def copy(self):
        return lm_state_t(self.n, self.p, self.fvv, self.vel, self.acc, self.JTfvv, self.workp, self.workn, self.accel, self.params.copy())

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

def lm_alloc(accel, params, n, p):
    mparams = _ps(params, gsl_multilarge_nlinear_parameters)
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
    state.JTfvv = gsl_vector_alloc(p)
    if state.JTfvv is None:
        gsl_error('failed to allocate space for JTfvv', 8)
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
    if state.JTfvv is not None:
        gsl_vector_free(state.JTfvv)

def lm_init(vtrust_state, vstate):
    trust_state = _ps(vtrust_state, gsl_multilarge_nlinear_trust_state)
    state = _ps(vstate, lm_state_t)
    gsl_vector_set_zero(state.vel)
    gsl_vector_set_zero(state.acc)
    trust_state.avratio[0][trust_state.avratio[1]] = 0.0
    return 0

def lm_preloop(vtrust_state, vstate):
    trust_state = _ps(vtrust_state, gsl_multilarge_nlinear_trust_state)
    params = trust_state.params
    status = params.solver.init(trust_state, trust_state.solver_state)
    if status:
        return status
    return 0

def lm_step(vtrust_state, delta, dx, vstate):
    trust_state = _ps(vtrust_state, gsl_multilarge_nlinear_trust_state)
    state = _ps(vstate, lm_state_t)
    params = trust_state.params
    mu = trust_state.mu[0][trust_state.mu[1]]
    status = params.solver.presolve(mu, trust_state, trust_state.solver_state)
    if status:
        return status
    status = params.solver.solve(trust_state.g, state.vel, trust_state, trust_state.solver_state)
    if status:
        return status
    if state.accel:
        status = gsl_multilarge_nlinear_eval_fvv(params.h_fvv, trust_state.x, state.vel, trust_state.f, trust_state.sqrt_wts, trust_state.fdf, state.fvv, state.workp)
        if status:
            return status
        status = gsl_multilarge_nlinear_eval_df(112, trust_state.x, trust_state.f, state.fvv, trust_state.sqrt_wts, params.h_df, params.fdtype, trust_state.fdf, state.JTfvv, None, state.workn)
        if status:
            return status
        status = params.solver.solve(state.JTfvv, state.acc, trust_state, trust_state.solver_state)
        if status:
            return status
        anorm = gsl_blas_dnrm2(state.acc)
        vnorm = gsl_blas_dnrm2(state.vel)
        trust_state.avratio[0][trust_state.avratio[1]] = anorm / vnorm if vnorm else _fdiv(anorm, vnorm)
    scaled_addition(1.0, state.vel, 0.5, state.acc, dx)
    return 0

def lm_preduction(vtrust_state, dx, pred, vstate):
    trust_state = _ps(vtrust_state, gsl_multilarge_nlinear_trust_state)
    state = _ps(vstate, lm_state_t)
    diag = trust_state.diag
    p = state.vel
    norm_Dp = scaled_enorm(diag, p)
    normf = gsl_blas_dnrm2(trust_state.f)
    mu = trust_state.mu[0][trust_state.mu[1]]
    u = [0.0]
    gsl_blas_dsymv(122, 1.0, trust_state.JTJ, p, 0.0, state.workp)
    gsl_blas_ddot(state.workp, p, (u, 0))
    u[0] = _fdiv(u[0], normf * normf)
    v = norm_Dp / normf if normf else _fdiv(norm_Dp, normf)
    pred[0][pred[1]] = u[0] + 2.0 * mu * v * v
    return 0
lm_type = gsl_multilarge_nlinear_trs('levenberg-marquardt', lm_alloc_noaccel, lm_init, lm_preloop, lm_step, lm_preduction, lm_free)
gsl_multilarge_nlinear_trs_lm = lm_type
lmaccel_type = gsl_multilarge_nlinear_trs('levenberg-marquardt+accel', lm_alloc_accel, lm_init, lm_preloop, lm_step, lm_preduction, lm_free)
gsl_multilarge_nlinear_trs_lmaccel = lmaccel_type
from ..blas.blas import gsl_blas_ddot, gsl_blas_dnrm2, gsl_blas_dsymv
from .._err import gsl_error
from ..multilarge_nlinear.fdf import gsl_multilarge_nlinear_eval_df, gsl_multilarge_nlinear_eval_fvv
from ..multilarge_nlinear.cholesky import gsl_multilarge_nlinear_solver_cholesky
from ..multilarge_nlinear.mcholesky import gsl_multilarge_nlinear_solver_mcholesky
from ..vector.init import gsl_vector_alloc, gsl_vector_free, gsl_vector_set_zero
from ..vector.vector import gsl_vector_get, gsl_vector_set
from ..vector.subvector import gsl_vector_subvector
