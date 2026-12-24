"""Translated from multilarge_nlinear/trust.c of the GNU Scientific Library 2.9.
Copyright (C) 2016 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _Field, _Struct, _fdiv, _ps, _sqrt
from .._types import gsl_multilarge_nlinear_parameters, gsl_multilarge_nlinear_trust_state, gsl_multilarge_nlinear_type

class trust_state_t(_Struct):
    __slots__ = ('n', 'p', 'delta', 'mu', 'nu', 'diag', 'x_trial', 'f_trial', 'workn', 'trs_state', 'solver_state', 'avratio', 'params')

    def __init__(self, n=0, p=0, delta=0.0, mu=0.0, nu=0, diag=None, x_trial=None, f_trial=None, workn=None, trs_state=None, solver_state=None, avratio=0.0, params=None):
        self.n = n
        self.p = p
        self.delta = delta
        self.mu = mu
        self.nu = nu
        self.diag = diag
        self.x_trial = x_trial
        self.f_trial = f_trial
        self.workn = workn
        self.trs_state = trs_state
        self.solver_state = solver_state
        self.avratio = avratio
        self.params = gsl_multilarge_nlinear_parameters() if params is None else params

    def copy(self):
        return trust_state_t(self.n, self.p, self.delta, self.mu, self.nu, self.diag, self.x_trial, self.f_trial, self.workn, self.trs_state, self.solver_state, self.avratio, self.params.copy())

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

def nielsen_init(JTJ, diag, mu, nu):
    mu0 = 0.001
    max_ = -1.0
    nu[0][nu[1]] = 2
    if JTJ is None:
        mu[0][mu[1]] = mu0
        return 0
    for i in range(JTJ.size1):
        JTJi = JTJ.data[0][JTJ.data[1] + i * JTJ.tda + i]
        di = diag.data[0][diag.data[1] + i * diag.stride]
        val = _fdiv(JTJi, di * di)
        max_ = max_ if max_ > val else val
    mu[0][mu[1]] = mu0 * max_
    return 0

def nielsen_accept(rho, mu, nu):
    nu[0][nu[1]] = 2
    b = 2.0 * rho - 1.0
    b = 1.0 - b * b * b
    mu[0][mu[1]] *= 0.333333333333333 if 0.333333333333333 > b else b
    return 0

def nielsen_reject(mu, nu):
    mu[0][mu[1]] *= float(nu[0][nu[1]])
    if nu[0][nu[1]] <= 4611686018427387903:
        nu[0][nu[1]] = nu[0][nu[1]] << 1
    return 0

def trust_alloc(params, n, p):
    state = trust_state_t()
    if state is None:
        gsl_error('failed to allocate lm state', 8)
        return None
    state.diag = gsl_vector_alloc(p)
    if state.diag is None:
        gsl_error('failed to allocate space for diag', 8)
        return None
    state.workn = gsl_vector_alloc(n)
    if state.workn is None:
        gsl_error('failed to allocate space for workn', 8)
        return None
    state.x_trial = gsl_vector_alloc(p)
    if state.x_trial is None:
        gsl_error('failed to allocate space for x_trial', 8)
        return None
    state.f_trial = gsl_vector_alloc(n)
    if state.f_trial is None:
        gsl_error('failed to allocate space for f_trial', 8)
        return None
    state.trs_state = params.trs.alloc(params, n, p)
    if state.trs_state is None:
        gsl_error('failed to allocate space for trs state', 8)
        return None
    if params.solver is not gsl_multilarge_nlinear_solver_none:
        state.solver_state = params.solver.alloc(n, p)
        if state.solver_state is None:
            gsl_error('failed to allocate space for solver state', 8)
            return None
    state.n = n
    state.p = p
    state.delta = 0.0
    state.params._set(params)
    return state

def trust_free(vstate):
    state = _ps(vstate, trust_state_t)
    params = state.params
    if state.diag is not None:
        gsl_vector_free(state.diag)
    if state.workn is not None:
        gsl_vector_free(state.workn)
    if state.x_trial is not None:
        gsl_vector_free(state.x_trial)
    if state.f_trial is not None:
        gsl_vector_free(state.f_trial)
    if state.trs_state is not None:
        params.trs.free(state.trs_state)
    if state.solver_state is not None:
        params.solver.free(state.solver_state)

def trust_init(vstate, swts, fdf, x, f, g, JTJ):
    state = _ps(vstate, trust_state_t)
    params = state.params
    status = gsl_multilarge_nlinear_eval_f(fdf, x, swts, f)
    if status:
        return status
    status = gsl_multilarge_nlinear_eval_df(112, x, f, f, swts, params.h_df, params.fdtype, fdf, g, JTJ, state.workn)
    if status:
        return status
    if JTJ is not None:
        params.scale.init(JTJ, state.diag)
    else:
        gsl_vector_set_all(state.diag, 1.0)
    Dx = trust_scaled_norm(state.diag, x)
    state.delta = 0.3 * (1.0 if 1.0 > Dx else Dx)
    nielsen_init(JTJ, state.diag, (_Field(state, 'mu'), 0), (_Field(state, 'nu'), 0))
    trust_state = gsl_multilarge_nlinear_trust_state()
    trust_state.x = x
    trust_state.f = f
    trust_state.g = g
    trust_state.JTJ = JTJ
    trust_state.diag = state.diag
    trust_state.sqrt_wts = swts
    trust_state.mu = (_Field(state, 'mu'), 0)
    trust_state.params = params
    trust_state.solver_state = state.solver_state
    trust_state.fdf = fdf
    trust_state.avratio = (_Field(state, 'avratio'), 0)
    status = params.trs.init(trust_state, state.trs_state)
    if status:
        return status
    state.avratio = 0.0
    return 0

def trust_iterate(vstate, swts, fdf, x, f, g, JTJ, dx):
    state = _ps(vstate, trust_state_t)
    params = state.params
    trs = params.trs
    trust_state = gsl_multilarge_nlinear_trust_state()
    x_trial = state.x_trial
    f_trial = state.f_trial
    rho = [0.0]
    foundstep = 0
    bad_steps = 0
    trust_state.x = x
    trust_state.f = f
    trust_state.g = g
    trust_state.JTJ = JTJ
    trust_state.diag = state.diag
    trust_state.sqrt_wts = swts
    trust_state.mu = (_Field(state, 'mu'), 0)
    trust_state.params = params
    trust_state.solver_state = state.solver_state
    trust_state.fdf = fdf
    trust_state.avratio = (_Field(state, 'avratio'), 0)
    status = trs.preloop(trust_state, state.trs_state)
    if status:
        return status
    while not foundstep:
        status = trs.step(trust_state, state.delta, dx, state.trs_state)
        if status == 0:
            trust_trial_step(x, dx, x_trial)
            status = gsl_multilarge_nlinear_eval_f(fdf, x_trial, swts, f_trial)
            if status:
                return status
            status = trust_eval_step(trust_state, f_trial, dx, (rho, 0), state)
            if status == 0:
                foundstep = 1
        else:
            rho[0] = -1.0
        if rho[0] > 0.75:
            state.delta *= params.factor_up
        elif rho[0] < 0.25:
            state.delta = state.delta / params.factor_down if params.factor_down else _fdiv(state.delta, params.factor_down)
        if foundstep:
            gsl_vector_memcpy(x, x_trial)
            gsl_vector_memcpy(f, f_trial)
            status = gsl_multilarge_nlinear_eval_df(112, x, f, f, swts, params.h_df, params.fdtype, fdf, g, JTJ, state.workn)
            if status:
                return status
            if JTJ is not None:
                params.scale.update(JTJ, state.diag)
            nielsen_accept(rho[0], (_Field(state, 'mu'), 0), (_Field(state, 'nu'), 0))
            bad_steps = 0
        else:
            nielsen_reject((_Field(state, 'mu'), 0), (_Field(state, 'nu'), 0))
            if (bad_steps := (bad_steps + 1)) > 15:
                return 27
    return 0

def trust_rcond(rcond, JTJ, vstate):
    state = _ps(vstate, trust_state_t)
    params = state.params
    status = params.solver.rcond(rcond, JTJ, state.solver_state)
    return status

def trust_covar(JTJ, covar, vstate):
    state = _ps(vstate, trust_state_t)
    params = state.params
    status = params.solver.covar(JTJ, covar, state.solver_state)
    return status

def trust_avratio(vstate):
    state = _ps(vstate, trust_state_t)
    return state.avratio

def trust_trial_step(x, dx, x_trial):
    N = x.size
    for i in range(N):
        dxi = dx.data[0][dx.data[1] + i * dx.stride]
        xi = x.data[0][x.data[1] + i * x.stride]
        gsl_vector_set(x_trial, i, xi + dxi)

def trust_calc_rho(trust_state, f_trial, dx, state):
    params = state.params
    trs = params.trs
    f = trust_state.f
    normf = gsl_blas_dnrm2(f)
    normf_trial = gsl_blas_dnrm2(f_trial)
    pred_reduction = [0.0]
    if normf_trial >= normf:
        return -1.0
    u = normf_trial / normf if normf else _fdiv(normf_trial, normf)
    actual_reduction = 1.0 - u * u
    status = trs.preduction(trust_state, dx, (pred_reduction, 0), state.trs_state)
    if status:
        return -1.0
    if pred_reduction[0] > 0.0:
        rho = actual_reduction / pred_reduction[0] if pred_reduction[0] else _fdiv(actual_reduction, pred_reduction[0])
    else:
        rho = -1.0
    return rho

def trust_eval_step(trust_state, f_trial, dx, rho, state):
    status = 0
    params = state.params
    if params.trs is gsl_multilarge_nlinear_trs_lmaccel:
        if state.avratio > params.avmax:
            status = -1
    rho[0][rho[1]] = trust_calc_rho(trust_state, f_trial, dx, state)
    if rho[0][rho[1]] <= 0.0:
        status = -1
    return status

def trust_scaled_norm(D, a):
    n = a.size
    e2 = 0.0
    for i in range(n):
        Di = D.data[0][D.data[1] + i * D.stride]
        ai = a.data[0][a.data[1] + i * a.stride]
        u = Di * ai
        e2 += u * u
    return _sqrt(e2)
trust_type = gsl_multilarge_nlinear_type('trust-region', trust_alloc, trust_init, trust_iterate, trust_rcond, trust_covar, trust_avratio, trust_free)
gsl_multilarge_nlinear_trust = trust_type
from ..blas.blas import gsl_blas_ddot, gsl_blas_dnrm2, gsl_blas_dsymv
from .._err import gsl_error
from ..matrix.matrix import gsl_matrix_get
from ..multilarge_nlinear.fdf import gsl_multilarge_nlinear_eval_df, gsl_multilarge_nlinear_eval_f
from ..multilarge_nlinear.cholesky import gsl_multilarge_nlinear_solver_cholesky
from ..multilarge_nlinear.mcholesky import gsl_multilarge_nlinear_solver_mcholesky
from ..multilarge_nlinear.dummy import gsl_multilarge_nlinear_solver_none
from ..multilarge_nlinear.lm import gsl_multilarge_nlinear_trs_lmaccel
from ..vector.init import gsl_vector_alloc, gsl_vector_free, gsl_vector_set_all
from ..vector.vector import gsl_vector_get, gsl_vector_set
from ..vector.copy import gsl_vector_memcpy
from ..vector.subvector import gsl_vector_subvector
