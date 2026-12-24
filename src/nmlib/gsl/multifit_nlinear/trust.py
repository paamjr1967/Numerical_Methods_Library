"""Translated from multifit_nlinear/trust.c of the GNU Scientific Library 2.9.
Copyright (C) 2016 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _Field, _Struct, _fdiv, _ps, _sqrt
from .._types import gsl_multifit_nlinear_parameters, gsl_multifit_nlinear_trust_state, gsl_multifit_nlinear_type

class trust_state_t(_Struct):
    __slots__ = ('n', 'p', 'delta', 'mu', 'nu', 'diag', 'x_trial', 'f_trial', 'workp', 'workn', 'trs_state', 'solver_state', 'avratio', 'params')

    def __init__(self, n=0, p=0, delta=0.0, mu=0.0, nu=0, diag=None, x_trial=None, f_trial=None, workp=None, workn=None, trs_state=None, solver_state=None, avratio=0.0, params=None):
        self.n = n
        self.p = p
        self.delta = delta
        self.mu = mu
        self.nu = nu
        self.diag = diag
        self.x_trial = x_trial
        self.f_trial = f_trial
        self.workp = workp
        self.workn = workn
        self.trs_state = trs_state
        self.solver_state = solver_state
        self.avratio = avratio
        self.params = gsl_multifit_nlinear_parameters() if params is None else params

    def copy(self):
        return trust_state_t(self.n, self.p, self.delta, self.mu, self.nu, self.diag, self.x_trial, self.f_trial, self.workp, self.workn, self.trs_state, self.solver_state, self.avratio, self.params.copy())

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

def nielsen_init(J, diag, mu, nu):
    mu0 = 0.001
    p = J.size2
    max_ = -1.0
    nu[0][nu[1]] = 2
    for j in range(p):
        v = gsl_matrix_const_column(J, j)
        dj = diag.data[0][diag.data[1] + j * diag.stride]
        norm = gsl_blas_dnrm2(v.vector) / dj if dj else _fdiv(gsl_blas_dnrm2(v.vector), dj)
        max_ = max_ if max_ > norm else norm
    mu[0][mu[1]] = mu0 * max_ * max_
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
    state.workp = gsl_vector_alloc(p)
    if state.workp is None:
        gsl_error('failed to allocate space for workp', 8)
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
    if state.workp is not None:
        gsl_vector_free(state.workp)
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

def trust_init(vstate, swts, fdf, x, f, J, g):
    state = _ps(vstate, trust_state_t)
    params = state.params
    status = gsl_multifit_nlinear_eval_f(fdf, x, swts, f)
    if status:
        return status
    status = gsl_multifit_nlinear_eval_df(x, f, swts, params.h_df, params.fdtype, fdf, J, state.workn)
    if status:
        return status
    gsl_blas_dgemv(112, 1.0, J, f, 0.0, g)
    params.scale.init(J, state.diag)
    Dx = trust_scaled_norm(state.diag, x)
    state.delta = 0.3 * (1.0 if 1.0 > Dx else Dx)
    status = nielsen_init(J, state.diag, (_Field(state, 'mu'), 0), (_Field(state, 'nu'), 0))
    if status:
        return status
    trust_state = gsl_multifit_nlinear_trust_state()
    trust_state.x = x
    trust_state.f = f
    trust_state.g = g
    trust_state.J = J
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

def trust_iterate(vstate, swts, fdf, x, f, J, g, dx):
    state = _ps(vstate, trust_state_t)
    params = state.params
    trs = params.trs
    trust_state = gsl_multifit_nlinear_trust_state()
    x_trial = state.x_trial
    f_trial = state.f_trial
    diag = state.diag
    rho = [0.0]
    foundstep = 0
    bad_steps = 0
    trust_state.x = x
    trust_state.f = f
    trust_state.g = g
    trust_state.J = J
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
            status = gsl_multifit_nlinear_eval_f(fdf, x_trial, swts, f_trial)
            if status:
                return status
            status = trust_eval_step(f, f_trial, g, J, dx, (rho, 0), state)
            if status == 0:
                foundstep = 1
        else:
            rho[0] = -1.0
        if rho[0] > 0.75:
            state.delta *= params.factor_up
        elif rho[0] < 0.25:
            state.delta = state.delta / params.factor_down if params.factor_down else _fdiv(state.delta, params.factor_down)
        if foundstep:
            status = gsl_multifit_nlinear_eval_df(x_trial, f_trial, swts, params.h_df, params.fdtype, fdf, J, state.workn)
            if status:
                return status
            gsl_vector_memcpy(x, x_trial)
            gsl_vector_memcpy(f, f_trial)
            gsl_blas_dgemv(112, 1.0, J, f, 0.0, g)
            params.scale.update(J, diag)
            status = nielsen_accept(rho[0], (_Field(state, 'mu'), 0), (_Field(state, 'nu'), 0))
            if status:
                return status
            bad_steps = 0
        else:
            status = nielsen_reject((_Field(state, 'mu'), 0), (_Field(state, 'nu'), 0))
            if status:
                return status
            if (bad_steps := (bad_steps + 1)) > 15:
                return 27
    return 0

def trust_rcond(rcond, vstate):
    state = _ps(vstate, trust_state_t)
    params = state.params
    status = params.solver.rcond(rcond, state.solver_state)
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

def trust_calc_rho(f, f_trial, g, J, dx, state):
    params = state.params
    trs = params.trs
    normf = gsl_blas_dnrm2(f)
    normf_trial = gsl_blas_dnrm2(f_trial)
    trust_state = gsl_multifit_nlinear_trust_state()
    pred_reduction = [0.0]
    if normf_trial >= normf:
        return -1.0
    trust_state.x = None
    trust_state.f = f
    trust_state.g = g
    trust_state.J = J
    trust_state.diag = state.diag
    trust_state.sqrt_wts = None
    trust_state.mu = (_Field(state, 'mu'), 0)
    trust_state.params = params
    trust_state.solver_state = state.solver_state
    trust_state.fdf = None
    trust_state.avratio = (_Field(state, 'avratio'), 0)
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

def trust_eval_step(f, f_trial, g, J, dx, rho, state):
    status = 0
    params = state.params
    if params.trs is gsl_multifit_nlinear_trs_lmaccel:
        if state.avratio > params.avmax:
            status = -1
    rho[0][rho[1]] = trust_calc_rho(f, f_trial, g, J, dx, state)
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
trust_type = gsl_multifit_nlinear_type('trust-region', trust_alloc, trust_init, trust_iterate, trust_rcond, trust_avratio, trust_free)
gsl_multifit_nlinear_trust = trust_type
from ..blas.blas import gsl_blas_dgemv, gsl_blas_dnrm2
from .._err import gsl_error
from ..matrix.rowcol import gsl_matrix_const_column
from ..multifit_nlinear.fdf import gsl_multifit_nlinear_eval_df, gsl_multifit_nlinear_eval_f
from ..multifit_nlinear.lm import gsl_multifit_nlinear_trs_lmaccel
from ..vector.init import gsl_vector_alloc, gsl_vector_free
from ..vector.vector import gsl_vector_get, gsl_vector_set
from ..vector.copy import gsl_vector_memcpy
