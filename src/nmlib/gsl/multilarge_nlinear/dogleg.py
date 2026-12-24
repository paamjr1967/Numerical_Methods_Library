"""Translated from multilarge_nlinear/dogleg.c of the GNU Scientific Library 2.9.
Copyright (C) 2016 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _fdiv, _ps, _sqrt
from .._types import gsl_multilarge_nlinear_parameters, gsl_multilarge_nlinear_trs, gsl_multilarge_nlinear_trust_state

class dogleg_state_t(_Struct):
    __slots__ = ('n', 'p', 'dx_gn', 'dx_sd', 'norm_Dgn', 'norm_Dsd', 'norm_Dinvg', 'norm_JDinv2g', 'workp1', 'workp2', 'workn', 'params')

    def __init__(self, n=0, p=0, dx_gn=None, dx_sd=None, norm_Dgn=0.0, norm_Dsd=0.0, norm_Dinvg=0.0, norm_JDinv2g=0.0, workp1=None, workp2=None, workn=None, params=None):
        self.n = n
        self.p = p
        self.dx_gn = dx_gn
        self.dx_sd = dx_sd
        self.norm_Dgn = norm_Dgn
        self.norm_Dsd = norm_Dsd
        self.norm_Dinvg = norm_Dinvg
        self.norm_JDinv2g = norm_JDinv2g
        self.workp1 = workp1
        self.workp2 = workp2
        self.workn = workn
        self.params = gsl_multilarge_nlinear_parameters() if params is None else params

    def copy(self):
        return dogleg_state_t(self.n, self.p, self.dx_gn, self.dx_sd, self.norm_Dgn, self.norm_Dsd, self.norm_Dinvg, self.norm_JDinv2g, self.workp1, self.workp2, self.workn, self.params.copy())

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

def dogleg_alloc(params, n, p):
    state = dogleg_state_t()
    if state is None:
        gsl_error('failed to allocate dogleg state', 8)
        return None
    state.dx_gn = gsl_vector_alloc(p)
    if state.dx_gn is None:
        gsl_error('failed to allocate space for dx_gn', 8)
        return None
    state.dx_sd = gsl_vector_alloc(p)
    if state.dx_sd is None:
        gsl_error('failed to allocate space for dx_sd', 8)
        return None
    state.workp1 = gsl_vector_alloc(p)
    if state.workp1 is None:
        gsl_error('failed to allocate space for workp1', 8)
        return None
    state.workp2 = gsl_vector_alloc(p)
    if state.workp2 is None:
        gsl_error('failed to allocate space for workp2', 8)
        return None
    state.workn = gsl_vector_alloc(n)
    if state.workn is None:
        gsl_error('failed to allocate space for workn', 8)
        return None
    state.n = n
    state.p = p
    state.params._set(_ps(params, gsl_multilarge_nlinear_parameters))
    return state

def dogleg_free(vstate):
    state = _ps(vstate, dogleg_state_t)
    if state.dx_gn is not None:
        gsl_vector_free(state.dx_gn)
    if state.dx_sd is not None:
        gsl_vector_free(state.dx_sd)
    if state.workp1 is not None:
        gsl_vector_free(state.workp1)
    if state.workp2 is not None:
        gsl_vector_free(state.workp2)
    if state.workn is not None:
        gsl_vector_free(state.workn)

def dogleg_init(vtrust_state, vstate):
    return 0

def dogleg_preloop(vtrust_state, vstate):
    trust_state = _ps(vtrust_state, gsl_multilarge_nlinear_trust_state)
    state = _ps(vstate, dogleg_state_t)
    u = [0.0]
    gsl_vector_memcpy(state.workp1, trust_state.g)
    gsl_vector_div(state.workp1, trust_state.diag)
    state.norm_Dinvg = gsl_blas_dnrm2(state.workp1)
    gsl_vector_div(state.workp1, trust_state.diag)
    gsl_blas_dsymv(122, 1.0, trust_state.JTJ, state.workp1, 0.0, state.workp2)
    gsl_blas_ddot(state.workp1, state.workp2, (u, 0))
    state.norm_JDinv2g = _sqrt(u[0])
    u[0] = state.norm_Dinvg / state.norm_JDinv2g if state.norm_JDinv2g else _fdiv(state.norm_Dinvg, state.norm_JDinv2g)
    alpha = u[0] * u[0]
    gsl_vector_memcpy(state.dx_sd, state.workp1)
    gsl_vector_scale(state.dx_sd, -alpha)
    state.norm_Dsd = scaled_enorm(trust_state.diag, state.dx_sd)
    state.norm_Dgn = -1.0
    return 0

def dogleg_step(vtrust_state, delta, dx, vstate):
    trust_state = _ps(vtrust_state, gsl_multilarge_nlinear_trust_state)
    state = _ps(vstate, dogleg_state_t)
    if state.norm_Dsd >= delta:
        gsl_vector_memcpy(dx, state.dx_sd)
        gsl_vector_scale(dx, delta / state.norm_Dsd if state.norm_Dsd else _fdiv(delta, state.norm_Dsd))
    else:
        if state.norm_Dgn < 0.0:
            status = dogleg_calc_gn(trust_state, state.dx_gn)
            if status:
                return status
            state.norm_Dgn = scaled_enorm(trust_state.diag, state.dx_gn)
        if state.norm_Dgn <= delta:
            gsl_vector_memcpy(dx, state.dx_gn)
        else:
            beta = dogleg_beta(1.0, delta, trust_state.diag, state)
            scaled_addition(1.0, state.dx_gn, -1.0, state.dx_sd, state.workp1)
            scaled_addition(beta, state.workp1, 1.0, state.dx_sd, dx)
    return 0

def dogleg_double_step(vtrust_state, delta, dx, vstate):
    alpha_fac = 0.8
    trust_state = _ps(vtrust_state, gsl_multilarge_nlinear_trust_state)
    state = _ps(vstate, dogleg_state_t)
    if state.norm_Dsd >= delta:
        gsl_vector_memcpy(dx, state.dx_sd)
        gsl_vector_scale(dx, delta / state.norm_Dsd if state.norm_Dsd else _fdiv(delta, state.norm_Dsd))
    else:
        if state.norm_Dgn < 0.0:
            status = dogleg_calc_gn(trust_state, state.dx_gn)
            if status:
                return status
            state.norm_Dgn = scaled_enorm(trust_state.diag, state.dx_gn)
        if state.norm_Dgn <= delta:
            gsl_vector_memcpy(dx, state.dx_gn)
        else:
            v = [0.0]
            v[0] = state.norm_Dinvg / state.norm_JDinv2g if state.norm_JDinv2g else _fdiv(state.norm_Dinvg, state.norm_JDinv2g)
            u = v[0] * v[0]
            gsl_blas_ddot(trust_state.g, state.dx_gn, (v, 0))
            c = u * _fdiv(state.norm_Dinvg, abs(v[0])) * state.norm_Dinvg
            t = 1.0 - alpha_fac * (1.0 - c)
            if t * state.norm_Dgn <= delta:
                gsl_vector_memcpy(dx, state.dx_gn)
                gsl_vector_scale(dx, delta / state.norm_Dgn if state.norm_Dgn else _fdiv(delta, state.norm_Dgn))
            else:
                beta = dogleg_beta(t, delta, trust_state.diag, state)
                scaled_addition(t, state.dx_gn, -1.0, state.dx_sd, state.workp1)
                scaled_addition(beta, state.workp1, 1.0, state.dx_sd, dx)
    return 0

def dogleg_preduction(vtrust_state, dx, pred, vstate):
    trust_state = _ps(vtrust_state, gsl_multilarge_nlinear_trust_state)
    state = _ps(vstate, dogleg_state_t)
    pred[0][pred[1]] = quadratic_preduction(trust_state, dx, state.workn)
    return 0

def dogleg_calc_gn(trust_state, dx):
    params = trust_state.params
    status = params.solver.init(trust_state, trust_state.solver_state)
    if status:
        return status
    status = params.solver.presolve(0.0, trust_state, trust_state.solver_state)
    if status:
        return status
    status = params.solver.solve(trust_state.g, dx, trust_state, trust_state.solver_state)
    if status:
        return status
    return 0

def dogleg_beta(t, delta, diag, state):
    b = [0.0]
    scaled_addition(t, state.dx_gn, -1.0, state.dx_sd, state.workp1)
    a = scaled_enorm(diag, state.workp1)
    a *= a
    gsl_vector_mul(state.workp1, diag)
    gsl_vector_mul(state.workp1, diag)
    gsl_blas_ddot(state.dx_sd, state.workp1, (b, 0))
    b[0] *= 2.0
    c = (state.norm_Dsd + delta) * (state.norm_Dsd - delta)
    if b[0] > 0.0:
        beta = _fdiv(-2.0 * c, b[0] + _sqrt(b[0] * b[0] - 4.0 * a * c))
    else:
        beta = _fdiv(-b[0] + _sqrt(b[0] * b[0] - 4.0 * a * c), 2.0 * a)
    return beta
dogleg_type = gsl_multilarge_nlinear_trs('dogleg', dogleg_alloc, dogleg_init, dogleg_preloop, dogleg_step, dogleg_preduction, dogleg_free)
gsl_multilarge_nlinear_trs_dogleg = dogleg_type
ddogleg_type = gsl_multilarge_nlinear_trs('double-dogleg', dogleg_alloc, dogleg_init, dogleg_preloop, dogleg_double_step, dogleg_preduction, dogleg_free)
gsl_multilarge_nlinear_trs_ddogleg = ddogleg_type
from ..blas.blas import gsl_blas_ddot, gsl_blas_dnrm2, gsl_blas_dsymv
from .._err import gsl_error
from ..multilarge_nlinear.fdf import gsl_multilarge_nlinear_eval_df
from ..multilarge_nlinear.cholesky import gsl_multilarge_nlinear_solver_cholesky
from ..multilarge_nlinear.mcholesky import gsl_multilarge_nlinear_solver_mcholesky
from ..vector.init import gsl_vector_alloc, gsl_vector_free
from ..vector.oper import gsl_vector_div, gsl_vector_mul, gsl_vector_scale
from ..vector.vector import gsl_vector_get, gsl_vector_set
from ..vector.copy import gsl_vector_memcpy
from ..vector.subvector import gsl_vector_subvector
