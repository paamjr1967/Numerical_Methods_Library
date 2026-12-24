"""Translated from multilarge_nlinear/cgst.c of the GNU Scientific Library 2.9.
Copyright (C) 2016 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _fdiv, _ps, _sqrt
from .._types import gsl_multilarge_nlinear_parameters, gsl_multilarge_nlinear_trs, gsl_multilarge_nlinear_trust_state

class cgst_state_t(_Struct):
    __slots__ = ('n', 'p', 'z', 'r', 'd', 'workp', 'workn', 'norm_g', 'cgtol', 'cgmaxit')

    def __init__(self, n=0, p=0, z=None, r=None, d=None, workp=None, workn=None, norm_g=0.0, cgtol=0.0, cgmaxit=0):
        self.n = n
        self.p = p
        self.z = z
        self.r = r
        self.d = d
        self.workp = workp
        self.workn = workn
        self.norm_g = norm_g
        self.cgtol = cgtol
        self.cgmaxit = cgmaxit

    def copy(self):
        return cgst_state_t(self.n, self.p, self.z, self.r, self.d, self.workp, self.workn, self.norm_g, self.cgtol, self.cgmaxit)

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

def cgst_alloc(params, n, p):
    par = _ps(params, gsl_multilarge_nlinear_parameters)
    state = cgst_state_t()
    if state is None:
        gsl_error('failed to allocate st state', 8)
        return None
    state.z = gsl_vector_alloc(p)
    if state.z is None:
        gsl_error('failed to allocate space for z', 8)
        return None
    state.r = gsl_vector_alloc(p)
    if state.r is None:
        gsl_error('failed to allocate space for r', 8)
        return None
    state.d = gsl_vector_alloc(p)
    if state.d is None:
        gsl_error('failed to allocate space for d', 8)
        return None
    state.workp = gsl_vector_alloc(p)
    if state.workp is None:
        gsl_error('failed to allocate space for workp', 8)
        return None
    state.workn = gsl_vector_alloc(n)
    if state.workn is None:
        gsl_error('failed to allocate space for workn', 8)
        return None
    state.n = n
    state.p = p
    state.cgmaxit = par.max_iter
    if state.cgmaxit == 0:
        state.cgmaxit = n
    state.cgtol = par.tol
    return state

def cgst_free(vstate):
    state = _ps(vstate, cgst_state_t)
    if state.z is not None:
        gsl_vector_free(state.z)
    if state.r is not None:
        gsl_vector_free(state.r)
    if state.d is not None:
        gsl_vector_free(state.d)
    if state.workp is not None:
        gsl_vector_free(state.workp)
    if state.workn is not None:
        gsl_vector_free(state.workn)

def cgst_init(vtrust_state, vstate):
    return 0

def cgst_preloop(vtrust_state, vstate):
    return 0

def cgst_step(vtrust_state, delta, dx, vstate):
    trust_state = _ps(vtrust_state, gsl_multilarge_nlinear_trust_state)
    state = _ps(vstate, cgst_state_t)
    x = trust_state.x
    f = trust_state.f
    swts = trust_state.sqrt_wts
    diag = trust_state.diag
    params = trust_state.params
    fdf = trust_state.fdf
    for i in range(state.p):
        gi = trust_state.g.data[0][trust_state.g.data[1] + i * trust_state.g.stride]
        di = trust_state.diag.data[0][trust_state.diag.data[1] + i * trust_state.diag.stride]
        gsl_vector_set(state.z, i, 0.0)
        gsl_vector_set(state.r, i, -gi / di if di else _fdiv(-gi, di))
        gsl_vector_set(state.d, i, -gi / di if di else _fdiv(-gi, di))
        gsl_vector_set(state.workp, i, gi / di if di else _fdiv(gi, di))
    state.norm_g = gsl_blas_dnrm2(state.workp)
    i = 0
    while i < state.cgmaxit:
        gsl_vector_memcpy(state.workp, state.d)
        gsl_vector_div(state.workp, trust_state.diag)
        status = gsl_multilarge_nlinear_eval_df(111, x, f, state.workp, swts, params.h_df, params.fdtype, fdf, state.workn, None, None)
        if status:
            return status
        norm_Jd = gsl_blas_dnrm2(state.workn)
        if norm_Jd == 0.0:
            tau = cgst_calc_tau(state.z, state.d, delta)
            scaled_addition(1.0, state.z, tau, state.d, dx)
            gsl_vector_div(dx, diag)
            return 0
        norm_r = gsl_blas_dnrm2(state.r)
        u = norm_r / norm_Jd if norm_Jd else _fdiv(norm_r, norm_Jd)
        alpha = u * u
        scaled_addition(1.0, state.z, alpha, state.d, state.workp)
        u = gsl_blas_dnrm2(state.workp)
        if u >= delta:
            tau = cgst_calc_tau(state.z, state.d, delta)
            scaled_addition(1.0, state.z, tau, state.d, dx)
            gsl_vector_div(dx, diag)
            return 0
        gsl_vector_memcpy(state.z, state.workp)
        status = gsl_multilarge_nlinear_eval_df(112, x, f, state.workn, swts, params.h_df, params.fdtype, fdf, state.workp, None, None)
        if status:
            return status
        gsl_vector_div(state.workp, trust_state.diag)
        gsl_vector_scale(state.workp, alpha)
        gsl_vector_sub(state.r, state.workp)
        norm_rp1 = gsl_blas_dnrm2(state.r)
        u = norm_rp1 / state.norm_g if state.norm_g else _fdiv(norm_rp1, state.norm_g)
        if u < state.cgtol:
            gsl_vector_memcpy(dx, state.z)
            gsl_vector_div(dx, diag)
            return 0
        u = norm_rp1 / norm_r if norm_r else _fdiv(norm_rp1, norm_r)
        beta = u * u
        scaled_addition(1.0, state.r, beta, state.d, state.d)
        i += 1
    gsl_vector_memcpy(dx, state.z)
    gsl_vector_div(dx, diag)
    return 11

def cgst_preduction(vtrust_state, dx, pred, vstate):
    trust_state = _ps(vtrust_state, gsl_multilarge_nlinear_trust_state)
    state = _ps(vstate, cgst_state_t)
    pred[0][pred[1]] = quadratic_preduction(trust_state, dx, state.workn)
    return 0

def cgst_calc_tau(p, d, delta):
    u = [0.0]
    norm_p = gsl_blas_dnrm2(p)
    norm_d = gsl_blas_dnrm2(d)
    gsl_blas_ddot(p, d, (u, 0))
    t1 = _fdiv(u[0], norm_d * norm_d)
    t2 = t1 * u[0] + (delta + norm_p) * (delta - norm_p)
    tau = -t1 + (_sqrt(t2) / norm_d if norm_d else _fdiv(_sqrt(t2), norm_d))
    return tau
cgst_type = gsl_multilarge_nlinear_trs('steihaug-toint', cgst_alloc, cgst_init, cgst_preloop, cgst_step, cgst_preduction, cgst_free)
gsl_multilarge_nlinear_trs_cgst = cgst_type
from ..blas.blas import gsl_blas_ddot, gsl_blas_dnrm2, gsl_blas_dsymv
from .._err import gsl_error
from ..multilarge_nlinear.fdf import gsl_multilarge_nlinear_eval_df
from ..multilarge_nlinear.cholesky import gsl_multilarge_nlinear_solver_cholesky
from ..multilarge_nlinear.mcholesky import gsl_multilarge_nlinear_solver_mcholesky
from ..vector.init import gsl_vector_alloc, gsl_vector_free
from ..vector.oper import gsl_vector_div, gsl_vector_scale, gsl_vector_sub
from ..vector.vector import gsl_vector_get, gsl_vector_set
from ..vector.copy import gsl_vector_memcpy
from ..vector.subvector import gsl_vector_subvector
