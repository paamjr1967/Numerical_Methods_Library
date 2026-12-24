"""Translated from multimin/vector_bfgs.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Fabrice Rossi
Modified by Brian Gough to use single iteration structure
GNU General Public License, version 3 or later.
"""
from .._rt import _Field, _Struct, _fdiv, _ps
from .._types import gsl_multimin_fdfminimizer_type

class vector_bfgs_state_t(_Struct):
    __slots__ = ('iter', 'step', 'max_step', 'tol', 'x1', 'dx1', 'x2', 'g0norm', 'pnorm', 'p', 'x0', 'g0', 'dx0', 'dg0')

    def __init__(self, iter=0, step=0.0, max_step=0.0, tol=0.0, x1=None, dx1=None, x2=None, g0norm=0.0, pnorm=0.0, p=None, x0=None, g0=None, dx0=None, dg0=None):
        self.iter = iter
        self.step = step
        self.max_step = max_step
        self.tol = tol
        self.x1 = x1
        self.dx1 = dx1
        self.x2 = x2
        self.g0norm = g0norm
        self.pnorm = pnorm
        self.p = p
        self.x0 = x0
        self.g0 = g0
        self.dx0 = dx0
        self.dg0 = dg0

    def copy(self):
        return vector_bfgs_state_t(self.iter, self.step, self.max_step, self.tol, self.x1, self.dx1, self.x2, self.g0norm, self.pnorm, self.p, self.x0, self.g0, self.dx0, self.dg0)

def take_step(x, p, step, lambda_, x1, dx):
    gsl_vector_set_zero(dx)
    gsl_blas_daxpy(-step * lambda_, p, dx)
    gsl_vector_memcpy(x1, x)
    gsl_blas_daxpy(1.0, dx, x1)

class _Goto_trial(Exception):
    pass

def intermediate_point(fdf, x, p, lambda_, pg, stepa, stepc, fa, fc, x1, dx, gradient, step, f):
    _pc1 = 0
    while True:
        try:
            if _pc1 == 0:
                pass
            if _pc1 <= 1:
                u = abs(pg * lambda_ * stepc)
                stepb = _fdiv(0.5 * stepc * u, fc - fa + u)
                take_step(x, p, stepb, lambda_, x1, dx)
                if gsl_vector_equal(x, x1):
                    step[0][step[1]] = 0.0
                    f[0][f[1]] = fa
                    fdf.df(x1, fdf.params, gradient)
                    return
                fb = fdf.f(x1, fdf.params)
                if fb >= fa and stepb > 0.0:
                    fc = fb
                    stepc = stepb
                    raise _Goto_trial
                step[0][step[1]] = stepb
                f[0][f[1]] = fb
                fdf.df(x1, fdf.params, gradient)
            break
        except _Goto_trial:
            _pc1 = 1

class _Goto_mid_trial(Exception):
    pass

def minimize(fdf, x, p, lambda_, stepa, stepb, stepc, fa, fb, fc, tol, x1, dx1, x2, dx2, gradient, step, f, gnorm):
    _pc1 = 0
    while True:
        try:
            if _pc1 == 0:
                u = stepb
                v = stepa
                w = stepc
                fu = fb
                fv = fa
                fw = fc
                old2 = abs(w - v)
                old1 = abs(v - u)
                pg = [0.0]
                iter = 0
                gsl_vector_memcpy(x2, x1)
                gsl_vector_memcpy(dx2, dx1)
                f[0][f[1]] = fb
                step[0][step[1]] = stepb
                gnorm[0][gnorm[1]] = gsl_blas_dnrm2(gradient)
            if _pc1 <= 1:
                iter += 1
                if iter > 10:
                    return
                dw = w - u
                dv = v - u
                du = 0.0
                e1 = (fv - fu) * dw * dw + (fu - fw) * dv * dv
                e2 = 2.0 * ((fv - fu) * dw + (fu - fw) * dv)
                if e2 != 0.0:
                    du = e1 / e2 if e2 else _fdiv(e1, e2)
                if (du > 0.0 and du < stepc - stepb) and abs(du) < 0.5 * old2:
                    stepm = u + du
                elif (du < 0.0 and du > stepa - stepb) and abs(du) < 0.5 * old2:
                    stepm = u + du
                elif stepc - stepb > stepb - stepa:
                    stepm = 0.38 * (stepc - stepb) + stepb
                else:
                    stepm = stepb - 0.38 * (stepb - stepa)
                take_step(x, p, stepm, lambda_, x1, dx1)
                fm = fdf.f(x1, fdf.params)
                if fm > fb:
                    if fm < fv:
                        w = v
                        v = stepm
                        fw = fv
                        fv = fm
                    elif fm < fw:
                        w = stepm
                        fw = fm
                    if stepm < stepb:
                        stepa = stepm
                        fa = fm
                    else:
                        stepc = stepm
                        fc = fm
                    raise _Goto_mid_trial
                elif fm <= fb:
                    old2 = old1
                    old1 = abs(u - stepm)
                    w = v
                    v = u
                    u = stepm
                    fw = fv
                    fv = fu
                    fu = fm
                    gsl_vector_memcpy(x2, x1)
                    gsl_vector_memcpy(dx2, dx1)
                    fdf.df(x1, fdf.params, gradient)
                    gsl_blas_ddot(p, gradient, (pg, 0))
                    gnorm1 = gsl_blas_dnrm2(gradient)
                    f[0][f[1]] = fm
                    step[0][step[1]] = stepm
                    gnorm[0][gnorm[1]] = gnorm1
                    if abs(pg[0] * lambda_ / gnorm1 if gnorm1 else _fdiv(pg[0] * lambda_, gnorm1)) < tol:
                        return
                    if stepm < stepb:
                        stepc = stepb
                        fc = fb
                        stepb = stepm
                        fb = fm
                    else:
                        stepa = stepb
                        fa = fb
                        stepb = stepm
                        fb = fm
                    raise _Goto_mid_trial
            break
        except _Goto_mid_trial:
            _pc1 = 1

def vector_bfgs_alloc(vstate, n):
    state = _ps(vstate, vector_bfgs_state_t)
    state.x1 = gsl_vector_calloc(n)
    if state.x1 is None:
        gsl_error('failed to allocate space for x1', 8)
        return 8
    state.dx1 = gsl_vector_calloc(n)
    if state.dx1 is None:
        gsl_vector_free(state.x1)
        gsl_error('failed to allocate space for dx1', 8)
        return 8
    state.x2 = gsl_vector_calloc(n)
    if state.x2 is None:
        gsl_vector_free(state.dx1)
        gsl_vector_free(state.x1)
        gsl_error('failed to allocate space for x2', 8)
        return 8
    state.p = gsl_vector_calloc(n)
    if state.p is None:
        gsl_vector_free(state.x2)
        gsl_vector_free(state.dx1)
        gsl_vector_free(state.x1)
        gsl_error('failed to allocate space for p', 8)
        return 8
    state.x0 = gsl_vector_calloc(n)
    if state.x0 is None:
        gsl_vector_free(state.p)
        gsl_vector_free(state.x2)
        gsl_vector_free(state.dx1)
        gsl_vector_free(state.x1)
        gsl_error('failed to allocate space for g0', 8)
        return 8
    state.g0 = gsl_vector_calloc(n)
    if state.g0 is None:
        gsl_vector_free(state.x0)
        gsl_vector_free(state.p)
        gsl_vector_free(state.x2)
        gsl_vector_free(state.dx1)
        gsl_vector_free(state.x1)
        gsl_error('failed to allocate space for g0', 8)
        return 8
    state.dx0 = gsl_vector_calloc(n)
    if state.dx0 is None:
        gsl_vector_free(state.g0)
        gsl_vector_free(state.x0)
        gsl_vector_free(state.p)
        gsl_vector_free(state.x2)
        gsl_vector_free(state.dx1)
        gsl_vector_free(state.x1)
        gsl_error('failed to allocate space for g0', 8)
        return 8
    state.dg0 = gsl_vector_calloc(n)
    if state.dg0 is None:
        gsl_vector_free(state.dx0)
        gsl_vector_free(state.g0)
        gsl_vector_free(state.x0)
        gsl_vector_free(state.p)
        gsl_vector_free(state.x2)
        gsl_vector_free(state.dx1)
        gsl_vector_free(state.x1)
        gsl_error('failed to allocate space for g0', 8)
        return 8
    return 0

def vector_bfgs_set(vstate, fdf, x, f, gradient, step_size, tol):
    state = _ps(vstate, vector_bfgs_state_t)
    state.iter = 0
    state.step = step_size
    state.max_step = step_size
    state.tol = tol
    fdf.fdf(x, fdf.params, f, gradient)
    gsl_vector_memcpy(state.x0, x)
    gsl_vector_memcpy(state.p, gradient)
    gsl_vector_memcpy(state.g0, gradient)
    gnorm = gsl_blas_dnrm2(gradient)
    state.pnorm = gnorm
    state.g0norm = gnorm
    return 0

def vector_bfgs_free(vstate):
    state = _ps(vstate, vector_bfgs_state_t)
    gsl_vector_free(state.dg0)
    gsl_vector_free(state.dx0)
    gsl_vector_free(state.g0)
    gsl_vector_free(state.x0)
    gsl_vector_free(state.p)
    gsl_vector_free(state.x2)
    gsl_vector_free(state.dx1)
    gsl_vector_free(state.x1)

def vector_bfgs_restart(vstate):
    state = _ps(vstate, vector_bfgs_state_t)
    state.iter = 0
    return 0

def vector_bfgs_iterate(vstate, fdf, x, f, gradient, dx):
    state = _ps(vstate, vector_bfgs_state_t)
    x1 = state.x1
    dx1 = state.dx1
    x2 = state.x2
    p = state.p
    g0 = state.g0
    x0 = state.x0
    pnorm = state.pnorm
    g0norm = state.g0norm
    fa = f[0][f[1]]
    fb = [0.0]
    stepa = 0.0
    stepb = [0.0]
    stepc = state.step
    tol = state.tol
    g1norm = [0.0]
    pg = [0.0]
    if pnorm == 0.0 or g0norm == 0.0:
        gsl_vector_set_zero(dx)
        return 27
    gsl_blas_ddot(p, gradient, (pg, 0))
    dir = 1.0 if pg[0] >= 0.0 else -1.0
    take_step(x, p, stepc, dir / pnorm if pnorm else _fdiv(dir, pnorm), x1, dx)
    fc = fdf.f(x1, fdf.params)
    if fc < fa:
        state.step = stepc * 2.0
        f[0][f[1]] = fc
        gsl_vector_memcpy(x, x1)
        fdf.df(x1, fdf.params, gradient)
        return 0
    intermediate_point(fdf, x, p, dir / pnorm if pnorm else _fdiv(dir, pnorm), pg[0], stepa, stepc, fa, fc, x1, dx1, gradient, (stepb, 0), (fb, 0))
    if stepb[0] == 0.0:
        return 27
    minimize(fdf, x, p, dir / pnorm if pnorm else _fdiv(dir, pnorm), stepa, stepb[0], stepc, fa, fb[0], fc, tol, x1, dx1, x2, dx, gradient, (_Field(state, 'step'), 0), f, (g1norm, 0))
    gsl_vector_memcpy(x, x2)
    state.iter = (state.iter + 1 & 18446744073709551615) % x.size
    if state.iter == 0:
        gsl_vector_memcpy(p, gradient)
        state.pnorm = g1norm[0]
    else:
        dx0 = state.dx0
        dg0 = state.dg0
        dxg = [0.0]
        dgg = [0.0]
        dxdg = [0.0]
        gsl_vector_memcpy(dx0, x)
        gsl_blas_daxpy(-1.0, x0, dx0)
        gsl_vector_memcpy(dg0, gradient)
        gsl_blas_daxpy(-1.0, g0, dg0)
        gsl_blas_ddot(dx0, gradient, (dxg, 0))
        gsl_blas_ddot(dg0, gradient, (dgg, 0))
        gsl_blas_ddot(dx0, dg0, (dxdg, 0))
        dgnorm = gsl_blas_dnrm2(dg0)
        if dxdg[0] != 0.0:
            B = dxg[0] / dxdg[0] if dxdg[0] else _fdiv(dxg[0], dxdg[0])
            A = -(1.0 + (dgnorm * dgnorm / dxdg[0] if dxdg[0] else _fdiv(dgnorm * dgnorm, dxdg[0]))) * B + (dgg[0] / dxdg[0] if dxdg[0] else _fdiv(dgg[0], dxdg[0]))
        else:
            B = 0.0
            A = 0.0
        gsl_vector_memcpy(p, gradient)
        gsl_blas_daxpy(-A, dx0, p)
        gsl_blas_daxpy(-B, dg0, p)
        state.pnorm = gsl_blas_dnrm2(p)
    gsl_vector_memcpy(g0, gradient)
    gsl_vector_memcpy(x0, x)
    state.g0norm = gsl_blas_dnrm2(g0)
    return 0
vector_bfgs_type = gsl_multimin_fdfminimizer_type('vector_bfgs', 112, vector_bfgs_alloc, vector_bfgs_set, vector_bfgs_iterate, vector_bfgs_restart, vector_bfgs_free)
gsl_multimin_fdfminimizer_vector_bfgs = vector_bfgs_type
from ..blas.blas import gsl_blas_daxpy, gsl_blas_ddot, gsl_blas_dnrm2
from .._err import gsl_error
from ..vector.init import gsl_vector_calloc, gsl_vector_free, gsl_vector_set_zero
from ..vector.prop import gsl_vector_equal
from ..vector.copy import gsl_vector_memcpy
