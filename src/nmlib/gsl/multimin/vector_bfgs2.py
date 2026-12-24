"""Translated from multimin/vector_bfgs2.c of the GNU Scientific Library 2.9.
Copyright (C) 2007, 2009 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _Field, _Struct, _fdiv, _nan, _ps
from .._types import gsl_function_fdf_struct, gsl_multimin_fdfminimizer_type

class wrapper_t(_Struct):
    __slots__ = ('fdf_linear', 'fdf', 'x', 'g', 'p', 'f_alpha', 'df_alpha', 'x_alpha', 'g_alpha', 'f_cache_key', 'df_cache_key', 'x_cache_key', 'g_cache_key')

    def __init__(self, fdf_linear=None, fdf=None, x=None, g=None, p=None, f_alpha=0.0, df_alpha=0.0, x_alpha=None, g_alpha=None, f_cache_key=0.0, df_cache_key=0.0, x_cache_key=0.0, g_cache_key=0.0):
        self.fdf_linear = gsl_function_fdf_struct() if fdf_linear is None else fdf_linear
        self.fdf = fdf
        self.x = x
        self.g = g
        self.p = p
        self.f_alpha = f_alpha
        self.df_alpha = df_alpha
        self.x_alpha = x_alpha
        self.g_alpha = g_alpha
        self.f_cache_key = f_cache_key
        self.df_cache_key = df_cache_key
        self.x_cache_key = x_cache_key
        self.g_cache_key = g_cache_key

    def copy(self):
        return wrapper_t(self.fdf_linear.copy(), self.fdf, self.x, self.g, self.p, self.f_alpha, self.df_alpha, self.x_alpha, self.g_alpha, self.f_cache_key, self.df_cache_key, self.x_cache_key, self.g_cache_key)

class vector_bfgs2_state_t(_Struct):
    __slots__ = ('iter', 'step', 'g0norm', 'pnorm', 'delta_f', 'fp0', 'x0', 'g0', 'p', 'dx0', 'dg0', 'x_alpha', 'g_alpha', 'wrap', 'rho', 'sigma', 'tau1', 'tau2', 'tau3', 'order')

    def __init__(self, iter=0, step=0.0, g0norm=0.0, pnorm=0.0, delta_f=0.0, fp0=0.0, x0=None, g0=None, p=None, dx0=None, dg0=None, x_alpha=None, g_alpha=None, wrap=None, rho=0.0, sigma=0.0, tau1=0.0, tau2=0.0, tau3=0.0, order=0):
        self.iter = iter
        self.step = step
        self.g0norm = g0norm
        self.pnorm = pnorm
        self.delta_f = delta_f
        self.fp0 = fp0
        self.x0 = x0
        self.g0 = g0
        self.p = p
        self.dx0 = dx0
        self.dg0 = dg0
        self.x_alpha = x_alpha
        self.g_alpha = g_alpha
        self.wrap = wrapper_t() if wrap is None else wrap
        self.rho = rho
        self.sigma = sigma
        self.tau1 = tau1
        self.tau2 = tau2
        self.tau3 = tau3
        self.order = order

    def copy(self):
        return vector_bfgs2_state_t(self.iter, self.step, self.g0norm, self.pnorm, self.delta_f, self.fp0, self.x0, self.g0, self.p, self.dx0, self.dg0, self.x_alpha, self.g_alpha, self.wrap.copy(), self.rho, self.sigma, self.tau1, self.tau2, self.tau3, self.order)

def interp_quad(f0, fp0, f1, zl, zh):
    fl = f0 + zl * (fp0 + zl * (f1 - f0 - fp0))
    fh = f0 + zh * (fp0 + zh * (f1 - f0 - fp0))
    c = 2.0 * (f1 - f0 - fp0)
    zmin = zl
    fmin_1 = fl
    if fh < fmin_1:
        zmin = zh
        fmin_1 = fh
    if c > 0.0:
        z = -fp0 / c if c else _fdiv(-fp0, c)
        if z > zl and z < zh:
            f = f0 + z * (fp0 + z * (f1 - f0 - fp0))
            if f < fmin_1:
                zmin = z
                fmin_1 = f
    return zmin

def cubic(c0, c1, c2, c3, z):
    return c0 + z * (c1 + z * (c2 + z * c3))

def check_extremum(c0, c1, c2, c3, z, zmin, fmin):
    y = cubic(c0, c1, c2, c3, z)
    if y < fmin[0][fmin[1]]:
        zmin[0][zmin[1]] = z
        fmin[0][fmin[1]] = y

def interp_cubic(f0, fp0, f1, fp1, zl, zh):
    eta = 3.0 * (f1 - f0) - 2.0 * fp0 - fp1
    xi = fp0 + fp1 - 2.0 * (f1 - f0)
    c0 = f0
    c1 = fp0
    c2 = eta
    c3 = xi
    zmin = [0.0]
    fmin_1 = [0.0]
    z0 = [0.0]
    z1 = [0.0]
    zmin[0] = zl
    fmin_1[0] = cubic(c0, c1, c2, c3, zl)
    check_extremum(c0, c1, c2, c3, zh, (zmin, 0), (fmin_1, 0))
    n = gsl_poly_solve_quadratic(3.0 * c3, 2.0 * c2, c1, (z0, 0), (z1, 0))
    if n == 2:
        if z0[0] > zl and z0[0] < zh:
            check_extremum(c0, c1, c2, c3, z0[0], (zmin, 0), (fmin_1, 0))
        if z1[0] > zl and z1[0] < zh:
            check_extremum(c0, c1, c2, c3, z1[0], (zmin, 0), (fmin_1, 0))
    elif n == 1:
        if z0[0] > zl and z0[0] < zh:
            check_extremum(c0, c1, c2, c3, z0[0], (zmin, 0), (fmin_1, 0))
    return zmin[0]

def interpolate(a, fa, fpa, b, fb, fpb, xmin, xmax, order):
    zmin = _fdiv(xmin - a, b - a)
    zmax = _fdiv(xmax - a, b - a)
    if zmin > zmax:
        tmp = zmin
        zmin = zmax
        zmax = tmp
    if order > 2 and gsl_finite(fpb):
        z = interp_cubic(fa, fpa * (b - a), fb, fpb * (b - a), zmin, zmax)
    else:
        z = interp_quad(fa, fpa * (b - a), fb, zmin, zmax)
    alpha = a + z * (b - a)
    return alpha

def minimize(fn, rho, sigma, tau1, tau2, tau3, order, alpha1, alpha_new):
    f0 = [0.0]
    fp0 = [0.0]
    alpha = alpha1
    alpha_prev = 0.0
    bracket_iters = 100
    section_iters = 100
    i = 0
    fn.fdf(0.0, fn.params, (f0, 0), (fp0, 0))
    falpha_prev = f0[0]
    fpalpha_prev = fp0[0]
    a = 0.0
    b = alpha
    fa = f0[0]
    fb = 0.0
    fpa = fp0[0]
    fpb = 0.0
    while (i := (i + 1)) - 1 < bracket_iters:
        falpha = fn.f(alpha, fn.params)
        if falpha > f0[0] + alpha * rho * fp0[0] or falpha >= falpha_prev:
            a = alpha_prev
            fa = falpha_prev
            fpa = fpalpha_prev
            b = alpha
            fb = falpha
            fpb = _nan
            break
        fpalpha = fn.df(alpha, fn.params)
        if abs(fpalpha) <= -sigma * fp0[0]:
            alpha_new[0][alpha_new[1]] = alpha
            return 0
        if fpalpha >= 0.0:
            a = alpha
            fa = falpha
            fpa = fpalpha
            b = alpha_prev
            fb = falpha_prev
            fpb = fpalpha_prev
            break
        delta = alpha - alpha_prev
        lower = alpha + delta
        upper = alpha + tau1 * delta
        alpha_next = interpolate(alpha_prev, falpha_prev, fpalpha_prev, alpha, falpha, fpalpha, lower, upper, order)
        alpha_prev = alpha
        falpha_prev = falpha
        fpalpha_prev = fpalpha
        alpha = alpha_next
    while (i := (i + 1)) - 1 < section_iters:
        delta = b - a
        lower = a + tau2 * delta
        upper = b - tau3 * delta
        alpha = interpolate(a, fa, fpa, b, fb, fpb, lower, upper, order)
        falpha = fn.f(alpha, fn.params)
        if (a - alpha) * fpa <= 2.220446049250313e-16:
            return 27
        if falpha > f0[0] + rho * alpha * fp0[0] or falpha >= fa:
            b = alpha
            fb = falpha
            fpb = _nan
        else:
            fpalpha = fn.df(alpha, fn.params)
            if abs(fpalpha) <= -sigma * fp0[0]:
                alpha_new[0][alpha_new[1]] = alpha
                return 0
            if b - a >= 0.0 and fpalpha >= 0.0 or (b - a <= 0.0 and fpalpha <= 0.0):
                b = a
                fb = fa
                fpb = fpa
                a = alpha
                fa = falpha
                fpa = fpalpha
            else:
                a = alpha
                fa = falpha
                fpa = fpalpha
    return 0

def moveto(alpha, w):
    if alpha == w.x_cache_key:
        return
    gsl_vector_memcpy(w.x_alpha, w.x)
    gsl_blas_daxpy(alpha, w.p, w.x_alpha)
    w.x_cache_key = alpha

def slope(w):
    df = [0.0]
    gsl_blas_ddot(w.g_alpha, w.p, (df, 0))
    return df[0]

def wrap_f(alpha, params):
    w = _ps(params, wrapper_t)
    if alpha == w.f_cache_key:
        return w.f_alpha
    moveto(alpha, w)
    w.f_alpha = w.fdf.f(w.x_alpha, w.fdf.params)
    w.f_cache_key = alpha
    return w.f_alpha

def wrap_df(alpha, params):
    w = _ps(params, wrapper_t)
    if alpha == w.df_cache_key:
        return w.df_alpha
    moveto(alpha, w)
    if alpha != w.g_cache_key:
        w.fdf.df(w.x_alpha, w.fdf.params, w.g_alpha)
        w.g_cache_key = alpha
    w.df_alpha = slope(w)
    w.df_cache_key = alpha
    return w.df_alpha

def wrap_fdf(alpha, params, f, df):
    w = _ps(params, wrapper_t)
    if alpha == w.f_cache_key and alpha == w.df_cache_key:
        f[0][f[1]] = w.f_alpha
        df[0][df[1]] = w.df_alpha
        return
    if alpha == w.f_cache_key or alpha == w.df_cache_key:
        f[0][f[1]] = wrap_f(alpha, params)
        df[0][df[1]] = wrap_df(alpha, params)
        return
    moveto(alpha, w)
    w.fdf.fdf(w.x_alpha, w.fdf.params, (_Field(w, 'f_alpha'), 0), w.g_alpha)
    w.f_cache_key = alpha
    w.g_cache_key = alpha
    w.df_alpha = slope(w)
    w.df_cache_key = alpha
    f[0][f[1]] = w.f_alpha
    df[0][df[1]] = w.df_alpha

def prepare_wrapper(w, fdf, x, f, g, p, x_alpha, g_alpha):
    w.fdf_linear.f = wrap_f
    w.fdf_linear.df = wrap_df
    w.fdf_linear.fdf = wrap_fdf
    w.fdf_linear.params = w
    w.fdf = fdf
    w.x = x
    w.g = g
    w.p = p
    w.x_alpha = x_alpha
    w.g_alpha = g_alpha
    gsl_vector_memcpy(w.x_alpha, w.x)
    w.x_cache_key = 0.0
    w.f_alpha = f
    w.f_cache_key = 0.0
    gsl_vector_memcpy(w.g_alpha, w.g)
    w.g_cache_key = 0.0
    w.df_alpha = slope(w)
    w.df_cache_key = 0.0

def update_position(w, alpha, x, f, g):
    f_alpha = [0.0]
    df_alpha = [0.0]
    wrap_fdf(alpha, w, (f_alpha, 0), (df_alpha, 0))
    f[0][f[1]] = w.f_alpha
    gsl_vector_memcpy(x, w.x_alpha)
    gsl_vector_memcpy(g, w.g_alpha)

def change_direction(w):
    gsl_vector_memcpy(w.x_alpha, w.x)
    w.x_cache_key = 0.0
    w.f_cache_key = 0.0
    gsl_vector_memcpy(w.g_alpha, w.g)
    w.g_cache_key = 0.0
    w.df_alpha = slope(w)
    w.df_cache_key = 0.0

def vector_bfgs2_alloc(vstate, n):
    state = _ps(vstate, vector_bfgs2_state_t)
    state.p = gsl_vector_calloc(n)
    if state.p is None:
        gsl_error('failed to allocate space for p', 8)
        return 8
    state.x0 = gsl_vector_calloc(n)
    if state.x0 is None:
        gsl_vector_free(state.p)
        gsl_error('failed to allocate space for g0', 8)
        return 8
    state.g0 = gsl_vector_calloc(n)
    if state.g0 is None:
        gsl_vector_free(state.x0)
        gsl_vector_free(state.p)
        gsl_error('failed to allocate space for g0', 8)
        return 8
    state.dx0 = gsl_vector_calloc(n)
    if state.dx0 is None:
        gsl_vector_free(state.g0)
        gsl_vector_free(state.x0)
        gsl_vector_free(state.p)
        gsl_error('failed to allocate space for g0', 8)
        return 8
    state.dg0 = gsl_vector_calloc(n)
    if state.dg0 is None:
        gsl_vector_free(state.dx0)
        gsl_vector_free(state.g0)
        gsl_vector_free(state.x0)
        gsl_vector_free(state.p)
        gsl_error('failed to allocate space for g0', 8)
        return 8
    state.x_alpha = gsl_vector_calloc(n)
    if state.x_alpha is None:
        gsl_vector_free(state.dg0)
        gsl_vector_free(state.dx0)
        gsl_vector_free(state.g0)
        gsl_vector_free(state.x0)
        gsl_vector_free(state.p)
        gsl_error('failed to allocate space for g0', 8)
        return 8
    state.g_alpha = gsl_vector_calloc(n)
    if state.g_alpha is None:
        gsl_vector_free(state.x_alpha)
        gsl_vector_free(state.dg0)
        gsl_vector_free(state.dx0)
        gsl_vector_free(state.g0)
        gsl_vector_free(state.x0)
        gsl_vector_free(state.p)
        gsl_error('failed to allocate space for g0', 8)
        return 8
    return 0

def vector_bfgs2_set(vstate, fdf, x, f, gradient, step_size, tol):
    state = _ps(vstate, vector_bfgs2_state_t)
    state.iter = 0
    state.step = step_size
    state.delta_f = 0.0
    fdf.fdf(x, fdf.params, f, gradient)
    gsl_vector_memcpy(state.x0, x)
    gsl_vector_memcpy(state.g0, gradient)
    state.g0norm = gsl_blas_dnrm2(state.g0)
    gsl_vector_memcpy(state.p, gradient)
    gsl_blas_dscal(-1.0 / state.g0norm if state.g0norm else _fdiv(-1.0, state.g0norm), state.p)
    state.pnorm = gsl_blas_dnrm2(state.p)
    state.fp0 = -state.g0norm
    prepare_wrapper(state.wrap, fdf, state.x0, f[0][f[1]], state.g0, state.p, state.x_alpha, state.g_alpha)
    state.rho = 0.01
    state.sigma = tol
    state.tau1 = 9.0
    state.tau2 = 0.05
    state.tau3 = 0.5
    state.order = 3
    return 0

def vector_bfgs2_free(vstate):
    state = _ps(vstate, vector_bfgs2_state_t)
    gsl_vector_free(state.x_alpha)
    gsl_vector_free(state.g_alpha)
    gsl_vector_free(state.dg0)
    gsl_vector_free(state.dx0)
    gsl_vector_free(state.g0)
    gsl_vector_free(state.x0)
    gsl_vector_free(state.p)

def vector_bfgs2_restart(vstate):
    state = _ps(vstate, vector_bfgs2_state_t)
    state.iter = 0
    return 0

def vector_bfgs2_iterate(vstate, fdf, x, f, gradient, dx):
    state = _ps(vstate, vector_bfgs2_state_t)
    alpha = [0.0]
    x0 = state.x0
    g0 = state.g0
    p = state.p
    g0norm = state.g0norm
    pnorm = state.pnorm
    delta_f = state.delta_f
    pg = [0.0]
    f0 = f[0][f[1]]
    if (pnorm == 0.0 or g0norm == 0.0) or state.fp0 == 0.0:
        gsl_vector_set_zero(dx)
        return 27
    if delta_f < 0.0:
        del_ = -delta_f if -delta_f > 2.220446049250313e-15 * abs(f0) else 2.220446049250313e-15 * abs(f0)
        alpha1 = 1.0 if 1.0 < _fdiv(2.0 * del_, -state.fp0) else _fdiv(2.0 * del_, -state.fp0)
    else:
        alpha1 = abs(state.step)
    status = minimize(state.wrap.fdf_linear, state.rho, state.sigma, state.tau1, state.tau2, state.tau3, state.order, alpha1, (alpha, 0))
    if status != 0:
        return status
    update_position(state.wrap, alpha[0], x, f, gradient)
    state.delta_f = f[0][f[1]] - f0
    dx0 = state.dx0
    dg0 = state.dg0
    dxg = [0.0]
    dgg = [0.0]
    dxdg = [0.0]
    gsl_vector_memcpy(dx0, x)
    gsl_blas_daxpy(-1.0, x0, dx0)
    gsl_vector_memcpy(dx, dx0)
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
    gsl_vector_memcpy(g0, gradient)
    gsl_vector_memcpy(x0, x)
    state.g0norm = gsl_blas_dnrm2(g0)
    state.pnorm = gsl_blas_dnrm2(p)
    gsl_blas_ddot(p, gradient, (pg, 0))
    dir = -1.0 if pg[0] >= 0.0 else 1.0
    gsl_blas_dscal(dir / state.pnorm if state.pnorm else _fdiv(dir, state.pnorm), p)
    state.pnorm = gsl_blas_dnrm2(p)
    gsl_blas_ddot(p, g0, (_Field(state, 'fp0'), 0))
    change_direction(state.wrap)
    return 0
vector_bfgs2_type = gsl_multimin_fdfminimizer_type('vector_bfgs2', 280, vector_bfgs2_alloc, vector_bfgs2_set, vector_bfgs2_iterate, vector_bfgs2_restart, vector_bfgs2_free)
gsl_multimin_fdfminimizer_vector_bfgs2 = vector_bfgs2_type
from ..blas.blas import gsl_blas_daxpy, gsl_blas_ddot, gsl_blas_dnrm2, gsl_blas_dscal
from .._err import gsl_error
from ..sys.infnan import gsl_finite
from ..poly.solve_quadratic import gsl_poly_solve_quadratic
from ..vector.init import gsl_vector_calloc, gsl_vector_free, gsl_vector_set_zero
from ..vector.copy import gsl_vector_memcpy
