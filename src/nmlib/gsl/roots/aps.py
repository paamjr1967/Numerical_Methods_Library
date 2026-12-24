"""Translated from roots/aps.c of the GNU Scientific Library 2.9.
Copyright (C) 2026 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _fdiv, _ps
from .._types import gsl_root_fsolver_type

class aps_state_t(_Struct):
    __slots__ = ('f_lower', 'f_upper', 'd', 'f_d', 'e', 'f_e', 'f_tol', 'w_max', 'step', 'resume', 'first')

    def __init__(self, f_lower=0.0, f_upper=0.0, d=0.0, f_d=0.0, e=0.0, f_e=0.0, f_tol=0.0, w_max=0.0, step=0, resume=0, first=0):
        self.f_lower = f_lower
        self.f_upper = f_upper
        self.d = d
        self.f_d = f_d
        self.e = e
        self.f_e = f_e
        self.f_tol = f_tol
        self.w_max = w_max
        self.step = step
        self.resume = resume
        self.first = first

    def copy(self):
        return aps_state_t(self.f_lower, self.f_upper, self.d, self.f_d, self.e, self.f_e, self.f_tol, self.w_max, self.step, self.resume, self.first)

def midpoint(a, b):
    m = 0.5 * (a + b)
    return m if gsl_finite(m) else 0.5 * a + 0.5 * b

def half_diff(a, b):
    h = 0.5 * (b - a)
    return h if gsl_finite(h) else 0.5 * b - 0.5 * a

def interior_point(c, a, b):
    delta = 4.440892098500626e-16 * (abs(a) if abs(a) > abs(b) else abs(b))
    if half_diff(a, b) <= delta or gsl_isnan(c):
        return midpoint(a, b)
    elif c < a + delta:
        return a + delta
    elif c > b - delta:
        return b - delta
    return c

def newton_quadratic(a, b, d, fa, fb, fd, k):
    B = _fdiv(fb - fa, b - a)
    A = _fdiv(_fdiv(fd - fb, d - b) - B, d - a)
    secant = a - (fa / B if B else _fdiv(fa, B))
    if A == 0.0 or not gsl_finite(A):
        return secant
    r = a if A * fa > 0.0 else b
    for i in range(k):
        p = fa + (B + A * (r - b)) * (r - a)
        dp = B + A * (2.0 * r - a - b)
        if dp == 0.0:
            return secant
        r -= p / dp if dp else _fdiv(p, dp)
    if not (r > a and r < b):
        return secant
    return r

def inverse_cubic(a, b, d, e, fa, fb, fd, fe):
    q11 = _fdiv((d - e) * fd, fe - fd)
    q21 = _fdiv((b - d) * fb, fd - fb)
    q31 = _fdiv((a - b) * fa, fb - fa)
    d21 = _fdiv((b - d) * fd, fd - fb)
    d31 = _fdiv((a - b) * fb, fb - fa)
    q22 = _fdiv((d21 - q11) * fb, fe - fb)
    q32 = _fdiv((d31 - q21) * fa, fd - fa)
    d32 = _fdiv((d31 - q21) * fd, fd - fa)
    q33 = _fdiv((d32 - q22) * fa, fe - fa)
    return a + q31 + q32 + q33

def distinct(x, y, tol):
    return abs(x - y) > tol

def interpolate(state, a, b, k):
    fa = state.f_lower
    fb = state.f_upper
    fd = state.f_d
    fe = state.f_e
    tol = state.f_tol
    if (((((not state.first and distinct(fa, fb, tol)) and distinct(fa, fd, tol)) and distinct(fa, fe, tol)) and distinct(fb, fd, tol)) and distinct(fb, fe, tol)) and distinct(fd, fe, tol):
        c = inverse_cubic(a, b, state.d, state.e, fa, fb, fd, fe)
        if c > a and c < b:
            return c
    return newton_quadratic(a, b, state.d, fa, fb, fd, k)

def aps_init(vstate, f, root, x_lower, x_upper):
    state = _ps(vstate, aps_state_t)
    f_lower = [0.0]
    f_upper = [0.0]
    root[0][root[1]] = midpoint(x_lower, x_upper)
    f_lower[0] = f.function(x_lower, f.params)
    if not gsl_finite(f_lower[0]):
        gsl_error('function value is not finite', 9)
        return 9
    f_upper[0] = f.function(x_upper, f.params)
    if not gsl_finite(f_upper[0]):
        gsl_error('function value is not finite', 9)
        return 9
    state.f_lower = f_lower[0]
    state.f_upper = f_upper[0]
    state.d = x_upper
    state.f_d = f_upper[0]
    state.e = x_upper
    state.f_e = f_upper[0]
    state.f_tol = 7.105427357601002e-15 * (abs(f_lower[0]) if abs(f_lower[0]) > abs(f_upper[0]) else abs(f_upper[0]))
    state.w_max = half_diff(x_lower, x_upper)
    state.step = 0
    state.resume = 1
    state.first = 1
    if f_lower[0] < 0.0 and f_upper[0] < 0.0 or (f_lower[0] > 0.0 and f_upper[0] > 0.0):
        gsl_error('endpoints do not straddle y=0', 4)
        return 4
    return 0

def aps_iterate(vstate, f, root, x_lower, x_upper):
    state = _ps(vstate, aps_state_t)
    a = x_lower[0][x_lower[1]]
    b = x_upper[0][x_upper[1]]
    fa = state.f_lower
    fb = state.f_upper
    fc = [0.0]
    if fa == 0.0:
        root[0][root[1]] = a
        x_upper[0][x_upper[1]] = a
        return 0
    if fb == 0.0:
        root[0][root[1]] = b
        x_lower[0][x_lower[1]] = b
        return 0
    if state.step == 0:
        c = a - _fdiv(fa * (b - a), fb - fa)
        next = 1
    elif state.step == 1:
        c = interpolate(state, a, b, 2)
        state.first = 0
        state.e = state.d
        state.f_e = state.f_d
        next = 2
    elif state.step == 2:
        c = interpolate(state, a, b, 3)
        next = 3
    elif state.step == 3:
        u = a if abs(fa) < abs(fb) else b
        fu = fa if abs(fa) < abs(fb) else fb
        c = u - _fdiv(2.0 * fu * (b - a), fb - fa)
        if abs(c - u) > half_diff(a, b):
            c = a + half_diff(a, b)
        elif abs(c - u) <= 2.220446049250313e-16 * abs(u):
            v = b if u == a else a
            fv = fb if u == a else fa
            exp_u = [0]
            exp_v = [0]
            gsl_frexp(fu, (exp_u, 0))
            gsl_frexp(fv, (exp_v, 0))
            if exp_u[0] < exp_v[0] - 50:
                c = (31.0 * u + v) / 32.0
        state.e = state.d
        state.f_e = state.f_d
        next = 1
    else:
        c = a + half_diff(a, b)
        state.e = state.d
        state.f_e = state.f_d
        next = state.resume
    c = interior_point(c, a, b)
    fc[0] = f.function(c, f.params)
    if not gsl_finite(fc[0]):
        gsl_error('function value is not finite', 9)
        return 9
    if fc[0] == 0.0:
        root[0][root[1]] = c
        x_lower[0][x_lower[1]] = c
        x_upper[0][x_upper[1]] = c
        return 0
    if fa > 0.0 and fc[0] < 0.0 or (fa < 0.0 and fc[0] > 0.0):
        state.d = b
        state.f_d = fb
        x_upper[0][x_upper[1]] = c
        state.f_upper = fc[0]
    else:
        state.d = a
        state.f_d = fa
        x_lower[0][x_lower[1]] = c
        state.f_lower = fc[0]
    state.w_max *= 0.7071067811865476
    if state.step != 4 and 0.5 * half_diff(x_lower[0][x_lower[1]], x_upper[0][x_upper[1]]) > state.w_max:
        state.resume = next
        next = 4
    state.step = next
    root[0][root[1]] = x_lower[0][x_lower[1]] if abs(state.f_lower) < abs(state.f_upper) else x_upper[0][x_upper[1]]
    return 0
aps_type = gsl_root_fsolver_type('aps', 80, aps_init, aps_iterate)
gsl_root_fsolver_aps = aps_type
from .._err import gsl_error
from ..sys.infnan import gsl_finite, gsl_isnan
from ..sys.ldfrexp import gsl_frexp
