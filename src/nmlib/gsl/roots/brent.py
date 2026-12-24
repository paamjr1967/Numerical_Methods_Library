"""Translated from roots/brent.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 Reid Priedhorsky, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _fdiv, _ps
from .._types import gsl_root_fsolver_type

class brent_state_t(_Struct):
    __slots__ = ('a', 'b', 'c', 'd', 'e', 'fa', 'fb', 'fc')

    def __init__(self, a=0.0, b=0.0, c=0.0, d=0.0, e=0.0, fa=0.0, fb=0.0, fc=0.0):
        self.a = a
        self.b = b
        self.c = c
        self.d = d
        self.e = e
        self.fa = fa
        self.fb = fb
        self.fc = fc

    def copy(self):
        return brent_state_t(self.a, self.b, self.c, self.d, self.e, self.fa, self.fb, self.fc)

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

def brent_init(vstate, f, root, x_lower, x_upper):
    state = _ps(vstate, brent_state_t)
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
    state.a = x_lower
    state.fa = f_lower[0]
    state.b = x_upper
    state.fb = f_upper[0]
    state.c = x_upper
    state.fc = f_upper[0]
    state.d = x_upper - x_lower
    state.e = x_upper - x_lower
    if f_lower[0] < 0.0 and f_upper[0] < 0.0 or (f_lower[0] > 0.0 and f_upper[0] > 0.0):
        gsl_error('endpoints do not straddle y=0', 4)
        return 4
    return 0

def brent_iterate(vstate, f, root, x_lower, x_upper):
    state = _ps(vstate, brent_state_t)
    ac_equal = 0
    a = state.a
    b = state.b
    c = state.c
    fa = state.fa
    fb = [state.fb]
    fc = state.fc
    d = state.d
    e = state.e
    if fb[0] < 0.0 and fc < 0.0 or (fb[0] > 0.0 and fc > 0.0):
        ac_equal = 1
        c = a
        fc = fa
        d = b - a
        e = b - a
    if abs(fc) < abs(fb[0]):
        ac_equal = 1
        a = b
        b = c
        c = a
        fa = fb[0]
        fb[0] = fc
        fc = fa
    tol = 1.1102230246251565e-16 * abs(b)
    m = half_diff(b, c)
    if fb[0] == 0.0:
        root[0][root[1]] = b
        x_lower[0][x_lower[1]] = b
        x_upper[0][x_upper[1]] = b
        return 0
    if abs(m) <= tol:
        root[0][root[1]] = b
        if b < c:
            x_lower[0][x_lower[1]] = b
            x_upper[0][x_upper[1]] = c
        else:
            x_lower[0][x_lower[1]] = c
            x_upper[0][x_upper[1]] = b
        return 0
    if abs(e) < tol or abs(fa) <= abs(fb[0]):
        d = m
        e = m
    else:
        s = fb[0] / fa if fa else _fdiv(fb[0], fa)
        if ac_equal:
            p = 2.0 * m * s
            q = 1.0 - s
        else:
            q = fa / fc if fc else _fdiv(fa, fc)
            r = fb[0] / fc if fc else _fdiv(fb[0], fc)
            p = s * (2.0 * m * q * (q - r) - (b - a) * (r - 1.0))
            q = (q - 1.0) * (r - 1.0) * (s - 1.0)
        if p > 0.0:
            q = -q
        else:
            p = -p
        if 2.0 * p < (3.0 * m * q - abs(tol * q) if 3.0 * m * q - abs(tol * q) < abs(e * q) else abs(e * q)):
            e = d
            d = p / q if q else _fdiv(p, q)
        else:
            d = m
            e = m
    a = b
    fa = fb[0]
    if abs(d) > tol:
        b += d
    else:
        b += tol if m > 0.0 else -tol
    fb[0] = f.function(b, f.params)
    if not gsl_finite(fb[0]):
        gsl_error('function value is not finite', 9)
        return 9
    state.a = a
    state.b = b
    state.c = c
    state.d = d
    state.e = e
    state.fa = fa
    state.fb = fb[0]
    state.fc = fc
    root[0][root[1]] = b
    if fb[0] < 0.0 and fc < 0.0 or (fb[0] > 0.0 and fc > 0.0):
        c = a
    if b < c:
        x_lower[0][x_lower[1]] = b
        x_upper[0][x_upper[1]] = c
    else:
        x_lower[0][x_lower[1]] = c
        x_upper[0][x_upper[1]] = b
    return 0
brent_type = gsl_root_fsolver_type('brent', 64, brent_init, brent_iterate)
gsl_root_fsolver_brent = brent_type
from .._err import gsl_error
from ..sys.infnan import gsl_finite, gsl_isnan
