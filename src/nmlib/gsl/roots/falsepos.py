"""Translated from roots/falsepos.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 Reid Priedhorsky, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _fdiv, _ps
from .._types import gsl_root_fsolver_type

class falsepos_state_t(_Struct):
    __slots__ = ('f_lower', 'f_upper', 'g_lower', 'g_upper', 'side', 'w_max', 'bisect')

    def __init__(self, f_lower=0.0, f_upper=0.0, g_lower=0.0, g_upper=0.0, side=0, w_max=0.0, bisect=0):
        self.f_lower = f_lower
        self.f_upper = f_upper
        self.g_lower = g_lower
        self.g_upper = g_upper
        self.side = side
        self.w_max = w_max
        self.bisect = bisect

    def copy(self):
        return falsepos_state_t(self.f_lower, self.f_upper, self.g_lower, self.g_upper, self.side, self.w_max, self.bisect)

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

def falsepos_init(vstate, f, root, x_lower, x_upper):
    state = _ps(vstate, falsepos_state_t)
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
    state.g_lower = f_lower[0]
    state.g_upper = f_upper[0]
    state.side = 0
    state.w_max = half_diff(x_lower, x_upper)
    state.bisect = 0
    if f_lower[0] < 0.0 and f_upper[0] < 0.0 or (f_lower[0] > 0.0 and f_upper[0] > 0.0):
        gsl_error('endpoints do not straddle y=0', 4)
        return 4
    return 0

def falsepos_iterate(vstate, f, root, x_lower, x_upper):
    state = _ps(vstate, falsepos_state_t)
    f_linear = [0.0]
    x_left = x_lower[0][x_lower[1]]
    x_right = x_upper[0][x_upper[1]]
    f_lower = state.f_lower
    f_upper = state.f_upper
    g_lower = state.g_lower
    g_upper = state.g_upper
    if f_lower == 0.0:
        root[0][root[1]] = x_left
        x_upper[0][x_upper[1]] = x_left
        return 0
    if f_upper == 0.0:
        root[0][root[1]] = x_right
        x_lower[0][x_lower[1]] = x_right
        return 0
    if state.bisect:
        x_linear = midpoint(x_left, x_right)
    else:
        x_linear = x_right + _fdiv(g_upper, g_upper - g_lower) * (x_left - x_right)
        x_linear = interior_point(x_linear, x_left, x_right)
    f_linear[0] = f.function(x_linear, f.params)
    if not gsl_finite(f_linear[0]):
        gsl_error('function value is not finite', 9)
        return 9
    if f_linear[0] == 0.0:
        root[0][root[1]] = x_linear
        x_lower[0][x_lower[1]] = x_linear
        x_upper[0][x_upper[1]] = x_linear
        return 0
    if f_lower > 0.0 and f_linear[0] < 0.0 or (f_lower < 0.0 and f_linear[0] > 0.0):
        if state.side == 1:
            m = 1.0 - (f_linear[0] / f_upper if f_upper else _fdiv(f_linear[0], f_upper))
            state.g_lower = g_lower * (m if m > 0.0 else 0.5)
        x_upper[0][x_upper[1]] = x_linear
        state.f_upper = f_linear[0]
        state.g_upper = f_linear[0]
        state.side = 1
    else:
        if state.side == -1:
            m = 1.0 - (f_linear[0] / f_lower if f_lower else _fdiv(f_linear[0], f_lower))
            state.g_upper = g_upper * (m if m > 0.0 else 0.5)
        x_lower[0][x_lower[1]] = x_linear
        state.f_lower = f_linear[0]
        state.g_lower = f_linear[0]
        state.side = -1
    state.w_max *= 0.7071067811865476
    state.bisect = 0.5 * half_diff(x_lower[0][x_lower[1]], x_upper[0][x_upper[1]]) > state.w_max
    root[0][root[1]] = x_lower[0][x_lower[1]] if abs(state.f_lower) < abs(state.f_upper) else x_upper[0][x_upper[1]]
    return 0
falsepos_type = gsl_root_fsolver_type('falsepos', 56, falsepos_init, falsepos_iterate)
gsl_root_fsolver_falsepos = falsepos_type
from .._err import gsl_error
from ..sys.infnan import gsl_finite, gsl_isnan
