"""Translated from roots/bisection.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 Reid Priedhorsky, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _ps
from .._types import gsl_root_fsolver_type

class bisection_state_t(_Struct):
    __slots__ = ('f_lower', 'f_upper')

    def __init__(self, f_lower=0.0, f_upper=0.0):
        self.f_lower = f_lower
        self.f_upper = f_upper

    def copy(self):
        return bisection_state_t(self.f_lower, self.f_upper)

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

def bisection_init(vstate, f, root, x_lower, x_upper):
    state = _ps(vstate, bisection_state_t)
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
    if f_lower[0] < 0.0 and f_upper[0] < 0.0 or (f_lower[0] > 0.0 and f_upper[0] > 0.0):
        gsl_error('endpoints do not straddle y=0', 4)
        return 4
    return 0

def bisection_iterate(vstate, f, root, x_lower, x_upper):
    state = _ps(vstate, bisection_state_t)
    f_bisect = [0.0]
    x_left = x_lower[0][x_lower[1]]
    x_right = x_upper[0][x_upper[1]]
    f_lower = state.f_lower
    f_upper = state.f_upper
    if f_lower == 0.0:
        root[0][root[1]] = x_left
        x_upper[0][x_upper[1]] = x_left
        return 0
    if f_upper == 0.0:
        root[0][root[1]] = x_right
        x_lower[0][x_lower[1]] = x_right
        return 0
    x_bisect = midpoint(x_left, x_right)
    f_bisect[0] = f.function(x_bisect, f.params)
    if not gsl_finite(f_bisect[0]):
        gsl_error('function value is not finite', 9)
        return 9
    if f_bisect[0] == 0.0:
        root[0][root[1]] = x_bisect
        x_lower[0][x_lower[1]] = x_bisect
        x_upper[0][x_upper[1]] = x_bisect
        return 0
    if f_lower > 0.0 and f_bisect[0] < 0.0 or (f_lower < 0.0 and f_bisect[0] > 0.0):
        root[0][root[1]] = midpoint(x_left, x_bisect)
        x_upper[0][x_upper[1]] = x_bisect
        state.f_upper = f_bisect[0]
    else:
        root[0][root[1]] = midpoint(x_bisect, x_right)
        x_lower[0][x_lower[1]] = x_bisect
        state.f_lower = f_bisect[0]
    return 0
bisection_type = gsl_root_fsolver_type('bisection', 16, bisection_init, bisection_iterate)
gsl_root_fsolver_bisection = bisection_type
from .._err import gsl_error
from ..sys.infnan import gsl_finite, gsl_isnan
