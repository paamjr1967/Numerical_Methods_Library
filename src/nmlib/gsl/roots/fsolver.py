"""Translated from roots/fsolver.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 Reid Priedhorsky, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _Field, _Mem
from .._types import gsl_root_fsolver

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

def gsl_root_fsolver_alloc(T):
    s = gsl_root_fsolver()
    if s is None:
        gsl_error('failed to allocate space for root solver struct', 8)
        return None
    s.state = _Mem(T.size)
    if s.state is None:
        gsl_error('failed to allocate space for root solver state', 8)
        return None
    s.type_ = T
    s.function = None
    return s

def gsl_root_fsolver_set(s, f, x_lower, x_upper):
    if x_lower > x_upper:
        gsl_error('invalid interval (lower > upper)', 4)
        return 4
    s.function = f
    s.root = midpoint(x_lower, x_upper)
    s.x_lower = x_lower
    s.x_upper = x_upper
    return s.type_.set_(s.state, s.function, (_Field(s, 'root'), 0), x_lower, x_upper)

def gsl_root_fsolver_iterate(s):
    return s.type_.iterate(s.state, s.function, (_Field(s, 'root'), 0), (_Field(s, 'x_lower'), 0), (_Field(s, 'x_upper'), 0))

def gsl_root_fsolver_free(s):
    if not s is not None:
        return

def gsl_root_fsolver_name(s):
    return s.type_.name

def gsl_root_fsolver_root(s):
    return s.root

def gsl_root_fsolver_x_lower(s):
    return s.x_lower

def gsl_root_fsolver_x_upper(s):
    return s.x_upper
from .._err import gsl_error
from ..sys.infnan import gsl_finite, gsl_isnan
