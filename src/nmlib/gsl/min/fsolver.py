"""Translated from min/fsolver.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _Field, _Mem
from .._types import gsl_min_fminimizer

def compute_f_values(f, x_minimum, f_minimum, x_lower, f_lower, x_upper, f_upper):
    f_lower[0][f_lower[1]] = f.function(x_lower, f.params)
    if not gsl_finite(f_lower[0][f_lower[1]]):
        gsl_error('computed function value is infinite or NaN', 9)
        return 9
    f_upper[0][f_upper[1]] = f.function(x_upper, f.params)
    if not gsl_finite(f_upper[0][f_upper[1]]):
        gsl_error('computed function value is infinite or NaN', 9)
        return 9
    f_minimum[0][f_minimum[1]] = f.function(x_minimum, f.params)
    if not gsl_finite(f_minimum[0][f_minimum[1]]):
        gsl_error('computed function value is infinite or NaN', 9)
        return 9
    return 0

def gsl_min_fminimizer_set(s, f, x_minimum, x_lower, x_upper):
    f_minimum = [0.0]
    f_lower = [0.0]
    f_upper = [0.0]
    status = compute_f_values(f, x_minimum, (f_minimum, 0), x_lower, (f_lower, 0), x_upper, (f_upper, 0))
    if status != 0:
        return status
    status = gsl_min_fminimizer_set_with_values(s, f, x_minimum, f_minimum[0], x_lower, f_lower[0], x_upper, f_upper[0])
    return status

def gsl_min_fminimizer_alloc(T):
    s = gsl_min_fminimizer()
    if s is None:
        gsl_error('failed to allocate space for minimizer struct', 8)
        return None
    s.state = _Mem(T.size)
    if s.state is None:
        gsl_error('failed to allocate space for minimizer state', 8)
        return None
    s.type_ = T
    s.function = None
    return s

def gsl_min_fminimizer_set_with_values(s, f, x_minimum, f_minimum, x_lower, f_lower, x_upper, f_upper):
    s.function = f
    s.x_minimum = x_minimum
    s.x_lower = x_lower
    s.x_upper = x_upper
    if x_lower > x_upper:
        gsl_error('invalid interval (lower > upper)', 4)
        return 4
    if x_minimum >= x_upper or x_minimum <= x_lower:
        gsl_error('x_minimum must lie inside interval (lower < x < upper)', 4)
        return 4
    s.f_lower = f_lower
    s.f_upper = f_upper
    s.f_minimum = f_minimum
    if f_minimum >= f_lower or f_minimum >= f_upper:
        gsl_error('endpoints do not enclose a minimum', 4)
        return 4
    return s.type_.set_(s.state, s.function, x_minimum, f_minimum, x_lower, f_lower, x_upper, f_upper)

def gsl_min_fminimizer_iterate(s):
    return s.type_.iterate(s.state, s.function, (_Field(s, 'x_minimum'), 0), (_Field(s, 'f_minimum'), 0), (_Field(s, 'x_lower'), 0), (_Field(s, 'f_lower'), 0), (_Field(s, 'x_upper'), 0), (_Field(s, 'f_upper'), 0))

def gsl_min_fminimizer_free(s):
    if not s is not None:
        return

def gsl_min_fminimizer_name(s):
    return s.type_.name

def gsl_min_fminimizer_minimum(s):
    return s.x_minimum

def gsl_min_fminimizer_x_minimum(s):
    return s.x_minimum

def gsl_min_fminimizer_x_lower(s):
    return s.x_lower

def gsl_min_fminimizer_x_upper(s):
    return s.x_upper

def gsl_min_fminimizer_f_minimum(s):
    return s.f_minimum

def gsl_min_fminimizer_f_lower(s):
    return s.f_lower

def gsl_min_fminimizer_f_upper(s):
    return s.f_upper
from .._err import gsl_error
from ..sys.infnan import gsl_finite
