"""Translated from roots/secant.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 Reid Priedhorsky, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _Field, _Struct, _fdiv, _ps
from .._types import gsl_root_fdfsolver_type

class secant_state_t(_Struct):
    __slots__ = ('f', 'df')

    def __init__(self, f=0.0, df=0.0):
        self.f = f
        self.df = df

    def copy(self):
        return secant_state_t(self.f, self.df)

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

def secant_init(vstate, fdf, root):
    state = _ps(vstate, secant_state_t)
    x = root[0][root[1]]
    fdf.fdf(x, fdf.params, (_Field(state, 'f'), 0), (_Field(state, 'df'), 0))
    return 0

def secant_iterate(vstate, fdf, root):
    state = _ps(vstate, secant_state_t)
    x = root[0][root[1]]
    f = state.f
    df = state.df
    if f == 0.0:
        return 0
    if df == 0.0:
        gsl_error('derivative is zero', 12)
        return 12
    x_new = x - (f / df if df else _fdiv(f, df))
    f_new = fdf.f(x_new, fdf.params)
    df_new = df * ((f - f_new) / f if f else _fdiv(f - f_new, f))
    root[0][root[1]] = x_new
    state.f = f_new
    state.df = df_new
    if not gsl_finite(f_new):
        gsl_error('function value is not finite', 9)
        return 9
    if not gsl_finite(df_new):
        gsl_error('derivative value is not finite', 9)
        return 9
    return 0
secant_type = gsl_root_fdfsolver_type('secant', 16, secant_init, secant_iterate)
gsl_root_fdfsolver_secant = secant_type
from .._err import gsl_error
from ..sys.infnan import gsl_finite, gsl_isnan
