"""Translated from roots/newton.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 Reid Priedhorsky, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _Field, _Struct, _fdiv, _ps
from .._types import gsl_root_fdfsolver_type

class newton_state_t(_Struct):
    __slots__ = ('f', 'df')

    def __init__(self, f=0.0, df=0.0):
        self.f = f
        self.df = df

    def copy(self):
        return newton_state_t(self.f, self.df)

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

def newton_init(vstate, fdf, root):
    state = _ps(vstate, newton_state_t)
    x = root[0][root[1]]
    fdf.fdf(x, fdf.params, (_Field(state, 'f'), 0), (_Field(state, 'df'), 0))
    return 0

def newton_iterate(vstate, fdf, root):
    state = _ps(vstate, newton_state_t)
    f_new = [0.0]
    df_new = [0.0]
    if state.df == 0.0:
        gsl_error('derivative is zero', 12)
        return 12
    root_new = root[0][root[1]] - (state.f / state.df if state.df else _fdiv(state.f, state.df))
    root[0][root[1]] = root_new
    fdf.fdf(root_new, fdf.params, (f_new, 0), (df_new, 0))
    state.f = f_new[0]
    state.df = df_new[0]
    if not gsl_finite(f_new[0]):
        gsl_error('function value is not finite', 9)
        return 9
    if not gsl_finite(df_new[0]):
        gsl_error('derivative value is not finite', 9)
        return 9
    return 0
newton_type = gsl_root_fdfsolver_type('newton', 16, newton_init, newton_iterate)
gsl_root_fdfsolver_newton = newton_type
from .._err import gsl_error
from ..sys.infnan import gsl_finite, gsl_isnan
