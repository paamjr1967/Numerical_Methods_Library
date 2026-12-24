"""Translated from roots/steffenson.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 Reid Priedhorsky, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _Field, _Struct, _fdiv, _ps
from .._types import gsl_root_fdfsolver_type

class steffenson_state_t(_Struct):
    __slots__ = ('f', 'df', 'x', 'x_1', 'x_2', 'count')

    def __init__(self, f=0.0, df=0.0, x=0.0, x_1=0.0, x_2=0.0, count=0):
        self.f = f
        self.df = df
        self.x = x
        self.x_1 = x_1
        self.x_2 = x_2
        self.count = count

    def copy(self):
        return steffenson_state_t(self.f, self.df, self.x, self.x_1, self.x_2, self.count)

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

def steffenson_init(vstate, fdf, root):
    state = _ps(vstate, steffenson_state_t)
    x = root[0][root[1]]
    fdf.fdf(x, fdf.params, (_Field(state, 'f'), 0), (_Field(state, 'df'), 0))
    state.x = x
    state.x_1 = 0.0
    state.x_2 = 0.0
    state.count = 1
    return 0

def steffenson_iterate(vstate, fdf, root):
    state = _ps(vstate, steffenson_state_t)
    f_new = [0.0]
    df_new = [0.0]
    x_1 = state.x_1
    x = state.x
    if state.df == 0.0:
        gsl_error('derivative is zero', 12)
        return 12
    x_new = x - (state.f / state.df if state.df else _fdiv(state.f, state.df))
    fdf.fdf(x_new, fdf.params, (f_new, 0), (df_new, 0))
    state.x_2 = x_1
    state.x_1 = x
    state.x = x_new
    state.f = f_new[0]
    state.df = df_new[0]
    if not gsl_finite(f_new[0]):
        gsl_error('function value is not finite', 9)
        return 9
    if state.count < 3:
        root[0][root[1]] = x_new
        state.count += 1
    else:
        u = x - x_1
        v = x_new - 2.0 * x + x_1
        if v == 0.0 or not abs(x_new - x) < abs(u):
            root[0][root[1]] = x_new
        else:
            root[0][root[1]] = x_1 - (u * u / v if v else _fdiv(u * u, v))
    if not gsl_finite(df_new[0]):
        gsl_error('derivative value is not finite', 9)
        return 9
    return 0
steffenson_type = gsl_root_fdfsolver_type('steffenson', 48, steffenson_init, steffenson_iterate)
gsl_root_fdfsolver_steffenson = steffenson_type
from .._err import gsl_error
from ..sys.infnan import gsl_finite, gsl_isnan
