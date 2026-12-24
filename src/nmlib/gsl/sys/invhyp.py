"""Translated from sys/invhyp.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _inf, _log, _nan, _sqrt

def gsl_acosh(x):
    if x > 67108864.0:
        return _log(x) + 0.6931471805599453
    elif x > 2.0:
        return _log(2.0 * x - _fdiv(1.0, _sqrt(x * x - 1.0) + x))
    elif x > 1.0:
        t = x - 1.0
        return gsl_log1p(t + _sqrt(2.0 * t + t * t))
    elif x == 1.0:
        return 0.0
    else:
        return _nan

def gsl_asinh(x):
    a = abs(x)
    s = float(-1 if x < 0.0 else 1)
    if a > 67108864.0:
        return s * (_log(a) + 0.6931471805599453)
    elif a > 2.0:
        return s * _log(2.0 * a + _fdiv(1.0, a + _sqrt(a * a + 1.0)))
    elif a > 1.4901161193847656e-08:
        a2 = a * a
        return s * gsl_log1p(a + _fdiv(a2, 1.0 + _sqrt(1.0 + a2)))
    else:
        return x

def gsl_atanh(x):
    a = abs(x)
    s = float(-1 if x < 0.0 else 1)
    if a > 1.0:
        return _nan
    elif a == 1.0:
        return -_inf if x < 0.0 else _inf
    elif a >= 0.5:
        return s * 0.5 * gsl_log1p(_fdiv(2.0 * a, 1.0 - a))
    elif a > 2.220446049250313e-16:
        return s * 0.5 * gsl_log1p(2.0 * a + _fdiv(2.0 * a * a, 1.0 - a))
    else:
        return x
from ..sys.log1p import gsl_log1p
