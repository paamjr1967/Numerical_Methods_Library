"""Translated from sys/hypot.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 Gerard Jungman, Brian Gough, Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _inf, _nan, _sqrt

def gsl_hypot(x, y):
    xabs = abs(x)
    yabs = abs(y)
    if gsl_isinf(x) or gsl_isinf(y):
        return _inf
    if xabs < yabs:
        min_ = xabs
        max_ = yabs
    else:
        min_ = yabs
        max_ = xabs
    if min_ == 0.0:
        return max_
    u = min_ / max_ if max_ else _fdiv(min_, max_)
    return max_ * _sqrt(1.0 + u * u)

def gsl_hypot3(x, y, z):
    xabs = abs(x)
    yabs = abs(y)
    zabs = abs(z)
    if (gsl_isinf(x) or gsl_isinf(y)) or gsl_isinf(z):
        return _inf
    if (gsl_isnan(x) or gsl_isnan(y)) or gsl_isnan(z):
        return _nan
    w = xabs if xabs > (yabs if yabs > zabs else zabs) else yabs if yabs > zabs else zabs
    if w == 0.0:
        return 0.0
    else:
        r = w * _sqrt((xabs / w if w else _fdiv(xabs, w)) * (xabs / w if w else _fdiv(xabs, w)) + (yabs / w if w else _fdiv(yabs, w)) * (yabs / w if w else _fdiv(yabs, w)) + (zabs / w if w else _fdiv(zabs, w)) * (zabs / w if w else _fdiv(zabs, w)))
        return r
from ..sys.infnan import gsl_isinf, gsl_isnan
