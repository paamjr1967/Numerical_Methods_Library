"""Translated from sys/infnan.c of the GNU Scientific Library 2.9.
Copyright (C) 2001, 2004, 2007, 2010 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _isfinite, _isinf, _isnan

def gsl_nan():
    return gsl_fdiv(0.0, 0.0)

def gsl_posinf():
    return gsl_fdiv(1.0, 0.0)

def gsl_neginf():
    return gsl_fdiv(-1.0, 0.0)

def gsl_finite(x):
    return _isfinite(x)

def gsl_isnan(x):
    return _isnan(x)

def gsl_isinf(x):
    if _isinf(x):
        return 1 if x > 0.0 else -1
    else:
        return 0
from ..sys.fdiv import gsl_fdiv
