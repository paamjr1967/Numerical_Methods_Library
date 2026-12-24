"""Translated from sys/log1p.c of the GNU Scientific Library 2.9.
Copyright (C) 2026 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _inf, _log1p, _nan

def gsl_log1p(x):
    if x < -1.0:
        return _nan
    elif x == -1.0:
        return -_inf
    elif x > 1.7976931348623157e+308:
        return x
    return _log1p(x)
