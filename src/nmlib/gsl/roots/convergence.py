"""Translated from roots/convergence.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 Reid Priedhorsky, Brian Gough
GNU General Public License, version 3 or later.
"""

def gsl_root_test_interval(x_lower, x_upper, epsabs, epsrel):
    abs_lower = abs(x_lower)
    abs_upper = abs(x_upper)
    if epsrel < 0.0:
        gsl_error('relative tolerance is negative', 13)
        return 13
    if epsabs < 0.0:
        gsl_error('absolute tolerance is negative', 13)
        return 13
    if x_lower > x_upper:
        gsl_error('lower bound larger than upper bound', 4)
        return 4
    if x_lower > 0.0 and x_upper > 0.0 or (x_lower < 0.0 and x_upper < 0.0):
        min_abs = abs_lower if abs_lower < abs_upper else abs_upper
    else:
        min_abs = 0.0
    tolerance = epsabs + epsrel * min_abs
    if abs(x_upper - x_lower) < tolerance or x_lower == x_upper:
        return 0
    return -2

def gsl_root_test_delta(x1, x0, epsabs, epsrel):
    if epsrel < 0.0:
        gsl_error('relative tolerance is negative', 13)
        return 13
    if epsabs < 0.0:
        gsl_error('absolute tolerance is negative', 13)
        return 13
    tolerance = epsabs + epsrel * abs(x1)
    if abs(x1 - x0) < tolerance or x1 == x0:
        return 0
    return -2

def gsl_root_test_residual(f, epsabs):
    if epsabs < 0.0:
        gsl_error('absolute tolerance is negative', 13)
        return 13
    if abs(f) < epsabs or f == 0.0:
        return 0
    return -2
from .._err import gsl_error
