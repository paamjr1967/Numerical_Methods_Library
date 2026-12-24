"""Translated from min/convergence.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""

def gsl_min_test_interval(x_lower, x_upper, epsabs, epsrel):
    lower = x_lower
    upper = x_upper
    abs_lower = abs(lower)
    abs_upper = abs(upper)
    if epsrel < 0.0:
        gsl_error('relative tolerance is negative', 13)
        return 13
    if epsabs < 0.0:
        gsl_error('absolute tolerance is negative', 13)
        return 13
    if lower > upper:
        gsl_error('lower bound larger than upper_bound', 4)
        return 4
    if lower > 0.0 and upper > 0.0 or (lower < 0.0 and upper < 0.0):
        min_abs = abs_lower if abs_lower < abs_upper else abs_upper
    else:
        min_abs = 0.0
    tolerance = epsabs + epsrel * min_abs
    if abs(upper - lower) < tolerance:
        return 0
    return -2
from .._err import gsl_error
