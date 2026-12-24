"""Translated from min/golden.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._types import gsl_min_fminimizer_type

def goldensection_init(vstate, f, x_minimum, f_minimum, x_lower, f_lower, x_upper, f_upper):
    return 0

def goldensection_iterate(vstate, f, x_minimum, f_minimum, x_lower, f_lower, x_upper, f_upper):
    x_center = x_minimum[0][x_minimum[1]]
    x_left = x_lower[0][x_lower[1]]
    x_right = x_upper[0][x_upper[1]]
    f_min = f_minimum[0][f_minimum[1]]
    golden = 0.381966
    w_lower = x_center - x_left
    w_upper = x_right - x_center
    f_new = [0.0]
    x_new = x_center + golden * (w_upper if w_upper > w_lower else -w_lower)
    f_new[0] = f.function(x_new, f.params)
    if not gsl_finite(f_new[0]):
        gsl_error('computed function value is infinite or NaN', 9)
        return 9
    if f_new[0] < f_min:
        x_minimum[0][x_minimum[1]] = x_new
        f_minimum[0][f_minimum[1]] = f_new[0]
        return 0
    elif x_new < x_center and f_new[0] > f_min:
        x_lower[0][x_lower[1]] = x_new
        f_lower[0][f_lower[1]] = f_new[0]
        return 0
    elif x_new > x_center and f_new[0] > f_min:
        x_upper[0][x_upper[1]] = x_new
        f_upper[0][f_upper[1]] = f_new[0]
        return 0
    else:
        return -1
goldensection_type = gsl_min_fminimizer_type('goldensection', 8, goldensection_init, goldensection_iterate)
gsl_min_fminimizer_goldensection = goldensection_type
from .._err import gsl_error
from ..sys.infnan import gsl_finite
