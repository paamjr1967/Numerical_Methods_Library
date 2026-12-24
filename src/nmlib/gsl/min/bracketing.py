"""Translated from min/bracketing.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Fabrice Rossi
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv

def gsl_min_find_bracket(f, x_minimum, f_minimum, x_lower, f_lower, x_upper, f_upper, eval_max):
    f_left = f_lower[0][f_lower[1]]
    f_right = [f_upper[0][f_upper[1]]]
    f_center = [0.0]
    x_left = x_lower[0][x_lower[1]]
    x_right = x_upper[0][x_upper[1]]
    golden = 0.381966
    nb_eval = 0
    if f_right[0] >= f_left:
        x_center = (x_right - x_left) * golden + x_left
        nb_eval += 1
        f_center[0] = f.function(x_center, f.params)
        if not gsl_finite(f_center[0]):
            gsl_error('computed function value is infinite or NaN', 9)
            return 9
    else:
        x_center = x_right
        f_center[0] = f_right[0]
        x_right = ((x_center - x_left) / golden if golden else _fdiv(x_center - x_left, golden)) + x_left
        nb_eval += 1
        f_right[0] = f.function(x_right, f.params)
        if not gsl_finite(f_right[0]):
            gsl_error('computed function value is infinite or NaN', 9)
            return 9
    while True:
        if f_center[0] < f_left:
            if f_center[0] < f_right[0]:
                x_lower[0][x_lower[1]] = x_left
                x_upper[0][x_upper[1]] = x_right
                x_minimum[0][x_minimum[1]] = x_center
                f_lower[0][f_lower[1]] = f_left
                f_upper[0][f_upper[1]] = f_right[0]
                f_minimum[0][f_minimum[1]] = f_center[0]
                return 0
            elif f_center[0] > f_right[0]:
                x_left = x_center
                f_left = f_center[0]
                x_center = x_right
                f_center[0] = f_right[0]
                x_right = ((x_center - x_left) / golden if golden else _fdiv(x_center - x_left, golden)) + x_left
                nb_eval += 1
                f_right[0] = f.function(x_right, f.params)
                if not gsl_finite(f_right[0]):
                    gsl_error('computed function value is infinite or NaN', 9)
                    return 9
            else:
                x_right = x_center
                f_right[0] = f_center[0]
                x_center = (x_right - x_left) * golden + x_left
                nb_eval += 1
                f_center[0] = f.function(x_center, f.params)
                if not gsl_finite(f_center[0]):
                    gsl_error('computed function value is infinite or NaN', 9)
                    return 9
        else:
            x_right = x_center
            f_right[0] = f_center[0]
            x_center = (x_right - x_left) * golden + x_left
            nb_eval += 1
            f_center[0] = f.function(x_center, f.params)
            if not gsl_finite(f_center[0]):
                gsl_error('computed function value is infinite or NaN', 9)
                return 9
        if not (nb_eval < eval_max and x_right - x_left > 1.4901161193847656e-08 * ((x_right + x_left) * 0.5) + 1.4901161193847656e-08):
            break
    x_lower[0][x_lower[1]] = x_left
    x_upper[0][x_upper[1]] = x_right
    x_minimum[0][x_minimum[1]] = x_center
    f_lower[0][f_lower[1]] = f_left
    f_upper[0][f_upper[1]] = f_right[0]
    f_minimum[0][f_minimum[1]] = f_center[0]
    return -1
from .._err import gsl_error
from ..sys.infnan import gsl_finite
