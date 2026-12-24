"""Translated from poly/solve_quadratic.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _sqrt

def gsl_poly_solve_quadratic(a, b, c, x0, x1):
    if a == 0.0:
        if b == 0.0:
            return 0
        else:
            x0[0][x0[1]] = -c / b if b else _fdiv(-c, b)
            return 1
    disc = b * b - 4.0 * a * c
    if disc > 0.0:
        if b == 0.0:
            r = _sqrt(-c / a if a else _fdiv(-c, a))
            x0[0][x0[1]] = -r
            x1[0][x1[1]] = r
        else:
            sgnb = float(1 if b > 0.0 else -1)
            temp = -0.5 * (b + sgnb * _sqrt(disc))
            r1 = temp / a if a else _fdiv(temp, a)
            r2 = c / temp if temp else _fdiv(c, temp)
            if r1 < r2:
                x0[0][x0[1]] = r1
                x1[0][x1[1]] = r2
            else:
                x0[0][x0[1]] = r2
                x1[0][x1[1]] = r1
        return 2
    elif disc == 0.0:
        x0[0][x0[1]] = -0.5 * b / a if a else _fdiv(-0.5 * b, a)
        x1[0][x1[1]] = -0.5 * b / a if a else _fdiv(-0.5 * b, a)
        return 2
    else:
        return 0
