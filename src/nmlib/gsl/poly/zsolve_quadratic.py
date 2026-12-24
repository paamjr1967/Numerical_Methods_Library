"""Translated from poly/zsolve_quadratic.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _sqrt

def gsl_poly_complex_solve_quadratic(a, b, c, z0, z1):
    disc = b * b - 4.0 * a * c
    if a == 0.0:
        if b == 0.0:
            return 0
        else:
            z0[0][z0[1]] = -c / b if b else _fdiv(-c, b)
            z0[0][z0[1] + 1] = 0.0
            return 1
    if disc > 0.0:
        if b == 0.0:
            s = abs(0.5 * _sqrt(disc) / a if a else _fdiv(0.5 * _sqrt(disc), a))
            z0[0][z0[1]] = -s
            z0[0][z0[1] + 1] = 0.0
            z1[0][z1[1]] = s
            z1[0][z1[1] + 1] = 0.0
        else:
            sgnb = float(1 if b > 0.0 else -1)
            temp = -0.5 * (b + sgnb * _sqrt(disc))
            r1 = temp / a if a else _fdiv(temp, a)
            r2 = c / temp if temp else _fdiv(c, temp)
            if r1 < r2:
                z0[0][z0[1]] = r1
                z0[0][z0[1] + 1] = 0.0
                z1[0][z1[1]] = r2
                z1[0][z1[1] + 1] = 0.0
            else:
                z0[0][z0[1]] = r2
                z0[0][z0[1] + 1] = 0.0
                z1[0][z1[1]] = r1
                z1[0][z1[1] + 1] = 0.0
        return 2
    elif disc == 0.0:
        z0[0][z0[1]] = -0.5 * b / a if a else _fdiv(-0.5 * b, a)
        z0[0][z0[1] + 1] = 0.0
        z1[0][z1[1]] = -0.5 * b / a if a else _fdiv(-0.5 * b, a)
        z1[0][z1[1] + 1] = 0.0
        return 2
    else:
        s = abs(0.5 * _sqrt(-disc) / a if a else _fdiv(0.5 * _sqrt(-disc), a))
        z0[0][z0[1]] = -0.5 * b / a if a else _fdiv(-0.5 * b, a)
        z0[0][z0[1] + 1] = -s
        z1[0][z1[1]] = -0.5 * b / a if a else _fdiv(-0.5 * b, a)
        z1[0][z1[1] + 1] = s
        return 2
