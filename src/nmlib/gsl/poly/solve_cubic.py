"""Translated from poly/solve_cubic.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007, 2009 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _acos, _cos, _fdiv, _pow, _sqrt

def gsl_poly_solve_cubic(a, b, c, x0, x1, x2):
    q = a * a - 3.0 * b
    r = 2.0 * a * a * a - 9.0 * a * b + 27.0 * c
    Q = q / 9.0
    R = r / 54.0
    Q3 = Q * Q * Q
    R2 = R * R
    CR2 = 729.0 * r * r
    CQ3 = 2916.0 * q * q * q
    if R == 0.0 and Q == 0.0:
        x0[0][x0[1]] = -a / 3.0
        x1[0][x1[1]] = -a / 3.0
        x2[0][x2[1]] = -a / 3.0
        return 3
    elif CR2 == CQ3:
        sqrtQ = _sqrt(Q)
        if R > 0.0:
            x0[0][x0[1]] = -2.0 * sqrtQ - a / 3.0
            x1[0][x1[1]] = sqrtQ - a / 3.0
            x2[0][x2[1]] = sqrtQ - a / 3.0
        else:
            x0[0][x0[1]] = -sqrtQ - a / 3.0
            x1[0][x1[1]] = -sqrtQ - a / 3.0
            x2[0][x2[1]] = 2.0 * sqrtQ - a / 3.0
        return 3
    elif R2 < Q3:
        sgnR = float(1 if R >= 0.0 else -1)
        ratio = sgnR * _sqrt(R2 / Q3 if Q3 else _fdiv(R2, Q3))
        theta = _acos(ratio)
        norm = -2.0 * _sqrt(Q)
        x0[0][x0[1]] = norm * _cos(theta / 3.0) - a / 3.0
        x1[0][x1[1]] = norm * _cos((theta + 6.283185307179586) / 3.0) - a / 3.0
        x2[0][x2[1]] = norm * _cos((theta - 6.283185307179586) / 3.0) - a / 3.0
        if x0[0][x0[1]] > x1[0][x1[1]]:
            tmp = x1[0][x1[1]]
            x1[0][x1[1]] = x0[0][x0[1]]
            x0[0][x0[1]] = tmp
        if x1[0][x1[1]] > x2[0][x2[1]]:
            tmp = x2[0][x2[1]]
            x2[0][x2[1]] = x1[0][x1[1]]
            x1[0][x1[1]] = tmp
            if x0[0][x0[1]] > x1[0][x1[1]]:
                tmp = x1[0][x1[1]]
                x1[0][x1[1]] = x0[0][x0[1]]
                x0[0][x0[1]] = tmp
        return 3
    else:
        sgnR = float(1 if R >= 0.0 else -1)
        A = -sgnR * _pow(abs(R) + _sqrt(R2 - Q3), 0.3333333333333333)
        B = Q / A if A else _fdiv(Q, A)
        x0[0][x0[1]] = A + B - a / 3.0
        return 1
