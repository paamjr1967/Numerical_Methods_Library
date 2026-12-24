"""Translated from poly/zsolve_cubic.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007, 2009 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _acos, _cos, _fdiv, _pow, _sqrt

def gsl_poly_complex_solve_cubic(a, b, c, z0, z1, z2):
    q = a * a - 3.0 * b
    r = 2.0 * a * a * a - 9.0 * a * b + 27.0 * c
    Q = q / 9.0
    R = r / 54.0
    Q3 = Q * Q * Q
    R2 = R * R
    CR2 = 729.0 * r * r
    CQ3 = 2916.0 * q * q * q
    if R == 0.0 and Q == 0.0:
        z0[0][z0[1]] = -a / 3.0
        z0[0][z0[1] + 1] = 0.0
        z1[0][z1[1]] = -a / 3.0
        z1[0][z1[1] + 1] = 0.0
        z2[0][z2[1]] = -a / 3.0
        z2[0][z2[1] + 1] = 0.0
        return 3
    elif CR2 == CQ3:
        sqrtQ = _sqrt(Q)
        if R > 0.0:
            z0[0][z0[1]] = -2.0 * sqrtQ - a / 3.0
            z0[0][z0[1] + 1] = 0.0
            z1[0][z1[1]] = sqrtQ - a / 3.0
            z1[0][z1[1] + 1] = 0.0
            z2[0][z2[1]] = sqrtQ - a / 3.0
            z2[0][z2[1] + 1] = 0.0
        else:
            z0[0][z0[1]] = -sqrtQ - a / 3.0
            z0[0][z0[1] + 1] = 0.0
            z1[0][z1[1]] = -sqrtQ - a / 3.0
            z1[0][z1[1] + 1] = 0.0
            z2[0][z2[1]] = 2.0 * sqrtQ - a / 3.0
            z2[0][z2[1] + 1] = 0.0
        return 3
    elif R2 < Q3:
        sgnR = float(1 if R >= 0.0 else -1)
        ratio = sgnR * _sqrt(R2 / Q3 if Q3 else _fdiv(R2, Q3))
        theta = _acos(ratio)
        norm = -2.0 * _sqrt(Q)
        r0 = norm * _cos(theta / 3.0) - a / 3.0
        r1 = norm * _cos((theta + 6.283185307179586) / 3.0) - a / 3.0
        r2 = norm * _cos((theta - 6.283185307179586) / 3.0) - a / 3.0
        if r0 > r1:
            tmp = r1
            r1 = r0
            r0 = tmp
        if r1 > r2:
            tmp = r2
            r2 = r1
            r1 = tmp
            if r0 > r1:
                tmp = r1
                r1 = r0
                r0 = tmp
        z0[0][z0[1]] = r0
        z0[0][z0[1] + 1] = 0.0
        z1[0][z1[1]] = r1
        z1[0][z1[1] + 1] = 0.0
        z2[0][z2[1]] = r2
        z2[0][z2[1] + 1] = 0.0
        return 3
    else:
        sgnR = float(1 if R >= 0.0 else -1)
        A = -sgnR * _pow(abs(R) + _sqrt(R2 - Q3), 0.3333333333333333)
        B = Q / A if A else _fdiv(Q, A)
        if A + B < 0.0:
            z0[0][z0[1]] = A + B - a / 3.0
            z0[0][z0[1] + 1] = 0.0
            z1[0][z1[1]] = -0.5 * (A + B) - a / 3.0
            z1[0][z1[1] + 1] = -(_sqrt(3.0) / 2.0) * abs(A - B)
            z2[0][z2[1]] = -0.5 * (A + B) - a / 3.0
            z2[0][z2[1] + 1] = _sqrt(3.0) / 2.0 * abs(A - B)
        else:
            z0[0][z0[1]] = -0.5 * (A + B) - a / 3.0
            z0[0][z0[1] + 1] = -(_sqrt(3.0) / 2.0) * abs(A - B)
            z1[0][z1[1]] = -0.5 * (A + B) - a / 3.0
            z1[0][z1[1] + 1] = _sqrt(3.0) / 2.0 * abs(A - B)
            z2[0][z2[1]] = A + B - a / 3.0
            z2[0][z2[1] + 1] = 0.0
        return 3
