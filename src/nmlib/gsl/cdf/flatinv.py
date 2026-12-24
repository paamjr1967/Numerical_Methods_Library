"""Translated from cdf/flatinv.c of the GNU Scientific Library 2.9.
Copyright (C) 2003, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""

def gsl_cdf_flat_Pinv(P, a, b):
    if P == 1.0:
        return b
    elif P == 0.0:
        return a
    x = (1.0 - P) * a + P * b
    return x

def gsl_cdf_flat_Qinv(Q, a, b):
    if Q == 0.0:
        return b
    elif Q == 1.0:
        return a
    x = Q * a + (1.0 - Q) * b
    return x
