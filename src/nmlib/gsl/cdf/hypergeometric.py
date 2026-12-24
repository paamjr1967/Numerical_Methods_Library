"""Translated from cdf/hypergeometric.c of the GNU Scientific Library 2.9.
Copyright (C) 2004 Jason H. Stover.
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _i32, _nan

def lower_tail(k, n1, n2, t):
    i = _i32(k)
    s = gsl_ran_hypergeometric_pdf(i & 4294967295, n1, n2, t)
    P = s
    while i > 0:
        factor = _fdiv(i, (n1 - i & 4294967295) + 1.0) * _fdiv(n2 + i - t & 4294967295, (t - i & 4294967295) + 1.0)
        s *= factor
        P += s
        relerr = s / P if P else _fdiv(s, P)
        if relerr < 2.220446049250313e-16:
            break
        i -= 1
    return P

def upper_tail(k, n1, n2, t):
    i = k + 1 & 4294967295
    s = gsl_ran_hypergeometric_pdf(i, n1, n2, t)
    Q = s
    while i < t:
        factor = _fdiv(n1 - i & 4294967295, i + 1.0) * _fdiv(t - i & 4294967295, (n2 + i & 4294967295) + 1.0 - t)
        s *= factor
        Q += s
        relerr = s / Q if Q else _fdiv(s, Q)
        if relerr < 2.220446049250313e-16:
            break
        i = i + 1 & 4294967295
    return Q

def gsl_cdf_hypergeometric_P(k, n1, n2, t):
    if t > n1 + n2 & 4294967295:
        gsl_error('t larger than population size', 1)
        return _nan
    elif k >= n1 or k >= t:
        P = 1.0
    elif k < 0.0:
        P = 0.0
    else:
        midpoint = _fdiv(float(t) * n1, float(n1) + float(n2))
        if k >= midpoint:
            P = 1.0 - upper_tail(k, n1, n2, t)
        else:
            P = lower_tail(k, n1, n2, t)
    return P

def gsl_cdf_hypergeometric_Q(k, n1, n2, t):
    if t > n1 + n2 & 4294967295:
        gsl_error('t larger than population size', 1)
        return _nan
    elif k >= n1 or k >= t:
        Q = 0.0
    elif k < 0.0:
        Q = 1.0
    else:
        midpoint = _fdiv(float(t) * n1, float(n1) + float(n2))
        if k < midpoint:
            Q = 1.0 - lower_tail(k, n1, n2, t)
        else:
            Q = upper_tail(k, n1, n2, t)
    return Q
from .._err import gsl_error
from ..randist.hyperg import gsl_ran_hypergeometric_pdf
