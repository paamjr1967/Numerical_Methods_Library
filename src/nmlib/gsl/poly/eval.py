"""Translated from poly/eval.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Copyright (C) 2007 Frank Reininghaus
GNU General Public License, version 3 or later.
"""
from .._rt import _N

def gsl_poly_eval(c, len_, x):
    c_b, c_o = c or _N
    ans = c_b[c_o + (len_ - 1)]
    for i in range(len_ - 1, 0, -1):
        ans = c_b[c_o + (i - 1)] + x * ans
    return ans

def gsl_poly_complex_eval(c, len_, z):
    c_b, c_o = c or _N
    ans = [0.0, 0.0]
    ans[0] = c_b[c_o + (len_ - 1)]
    ans[1] = 0.0
    for i in range(len_ - 1, 0, -1):
        tmp = c_b[c_o + (i - 1)] + z[0] * ans[0] - z[1] * ans[1]
        ans[1] = z[1] * ans[0] + z[0] * ans[1]
        ans[0] = tmp
    return ans

def gsl_complex_poly_complex_eval(c, len_, z):
    c_b, c_o = c or _N
    ans = c_b[c_o + 2 * (len_ - 1):c_o + 2 * (len_ - 1) + 2]
    for i in range(len_ - 1, 0, -1):
        tmp = c_b[c_o + 2 * (i - 1)] + z[0] * ans[0] - z[1] * ans[1]
        ans[1] = c_b[c_o + 2 * (i - 1) + 1] + z[1] * ans[0] + z[0] * ans[1]
        ans[0] = tmp
    return ans

def gsl_poly_dd_eval(dd, xa, size, x):
    dd_b, dd_o = dd or _N
    xa_b, xa_o = xa or _N
    y = dd_b[dd_o + (size - 1)]
    i = size - 1 & 18446744073709551615
    while (i := (i - 1 & 18446744073709551615)) + 1 & 18446744073709551615:
        y = dd_b[dd_o + i] + (x - xa_b[xa_o + i]) * y
    return y
