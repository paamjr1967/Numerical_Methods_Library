"""Translated from poly/deriv.c of the GNU Scientific Library 2.9.
Copyright (C) 2009 Marc JOURDAIN
GNU General Public License, version 3 or later.
"""
from .._rt import _N

def gsl_poly_eval_derivs(c, lenc, x, res, lenres):
    c_b, c_o = c or _N
    res_b, res_o = res or _N
    i = 0
    n = 0
    nmax = 0
    while i < lenres:
        if n < lenc:
            res_b[res_o + i] = c_b[c_o + (lenc - 1)]
            nmax = n
            n += 1
        else:
            res_b[res_o + i] = 0.0
        i += 1
    for i in range(lenc - 1 & 18446744073709551615):
        k = lenc - 1 - i & 18446744073709551615
        res_b[res_o] = x * res_b[res_o] + c_b[c_o + (k - 1)]
        lmax = nmax if nmax < k else k - 1 & 18446744073709551615
        for l in range(1, lmax + 1):
            res_b[res_o + l] = x * res_b[res_o + l] + res_b[res_o + (l - 1)]
    f = 1.0
    for i in range(2, nmax + 1):
        f *= i
        res_b[res_o + i] *= f
    return 0
