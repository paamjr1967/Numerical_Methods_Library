"""Translated from poly/dd.c of the GNU Scientific Library 2.9.
Copyright (C) 2001 DAN, HO-JIN
Copyright (C) 2013 Patrick Alken
Modified for standalone use in polynomial directory, B.Gough 2001
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _fdiv

def gsl_poly_dd_init(dd, xa, ya, size):
    dd_b, dd_o = dd or _N
    xa_b, xa_o = xa or _N
    ya_b, ya_o = ya or _N
    dd_b[dd_o] = ya_b[ya_o]
    j = size - 1 & 18446744073709551615
    while j >= 1:
        dd_b[dd_o + j] = _fdiv(ya_b[ya_o + j] - ya_b[ya_o + (j - 1)], xa_b[xa_o + j] - xa_b[xa_o + (j - 1)])
        j = j - 1 & 18446744073709551615
    for i in range(2, size):
        j = size - 1 & 18446744073709551615
        while j >= i:
            dd_b[dd_o + j] = _fdiv(dd_b[dd_o + j] - dd_b[dd_o + (j - 1)], xa_b[xa_o + j] - xa_b[xa_o + (j - i)])
            j = j - 1 & 18446744073709551615
    return 0

def gsl_poly_dd_taylor(c, xp, dd, xa, size, w):
    c_b, c_o = c or _N
    dd_b, dd_o = dd or _N
    xa_b, xa_o = xa or _N
    w_b, w_o = w or _N
    for i in range(size):
        c_b[c_o + i] = 0.0
        w_b[w_o + i] = 0.0
    w_b[w_o + (size - 1)] = 1.0
    c_b[c_o] = dd_b[dd_o]
    for i in range((size - 1 & 18446744073709551615) - 1, -1, -1):
        w_b[w_o + i] = -w_b[w_o + (i + 1)] * (xa_b[xa_o + (size - 2 - i)] - xp)
        for j in range(i + 1, size - 1 & 18446744073709551615):
            w_b[w_o + j] = w_b[w_o + j] - w_b[w_o + (j + 1)] * (xa_b[xa_o + (size - 2 - i)] - xp)
        for j in range(i, size):
            c_b[c_o + (j - i)] += w_b[w_o + j] * dd_b[dd_o + (size - i - 1)]
    return 0

def gsl_poly_dd_hermite_init(dd, za, xa, ya, dya, size):
    dd_b, dd_o = dd or _N
    za_b, za_o = za or _N
    xa_b, xa_o = xa or _N
    ya_b, ya_o = ya or _N
    dya_b, dya_o = dya or _N
    N = 2 * size
    dd_b[dd_o] = ya_b[ya_o]
    for j in range(size):
        za_b[za_o + 2 * j] = xa_b[xa_o + j]
        za_b[za_o + (2 * j + 1)] = xa_b[xa_o + j]
        if j != 0:
            dd_b[dd_o + 2 * j] = _fdiv(ya_b[ya_o + j] - ya_b[ya_o + (j - 1)], xa_b[xa_o + j] - xa_b[xa_o + (j - 1)])
            dd_b[dd_o + (2 * j - 1)] = dya_b[dya_o + (j - 1)]
    dd_b[dd_o + (N - 1)] = dya_b[dya_o + (size - 1)]
    for i in range(2, N):
        j = N - 1 & 18446744073709551615
        while j >= i:
            dd_b[dd_o + j] = _fdiv(dd_b[dd_o + j] - dd_b[dd_o + (j - 1)], za_b[za_o + j] - za_b[za_o + (j - i)])
            j = j - 1 & 18446744073709551615
    return 0
