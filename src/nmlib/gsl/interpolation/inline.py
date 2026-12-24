"""Translated from interpolation/inline.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _N

def gsl_interp_bsearch(x_array, x, index_lo, index_hi):
    x_array_b, x_array_o = x_array or _N
    ilo = index_lo
    ihi = index_hi
    while ihi > ilo + 1:
        i = (ihi + ilo) // 2
        if x_array_b[x_array_o + i] > x:
            ihi = i
        else:
            ilo = i
    return ilo

def gsl_interp_accel_find(a, xa, len_, x):
    xa_b, xa_o = xa or _N
    x_index = a.cache
    if x < xa_b[xa_o + x_index]:
        a.miss_count += 1
        a.cache = gsl_interp_bsearch(xa, x, 0, x_index)
    elif x >= xa_b[xa_o + (x_index + 1)]:
        a.miss_count += 1
        a.cache = gsl_interp_bsearch(xa, x, x_index, len_ - 1 & 18446744073709551615)
    else:
        a.hit_count += 1
    return a.cache
