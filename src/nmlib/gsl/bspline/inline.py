"""Translated from bspline/inline.c of the GNU Scientific Library 2.9.
Copyright (C) 2021 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _N

def gsl_bspline_find_interval(x, flag, w):
    array = w.knots.data
    array_b, array_o = array or _N
    ihi = w.knots.size - 1 & 18446744073709551615
    if array_b[array_o + w.icache] <= x and x < array_b[array_o + (w.icache + 1)]:
        flag[0][flag[1]] = 0
        return w.icache
    elif x < array_b[array_o]:
        flag[0][flag[1]] = -1
        return 0
    elif x >= array_b[array_o + ihi]:
        flag[0][flag[1]] = x > array_b[array_o + ihi]
        while ihi > 0:
            ihi = ihi - 1 & 18446744073709551615
            if array_b[array_o + ihi] < array_b[array_o + (ihi + 1)]:
                break
        return ihi
    flag[0][flag[1]] = 0
    ilo = 0
    while ihi > ilo + 1:
        i = ihi + ilo >> 1
        if array_b[array_o + i] > x:
            ihi = i
        else:
            ilo = i
    w.icache = ilo
    return ilo
