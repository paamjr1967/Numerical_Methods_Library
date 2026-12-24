"""Translated from histogram/maxval.c of the GNU Scientific Library 2.9.
Copyright (C) 2000  Simone Piccardi
Author: S. Piccardi
GNU General Public License, version 3 or later.
"""

def gsl_histogram_max_val(h):
    n = h.n
    max_ = h.bin[0][h.bin[1]]
    for i in range(n):
        if h.bin[0][h.bin[1] + i] > max_:
            max_ = h.bin[0][h.bin[1] + i]
    return max_

def gsl_histogram_max_bin(h):
    imax = 0
    max_ = h.bin[0][h.bin[1]]
    for i in range(h.n):
        if h.bin[0][h.bin[1] + i] > max_:
            max_ = h.bin[0][h.bin[1] + i]
            imax = i
    return imax

def gsl_histogram_min_val(h):
    min_ = h.bin[0][h.bin[1]]
    for i in range(h.n):
        if h.bin[0][h.bin[1] + i] < min_:
            min_ = h.bin[0][h.bin[1] + i]
    return min_

def gsl_histogram_min_bin(h):
    imin = 0
    min_ = h.bin[0][h.bin[1]]
    for i in range(h.n):
        if h.bin[0][h.bin[1] + i] < min_:
            min_ = h.bin[0][h.bin[1] + i]
            imin = i
    return imin
