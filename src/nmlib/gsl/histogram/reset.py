"""Translated from histogram/reset.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""

def gsl_histogram_reset(h):
    n = h.n
    for i in range(n):
        h.bin[0][h.bin[1] + i] = 0.0
