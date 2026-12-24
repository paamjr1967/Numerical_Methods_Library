"""Translated from complex/inline.c of the GNU Scientific Library 2.9.
Copyright (C) 2008 Brian Gough
GNU General Public License, version 3 or later.
"""

def gsl_complex_rect(x, y):
    z = [0.0, 0.0]
    z[0] = x
    z[1] = y
    return z
