"""Translated from histogram/reset2d.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""

def gsl_histogram2d_reset(h):
    nx = h.nx
    ny = h.ny
    for i in range(nx * ny):
        h.bin[0][h.bin[1] + i] = 0.0
