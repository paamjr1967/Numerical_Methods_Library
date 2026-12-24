"""Translated from histogram/maxval2d.c of the GNU Scientific Library 2.9.
Copyright (C) 2000  Simone Piccardi
Author: S. Piccardi
GNU General Public License, version 3 or later.
"""

def gsl_histogram2d_max_val(h):
    nx = h.nx
    ny = h.ny
    max_ = h.bin[0][h.bin[1] + (0 * ny + 0)]
    for i in range(nx * ny):
        if h.bin[0][h.bin[1] + i] > max_:
            max_ = h.bin[0][h.bin[1] + i]
    return max_

def gsl_histogram2d_max_bin(h, imax_out, jmax_out):
    nx = h.nx
    ny = h.ny
    imax = 0
    jmax = 0
    max_ = h.bin[0][h.bin[1] + (0 * ny + 0)]
    for i in range(nx):
        for j in range(ny):
            x = h.bin[0][h.bin[1] + (i * ny + j)]
            if x > max_:
                max_ = x
                imax = i
                jmax = j
    imax_out[0][imax_out[1]] = imax
    jmax_out[0][jmax_out[1]] = jmax

def gsl_histogram2d_min_val(h):
    nx = h.nx
    ny = h.ny
    min_ = h.bin[0][h.bin[1] + (0 * ny + 0)]
    for i in range(nx * ny):
        if h.bin[0][h.bin[1] + i] < min_:
            min_ = h.bin[0][h.bin[1] + i]
    return min_

def gsl_histogram2d_min_bin(h, imin_out, jmin_out):
    nx = h.nx
    ny = h.ny
    imin = 0
    jmin = 0
    min_ = h.bin[0][h.bin[1] + (0 * ny + 0)]
    for i in range(nx):
        for j in range(ny):
            x = h.bin[0][h.bin[1] + (i * ny + j)]
            if x < min_:
                min_ = x
                imin = i
                jmin = j
    imin_out[0][imin_out[1]] = imin
    jmin_out[0][jmin_out[1]] = jmin
