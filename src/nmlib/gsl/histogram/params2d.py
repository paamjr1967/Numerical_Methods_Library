"""Translated from histogram/params2d.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""

def gsl_histogram2d_xmax(h):
    nx = h.nx
    return h.xrange[0][h.xrange[1] + nx]

def gsl_histogram2d_xmin(h):
    return h.xrange[0][h.xrange[1]]

def gsl_histogram2d_ymax(h):
    ny = h.ny
    return h.yrange[0][h.yrange[1] + ny]

def gsl_histogram2d_ymin(h):
    return h.yrange[0][h.yrange[1]]

def gsl_histogram2d_nx(h):
    return h.nx

def gsl_histogram2d_ny(h):
    return h.ny
