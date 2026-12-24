"""Translated from histogram/params.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""

def gsl_histogram_max(h):
    n = h.n
    return h.range_[0][h.range_[1] + n]

def gsl_histogram_min(h):
    return h.range_[0][h.range_[1]]

def gsl_histogram_bins(h):
    return h.n
