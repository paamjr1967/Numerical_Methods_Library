"""Translated from rng/inline.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 James Theiler, Brian Gough
GNU General Public License, version 3 or later.
"""

def gsl_rng_get(r):
    return r.type_.get(r.state)

def gsl_rng_uniform(r):
    return r.type_.get_double(r.state)

def gsl_rng_uniform_pos(r):
    while True:
        x = r.type_.get_double(r.state)
        if not x == 0.0:
            break
    return x

def gsl_rng_uniform_int(r, n):
    offset = r.type_.min_
    range_ = r.type_.max_ - offset & 18446744073709551615
    if n > range_ or n == 0:
        gsl_error('invalid n, either 0 or exceeds maximum value of generator', 4)
        return 0
    scale = range_ // n
    while True:
        k = (r.type_.get(r.state) - offset & 18446744073709551615) // scale
        if not k >= n:
            break
    return k
from .._err import gsl_error
