"""Translated from interpolation/accel.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._types import gsl_interp_accel

def gsl_interp_accel_alloc():
    a = gsl_interp_accel()
    if a is None:
        gsl_error('could not allocate space for gsl_interp_accel', 8)
        return None
    a.cache = 0
    a.hit_count = 0
    a.miss_count = 0
    return a

def gsl_interp_accel_reset(a):
    a.cache = 0
    a.hit_count = 0
    a.miss_count = 0
    return 0

def gsl_interp_accel_free(a):
    if not a is not None:
        return
from .._err import gsl_error
