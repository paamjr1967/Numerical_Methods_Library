"""Translated from sys/minmax.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 Gerard Jungman, Brian Gough
GNU General Public License, version 3 or later.
"""

def GSL_MAX_INT(a, b):
    return a if a > b else b

def GSL_MIN_INT(a, b):
    return a if a < b else b

def GSL_MAX_DBL(a, b):
    return a if a > b else b

def GSL_MIN_DBL(a, b):
    return a if a < b else b

def GSL_MAX_LDBL(a, b):
    return a if a > b else b

def GSL_MIN_LDBL(a, b):
    return a if a < b else b

def gsl_max(a, b):
    return a if a > b else b

def gsl_min(a, b):
    return a if a < b else b
