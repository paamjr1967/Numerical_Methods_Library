"""Translated from combination/inline.c of the GNU Scientific Library 2.9.
Copyright (C) 2008 Brian Gough
GNU General Public License, version 3 or later.
"""

def gsl_combination_get(c, i):
    if _vector.gsl_check_range and i >= c.k:
        gsl_error('index out of range', 4)
        return 0
    return c.data[0][c.data[1] + i]
from .._err import gsl_error
from ..vector import vector as _vector
