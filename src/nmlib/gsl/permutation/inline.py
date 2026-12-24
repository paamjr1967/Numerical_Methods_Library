"""Translated from permutation/inline.c of the GNU Scientific Library 2.9.
Copyright (C) 2008 Brian Gough
GNU General Public License, version 3 or later.
"""

def gsl_permutation_get(p, i):
    if _vector.gsl_check_range and i >= p.size:
        gsl_error('index out of range', 4)
        return 0
    return p.data[0][p.data[1] + i]
from .._err import gsl_error
from ..vector import vector as _vector
