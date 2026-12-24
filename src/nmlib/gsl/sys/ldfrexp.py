"""Translated from sys/ldfrexp.c of the GNU Scientific Library 2.9.
Copyright (C) 2002, Gert Van den Eynde
Copyright (C) 2007, Brian Gough
Copyright (C) 2026 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _frexp, _ldexp

def gsl_ldexp(x, e):
    return _ldexp(x, e)

def gsl_frexp(x, e):
    return _frexp(x, e)
