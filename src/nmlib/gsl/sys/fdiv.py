"""Translated from sys/fdiv.c of the GNU Scientific Library 2.9.
Copyright (C) 2001, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv

def gsl_fdiv(x, y):
    return x / y if y else _fdiv(x, y)
