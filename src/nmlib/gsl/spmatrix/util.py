"""Translated from spmatrix/util.c of the GNU Scientific Library 2.9.
Copyright (C) 2012, 2013, 2014, 2015, 2016, 2017, 2018 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _N

def gsl_spmatrix_cumsum(n, c):
    c_b, c_o = c or _N
    sum = 0
    for k in range(n):
        ck = c_b[c_o + k]
        c_b[c_o + k] = sum
        sum += ck
    c_b[c_o + n] = sum
