"""Translated from specfunc/inline.c of the GNU Scientific Library 2.9.
Copyright (C) 2019 Patrick Alken
GNU General Public License, version 3 or later.
"""

def gsl_sf_alf_array_index(l, m, lmax):
    return ((m * (2 * lmax + 1 - m) & 18446744073709551615) >> 1) + l

def gsl_sf_alf_nlm(lmax, mmax):
    M = lmax if mmax > lmax else mmax
    return (lmax + 1) * (M + 1) - (M * (M + 1) >> 1) & 18446744073709551615

def gsl_sf_legendre_array_index(l, m):
    return (l * (l + 1) >> 1) + m
