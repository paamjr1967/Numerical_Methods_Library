"""Translated from sys/fcmp.c of the GNU Scientific Library 2.9.
Copyright (C) 2002 Gert Van den Eynde
Copyright (c) 1998-2000 Theodore C. Belding
GNU General Public License, version 3 or later.
"""

def gsl_fcmp(x1, x2, epsilon):
    exponent = [0]
    max_ = x1 if abs(x1) > abs(x2) else x2
    gsl_frexp(max_, (exponent, 0))
    delta = gsl_ldexp(epsilon, exponent[0])
    difference = x1 - x2
    if difference > delta:
        return 1
    elif difference < -delta:
        return -1
    else:
        return 0
from ..sys.ldfrexp import gsl_frexp, gsl_ldexp
