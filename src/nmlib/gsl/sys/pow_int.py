"""Translated from sys/pow_int.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv

def gsl_pow_2(x):
    return x * x

def gsl_pow_3(x):
    return x * x * x

def gsl_pow_4(x):
    x2 = x * x
    return x2 * x2

def gsl_pow_5(x):
    x2 = x * x
    return x2 * x2 * x

def gsl_pow_6(x):
    x2 = x * x
    return x2 * x2 * x2

def gsl_pow_7(x):
    x3 = x * x * x
    return x3 * x3 * x

def gsl_pow_8(x):
    x2 = x * x
    x4 = x2 * x2
    return x4 * x4

def gsl_pow_9(x):
    x3 = x * x * x
    return x3 * x3 * x3

def gsl_pow_int(x, n):
    if n < 0:
        x = 1.0 / x if x else _fdiv(1.0, x)
        un = -(n & 4294967295) & 4294967295
    else:
        un = n & 4294967295
    return gsl_pow_uint(x, un)

def gsl_pow_uint(x, n):
    value = 1.0
    while True:
        if n & 1:
            value *= x
        n = n >> 1
        x *= x
        if not n:
            break
    return value
