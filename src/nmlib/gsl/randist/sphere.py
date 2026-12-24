"""Translated from randist/sphere.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2004, 2007 James Theiler, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _cos, _fdiv, _sin, _sqrt

def gsl_ran_dir_2d(r, x, y):
    while True:
        u = -1.0 + 2.0 * gsl_rng_uniform(r)
        v = -1.0 + 2.0 * gsl_rng_uniform(r)
        s = u * u + v * v
        if not (s > 1.0 or s == 0.0):
            break
    x[0][x[1]] = (u * u - v * v) / s if s else _fdiv(u * u - v * v, s)
    y[0][y[1]] = 2.0 * u * v / s if s else _fdiv(2.0 * u * v, s)

def gsl_ran_dir_2d_trig_method(r, x, y):
    t = 6.283185307179586 * gsl_rng_uniform(r)
    x[0][x[1]] = _cos(t)
    y[0][y[1]] = _sin(t)

def gsl_ran_dir_3d(r, x, y, z):
    while True:
        x[0][x[1]] = -1.0 + 2.0 * gsl_rng_uniform(r)
        y[0][y[1]] = -1.0 + 2.0 * gsl_rng_uniform(r)
        s = x[0][x[1]] * x[0][x[1]] + y[0][y[1]] * y[0][y[1]]
        if not s > 1.0:
            break
    z[0][z[1]] = -1.0 + 2.0 * s
    a = 2.0 * _sqrt(1.0 - s)
    x[0][x[1]] *= a
    y[0][y[1]] *= a

def gsl_ran_dir_nd(r, n, x):
    x_b, x_o = x or _N
    d = 0.0
    while True:
        for i in range(n):
            x_b[x_o + i] = gsl_ran_gaussian(r, 1.0)
            d += x_b[x_o + i] * x_b[x_o + i]
        if not d == 0.0:
            break
    d = _sqrt(d)
    for i in range(n):
        x_b[x_o + i] = x_b[x_o + i] / d if d else _fdiv(x_b[x_o + i], d)
from ..randist.gauss import gsl_ran_gaussian
from ..rng.inline import gsl_rng_uniform
