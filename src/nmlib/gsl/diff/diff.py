"""Translated from diff/diff.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 David Morrison
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _pow, _sqrt

def gsl_diff_backward(f, x, result, abserr):
    h = 1.4901161193847656e-08
    a = [0.0] * 3
    d = [0.0] * 3
    for i in range(3):
        a[i] = x + (i - 2.0) * h
        d[i] = f.function(a[i], f.params)
    for k in range(1, 4):
        for i in range(3 - k):
            d[i] = _fdiv(d[i + 1] - d[i], a[i + k] - a[i])
    a2 = abs(d[0] + d[1] + d[2])
    if a2 < 1.4901161193847656e-06:
        a2 = 1.4901161193847656e-06
    h = _sqrt(_fdiv(1.4901161193847656e-08, 2.0 * a2))
    if h > 1.4901161193847656e-06:
        h = 1.4901161193847656e-06
    result[0][result[1]] = (f.function(x, f.params) - f.function(x - h, f.params)) / h if h else _fdiv(f.function(x, f.params) - f.function(x - h, f.params), h)
    abserr[0][abserr[1]] = abs(10.0 * a2 * h)
    return 0

def gsl_diff_forward(f, x, result, abserr):
    h = 1.4901161193847656e-08
    a = [0.0] * 3
    d = [0.0] * 3
    for i in range(3):
        a[i] = x + i * h
        d[i] = f.function(a[i], f.params)
    for k in range(1, 4):
        for i in range(3 - k):
            d[i] = _fdiv(d[i + 1] - d[i], a[i + k] - a[i])
    a2 = abs(d[0] + d[1] + d[2])
    if a2 < 1.4901161193847656e-06:
        a2 = 1.4901161193847656e-06
    h = _sqrt(_fdiv(1.4901161193847656e-08, 2.0 * a2))
    if h > 1.4901161193847656e-06:
        h = 1.4901161193847656e-06
    result[0][result[1]] = (f.function(x + h, f.params) - f.function(x, f.params)) / h if h else _fdiv(f.function(x + h, f.params) - f.function(x, f.params), h)
    abserr[0][abserr[1]] = abs(10.0 * a2 * h)
    return 0

def gsl_diff_central(f, x, result, abserr):
    h = 1.4901161193847656e-08
    a = [0.0] * 4
    d = [0.0] * 4
    for i in range(4):
        a[i] = x + (i - 2.0) * h
        d[i] = f.function(a[i], f.params)
    for k in range(1, 5):
        for i in range(4 - k):
            d[i] = _fdiv(d[i + 1] - d[i], a[i + k] - a[i])
    a3 = abs(d[0] + d[1] + d[2] + d[3])
    if a3 < 1.4901161193847656e-06:
        a3 = 1.4901161193847656e-06
    h = _pow(_fdiv(1.4901161193847656e-08, 2.0 * a3), 0.3333333333333333)
    if h > 1.4901161193847656e-06:
        h = 1.4901161193847656e-06
    result[0][result[1]] = _fdiv(f.function(x + h, f.params) - f.function(x - h, f.params), 2.0 * h)
    abserr[0][abserr[1]] = abs(100.0 * a3 * h * h)
    return 0
