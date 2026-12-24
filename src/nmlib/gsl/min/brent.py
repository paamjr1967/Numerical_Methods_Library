"""Translated from min/brent.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _fdiv, _ps
from .._types import gsl_min_fminimizer_type

class brent_state_t(_Struct):
    __slots__ = ('d', 'e', 'v', 'w', 'f_v', 'f_w')

    def __init__(self, d=0.0, e=0.0, v=0.0, w=0.0, f_v=0.0, f_w=0.0):
        self.d = d
        self.e = e
        self.v = v
        self.w = w
        self.f_v = f_v
        self.f_w = f_w

    def copy(self):
        return brent_state_t(self.d, self.e, self.v, self.w, self.f_v, self.f_w)

def brent_init(vstate, f, x_minimum, f_minimum, x_lower, f_lower, x_upper, f_upper):
    state = _ps(vstate, brent_state_t)
    golden = 0.381966
    v = x_lower + golden * (x_upper - x_lower)
    w = v
    f_vw = [0.0]
    x_minimum = 0.0
    f_minimum = 0.0
    f_lower = 0.0
    f_upper = 0.0
    state.v = v
    state.w = w
    state.d = 0.0
    state.e = 0.0
    f_vw[0] = f.function(v, f.params)
    if not gsl_finite(f_vw[0]):
        gsl_error('computed function value is infinite or NaN', 9)
        return 9
    state.f_v = f_vw[0]
    state.f_w = f_vw[0]
    return 0

def brent_iterate(vstate, f, x_minimum, f_minimum, x_lower, f_lower, x_upper, f_upper):
    state = _ps(vstate, brent_state_t)
    x_left = x_lower[0][x_lower[1]]
    x_right = x_upper[0][x_upper[1]]
    z = x_minimum[0][x_minimum[1]]
    d = state.e
    e = state.d
    f_u = [0.0]
    v = state.v
    w = state.w
    f_v = state.f_v
    f_w = state.f_w
    f_z = f_minimum[0][f_minimum[1]]
    golden = 0.381966
    w_lower = z - x_left
    w_upper = x_right - z
    tolerance = 1.4901161193847656e-08 * abs(z)
    p = 0.0
    q = 0.0
    r = 0.0
    midpoint = 0.5 * (x_left + x_right)
    if abs(e) > tolerance:
        r = (z - w) * (f_z - f_v)
        q = (z - v) * (f_z - f_w)
        p = (z - v) * q - (z - w) * r
        q = 2.0 * (q - r)
        if q > 0.0:
            p = -p
        else:
            q = -q
        r = e
        e = d
    if (abs(p) < abs(0.5 * q * r) and p > -q * w_lower) and p < q * w_upper:
        t2 = 2.0 * tolerance
        d = p / q if q else _fdiv(p, q)
        u = z + d
        if u - x_left < t2 or x_right - u < t2:
            d = tolerance if z < midpoint else -tolerance
    else:
        e = x_right - z if z < midpoint else -(z - x_left)
        d = golden * e
    if abs(d) >= tolerance:
        u = z + d
    else:
        u = z + (tolerance if d > 0.0 else -tolerance)
    state.e = e
    state.d = d
    f_u[0] = f.function(u, f.params)
    if not gsl_finite(f_u[0]):
        gsl_error('computed function value is infinite or NaN', 9)
        return 9
    if f_u[0] <= f_z:
        if u < z:
            x_upper[0][x_upper[1]] = z
            f_upper[0][f_upper[1]] = f_z
        else:
            x_lower[0][x_lower[1]] = z
            f_lower[0][f_lower[1]] = f_z
        state.v = w
        state.f_v = f_w
        state.w = z
        state.f_w = f_z
        x_minimum[0][x_minimum[1]] = u
        f_minimum[0][f_minimum[1]] = f_u[0]
        return 0
    else:
        if u < z:
            x_lower[0][x_lower[1]] = u
            f_lower[0][f_lower[1]] = f_u[0]
        else:
            x_upper[0][x_upper[1]] = u
            f_upper[0][f_upper[1]] = f_u[0]
        if f_u[0] <= f_w or w == z:
            state.v = w
            state.f_v = f_w
            state.w = u
            state.f_w = f_u[0]
            return 0
        elif (f_u[0] <= f_v or v == z) or v == w:
            state.v = u
            state.f_v = f_u[0]
            return 0
    return 0
brent_type = gsl_min_fminimizer_type('brent', 48, brent_init, brent_iterate)
gsl_min_fminimizer_brent = brent_type
from .._err import gsl_error
from ..sys.infnan import gsl_finite
