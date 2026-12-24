"""Translated from dht/dht.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Copyright (C) 2009 Brian Gough
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _fdiv
from .._types import gsl_dht_struct, gsl_sf_result_struct

def gsl_dht_alloc(size):
    if size == 0:
        gsl_error('size == 0', 1)
        return None
    t = gsl_dht_struct()
    if t is None:
        gsl_error('out of memory', 8)
        return None
    t.size = size
    t.xmax = -1.0
    t.nu = -1.0
    t.j = ([0.0] * (size + 2), 0)
    if t.j is None:
        gsl_error('could not allocate memory for j', 8)
        return None
    t.Jjj = ([0.0] * (size * (size + 1) // 2), 0)
    if t.Jjj is None:
        gsl_error('could not allocate memory for Jjj', 8)
        return None
    t.J2 = ([0.0] * (size + 1), 0)
    if t.J2 is None:
        gsl_error('could not allocate memory for J2', 8)
        return None
    return t

def dht_bessel_zeros(t):
    z = gsl_sf_result_struct()
    stat_z = 0
    t.j[0][t.j[1]] = 0.0
    for s in range(1, t.size + 2):
        stat_z += gsl_sf_bessel_zero_Jnu_e(t.nu, s, z)
        t.j[0][t.j[1] + s] = z.val
    if stat_z != 0:
        gsl_error('could not compute bessel zeroes', 5)
        return 5
    else:
        return 0

def gsl_dht_new(size, nu, xmax):
    dht = gsl_dht_alloc(size)
    if dht is None:
        return None
    status = gsl_dht_init(dht, nu, xmax)
    if status:
        return None
    return dht

def gsl_dht_init(t, nu, xmax):
    if xmax <= 0.0:
        gsl_error('xmax is not positive', 1)
        return 1
    elif nu < 0.0:
        gsl_error('nu is negative', 1)
        return 1
    else:
        stat_bz = 0
        stat_J = 0
        if nu != t.nu:
            t.nu = nu
            stat_bz = dht_bessel_zeros(t)
        jN = t.j[0][t.j[1] + (t.size + 1)]
        t.xmax = xmax
        t.kmax = jN / xmax if xmax else _fdiv(jN, xmax)
        t.J2[0][t.J2[1]] = 0.0
        for m in range(1, t.size + 1):
            J = gsl_sf_result_struct()
            stat_J += gsl_sf_bessel_Jnu_e(nu + 1.0, t.j[0][t.j[1] + m], J)
            t.J2[0][t.J2[1] + m] = J.val * J.val
        for n in range(1, t.size + 1):
            for m in range(1, n + 1):
                arg = t.j[0][t.j[1] + n] * t.j[0][t.j[1] + m] / jN if jN else _fdiv(t.j[0][t.j[1] + n] * t.j[0][t.j[1] + m], jN)
                J = gsl_sf_result_struct()
                stat_J += gsl_sf_bessel_Jnu_e(nu, arg, J)
                t.Jjj[0][t.Jjj[1] + ((n * (n - 1) & 18446744073709551615) // 2 + m - 1)] = J.val
        if stat_J != 0:
            gsl_error('error computing bessel function', 5)
            return 5
        else:
            return stat_bz

def gsl_dht_x_sample(t, n):
    return _fdiv(t.j[0][t.j[1] + (n + 1)], t.j[0][t.j[1] + (t.size + 1)]) * t.xmax

def gsl_dht_k_sample(t, n):
    return t.j[0][t.j[1] + (n + 1)] / t.xmax if t.xmax else _fdiv(t.j[0][t.j[1] + (n + 1)], t.xmax)

def gsl_dht_free(t):
    if not t is not None:
        return

def gsl_dht_apply(t, f_in, f_out):
    f_in_b, f_in_o = f_in or _N
    f_out_b, f_out_o = f_out or _N
    jN = t.j[0][t.j[1] + (t.size + 1)]
    r = t.xmax / jN if jN else _fdiv(t.xmax, jN)
    for m in range(t.size):
        sum = 0.0
        for i in range(t.size):
            if i < m:
                m_local = i
                n_local = m
            else:
                m_local = m
                n_local = i
            Y = _fdiv(t.Jjj[0][t.Jjj[1] + (n_local * (n_local + 1) // 2 + m_local)], t.J2[0][t.J2[1] + (i + 1)])
            sum += Y * f_in_b[f_in_o + i]
        f_out_b[f_out_o + m] = sum * 2.0 * r * r
    return 0
from .._err import gsl_error
from ..specfunc.bessel_Jnu import gsl_sf_bessel_Jnu_e
from ..specfunc.bessel_zero import gsl_sf_bessel_zero_Jnu_e
