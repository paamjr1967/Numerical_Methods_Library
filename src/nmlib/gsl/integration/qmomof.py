"""Translated from integration/qmomof.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _cos, _fdiv, _sin
from .._types import gsl_integration_qawo_table

def gsl_integration_qawo_table_alloc(omega, L, sine, n):
    if n == 0:
        gsl_error('table length n must be positive integer', 1)
        return None
    t = gsl_integration_qawo_table()
    if t is None:
        gsl_error('failed to allocate space for qawo_table struct', 8)
        return None
    chebmo = ([0.0] * (25 * n), 0)
    if chebmo is None:
        gsl_error('failed to allocate space for chebmo block', 8)
        return None
    t.n = n
    t.sine = sine
    t.omega = omega
    t.L = L
    t.par = 0.5 * omega * L
    t.chebmo = chebmo
    scale = 1.0
    for i in range(t.n):
        compute_moments(t.par * scale, (t.chebmo[0], t.chebmo[1] + 25 * i))
        scale *= 0.5
    return t

def gsl_integration_qawo_table_set(t, omega, L, sine):
    t.omega = omega
    t.sine = sine
    t.L = L
    t.par = 0.5 * omega * L
    scale = 1.0
    for i in range(t.n):
        compute_moments(t.par * scale, (t.chebmo[0], t.chebmo[1] + 25 * i))
        scale *= 0.5
    return 0

def gsl_integration_qawo_table_set_length(t, L):
    if L == t.L:
        return 0
    t.L = L
    t.par = 0.5 * t.omega * L
    scale = 1.0
    for i in range(t.n):
        compute_moments(t.par * scale, (t.chebmo[0], t.chebmo[1] + 25 * i))
        scale *= 0.5
    return 0

def gsl_integration_qawo_table_free(t):
    if not t is not None:
        return

def compute_moments(par, chebmo):
    chebmo_b, chebmo_o = chebmo or _N
    v = [0.0] * 28
    d = [0.0] * 25
    d1 = [0.0] * 25
    d2 = [0.0] * 25
    noeq = 25
    par2 = par * par
    par4 = par2 * par2
    par22 = par2 + 2.0
    sinpar = _sin(par)
    cospar = _cos(par)
    ac = 8.0 * cospar
    as_ = 24.0 * par * sinpar
    v[0] = 2.0 * sinpar / par if par else _fdiv(2.0 * sinpar, par)
    v[1] = (8.0 * cospar + ((2.0 * par2 - 8.0) * sinpar / par if par else _fdiv((2.0 * par2 - 8.0) * sinpar, par))) / par2 if par2 else _fdiv(8.0 * cospar + ((2.0 * par2 - 8.0) * sinpar / par if par else _fdiv((2.0 * par2 - 8.0) * sinpar, par)), par2)
    v[2] = (32.0 * (par2 - 12.0) * cospar + (2.0 * ((par2 - 80.0) * par2 + 192.0) * sinpar / par if par else _fdiv(2.0 * ((par2 - 80.0) * par2 + 192.0) * sinpar, par))) / par4 if par4 else _fdiv(32.0 * (par2 - 12.0) * cospar + (2.0 * ((par2 - 80.0) * par2 + 192.0) * sinpar / par if par else _fdiv(2.0 * ((par2 - 80.0) * par2 + 192.0) * sinpar, par)), par4)
    if abs(par) <= 24.0:
        an = 6.0
        for k in range(noeq - 1 & 18446744073709551615):
            an2 = an * an
            d[k] = -2.0 * (an2 - 4.0) * (par22 - 2.0 * an2)
            d2[k] = (an - 1.0) * (an - 2.0) * par2
            d1[k + 1] = (an + 3.0) * (an + 4.0) * par2
            v[k + 3] = as_ - (an2 - 4.0) * ac
            an = an + 2.0
        an2 = an * an
        d[noeq - 1] = -2.0 * (an2 - 4.0) * (par22 - 2.0 * an2)
        v[noeq + 2] = as_ - (an2 - 4.0) * ac
        v[3] = v[3] - 56.0 * par2 * v[2]
        ass = par * sinpar
        asap = ((((((((210.0 * par2 - 1.0) * cospar - (105.0 * par2 - 63.0) * ass) / an2 if an2 else _fdiv((210.0 * par2 - 1.0) * cospar - (105.0 * par2 - 63.0) * ass, an2)) - (1.0 - 15.0 * par2) * cospar + 15.0 * ass) / an2 if an2 else _fdiv((((210.0 * par2 - 1.0) * cospar - (105.0 * par2 - 63.0) * ass) / an2 if an2 else _fdiv((210.0 * par2 - 1.0) * cospar - (105.0 * par2 - 63.0) * ass, an2)) - (1.0 - 15.0 * par2) * cospar + 15.0 * ass, an2)) - cospar + 3.0 * ass) / an2 if an2 else _fdiv((((((210.0 * par2 - 1.0) * cospar - (105.0 * par2 - 63.0) * ass) / an2 if an2 else _fdiv((210.0 * par2 - 1.0) * cospar - (105.0 * par2 - 63.0) * ass, an2)) - (1.0 - 15.0 * par2) * cospar + 15.0 * ass) / an2 if an2 else _fdiv((((210.0 * par2 - 1.0) * cospar - (105.0 * par2 - 63.0) * ass) / an2 if an2 else _fdiv((210.0 * par2 - 1.0) * cospar - (105.0 * par2 - 63.0) * ass, an2)) - (1.0 - 15.0 * par2) * cospar + 15.0 * ass, an2)) - cospar + 3.0 * ass, an2)) - cospar) / an2 if an2 else _fdiv((((((((210.0 * par2 - 1.0) * cospar - (105.0 * par2 - 63.0) * ass) / an2 if an2 else _fdiv((210.0 * par2 - 1.0) * cospar - (105.0 * par2 - 63.0) * ass, an2)) - (1.0 - 15.0 * par2) * cospar + 15.0 * ass) / an2 if an2 else _fdiv((((210.0 * par2 - 1.0) * cospar - (105.0 * par2 - 63.0) * ass) / an2 if an2 else _fdiv((210.0 * par2 - 1.0) * cospar - (105.0 * par2 - 63.0) * ass, an2)) - (1.0 - 15.0 * par2) * cospar + 15.0 * ass, an2)) - cospar + 3.0 * ass) / an2 if an2 else _fdiv((((((210.0 * par2 - 1.0) * cospar - (105.0 * par2 - 63.0) * ass) / an2 if an2 else _fdiv((210.0 * par2 - 1.0) * cospar - (105.0 * par2 - 63.0) * ass, an2)) - (1.0 - 15.0 * par2) * cospar + 15.0 * ass) / an2 if an2 else _fdiv((((210.0 * par2 - 1.0) * cospar - (105.0 * par2 - 63.0) * ass) / an2 if an2 else _fdiv((210.0 * par2 - 1.0) * cospar - (105.0 * par2 - 63.0) * ass, an2)) - (1.0 - 15.0 * par2) * cospar + 15.0 * ass, an2)) - cospar + 3.0 * ass, an2)) - cospar, an2)
        v[noeq + 2] = v[noeq + 2] - 2.0 * asap * par2 * (an - 1.0) * (an - 2.0)
        dgtsl(noeq, (d1, 0), (d, 0), (d2, 0), (v, 3))
    else:
        an = 4.0
        for k in range(3, 13):
            an2 = an * an
            v[k] = _fdiv((an2 - 4.0) * (2.0 * (par22 - 2.0 * an2) * v[k - 1] - ac) + as_ - par2 * (an + 1.0) * (an + 2.0) * v[k - 2], par2 * (an - 1.0) * (an - 2.0))
            an = an + 2.0
    for i in range(13):
        chebmo_b[chebmo_o + 2 * i] = v[i]
    v[0] = 2.0 * (sinpar - par * cospar) / par2 if par2 else _fdiv(2.0 * (sinpar - par * cospar), par2)
    v[1] = ((18.0 - (48.0 / par2 if par2 else _fdiv(48.0, par2))) * sinpar / par2 if par2 else _fdiv((18.0 - (48.0 / par2 if par2 else _fdiv(48.0, par2))) * sinpar, par2)) + ((-2.0 + (48.0 / par2 if par2 else _fdiv(48.0, par2))) * cospar / par if par else _fdiv((-2.0 + (48.0 / par2 if par2 else _fdiv(48.0, par2))) * cospar, par))
    ac = -24.0 * par * cospar
    as_ = -8.0 * sinpar
    if abs(par) <= 24.0:
        an = 5.0
        for k in range(noeq - 1 & 18446744073709551615):
            an2 = an * an
            d[k] = -2.0 * (an2 - 4.0) * (par22 - 2.0 * an2)
            d2[k] = (an - 1.0) * (an - 2.0) * par2
            d1[k + 1] = (an + 3.0) * (an + 4.0) * par2
            v[k + 2] = ac + (an2 - 4.0) * as_
            an = an + 2.0
        an2 = an * an
        d[noeq - 1] = -2.0 * (an2 - 4.0) * (par22 - 2.0 * an2)
        v[noeq + 1] = ac + (an2 - 4.0) * as_
        v[2] = v[2] - 42.0 * par2 * v[1]
        ass = par * cospar
        asap = ((((((((105.0 * par2 - 63.0) * ass - (210.0 * par2 - 1.0) * sinpar) / an2 if an2 else _fdiv((105.0 * par2 - 63.0) * ass - (210.0 * par2 - 1.0) * sinpar, an2)) + (15.0 * par2 - 1.0) * sinpar - 15.0 * ass) / an2 if an2 else _fdiv((((105.0 * par2 - 63.0) * ass - (210.0 * par2 - 1.0) * sinpar) / an2 if an2 else _fdiv((105.0 * par2 - 63.0) * ass - (210.0 * par2 - 1.0) * sinpar, an2)) + (15.0 * par2 - 1.0) * sinpar - 15.0 * ass, an2)) - sinpar - 3.0 * ass) / an2 if an2 else _fdiv((((((105.0 * par2 - 63.0) * ass - (210.0 * par2 - 1.0) * sinpar) / an2 if an2 else _fdiv((105.0 * par2 - 63.0) * ass - (210.0 * par2 - 1.0) * sinpar, an2)) + (15.0 * par2 - 1.0) * sinpar - 15.0 * ass) / an2 if an2 else _fdiv((((105.0 * par2 - 63.0) * ass - (210.0 * par2 - 1.0) * sinpar) / an2 if an2 else _fdiv((105.0 * par2 - 63.0) * ass - (210.0 * par2 - 1.0) * sinpar, an2)) + (15.0 * par2 - 1.0) * sinpar - 15.0 * ass, an2)) - sinpar - 3.0 * ass, an2)) - sinpar) / an2 if an2 else _fdiv((((((((105.0 * par2 - 63.0) * ass - (210.0 * par2 - 1.0) * sinpar) / an2 if an2 else _fdiv((105.0 * par2 - 63.0) * ass - (210.0 * par2 - 1.0) * sinpar, an2)) + (15.0 * par2 - 1.0) * sinpar - 15.0 * ass) / an2 if an2 else _fdiv((((105.0 * par2 - 63.0) * ass - (210.0 * par2 - 1.0) * sinpar) / an2 if an2 else _fdiv((105.0 * par2 - 63.0) * ass - (210.0 * par2 - 1.0) * sinpar, an2)) + (15.0 * par2 - 1.0) * sinpar - 15.0 * ass, an2)) - sinpar - 3.0 * ass) / an2 if an2 else _fdiv((((((105.0 * par2 - 63.0) * ass - (210.0 * par2 - 1.0) * sinpar) / an2 if an2 else _fdiv((105.0 * par2 - 63.0) * ass - (210.0 * par2 - 1.0) * sinpar, an2)) + (15.0 * par2 - 1.0) * sinpar - 15.0 * ass) / an2 if an2 else _fdiv((((105.0 * par2 - 63.0) * ass - (210.0 * par2 - 1.0) * sinpar) / an2 if an2 else _fdiv((105.0 * par2 - 63.0) * ass - (210.0 * par2 - 1.0) * sinpar, an2)) + (15.0 * par2 - 1.0) * sinpar - 15.0 * ass, an2)) - sinpar - 3.0 * ass, an2)) - sinpar, an2)
        v[noeq + 1] = v[noeq + 1] - 2.0 * asap * par2 * (an - 1.0) * (an - 2.0)
        dgtsl(noeq, (d1, 0), (d, 0), (d2, 0), (v, 2))
    else:
        an = 3.0
        for k in range(2, 12):
            an2 = an * an
            v[k] = _fdiv((an2 - 4.0) * (2.0 * (par22 - 2.0 * an2) * v[k - 1] + as_) + ac - par2 * (an + 1.0) * (an + 2.0) * v[k - 2], par2 * (an - 1.0) * (an - 2.0))
            an = an + 2.0
    for i in range(12):
        chebmo_b[chebmo_o + (2 * i + 1)] = v[i]

def dgtsl(n, c, d, e, b):
    c_b, c_o = c or _N
    d_b, d_o = d or _N
    e_b, e_o = e or _N
    b_b, b_o = b or _N
    c_b[c_o] = d_b[d_o]
    if n == 0:
        return 0
    if n == 1:
        b_b[b_o] = b_b[b_o] / d_b[d_o] if d_b[d_o] else _fdiv(b_b[b_o], d_b[d_o])
        return 0
    d_b[d_o] = e_b[e_o]
    e_b[e_o] = 0.0
    e_b[e_o + (n - 1)] = 0.0
    for k in range(n - 1 & 18446744073709551615):
        k1 = k + 1
        if abs(c_b[c_o + k1]) >= abs(c_b[c_o + k]):
            t = c_b[c_o + k1]
            c_b[c_o + k1] = c_b[c_o + k]
            c_b[c_o + k] = t
            t = d_b[d_o + k1]
            d_b[d_o + k1] = d_b[d_o + k]
            d_b[d_o + k] = t
            t = e_b[e_o + k1]
            e_b[e_o + k1] = e_b[e_o + k]
            e_b[e_o + k] = t
            t = b_b[b_o + k1]
            b_b[b_o + k1] = b_b[b_o + k]
            b_b[b_o + k] = t
        if c_b[c_o + k] == 0.0:
            return -1
        t = _fdiv(-c_b[c_o + k1], c_b[c_o + k])
        c_b[c_o + k1] = d_b[d_o + k1] + t * d_b[d_o + k]
        d_b[d_o + k1] = e_b[e_o + k1] + t * e_b[e_o + k]
        e_b[e_o + k1] = 0.0
        b_b[b_o + k1] = b_b[b_o + k1] + t * b_b[b_o + k]
    if c_b[c_o + (n - 1)] == 0.0:
        return -1
    b_b[b_o + (n - 1)] = _fdiv(b_b[b_o + (n - 1)], c_b[c_o + (n - 1)])
    b_b[b_o + (n - 2)] = _fdiv(b_b[b_o + (n - 2)] - d_b[d_o + (n - 2)] * b_b[b_o + (n - 1)], c_b[c_o + (n - 2)])
    for k in range(n, 2, -1):
        kb = k - 3 & 18446744073709551615
        b_b[b_o + kb] = _fdiv(b_b[b_o + kb] - d_b[d_o + kb] * b_b[b_o + (kb + 1)] - e_b[e_o + kb] * b_b[b_o + (kb + 2)], c_b[c_o + kb])
    return 0
from .._err import gsl_error
