"""Translated from cdf/betainv.c of the GNU Scientific Library 2.9.
Copyright (C) 2004 Free Software Foundation, Inc.
Copyright (C) 2006, 2007 Brian Gough
Copyright (C) 2026 Patrick Alken
Modified for GSL by Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _exp, _fdiv, _log, _nan, _ps, _sqrt

class betainv_params(_Struct):
    __slots__ = ('a', 'b', 'lnbeta', 't', 'logt', 'upper')

    def __init__(self, a=0.0, b=0.0, lnbeta=0.0, t=0.0, logt=0.0, upper=0):
        self.a = a
        self.b = b
        self.lnbeta = lnbeta
        self.t = t
        self.logt = logt
        self.upper = upper

    def copy(self):
        return betainv_params(self.a, self.b, self.lnbeta, self.t, self.logt, self.upper)

def cdf_invert(fn, params, x0, lo, hi, result):
    x = x0
    gprev = 0.0
    nflat = 0
    if not (x > lo and x < hi):
        if lo > 0.0 and gsl_finite(hi):
            x = 0.5 * lo + 0.5 * hi
        elif gsl_finite(hi):
            x = hi / 1024.0
        else:
            x = 4.0 * lo if lo > 0.0 else 1.0
    for iter in range(300):
        g = [0.0]
        u = [0.0]
        d = [0.0]
        status = fn(x, params, (g, 0), (u, 0), (d, 0))
        if status:
            return status
        nflat = nflat + 1 if g[0] == gprev and abs(g[0]) <= 1.4901161193847656e-08 else 0
        gprev = g[0]
        if abs(g[0]) <= 4.440892098500626e-16 or nflat >= 2:
            result[0][result[1]] = x
            return 0
        if g[0] < 0.0:
            lo = x
        else:
            hi = x
        h = u[0]
        if abs(0.5 * u[0] * d[0]) < 0.5:
            h = _fdiv(u[0], 1.0 - 0.5 * u[0] * d[0])
        if h != 0.0 and abs(h) <= 8.881784197001252e-16 * abs(x):
            result[0][result[1]] = x - h
            return 0
        xn = x - h
        if not (xn > lo and xn < hi) or not gsl_finite(xn):
            if lo > 0.0 and gsl_finite(hi):
                xn = _sqrt(lo) * _sqrt(hi) if hi > 4.0 * lo else 0.5 * lo + 0.5 * hi
            elif gsl_finite(hi):
                xn = hi / 1024.0 if lo == 0.0 else 0.5 * lo + 0.5 * hi
            else:
                xn = 4.0 * (x if x > lo else lo)
            if not (xn > lo and xn < hi):
                result[0][result[1]] = x
                return 0
        if abs(xn - x) <= 8.881784197001252e-16 * abs(xn) or (gsl_finite(hi) and hi - lo <= 8.881784197001252e-16 * hi):
            result[0][result[1]] = xn
            return 0
        x = xn
    result[0][result[1]] = x
    return 11

def betainv_fn(x, vparams, g, u, d):
    p = _ps(vparams, betainv_params)
    a = p.a
    b = p.b
    logx = _log(x)
    log1mx = gsl_sf_log1p(-x)
    logpdf = (a - 1.0) * logx + (b - 1.0) * log1mx - p.lnbeta
    T = 0.0
    if p.upper:
        logbound = b * log1mx - _log(b) - p.lnbeta + ((a - 1.0) * logx if a < 1.0 else 0.0)
        if logbound > -760.0:
            T = gsl_cdf_beta_Q(x, a, b)
    else:
        logbound = a * logx - _log(a) - p.lnbeta + ((b - 1.0) * log1mx if b < 1.0 else 0.0)
        if logbound > -760.0:
            T = gsl_cdf_beta_P(x, a, b)
    r = (T / p.t if p.t else _fdiv(T, p.t)) - 1.0
    u[0][u[1]] = 0.0 if r == 0.0 else _exp(_log(abs(r)) + p.logt - logpdf)
    if (r < 0.0) != (p.upper != 0):
        u[0][u[1]] = -u[0][u[1]]
    g[0][g[1]] = -r if p.upper else r
    d[0][d[1]] = ((a - 1.0) / x if x else _fdiv(a - 1.0, x)) - _fdiv(b - 1.0, 1.0 - x)
    return 0

def betainv_logx_of_eta(eta, s2, c2):
    e2 = 0.5 * eta * eta
    ls2 = _log(s2)
    lc2 = _log(c2)
    hi = ls2
    lo = ls2 - ((e2 - c2 * lc2) / s2 if s2 else _fdiv(e2 - c2 * lc2, s2)) - 1.0
    v = (-e2 + s2 * ls2 + c2 * lc2) / s2 if s2 else _fdiv(-e2 + s2 * ls2 + c2 * lc2, s2)
    if not (v > lo and v < hi):
        v = 0.5 * (lo + hi)
    for i in range(100):
        ev = _exp(v)
        F = s2 * (v - ls2) + c2 * (gsl_sf_log1p(-ev) - lc2) + e2
        dF = s2 - _fdiv(c2 * ev, 1.0 - ev)
        if F < 0.0:
            lo = v
        else:
            hi = v
        vn = v - (F / dF if dF else _fdiv(F, dF))
        if not (vn > lo and vn < hi):
            vn = 0.5 * (lo + hi)
        if abs(vn - v) <= 1.4901161193847656e-08 * (1.0 + abs(v)):
            return vn
        v = vn
    return v

def betainv_x_of_eta(eta, s2, c2):
    if abs(eta) < 1e-08:
        return s2 + _sqrt(s2 * c2) * eta
    elif eta < 0.0:
        return _exp(betainv_logx_of_eta(eta, s2, c2))
    else:
        return -gsl_sf_expm1(betainv_logx_of_eta(-eta, c2, s2))

def betainv_start(t, a, b, lnbeta):
    if t <= 0.01:
        if a < 1.0:
            use_bounds = 1
        elif a < 30.0:
            use_bounds = b < 1.0
        elif b < 0.5:
            use_bounds = 1
        elif b < 5.0:
            use_bounds = t < 0.0001
        else:
            use_bounds = 0
    else:
        use_bounds = 1 if a < 1.0 or b < 1.0 else 0
    if use_bounds:
        c1 = _fdiv(a + b, a + 1.0)
        c2 = _fdiv((a + b) * (a + b + 1.0), (a + 1.0) * (a + 2.0))
        lnum = _log(t) + _log(a) + lnbeta
        x = 0.0
        for i in range(3):
            lx = (lnum - _log(1.0 + x * (c1 + c2 * x)) - b * gsl_sf_log1p(-x)) / a if a else _fdiv(lnum - _log(1.0 + x * (c1 + c2 * x)) - b * gsl_sf_log1p(-x), a)
            if not lx < 0.0:
                return -1.0
            x = _exp(lx)
        return x
    else:
        r = a + b
        s2 = a / r if r else _fdiv(a, r)
        c2 = b / r if r else _fdiv(b, r)
        sc = _sqrt(s2 * c2)
        eta0 = _fdiv(gsl_cdf_ugaussian_Pinv(t), _sqrt(r))
        x0 = betainv_x_of_eta(eta0, s2, c2)
        if abs(eta0) < 0.0001 or x0 == s2:
            eta1 = _fdiv(-(1.0 - 2.0 * s2), 3.0 * sc)
        else:
            eta1 = _log(_fdiv(eta0 * sc, x0 - s2)) / eta0 if eta0 else _fdiv(_log(_fdiv(eta0 * sc, x0 - s2)), eta0)
        return betainv_x_of_eta(eta0 + (eta1 / r if r else _fdiv(eta1, r)), s2, c2)

def betainv(p, q, a, b, upper, x):
    params = betainv_params()
    params.a = a
    params.b = b
    params.lnbeta = gsl_sf_lnbeta(a, b)
    params.t = q if upper else p
    params.logt = _log(params.t)
    params.upper = upper
    if ((_log(p) + _log(a) + params.lnbeta) / a if a else _fdiv(_log(p) + _log(a) + params.lnbeta, a)) < -745.13:
        x[0][x[1]] = 0.0
        return 0
    elif ((_log(q) + _log(b) + params.lnbeta) / b if b else _fdiv(_log(q) + _log(b) + params.lnbeta, b)) < -37.43:
        x[0][x[1]] = 1.0
        return 0
    if upper:
        y0 = betainv_start(q, b, a, params.lnbeta)
        x0 = 1.0 - y0 if y0 > 0.0 else 0.5
        if x0 >= 1.0:
            x0 = 0.9999999999999999
    else:
        x0 = betainv_start(p, a, b, params.lnbeta)
        if not x0 > 0.0:
            x0 = 0.5
    return cdf_invert(betainv_fn, params, x0, 0.0, 1.0, x)

def gsl_cdf_beta_Pinv(P, a, b):
    x = [0.0]
    if not (P >= 0.0 and P <= 1.0):
        gsl_error('P must be in range 0 <= P <= 1', 1)
        return _nan
    elif not a > 0.0:
        gsl_error('a must be positive', 1)
        return _nan
    elif not b > 0.0:
        gsl_error('b must be positive', 1)
        return _nan
    elif P == 0.0:
        return 0.0
    elif P == 1.0:
        return 1.0
    status = betainv(P, 1.0 - P, a, b, P > 0.5, (x, 0))
    if status:
        gsl_error('inverse failed to converge', 5)
        return _nan
    return x[0]

def gsl_cdf_beta_Qinv(Q, a, b):
    x = [0.0]
    if not (Q >= 0.0 and Q <= 1.0):
        gsl_error('Q must be in range 0 <= Q <= 1', 1)
        return _nan
    elif not a > 0.0:
        gsl_error('a must be positive', 1)
        return _nan
    elif not b > 0.0:
        gsl_error('b must be positive', 1)
        return _nan
    elif Q == 0.0:
        return 1.0
    elif Q == 1.0:
        return 0.0
    status = betainv(1.0 - Q, Q, a, b, Q <= 0.5, (x, 0))
    if status:
        gsl_error('inverse failed to converge', 5)
        return _nan
    return x[0]
from ..cdf.beta import gsl_cdf_beta_P, gsl_cdf_beta_Q
from ..cdf.gaussinv import gsl_cdf_ugaussian_Pinv
from .._err import gsl_error
from ..sys.infnan import gsl_finite
from ..specfunc.exp_.expm1 import gsl_sf_expm1
from ..specfunc.gamma_.lnbeta import gsl_sf_lnbeta
from ..specfunc.log_.log1p import gsl_sf_log1p
