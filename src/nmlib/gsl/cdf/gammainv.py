"""Translated from cdf/gammainv.c of the GNU Scientific Library 2.9.
Copyright (C) 2003, 2007 Brian Gough
Copyright (C) 2026 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _exp, _fdiv, _inf, _log, _nan, _ps, _sqrt
from .._types import gsl_sf_result_struct

class gammainv_params(_Struct):
    __slots__ = ('a', 'lngam', 'lngam1', 't', 'logt', 'upper')

    def __init__(self, a=0.0, lngam=0.0, lngam1=0.0, t=0.0, logt=0.0, upper=0):
        self.a = a
        self.lngam = lngam
        self.lngam1 = lngam1
        self.t = t
        self.logt = logt
        self.upper = upper

    def copy(self):
        return gammainv_params(self.a, self.lngam, self.lngam1, self.t, self.logt, self.upper)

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

def gammainv_fn(x, vparams, g, u, d):
    p = _ps(vparams, gammainv_params)
    a = p.a
    logx = _log(x)
    logpdf = -x + (a - 1.0) * logx - p.lngam
    T = 0.0
    result = gsl_sf_result_struct()
    if p.upper:
        logbound = logpdf + _log(_fdiv(x, x - a + 1.0)) if x > a else 0.0
        if logbound > -750.0:
            gsl_sf_gamma_inc_Q_e(a, x, result)
            T = result.val
    elif a * logx - p.lngam1 > -750.0:
        gsl_sf_gamma_inc_P_e(a, x, result)
        T = result.val
    r = (T / p.t if p.t else _fdiv(T, p.t)) - 1.0
    u[0][u[1]] = 0.0 if r == 0.0 else _exp(_log(abs(r)) + p.logt - logpdf)
    if (r < 0.0) != (p.upper != 0):
        u[0][u[1]] = -u[0][u[1]]
    g[0][g[1]] = -r if p.upper else r
    d[0][d[1]] = ((a - 1.0) / x if x else _fdiv(a - 1.0, x)) - 1.0
    return 0

def gammainv_lambda(eta):
    s = 0.5 * eta * eta
    if abs(eta) < 1e-08:
        return 1.0 + eta
    if eta < 0.0:
        lambda_ = _exp(-1.0 - s)
        if eta > -1.0:
            lambda_ = lambda_ if lambda_ > 1.0 + eta + eta * eta / 3.0 else 1.0 + eta + eta * eta / 3.0
    else:
        lambda_ = 1.0 + eta + eta * eta / 3.0 if eta < 1.0 else 1.0 + s + _log(1.0 + s)
    for i in range(100):
        F = lambda_ - 1.0 - _log(lambda_) - s
        dF = 1.0 - (1.0 / lambda_ if lambda_ else _fdiv(1.0, lambda_))
        ln = lambda_ - (F / dF if dF else _fdiv(F, dF))
        if ln <= 0.0:
            ln = 0.5 * lambda_
        if abs(ln - lambda_) <= 1.4901161193847656e-08 * lambda_:
            return ln
        lambda_ = ln
    return lambda_

def gammainv_start(p, q, a, lngam, lngam1, upper, zero):
    logp = gsl_sf_log1p(-q) if upper else _log(p)
    logq = _log(q) if upper else gsl_sf_log1p(-p)
    logr = (logp + lngam1) / a if a else _fdiv(logp + lngam1, a)
    zero[0][zero[1]] = 0
    if logr < _log(0.2 * (1.0 + a)):
        a1 = a + 1.0
        a2 = a + 2.0
        a3 = a + 3.0
        a4 = a + 4.0
        c2 = 1.0 / a1 if a1 else _fdiv(1.0, a1)
        c3 = _fdiv(3.0 * a + 5.0, 2.0 * a1 * a1 * a2)
        c4 = _fdiv(8.0 * a * a + 33.0 * a + 31.0, 3.0 * a1 * a1 * a1 * a2 * a3)
        c5 = _fdiv((((125.0 * a + 1179.0) * a + 3971.0) * a + 5661.0) * a + 2888.0, 24.0 * a1 * a1 * a1 * a1 * a2 * a2 * a3 * a4)
        if logr < -750.0:
            zero[0][zero[1]] = 1
            return 0.0
        r = _exp(logr)
        return r * (1.0 + r * (c2 + r * (c3 + r * (c4 + r * c5))))
    elif a < 10.0 and logq < -0.5 * a - lngam1:
        eta0 = -logq - lngam
        x = eta0
        i = 0
        while i < 5 and x > 1.0:
            x = eta0 + (a - 1.0) * _log(x)
            i += 1
        return x if x > 0.0 else 1.0
    elif a < 1.0:
        return _exp(logr)
    else:
        z = gsl_cdf_ugaussian_Qinv(q) if upper else gsl_cdf_ugaussian_Pinv(p)
        eta0 = _fdiv(z, _sqrt(a))
        lambda0 = gammainv_lambda(eta0)
        if abs(eta0) < 0.0001:
            eps1 = -0.3333333333333333
        else:
            eps1 = _log(_fdiv(eta0, lambda0 - 1.0)) / eta0 if eta0 else _fdiv(_log(_fdiv(eta0, lambda0 - 1.0)), eta0)
        eta = eta0 + (eps1 / a if a else _fdiv(eps1, a))
        return a * gammainv_lambda(eta)

def gammainv(p, q, a, upper, x):
    params = gammainv_params()
    zero = [0]
    params.a = a
    params.lngam = gsl_sf_lngamma(a)
    params.lngam1 = params.lngam + _log(a)
    params.t = q if upper else p
    params.logt = _log(params.t)
    params.upper = upper
    x0 = gammainv_start(p, q, a, params.lngam, params.lngam1, upper, (zero, 0))
    if zero[0]:
        x[0][x[1]] = 0.0
        return 0
    return cdf_invert(gammainv_fn, params, x0, 0.0, _inf, x)

def gsl_cdf_gamma_Pinv(P, a, b):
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
        return _inf
    status = gammainv(P, 1.0 - P, a, P > 0.5, (x, 0))
    if status:
        gsl_error('inverse failed to converge', 5)
        return _nan
    return b * x[0]

def gsl_cdf_gamma_Qinv(Q, a, b):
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
        return _inf
    elif Q == 1.0:
        return 0.0
    status = gammainv(1.0 - Q, Q, a, Q <= 0.5, (x, 0))
    if status:
        gsl_error('inverse failed to converge', 5)
        return _nan
    return b * x[0]
from ..cdf.gaussinv import gsl_cdf_ugaussian_Pinv, gsl_cdf_ugaussian_Qinv
from .._err import gsl_error
from ..sys.infnan import gsl_finite
from ..specfunc.gamma_.gamma_inc import gsl_sf_gamma_inc_P_e, gsl_sf_gamma_inc_Q_e
from ..specfunc.gamma_.lngamma import gsl_sf_lngamma
from ..specfunc.log_.log1p import gsl_sf_log1p
