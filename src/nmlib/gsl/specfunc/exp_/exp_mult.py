"""Translated from specfunc/exp/exp_mult.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Copyright (C) 2026 Patrick Alken
GNU General Public License, version 3 or later.
"""
from ..._rt import _Field, _exp, _fdiv, _floor, _inf, _int, _log, _nan
from ..._types import gsl_dd, gsl_sf_result_struct

def exp_mult_reduce(t, n, c, clo):
    p = gsl_dd_two_prod(n, c)
    s = gsl_dd_two_sum(t.hi, -p.hi)
    return gsl_dd_two_sum(s.hi, s.lo + (t.lo - p.lo - n * clo))

def exp_mult_impl(x, y, val):
    ey = [0]
    m = gsl_frexp(y, (ey, 0))
    t = gsl_dd()
    f = gsl_dd()
    if x > 1500.0:
        return 16
    if x < -1500.0:
        return 15
    t.hi = x
    t.lo = 0.0
    kd = _floor(x / 0.6931471805599453 + 0.5)
    f = exp_mult_reduce(t, kd, 0.6931471805599453, 2.3190468138462996e-17)
    val[0][val[1]] = gsl_ldexp(m * (_exp(f.hi) * (1.0 + f.lo)), ey[0] + _int(kd))
    if not gsl_finite(val[0][val[1]]):
        return 16
    if abs(val[0][val[1]]) < 2.2250738585072014e-308:
        return 15
    return 0

def exp_mult_e10_impl(x, y, val, e10):
    ey = [0]
    m = gsl_frexp(y, (ey, 0))
    t = gsl_dd()
    r = gsl_dd()
    p = gsl_dd_two_prod(float(ey[0]), 0.6931471805599453)
    t = gsl_dd_two_sum(x, p.hi)
    t.lo += p.lo + ey[0] * 2.3190468138462996e-17
    nd = _floor((t.hi + _log(abs(m))) / 2.302585092994046)
    if nd > 2147483646.0:
        return 16
    if nd < -2147483647.0:
        return 15
    r = exp_mult_reduce(t, nd, 2.302585092994046, -2.1707562233822494e-16)
    val[0][val[1]] = m * (_exp(r.hi) * (1.0 + r.lo))
    e10[0][e10[1]] = _int(nd)
    return 0

def exp_mult_moderate(x, ay):
    return 1 if (x < 354.891356446692 and x > -354.19820926613204) and (ay < 1.0726246343954077e+154 and ay > 1.7900017754880496e-154) else 0

def gsl_sf_exp_mult_e(x, y, result):
    if gsl_isnan(x) or gsl_isnan(y):
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif y == 0.0:
        result.val = 0.0
        result.err = 0.0
        return 0
    stat = exp_mult_impl(x, y, (_Field(result, 'val'), 0))
    if stat == 16:
        result.val = _inf
        result.err = _inf
        gsl_error('overflow', 16)
        return 16
    elif stat == 15:
        result.val = 0.0
        result.err = 2.2250738585072014e-308
        gsl_error('underflow', 15)
        return 15
    result.err = 8.881784197001252e-16 * abs(result.val)
    return 0

def gsl_sf_exp_mult_err_e(x, dx, y, dy, result):
    if gsl_isnan(x) or gsl_isnan(y):
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif y == 0.0:
        e = [0.0]
        result.val = 0.0
        if dy != 0.0:
            stat = exp_mult_impl(x, abs(dy), (e, 0))
            if stat == 16:
                e[0] = _inf
            elif stat == 15:
                e[0] = 2.2250738585072014e-308
        result.err = e[0]
        return 0
    stat = exp_mult_impl(x, y, (_Field(result, 'val'), 0))
    if stat == 16:
        result.val = _inf
        result.err = _inf
        gsl_error('overflow', 16)
        return 16
    elif stat == 15:
        result.val = 0.0
        result.err = 2.2250738585072014e-308
        gsl_error('underflow', 15)
        return 15
    result.err = abs(result.val) * (8.881784197001252e-16 + abs(dx) + abs(dy / y if y else _fdiv(dy, y)))
    return 0

def gsl_sf_exp_mult_e10_e(x, y, result):
    if gsl_isnan(x) or gsl_isnan(y):
        result.val = _nan
        result.err = _nan
        result.e10 = 0
        gsl_error('domain error', 1)
        return 1
    elif y == 0.0:
        result.val = 0.0
        result.err = 0.0
        result.e10 = 0
        return 0
    if exp_mult_moderate(x, abs(y)):
        exp_mult_impl(x, y, (_Field(result, 'val'), 0))
        result.e10 = 0
    else:
        stat = exp_mult_e10_impl(x, y, (_Field(result, 'val'), 0), (_Field(result, 'e10'), 0))
        if stat == 16:
            result.val = _inf
            result.err = _inf
            result.e10 = 0
            gsl_error('overflow', 16)
            return 16
        elif stat == 15:
            result.val = 0.0
            result.err = 2.2250738585072014e-308
            result.e10 = 0
            gsl_error('underflow', 15)
            return 15
    result.err = 8.881784197001252e-16 * abs(result.val)
    return 0

def gsl_sf_exp_mult_err_e10_e(x, dx, y, dy, result):
    if gsl_isnan(x) or gsl_isnan(y):
        result.val = _nan
        result.err = _nan
        result.e10 = 0
        gsl_error('domain error', 1)
        return 1
    elif y == 0.0:
        result.val = 0.0
        result.err = 0.0
        result.e10 = 0
        if dy != 0.0 and exp_mult_e10_impl(x, abs(dy), (_Field(result, 'err'), 0), (_Field(result, 'e10'), 0)) != 0:
            result.err = 0.0
            result.e10 = 0
        return 0
    if exp_mult_moderate(x, abs(y)):
        exp_mult_impl(x, y, (_Field(result, 'val'), 0))
        result.e10 = 0
    else:
        stat = exp_mult_e10_impl(x, y, (_Field(result, 'val'), 0), (_Field(result, 'e10'), 0))
        if stat == 16:
            result.val = _inf
            result.err = _inf
            result.e10 = 0
            gsl_error('overflow', 16)
            return 16
        elif stat == 15:
            result.val = 0.0
            result.err = 2.2250738585072014e-308
            result.e10 = 0
            gsl_error('underflow', 15)
            return 15
    result.err = abs(result.val) * (8.881784197001252e-16 + abs(dx) + abs(dy / y if y else _fdiv(dy, y)))
    return 0

def gsl_sf_exp_mult(x, y):
    result = gsl_sf_result_struct()
    status = gsl_sf_exp_mult_e(x, y, result)
    if status != 0:
        gsl_error('gsl_sf_exp_mult_e(x, y, &result)', status)
        return result.val
    return result.val
from ...dd.dd import gsl_dd_two_prod, gsl_dd_two_sum
from ..._err import gsl_error
from ...sys.infnan import gsl_finite, gsl_isnan
from ...sys.ldfrexp import gsl_frexp, gsl_ldexp
