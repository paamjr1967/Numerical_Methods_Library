"""Translated from specfunc/hyperg.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _exp, _fdiv, _floor, _log, _nan, _pow
from .._types import gsl_sf_result_struct

def gsl_sf_hyperg_1F1_series_e(a, b, x, result):
    an = a
    bn = b
    n = 1.0
    del_ = 1.0
    abs_del = 1.0
    max_abs_del = 1.0
    sum_val = 1.0
    sum_err = 0.0
    while _fdiv(abs_del, abs(sum_val)) > 5.551115123125783e-17:
        if bn == 0.0:
            result.val = _nan
            result.err = _nan
            gsl_error('domain error', 1)
            return 1
        if an == 0.0:
            result.val = sum_val
            result.err = sum_err
            result.err += 4.440892098500626e-16 * n * abs(sum_val)
            return 0
        if n > 10000.0:
            result.val = sum_val
            result.err = sum_err
            gsl_error('hypergeometric series failed to converge', 5)
            return 5
        u = x * _fdiv(an, bn * n)
        abs_u = abs(u)
        if abs_u > 1.0 and max_abs_del > (1.7976931348623157e+308 / abs_u if abs_u else _fdiv(1.7976931348623157e+308, abs_u)):
            result.val = sum_val
            result.err = abs(sum_val)
            gsl_error('overflow', 16)
            return 16
        del_ *= u
        sum_val += del_
        if abs(sum_val) > 1.7976931348623158e+303:
            result.val = sum_val
            result.err = abs(sum_val)
            gsl_error('overflow', 16)
            return 16
        abs_del = abs(del_)
        max_abs_del = abs_del if abs_del > max_abs_del else max_abs_del
        sum_err += 4.440892098500626e-16 * abs_del
        an += 1.0
        bn += 1.0
        n += 1.0
    result.val = sum_val
    result.err = sum_err
    result.err += abs_del
    result.err += 4.440892098500626e-16 * n * abs(sum_val)
    return 0

def gsl_sf_hyperg_1F1_large_b_e(a, b, x, result):
    if abs(x / b if b else _fdiv(x, b)) < 1.0:
        u = x / b if b else _fdiv(x, b)
        v = _fdiv(1.0, 1.0 - u)
        pre = _pow(v, a)
        uv = u * v
        uv2 = uv * uv
        t1 = _fdiv(a * (a + 1.0), 2.0 * b) * uv2
        t2a = _fdiv(a * (a + 1.0), 24.0 * b * b) * uv2
        t2b = 12.0 + 16.0 * (a + 2.0) * uv + 3.0 * (a + 2.0) * (a + 3.0) * uv2
        t2 = t2a * t2b
        result.val = pre * (1.0 - t1 + t2)
        result.err = pre * 2.220446049250313e-16 * (1.0 + abs(t1) + abs(t2))
        result.err += 4.440892098500626e-16 * abs(result.val)
        return 0
    else:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1

def gsl_sf_hyperg_U_large_b_e(a, b, x, result, ln_multiplier):
    N = _floor(b)
    eps = b - N
    if abs(eps) < 1.4901161193847656e-08:
        M = gsl_sf_result_struct()
        if b > 1.0:
            tmp = (1.0 - b) * _log(x)
            lg_bm1 = gsl_sf_result_struct()
            lg_a = gsl_sf_result_struct()
            gsl_sf_lngamma_e(b - 1.0, lg_bm1)
            gsl_sf_lngamma_e(a, lg_a)
            lnpre_val = tmp + x + lg_bm1.val - lg_a.val
            lnpre_err = lg_bm1.err + lg_a.err + 2.220446049250313e-16 * (abs(x) + abs(tmp))
            gsl_sf_hyperg_1F1_large_b_e(1.0 - a, 2.0 - b, -x, M)
        else:
            lg_1mb = gsl_sf_result_struct()
            lg_1pamb = gsl_sf_result_struct()
            gsl_sf_lngamma_e(1.0 - b, lg_1mb)
            gsl_sf_lngamma_e(1.0 + a - b, lg_1pamb)
            lnpre_val = lg_1mb.val - lg_1pamb.val
            lnpre_err = lg_1mb.err + lg_1pamb.err
            gsl_sf_hyperg_1F1_large_b_e(a, b, x, M)
        if lnpre_val > 699.782712893384:
            result.val = M.val
            result.err = M.err
            ln_multiplier[0][ln_multiplier[1]] = lnpre_val
            gsl_error('overflow', 16)
            return 16
        else:
            epre = gsl_sf_result_struct()
            stat_e = gsl_sf_exp_err_e(lnpre_val, lnpre_err, epre)
            result.val = epre.val * M.val
            result.err = epre.val * M.err + epre.err * abs(M.val)
            result.err += 4.440892098500626e-16 * abs(result.val)
            ln_multiplier[0][ln_multiplier[1]] = 0.0
            return stat_e
    else:
        omb_lnx = (1.0 - b) * _log(x)
        lg_1mb = gsl_sf_result_struct()
        sgn_1mb = [0.0]
        lg_1pamb = gsl_sf_result_struct()
        sgn_1pamb = [0.0]
        lg_bm1 = gsl_sf_result_struct()
        sgn_bm1 = [0.0]
        lg_a = gsl_sf_result_struct()
        sgn_a = [0.0]
        M1 = gsl_sf_result_struct()
        M2 = gsl_sf_result_struct()
        gsl_sf_hyperg_1F1_large_b_e(a, b, x, M1)
        gsl_sf_hyperg_1F1_large_b_e(1.0 - a, 2.0 - b, x, M2)
        gsl_sf_lngamma_sgn_e(1.0 - b, lg_1mb, (sgn_1mb, 0))
        gsl_sf_lngamma_sgn_e(1.0 + a - b, lg_1pamb, (sgn_1pamb, 0))
        gsl_sf_lngamma_sgn_e(b - 1.0, lg_bm1, (sgn_bm1, 0))
        gsl_sf_lngamma_sgn_e(a, lg_a, (sgn_a, 0))
        lnpre1_val = lg_1mb.val - lg_1pamb.val
        lnpre1_err = lg_1mb.err + lg_1pamb.err
        lnpre2_val = lg_bm1.val - lg_a.val - omb_lnx - x
        lnpre2_err = lg_bm1.err + lg_a.err + 2.220446049250313e-16 * (abs(omb_lnx) + abs(x))
        sgpre1 = sgn_1mb[0] * sgn_1pamb[0]
        sgpre2 = sgn_bm1[0] * sgn_a[0]
        if lnpre1_val > 699.782712893384 or lnpre2_val > 699.782712893384:
            max_lnpre_val = lnpre1_val if lnpre1_val > lnpre2_val else lnpre2_val
            max_lnpre_err = lnpre1_err if lnpre1_err > lnpre2_err else lnpre2_err
            lp1 = lnpre1_val - max_lnpre_val
            lp2 = lnpre2_val - max_lnpre_val
            t1 = sgpre1 * _exp(lp1)
            t2 = sgpre2 * _exp(lp2)
            result.val = t1 * M1.val + t2 * M2.val
            result.err = abs(t1) * M1.err + abs(t2) * M2.err
            result.err += 2.220446049250313e-16 * _exp(max_lnpre_err) * (abs(t1 * M1.val) + abs(t2 * M2.val))
            result.err += 4.440892098500626e-16 * abs(result.val)
            ln_multiplier[0][ln_multiplier[1]] = max_lnpre_val
            gsl_error('overflow', 16)
            return 16
        else:
            t1 = sgpre1 * _exp(lnpre1_val)
            t2 = sgpre2 * _exp(lnpre2_val)
            result.val = t1 * M1.val + t2 * M2.val
            result.err = abs(t1) * M1.err + abs(t2) * M2.err
            result.err += 2.220446049250313e-16 * (_exp(lnpre1_err) * abs(t1 * M1.val) + _exp(lnpre2_err) * abs(t2 * M2.val))
            result.err += 4.440892098500626e-16 * abs(result.val)
            ln_multiplier[0][ln_multiplier[1]] = 0.0
            return 0

def gsl_sf_hyperg_2F0_series_e(a, b, x, n_trunc, result):
    maxiter = 2000
    an = a
    bn = b
    n = 1.0
    sum = 1.0
    del_ = 1.0
    abs_del = 1.0
    max_abs_del = 1.0
    last_abs_del = 1.0
    while _fdiv(abs_del, abs(sum)) > 2.220446049250313e-16 and n < maxiter:
        u = an * ((bn / n if n else _fdiv(bn, n)) * x)
        abs_u = abs(u)
        if abs_u > 1.0 and max_abs_del > (1.7976931348623157e+308 / abs_u if abs_u else _fdiv(1.7976931348623157e+308, abs_u)):
            result.val = sum
            result.err = abs(sum)
            gsl_error('overflow', 16)
            return 16
        del_ *= u
        sum += del_
        abs_del = abs(del_)
        if abs_del > last_abs_del:
            break
        last_abs_del = abs_del
        max_abs_del = abs_del if abs_del > max_abs_del else max_abs_del
        an += 1.0
        bn += 1.0
        n += 1.0
        if an == 0.0 or bn == 0.0:
            break
        if n_trunc >= 0 and n >= n_trunc:
            break
    result.val = sum
    result.err = 2.220446049250313e-16 * n + abs_del
    if n >= maxiter:
        gsl_error('error', 11)
        return 11
    else:
        return 0
from .._err import gsl_error
from ..specfunc.exp import gsl_sf_exp_err_e
from ..specfunc.gamma_.lngamma import gsl_sf_lngamma_e, gsl_sf_lngamma_sgn_e
