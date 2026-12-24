"""Translated from specfunc/exp.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _exp, _fdiv, _floor, _idiv, _inf, _int, _log, _nan
from .._types import gsl_sf_result_struct

def exprel_n_CF(N, x, result):
    RECUR_BIG = 1.3407807929942596e+154
    maxiter = 5000
    n = 1
    Anm2 = 1.0
    Bnm2 = 0.0
    Anm1 = 0.0
    Bnm1 = 1.0
    a1 = 1.0
    b1 = 1.0
    a2 = -x
    b2 = N + 1.0
    An = b1 * Anm1 + a1 * Anm2
    Bn = b1 * Bnm1 + a1 * Bnm2
    n += 1
    Anm2 = Anm1
    Bnm2 = Bnm1
    Anm1 = An
    Bnm1 = Bn
    An = b2 * Anm1 + a2 * Anm2
    Bn = b2 * Bnm1 + a2 * Bnm2
    fn = An / Bn if Bn else _fdiv(An, Bn)
    while n < maxiter:
        n += 1
        Anm2 = Anm1
        Bnm2 = Bnm1
        Anm1 = An
        Bnm1 = Bn
        an = _idiv(n - 1, 2) * x if n & 1 else -(N + _idiv(n, 2) - 1.0) * x
        bn = N + n - 1.0
        An = bn * Anm1 + an * Anm2
        Bn = bn * Bnm1 + an * Bnm2
        if abs(An) > RECUR_BIG or abs(Bn) > RECUR_BIG:
            An = An / RECUR_BIG if RECUR_BIG else _fdiv(An, RECUR_BIG)
            Bn = Bn / RECUR_BIG if RECUR_BIG else _fdiv(Bn, RECUR_BIG)
            Anm1 = Anm1 / RECUR_BIG if RECUR_BIG else _fdiv(Anm1, RECUR_BIG)
            Bnm1 = Bnm1 / RECUR_BIG if RECUR_BIG else _fdiv(Bnm1, RECUR_BIG)
            Anm2 = Anm2 / RECUR_BIG if RECUR_BIG else _fdiv(Anm2, RECUR_BIG)
            Bnm2 = Bnm2 / RECUR_BIG if RECUR_BIG else _fdiv(Bnm2, RECUR_BIG)
        old_fn = fn
        fn = An / Bn if Bn else _fdiv(An, Bn)
        del_ = old_fn / fn if fn else _fdiv(old_fn, fn)
        if abs(del_ - 1.0) < 4.440892098500626e-16:
            break
    result.val = fn
    result.err = 4.0 * (n + 1.0) * 2.220446049250313e-16 * abs(fn)
    if n == maxiter:
        gsl_error('error', 11)
        return 11
    else:
        return 0

def gsl_sf_exp_e(x, result):
    if x > 709.782712893384:
        result.val = _inf
        result.err = _inf
        gsl_error('overflow', 16)
        return 16
    elif x < -708.3964185322641:
        result.val = 0.0
        result.err = 2.2250738585072014e-308
        gsl_error('underflow', 15)
        return 15
    else:
        result.val = _exp(x)
        result.err = 4.440892098500626e-16 * abs(result.val)
        return 0

def gsl_sf_exp_e10_e(x, result):
    if x > 2147483646.0:
        result.val = _inf
        result.err = _inf
        result.e10 = 0
        gsl_error('overflow', 16)
        return 16
    elif x < -2147483647.0:
        result.val = 0.0
        result.err = 2.2250738585072014e-308
        result.e10 = 0
        gsl_error('underflow', 15)
        return 15
    else:
        N = _int(_floor(x / 2.302585092994046)) if x > 709.782712893384 or x < -708.3964185322641 else 0
        result.val = _exp(x - N * 2.302585092994046)
        result.err = 2.0 * (abs(x) + 1.0) * 2.220446049250313e-16 * abs(result.val)
        result.e10 = N
        return 0

def gsl_sf_exprel_e(x, result):
    cut = 0.002
    if x < -708.3964185322641:
        result.val = -1.0 / x if x else _fdiv(-1.0, x)
        result.err = 2.220446049250313e-16 * abs(result.val)
        return 0
    elif x < -cut:
        result.val = (_exp(x) - 1.0) / x if x else _fdiv(_exp(x) - 1.0, x)
        result.err = 4.440892098500626e-16 * abs(result.val)
        return 0
    elif x < cut:
        result.val = 1.0 + 0.5 * x * (1.0 + x / 3.0 * (1.0 + 0.25 * x * (1.0 + 0.2 * x)))
        result.err = 4.440892098500626e-16 * abs(result.val)
        return 0
    elif x < 709.782712893384:
        result.val = (_exp(x) - 1.0) / x if x else _fdiv(_exp(x) - 1.0, x)
        result.err = 4.440892098500626e-16 * abs(result.val)
        return 0
    else:
        result.val = _inf
        result.err = _inf
        gsl_error('overflow', 16)
        return 16

def gsl_sf_exprel_2_e(x, result):
    cut = 0.002
    if x < -708.3964185322641:
        result.val = (-2.0 / x if x else _fdiv(-2.0, x)) * (1.0 + (1.0 / x if x else _fdiv(1.0, x)))
        result.err = 4.440892098500626e-16 * abs(result.val)
        return 0
    elif x < -cut:
        result.val = _fdiv(2.0 * (_exp(x) - 1.0 - x), x * x)
        result.err = 4.440892098500626e-16 * abs(result.val)
        return 0
    elif x < cut:
        result.val = 1.0 + 0.3333333333333333 * x * (1.0 + 0.25 * x * (1.0 + 0.2 * x * (1.0 + 0.16666666666666666 * x)))
        result.err = 4.440892098500626e-16 * abs(result.val)
        return 0
    elif x < 709.782712893384:
        result.val = _fdiv(2.0 * (_exp(x) - 1.0 - x), x * x)
        result.err = 4.440892098500626e-16 * abs(result.val)
        return 0
    else:
        result.val = _inf
        result.err = _inf
        gsl_error('overflow', 16)
        return 16

def gsl_sf_exprel_n_CF_e(N, x, result):
    return exprel_n_CF(N, x, result)

def gsl_sf_exprel_n_e(N, x, result):
    if N < 0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif x == 0.0:
        result.val = 1.0
        result.err = 0.0
        return 0
    elif abs(x) < 6.055454452393343e-06 * N:
        result.val = 1.0 + _fdiv(x, N + 1) * (1.0 + _fdiv(x, N + 2))
        result.err = 4.440892098500626e-16
        return 0
    elif N == 0:
        return gsl_sf_exp_e(x, result)
    elif N == 1:
        return gsl_sf_exprel_e(x, result)
    elif N == 2:
        return gsl_sf_exprel_2_e(x, result)
    elif x > N and -x + N * (1.0 + _log(x / N if N else _fdiv(x, N))) < -36.04365338911715:
        lnf_N = gsl_sf_result_struct()
        gsl_sf_lnfact_e(N & 4294967295, lnf_N)
        lnterm = N * _log(x)
        lnr_val = x + lnf_N.val - lnterm
        lnr_err = 2.220446049250313e-16 * (abs(x) + abs(lnf_N.val) + abs(lnterm))
        lnr_err += lnf_N.err
        return gsl_sf_exp_err_e(lnr_val, lnr_err, result)
    elif x > N:
        ln_x = _log(x)
        lnf_N = gsl_sf_result_struct()
        gsl_sf_lnfact_e(N & 4294967295, lnf_N)
        lg_N = lnf_N.val - _log(float(N))
        lnpre_val = x + lnf_N.val - N * ln_x
        lnpre_err = 2.220446049250313e-16 * (abs(x) + abs(lnf_N.val) + abs(N * ln_x))
        lnpre_err += lnf_N.err
        if lnpre_val < 704.782712893384:
            bigG_ratio = gsl_sf_result_struct()
            pre = gsl_sf_result_struct()
            stat_ex = gsl_sf_exp_err_e(lnpre_val, lnpre_err, pre)
            ln_bigG_ratio_pre = -x + (N - 1) * ln_x - lg_N
            bigGsum = 1.0
            term = 1.0
            for k in range(1, N):
                term *= (N - k) / x if x else _fdiv(N - k, x)
                bigGsum += term
            stat_eG = gsl_sf_exp_mult_e(ln_bigG_ratio_pre, bigGsum, bigG_ratio)
            if stat_eG == 0:
                result.val = pre.val * (1.0 - bigG_ratio.val)
                result.err = pre.val * (4.440892098500626e-16 + bigG_ratio.err)
                result.err += pre.err * abs(1.0 - bigG_ratio.val)
                result.err += 4.440892098500626e-16 * abs(result.val)
                return stat_ex
            else:
                result.val = 0.0
                result.err = 0.0
                return stat_eG
        else:
            result.val = _inf
            result.err = _inf
            gsl_error('overflow', 16)
            return 16
    elif x > -10.0 * N:
        return exprel_n_CF(float(N), x, result)
    else:
        sum = 1.0
        term = 1.0
        for k in range(1, N):
            term *= (N - k) / x if x else _fdiv(N - k, x)
            sum += term
        result.val = (-N / x if x else _fdiv(-N, x)) * sum
        result.err = 4.440892098500626e-16 * abs(result.val)
        return 0

def gsl_sf_exp_err_e(x, dx, result):
    adx = abs(dx)
    if x + adx > 709.782712893384:
        result.val = _inf
        result.err = _inf
        gsl_error('overflow', 16)
        return 16
    elif x - adx < -708.3964185322641:
        result.val = 0.0
        result.err = 2.2250738585072014e-308
        gsl_error('underflow', 15)
        return 15
    else:
        ex = _exp(x)
        edx = _exp(adx)
        result.val = ex
        result.err = ex * (2.220446049250313e-16 if 2.220446049250313e-16 > edx - (1.0 / edx if edx else _fdiv(1.0, edx)) else edx - (1.0 / edx if edx else _fdiv(1.0, edx)))
        result.err += 4.440892098500626e-16 * abs(result.val)
        return 0

def gsl_sf_exp_err_e10_e(x, dx, result):
    adx = abs(dx)
    if x + adx > 2147483646.0:
        result.val = _inf
        result.err = _inf
        result.e10 = 0
        gsl_error('overflow', 16)
        return 16
    elif x - adx < -2147483647.0:
        result.val = 0.0
        result.err = 2.2250738585072014e-308
        result.e10 = 0
        gsl_error('underflow', 15)
        return 15
    else:
        N = _int(_floor(x / 2.302585092994046))
        ex = _exp(x - N * 2.302585092994046)
        result.val = ex
        result.err = ex * (4.440892098500626e-16 * (abs(x) + 1.0) + adx)
        result.e10 = N
        return 0

def gsl_sf_exp(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_exp_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_exp_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_exprel(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_exprel_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_exprel_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_exprel_2(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_exprel_2_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_exprel_2_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_exprel_n(n, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_exprel_n_e(n, x, result)
    if status != 0:
        gsl_error('gsl_sf_exprel_n_e(n, x, &result)', status)
        return result.val
    return result.val
from .._err import gsl_error
from ..specfunc.exp_.exp_mult import gsl_sf_exp_mult_e
from ..specfunc.gamma_.gamma import gsl_sf_lnfact_e
