"""Translated from specfunc/hyperg_U.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Copyright (C) 2009, 2010 Brian Gough
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _ceil, _exp, _fdiv, _floor, _int, _log, _nan, _pow, _sin
from .._types import gsl_sf_result_e10_struct, gsl_sf_result_struct

def hyperg_lnU_beq2a(a, x, result):
    lx = _log(x)
    nu = a - 0.5
    lnpre = 0.5 * (x - 1.1447298858494002) - nu * lx
    lnK = gsl_sf_result_struct()
    gsl_sf_bessel_lnKnu_e(nu, 0.5 * x, lnK)
    result.val = lnpre + lnK.val
    result.err = 4.440892098500626e-16 * (abs(0.5 * x) + 0.5723649429247001 + abs(nu * lx))
    result.err += lnK.err
    result.err += 4.440892098500626e-16 * abs(result.val)
    return 0

def hyperg_U_CF1(a, b, N, x, result, count):
    RECUR_BIG = 1.3407807929942596e+154
    maxiter = 20000
    n = 1
    Anm2 = 1.0
    Bnm2 = 0.0
    Anm1 = 0.0
    Bnm1 = 1.0
    a1 = -(a + N)
    b1 = b - 2.0 * a - x - 2.0 * (N + 1)
    An = b1 * Anm1 + a1 * Anm2
    Bn = b1 * Bnm1 + a1 * Bnm2
    fn = An / Bn if Bn else _fdiv(An, Bn)
    while n < maxiter:
        n += 1
        Anm2 = Anm1
        Bnm2 = Bnm1
        Anm1 = An
        Bnm1 = Bn
        an = -(a + N + n - b) * (a + N + n - 1.0)
        bn = b - 2.0 * a - x - 2.0 * (N + n)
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
        if abs(del_ - 1.0) < 2.220446049250313e-15:
            break
    result[0][result[1]] = fn
    count[0][count[1]] = n
    if n == maxiter:
        gsl_error('error', 11)
        return 11
    else:
        return 0

def d9chu(a, b, x, result):
    EPS = 1.7763568394002505e-15
    maxiter = 500
    aa = [0.0] * 4
    bb = [0.0] * 4
    bp = 1.0 + a - b
    ab = a * bp
    ct2 = 2.0 * (x - ab)
    sab = a + bp
    ct3 = sab + 1.0 + ab
    anbn = ct3 + sab + 3.0
    ct1 = 1.0 + (2.0 * x / anbn if anbn else _fdiv(2.0 * x, anbn))
    bb[0] = 1.0
    aa[0] = 1.0
    bb[1] = 1.0 + (2.0 * x / ct3 if ct3 else _fdiv(2.0 * x, ct3))
    aa[1] = 1.0 + (ct2 / ct3 if ct3 else _fdiv(ct2, ct3))
    bb[2] = 1.0 + (6.0 * ct1 * x / ct3 if ct3 else _fdiv(6.0 * ct1 * x, ct3))
    aa[2] = 1.0 + (6.0 * ab / anbn if anbn else _fdiv(6.0 * ab, anbn)) + (3.0 * ct1 * ct2 / ct3 if ct3 else _fdiv(3.0 * ct1 * ct2, ct3))
    for i in range(4, maxiter):
        x2i1 = float(2 * i - 3)
        ct1 = _fdiv(x2i1, x2i1 - 2.0)
        anbn += x2i1 + sab
        ct2 = (x2i1 - 1.0) / anbn if anbn else _fdiv(x2i1 - 1.0, anbn)
        c2 = x2i1 * ct2 - 1.0
        d1z = 2.0 * x2i1 * x / anbn if anbn else _fdiv(2.0 * x2i1 * x, anbn)
        ct3 = sab * ct2
        g1 = d1z + ct1 * (c2 + ct3)
        g2 = d1z - c2
        g3 = ct1 * (1.0 - ct3 - 2.0 * ct2)
        bb[3] = g1 * bb[2] + g2 * bb[1] + g3 * bb[0]
        aa[3] = g1 * aa[2] + g2 * aa[1] + g3 * aa[0]
        if abs(aa[3] * bb[0] - aa[0] * bb[3]) < EPS * abs(bb[3] * bb[0]):
            break
        for j in range(3):
            aa[j] = aa[j + 1]
            bb[j] = bb[j + 1]
    else:
        i = max(4, maxiter)
    result.val = aa[3] / bb[3] if bb[3] else _fdiv(aa[3], bb[3])
    result.err = 1.7763568394002505e-15 * abs(result.val)
    if i == maxiter:
        gsl_error('error', 11)
        return 11
    else:
        return 0

def hyperg_zaU_asymp(a, b, x, result):
    ap = a
    bp = 1.0 + a - b
    rintap = _floor(ap + 0.5)
    rintbp = _floor(bp + 0.5)
    ap_neg_int = 1 if ap < 0.0 and abs(ap - rintap) < 2.220446049250313e-13 else 0
    bp_neg_int = 1 if bp < 0.0 and abs(bp - rintbp) < 2.220446049250313e-13 else 0
    if ap_neg_int or bp_neg_int:
        mxi = -1.0 / x if x else _fdiv(-1.0, x)
        nmax = float(-_int((ap if ap < bp else bp) - 0.1))
        tn = 1.0
        sum = 1.0
        n = 1.0
        sum_err = 0.0
        while n <= nmax:
            apn = ap + n - 1.0
            bpn = bp + n - 1.0
            tn *= (apn / n if n else _fdiv(apn, n)) * mxi * bpn
            sum += tn
            sum_err += 4.440892098500626e-16 * abs(tn)
            n += 1.0
        result.val = sum
        result.err = sum_err
        result.err += 4.440892098500626e-16 * (abs(nmax) + 1.0) * abs(sum)
        return 0
    else:
        return d9chu(a, b, x, result)

def hyperg_U_finite_sum(N, a, b, x, xeps, result):
    if N <= 0:
        t_val = 1.0
        t_err = 0.0
        poch = gsl_sf_result_struct()
        sum_val = 1.0
        sum_err = 0.0
        for i in range(1, -N + 1):
            xi1 = float(i - 1)
            mult = _fdiv((a + xi1) * x, (b + xi1) * (xi1 + 1.0))
            t_val *= mult
            t_err += abs(mult) * t_err + abs(t_val) * 8.0 * 2.0 * 2.220446049250313e-16
            sum_val += t_val
            sum_err += t_err
        stat_poch = gsl_sf_poch_e(1.0 + a - b, -a, poch)
        result.val = sum_val * poch.val
        result.err = abs(sum_val) * poch.err + sum_err * abs(poch.val)
        result.err += abs(poch.val) * (abs(N) + 2.0) * 2.220446049250313e-16 * abs(sum_val)
        result.err += 4.440892098500626e-16 * abs(result.val)
        result.err *= 2.0
        return stat_poch
    else:
        M = N - 2
        if M < 0:
            result.val = 0.0
            result.err = 0.0
            return 0
        else:
            gbm1 = gsl_sf_result_struct()
            gamr = gsl_sf_result_struct()
            t_val = 1.0
            t_err = 0.0
            sum_val = 1.0
            sum_err = 0.0
            for i in range(1, M + 1):
                mult = _fdiv((a - b + i) * x, (1.0 - b + i) * i)
                t_val *= mult
                t_err += t_err * abs(mult) + abs(t_val) * 8.0 * 2.0 * 2.220446049250313e-16
                sum_val += t_val
                sum_err += t_err
            stat_gbm1 = gsl_sf_gamma_e(b - 1.0, gbm1)
            stat_gamr = gsl_sf_gammainv_e(a, gamr)
            if stat_gbm1 == 0:
                powx1N = gsl_sf_result_struct()
                stat_p = gsl_sf_pow_int_e(x, 1 - N, powx1N)
                pe_val = powx1N.val * xeps
                pe_err = powx1N.err * abs(xeps) + 4.440892098500626e-16 * abs(pe_val)
                coeff_val = gbm1.val * gamr.val * pe_val
                coeff_err = gbm1.err * abs(gamr.val * pe_val) + gamr.err * abs(gbm1.val * pe_val) + abs(gbm1.val * gamr.val) * pe_err + 4.440892098500626e-16 * abs(coeff_val)
                result.val = sum_val * coeff_val
                result.err = abs(sum_val) * coeff_err + sum_err * abs(coeff_val)
                result.err += 4.440892098500626e-16 * (M + 2.0) * abs(result.val)
                result.err *= 2.0
                return stat_p
            else:
                result.val = 0.0
                result.err = 0.0
                return stat_gbm1

def hyperg_U_infinite_sum_stable(N, a, bint, b, beps, x, xeps, sum, result):
    EPS = 4.440892098500626e-16
    istrt = 1 - N if N < 1 else 0
    xi = float(istrt)
    gamr = gsl_sf_result_struct()
    powx = gsl_sf_result_struct()
    stat_gamr = gsl_sf_gammainv_e(1.0 + a - b, gamr)
    stat_powx = gsl_sf_pow_int_e(x, istrt, powx)
    sarg = beps * 3.141592653589793
    sfact = _fdiv(sarg, _sin(sarg)) if sarg != 0.0 else 1.0
    factor_val = sfact * (-1.0 if N & 1 else 1.0) * gamr.val * powx.val
    factor_err = abs(gamr.val) * powx.err + abs(powx.val) * gamr.err + 4.440892098500626e-16 * abs(factor_val)
    pochai = gsl_sf_result_struct()
    gamri1 = gsl_sf_result_struct()
    gamrni = gsl_sf_result_struct()
    stat_pochai = gsl_sf_poch_e(a, xi, pochai)
    stat_gamri1 = gsl_sf_gammainv_e(xi + 1.0, gamri1)
    stat_gamrni = gsl_sf_gammainv_e(bint + xi, gamrni)
    stat_gam123 = stat_gamr if stat_gamr != 0 else stat_gamri1 if stat_gamri1 != 0 else stat_gamrni if stat_gamrni != 0 else 0
    stat_gamall = stat_gam123 if stat_gam123 != 0 else stat_pochai if stat_pochai != 0 else stat_powx if stat_powx != 0 else 0
    pochaxibeps = gsl_sf_result_struct()
    gamrxi1beps = gsl_sf_result_struct()
    stat_pochaxibeps = gsl_sf_poch_e(a, xi - beps, pochaxibeps)
    stat_gamrxi1beps = gsl_sf_gammainv_e(xi + 1.0 - beps, gamrxi1beps)
    stat_all = stat_gamall if stat_gamall != 0 else stat_pochaxibeps if stat_pochaxibeps != 0 else stat_gamrxi1beps if stat_gamrxi1beps != 0 else 0
    b0_val = factor_val * pochaxibeps.val * gamrni.val * gamrxi1beps.val
    b0_err = abs(factor_val * pochaxibeps.val * gamrni.val) * gamrxi1beps.err + abs(factor_val * pochaxibeps.val * gamrxi1beps.val) * gamrni.err + abs(factor_val * gamrni.val * gamrxi1beps.val) * pochaxibeps.err + abs(pochaxibeps.val * gamrni.val * gamrxi1beps.val) * factor_err + 4.440892098500626e-16 * abs(b0_val)
    dgamrbxi = gsl_sf_result_struct()
    stat_dgamrbxi = gsl_sf_gammainv_e(b + xi, dgamrbxi)
    a0_val = factor_val * pochai.val * dgamrbxi.val * gamri1.val / beps if beps else _fdiv(factor_val * pochai.val * dgamrbxi.val * gamri1.val, beps)
    a0_err = abs(factor_val * pochai.val * dgamrbxi.val / beps if beps else _fdiv(factor_val * pochai.val * dgamrbxi.val, beps)) * gamri1.err + abs(factor_val * pochai.val * gamri1.val / beps if beps else _fdiv(factor_val * pochai.val * gamri1.val, beps)) * dgamrbxi.err + abs(factor_val * dgamrbxi.val * gamri1.val / beps if beps else _fdiv(factor_val * dgamrbxi.val * gamri1.val, beps)) * pochai.err + abs(pochai.val * dgamrbxi.val * gamri1.val / beps if beps else _fdiv(pochai.val * dgamrbxi.val * gamri1.val, beps)) * factor_err + 4.440892098500626e-16 * abs(a0_val)
    stat_all = stat_all if stat_all != 0 else stat_dgamrbxi if stat_dgamrbxi != 0 else 0
    b0_val = xeps * b0_val / beps if beps else _fdiv(xeps * b0_val, beps)
    b0_err = abs(xeps / beps if beps else _fdiv(xeps, beps)) * b0_err + 8.881784197001252e-16 * abs(b0_val)
    dchu_val = sum.val + a0_val - b0_val
    dchu_err = sum.err + a0_err + b0_err + 4.440892098500626e-16 * (abs(sum.val) + abs(a0_val) + abs(b0_val))
    for i in range(1, 2000):
        xi_1 = float(istrt + i)
        xi1 = float(istrt + i - 1)
        a0_multiplier = _fdiv((a + xi1) * x, (b + xi1) * xi_1)
        b0_multiplier = _fdiv((a + xi1 - beps) * x, (bint + xi1) * (xi_1 - beps))
        a0_val *= a0_multiplier
        a0_err += abs(a0_multiplier) * a0_err
        b0_val *= b0_multiplier
        b0_err += abs(b0_multiplier) * b0_err
        t_val = a0_val - b0_val
        t_err = a0_err + b0_err
        dchu_val += t_val
        dchu_err += t_err
        if abs(t_val) < EPS * abs(dchu_val):
            break
    else:
        i = max(1, 2000)
    result.val = dchu_val
    result.err = 2.0 * dchu_err
    result.err += 2.0 * abs(t_val)
    result.err += 8.881784197001252e-16 * (i + 2.0) * abs(dchu_val)
    result.err *= 2.0
    if i >= 2000:
        gsl_error('error', 11)
        return 11
    else:
        return stat_all

def hyperg_U_infinite_sum_simple(N, a, bint, b, beps, x, xeps, sum, result):
    EPS = 4.440892098500626e-16
    istrt = 1 - N if N < 1 else 0
    xi = float(istrt)
    powx = gsl_sf_result_struct()
    stat_powx = gsl_sf_pow_int_e(x, istrt, powx)
    sarg = beps * 3.141592653589793
    sfact = _fdiv(sarg, _sin(sarg)) if sarg != 0.0 else 1.0
    factor_val = sfact * (-1.0 if N & 1 else 1.0) * powx.val
    factor_err = abs(powx.err) + 4.440892098500626e-16 * abs(factor_val)
    pochai = gsl_sf_result_struct()
    gamri1 = gsl_sf_result_struct()
    gamrni = gsl_sf_result_struct()
    stat_pochai = gsl_sf_poch_e(a, xi, pochai)
    stat_gamri1 = gsl_sf_gammainv_e(xi + 1.0, gamri1)
    stat_gamrni = gsl_sf_gammainv_e(bint + xi, gamrni)
    stat_gam123 = stat_gamri1 if stat_gamri1 != 0 else stat_gamrni if stat_gamrni != 0 else 0
    stat_gamall = stat_gam123 if stat_gam123 != 0 else stat_pochai if stat_pochai != 0 else stat_powx if stat_powx != 0 else 0
    pochaxibeps = gsl_sf_result_struct()
    gamrxi1beps = gsl_sf_result_struct()
    stat_pochaxibeps = gsl_sf_poch_e(a, xi - beps, pochaxibeps)
    stat_gamrxi1beps = gsl_sf_gammainv_e(xi + 1.0 - beps, gamrxi1beps)
    stat_all = stat_gamall if stat_gamall != 0 else stat_pochaxibeps if stat_pochaxibeps != 0 else stat_gamrxi1beps if stat_gamrxi1beps != 0 else 0
    X = sfact * (-1.0 if N & 1 else 1.0) * powx.val * gsl_sf_poch(1.0 + a - b, xi - 1.0 + b - beps) * gsl_sf_gammainv(a)
    b0_val = X * gamrni.val * gamrxi1beps.val
    b0_err = abs(factor_val * pochaxibeps.val * gamrni.val) * gamrxi1beps.err + abs(factor_val * pochaxibeps.val * gamrxi1beps.val) * gamrni.err + abs(factor_val * gamrni.val * gamrxi1beps.val) * pochaxibeps.err + abs(pochaxibeps.val * gamrni.val * gamrxi1beps.val) * factor_err + 4.440892098500626e-16 * abs(b0_val)
    gamr = gsl_sf_result_struct()
    dgamrbxi = gsl_sf_result_struct()
    stat_gamr = gsl_sf_gammainv_e(1.0 + a - b, gamr)
    stat_dgamrbxi = gsl_sf_gammainv_e(b + xi, dgamrbxi)
    a0_val = factor_val * gamr.val * pochai.val * dgamrbxi.val * gamri1.val / beps if beps else _fdiv(factor_val * gamr.val * pochai.val * dgamrbxi.val * gamri1.val, beps)
    a0_err = abs(factor_val * pochai.val * dgamrbxi.val * gamri1.val / beps if beps else _fdiv(factor_val * pochai.val * dgamrbxi.val * gamri1.val, beps)) * gamr.err + abs(factor_val * gamr.val * dgamrbxi.val * gamri1.val / beps if beps else _fdiv(factor_val * gamr.val * dgamrbxi.val * gamri1.val, beps)) * pochai.err + abs(factor_val * gamr.val * pochai.val * gamri1.val / beps if beps else _fdiv(factor_val * gamr.val * pochai.val * gamri1.val, beps)) * dgamrbxi.err + abs(factor_val * gamr.val * pochai.val * dgamrbxi.val / beps if beps else _fdiv(factor_val * gamr.val * pochai.val * dgamrbxi.val, beps)) * gamri1.err + abs(pochai.val * gamr.val * dgamrbxi.val * gamri1.val / beps if beps else _fdiv(pochai.val * gamr.val * dgamrbxi.val * gamri1.val, beps)) * factor_err + 4.440892098500626e-16 * abs(a0_val)
    stat_all = stat_all if stat_all != 0 else stat_gamr if stat_gamr != 0 else stat_dgamrbxi if stat_dgamrbxi != 0 else 0
    b0_val = xeps * b0_val / beps if beps else _fdiv(xeps * b0_val, beps)
    b0_err = abs(xeps / beps if beps else _fdiv(xeps, beps)) * b0_err + 8.881784197001252e-16 * abs(b0_val)
    dchu_val = sum.val + a0_val - b0_val
    dchu_err = sum.err + a0_err + b0_err + 4.440892098500626e-16 * (abs(sum.val) + abs(a0_val) + abs(b0_val))
    for i in range(1, 2000):
        xi_1 = float(istrt + i)
        xi1 = float(istrt + i - 1)
        a0_multiplier = _fdiv((a + xi1) * x, (b + xi1) * xi_1)
        b0_multiplier = _fdiv((a + xi1 - beps) * x, (bint + xi1) * (xi_1 - beps))
        a0_val *= a0_multiplier
        a0_err += abs(a0_multiplier) * a0_err
        b0_val *= b0_multiplier
        b0_err += abs(b0_multiplier) * b0_err
        t_val = a0_val - b0_val
        t_err = a0_err + b0_err
        dchu_val += t_val
        dchu_err += t_err
        if not gsl_finite(t_val) or abs(t_val) < EPS * abs(dchu_val):
            break
    else:
        i = max(1, 2000)
    result.val = dchu_val
    result.err = 2.0 * dchu_err
    result.err += 2.0 * abs(t_val)
    result.err += 8.881784197001252e-16 * (i + 2.0) * abs(dchu_val)
    result.err *= 2.0
    if i >= 2000:
        gsl_error('error', 11)
        return 11
    else:
        return stat_all

def hyperg_U_infinite_sum_improved(N, a, bint, b, beps, x, xeps, sum, result):
    EPS = 4.440892098500626e-16
    lnx = _log(x)
    istrt = 1 - N if N < 1 else 0
    xi = float(istrt)
    gamr = gsl_sf_result_struct()
    powx = gsl_sf_result_struct()
    stat_gamr = gsl_sf_gammainv_e(1.0 + a - b, gamr)
    stat_powx = gsl_sf_pow_int_e(x, istrt, powx)
    sarg = beps * 3.141592653589793
    sfact = _fdiv(sarg, _sin(sarg)) if sarg != 0.0 else 1.0
    factor_val = sfact * (-1.0 if N & 1 else 1.0) * gamr.val * powx.val
    factor_err = abs(gamr.val) * powx.err + abs(powx.val) * gamr.err + 4.440892098500626e-16 * abs(factor_val)
    pochai = gsl_sf_result_struct()
    gamri1 = gsl_sf_result_struct()
    gamrni = gsl_sf_result_struct()
    stat_pochai = gsl_sf_poch_e(a, xi, pochai)
    stat_gamri1 = gsl_sf_gammainv_e(xi + 1.0, gamri1)
    stat_gamrni = gsl_sf_gammainv_e(bint + xi, gamrni)
    stat_gam123 = stat_gamr if stat_gamr != 0 else stat_gamri1 if stat_gamri1 != 0 else stat_gamrni if stat_gamrni != 0 else 0
    stat_gamall = stat_gam123 if stat_gam123 != 0 else stat_pochai if stat_pochai != 0 else stat_powx if stat_powx != 0 else 0
    pochaxibeps = gsl_sf_result_struct()
    gamrxi1beps = gsl_sf_result_struct()
    stat_pochaxibeps = gsl_sf_poch_e(a, xi - beps, pochaxibeps)
    stat_gamrxi1beps = gsl_sf_gammainv_e(xi + 1.0 - beps, gamrxi1beps)
    stat_all = stat_gamall if stat_gamall != 0 else stat_pochaxibeps if stat_pochaxibeps != 0 else stat_gamrxi1beps if stat_gamrxi1beps != 0 else 0
    b0_val = factor_val * pochaxibeps.val * gamrni.val * gamrxi1beps.val
    b0_err = abs(factor_val * pochaxibeps.val * gamrni.val) * gamrxi1beps.err + abs(factor_val * pochaxibeps.val * gamrxi1beps.val) * gamrni.err + abs(factor_val * gamrni.val * gamrxi1beps.val) * pochaxibeps.err + abs(pochaxibeps.val * gamrni.val * gamrxi1beps.val) * factor_err + 4.440892098500626e-16 * abs(b0_val)
    pch1ai = gsl_sf_result_struct()
    pch1i = gsl_sf_result_struct()
    poch1bxibeps = gsl_sf_result_struct()
    stat_pch1ai = gsl_sf_pochrel_e(a + xi, -beps, pch1ai)
    stat_pch1i = gsl_sf_pochrel_e(xi + 1.0 - beps, beps, pch1i)
    stat_poch1bxibeps = gsl_sf_pochrel_e(b + xi, -beps, poch1bxibeps)
    c0_t1_val = beps * pch1ai.val * pch1i.val
    c0_t1_err = abs(beps) * abs(pch1ai.val) * pch1i.err + abs(beps) * abs(pch1i.val) * pch1ai.err + 4.440892098500626e-16 * abs(c0_t1_val)
    c0_t2_val = -poch1bxibeps.val + pch1ai.val - pch1i.val + c0_t1_val
    c0_t2_err = poch1bxibeps.err + pch1ai.err + pch1i.err + c0_t1_err + 4.440892098500626e-16 * abs(c0_t2_val)
    c0_val = factor_val * pochai.val * gamrni.val * gamri1.val * c0_t2_val
    c0_err = abs(factor_val * pochai.val * gamrni.val * gamri1.val) * c0_t2_err + abs(factor_val * pochai.val * gamrni.val * c0_t2_val) * gamri1.err + abs(factor_val * pochai.val * gamri1.val * c0_t2_val) * gamrni.err + abs(factor_val * gamrni.val * gamri1.val * c0_t2_val) * pochai.err + abs(pochai.val * gamrni.val * gamri1.val * c0_t2_val) * factor_err + 4.440892098500626e-16 * abs(c0_val)
    dexprl = gsl_sf_result_struct()
    stat_dexprl = gsl_sf_exprel_e(-beps * lnx, dexprl)
    xeps1_val = lnx * dexprl.val
    xeps1_err = 4.440892098500626e-16 * (1.0 + abs(beps * lnx)) * abs(dexprl.val) + abs(lnx) * dexprl.err + 4.440892098500626e-16 * abs(xeps1_val)
    dchu_val = sum.val + c0_val + xeps1_val * b0_val
    dchu_err = sum.err + c0_err + abs(xeps1_val) * b0_err + xeps1_err * abs(b0_val) + abs(b0_val * lnx) * dexprl.err + 4.440892098500626e-16 * (abs(sum.val) + abs(c0_val) + abs(xeps1_val * b0_val))
    xn = float(N)
    stat_all = stat_all if stat_all != 0 else stat_dexprl if stat_dexprl != 0 else stat_poch1bxibeps if stat_poch1bxibeps != 0 else stat_pch1i if stat_pch1i != 0 else stat_pch1ai if stat_pch1ai != 0 else 0
    for i in range(1, 2000):
        xi_1 = float(istrt + i)
        xi1 = float(istrt + i - 1)
        tmp = (a - 1.0) * (xn + 2.0 * xi_1 - 1.0) + xi_1 * (xi_1 - beps)
        b0_multiplier = _fdiv((a + xi1 - beps) * x, (xn + xi1) * (xi_1 - beps))
        c0_multiplier_1 = _fdiv((a + xi1) * x, (b + xi1) * xi_1)
        c0_multiplier_2 = _fdiv(tmp, xi_1 * (b + xi1) * (a + xi1 - beps))
        b0_val *= b0_multiplier
        b0_err += abs(b0_multiplier) * b0_err + abs(b0_val) * 8.0 * 2.0 * 2.220446049250313e-16
        c0_val = c0_multiplier_1 * c0_val - c0_multiplier_2 * b0_val
        c0_err = abs(c0_multiplier_1) * c0_err + abs(c0_multiplier_2) * b0_err + abs(c0_val) * 8.0 * 2.0 * 2.220446049250313e-16 + abs(b0_val * c0_multiplier_2) * 16.0 * 2.0 * 2.220446049250313e-16
        t_val = c0_val + xeps1_val * b0_val
        t_err = c0_err + abs(xeps1_val) * b0_err
        t_err += abs(b0_val * lnx) * dexprl.err
        t_err += abs(b0_val) * xeps1_err
        dchu_val += t_val
        dchu_err += t_err
        if abs(t_val) < EPS * abs(dchu_val):
            break
    else:
        i = max(1, 2000)
    result.val = dchu_val
    result.err = 2.0 * dchu_err
    result.err += 2.0 * abs(t_val)
    result.err += 8.881784197001252e-16 * (i + 2.0) * abs(dchu_val)
    result.err *= 2.0
    if i >= 2000:
        gsl_error('error', 11)
        return 11
    else:
        return stat_all

def hyperg_U_series(a, b, x, result):
    SQRT_EPS = 2.1073424255447017e-08
    bint = _ceil(b - 0.5) if b < 0.0 else _floor(b + 0.5)
    beps = b - bint
    a_beps = a - beps
    r_a_beps = _floor(a_beps + 0.5)
    a_beps_int = float(abs(a_beps - r_a_beps) < 2.220446049250313e-13)
    if a_beps_int and a_beps <= 0.0:
        beps = beps - 1.0 + _floor(a_beps)
        bint = bint + 1.0 - _floor(a_beps)
    if abs(1.0 + a - b) < SQRT_EPS:
        lnr = -a * _log(x)
        stat_e = gsl_sf_exp_e(lnr, result)
        result.err += 2.0 * SQRT_EPS * abs(result.val)
        return stat_e
    else:
        N = _int(bint)
        lnx = _log(x)
        xeps = _exp(-beps * lnx)
        sum = gsl_sf_result_struct()
        stat_sum = hyperg_U_finite_sum(N, a, b, x, xeps, sum)
        if abs(xeps - 1.0) > 0.5:
            stat_inf = hyperg_U_infinite_sum_stable(N, a, bint, b, beps, x, xeps, sum, result)
        elif (1.0 + a - b < 0.0 and 1.0 + a - b == _floor(1.0 + a - b)) and beps != 0.0:
            stat_inf = hyperg_U_infinite_sum_simple(N, a, bint, b, beps, x, xeps, sum, result)
        else:
            stat_inf = hyperg_U_infinite_sum_improved(N, a, bint, b, beps, x, xeps, sum, result)
        return stat_sum if stat_sum != 0 else stat_inf if stat_inf != 0 else 0

def hyperg_U_small_ab(a, b, x, result):
    if a == -1.0:
        result.val = -b + x
        result.err = 4.440892098500626e-16 * (abs(b) + abs(x))
        result.err += 4.440892098500626e-16 * abs(result.val)
        return 0
    elif a == 0.0:
        result.val = 1.0
        result.err = 0.0
        return 0
    elif (abs(a) if abs(a) > 1.0 else 1.0) * (abs(1.0 + a - b) if abs(1.0 + a - b) > 1.0 else 1.0) < 0.99 * abs(x):
        p = _pow(x, -a)
        asymp = gsl_sf_result_struct()
        stat_asymp = hyperg_zaU_asymp(a, b, x, asymp)
        result.val = asymp.val * p
        result.err = asymp.err * p
        result.err += abs(asymp.val) * 2.220446049250313e-16 * abs(a) * p
        result.err += 4.440892098500626e-16 * abs(result.val)
        return stat_asymp
    else:
        return hyperg_U_series(a, b, x, result)

def hyperg_U_small_a_bgt0(a, b, x, result, ln_multiplier):
    if a == 0.0:
        result.val = 1.0
        result.err = 0.0
        ln_multiplier[0][ln_multiplier[1]] = 0.0
        return 0
    elif b > 5000.0 and x < 0.9 * abs(b) or (b > 500.0 and x < 0.5 * abs(b)):
        stat = gsl_sf_hyperg_U_large_b_e(a, b, x, result, ln_multiplier)
        if stat == 16:
            return 0
        else:
            return stat
    elif b > 15.0:
        eps = b - _floor(b)
        b0 = 1.0 + eps
        r_Ubm1 = gsl_sf_result_struct()
        r_Ub = gsl_sf_result_struct()
        stat_0 = hyperg_U_small_ab(a, b0, x, r_Ubm1)
        stat_1 = hyperg_U_small_ab(a, b0 + 1.0, x, r_Ub)
        Ubm1 = r_Ubm1.val
        Ub = r_Ub.val
        bp = b0 + 1.0
        while bp < b - 0.1:
            Ubp1 = ((1.0 + a - bp) * Ubm1 + (bp + x - 1.0) * Ub) / x if x else _fdiv((1.0 + a - bp) * Ubm1 + (bp + x - 1.0) * Ub, x)
            Ubm1 = Ub
            Ub = Ubp1
            bp += 1.0
        result.val = Ub
        result.err = (abs(r_Ubm1.err / r_Ubm1.val if r_Ubm1.val else _fdiv(r_Ubm1.err, r_Ubm1.val)) + abs(r_Ub.err / r_Ub.val if r_Ub.val else _fdiv(r_Ub.err, r_Ub.val))) * abs(Ub)
        result.err += 4.440892098500626e-16 * (abs(b - b0) + 1.0) * abs(Ub)
        ln_multiplier[0][ln_multiplier[1]] = 0.0
        return stat_0 if stat_0 != 0 else stat_1 if stat_1 != 0 else 0
    else:
        ln_multiplier[0][ln_multiplier[1]] = 0.0
        return hyperg_U_small_ab(a, b, x, result)

def hyperg_U_int_bge1(a, b, x, result):
    if a == 0:
        result.val = 1.0
        result.err = 0.0
        result.e10 = 0
        return 0
    elif a == -1:
        result.val = -b + x
        result.err = 4.440892098500626e-16 * (abs(b) + abs(x))
        result.err += 4.440892098500626e-16 * abs(result.val)
        result.e10 = 0
        return 0
    elif b == a + 1:
        return gsl_sf_exp_e10_e(-a * _log(x), result)
    elif (abs(float(a)) if abs(float(a)) > 1.0 else 1.0) * (abs(1.0 + a - b) if abs(1.0 + a - b) > 1.0 else 1.0) < 0.99 * abs(x):
        ln_pre_val = -a * _log(x)
        ln_pre_err = 4.440892098500626e-16 * abs(ln_pre_val)
        asymp = gsl_sf_result_struct()
        stat_asymp = hyperg_zaU_asymp(float(a), float(b), x, asymp)
        stat_e = gsl_sf_exp_mult_err_e10_e(ln_pre_val, ln_pre_err, asymp.val, asymp.err, result)
        return stat_e if stat_e != 0 else stat_asymp if stat_asymp != 0 else 0
    elif ((abs(float(a)) < 5.0 and b < 5) and x < 2.0 or ((abs(float(a)) < 10.0 and b < 10) and x < 1.0)) and 1 + a - b > 0:
        ser = gsl_sf_result_struct()
        stat_ser = hyperg_U_series(float(a), float(b), x, ser)
        result.val = ser.val
        result.err = ser.err
        result.e10 = 0
        return stat_ser
    elif a < 0:
        scale_count = 0
        scale_factor = 1.3407807929942596e+154
        lnm = gsl_sf_result_struct()
        y = gsl_sf_result_struct()
        Uap1 = 1.0
        Ua = -b + x
        for ap in range(-1, a, -1):
            Uam1 = ap * (b - ap - 1.0) * Uap1 + (x + 2.0 * ap - b) * Ua
            Uap1 = Ua
            Ua = Uam1
            au0 = abs(Ua)
            if au0 > scale_factor:
                Ua = Ua / scale_factor if scale_factor else _fdiv(Ua, scale_factor)
                Uap1 = Uap1 / scale_factor if scale_factor else _fdiv(Uap1, scale_factor)
                scale_count += 1
            elif au0 < (1.0 / scale_factor if scale_factor else _fdiv(1.0, scale_factor)):
                Ua *= scale_factor
                Uap1 *= scale_factor
                scale_count -= 1
        lnscale = _log(scale_factor)
        lnm.val = scale_count * lnscale
        lnm.err = 4.440892098500626e-16 * abs(lnm.val)
        y.val = Ua
        y.err = 8.881784197001252e-16 * (abs(a) + 1.0) * abs(Ua)
        return gsl_sf_exp_mult_err_e10_e(lnm.val, lnm.err, y.val, y.err, result)
    elif b >= 2.0 * a + x:
        scale_count = 0
        scale_factor = 1.3407807929942596e+154
        r_Ua = gsl_sf_result_struct()
        lnm = gsl_sf_result_struct()
        y = gsl_sf_result_struct()
        lm = [0.0]
        stat_1 = hyperg_U_small_a_bgt0(1.0, float(b), x, r_Ua, (lm, 0))
        Uam1 = 1.0
        Ua = r_Ua.val
        Uam1 *= _exp(-lm[0])
        for ap in range(1, a):
            Uap1 = _fdiv(-(Uam1 + (b - 2.0 * ap - x) * Ua), ap * (1.0 + ap - b))
            Uam1 = Ua
            Ua = Uap1
            au0 = abs(Ua)
            if au0 > scale_factor:
                Ua = Ua / scale_factor if scale_factor else _fdiv(Ua, scale_factor)
                Uam1 = Uam1 / scale_factor if scale_factor else _fdiv(Uam1, scale_factor)
                scale_count += 1
            elif au0 < (1.0 / scale_factor if scale_factor else _fdiv(1.0, scale_factor)):
                Ua *= scale_factor
                Uam1 *= scale_factor
                scale_count -= 1
        lnscale = _log(scale_factor)
        lnm.val = lm[0] + scale_count * lnscale
        lnm.err = 4.440892098500626e-16 * (abs(lm[0]) + abs(scale_count * lnscale))
        y.val = Ua
        y.err = abs(r_Ua.err / r_Ua.val if r_Ua.val else _fdiv(r_Ua.err, r_Ua.val)) * abs(Ua)
        y.err += 4.440892098500626e-16 * (abs(a) + 1.0) * abs(Ua)
        stat_e = gsl_sf_exp_mult_err_e10_e(lnm.val, lnm.err, y.val, y.err, result)
        return stat_e if stat_e != 0 else stat_1 if stat_1 != 0 else 0
    elif b <= x:
        scale_factor = 1.3407807929942596e+154
        scale_count = 0
        ru = [0.0]
        CF1_count = [0]
        if b < a + 1:
            a_target = b - 1
            lnU_target = -a_target * _log(x)
        else:
            a_target = 0
            lnU_target = 0.0
        stat_CF1 = hyperg_U_CF1(float(a), float(b), 0, x, (ru, 0), (CF1_count, 0))
        Ua = 1.0
        Uap1 = (ru[0] / a if a else _fdiv(ru[0], a)) * Ua
        for ap in range(a, a_target, -1):
            Uam1 = -((b - 2.0 * ap - x) * Ua + ap * (1.0 + ap - b) * Uap1)
            Uap1 = Ua
            Ua = Uam1
            au0 = abs(Ua)
            if au0 > scale_factor:
                Ua = Ua / scale_factor if scale_factor else _fdiv(Ua, scale_factor)
                Uap1 = Uap1 / scale_factor if scale_factor else _fdiv(Uap1, scale_factor)
                scale_count += 1
            elif au0 < (1.0 / scale_factor if scale_factor else _fdiv(1.0, scale_factor)):
                Ua *= scale_factor
                Uap1 *= scale_factor
                scale_count -= 1
        if Ua == 0.0:
            result.val = 0.0
            result.err = 0.0
            result.e10 = 0
            gsl_error('error', 12)
            return 12
        else:
            lnscl = -scale_count * _log(scale_factor)
            lnpre_val = lnU_target + lnscl
            lnpre_err = 4.440892098500626e-16 * (abs(lnU_target) + abs(lnscl))
            oUa_err = 2.0 * (abs(a_target - a) + CF1_count[0] + 1.0) * 2.220446049250313e-16 * abs(1.0 / Ua if Ua else _fdiv(1.0, Ua))
            stat_e = gsl_sf_exp_mult_err_e10_e(lnpre_val, lnpre_err, 1.0 / Ua if Ua else _fdiv(1.0, Ua), oUa_err, result)
            return stat_e if stat_e != 0 else stat_CF1 if stat_CF1 != 0 else 0
    else:
        scale_factor = 1.3407807929942596e+154
        scale_count_for = 0
        scale_count_bck = 0
        a0 = 1
        a1 = _int(a0 + _ceil(0.5 * (b - x) - a0))
        lm_for = gsl_sf_result_struct()
        ru = [0.0]
        CF1_count = [0]
        stat_CF1 = hyperg_U_CF1(float(a), float(b), 0, x, (ru, 0), (CF1_count, 0))
        Ua = 1.0
        Uap1 = (ru[0] / a if a else _fdiv(ru[0], a)) * Ua
        for ap in range(a, a1, -1):
            Uam1 = -((b - 2.0 * ap - x) * Ua + ap * (1.0 + ap - b) * Uap1)
            Uap1 = Ua
            Ua = Uam1
            au0 = abs(Ua)
            if au0 > scale_factor:
                Ua = Ua / scale_factor if scale_factor else _fdiv(Ua, scale_factor)
                Uap1 = Uap1 / scale_factor if scale_factor else _fdiv(Uap1, scale_factor)
                scale_count_bck += 1
            elif au0 < (1.0 / scale_factor if scale_factor else _fdiv(1.0, scale_factor)):
                Ua *= scale_factor
                Uap1 *= scale_factor
                scale_count_bck -= 1
        Ua1_bck_val = Ua
        Ua1_bck_err = 4.440892098500626e-16 * (abs(a1 - a) + CF1_count[0] + 1.0) * abs(Ua)
        stat_bck = stat_CF1
        if b == 2 * a1 and a1 > 1:
            hyperg_lnU_beq2a(float(a1), x, lm_for)
            Ua1_for_val = 1.0
            Ua1_for_err = 0.0
            stat_for = 0
        elif b == 2 * a1 - 1 and a1 > 1:
            lnU00 = gsl_sf_result_struct()
            lnU12 = gsl_sf_result_struct()
            U00 = gsl_sf_result_struct()
            U12 = gsl_sf_result_struct()
            hyperg_lnU_beq2a(a1 - 1.0, x, lnU00)
            hyperg_lnU_beq2a(float(a1), x, lnU12)
            if lnU00.val > lnU12.val:
                lm_for.val = lnU00.val
                lm_for.err = lnU00.err
                U00.val = 1.0
                U00.err = 0.0
                gsl_sf_exp_err_e(lnU12.val - lm_for.val, lnU12.err + lm_for.err, U12)
            else:
                lm_for.val = lnU12.val
                lm_for.err = lnU12.err
                U12.val = 1.0
                U12.err = 0.0
                gsl_sf_exp_err_e(lnU00.val - lm_for.val, lnU00.err + lm_for.err, U00)
            Ua1_for_val = _fdiv(x * U12.val - U00.val, 2.0 * a1 - 2.0)
            Ua1_for_err = _fdiv(abs(x) * U12.err + U00.err, abs(2.0 * a1 - 2.0))
            Ua1_for_err += 4.440892098500626e-16 * abs(Ua1_for_val)
            stat_for = 0
        else:
            r_Ua = gsl_sf_result_struct()
            Uam1 = 1.0
            lm_for_local = [0.0]
            stat_for = hyperg_U_small_a_bgt0(float(a0), float(b), x, r_Ua, (lm_for_local, 0))
            Ua = r_Ua.val
            Uam1 *= _exp(-lm_for_local[0])
            lm_for.val = lm_for_local[0]
            lm_for.err = 0.0
            for ap in range(a0, a1):
                Uap1 = _fdiv(-(Uam1 + (b - 2.0 * ap - x) * Ua), ap * (1.0 + ap - b))
                Uam1 = Ua
                Ua = Uap1
                au0 = abs(Ua)
                if au0 > scale_factor:
                    Ua = Ua / scale_factor if scale_factor else _fdiv(Ua, scale_factor)
                    Uam1 = Uam1 / scale_factor if scale_factor else _fdiv(Uam1, scale_factor)
                    scale_count_for += 1
                elif au0 < (1.0 / scale_factor if scale_factor else _fdiv(1.0, scale_factor)):
                    Ua *= scale_factor
                    Uam1 *= scale_factor
                    scale_count_for -= 1
            Ua1_for_val = Ua
            Ua1_for_err = abs(Ua) * abs(r_Ua.err / r_Ua.val if r_Ua.val else _fdiv(r_Ua.err, r_Ua.val))
            Ua1_for_err += 4.440892098500626e-16 * (abs(a1 - a0) + 1.0) * abs(Ua1_for_val)
        if Ua1_bck_val == 0.0:
            result.val = 0.0
            result.err = 0.0
            result.e10 = 0
            gsl_error('error', 12)
            return 12
        elif Ua1_for_val == 0.0:
            result.val = 0.0
            result.err = 2.2250738585072014e-308
            result.e10 = 0
            gsl_error('underflow', 15)
            return 15
        else:
            lns = (scale_count_for - scale_count_bck) * _log(scale_factor)
            ln_for_val = _log(abs(Ua1_for_val))
            ln_for_err = 2.220446049250313e-16 + abs(Ua1_for_err / Ua1_for_val if Ua1_for_val else _fdiv(Ua1_for_err, Ua1_for_val))
            ln_bck_val = _log(abs(Ua1_bck_val))
            ln_bck_err = 2.220446049250313e-16 + abs(Ua1_bck_err / Ua1_bck_val if Ua1_bck_val else _fdiv(Ua1_bck_err, Ua1_bck_val))
            lnr_val = lm_for.val + ln_for_val - ln_bck_val + lns
            lnr_err = lm_for.err + ln_for_err + ln_bck_err + 4.440892098500626e-16 * (abs(lm_for.val) + abs(ln_for_val) + abs(ln_bck_val) + abs(lns))
            sgn = float((1 if Ua1_for_val >= 0.0 else -1) * (1 if Ua1_bck_val >= 0.0 else -1))
            stat_e = gsl_sf_exp_err_e10_e(lnr_val, lnr_err, result)
            result.val *= sgn
            return stat_e if stat_e != 0 else stat_bck if stat_bck != 0 else stat_for if stat_for != 0 else 0

def hyperg_U_bge1(a, b, x, result):
    rinta = _floor(a + 0.5)
    a_neg_integer = 1 if a < 0.0 and abs(a - rinta) < 2.220446049250313e-13 else 0
    if a == 0.0:
        result.val = 1.0
        result.err = 0.0
        result.e10 = 0
        return 0
    elif a_neg_integer and abs(rinta) < 2147483647.0:
        n = -_int(rinta)
        sgn = -1.0 if n & 1 else 1.0
        lnfact = gsl_sf_result_struct()
        L = gsl_sf_result_struct()
        stat_L = gsl_sf_laguerre_n_e(n, b - 1.0, x, L)
        gsl_sf_lnfact_e(n & 4294967295, lnfact)
        stat_e = gsl_sf_exp_mult_err_e10_e(lnfact.val, lnfact.err, sgn * L.val, L.err, result)
        return stat_e if stat_e != 0 else stat_L if stat_L != 0 else 0
    elif (abs(a) if abs(a) > 1.0 else 1.0) * (abs(1.0 + a - b) if abs(1.0 + a - b) > 1.0 else 1.0) < 0.99 * abs(x):
        ln_pre_val = -a * _log(x)
        ln_pre_err = 4.440892098500626e-16 * abs(ln_pre_val)
        asymp = gsl_sf_result_struct()
        stat_asymp = hyperg_zaU_asymp(a, b, x, asymp)
        stat_e = gsl_sf_exp_mult_err_e10_e(ln_pre_val, ln_pre_err, asymp.val, asymp.err, result)
        return stat_e if stat_e != 0 else stat_asymp if stat_asymp != 0 else 0
    elif abs(a) <= 1.0:
        rU = gsl_sf_result_struct()
        ln_multiplier = [0.0]
        stat_U = hyperg_U_small_a_bgt0(a, b, x, rU, (ln_multiplier, 0))
        stat_e = gsl_sf_exp_mult_err_e10_e(ln_multiplier[0], 4.440892098500626e-16 * abs(ln_multiplier[0]), rU.val, rU.err, result)
        return stat_U if stat_U != 0 else stat_e if stat_e != 0 else 0
    elif (abs(a) < 5.0 and b < 5.0) and x < 2.0 or ((abs(a) < 10.0 and b < 10.0) and x < 1.0):
        ser = gsl_sf_result_struct()
        stat_ser = hyperg_U_series(a, b, x, ser)
        result.val = ser.val
        result.err = ser.err
        result.e10 = 0
        return stat_ser
    elif a < 0.0:
        scale_factor = 1.3407807929942596e+154
        a0 = a - _floor(a) - 1.0
        b0 = b - _floor(b) + 1.0
        scale_count = 0
        lm_0 = [0.0]
        lm_1 = [0.0]
        r_Uap1 = gsl_sf_result_struct()
        r_Ua = gsl_sf_result_struct()
        stat_0 = hyperg_U_small_a_bgt0(a0 + 1.0, b0, x, r_Uap1, (lm_0, 0))
        stat_1 = hyperg_U_small_a_bgt0(a0, b0, x, r_Ua, (lm_1, 0))
        Uap1 = r_Uap1.val
        Ua = r_Ua.val
        lm_max = lm_0[0] if lm_0[0] > lm_1[0] else lm_1[0]
        Uap1 *= _exp(lm_0[0] - lm_max)
        Ua *= _exp(lm_1[0] - lm_max)
        ap = a0
        while ap > a + 0.1:
            Uam1 = ap * (b0 - ap - 1.0) * Uap1 + (x + 2.0 * ap - b0) * Ua
            Uap1 = Ua
            Ua = Uam1
            au0 = abs(Ua)
            if au0 > scale_factor:
                Ua = Ua / scale_factor if scale_factor else _fdiv(Ua, scale_factor)
                Uap1 = Uap1 / scale_factor if scale_factor else _fdiv(Uap1, scale_factor)
                scale_count += 1
            elif au0 < (1.0 / scale_factor if scale_factor else _fdiv(1.0, scale_factor)):
                Ua *= scale_factor
                Uap1 *= scale_factor
                scale_count -= 1
            ap -= 1.0
        if b < 2.0:
            lnscale = _log(scale_factor)
            lnm = gsl_sf_result_struct()
            y = gsl_sf_result_struct()
            lnm.val = lm_max + scale_count * lnscale
            lnm.err = 4.440892098500626e-16 * (abs(lm_max) + scale_count * abs(lnscale))
            y.val = Ua
            y.err = abs(r_Uap1.err / r_Uap1.val if r_Uap1.val else _fdiv(r_Uap1.err, r_Uap1.val)) * abs(Ua)
            y.err += abs(r_Ua.err / r_Ua.val if r_Ua.val else _fdiv(r_Ua.err, r_Ua.val)) * abs(Ua)
            y.err += 4.440892098500626e-16 * (abs(a - a0) + 1.0) * abs(Ua)
            y.err *= abs(lm_0[0] - lm_max) + 1.0
            y.err *= abs(lm_1[0] - lm_max) + 1.0
            stat_e = gsl_sf_exp_mult_err_e10_e(lnm.val, lnm.err, y.val, y.err, result)
        else:
            err_mult = abs(b - b0) + abs(a - a0) + 1.0
            lnscale = _log(scale_factor)
            lnm = gsl_sf_result_struct()
            y = gsl_sf_result_struct()
            Ubm1 = Ua
            Ub = (a * (b0 - a - 1.0) * Uap1 + (a + x) * Ua) / x if x else _fdiv(a * (b0 - a - 1.0) * Uap1 + (a + x) * Ua, x)
            bp = b0 + 1.0
            while bp < b - 0.1:
                Ubp1 = ((1.0 + a - bp) * Ubm1 + (bp + x - 1.0) * Ub) / x if x else _fdiv((1.0 + a - bp) * Ubm1 + (bp + x - 1.0) * Ub, x)
                Ubm1 = Ub
                Ub = Ubp1
                au0 = abs(Ub)
                if au0 > scale_factor:
                    Ub = Ub / scale_factor if scale_factor else _fdiv(Ub, scale_factor)
                    Ubm1 = Ubm1 / scale_factor if scale_factor else _fdiv(Ubm1, scale_factor)
                    scale_count += 1
                elif au0 < (1.0 / scale_factor if scale_factor else _fdiv(1.0, scale_factor)):
                    Ub *= scale_factor
                    Ubm1 *= scale_factor
                    scale_count -= 1
                bp += 1.0
            lnm.val = lm_max + scale_count * lnscale
            lnm.err = 4.440892098500626e-16 * (abs(lm_max) + abs(scale_count * lnscale))
            y.val = Ub
            y.err = 2.0 * err_mult * abs(r_Uap1.err / r_Uap1.val if r_Uap1.val else _fdiv(r_Uap1.err, r_Uap1.val)) * abs(Ub)
            y.err += 2.0 * err_mult * abs(r_Ua.err / r_Ua.val if r_Ua.val else _fdiv(r_Ua.err, r_Ua.val)) * abs(Ub)
            y.err += 4.440892098500626e-16 * err_mult * abs(Ub)
            y.err *= abs(lm_0[0] - lm_max) + 1.0
            y.err *= abs(lm_1[0] - lm_max) + 1.0
            stat_e = gsl_sf_exp_mult_err_e10_e(lnm.val, lnm.err, y.val, y.err, result)
        return stat_e if stat_e != 0 else stat_0 if stat_0 != 0 else stat_1 if stat_1 != 0 else 0
    elif b >= 2.0 * a + x:
        scale_count = 0
        a0 = a - _floor(a)
        scale_factor = 1.3407807929942596e+154
        lm_0 = [0.0]
        lm_1 = [0.0]
        r_Uam1 = gsl_sf_result_struct()
        r_Ua = gsl_sf_result_struct()
        stat_0 = hyperg_U_small_a_bgt0(a0 - 1.0, b, x, r_Uam1, (lm_0, 0))
        stat_1 = hyperg_U_small_a_bgt0(a0, b, x, r_Ua, (lm_1, 0))
        lnm = gsl_sf_result_struct()
        y = gsl_sf_result_struct()
        Uam1 = r_Uam1.val
        Ua = r_Ua.val
        lm_max = lm_0[0] if lm_0[0] > lm_1[0] else lm_1[0]
        Uam1 *= _exp(lm_0[0] - lm_max)
        Ua *= _exp(lm_1[0] - lm_max)
        ap = a0
        while ap < a - 0.1:
            Uap1 = _fdiv(-(Uam1 + (b - 2.0 * ap - x) * Ua), ap * (1.0 + ap - b))
            Uam1 = Ua
            Ua = Uap1
            au0 = abs(Ua)
            if au0 > scale_factor:
                Ua = Ua / scale_factor if scale_factor else _fdiv(Ua, scale_factor)
                Uam1 = Uam1 / scale_factor if scale_factor else _fdiv(Uam1, scale_factor)
                scale_count += 1
            elif au0 < (1.0 / scale_factor if scale_factor else _fdiv(1.0, scale_factor)):
                Ua *= scale_factor
                Uam1 *= scale_factor
                scale_count -= 1
            ap += 1.0
        lnscale = _log(scale_factor)
        lnm.val = lm_max + scale_count * lnscale
        lnm.err = 4.440892098500626e-16 * (abs(lm_max) + abs(scale_count * lnscale))
        y.val = Ua
        y.err = abs(r_Uam1.err / r_Uam1.val if r_Uam1.val else _fdiv(r_Uam1.err, r_Uam1.val)) * abs(Ua)
        y.err += abs(r_Ua.err / r_Ua.val if r_Ua.val else _fdiv(r_Ua.err, r_Ua.val)) * abs(Ua)
        y.err += 4.440892098500626e-16 * (abs(a - a0) + 1.0) * abs(Ua)
        y.err *= abs(lm_0[0] - lm_max) + 1.0
        y.err *= abs(lm_1[0] - lm_max) + 1.0
        stat_e = gsl_sf_exp_mult_err_e10_e(lnm.val, lnm.err, y.val, y.err, result)
        return stat_e if stat_e != 0 else stat_0 if stat_0 != 0 else stat_1 if stat_1 != 0 else 0
    elif b <= x:
        a0 = a - _floor(a)
        scale_factor = 1.3407807929942596e+154
        scale_count = 0
        lnm = gsl_sf_result_struct()
        y = gsl_sf_result_struct()
        lm_0 = [0.0]
        U0 = gsl_sf_result_struct()
        ru = [0.0]
        CF1_count = [0]
        stat_CF1 = hyperg_U_CF1(a, b, 0, x, (ru, 0), (CF1_count, 0))
        r = ru[0] / a if a else _fdiv(ru[0], a)
        Ua = 1.4916681462400413e-154
        Uap1 = r * Ua
        ap = a
        while ap > a0 + 0.1:
            Uam1 = -((b - 2.0 * ap - x) * Ua + ap * (1.0 + ap - b) * Uap1)
            Uap1 = Ua
            Ua = Uam1
            au0 = abs(Ua)
            if au0 > scale_factor:
                Ua = Ua / scale_factor if scale_factor else _fdiv(Ua, scale_factor)
                Uap1 = Uap1 / scale_factor if scale_factor else _fdiv(Uap1, scale_factor)
                scale_count += 1
            elif au0 < (1.0 / scale_factor if scale_factor else _fdiv(1.0, scale_factor)):
                Ua *= scale_factor
                Uap1 *= scale_factor
                scale_count -= 1
            ap -= 1.0
        stat_U0 = hyperg_U_small_a_bgt0(a0, b, x, U0, (lm_0, 0))
        lnscale = _log(scale_factor)
        lnm.val = lm_0[0] - scale_count * lnscale
        lnm.err = 4.440892098500626e-16 * (abs(lm_0[0]) + abs(scale_count * lnscale))
        y.val = 1.4916681462400413e-154 * (U0.val / Ua if Ua else _fdiv(U0.val, Ua))
        y.err = 1.4916681462400413e-154 * _fdiv(U0.err, abs(Ua))
        y.err += 4.440892098500626e-16 * (abs(a0 - a) + CF1_count[0] + 1.0) * abs(y.val)
        stat_e = gsl_sf_exp_mult_err_e10_e(lnm.val, lnm.err, y.val, y.err, result)
        return stat_e if stat_e != 0 else stat_U0 if stat_U0 != 0 else stat_CF1 if stat_CF1 != 0 else 0
    else:
        scale_count_for = 0
        scale_count_bck = 0
        scale_factor = 1.3407807929942596e+154
        eps = a - _floor(a)
        a0 = 1.0 if eps == 0.0 else eps
        a1 = a0 + _ceil(0.5 * (b - x) - a0)
        lnm = gsl_sf_result_struct()
        y = gsl_sf_result_struct()
        CF1_count = [0]
        ru = [0.0]
        stat_CF1 = hyperg_U_CF1(a, b, 0, x, (ru, 0), (CF1_count, 0))
        r = ru[0] / a if a else _fdiv(ru[0], a)
        Ua = 1.4916681462400413e-154
        Uap1 = r * Ua
        ap = a
        while ap > a1 + 0.1:
            Uam1 = -((b - 2.0 * ap - x) * Ua + ap * (1.0 + ap - b) * Uap1)
            Uap1 = Ua
            Ua = Uam1
            au0 = abs(Ua)
            if au0 > scale_factor:
                Ua = Ua / scale_factor if scale_factor else _fdiv(Ua, scale_factor)
                Uap1 = Uap1 / scale_factor if scale_factor else _fdiv(Uap1, scale_factor)
                scale_count_bck += 1
            elif au0 < (1.0 / scale_factor if scale_factor else _fdiv(1.0, scale_factor)):
                Ua *= scale_factor
                Uap1 *= scale_factor
                scale_count_bck -= 1
            ap -= 1.0
        Ua1_bck = Ua
        stat_bck = stat_CF1
        r_Uam1 = gsl_sf_result_struct()
        r_Ua = gsl_sf_result_struct()
        lm_0 = [0.0]
        lm_1 = [0.0]
        stat_0 = hyperg_U_small_a_bgt0(a0 - 1.0, b, x, r_Uam1, (lm_0, 0))
        stat_1 = hyperg_U_small_a_bgt0(a0, b, x, r_Ua, (lm_1, 0))
        Uam1 = r_Uam1.val
        Ua = r_Ua.val
        lm_for = lm_0[0] if lm_0[0] > lm_1[0] else lm_1[0]
        Uam1 *= _exp(lm_0[0] - lm_for)
        Ua *= _exp(lm_1[0] - lm_for)
        ap = a0
        while ap < a1 - 0.1:
            Uap1 = _fdiv(-(Uam1 + (b - 2.0 * ap - x) * Ua), ap * (1.0 + ap - b))
            Uam1 = Ua
            Ua = Uap1
            au0 = abs(Ua)
            if au0 > scale_factor:
                Ua = Ua / scale_factor if scale_factor else _fdiv(Ua, scale_factor)
                Uam1 = Uam1 / scale_factor if scale_factor else _fdiv(Uam1, scale_factor)
                scale_count_for += 1
            elif au0 < (1.0 / scale_factor if scale_factor else _fdiv(1.0, scale_factor)):
                Ua *= scale_factor
                Uam1 *= scale_factor
                scale_count_for -= 1
            ap += 1.0
        Ua1_for = Ua
        stat_for = stat_0 if stat_0 != 0 else stat_1 if stat_1 != 0 else 0
        lnscale = _log(scale_factor)
        lnm.val = lm_for + (scale_count_for - scale_count_bck) * lnscale
        lnm.err = 4.440892098500626e-16 * (abs(lm_for) + abs(scale_count_for - scale_count_bck) * abs(lnscale))
        y.val = 1.4916681462400413e-154 * Ua1_for / Ua1_bck if Ua1_bck else _fdiv(1.4916681462400413e-154 * Ua1_for, Ua1_bck)
        y.err = 4.440892098500626e-16 * (abs(a - a0) + CF1_count[0] + 1.0) * abs(y.val)
        stat_e = gsl_sf_exp_mult_err_e10_e(lnm.val, lnm.err, y.val, y.err, result)
        return stat_e if stat_e != 0 else stat_bck if stat_bck != 0 else stat_for if stat_for != 0 else 0

def hyperg_U_origin(a, b, result):
    r1 = gsl_sf_result_struct()
    r2 = gsl_sf_result_struct()
    stat_1 = gsl_sf_gammainv_e(1.0 + a - b, r1)
    stat_2 = gsl_sf_gammainv_e(b, r2)
    factor = _fdiv(3.141592653589793, _sin(3.141592653589793 * b))
    result.val = factor * r1.val * r2.val
    result.err = abs(factor) * (r1.err + r2.err)
    result.e10 = 0
    return stat_1 if stat_1 != 0 else stat_2 if stat_2 != 0 else 0

def hyperg_U_int_origin(a, b, result):
    return hyperg_U_origin(float(a), float(b), result)

def hyperg_U_negx_M(a, b, x, result):
    if (((b <= 0.0 and b == _floor(b)) and a <= 0.0) and a == _floor(a)) and a >= b:
        K = gsl_sf_result_struct()
        stat_K = gsl_sf_hyperg_1F1_e(b - a, b, -x, K)
        stat_e = gsl_sf_exp_mult_err_e(x, 0.0, K.val, K.err, result)
        return stat_e if stat_e != 0 else stat_K if stat_K != 0 else 0
    return gsl_sf_hyperg_1F1_e(a, b, x, result)

def hyperg_U_negx(a, b, x, result):
    r1 = gsl_sf_result_struct()
    r2 = gsl_sf_result_struct()
    a_int = a == _floor(a)
    b_int = b == _floor(b)
    T1 = 0.0
    T1_err = 0.0
    T2 = 0.0
    T2_err = 0.0
    if (b_int and b <= 0.0) and (not ((a_int and a <= 0.0) and a >= b)):
        result.val = _nan
        result.err = _nan
        gsl_error('limit case integer b <= 0 unimplemented', 24)
        return 24
    else:
        stat_1 = gsl_sf_poch_e(1.0 + a - b, -a, r1)
        status = stat_1
        if r1.val != 0.0:
            Mr1 = gsl_sf_result_struct()
            stat_Mr1 = hyperg_U_negx_M(a, b, x, Mr1)
            status = status if status != 0 else stat_Mr1 if stat_Mr1 != 0 else 0
            T1 = Mr1.val * r1.val
            T1_err = 4.440892098500626e-16 * abs(T1) + abs(Mr1.err * r1.val) + abs(Mr1.val * r1.err)
    if (b_int and b >= 2.0) and (not (a_int and a <= b - 2.0)):
        result.val = _nan
        result.err = _nan
        gsl_error('limit case integer b >= 2 unimplemented', 24)
        return 24
    else:
        if (a_int and a <= 0.0) and b >= 1.0:
            r2.val = 0.0
            r2.err = 0.0
        else:
            stat_2 = gsl_sf_poch_e(a, -(1.0 + a - b), r2)
            status = status if status != 0 else stat_2 if stat_2 != 0 else 0
        if r2.val != 0.0:
            Mr2 = gsl_sf_result_struct()
            stat_Mr2 = hyperg_U_negx_M(1.0 + a - b, 2.0 - b, x, Mr2)
            T2 = Mr2.val * r2.val
            T2_err = 4.440892098500626e-16 * abs(T2) + abs(Mr2.err * r2.val) + abs(Mr2.val * r2.err)
            status = status if status != 0 else stat_Mr2 if stat_Mr2 != 0 else 0
            if T2 != 0.0:
                x1mb = _pow(x, 1.0 - b)
                T2 = x1mb * T2
                T2_err = abs(x1mb) * T2_err
    result.val = T1 + T2
    result.err = 4.440892098500626e-16 * abs(result.val) + (T1_err + T2_err)
    result.e10 = 0
    return status

def hyperg_U_int_negx(a, b, x, result):
    if a < b and b <= 0:
        r1 = gsl_sf_result_e10_struct()
        z21_z = _pow(x, float(1 - b))
        status = hyperg_U_negx(float(1 + a - b), float(2 - b), x, r1)
        res_tem = z21_z * r1.val
        res_tem_err = abs(z21_z) * r1.err
        result.val = res_tem
        result.err = res_tem_err
        return status
    else:
        return hyperg_U_negx(float(a), float(b), x, result)

def gsl_sf_hyperg_U_int_e10_e(a, b, x, result):
    if x == 0.0 and b >= 1:
        result.val = _nan
        result.err = _nan
        result.e10 = 0
        gsl_error('domain error', 1)
        return 1
    elif x == 0.0:
        return hyperg_U_int_origin(a, b, result)
    elif x < 0.0:
        return hyperg_U_int_negx(a, b, x, result)
    elif b >= 1:
        return hyperg_U_int_bge1(a, b, x, result)
    else:
        U = gsl_sf_result_e10_struct()
        ln_x = _log(x)
        ap = 1 + a - b
        bp = 2 - b
        stat_U = hyperg_U_int_bge1(ap, bp, x, U)
        ln_pre_val = (1.0 - b) * ln_x
        ln_pre_err = 4.440892098500626e-16 * (abs(b) + 1.0) * abs(ln_x)
        ln_pre_err += 4.440892098500626e-16 * abs(1.0 - b)
        stat_e = gsl_sf_exp_mult_err_e10_e(ln_pre_val + U.e10 * 2.302585092994046, ln_pre_err, U.val, U.err, result)
        return stat_e if stat_e != 0 else stat_U if stat_U != 0 else 0

def gsl_sf_hyperg_U_e10_e(a, b, x, result):
    rinta = _floor(a + 0.5)
    rintb = _floor(b + 0.5)
    a_integer = abs(a - rinta) < 2.220446049250313e-13
    b_integer = abs(b - rintb) < 2.220446049250313e-13
    if x == 0.0 and b >= 1.0:
        result.val = _nan
        result.err = _nan
        result.e10 = 0
        gsl_error('domain error', 1)
        return 1
    elif a == 0.0:
        result.val = 1.0
        result.err = 0.0
        result.e10 = 0
        return 0
    elif x == 0.0:
        return hyperg_U_origin(a, b, result)
    elif a_integer and b == a + 1.0:
        powx1N_1 = gsl_sf_result_struct()
        gsl_sf_pow_int_e(x, _int(-a), powx1N_1)
        result.val = powx1N_1.val
        result.err = powx1N_1.err
        result.e10 = 0
        return 0
    elif a_integer and b_integer:
        return gsl_sf_hyperg_U_int_e10_e(_int(rinta), _int(rintb), x, result)
    elif x < 0.0:
        return hyperg_U_negx(a, b, x, result)
    elif b >= 1.0:
        return hyperg_U_bge1(a, b, x, result)
    else:
        lnx = _log(x)
        ln_pre_val = (1.0 - b) * lnx
        ln_pre_err = abs(lnx) * 2.0 * 2.220446049250313e-16 * (1.0 + abs(b))
        ap = 1.0 + a - b
        bp = 2.0 - b
        U = gsl_sf_result_e10_struct()
        stat_U = hyperg_U_bge1(ap, bp, x, U)
        stat_e = gsl_sf_exp_mult_err_e10_e(ln_pre_val + U.e10 * 2.302585092994046, ln_pre_err, U.val, U.err, result)
        return stat_e if stat_e != 0 else stat_U if stat_U != 0 else 0

def gsl_sf_hyperg_U_int_e(a, b, x, result):
    re = gsl_sf_result_e10_struct(0.0, 0.0, 0)
    stat_U = gsl_sf_hyperg_U_int_e10_e(a, b, x, re)
    stat_c = gsl_sf_result_smash_e(re, result)
    return stat_c if stat_c != 0 else stat_U if stat_U != 0 else 0

def gsl_sf_hyperg_U_e(a, b, x, result):
    re = gsl_sf_result_e10_struct(0.0, 0.0, 0)
    stat_U = gsl_sf_hyperg_U_e10_e(a, b, x, re)
    stat_c = gsl_sf_result_smash_e(re, result)
    return stat_c if stat_c != 0 else stat_U if stat_U != 0 else 0

def gsl_sf_hyperg_U_int(a, b, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_hyperg_U_int_e(a, b, x, result)
    if status != 0:
        gsl_error('gsl_sf_hyperg_U_int_e(a, b, x, &result)', status)
        return result.val
    return result.val

def gsl_sf_hyperg_U(a, b, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_hyperg_U_e(a, b, x, result)
    if status != 0:
        gsl_error('gsl_sf_hyperg_U_e(a, b, x, &result)', status)
        return result.val
    return result.val
from .._err import gsl_error
from ..sys.infnan import gsl_finite
from ..specfunc.bessel_Knu import gsl_sf_bessel_lnKnu_e
from ..specfunc.exp import gsl_sf_exp_e, gsl_sf_exp_e10_e, gsl_sf_exp_err_e, gsl_sf_exp_err_e10_e, gsl_sf_exprel_e
from ..specfunc.exp_.exp_mult import gsl_sf_exp_mult_err_e, gsl_sf_exp_mult_err_e10_e
from ..specfunc.gamma_.gamma import gsl_sf_gamma_e, gsl_sf_gammainv, gsl_sf_gammainv_e, gsl_sf_lnfact_e
from ..specfunc.hyperg_.hyperg_1F1 import gsl_sf_hyperg_1F1_e
from ..specfunc.hyperg import gsl_sf_hyperg_U_large_b_e
from ..specfunc.laguerre import gsl_sf_laguerre_n_e
from ..specfunc.poch import gsl_sf_poch, gsl_sf_poch_e, gsl_sf_pochrel_e
from ..specfunc.pow_int import gsl_sf_pow_int_e
from ..specfunc.result import gsl_sf_result_smash_e
