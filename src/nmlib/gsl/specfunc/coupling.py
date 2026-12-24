"""Translated from specfunc/coupling.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2001, 2002 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _idiv, _imod, _inf, _log, _nan, _sqrt
from .._types import gsl_sf_result_struct

def locMax3(a, b, c):
    d = a if a > b else b
    return d if d > c else c

def locMin3(a, b, c):
    d = a if a < b else b
    return d if d < c else c

def locMin5(a, b, c, d, e):
    f = a if a < b else b
    g = c if c < d else d
    h = f if f < g else g
    return e if e < h else h

def delta(ta, tb, tc, d):
    f1 = gsl_sf_result_struct()
    f2 = gsl_sf_result_struct()
    f3 = gsl_sf_result_struct()
    f4 = gsl_sf_result_struct()
    status = 0
    status += gsl_sf_fact_e(_idiv(ta + tb - tc, 2) & 4294967295, f1)
    status += gsl_sf_fact_e(_idiv(ta + tc - tb, 2) & 4294967295, f2)
    status += gsl_sf_fact_e(_idiv(tb + tc - ta, 2) & 4294967295, f3)
    status += gsl_sf_fact_e(_idiv(ta + tb + tc, 2) + 1 & 4294967295, f4)
    if status != 0:
        d.val = _inf
        d.err = _inf
        gsl_error('overflow', 16)
        return 16
    d.val = f1.val * f2.val * f3.val / f4.val if f4.val else _fdiv(f1.val * f2.val * f3.val, f4.val)
    d.err = 8.881784197001252e-16 * abs(d.val)
    return 0

def triangle_selection_fails(two_ja, two_jb, two_jc):
    return 1 if (two_jb < abs(two_ja - two_jc) or two_jb > two_ja + two_jc) or two_ja + two_jb + two_jc & 1 else 0

def m_selection_fails(two_ja, two_jb, two_jc, two_ma, two_mb, two_mc):
    return 1 if (((((abs(two_ma) > two_ja or abs(two_mb) > two_jb) or abs(two_mc) > two_jc) or two_ja + two_ma & 1) or two_jb + two_mb & 1) or two_jc + two_mc & 1) or two_ma + two_mb + two_mc != 0 else 0

def gsl_sf_coupling_3j_e(two_ja, two_jb, two_jc, two_ma, two_mb, two_mc, result):
    if (two_ja < 0 or two_jb < 0) or two_jc < 0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif triangle_selection_fails(two_ja, two_jb, two_jc) or m_selection_fails(two_ja, two_jb, two_jc, two_ma, two_mb, two_mc):
        result.val = 0.0
        result.err = 0.0
        return 0
    elif ((two_ma == 0 and two_mb == 0) and two_mc == 0) and _imod(two_ja + two_jb + two_jc, 4) == 2:
        result.val = 0.0
        result.err = 0.0
        return 0
    else:
        jca = _idiv(-two_ja + two_jb + two_jc, 2)
        jcb = _idiv(two_ja - two_jb + two_jc, 2)
        jcc = _idiv(two_ja + two_jb - two_jc, 2)
        jmma = _idiv(two_ja - two_ma, 2)
        jmmb = _idiv(two_jb - two_mb, 2)
        jmmc = _idiv(two_jc - two_mc, 2)
        jpma = _idiv(two_ja + two_ma, 2)
        jpmb = _idiv(two_jb + two_mb, 2)
        jpmc = _idiv(two_jc + two_mc, 2)
        jsum = _idiv(two_ja + two_jb + two_jc, 2)
        kmin = locMax3(0, jpmb - jmmc, jmma - jpmc)
        kmax = locMin3(jcc, jmma, jpmb)
        sign = -1 if kmin - jpma + jmmb & 1 else 1
        status = 0
        sum_pos = 0.0
        sum_neg = 0.0
        sum_err = 0.0
        bc1 = gsl_sf_result_struct()
        bc2 = gsl_sf_result_struct()
        bc3 = gsl_sf_result_struct()
        bcn1 = gsl_sf_result_struct()
        bcn2 = gsl_sf_result_struct()
        bcd1 = gsl_sf_result_struct()
        bcd2 = gsl_sf_result_struct()
        bcd3 = gsl_sf_result_struct()
        bcd4 = gsl_sf_result_struct()
        term = gsl_sf_result_struct()
        lnorm = gsl_sf_result_struct()
        status += gsl_sf_lnchoose_e(two_ja & 4294967295, jcc & 4294967295, bcn1)
        status += gsl_sf_lnchoose_e(two_jb & 4294967295, jcc & 4294967295, bcn2)
        status += gsl_sf_lnchoose_e(jsum + 1 & 4294967295, jcc & 4294967295, bcd1)
        status += gsl_sf_lnchoose_e(two_ja & 4294967295, jmma & 4294967295, bcd2)
        status += gsl_sf_lnchoose_e(two_jb & 4294967295, jmmb & 4294967295, bcd3)
        status += gsl_sf_lnchoose_e(two_jc & 4294967295, jpmc & 4294967295, bcd4)
        lnorm.val = 0.5 * (bcn1.val + bcn2.val - bcd1.val - bcd2.val - bcd3.val - bcd4.val - _log(two_jc + 1.0))
        lnorm.err = 0.5 * (bcn1.err + bcn2.err + bcd1.err + bcd2.err + bcd3.err + bcd4.err + 2.220446049250313e-16 * _log(two_jc + 1.0))
        for k in range(kmin, kmax + 1):
            status += gsl_sf_lnchoose_e(jcc & 4294967295, k & 4294967295, bc1)
            status += gsl_sf_lnchoose_e(jcb & 4294967295, jmma - k & 4294967295, bc2)
            status += gsl_sf_lnchoose_e(jca & 4294967295, jpmb - k & 4294967295, bc3)
            status += gsl_sf_exp_err_e(bc1.val + bc2.val + bc3.val + lnorm.val, bc1.err + bc2.err + bc3.err + lnorm.err, term)
            if status != 0:
                result.val = _inf
                result.err = _inf
                gsl_error('overflow', 16)
                return 16
            if sign < 0:
                sum_neg += term.val
            else:
                sum_pos += term.val
            sum_err += term.err
            sign = -sign
        result.val = sum_pos - sum_neg
        result.err = sum_err
        result.err += 4.440892098500626e-16 * (sum_pos + sum_neg)
        result.err += 4.440892098500626e-16 * (kmax - kmin) * abs(result.val)
        return 0

def gsl_sf_coupling_6j_INCORRECT_e(two_ja, two_jb, two_jc, two_jd, two_je, two_jf, result):
    return gsl_sf_coupling_6j_e(two_ja, two_jb, two_je, two_jd, two_jc, two_jf, result)

def gsl_sf_coupling_6j_e(two_ja, two_jb, two_jc, two_jd, two_je, two_jf, result):
    if ((((two_ja < 0 or two_jb < 0) or two_jc < 0) or two_jd < 0) or two_je < 0) or two_jf < 0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif ((triangle_selection_fails(two_ja, two_jb, two_jc) or triangle_selection_fails(two_ja, two_je, two_jf)) or triangle_selection_fails(two_jb, two_jd, two_jf)) or triangle_selection_fails(two_je, two_jd, two_jc):
        result.val = 0.0
        result.err = 0.0
        return 0
    else:
        n1 = gsl_sf_result_struct()
        d1 = gsl_sf_result_struct()
        d2 = gsl_sf_result_struct()
        d3 = gsl_sf_result_struct()
        d4 = gsl_sf_result_struct()
        d5 = gsl_sf_result_struct()
        d6 = gsl_sf_result_struct()
        sum_pos = 0.0
        sum_neg = 0.0
        sumsq_err = 0.0
        status = 0
        status += delta(two_ja, two_jb, two_jc, d1)
        status += delta(two_ja, two_je, two_jf, d2)
        status += delta(two_jb, two_jd, two_jf, d3)
        status += delta(two_je, two_jd, two_jc, d4)
        if status != 0:
            result.val = _inf
            result.err = _inf
            gsl_error('overflow', 16)
            return 16
        norm = _sqrt(d1.val) * _sqrt(d2.val) * _sqrt(d3.val) * _sqrt(d4.val)
        tkmin = locMax3(0, two_ja + two_jd - two_jc - two_jf, two_jb + two_je - two_jc - two_jf)
        tkmax = locMin5(two_ja + two_jb + two_je + two_jd + 2, two_ja + two_jb - two_jc, two_je + two_jd - two_jc, two_ja + two_je - two_jf, two_jb + two_jd - two_jf)
        phase = -1.0 if _idiv(two_ja + two_jb + two_je + two_jd + tkmin, 2) & 1 else 1.0
        for tk in range(tkmin, tkmax + 1, 2):
            den_1 = gsl_sf_result_struct()
            den_2 = gsl_sf_result_struct()
            d1_a = gsl_sf_result_struct()
            d1_b = gsl_sf_result_struct()
            status = 0
            status += gsl_sf_fact_e(_idiv(two_ja + two_jb + two_je + two_jd - tk, 2) + 1 & 4294967295, n1)
            status += gsl_sf_fact_e(_idiv(tk, 2) & 4294967295, d1_a)
            status += gsl_sf_fact_e(_idiv(two_jc + two_jf - two_ja - two_jd + tk, 2) & 4294967295, d1_b)
            status += gsl_sf_fact_e(_idiv(two_jc + two_jf - two_jb - two_je + tk, 2) & 4294967295, d2)
            status += gsl_sf_fact_e(_idiv(two_ja + two_jb - two_jc - tk, 2) & 4294967295, d3)
            status += gsl_sf_fact_e(_idiv(two_je + two_jd - two_jc - tk, 2) & 4294967295, d4)
            status += gsl_sf_fact_e(_idiv(two_ja + two_je - two_jf - tk, 2) & 4294967295, d5)
            status += gsl_sf_fact_e(_idiv(two_jb + two_jd - two_jf - tk, 2) & 4294967295, d6)
            if status != 0:
                result.val = _inf
                result.err = _inf
                gsl_error('overflow', 16)
                return 16
            d1.val = d1_a.val * d1_b.val
            d1.err = d1_a.err * abs(d1_b.val) + abs(d1_a.val) * d1_b.err
            den_1.val = d1.val * d2.val * d3.val
            den_1.err = d1.err * abs(d2.val * d3.val)
            den_1.err += d2.err * abs(d1.val * d3.val)
            den_1.err += d3.err * abs(d1.val * d2.val)
            den_2.val = d4.val * d5.val * d6.val
            den_2.err = d4.err * abs(d5.val * d6.val)
            den_2.err += d5.err * abs(d4.val * d6.val)
            den_2.err += d6.err * abs(d4.val * d5.val)
            term = (phase * n1.val / den_1.val if den_1.val else _fdiv(phase * n1.val, den_1.val)) / den_2.val if den_2.val else _fdiv(phase * n1.val / den_1.val if den_1.val else _fdiv(phase * n1.val, den_1.val), den_2.val)
            phase = -phase
            term_err = _fdiv(_fdiv(n1.err, abs(den_1.val)), abs(den_2.val))
            term_err += abs(term / den_1.val if den_1.val else _fdiv(term, den_1.val)) * den_1.err
            term_err += abs(term / den_2.val if den_2.val else _fdiv(term, den_2.val)) * den_2.err
            if term >= 0.0:
                sum_pos += norm * term
            else:
                sum_neg -= norm * term
            sumsq_err += norm * norm * term_err * term_err
        result.val = sum_pos - sum_neg
        result.err = 4.440892098500626e-16 * (sum_pos + sum_neg)
        result.err += _sqrt(_fdiv(sumsq_err, 0.5 * (tkmax - tkmin) + 1.0))
        result.err += 4.440892098500626e-16 * (tkmax - tkmin + 2.0) * abs(result.val)
        return 0

def gsl_sf_coupling_RacahW_e(two_ja, two_jb, two_jc, two_jd, two_je, two_jf, result):
    status = gsl_sf_coupling_6j_e(two_ja, two_jb, two_je, two_jd, two_jc, two_jf, result)
    phase_sum = _idiv(two_ja + two_jb + two_jc + two_jd, 2)
    result.val *= -1.0 if phase_sum & 1 else 1.0
    return status

def gsl_sf_coupling_9j_e(two_ja, two_jb, two_jc, two_jd, two_je, two_jf, two_jg, two_jh, two_ji, result):
    if (((((((two_ja < 0 or two_jb < 0) or two_jc < 0) or two_jd < 0) or two_je < 0) or two_jf < 0) or two_jg < 0) or two_jh < 0) or two_ji < 0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif ((((triangle_selection_fails(two_ja, two_jb, two_jc) or triangle_selection_fails(two_jd, two_je, two_jf)) or triangle_selection_fails(two_jg, two_jh, two_ji)) or triangle_selection_fails(two_ja, two_jd, two_jg)) or triangle_selection_fails(two_jb, two_je, two_jh)) or triangle_selection_fails(two_jc, two_jf, two_ji):
        result.val = 0.0
        result.err = 0.0
        return 0
    else:
        tkmin = locMax3(abs(two_ja - two_ji), abs(two_jh - two_jd), abs(two_jb - two_jf))
        tkmax = locMin3(two_ja + two_ji, two_jh + two_jd, two_jb + two_jf)
        sum_pos = 0.0
        sum_neg = 0.0
        sumsq_err = 0.0
        for tk in range(tkmin, tkmax + 1, 2):
            s1 = gsl_sf_result_struct()
            s2 = gsl_sf_result_struct()
            s3 = gsl_sf_result_struct()
            status = 0
            status += gsl_sf_coupling_6j_e(two_ja, two_ji, tk, two_jh, two_jd, two_jg, s1)
            status += gsl_sf_coupling_6j_e(two_jb, two_jf, tk, two_jd, two_jh, two_je, s2)
            status += gsl_sf_coupling_6j_e(two_ja, two_ji, tk, two_jf, two_jb, two_jc, s3)
            if status != 0:
                result.val = _inf
                result.err = _inf
                gsl_error('overflow', 16)
                return 16
            term = s1.val * s2.val * s3.val
            term_err = s1.err * abs(s2.val * s3.val)
            term_err += s2.err * abs(s1.val * s3.val)
            term_err += s3.err * abs(s1.val * s2.val)
            if term >= 0.0:
                sum_pos += (tk + 1) * term
            else:
                sum_neg -= (tk + 1) * term
            sumsq_err += (tk + 1) * term_err * ((tk + 1) * term_err)
        phase = -1.0 if tkmin & 1 else 1.0
        result.val = phase * (sum_pos - sum_neg)
        result.err = 4.440892098500626e-16 * (sum_pos + sum_neg)
        result.err += _sqrt(_fdiv(sumsq_err, 0.5 * (tkmax - tkmin) + 1.0))
        result.err += 4.440892098500626e-16 * (tkmax - tkmin + 2.0) * abs(result.val)
        return 0

def gsl_sf_coupling_3j(two_ja, two_jb, two_jc, two_ma, two_mb, two_mc):
    result = gsl_sf_result_struct()
    status = gsl_sf_coupling_3j_e(two_ja, two_jb, two_jc, two_ma, two_mb, two_mc, result)
    if status != 0:
        gsl_error('gsl_sf_coupling_3j_e(two_ja, two_jb, two_jc, two_ma, two_mb, two_mc, &result)', status)
        return result.val
    return result.val

def gsl_sf_coupling_6j_INCORRECT(two_ja, two_jb, two_jc, two_jd, two_je, two_jf):
    result = gsl_sf_result_struct()
    status = gsl_sf_coupling_6j_INCORRECT_e(two_ja, two_jb, two_jc, two_jd, two_je, two_jf, result)
    if status != 0:
        gsl_error('gsl_sf_coupling_6j_INCORRECT_e(two_ja, two_jb, two_jc, two_jd, two_je, two_jf, &result)', status)
        return result.val
    return result.val

def gsl_sf_coupling_6j(two_ja, two_jb, two_jc, two_jd, two_je, two_jf):
    result = gsl_sf_result_struct()
    status = gsl_sf_coupling_6j_e(two_ja, two_jb, two_jc, two_jd, two_je, two_jf, result)
    if status != 0:
        gsl_error('gsl_sf_coupling_6j_e(two_ja, two_jb, two_jc, two_jd, two_je, two_jf, &result)', status)
        return result.val
    return result.val

def gsl_sf_coupling_RacahW(two_ja, two_jb, two_jc, two_jd, two_je, two_jf):
    result = gsl_sf_result_struct()
    status = gsl_sf_coupling_RacahW_e(two_ja, two_jb, two_jc, two_jd, two_je, two_jf, result)
    if status != 0:
        gsl_error('gsl_sf_coupling_RacahW_e(two_ja, two_jb, two_jc, two_jd, two_je, two_jf, &result)', status)
        return result.val
    return result.val

def gsl_sf_coupling_9j(two_ja, two_jb, two_jc, two_jd, two_je, two_jf, two_jg, two_jh, two_ji):
    result = gsl_sf_result_struct()
    status = gsl_sf_coupling_9j_e(two_ja, two_jb, two_jc, two_jd, two_je, two_jf, two_jg, two_jh, two_ji, result)
    if status != 0:
        gsl_error('gsl_sf_coupling_9j_e(two_ja, two_jb, two_jc, two_jd, two_je, two_jf, two_jg, two_jh, two_ji, &result)', status)
        return result.val
    return result.val
from .._err import gsl_error
from ..specfunc.exp import gsl_sf_exp_err_e
from ..specfunc.gamma_.gamma import gsl_sf_fact_e
from ..specfunc.gamma import gsl_sf_lnchoose_e
