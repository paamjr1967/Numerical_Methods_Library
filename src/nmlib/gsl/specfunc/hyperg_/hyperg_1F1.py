"""Translated from specfunc/hyperg/hyperg_1F1.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Copyright (C) 2010 Brian Gough
Copyright (C) 2026 Patrick Alken
GNU General Public License, version 3 or later.
"""
from ..._rt import _Struct, _ceil, _exp, _fdiv, _floor, _inf, _int, _log, _nan, _sqrt
from ..._types import gsl_dd, gsl_sf_result_struct

class hyp1f1_scaled(_Struct):
    __slots__ = ('v', 'e2', 'l', 'lx', 'e', 'amp')

    def __init__(self, v=0.0, e2=0.0, l=0.0, lx=0.0, e=0.0, amp=0.0):
        self.v = v
        self.e2 = e2
        self.l = l
        self.lx = lx
        self.e = e
        self.amp = amp

    def copy(self):
        return hyp1f1_scaled(self.v, self.e2, self.l, self.lx, self.e, self.amp)

class hyp1f1_rec(_Struct):
    __slots__ = ('f0', 'f1', 'g0', 'g1', 'h0', 'h1', 'e2', 'l', 'lx', 'rerr')

    def __init__(self, f0=None, f1=None, g0=0.0, g1=0.0, h0=0.0, h1=0.0, e2=0.0, l=0.0, lx=0.0, rerr=0.0):
        self.f0 = gsl_dd() if f0 is None else f0
        self.f1 = gsl_dd() if f1 is None else f1
        self.g0 = g0
        self.g1 = g1
        self.h0 = h0
        self.h1 = h1
        self.e2 = e2
        self.l = l
        self.lx = lx
        self.rerr = rerr

    def copy(self):
        return hyp1f1_rec(self.f0.copy(), self.f1.copy(), self.g0, self.g1, self.h0, self.h1, self.e2, self.l, self.lx, self.rerr)

def hyp1f1_set_unit(r):
    r.v = 1.0
    r.e2 = 0.0
    r.l = 0.0
    r.lx = 0.0
    r.e = 0.0
    r.amp = 1.0

def hyp1f1_isnpint(x):
    return 1 if x <= 0.0 and x == _floor(x) else 0

def hyp1f1_relerr(r):
    if r.v == 0.0:
        return 0.0 if r.e == 0.0 else _inf
    return _fdiv(r.e, abs(r.v))

def hyp1f1_keep_better(best, have, stat, t):
    if ((stat == 0 and gsl_finite(t.v)) and gsl_finite(t.e)) and (not have[0][have[1]] or hyp1f1_relerr(t) < hyp1f1_relerr(best)):
        best._set(t)
        have[0][have[1]] = 1

def hyp1f1_series(a, alo, b, blo, x, r):
    kcross = ((-a if -a > -b else -b) if (-a if -a > -b else -b) > 0.0 else 0.0) + 2.0
    terminating = 1 if hyp1f1_isnpint(a) and alo == 0.0 else 0
    t = 1.0
    s = 1.0
    sabs = 1.0
    skabs = 0.0
    hyp1f1_set_unit(r)
    k = 0.0
    while k < 1000000.0:
        ak = a + k + alo
        if ak == 0.0 and terminating:
            break
        ratio = _fdiv(ak, (b + k + blo) * (k + 1.0)) * x
        t *= ratio
        s += t
        sabs += abs(t)
        skabs += abs(t) * (k + 1.0)
        if not abs(t) <= 1e+150:
            if not gsl_finite(t):
                r.v = _nan
                return 16
            t = gsl_ldexp(t, -500)
            s = gsl_ldexp(s, -500)
            sabs = gsl_ldexp(sabs, -500)
            skabs = gsl_ldexp(skabs, -500)
            r.e2 += 500.0
        if (not terminating and k > kcross) and abs(t) < 5.551115123125783e-17 * abs(s):
            rr = abs(_fdiv(a + k + 1.0, (b + k + 1.0) * (k + 2.0)) * x)
            rr2 = abs(_fdiv(a + k + 2.0, (b + k + 2.0) * (k + 3.0)) * x)
            if rr < 1.0 and rr2 <= rr:
                tail = _fdiv(abs(t) * rr, 1.0 - rr)
                if tail < 5.551115123125783e-17 * abs(s):
                    r.v = s
                    r.e = 2.220446049250313e-16 * (2.0 * sabs + (8.0 * _sqrt(sabs * (skabs + 1.0)) if 8.0 * _sqrt(sabs * (skabs + 1.0)) > skabs + 1.0 else skabs + 1.0)) + 2.0 * tail
                    r.amp = _fdiv(sabs, abs(s))
                    return 0
        k += 1.0
    if k >= 1000000.0:
        r.v = s
        r.e = _inf
        r.amp = _inf
        return 11
    r.v = s
    r.e = 2.220446049250313e-16 * (2.0 * sabs + (8.0 * _sqrt(sabs * (skabs + 1.0)) if 8.0 * _sqrt(sabs * (skabs + 1.0)) > skabs + 1.0 else skabs + 1.0))
    r.amp = _fdiv(sabs, abs(s)) if s != 0.0 else _inf
    return 0

def hyp1f1_series_dd(a, b, x, r):
    kcross = ((-a.hi if -a.hi > -b.hi else -b.hi) if (-a.hi if -a.hi > -b.hi else -b.hi) > 0.0 else 0.0) + 2.0
    terminating = 1 if hyp1f1_isnpint(a.hi) and a.lo == 0.0 else 0
    t = gsl_dd()
    s = gsl_dd()
    sabs = 1.0
    tail = 0.0
    t.hi = 1.0
    t.lo = 0.0
    s = t.copy()
    hyp1f1_set_unit(r)
    k = 0.0
    while k < 1000000.0:
        ak = gsl_dd_add_d(a, k)
        ratio = gsl_dd()
        if ak.hi == 0.0 and terminating:
            break
        ratio = gsl_dd_div(gsl_dd_mul(ak, x), gsl_dd_mul_d(gsl_dd_add_d(b, k), k + 1.0))
        t = gsl_dd_mul(t, ratio)
        s = gsl_dd_add(s, t)
        sabs += abs(t.hi)
        if not abs(t.hi) <= 1e+150:
            if not gsl_finite(t.hi):
                return 16
            t.hi = gsl_ldexp(t.hi, -500)
            t.lo = gsl_ldexp(t.lo, -500)
            s.hi = gsl_ldexp(s.hi, -500)
            s.lo = gsl_ldexp(s.lo, -500)
            sabs = gsl_ldexp(sabs, -500)
            r.e2 += 500.0
        if (not terminating and k > kcross) and abs(t.hi) < 1e-20 * abs(s.hi):
            rr = abs(_fdiv(a.hi + k + 1.0, (b.hi + k + 1.0) * (k + 2.0)) * x.hi)
            rr2 = abs(_fdiv(a.hi + k + 2.0, (b.hi + k + 2.0) * (k + 3.0)) * x.hi)
            if (rr < 1.0 and rr2 <= rr) and _fdiv(abs(t.hi) * rr, 1.0 - rr) < 1e-20 * abs(s.hi):
                tail = _fdiv(2.0 * abs(t.hi) * rr, 1.0 - rr)
                break
        k += 1.0
    if k >= 1000000.0:
        return 11
    r.v = s.hi + s.lo
    r.e = 1e-31 * (2.0 + 6.0 * _sqrt(k + 1.0)) * sabs + tail + 1.1102230246251565e-16 * abs(r.v)
    r.amp = 1.0
    return 0

def hyp1f1_asymp(a, alo, b, blo, x, r):
    lgb = gsl_sf_result_struct()
    lga = gsl_sf_result_struct()
    lgba = gsl_sf_result_struct()
    sgb = [0.0]
    sga = [0.0]
    sgba = [0.0]
    t = 1.0
    s = 1.0
    sabs = 1.0
    prev = _inf
    if hyp1f1_isnpint(a) and alo == 0.0 or x < 2.0 * (abs(a) + abs(b)) + 10.0:
        return 1
    stat = gsl_sf_lngamma_sgn_e(b, lgb, (sgb, 0))
    stat += gsl_sf_lngamma_sgn_e(a, lga, (sga, 0))
    if stat != 0:
        return 1
    k = 0.0
    while k < 1000.0:
        next = _fdiv(t * (1.0 - a + k) * (b - a + k), (k + 1.0) * x)
        if abs(next) >= prev or abs(next) >= abs(t):
            break
        prev = abs(t)
        t = next
        s += t
        sabs += abs(t)
        if abs(t) < 5.551115123125783e-17 * abs(s):
            break
        k += 1.0
    if not abs(t) < 1e-06 * abs(s):
        return 1
    r.v = sgb[0] * sga[0] * s
    r.e2 = 0.0
    r.l = lgb.val - lga.val + (a - b) * _log(x)
    r.lx = 1.0
    r.e = 2.220446049250313e-16 * (4.0 + 2.0 * k) * sabs + 2.0 * abs(t)
    r.e += abs(s) * (lgb.err + lga.err + 2.220446049250313e-16 * (abs(lgb.val) + abs(lga.val) + 2.0 * abs((a - b) * _log(x))))
    if alo != 0.0:
        psi = gsl_sf_result_struct()
        if gsl_sf_psi_e(a, psi) != 0:
            return 1
        r.e += abs(s) * abs(alo) * (abs(_log(x)) + abs(psi.val))
    if blo != 0.0:
        psi = gsl_sf_result_struct()
        if gsl_sf_psi_e(b, psi) != 0:
            return 1
        r.e += abs(s) * abs(blo) * (abs(_log(x)) + abs(psi.val))
    if not hyp1f1_isnpint(b - a):
        stat = gsl_sf_lngamma_sgn_e(b - a, lgba, (sgba, 0))
        if stat != 0:
            return 1
        lrel = lga.val - lgba.val + (b - 2.0 * a) * _log(x) - x
        if lrel > -2.0:
            return 1
        r.e += 2.0 * abs(s) * _exp(lrel)
    r.amp = 1.0
    return 0

def hyp1f1_rec_init(w, m1, m0, x):
    dl = m1.l - m0.l + (m1.lx - m0.lx) * x
    w.e2 = m0.e2
    w.l = m0.l
    w.lx = m0.lx
    w.f0.hi = m0.v
    w.f0.lo = 0.0
    w.f1.hi = gsl_ldexp(m1.v if dl == 0.0 else m1.v * _exp(dl), _int(m1.e2 - m0.e2))
    w.f1.lo = 0.0
    w.g0 = 0.0
    w.g1 = abs(w.f1.hi)
    w.h0 = abs(w.f0.hi)
    w.h1 = 0.0
    w.rerr = 0.0

def hyp1f1_rec_step(w, p, q, d):
    pd = p.hi
    qd = q.hi
    dd = d.hi
    f = gsl_dd()
    g = (pd * w.g0 + qd * w.g1) / dd if dd else _fdiv(pd * w.g0 + qd * w.g1, dd)
    h = (pd * w.h0 + qd * w.h1) / dd if dd else _fdiv(pd * w.h0 + qd * w.h1, dd)
    tp = gsl_dd_two_prod(pd, w.f0.hi)
    tq = gsl_dd_two_prod(qd, w.f1.hi)
    sn = gsl_dd_two_sum(tp.hi, tq.hi)
    nlo = sn.lo + tp.lo + tq.lo + pd * w.f0.lo + qd * w.f1.lo + p.lo * w.f0.hi + q.lo * w.f1.hi
    fh = sn.hi / dd if dd else _fdiv(sn.hi, dd)
    fd = gsl_dd_two_prod(fh, dd)
    fl = (sn.hi - fd.hi - fd.lo + nlo - fh * d.lo) / dd if dd else _fdiv(sn.hi - fd.hi - fd.lo + nlo - fh * d.lo, dd)
    f = gsl_dd_two_sum(fh, fl)
    scale = abs(f.hi) if abs(f.hi) > (abs(g) if abs(g) > abs(h) else abs(h)) else abs(g) if abs(g) > abs(h) else abs(h)
    if scale > 0.0:
        w.rerr += _fdiv(1e-30 * (abs(pd * w.f0.hi) + abs(qd * w.f1.hi)), abs(dd) * scale)
    w.f1._set(w.f0)
    w.f0._set(f)
    w.g1 = w.g0
    w.g0 = g
    w.h1 = w.h0
    w.h0 = h
    m = (abs(w.f0.hi) if abs(w.f0.hi) > abs(w.f1.hi) else abs(w.f1.hi)) if (abs(w.f0.hi) if abs(w.f0.hi) > abs(w.f1.hi) else abs(w.f1.hi)) > ((abs(w.g0) if abs(w.g0) > abs(w.g1) else abs(w.g1)) if (abs(w.g0) if abs(w.g0) > abs(w.g1) else abs(w.g1)) > (abs(w.h0) if abs(w.h0) > abs(w.h1) else abs(w.h1)) else abs(w.h0) if abs(w.h0) > abs(w.h1) else abs(w.h1)) else (abs(w.g0) if abs(w.g0) > abs(w.g1) else abs(w.g1)) if (abs(w.g0) if abs(w.g0) > abs(w.g1) else abs(w.g1)) > (abs(w.h0) if abs(w.h0) > abs(w.h1) else abs(w.h1)) else abs(w.h0) if abs(w.h0) > abs(w.h1) else abs(w.h1)
    if m > 1e+150 or (m < 1e-150 and m > 0.0):
        e = [0]
        gsl_frexp(m, (e, 0))
        w.f0.hi = gsl_ldexp(w.f0.hi, -e[0])
        w.f0.lo = gsl_ldexp(w.f0.lo, -e[0])
        w.f1.hi = gsl_ldexp(w.f1.hi, -e[0])
        w.f1.lo = gsl_ldexp(w.f1.lo, -e[0])
        w.g0 = gsl_ldexp(w.g0, -e[0])
        w.g1 = gsl_ldexp(w.g1, -e[0])
        w.h0 = gsl_ldexp(w.h0, -e[0])
        w.h1 = gsl_ldexp(w.h1, -e[0])
        w.e2 += e[0]

def hyp1f1_shift(a, b, lo):
    t = gsl_dd_two_sum(a, b)
    return gsl_dd_two_sum(t.hi, t.lo + lo)

def hyp1f1_prod(a, b):
    t = gsl_dd_two_prod(a.hi, b.hi)
    return gsl_dd_two_sum(t.hi, t.lo + (a.hi * b.lo + a.lo * b.hi))

def hyp1f1_rec_result(w, rel0, n, r):
    f = w.f0.hi + w.f0.lo
    amp = abs(f) if abs(f) > (abs(w.g0) if abs(w.g0) > abs(w.h0) else abs(w.h0)) else abs(w.g0) if abs(w.g0) > abs(w.h0) else abs(w.h0)
    if not gsl_finite(f) or not gsl_finite(amp):
        return 16
    r.v = f
    r.e2 = w.e2
    r.l = w.l
    r.lx = w.lx
    r.e = (rel0 + w.rerr + 4.440892098500626e-16) * amp
    r.amp = _fdiv(amp, abs(f)) if f != 0.0 else _inf
    return 0

def hyp1f1_run_b_down(a, alo, b, blo, x, m, m0, m1, r):
    rel0 = hyp1f1_relerr(m0) + hyp1f1_relerr(m1) + 2.220446049250313e-16 * abs(m1.l - m0.l + (m1.lx - m0.lx) * x)
    xm1 = gsl_dd_two_sum(x, -1.0)
    mx = gsl_dd()
    w = hyp1f1_rec()
    mx.hi = -x
    mx.lo = 0.0
    hyp1f1_rec_init(w, m1, m0, x)
    j = m
    while j > 0.0:
        cd = hyp1f1_shift(b, j, blo)
        omcx = hyp1f1_shift(cd.hi, xm1.hi, cd.lo + xm1.lo)
        cma = hyp1f1_shift(cd.hi, -a, cd.lo - alo)
        cm1 = hyp1f1_shift(cd.hi, -1.0, cd.lo)
        hyp1f1_rec_step(w, hyp1f1_prod(cd, omcx), hyp1f1_prod(cma, mx), hyp1f1_prod(cd, cm1))
        j -= 1.0
    return hyp1f1_rec_result(w, rel0, m, r)

def hyp1f1_rec_a_direct(a, alo, b, blo, x, r):
    n = 1.0 - a if hyp1f1_isnpint(a) and alo < 0.0 else _ceil(-a)
    a0 = a + n
    m0 = hyp1f1_scaled()
    m1 = hyp1f1_scaled()
    w = hyp1f1_rec()
    bmx = gsl_dd()
    if n > 1000000.0:
        return 11
    if a0 == 0.0 and alo == 0.0:
        hyp1f1_set_unit(m0)
        stat = 0
    else:
        stat = hyp1f1_pos(a0, alo, b, blo, x, m0)
    stat += hyp1f1_pos(a0 + 1.0, alo, b, blo, x, m1)
    if stat != 0:
        return 1
    rel0 = hyp1f1_relerr(m0) + hyp1f1_relerr(m1) + 2.220446049250313e-16 * abs(m1.l - m0.l + (m1.lx - m0.lx) * x)
    bmx = hyp1f1_shift(b, -x, blo)
    hyp1f1_rec_init(w, m1, m0, x)
    k = 0.0
    while k < n:
        cd = hyp1f1_shift(a0, -k, alo)
        p = hyp1f1_shift(-2.0 * cd.hi, bmx.hi, bmx.lo - 2.0 * cd.lo)
        d = hyp1f1_shift(b, -cd.hi, blo - cd.lo)
        hyp1f1_rec_step(w, p, cd, d)
        k += 1.0
    return hyp1f1_rec_result(w, rel0, n, r)

def hyp1f1_rec_a_poly(a, b, x, r):
    m0 = hyp1f1_scaled()
    m1 = hyp1f1_scaled()
    w = hyp1f1_rec()
    bmx = gsl_dd_two_sum(b, -x)
    mm1 = gsl_dd()
    hyp1f1_set_unit(m1)
    hyp1f1_set_unit(m0)
    mm1 = gsl_dd_sub(gsl_dd_two_sum(1.0, 0.0), gsl_dd_div_d(gsl_dd_two_sum(x, 0.0), b))
    m0.v = mm1.hi
    m0.e = 0.0
    hyp1f1_rec_init(w, m1, m0, x)
    w.f0._set(mm1)
    k = -1.0
    while k > a:
        cd = gsl_dd_two_sum(k, 0.0)
        p = hyp1f1_shift(-2.0 * k, bmx.hi, bmx.lo)
        d = gsl_dd_two_sum(b - k, 0.0)
        hyp1f1_rec_step(w, p, cd, d)
        k -= 1.0
    return hyp1f1_rec_result(w, 1e-30, -a, r)

def hyp1f1_rec_a(a, alo, b, blo, x, r):
    if x < b:
        return hyp1f1_rec_a_direct(a, alo, b, blo, x, r)
    else:
        m = _ceil(x - b) + 1.0
        bp = hyp1f1_shift(b, m, blo)
        bp1 = hyp1f1_shift(bp.hi, 1.0, bp.lo)
        m0 = hyp1f1_scaled()
        m1 = hyp1f1_scaled()
        if m > 1000000.0:
            return 11
        stat = hyp1f1_rec_a_direct(a, alo, bp.hi, bp.lo, x, m0)
        stat += hyp1f1_rec_a_direct(a, alo, bp1.hi, bp1.lo, x, m1)
        if stat != 0:
            return 1
        return hyp1f1_run_b_down(a, alo, b, blo, x, m, m0, m1, r)

def hyp1f1_rec_b(a, alo, b, blo, x, r):
    n = _ceil(-b) + 1.0
    bn = hyp1f1_shift(b, n, blo)
    bn1 = hyp1f1_shift(bn.hi, 1.0, bn.lo)
    m0 = hyp1f1_scaled()
    m1 = hyp1f1_scaled()
    if n > 1000000.0:
        return 11
    stat = hyp1f1_pos(a, alo, bn.hi, bn.lo, x, m0)
    stat += hyp1f1_pos(a, alo, bn1.hi, bn1.lo, x, m1)
    if stat != 0:
        return 1
    return hyp1f1_run_b_down(a, alo, b, blo, x, n, m0, m1, r)

def hyp1f1_series_best(a, alo, b, blo, x, r):
    stat = hyp1f1_series(a, alo, b, blo, x, r)
    if (stat == 0 and r.amp > 100.0) and r.amp < 1000000000000000.0:
        t = hyp1f1_scaled()
        ad = gsl_dd()
        bd = gsl_dd()
        xd = gsl_dd()
        ad.hi = a
        ad.lo = alo
        bd.hi = b
        bd.lo = blo
        xd.hi = x
        xd.lo = 0.0
        if hyp1f1_series_dd(ad, bd, xd, t) == 0 and hyp1f1_relerr(t) < hyp1f1_relerr(r):
            r._set(t)
    return stat

def hyp1f1_pos(a, alo, b, blo, x, r):
    best = hyp1f1_scaled()
    t = hyp1f1_scaled()
    have = [0]
    if x == 0.0 or (a == 0.0 and alo == 0.0):
        hyp1f1_set_unit(r)
        return 0
    hyp1f1_set_unit(best)
    best.v = 0.0
    best.e = _inf
    best.amp = _inf
    stat = hyp1f1_series(a, alo, b, blo, x, t)
    hyp1f1_keep_better(best, (have, 0), stat, t)
    if (have[0] and hyp1f1_relerr(best) <= 1.4210854715202004e-14) and x < 30.0:
        r._set(best)
        return 0
    if x >= 10.0:
        stat = hyp1f1_asymp(a, alo, b, blo, x, t)
        hyp1f1_keep_better(best, (have, 0), stat, t)
    if have[0] and hyp1f1_relerr(best) <= 1.4210854715202004e-14:
        r._set(best)
        return 0
    if b > 0.0 and a + alo < 0.0:
        stat = hyp1f1_rec_a(a, alo, b, blo, x, t)
        hyp1f1_keep_better(best, (have, 0), stat, t)
    elif b < 0.0:
        stat = hyp1f1_rec_b(a, alo, b, blo, x, t)
        hyp1f1_keep_better(best, (have, 0), stat, t)
    if not have[0] or hyp1f1_relerr(best) > 1.4210854715202004e-14:
        stat = hyp1f1_series_best(a, alo, b, blo, x, t)
        hyp1f1_keep_better(best, (have, 0), stat, t)
    r._set(best)
    return 0 if have[0] else 11

def hyp1f1_eval(a, alo, b, x, r):
    best = hyp1f1_scaled()
    t = hyp1f1_scaled()
    have = [0]
    hyp1f1_set_unit(best)
    best.v = 0.0
    best.e = _inf
    best.amp = _inf
    if hyp1f1_isnpint(b):
        stat = hyp1f1_series_best(a, 0.0, b, 0.0, x, t)
        hyp1f1_keep_better(best, (have, 0), stat, t)
        if (not have[0] or hyp1f1_relerr(best) > 1.4210854715202004e-14) and a <= -2.0:
            stat = hyp1f1_rec_a_poly(a, b, x, t)
            hyp1f1_keep_better(best, (have, 0), stat, t)
        r._set(best)
        return 0 if have[0] else 17
    if x >= 0.0:
        return hyp1f1_pos(a, alo, b, 0.0, x, r)
    stat = hyp1f1_series(a, alo, b, 0.0, x, t)
    hyp1f1_keep_better(best, (have, 0), stat, t)
    if have[0] and hyp1f1_relerr(best) <= 1.4210854715202004e-14:
        r._set(best)
        return 0
    ba = gsl_dd_two_sum(b, -a)
    ba = gsl_dd_two_sum(ba.hi, ba.lo - alo)
    stat = hyp1f1_pos(ba.hi, ba.lo, b, 0.0, -x, t)
    if stat == 0:
        t.lx = 1.0 - t.lx
    hyp1f1_keep_better(best, (have, 0), stat, t)
    if not have[0] or hyp1f1_relerr(best) > 1.4210854715202004e-14:
        stat = hyp1f1_series_best(a, alo, b, 0.0, x, t)
        hyp1f1_keep_better(best, (have, 0), stat, t)
    r._set(best)
    return 0 if have[0] else 11

def hyp1f1_result(stat, r, x, result):
    if stat != 0:
        result.val = _nan
        result.err = _nan
        gsl_error('error', stat)
        return stat
    if r.v == 0.0 and gsl_finite(r.e):
        e = gsl_ldexp(r.e, _int(r.e2 if r.e2 < 1000.0 else 1000.0))
        L = r.l + (r.lx * x if r.lx != 0.0 else 0.0)
        result.val = 0.0
        result.err = e * _exp(L) if L < 709.782712893384 else _inf
        return 0
    if not r.e < abs(r.v):
        result.val = _nan
        result.err = _nan
        gsl_error('error', 17)
        return 17
    L = r.l + (r.lx * x if r.lx != 0.0 else 0.0)
    dL = 2.220446049250313e-16 * (abs(r.l) + (abs(L) if r.l != 0.0 and r.lx != 0.0 else 0.0))
    v = gsl_ldexp(r.v, _int(r.e2))
    e = gsl_ldexp(r.e, _int(r.e2))
    if r.e2 != 0.0 and (not gsl_finite(v) or abs(v) < 2.2250738585072014e-308):
        v = r.v
        e = r.e
        L += r.e2 * 0.6931471805599453
        dL += 2.220446049250313e-16 * abs(r.e2 * 0.6931471805599453)
    if L == 0.0:
        result.val = v
        result.err = e + 2.220446049250313e-16 * abs(v)
        stat_e = 0 if gsl_finite(v) else 16
        if stat_e != 0:
            result.val = _inf
            result.err = _inf
            gsl_error('overflow', 16)
            return 16
    else:
        stat_e = gsl_sf_exp_mult_err_e(L, dL, v, e, result)
    if (stat_e == 0 and result.err > 0.0) and (not result.err < abs(result.val)):
        gsl_error('error', 17)
        return 17
    return stat_e

def hyp1f1_special(a, b, x, r, stat):
    hyp1f1_set_unit(r)
    if ((gsl_isnan(a) or gsl_isnan(b)) or not gsl_finite(a)) or not gsl_finite(b):
        stat[0][stat[1]] = 1
        return 1
    if hyp1f1_isnpint(b) and (not (hyp1f1_isnpint(a) and a >= b)):
        stat[0][stat[1]] = 1
        return 1
    if a == 0.0:
        stat[0][stat[1]] = 0
        return 1
    if gsl_isnan(x) or not gsl_finite(x):
        stat[0][stat[1]] = 1
        return 1
    if x == 0.0:
        stat[0][stat[1]] = 0
        return 1
    if a == b and (not hyp1f1_isnpint(a)):
        r.lx = 1.0
        stat[0][stat[1]] = 0
        return 1
    return 0

def gsl_sf_hyperg_1F1_e(a, b, x, result):
    r = hyp1f1_scaled()
    stat = [0]
    if not hyp1f1_special(a, b, x, r, (stat, 0)):
        stat[0] = hyp1f1_eval(a, 0.0, b, x, r)
    if stat[0] == 1:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    return hyp1f1_result(stat[0], r, x, result)

def gsl_sf_hyperg_1F1_int_e(m, n, x, result):
    return gsl_sf_hyperg_1F1_e(float(m), float(n), x, result)

def gsl_sf_hyperg_1F1_renorm_e(a, b, x, result):
    r = hyp1f1_scaled()
    stat = [0]
    if ((gsl_isnan(a) or gsl_isnan(b)) or not gsl_finite(a)) or not gsl_finite(b):
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    if hyp1f1_isnpint(b):
        n = -b
        p = 1.0
        ap = gsl_dd()
        if hyp1f1_isnpint(a) and a >= b:
            result.val = 0.0
            result.err = 0.0
            return 0
        if gsl_isnan(x) or not gsl_finite(x):
            result.val = _nan
            result.err = _nan
            gsl_error('domain error', 1)
            return 1
        if x == 0.0:
            result.val = 0.0
            result.err = 0.0
            return 0
        ap = gsl_dd_two_sum(a, n + 1.0)
        if ap.lo != 0.0:
            stat[0] = hyp1f1_eval(ap.hi, ap.lo, n + 2.0, x, r)
        elif not hyp1f1_special(ap.hi, n + 2.0, x, r, (stat, 0)):
            stat[0] = hyp1f1_eval(ap.hi, 0.0, n + 2.0, x, r)
        if stat[0] == 1:
            result.val = _nan
            result.err = _nan
            gsl_error('domain error', 1)
            return 1
        k = 0.0
        while k <= n:
            p *= _fdiv((a + k) * x, k + 1.0)
            if not abs(p) <= 1e+150 or (abs(p) < 1e-150 and p != 0.0):
                e = [0]
                gsl_frexp(p, (e, 0))
                p = gsl_ldexp(p, -e[0])
                r.e2 += e[0]
            k += 1.0
        r.v *= p
        r.e = r.e * abs(p) + 8.881784197001252e-16 * (n + 1.0) * abs(r.v)
        return hyp1f1_result(stat[0], r, x, result)
    else:
        lg = gsl_sf_result_struct()
        sg = [0.0]
        if not hyp1f1_special(a, b, x, r, (stat, 0)):
            stat[0] = hyp1f1_eval(a, 0.0, b, x, r)
        if stat[0] == 1:
            result.val = _nan
            result.err = _nan
            gsl_error('domain error', 1)
            return 1
        if gsl_sf_lngamma_sgn_e(b, lg, (sg, 0)) != 0:
            result.val = _nan
            result.err = _nan
            gsl_error('domain error', 1)
            return 1
        r.v *= sg[0]
        r.l -= lg.val
        r.e += abs(r.v) * (lg.err + 2.220446049250313e-16 * abs(lg.val))
        return hyp1f1_result(stat[0], r, x, result)

def gsl_sf_hyperg_1F1_int(m, n, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_hyperg_1F1_int_e(m, n, x, result)
    if status != 0:
        gsl_error('gsl_sf_hyperg_1F1_int_e (m, n, x, &result)', status)
        return result.val
    return result.val

def gsl_sf_hyperg_1F1(a, b, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_hyperg_1F1_e(a, b, x, result)
    if status != 0:
        gsl_error('gsl_sf_hyperg_1F1_e (a, b, x, &result)', status)
        return result.val
    return result.val

def gsl_sf_hyperg_1F1_renorm(a, b, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_hyperg_1F1_renorm_e(a, b, x, result)
    if status != 0:
        gsl_error('gsl_sf_hyperg_1F1_renorm_e (a, b, x, &result)', status)
        return result.val
    return result.val
from ...dd.dd import gsl_dd_add, gsl_dd_add_d, gsl_dd_div, gsl_dd_div_d, gsl_dd_mul, gsl_dd_mul_d, gsl_dd_sub, gsl_dd_two_prod, gsl_dd_two_sum
from ..._err import gsl_error
from ...sys.infnan import gsl_finite, gsl_isnan
from ...sys.ldfrexp import gsl_frexp, gsl_ldexp
from ...specfunc.exp_.exp_mult import gsl_sf_exp_mult_err_e
from ...specfunc.gamma_.lngamma import gsl_sf_lngamma_sgn_e
from ...specfunc.gamma_.psi import gsl_sf_psi_e
