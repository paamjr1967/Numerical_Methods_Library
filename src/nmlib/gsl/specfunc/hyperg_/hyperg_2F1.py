"""Translated from specfunc/hyperg/hyperg_2F1.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2004 Gerard Jungman
Copyright (C) 2009 Brian Gough
Copyright (C) 2026 Patrick Alken
GNU General Public License, version 3 or later.
"""
from ..._rt import _Field, _N, _Struct, _atan2, _cos, _cosh, _exp, _fdiv, _floor, _fmod, _imod, _inf, _int, _log, _nan, _sin, _sinh, _sqrt
from ..._types import gsl_dd, gsl_sf_result_struct

class hyp2f1_scaled(_Struct):
    __slots__ = ('v', 'e', 'l', 'amp')

    def __init__(self, v=0.0, e=0.0, l=0.0, amp=0.0):
        self.v = v
        self.e = e
        self.l = l
        self.amp = amp

    def copy(self):
        return hyp2f1_scaled(self.v, self.e, self.l, self.amp)

class hyp2f1_pair(_Struct):
    __slots__ = ('conj', 'x', 'y', 'xlo', 'ylo')

    def __init__(self, conj=0, x=0.0, y=0.0, xlo=0.0, ylo=0.0):
        self.conj = conj
        self.x = x
        self.y = y
        self.xlo = xlo
        self.ylo = ylo

    def copy(self):
        return hyp2f1_pair(self.conj, self.x, self.y, self.xlo, self.ylo)
hyp2f1_stirling_c = [0.08333333333333333, -0.002777777777777778, 0.0007936507936507937, -0.0005952380952380953, 0.0008417508417508417, -0.0019175269175269176, 0.00641025641025641, -0.029550653594771242, 0.17964437236883057]

def hyp2f1_isnpint(x):
    return 1 if x <= 0.0 and x == _floor(x) else 0

def hyp2f1_relerr(r):
    if r.v == 0.0:
        return 0.0 if r.e == 0.0 else _inf
    return _fdiv(r.e, abs(r.v))

def hyp2f1_scale(r, p, pe, lp):
    r.e = abs(p) * r.e + pe * abs(p * r.v)
    r.v *= p
    r.l += lp

def hyp2f1_gamma_ratio(num, nn, den, nd, m, l, rel):
    num_b, num_o = num or _N
    den_b, den_o = den or _N
    direct = 1
    for i in range(nn):
        if abs(num_b[num_o + i]) > 160.0:
            direct = 0
    for i in range(nd):
        if hyp2f1_isnpint(den_b[den_o + i]):
            m[0][m[1]] = 0.0
            l[0][l[1]] = 0.0
            rel[0][rel[1]] = 0.0
            return 0
        if abs(den_b[den_o + i]) > 160.0:
            direct = 0
    if direct:
        v = 1.0
        re = 0.0
        g = gsl_sf_result_struct()
        for i in range(nn):
            stat = gsl_sf_gamma_e(num_b[num_o + i], g)
            if stat != 0:
                return stat
            v *= g.val
            re += _fdiv(g.err, abs(g.val)) if _fdiv(g.err, abs(g.val)) < 1.7763568394002505e-15 else 1.7763568394002505e-15
        for i in range(nd):
            gsl_sf_gammainv_e(den_b[den_o + i], g)
            v *= g.val
            re += (_fdiv(g.err, abs(g.val)) if _fdiv(g.err, abs(g.val)) < 1.7763568394002505e-15 else 1.7763568394002505e-15) if g.val != 0.0 else 0.0
        if ((v != 0.0 and gsl_finite(v)) and abs(v) > 1e-280) and abs(v) < 1e+280:
            m[0][m[1]] = v
            l[0][l[1]] = 0.0
            rel[0][rel[1]] = re + (nn + nd) * 2.220446049250313e-16
            return 0
    sgn = 1.0
    L = 0.0
    Le = 0.0
    s = [0.0]
    g = gsl_sf_result_struct()
    for i in range(nn):
        stat = gsl_sf_lngamma_sgn_e(num_b[num_o + i], g, (s, 0))
        if stat != 0:
            return stat
        L += g.val
        Le += g.err
        sgn *= s[0]
    for i in range(nd):
        gsl_sf_lngamma_sgn_e(den_b[den_o + i], g, (s, 0))
        L -= g.val
        Le += g.err
        sgn *= s[0]
    m[0][m[1]] = sgn
    l[0][l[1]] = L
    rel[0][rel[1]] = Le + 4.440892098500626e-16 * abs(L)
    return 0

def hyp2f1_pair_prod(p, t):
    if p.conj:
        return (p.x + t + p.xlo) * (p.x + t + p.xlo) + p.y * p.y
    return (p.x + t + p.xlo) * (p.y + t + p.ylo)

def hyp2f1_pair_sum(p, t):
    if p.conj:
        return 2.0 * (p.x + t + p.xlo)
    return p.x + t + p.xlo + (p.y + t + p.ylo)

def hyp2f1_pair_minre(p):
    return p.x if p.conj else p.x if p.x < p.y else p.y

def hyp2f1_pair_euler(p, c):
    q = hyp2f1_pair()
    cx = gsl_dd_two_sum(c, -p.x)
    q.conj = p.conj
    q.x = cx.hi
    q.xlo = cx.lo - p.xlo
    if p.conj:
        q.y = -p.y
        q.ylo = 0.0
    else:
        cy = gsl_dd_two_sum(c, -p.y)
        q.y = cy.hi
        q.ylo = cy.lo - p.ylo
    return q

def hyp2f1_psi_approx(x):
    r = 0.0
    if x < 0.5:
        sx = gsl_sf_result_struct()
        cx = gsl_sf_result_struct()
        gsl_sf_sin_pi_e(x, sx)
        gsl_sf_cos_pi_e(x, cx)
        r = -3.141592653589793 * cx.val / sx.val if sx.val else _fdiv(-3.141592653589793 * cx.val, sx.val)
        x = 1.0 - x
    while x < 6.0:
        r -= 1.0 / x if x else _fdiv(1.0, x)
        x += 1.0
    x2 = _fdiv(1.0, x * x)
    return r + _log(x) - (0.5 / x if x else _fdiv(0.5, x)) - x2 * (0.08333333333333333 - x2 * (0.008333333333333333 - x2 / 252.0))

def hyp2f1_gamma_arg_corr(x, dx, sign):
    if dx == 0.0 or hyp2f1_isnpint(x):
        return 1.0
    return 1.0 + sign * hyp2f1_psi_approx(x) * dx

def hyp2f1_series_pair(ab, c, z, dpab, dpc, dzr, r):
    kcross = (-hyp2f1_pair_minre(ab) if -hyp2f1_pair_minre(ab) > (-c if -c > 0.0 else 0.0) else -c if -c > 0.0 else 0.0) + 2.0
    terminating = 1 if not ab.conj and (hyp2f1_isnpint(ab.x) and ab.xlo == 0.0 or (hyp2f1_isnpint(ab.y) and ab.ylo == 0.0)) else 0
    t = 1.0
    s = 1.0
    sabs = 1.0
    track = 1 if dpab > 0.0 or dpc > 0.0 else 0
    sens = 0.0
    serr = 0.0
    skabs = 0.0
    r.l = 0.0
    k = 0.0
    while k < 200000.0:
        num = hyp2f1_pair_prod(ab, k)
        if num == 0.0:
            r.v = s
            r.e = 2.220446049250313e-16 * (2.0 * sabs + (8.0 * _sqrt(sabs * (skabs + 1.0)) if 8.0 * _sqrt(sabs * (skabs + 1.0)) > skabs + 1.0 else skabs + 1.0)) + serr + dzr * skabs
            r.amp = _fdiv(sabs, abs(s))
            return 0
        ratio = _fdiv(num, (c + k) * (k + 1.0)) * z
        t *= ratio
        if track:
            if dpab > 0.0:
                dnum = 2.0 * abs(ab.x + k + ab.xlo) if ab.conj else abs(ab.x + k + ab.xlo) + abs(ab.y + k + ab.ylo)
                sens += _fdiv(dpab * dnum, abs(num))
            if dpc > 0.0:
                sens += _fdiv(dpc, abs(c + k))
            serr += abs(t) * sens
        s += t
        sabs += abs(t)
        skabs += abs(t) * (k + 1.0)
        if not (abs(t) > 5.551115123125783e-17 * abs(s) and abs(t) <= 1.7976931348623157e+308):
            rr = abs(ratio) if abs(ratio) > abs(z) else abs(z)
            if not abs(t) <= 1.7976931348623157e+308:
                r.v = _inf
                r.e = _inf
                r.amp = _inf
                return 16
            if t == 0.0:
                r.v = s
                r.e = 2.220446049250313e-16 * (2.0 * sabs + (8.0 * _sqrt(sabs * (skabs + 1.0)) if 8.0 * _sqrt(sabs * (skabs + 1.0)) > skabs + 1.0 else skabs + 1.0)) + serr + dzr * skabs
                r.amp = _fdiv(sabs, abs(s))
                return 0
            if (not terminating and rr < 0.999) and k > kcross:
                r.v = s
                r.e = 2.220446049250313e-16 * (2.0 * sabs + (8.0 * _sqrt(sabs * (skabs + 1.0)) if 8.0 * _sqrt(sabs * (skabs + 1.0)) > skabs + 1.0 else skabs + 1.0)) + serr + dzr * skabs + _fdiv(abs(t) * (1.0 + sens + (k + 1.0) * dzr) * rr, 1.0 - rr)
                r.amp = _fdiv(sabs, abs(s))
                return 0
        k += 1.0
    r.v = s
    r.e = 2.220446049250313e-16 * sabs + serr + dzr * skabs + abs(t)
    r.amp = _fdiv(sabs, abs(s))
    return 11

def hyp2f1_series(a, b, c, z, dpab, dpc, dzr, r):
    ab = hyp2f1_pair()
    ab.conj = 0
    ab.x = a
    ab.y = b
    ab.xlo = 0.0
    ab.ylo = 0.0
    return hyp2f1_series_pair(ab, c, z, dpab, dpc, dzr, r)

def hyp2f1_series_dd(a, b, c, z, r):
    kcross = ((-a.hi if -a.hi > -b.hi else -b.hi) if (-a.hi if -a.hi > -b.hi else -b.hi) > (-c.hi if -c.hi > 0.0 else 0.0) else -c.hi if -c.hi > 0.0 else 0.0) + 2.0
    az = abs(z.hi)
    t = gsl_dd()
    s = gsl_dd()
    sabs = 1.0
    tail = 0.0
    t.hi = 1.0
    t.lo = 0.0
    s = t.copy()
    r.l = 0.0
    k = 0.0
    while k < 200000.0:
        num = gsl_dd_mul(gsl_dd_add_d(a, k), gsl_dd_add_d(b, k))
        den = gsl_dd()
        ratio = gsl_dd()
        if num.hi == 0.0:
            break
        den = gsl_dd_mul_d(gsl_dd_add_d(c, k), k + 1.0)
        ratio = gsl_dd_mul(gsl_dd_div(num, den), z)
        t = gsl_dd_mul(t, ratio)
        s = gsl_dd_add(s, t)
        sabs += abs(t.hi)
        if not gsl_finite(t.hi):
            return 16
        if t.hi == 0.0:
            break
        if ((az < 1.0 and abs(t.hi) < 1e-20 * abs(s.hi)) and k > kcross) and (abs(ratio.hi) if abs(ratio.hi) > az else az) < 0.999:
            rr = abs(ratio.hi) if abs(ratio.hi) > az else az
            tail = _fdiv(abs(t.hi) * rr, 1.0 - rr)
            break
        k += 1.0
    if k >= 200000.0:
        return 11
    r.v = s.hi + s.lo
    r.e = 1e-31 * (2.0 + 6.0 * _sqrt(k + 1.0)) * sabs + tail + 1.1102230246251565e-16 * abs(r.v)
    r.amp = 1.0
    return 0

def hyp2f1_series_conj_dd(x, y, c, z, r):
    kcross = (-x.hi if -x.hi > (-c.hi if -c.hi > 0.0 else 0.0) else -c.hi if -c.hi > 0.0 else 0.0) + 2.0
    az = abs(z)
    t = gsl_dd()
    s = gsl_dd()
    y2 = gsl_dd()
    sabs = 1.0
    tail = 0.0
    t.hi = 1.0
    t.lo = 0.0
    s = t.copy()
    y2 = gsl_dd_two_prod(y, y)
    r.l = 0.0
    k = 0.0
    while k < 200000.0:
        xk = gsl_dd_add_d(x, k)
        num = gsl_dd_add(gsl_dd_mul(xk, xk), y2)
        den = gsl_dd_mul_d(gsl_dd_add_d(c, k), k + 1.0)
        ratio = gsl_dd_mul_d(gsl_dd_div(num, den), z)
        t = gsl_dd_mul(t, ratio)
        s = gsl_dd_add(s, t)
        sabs += abs(t.hi)
        if not gsl_finite(t.hi):
            return 16
        if ((az < 1.0 and abs(t.hi) < 1e-20 * abs(s.hi)) and k > kcross) and (abs(ratio.hi) if abs(ratio.hi) > az else az) < 0.999:
            rr = abs(ratio.hi) if abs(ratio.hi) > az else az
            tail = _fdiv(abs(t.hi) * rr, 1.0 - rr)
            break
        k += 1.0
    if k >= 200000.0:
        return 11
    r.v = s.hi + s.lo
    r.e = 1e-31 * (2.0 + 6.0 * _sqrt(k + 1.0)) * sabs + tail + 1.1102230246251565e-16 * abs(r.v)
    r.amp = 1.0
    return 0

def hyp2f1_dd(x):
    r = gsl_dd()
    r.hi = x
    r.lo = 0.0
    return r

def hyp2f1_dlngamma_pos(x, e, err):
    s = 0.0
    se = 0.0
    pm1 = 0.0
    if x < 12.0:
        while x < 12.0:
            t = e / x if x else _fdiv(e, x)
            pm1 = pm1 * (1.0 + t) + t
            x += 1.0
        t = gsl_sf_log1p(pm1)
        s -= t
        se += abs(t) * 13.0
    y = x
    q = e / y if y else _fdiv(e, y)
    lq = gsl_sf_log1p(q)
    t = (y - 0.5) * lq + e * (_log(y + e) - 1.0)
    s += t
    se += abs((y - 0.5) * lq) + abs(e * _log(y + e)) + abs(e)
    w = _fdiv(-e, y + e)
    w2 = w * (2.0 + w)
    yk = 1.0 / y if y else _fdiv(1.0, y)
    for k in range(1, 9 + 1):
        t = hyp2f1_stirling_c[k - 1] * yk * w
        s += t
        se += abs(t) * k
        if abs(t) < 2.2204460492503132e-17 * abs(s):
            break
        w += w2 * (1.0 + w)
        yk = _fdiv(yk, y * y)
    err[0][err[1]] = 8.881784197001252e-16 * se
    return s

def hyp2f1_sin_pi_dd(hi, lo):
    s = gsl_sf_result_struct()
    c = gsl_sf_result_struct()
    gsl_sf_sin_pi_e(hi, s)
    if lo == 0.0:
        return s.val
    gsl_sf_cos_pi_e(hi, c)
    return s.val + 3.141592653589793 * lo * c.val

def hyp2f1_dlngamma_dd(xhi, xlo, e, yhi, ylo, sgn, err):
    sgn[0][sgn[1]] = 1.0
    if e == 0.0:
        err[0][err[1]] = 0.0
        return 0.0
    elif xhi >= 0.5 and yhi >= 0.5:
        return hyp2f1_dlngamma_pos(xhi, e, err)
    elif xhi < 0.5 and yhi < 0.5:
        cx = gsl_sf_result_struct()
        se2 = gsl_sf_result_struct()
        de = [0.0]
        sx = hyp2f1_sin_pi_dd(xhi, xlo)
        gsl_sf_cos_pi_e(xhi, cx)
        gsl_sf_sin_pi_e(0.5 * e, se2)
        cot = cx.val / sx if sx else _fdiv(cx.val, sx)
        q = -2.0 * se2.val * se2.val + 2.0 * se2.val * _sqrt(1.0 - se2.val * se2.val) * cot
        d = hyp2f1_dlngamma_pos(1.0 - xhi, -e, (de, 0))
        err[0][err[1]] = de[0] + 2.220446049250313e-16 * (4.0 * abs(q) + 4.0 * abs(se2.val * cot))
        if abs(1.0 + q) < 0.5:
            ratio = hyp2f1_sin_pi_dd(yhi, ylo) / sx if sx else _fdiv(hyp2f1_sin_pi_dd(yhi, ylo), sx)
            err[0][err[1]] = de[0] + 8.881784197001252e-16
            if ratio < 0.0:
                sgn[0][sgn[1]] = -1.0
            return -_log(abs(ratio)) - d
        if q > -1.0:
            return -gsl_sf_log1p(q) - d
        sgn[0][sgn[1]] = -1.0
        return -_log(abs(1.0 + q)) - d
    else:
        de = [0.0]
        d = hyp2f1_dlngamma_pos(xhi + 1.0, e, (de, 0))
        if yhi < 0.25 * xhi or xhi < 0.25 * yhi:
            t = _log(yhi / xhi if xhi else _fdiv(yhi, xhi)) + (ylo / yhi if yhi else _fdiv(ylo, yhi)) - (xlo / xhi if xhi else _fdiv(xlo, xhi))
        else:
            t = gsl_sf_log1p(e / xhi if xhi else _fdiv(e, xhi))
        err[0][err[1]] = de[0] + 4.440892098500626e-16 * abs(t)
        return d - t

def hyp2f1_dlngamma(x, e, sgn, err):
    y = gsl_dd_two_sum(x, e)
    return hyp2f1_dlngamma_dd(x, 0.0, e, y.hi, y.lo, sgn, err)

def hyp2f1_dlngamma_cre_pos(x, y, e, err):
    s = 0.0
    se = 0.0
    while x * x + y * y < 144.0:
        den = x * x + y * y
        wr = x / den if den else _fdiv(x, den)
        w2 = 1.0 / den if den else _fdiv(1.0, den)
        t = 0.5 * gsl_sf_log1p(2.0 * e * wr + e * e * w2)
        s -= t
        se += abs(t)
        x += 1.0
    den = x * x + y * y
    qr = e * x / den if den else _fdiv(e * x, den)
    qi = -e * y / den if den else _fdiv(-e * y, den)
    l1r = 0.5 * gsl_sf_log1p(2.0 * qr + qr * qr + qi * qi)
    l1i = _atan2(qi, 1.0 + qr)
    lzr = 0.5 * _log((x + e) * (x + e) + y * y)
    zir = x / den if den else _fdiv(x, den)
    zii = -y / den if den else _fdiv(-y, den)
    t = (x - 0.5) * l1r - y * l1i + e * (lzr - 1.0)
    s += t
    se += abs((x - 0.5) * l1r) + abs(y * l1i) + abs(e * lzr) + abs(e)
    z2r = zir * zir - zii * zii
    z2i = 2.0 * zir * zii
    pr = zir
    pi = zii
    for k in range(1, 9 + 1):
        wr = (1.0 - 2.0 * k) * l1r
        wi = (1.0 - 2.0 * k) * l1i
        sh = _sin(0.5 * wi)
        emr = gsl_sf_expm1(wr) * _cos(wi) - 2.0 * sh * sh
        emi = _exp(wr) * _sin(wi)
        t = hyp2f1_stirling_c[k - 1] * (pr * emr - pi * emi)
        s += t
        se += abs(t)
        tr = pr * z2r - pi * z2i
        pi = pr * z2i + pi * z2r
        pr = tr
    err[0][err[1]] = 8.881784197001252e-16 * se
    return s

def hyp2f1_dlngamma_cre(x, y, e, err):
    if e == 0.0:
        err[0][err[1]] = 0.0
        return 0.0
    elif x >= 0.5 and x + e >= 0.5:
        return hyp2f1_dlngamma_cre_pos(x, y, e, err)
    else:
        s2x = gsl_sf_result_struct()
        c2x = gsl_sf_result_struct()
        se2 = gsl_sf_result_struct()
        de = [0.0]
        gsl_sf_sin_pi_e(2.0 * x, s2x)
        gsl_sf_cos_pi_e(2.0 * x, c2x)
        gsl_sf_sin_pi_e(0.5 * e, se2)
        den = _cosh(6.283185307179586 * y) - c2x.val
        cr = s2x.val / den if den else _fdiv(s2x.val, den)
        ci = -_sinh(6.283185307179586 * y) / den if den else _fdiv(-_sinh(6.283185307179586 * y), den)
        sinpe = 2.0 * se2.val * _sqrt(1.0 - se2.val * se2.val)
        qr = -2.0 * se2.val * se2.val + sinpe * cr
        qi = sinpe * ci
        d = hyp2f1_dlngamma_cre_pos(1.0 - x, -y, -e, (de, 0))
        err[0][err[1]] = de[0] + 8.881784197001252e-16 * (abs(qr) + abs(qi) + abs(sinpe * cr))
        return -0.5 * gsl_sf_log1p(2.0 * qr + qr * qr + qi * qi) - d

def hyp2f1_conn_pair(ab, c, u, r):
    lnu = _log(u)
    K = [0.0]
    Kl = [0.0]
    Krel = [0.0]
    S1 = 0.0
    S1abs = 0.0
    Cm = 1.0
    Yrel = 0.0
    if ab.conj:
        s1 = gsl_dd_two_sum(c, -2.0 * ab.x)
        dhi = s1.hi
        dlo = s1.lo - 2.0 * ab.xlo
    else:
        s1 = gsl_dd_two_sum(c, -ab.x)
        s2 = gsl_dd_two_sum(s1.hi, -ab.y)
        dhi = s2.hi
        dlo = s1.lo + s2.lo - ab.xlo - ab.ylo
    d = dhi + dlo
    if d < -0.5:
        eu = hyp2f1_pair_euler(ab, c)
        stat = hyp2f1_conn_pair(eu, c, u, r)
        r.l += d * lnu
        r.e += abs(r.v) * 2.220446049250313e-16 * abs(d * lnu)
        return stat
    if d > 400.0:
        return 1
    m_d = _floor(d + 0.5)
    m = _int(m_d)
    e = dhi - m_d + dlo
    if ab.conj:
        num = [0.0] * 2
        lr = gsl_sf_result_struct()
        arg = gsl_sf_result_struct()
        num[0] = c
        num[1] = d
        stat = hyp2f1_gamma_ratio((num, 0), 2 if m >= 1 else 1, (num, 0), 0, (K, 0), (Kl, 0), (Krel, 0))
        if stat != 0:
            return stat
        stat = gsl_sf_lngamma_complex_e(c - ab.x, -ab.y, lr, arg)
        if stat != 0:
            return stat
        Kl[0] -= 2.0 * lr.val
        Krel[0] += 2.0 * lr.err + 1.7763568394002505e-15 * (1.0 + abs(lr.val))
        cx = gsl_dd_two_sum(c, -ab.x)
        cxlo = cx.lo - ab.xlo
        if cxlo != 0.0:
            pr = gsl_sf_result_struct()
            pi = gsl_sf_result_struct()
            gsl_sf_complex_psi_e(cx.hi, -ab.y, pr, pi)
            K[0] *= 1.0 - 2.0 * pr.val * cxlo
    else:
        num = [0.0] * 2
        den = [0.0] * 2
        ca = gsl_dd_two_sum(c, -ab.x)
        cb = gsl_dd_two_sum(c, -ab.y)
        num[0] = c
        num[1] = d
        den[0] = ca.hi
        den[1] = cb.hi
        stat = hyp2f1_gamma_ratio((num, 0), 2 if m >= 1 else 1, (den, 0), 2, (K, 0), (Kl, 0), (Krel, 0))
        if stat != 0:
            return stat
        K[0] *= hyp2f1_gamma_arg_corr(ca.hi, ca.lo - ab.xlo, -1.0) * hyp2f1_gamma_arg_corr(cb.hi, cb.lo - ab.ylo, -1.0)
    if m >= 1:
        K[0] *= hyp2f1_gamma_arg_corr(d, dhi - d + dlo, 1.0)
    if m >= 1:
        t = 1.0
        g = gsl_sf_result_struct()
        S1 = 1.0
        S1abs = 1.0
        for k in range(m - 1):
            t *= _fdiv(-hyp2f1_pair_prod(ab, float(k)) * u, (k + 1.0) * (m - 1.0 - k + e))
            S1 += t
            S1abs += abs(t) * (k + 2.0)
        gsl_sf_gamma_e(1.0 + e, g)
        Cm = t * (-hyp2f1_pair_prod(ab, m - 1.0) * u / m if m else _fdiv(-hyp2f1_pair_prod(ab, m - 1.0) * u, m)) / g.val if g.val else _fdiv(t * (-hyp2f1_pair_prod(ab, m - 1.0) * u / m if m else _fdiv(-hyp2f1_pair_prod(ab, m - 1.0) * u, m)), g.val)
    fe = 1.0 if e == 0.0 else _fdiv(3.141592653589793 * e, _sin(3.141592653589793 * e))
    if e == 0.0:
        p1 = gsl_sf_result_struct()
        if ab.conj:
            pr = gsl_sf_result_struct()
            pi = gsl_sf_result_struct()
            gsl_sf_complex_psi_e(ab.x + m + ab.xlo, ab.y, pr, pi)
            pab = 2.0 * pr.val
            pabe = 2.0 * pr.err
        else:
            pa = gsl_sf_result_struct()
            pb = gsl_sf_result_struct()
            xm = gsl_dd_two_sum(c, -ab.y)
            ym = gsl_dd_two_sum(c, -ab.x)
            xm.lo -= ab.ylo
            ym.lo -= ab.xlo
            gsl_sf_psi_e(xm.hi, pa)
            gsl_sf_psi_e(ym.hi, pb)
            if xm.lo != 0.0:
                p1x = gsl_sf_result_struct()
                gsl_sf_psi_1_e(xm.hi, p1x)
                pa.val += p1x.val * xm.lo
            if ym.lo != 0.0:
                p1y = gsl_sf_result_struct()
                gsl_sf_psi_1_e(ym.hi, p1y)
                pb.val += p1y.val * ym.lo
            pab = pa.val + pb.val
            pabe = pa.err + pb.err + 2.220446049250313e-16 * (abs(pa.val) + abs(pb.val))
        gsl_sf_psi_int_e(1 + m, p1)
        R = -0.5772156649015329 - lnu - pab + p1.val
        Rerr = pabe + p1.err + 4.440892098500626e-16 * (0.5772156649015329 + abs(lnu) + abs(pab) + abs(p1.val))
        Y = 1.0
    else:
        eab = [0.0]
        s1d = [0.0]
        e1 = [0.0]
        eh = [0.0]
        D1 = hyp2f1_dlngamma(1.0 + m, e, (s1d, 0), (e1, 0))
        if ab.conj:
            Dab = 2.0 * hyp2f1_dlngamma_cre(ab.x + m + ab.xlo, ab.y, e, (eab, 0))
            eab[0] *= 2.0
            sab = 1.0
        else:
            sa = [0.0]
            sb = [0.0]
            ea = [0.0]
            eb = [0.0]
            xm = gsl_dd_two_sum(ab.x, m_d)
            ym = gsl_dd_two_sum(ab.y, m_d)
            xe = gsl_dd_two_sum(c, -ab.y)
            ye = gsl_dd_two_sum(c, -ab.x)
            xm.lo += ab.xlo
            ym.lo += ab.ylo
            xe.lo -= ab.ylo
            ye.lo -= ab.xlo
            Dab = hyp2f1_dlngamma_dd(xm.hi, xm.lo, e, xe.hi, xe.lo, (sa, 0), (ea, 0)) + hyp2f1_dlngamma_dd(ym.hi, ym.lo, e, ye.hi, ye.lo, (sb, 0), (eb, 0))
            eab[0] = ea[0] + eb[0]
            sab = sa[0] * sb[0]
        Dh = -hyp2f1_dlngamma(1.0, -e, (s1d, 0), (eh, 0))
        Dg = e * lnu + Dab - D1
        Gg = _exp(Dg)
        mag = abs(Dh) + abs(e * lnu) + abs(Dab) + abs(D1)
        if sab > 0.0:
            R = Gg * gsl_sf_expm1(Dh - Dg) / e if e else _fdiv(Gg * gsl_sf_expm1(Dh - Dg), e)
            Y = Gg
        else:
            R = (_exp(Dh) + Gg) / e if e else _fdiv(_exp(Dh) + Gg, e)
            Y = -Gg
        Rerr = _fdiv((abs(Gg) + abs(_exp(Dh))) * (eab[0] + e1[0] + eh[0] + 4.440892098500626e-16 * mag), abs(e)) + 4.440892098500626e-16 * abs(R)
        Yrel = eab[0] + e1[0] + 4.440892098500626e-16 * mag
    sum = R
    sumabs = abs(R)
    sumerr = Rerr
    Re = Rerr
    jcross = (-(hyp2f1_pair_minre(ab) + m) if -(hyp2f1_pair_minre(ab) + m) > 0.0 else 0.0) + 2.0
    j = 0.0
    while j < 200000.0:
        AB = hyp2f1_pair_prod(ab, m + j)
        ApB = hyp2f1_pair_sum(ab, m + j)
        ABe = hyp2f1_pair_prod(ab, m + j + e)
        P = 1.0 + m + j
        Q = 1.0 + j
        rx = _fdiv(AB, (Q - e) * P) * u
        ry = _fdiv(ABe, (P + e) * Q) * u
        dN = AB * (P + Q) - ApB * P * Q + e * (ApB * P - P * Q) + e * e * P
        dNabs = abs(AB * (P + Q)) + abs(ApB * P * Q) + abs(e) * (abs(ApB * P) + P * Q) + e * e * P
        dsc = _fdiv(u, (Q - e) * P * (P + e) * Q)
        dr = dN * dsc
        t1 = rx * R
        t2 = dr * Y
        Re = abs(rx) * Re + 8.881784197001252e-16 * abs(t1) + (1.3322676295501878e-15 * dNabs + Yrel * abs(dN)) * abs(dsc * Y)
        Yrel += 8.881784197001252e-16
        R = t1 + t2
        Y *= ry
        sum += R
        sumabs += abs(R)
        sumerr += Re + 2.220446049250313e-16 * j * abs(R)
        if not gsl_finite(R):
            return 16
        if ((abs(R) < 5.551115123125783e-17 * abs(sum) and abs(rx) < 0.95) and abs(Y * dr) < 5.551115123125783e-17 * abs(sum)) and j > jcross:
            sumerr += _fdiv((abs(R) + abs(Y)) * abs(rx), 1.0 - abs(rx))
            break
        j += 1.0
    if j >= 200000.0:
        return 11
    T = Cm * fe * sum
    Terr = abs(Cm * fe) * (sumerr + 4.440892098500626e-16 * sumabs)
    v = S1 + T
    r.v = K[0] * v
    r.e = abs(K[0]) * (Terr + 4.440892098500626e-16 * (S1abs + abs(T))) + Krel[0] * abs(r.v)
    r.l = Kl[0]
    r.amp = _fdiv(S1abs + abs(Cm * fe) * sumabs, abs(v))
    return 0

def hyp2f1_conn(a, alo, b, blo, c, u, r):
    ab = hyp2f1_pair()
    ab.conj = 0
    ab.x = a
    ab.y = b
    ab.xlo = alo
    ab.ylo = blo
    return hyp2f1_conn_pair(ab, c, u, r)

def hyp2f1_poch_ratio(x, y, n, dx, rel):
    p = 1.0
    s = 0.0
    for k in range(n):
        p *= _fdiv(x + k, y + k)
        if dx > 0.0 and x + k != 0.0:
            s += _fdiv(dx, abs(x + k))
    rel[0][rel[1]] = 4.440892098500626e-16 * n + s
    return p

def hyp2f1_pole_before(cp, n):
    return 1 if hyp2f1_isnpint(cp) and -cp < n else 0

def hyp2f1_poly_candidate(k, n_d, b, c, z, dd, t):
    n = _int(n_d)
    a = -n_d
    rel = [0.0]
    if k == 0:
        return hyp2f1_series_dd(hyp2f1_dd(a), hyp2f1_dd(b), hyp2f1_dd(c), hyp2f1_dd(z), t) if dd else hyp2f1_series(a, b, c, z, 0.0, 0.0, 0.0, t)
    elif k == 1:
        omz = 1.0 - z
        lo = n_d * _log(abs(omz))
        if dd:
            w = gsl_dd_div(hyp2f1_dd(z), gsl_dd_two_sum(z, -1.0))
            stat = hyp2f1_series_dd(hyp2f1_dd(a), gsl_dd_two_sum(c, -b), hyp2f1_dd(c), w, t)
        else:
            stat = hyp2f1_series(a, c - b, c, _fdiv(z, z - 1.0), 2.220446049250313e-16 * (abs(b) if abs(b) > abs(c) else abs(c)), 0.0, 4.440892098500626e-16, t)
        t.l += lo
        if omz < 0.0 and _imod(n, 2):
            t.v = -t.v
        t.e += abs(t.v) * 2.220446049250313e-16 * abs(lo)
        return stat
    elif k == 2:
        if dd:
            cp = gsl_dd_add_d(gsl_dd_two_sum(b, -c), 1.0 - n_d)
            stat = hyp2f1_series_dd(hyp2f1_dd(a), hyp2f1_dd(b), cp, gsl_dd_two_sum(1.0, -z), t)
        else:
            stat = hyp2f1_series(a, b, b - c - n + 1.0, 1.0 - z, 0.0, 4.440892098500626e-16 * ((abs(b) if abs(b) > abs(c) else abs(c)) if (abs(b) if abs(b) > abs(c) else abs(c)) > n_d else n_d), _fdiv(2.220446049250313e-16 * abs(z), abs(1.0 - z)), t)
        p = hyp2f1_poch_ratio(c - b, c, n, 2.220446049250313e-16 * (abs(b) if abs(b) > abs(c) else abs(c)), (rel, 0))
        hyp2f1_scale(t, p, rel[0], 0.0)
        return stat
    else:
        lz = n_d * _log(abs(z))
        if dd:
            bp = gsl_dd_add_d(hyp2f1_dd(-c), 1.0 - n_d)
            cp = gsl_dd_add_d(hyp2f1_dd(-b), 1.0 - n_d)
            iz = gsl_dd_div(hyp2f1_dd(1.0), hyp2f1_dd(z))
            stat = hyp2f1_series_dd(hyp2f1_dd(a), bp, cp, iz, t)
        else:
            dp = 4.440892098500626e-16 * ((abs(b) if abs(b) > abs(c) else abs(c)) if (abs(b) if abs(b) > abs(c) else abs(c)) > n_d else n_d)
            stat = hyp2f1_series(a, 1.0 - c - n, 1.0 - b - n, 1.0 / z if z else _fdiv(1.0, z), dp, dp, 2.220446049250313e-16, t)
        p = hyp2f1_poch_ratio(b, c, n, 0.0, (rel, 0))
        if z > 0.0 and _imod(n, 2):
            p = -p
        hyp2f1_scale(t, p, rel[0], lz)
        t.e += abs(t.v) * 2.220446049250313e-16 * abs(lz)
        return stat

def hyp2f1_poly(n_d, b, c, z, r):
    n = _int(n_d)
    vars = [0.0] * 4
    amps = [0.0] * 4
    order = [0] * 4
    have = 0
    kbest = -1
    best = hyp2f1_scaled()
    t = hyp2f1_scaled()
    best.v = 0.0
    best.e = _inf
    best.l = 0.0
    best.amp = _inf
    vars[0] = abs(z)
    vars[1] = abs(_fdiv(z, z - 1.0)) if z != 1.0 else _inf
    vars[2] = _inf if hyp2f1_pole_before(b - c - n + 1.0, n) else abs(1.0 - z)
    vars[3] = abs(1.0 / z if z else _fdiv(1.0, z)) if z != 0.0 and (not hyp2f1_pole_before(1.0 - b - n, n)) else _inf
    for i in range(4):
        order[i] = i
        amps[i] = _inf
    for i in range(4):
        for j in range(i + 1, 4):
            if vars[order[j]] < vars[order[i]]:
                tmp = order[i]
                order[i] = order[j]
                order[j] = tmp
    for i in range(4):
        k = order[i]
        if not gsl_finite(vars[k]):
            continue
        stat = hyp2f1_poly_candidate(k, n_d, b, c, z, 0, t)
        if stat == 0 and gsl_finite(t.v):
            amps[k] = t.amp
            if kbest < 0 or t.amp < amps[kbest]:
                kbest = k
            if not have or hyp2f1_relerr(t) < hyp2f1_relerr(best):
                best = t.copy()
                have = 1
        if have and best.amp <= 8.0:
            break
    if (((kbest >= 0 and best.amp > 1000.0) and hyp2f1_poly_candidate(kbest, n_d, b, c, z, 1, t) == 0) and gsl_finite(t.v)) and hyp2f1_relerr(t) < hyp2f1_relerr(best):
        best = t.copy()
    r._set(best)
    return 0 if have else 11

def hyp2f1_series_or_poly(a, alo, b, blo, c, z, dzr, r):
    ta = 1 if hyp2f1_isnpint(a) and alo == 0.0 else 0
    tb = 1 if hyp2f1_isnpint(b) and blo == 0.0 else 0
    ab = hyp2f1_pair()
    if ta or tb:
        n = -a if ta and (not tb or a >= b) else -b
        bb = b + blo if n == -a else a + alo
        return hyp2f1_poly(n, bb, c, z, r)
    ab.conj = 0
    ab.x = a
    ab.y = b
    ab.xlo = alo
    ab.ylo = blo
    return hyp2f1_series_pair(ab, c, z, 0.0, 0.0, dzr, r)

def hyp2f1_cab(ca, b):
    s = gsl_dd_two_sum(ca.hi, -b)
    return s.hi + (s.lo + ca.lo)

def hyp2f1_candidate(kind, a, b, c, z, r):
    ca = gsl_dd_two_sum(c, -a)
    cb = gsl_dd_two_sum(c, -b)
    if kind == 0:
        return hyp2f1_series(a, b, c, z, 0.0, 0.0, 0.0, r)
    elif kind == 1:
        d = hyp2f1_cab(ca, b)
        lp = d * gsl_sf_log1p(-z)
        stat = hyp2f1_series_or_poly(ca.hi, ca.lo, cb.hi, cb.lo, c, z, 0.0, r)
        r.l += lp
        r.e += abs(r.v) * 2.220446049250313e-16 * (abs(lp) + 1.0)
        return stat
    elif kind in (2, 3):
        p = a if kind == 2 else b
        lp = -p * gsl_sf_log1p(-z)
        if kind == 2:
            stat = hyp2f1_series_or_poly(a, 0.0, cb.hi, cb.lo, c, _fdiv(z, z - 1.0), 4.440892098500626e-16, r)
        else:
            stat = hyp2f1_series_or_poly(ca.hi, ca.lo, b, 0.0, c, _fdiv(z, z - 1.0), 4.440892098500626e-16, r)
        r.l += lp
        r.e += abs(r.v) * 2.220446049250313e-16 * (abs(lp) + 1.0)
        return stat
    elif kind == 4:
        return hyp2f1_conn(a, 0.0, b, 0.0, c, 1.0 - z, r)
    else:
        pa = kind == 5
        u = _fdiv(1.0, 1.0 - z)
        lp = -(a if pa else b) * gsl_sf_log1p(-z)
        a2 = a if pa else ca.hi
        a2lo = 0.0 if pa else ca.lo
        b2 = cb.hi if pa else b
        b2lo = cb.lo if pa else 0.0
        if hyp2f1_isnpint(a2) and a2lo == 0.0 or (hyp2f1_isnpint(b2) and b2lo == 0.0):
            stat = hyp2f1_series_or_poly(a2, a2lo, b2, b2lo, c, _fdiv(z, z - 1.0), 4.440892098500626e-16, r)
        else:
            stat = hyp2f1_conn(a2, a2lo, b2, b2lo, c, u, r)
        r.l += lp
        r.e += abs(r.v) * 2.220446049250313e-16 * (abs(lp) + 1.0)
        return stat

def hyp2f1_candidate_dd(kind, a, b, c, z, r):
    ca = gsl_dd_two_sum(c, -a)
    cb = gsl_dd_two_sum(c, -b)
    if kind == 0:
        return hyp2f1_series_dd(hyp2f1_dd(a), hyp2f1_dd(b), hyp2f1_dd(c), hyp2f1_dd(z), r)
    elif kind == 1:
        lp = hyp2f1_cab(ca, b) * gsl_sf_log1p(-z)
        stat = hyp2f1_series_dd(ca, cb, hyp2f1_dd(c), hyp2f1_dd(z), r)
        r.l += lp
        r.e += abs(r.v) * 2.220446049250313e-16 * (abs(lp) + 1.0)
        return stat
    elif kind in (2, 3):
        p = a if kind == 2 else b
        lp = -p * gsl_sf_log1p(-z)
        w = gsl_dd_div(hyp2f1_dd(z), gsl_dd_two_sum(z, -1.0))
        if kind == 2:
            stat = hyp2f1_series_dd(hyp2f1_dd(a), cb, hyp2f1_dd(c), w, r)
        else:
            stat = hyp2f1_series_dd(ca, hyp2f1_dd(b), hyp2f1_dd(c), w, r)
        r.l += lp
        r.e += abs(r.v) * 2.220446049250313e-16 * (abs(lp) + 1.0)
        return stat
    else:
        return 1

def hyp2f1_general(a, b, c, z, r):
    kinds = [0] * 6
    nk = 0
    have = 0
    last = 0
    series = 0
    good_rel = _inf if z > 0.85 else 1.4210854715202004e-14
    amps = [0.0] * 6
    best = hyp2f1_scaled()
    t = hyp2f1_scaled()
    if z > 0.0 and z <= 0.5:
        kinds[(nk := (nk + 1)) - 1] = 0
        kinds[(nk := (nk + 1)) - 1] = 1
        if z >= 0.05:
            kinds[(nk := (nk + 1)) - 1] = 4
    elif z > 0.5:
        if z <= 0.75:
            kinds[(nk := (nk + 1)) - 1] = 0
        kinds[(nk := (nk + 1)) - 1] = 4
        if z > 0.75:
            kinds[(nk := (nk + 1)) - 1] = 0
        kinds[(nk := (nk + 1)) - 1] = 1
    elif z >= -1.0:
        kinds[(nk := (nk + 1)) - 1] = 2
        kinds[(nk := (nk + 1)) - 1] = 3
        kinds[(nk := (nk + 1)) - 1] = 0
        if z >= -0.5:
            kinds[(nk := (nk + 1)) - 1] = 1
        if z <= -0.05:
            kinds[(nk := (nk + 1)) - 1] = 5
            kinds[(nk := (nk + 1)) - 1] = 6
    else:
        if z >= -3.0:
            kinds[(nk := (nk + 1)) - 1] = 2
            kinds[(nk := (nk + 1)) - 1] = 3
        kinds[(nk := (nk + 1)) - 1] = 5
        kinds[(nk := (nk + 1)) - 1] = 6
    for i in range(nk):
        amps[i] = _inf
    else:
        i = max(0, nk)
    best.v = 0.0
    best.e = _inf
    best.l = 0.0
    best.amp = _inf
    for i in range(nk):
        stat = hyp2f1_candidate(kinds[i], a, b, c, z, t)
        amps[i] = t.amp if stat == 0 and gsl_finite(t.v) else _inf
        if ((stat == 0 and gsl_finite(t.v)) and gsl_finite(t.e)) and (not have or hyp2f1_relerr(t) < hyp2f1_relerr(best)):
            best = t.copy()
            have = 1
            series = kinds[i] <= 3
        elif stat != 0:
            last = stat
        if (have and best.amp <= 8.0) and (not series or hyp2f1_relerr(best) <= good_rel):
            break
    else:
        i = max(0, nk)
    by_amp = 1 if i == nk and (not have or best.amp > 1000.0) else 0
    by_rel = 1 if have and hyp2f1_relerr(best) > 1.4210854715202004e-14 else 0
    wmax = _inf if by_amp else 0.8
    zw = abs(_fdiv(z, z - 1.0))
    if by_amp or by_rel:
        kbest = -1
        for i in range(nk):
            if ((kinds[i] <= 3 and amps[i] < _inf) and (abs(z) if kinds[i] <= 1 else zw) <= wmax) and (kbest < 0 or amps[i] < amps[kbest]):
                kbest = i
        else:
            i = max(0, nk)
        if ((kbest >= 0 and hyp2f1_candidate_dd(kinds[kbest], a, b, c, z, t) == 0) and gsl_finite(t.v)) and (not have or hyp2f1_relerr(t) < hyp2f1_relerr(best)):
            best = t.copy()
            have = 1
    r._set(best)
    return 0 if have else last if last != 0 else 11

def hyp2f1_scaled_eval(a, b, c, x, r):
    a_np = hyp2f1_isnpint(a)
    b_np = hyp2f1_isnpint(b)
    r.v = 0.0
    r.e = 0.0
    r.l = 0.0
    r.amp = 1.0
    if ((((((gsl_isnan(a) or gsl_isnan(b)) or gsl_isnan(c)) or gsl_isnan(x)) or not gsl_finite(a)) or not gsl_finite(b)) or not gsl_finite(c)) or not gsl_finite(x):
        return 1
    if a == 0.0 or b == 0.0:
        r.v = 1.0
        return 0
    if a_np or b_np:
        n = -a if a_np and (not b_np or a >= b) else -b
        bb = b if n == -a else a
        if n > 10000000.0:
            return 1
        if hyp2f1_isnpint(c) and -c < n:
            return 1
        return hyp2f1_poly(n, bb, c, x, r)
    if hyp2f1_isnpint(c):
        return 1
    if x == 0.0:
        r.v = 1.0
        return 0
    if hyp2f1_isnpint(c - a) or hyp2f1_isnpint(c - b):
        ca = c - a
        cb = c - b
        d = c - a - b
        n = -ca if hyp2f1_isnpint(ca) and (not hyp2f1_isnpint(cb) or ca >= cb) else -cb
        bb = cb if n == -ca else ca
        if n > 10000000.0:
            return 1
        if x == 1.0:
            if d > 0.0:
                r.v = 0.0
                return 0
            elif d == 0.0:
                return hyp2f1_poly(n, bb, c, x, r)
            else:
                return 1
        if x > 1.0 and d != _floor(d):
            return 1
        stat = hyp2f1_poly(n, bb, c, x, r)
        r.l += d * _log(abs(1.0 - x))
        r.e += abs(r.v) * 2.220446049250313e-16 * abs(d * _log(abs(1.0 - x)))
        if x > 1.0 and _fmod(abs(d), 2.0) == 1.0:
            r.v = -r.v
        return stat
    if x > 1.0:
        return 1
    if x == 1.0:
        s1 = gsl_dd_two_sum(c, -a)
        s2 = gsl_dd_two_sum(s1.hi, -b)
        d = s2.hi + (s1.lo + s2.lo)
        ca_1 = gsl_dd_two_sum(c, -a)
        cb_1 = gsl_dd_two_sum(c, -b)
        num = [0.0] * 2
        den = [0.0] * 2
        rel = [0.0]
        if d <= 0.0:
            return 1
        num[0] = c
        num[1] = d
        den[0] = ca_1.hi
        den[1] = cb_1.hi
        stat = hyp2f1_gamma_ratio((num, 0), 2, (den, 0), 2, (_Field(r, 'v'), 0), (_Field(r, 'l'), 0), (rel, 0))
        r.v *= hyp2f1_gamma_arg_corr(ca_1.hi, ca_1.lo, -1.0) * hyp2f1_gamma_arg_corr(cb_1.hi, cb_1.lo, -1.0) * hyp2f1_gamma_arg_corr(d, s2.hi - d + (s1.lo + s2.lo), 1.0)
        r.e = rel[0] * abs(r.v)
        return stat
    return hyp2f1_general(a, b, c, x, r)

def hyp2f1_result(stat, r, result):
    if stat == 1:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    if r.l == 0.0:
        result.val = r.v
        result.err = r.e + 2.220446049250313e-16 * abs(r.v)
        stat_e = 0 if abs(r.v) <= 1.7976931348623157e+308 else 16
    else:
        stat_e = gsl_sf_exp_mult_err_e(r.l, 2.220446049250313e-16 * abs(r.l), r.v, r.e, result)
    if stat != 0:
        if stat == 11 or stat == 16:
            gsl_error('error', stat)
            return stat
        return stat
    if (stat_e == 0 and result.err > 0.0) and (not result.err < abs(result.val)):
        gsl_error('error', 17)
        return 17
    return stat_e

def hyp2f1_conj_cplx(x, y, c, z, r):
    u = _fdiv(1.0, 1.0 - z)
    L = gsl_sf_log1p(-z)
    kcross = ((-x if -x > -(c - x) else -(c - x)) if (-x if -x > -(c - x) else -(c - x)) > 0.0 else 0.0) + 2.0
    sr = 1.0
    si = 0.0
    tr = 1.0
    ti = 0.0
    sabs = 1.0
    lc = gsl_sf_result_struct()
    l1 = gsl_sf_result_struct()
    a1 = gsl_sf_result_struct()
    l2 = gsl_sf_result_struct()
    a2 = gsl_sf_result_struct()
    l3 = gsl_sf_result_struct()
    a3 = gsl_sf_result_struct()
    sc = [0.0]
    stat = gsl_sf_lngamma_sgn_e(c, lc, (sc, 0))
    stat += gsl_sf_lngamma_complex_e(0.0, -2.0 * y, l1, a1)
    stat += gsl_sf_lngamma_complex_e(x, -y, l2, a2)
    stat += gsl_sf_lngamma_complex_e(c - x, -y, l3, a3)
    if stat != 0:
        return 1
    lnB = lc.val + l1.val - l2.val - l3.val
    phi = a1.val - a2.val - a3.val + (3.141592653589793 if sc[0] < 0.0 else 0.0)
    Berr = lc.err + l1.err + l2.err + l3.err + a1.err + a2.err + a3.err + 4.440892098500626e-16 * (abs(lnB) + abs(phi))
    k = 0.0
    while k < 200000.0:
        pr = (x + k) * (c - x + k) - y * y
        pi = y * (c - x + k) + y * (x + k)
        qr = 1.0 + k
        qi = 2.0 * y
        den = (qr * qr + qi * qi) * (k + 1.0)
        rr = ((pr * qr + pi * qi) / den if den else _fdiv(pr * qr + pi * qi, den)) * u
        ri = ((pi * qr - pr * qi) / den if den else _fdiv(pi * qr - pr * qi, den)) * u
        t2 = tr * rr - ti * ri
        ti = tr * ri + ti * rr
        tr = t2
        sr += tr
        si += ti
        sabs += gsl_hypot(tr, ti)
        if not gsl_finite(sabs):
            return 16
        if (gsl_hypot(tr, ti) < 5.551115123125783e-17 * gsl_hypot(sr, si) and k > kcross) and gsl_hypot(rr, ri) < 0.999:
            rm = gsl_hypot(rr, ri)
            sabs += _fdiv(gsl_hypot(tr, ti) * rm, 1.0 - rm)
            break
        k += 1.0
    if k >= 200000.0:
        return 11
    th = phi - y * L
    cth = _cos(th)
    sth = _sin(th)
    r.v = 2.0 * (cth * sr - sth * si)
    r.l = lnB - x * L
    r.e = 2.0 * (2.220446049250313e-16 * (2.0 + 6.0 * _sqrt(k + 1.0)) * sabs + (Berr + 2.220446049250313e-16 * abs(y * L)) * gsl_hypot(sr, si)) + 2.220446049250313e-16 * abs(x * L) * abs(r.v)
    r.amp = _fdiv(2.0 * sabs, abs(r.v))
    return 0

def hyp2f1_conj_candidate(kind, ab, c, z, r):
    if kind == 0:
        return hyp2f1_series_pair(ab, c, z, 0.0, 0.0, 0.0, r)
    elif kind == 1:
        eu = hyp2f1_pair_euler(ab, c)
        lp = (c - 2.0 * ab.x) * gsl_sf_log1p(-z)
        stat = hyp2f1_series_pair(eu, c, z, 0.0, 0.0, 0.0, r)
        r.l += lp
        r.e += abs(r.v) * 2.220446049250313e-16 * (abs(lp) + 1.0)
        return stat
    elif kind == 2:
        return hyp2f1_conn_pair(ab, c, 1.0 - z, r)
    else:
        return hyp2f1_conj_cplx(ab.x, ab.y, c, z, r)

def hyp2f1_conj_scaled_eval(x, y, c, z, r):
    ab = hyp2f1_pair()
    best = hyp2f1_scaled()
    t = hyp2f1_scaled()
    kinds = [0] * 4
    nk = 0
    have = 0
    last = 0
    series = 0
    good_rel = _inf if z > 0.85 else 1.4210854715202004e-14
    amps = [0.0] * 4
    r.v = 0.0
    r.e = 0.0
    r.l = 0.0
    r.amp = 1.0
    if ((not gsl_finite(x) or not gsl_finite(y)) or not gsl_finite(c)) or not gsl_finite(z):
        return 1
    if y == 0.0:
        return hyp2f1_scaled_eval(x, x, c, z, r)
    if hyp2f1_isnpint(c) or z > 1.0:
        return 1
    if z == 0.0:
        r.v = 1.0
        return 0
    ab.conj = 1
    ab.x = x
    ab.y = y
    ab.xlo = 0.0
    ab.ylo = 0.0
    if z == 1.0:
        d = c - 2.0 * x
        num = [0.0] * 2
        rel = [0.0]
        lr = gsl_sf_result_struct()
        arg = gsl_sf_result_struct()
        if d <= 0.0:
            return 1
        num[0] = c
        num[1] = d
        stat = hyp2f1_gamma_ratio((num, 0), 2, (num, 0), 0, (_Field(r, 'v'), 0), (_Field(r, 'l'), 0), (rel, 0))
        stat += gsl_sf_lngamma_complex_e(c - x, -y, lr, arg)
        if stat != 0:
            return 1
        r.l -= 2.0 * lr.val
        r.e = (rel[0] + 2.0 * lr.err + 1.7763568394002505e-15 * (1.0 + abs(lr.val))) * abs(r.v)
        return 0
    if z > 0.5:
        if z <= 0.85:
            kinds[(nk := (nk + 1)) - 1] = 0
        kinds[(nk := (nk + 1)) - 1] = 2
        if z > 0.85:
            kinds[(nk := (nk + 1)) - 1] = 0
        kinds[(nk := (nk + 1)) - 1] = 1
    elif z >= -0.5:
        kinds[(nk := (nk + 1)) - 1] = 0
        kinds[(nk := (nk + 1)) - 1] = 1
        if z >= 0.05:
            kinds[(nk := (nk + 1)) - 1] = 2
        if z <= -0.05:
            kinds[(nk := (nk + 1)) - 1] = 3
    else:
        kinds[(nk := (nk + 1)) - 1] = 3
        if z >= -1.0:
            kinds[(nk := (nk + 1)) - 1] = 0
            kinds[(nk := (nk + 1)) - 1] = 1
    for i in range(nk):
        amps[i] = _inf
    else:
        i = max(0, nk)
    best.v = 0.0
    best.e = _inf
    best.l = 0.0
    best.amp = _inf
    for i in range(nk):
        stat = hyp2f1_conj_candidate(kinds[i], ab, c, z, t)
        amps[i] = t.amp if stat == 0 and gsl_finite(t.v) else _inf
        if ((stat == 0 and gsl_finite(t.v)) and gsl_finite(t.e)) and (not have or hyp2f1_relerr(t) < hyp2f1_relerr(best)):
            best = t.copy()
            have = 1
            series = 1 if kinds[i] == 0 or kinds[i] == 1 else 0
        elif stat != 0:
            last = stat
        if (have and best.amp <= 8.0) and (not series or hyp2f1_relerr(best) <= good_rel):
            break
    else:
        i = max(0, nk)
    if i == nk and (not have or best.amp > 1000.0) or ((have and hyp2f1_relerr(best) > 1.4210854715202004e-14) and abs(z) <= 0.8):
        kbest = -1
        for i in range(nk):
            if ((kinds[i] == 0 or kinds[i] == 1) and amps[i] < _inf) and (kbest < 0 or amps[i] < amps[kbest]):
                kbest = i
        else:
            i = max(0, nk)
        if kbest >= 0:
            if kinds[kbest] == 0:
                stat = hyp2f1_series_conj_dd(hyp2f1_dd(x), y, hyp2f1_dd(c), z, t)
            else:
                lp = (c - 2.0 * x) * gsl_sf_log1p(-z)
                stat = hyp2f1_series_conj_dd(gsl_dd_two_sum(c, -x), -y, hyp2f1_dd(c), z, t)
                t.l += lp
                t.e += abs(t.v) * 2.220446049250313e-16 * (abs(lp) + 1.0)
            if (stat == 0 and gsl_finite(t.v)) and (not have or hyp2f1_relerr(t) < hyp2f1_relerr(best)):
                best = t.copy()
                have = 1
    r._set(best)
    return 0 if have else last if last != 0 else 11

def gsl_sf_hyperg_2F1_e(a, b, c, x, result):
    r = hyp2f1_scaled()
    stat = hyp2f1_scaled_eval(a, b, c, x, r)
    return hyp2f1_result(stat, r, result)

def gsl_sf_hyperg_2F1_renorm_e(a, b, c, x, result):
    r = hyp2f1_scaled()
    if ((gsl_isnan(a) or gsl_isnan(b)) or gsl_isnan(c)) or gsl_isnan(x):
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    if hyp2f1_isnpint(c):
        n1 = 1.0 - c
        p = 1.0
        if x == 0.0:
            result.val = 0.0
            result.err = 0.0
            return 0
        k = 0.0
        while k < n1:
            p *= _fdiv((a + k) * (b + k), k + 1.0)
            k += 1.0
        if p == 0.0:
            result.val = 0.0
            result.err = 0.0
            return 0
        stat = hyp2f1_scaled_eval(a + n1, b + n1, n1 + 1.0, x, r)
        if stat == 0:
            lx = n1 * _log(abs(x))
            if x < 0.0 and _fmod(n1, 2.0) == 1.0:
                p = -p
            hyp2f1_scale(r, p, 8.881784197001252e-16 * n1, lx)
            r.e += abs(r.v) * 2.220446049250313e-16 * abs(lx)
        return hyp2f1_result(stat, r, result)
    stat = hyp2f1_scaled_eval(a, b, c, x, r)
    if stat == 0:
        if abs(c) < 160.0:
            g = gsl_sf_result_struct()
            gsl_sf_gammainv_e(c, g)
            hyp2f1_scale(r, g.val, (_fdiv(g.err, abs(g.val)) if _fdiv(g.err, abs(g.val)) < 1.7763568394002505e-15 else 1.7763568394002505e-15) if g.val != 0.0 else 0.0, 0.0)
        else:
            lg = gsl_sf_result_struct()
            sgn = [0.0]
            gsl_sf_lngamma_sgn_e(c, lg, (sgn, 0))
            hyp2f1_scale(r, sgn[0], lg.err + 2.220446049250313e-16 * abs(lg.val), -lg.val)
    return hyp2f1_result(stat, r, result)

def gsl_sf_hyperg_2F1_conj_e(aR, aI, c, x, result):
    r = hyp2f1_scaled()
    stat = hyp2f1_conj_scaled_eval(aR, aI, c, x, r)
    return hyp2f1_result(stat, r, result)

def gsl_sf_hyperg_2F1_conj_renorm_e(aR, aI, c, x, result):
    r = hyp2f1_scaled()
    if ((gsl_isnan(aR) or gsl_isnan(aI)) or gsl_isnan(c)) or gsl_isnan(x):
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    if hyp2f1_isnpint(c):
        n1 = 1.0 - c
        p = 1.0
        if x == 0.0:
            result.val = 0.0
            result.err = 0.0
            return 0
        k = 0.0
        while k < n1:
            p *= _fdiv((aR + k) * (aR + k) + aI * aI, k + 1.0)
            k += 1.0
        if p == 0.0:
            result.val = 0.0
            result.err = 0.0
            return 0
        stat = hyp2f1_conj_scaled_eval(aR + n1, aI, n1 + 1.0, x, r)
        if stat == 0:
            lx = n1 * _log(abs(x))
            if x < 0.0 and _fmod(n1, 2.0) == 1.0:
                p = -p
            hyp2f1_scale(r, p, 8.881784197001252e-16 * n1, lx)
            r.e += abs(r.v) * 2.220446049250313e-16 * abs(lx)
        return hyp2f1_result(stat, r, result)
    stat = hyp2f1_conj_scaled_eval(aR, aI, c, x, r)
    if stat == 0:
        if abs(c) < 160.0:
            g = gsl_sf_result_struct()
            gsl_sf_gammainv_e(c, g)
            hyp2f1_scale(r, g.val, (_fdiv(g.err, abs(g.val)) if _fdiv(g.err, abs(g.val)) < 1.7763568394002505e-15 else 1.7763568394002505e-15) if g.val != 0.0 else 0.0, 0.0)
        else:
            lg = gsl_sf_result_struct()
            sgn = [0.0]
            gsl_sf_lngamma_sgn_e(c, lg, (sgn, 0))
            hyp2f1_scale(r, sgn[0], lg.err + 2.220446049250313e-16 * abs(lg.val), -lg.val)
    return hyp2f1_result(stat, r, result)

def gsl_sf_hyperg_2F1(a, b, c, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_hyperg_2F1_e(a, b, c, x, result)
    if status != 0:
        gsl_error('gsl_sf_hyperg_2F1_e(a, b, c, x, &result)', status)
        return result.val
    return result.val

def gsl_sf_hyperg_2F1_conj(aR, aI, c, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_hyperg_2F1_conj_e(aR, aI, c, x, result)
    if status != 0:
        gsl_error('gsl_sf_hyperg_2F1_conj_e(aR, aI, c, x, &result)', status)
        return result.val
    return result.val

def gsl_sf_hyperg_2F1_renorm(a, b, c, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_hyperg_2F1_renorm_e(a, b, c, x, result)
    if status != 0:
        gsl_error('gsl_sf_hyperg_2F1_renorm_e(a, b, c, x, &result)', status)
        return result.val
    return result.val

def gsl_sf_hyperg_2F1_conj_renorm(aR, aI, c, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_hyperg_2F1_conj_renorm_e(aR, aI, c, x, result)
    if status != 0:
        gsl_error('gsl_sf_hyperg_2F1_conj_renorm_e(aR, aI, c, x, &result)', status)
        return result.val
    return result.val
from ...dd.dd import gsl_dd_add, gsl_dd_add_d, gsl_dd_div, gsl_dd_mul, gsl_dd_mul_d, gsl_dd_two_prod, gsl_dd_two_sum
from ..._err import gsl_error
from ...sys.infnan import gsl_finite, gsl_isnan
from ...sys.hypot import gsl_hypot
from ...specfunc.gamma_.psi import gsl_sf_complex_psi_e, gsl_sf_psi_1_e, gsl_sf_psi_e, gsl_sf_psi_int_e
from ...specfunc.sincos_pi import gsl_sf_cos_pi_e, gsl_sf_sin_pi_e
from ...specfunc.exp_.exp_mult import gsl_sf_exp_mult_err_e
from ...specfunc.exp_.expm1 import gsl_sf_expm1
from ...specfunc.gamma_.gamma import gsl_sf_gamma_e, gsl_sf_gammainv_e
from ...specfunc.gamma import gsl_sf_lngamma_complex_e
from ...specfunc.gamma_.lngamma import gsl_sf_lngamma_sgn_e
from ...specfunc.log_.log1p import gsl_sf_log1p
