"""Translated from specfunc/gamma/lnbeta.c of the GNU Scientific Library 2.9.
Copyright (C) 2026 Patrick Alken
GNU General Public License, version 3 or later.
"""
from ..._rt import _ceil, _fdiv, _floor, _int, _log, _nan
from ..._types import gsl_dd, gsl_sf_result_struct
_gamma_stirling_delta_c = [0.08333333333333333, -0.002777777777777778, 0.0007936507936507937, -0.0005952380952380953, 0.0008417508417508417, -0.0019175269175269176, 0.00641025641025641, -0.029550653594771242, 0.17964437236883057, -1.3924322169059011, 13.402864044168393]
_lnbeta_dd_delta_c = [0.08333333333333333, 4.625929269271485e-18, -0.002777777777777778, 1.0601087908747154e-19, 0.0007936507936507937, 6.883823317368282e-22, -0.0005952380952380953, 5.36938218754726e-20, 0.0008417508417508417, 3.6870174889237694e-20, -0.0019175269175269176, 1.0675702776872475e-19, 0.00641025641025641, 2.2240044563805217e-19, -0.029550653594771242, 4.861760957508855e-19, 0.17964437236883057, -6.401600482710946e-19, -1.3924322169059011, 1.5837056989230303e-17, 13.402864044168393, -6.154114101993966e-16, -156.84828462600203, 9.391823141715389e-15, 2193.1033333333335, -1.3339255626002948e-13, -36108.77125372499, 5.897583353514365e-13, 691472.268851313, 2.5585296305158e-11]
_lnbeta_corner_11_zn = [0.8224670334241132, 1.520336175199238e-17, 0.40068563438653143, -2.250747042487504e-18, 0.27058080842778454, 1.1871280107138412e-17, 0.20738555102867398, 4.099767328621813e-18, 0.1695571769974082, 2.2393851330167238e-18, 0.1440498967688461, 9.623140085232555e-18, 0.12550966952474304, -2.5214685384672305e-18, 0.11133426586956469, 4.643990572582924e-18, 0.1000994575127818, 2.6102404859583283e-18, 0.09095401714582904, 8.306705457691885e-19, 0.083353840546109, 2.963832603652642e-19, 0.0769325164113522, -3.2900356019181198e-18, 0.07143294629536133, 6.278806024191499e-18, 0.06666870588242046, 3.2295860759966306e-18, 0.06250095514121304, 2.551099464019315e-18, 0.058823978658684585, -2.6912901341966357e-18, 0.055555767627403614, -3.0261864849830964e-18, 0.05263167937961666, 2.523843702471215e-18, 0.05000004769810169, 2.7894418264458796e-19, 0.047619070330142226, 2.4796342684293355e-18, 0.04545455629320467, 4.382931774550076e-19, 0.04347826605304026, -1.8462229880395943e-18, 0.04166666915034121, 2.308174687248266e-18, 0.04000000119214014, 3.145690613937729e-18, 0.03846153903467518, 3.3927204223959168e-18, 0.037037037312989324, 1.7709932414949877e-18, 0.035714285847333355, 3.3772026865595416e-18, 0.034482758684919304, -3.2599869270595477e-18, 0.03333333336437758, -2.2936827368961794e-18]
DELTA = [0.08333333333333333, -2.777777777777778e-05, 7.936507936507937e-08, -5.952380952380953e-10, 8.417508418508329e-12, -1.917526917518546e-13, 6.410256405103255e-15, -2.955065141253382e-16, 1.7964371635940225e-17, -1.3922896466162779e-18, 1.338028550140209e-19, -1.542460098679661e-20, 1.9770199298095743e-21, -2.3406566479399704e-22, 1.713480149663986e-23]

def gamma_stirling_delta(x):
    z = _fdiv(1.0, x * x)
    p = _gamma_stirling_delta_c[10]
    for k in range(9, 0 - 1, -1):
        p = p * z + _gamma_stirling_delta_c[k]
    return p / x if x else _fdiv(p, x)

def gsl_sf_lnbeta_e(a, b, result):
    sgn = [0.0]
    status = gsl_sf_lnbeta_sgn_e(a, b, result, (sgn, 0))
    if sgn[0] == -1.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    return status

def gsl_sf_lnbeta_sgn_e(a0, b0, result, sgn):
    a = a0 if a0 < b0 else b0
    b = a0 if a0 > b0 else b0
    if a > 0.0:
        sgn[0][sgn[1]] = 1.0
        return lnbeta_pos(a, b, result)
    elif lnbeta_isnonposint(a) or lnbeta_isnonposint(b):
        sgn[0][sgn[1]] = 0.0
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    else:
        s = gsl_dd_two_sum(a, b)
        one = gsl_dd(1.0, 0.0)
        ad = gsl_dd()
        bd = gsl_dd()
        x = gsl_dd()
        y = gsl_dd()
        r = gsl_sf_result_struct()
        sa = [0.0]
        ss = [0.0]
        sb = [0.0]
        if s.lo == 0.0 and lnbeta_isnonposint(s.hi):
            sgn[0][sgn[1]] = 0.0
            result.val = _nan
            result.err = _nan
            gsl_error('domain error', 1)
            return 1
        ad.hi = a
        ad.lo = 0.0
        bd.hi = b
        bd.lo = 0.0
        la = lnbeta_log_sin_pi(ad, (sa, 0))
        if b > 0.0 and (s.hi > 0.0 or (s.hi == 0.0 and s.lo > 0.0)):
            x = gsl_dd_sub(one, ad)
            status = lnbeta_pos_dd(x, s, r)
            lb = _log(b)
            result.val = 1.1447298858494002 - lb - la - r.val
            t = 1.1447298858494002 + abs(lb) + abs(la)
            sgn[0][sgn[1]] = sa[0]
        elif b > 0.0:
            ls = lnbeta_log_sin_pi(s, (ss, 0))
            y = gsl_dd_sub(one, s)
            status = lnbeta_pos_dd(bd, y, r)
            result.val = ls - la + r.val
            t = abs(ls) + abs(la)
            sgn[0][sgn[1]] = ss[0] * sa[0]
        else:
            ls = lnbeta_log_sin_pi(s, (ss, 0))
            lb = lnbeta_log_sin_pi(bd, (sb, 0))
            y = gsl_dd_sub(one, s)
            l1 = _log(y.hi) + (y.lo / y.hi if y.hi else _fdiv(y.lo, y.hi))
            x = gsl_dd_sub(one, ad)
            status = lnbeta_pos_dd(x, gsl_dd_sub(one, bd), r)
            result.val = 1.1447298858494002 + ls - la - lb - l1 - r.val
            t = 1.1447298858494002 + abs(ls) + abs(la) + abs(lb) + abs(l1)
            sgn[0][sgn[1]] = ss[0] * sa[0] * sb[0]
        t += abs(r.val)
        if t > 2.0 * abs(result.val):
            mag = [0.0]
            v = lnbeta_neg_dd(a, b, s, (mag, 0))
            result.val = v.hi + v.lo
            result.err = 4.440892098500626e-16 * abs(result.val) + 4e-32 * mag[0]
        else:
            result.err = r.err + 4.440892098500626e-16 * t + 4.440892098500626e-16 * abs(result.val)
        return status

def gsl_sf_lnbeta(a, b):
    result = gsl_sf_result_struct()
    status = gsl_sf_lnbeta_e(a, b, result)
    if status != 0:
        gsl_error('gsl_sf_lnbeta_e(a, b, &result)', status)
        return result.val
    return result.val

def lnbeta_isnonposint(x):
    return 1 if x <= 0.0 and x == _floor(x) else 0

def lnbeta_log_sin_pi(x, sgn):
    v = gsl_sf_sin_pi(x.hi)
    if x.lo != 0.0:
        v += 3.141592653589793 * x.lo * gsl_sf_cos_pi(x.hi)
    sgn[0][sgn[1]] = -1.0 if v < 0.0 else 1.0
    return _log(abs(v))

def lnbeta_pos_dd(x, y, result):
    status = lnbeta_pos(x.hi, y.hi, result)
    if x.lo != 0.0 or y.lo != 0.0:
        pxy = gsl_sf_psi(x.hi + y.hi)
        c = x.lo * (gsl_sf_psi(x.hi) - pxy) + y.lo * (gsl_sf_psi(y.hi) - pxy)
        result.val += c
        result.err += 4.440892098500626e-16 * abs(c)
    return status

def lnbeta_pos(a0, b0, result):
    a = a0 if a0 < b0 else b0
    b = a0 if a0 > b0 else b0
    if a < 1.0:
        t = [0.0]
        val = lnbeta_small(a, b, (t, 0))
        if t[0] > 2.0 * abs(val):
            ad = gsl_dd()
            bd = gsl_dd()
            r = gsl_dd()
            mag = [0.0]
            ad.hi = a
            ad.lo = 0.0
            bd.hi = b
            bd.lo = 0.0
            r = lnbeta_dd(ad, bd, (mag, 0))
            result.val = r.hi + r.lo
            result.err = 4.440892098500626e-16 * abs(result.val) + 4e-32 * mag[0]
        else:
            result.val = val
            result.err = 8.881784197001252e-16 * t[0]
        return 0
    if a < 10.0:
        if a <= 2.0:
            if b <= 2.0:
                val = lnbeta_dgamln(a) + lnbeta_dgamln(b) - lnbeta_dgsmln(a, b)
                lnbeta_set_result(result, val, 16.0)
                return 0
            if b >= 10.0:
                val = lnbeta_dgamln(a) + lnbeta_dlgdiv(a, b)
                lnbeta_set_result(result, val, 8.0)
                return 0
            w = 0.0
        else:
            n = _int(a - 1.0)
            w = 1.0
            for i in range(1, n + 1):
                a -= 1.0
                h = a / b if b else _fdiv(a, b)
                if b > 1000.0:
                    w *= _fdiv(a, 1.0 + h)
                else:
                    w *= _fdiv(h, 1.0 + h)
            w = _log(w)
            if b >= 10.0:
                if b <= 1000.0:
                    val = w + lnbeta_dgamln(a) + lnbeta_dlgdiv(a, b)
                    lnbeta_set_result(result, val, 12.0)
                    return 0
                sn = float(n)
                val = w - sn * _log(b) + (lnbeta_dgamln(a) + lnbeta_dlgdiv(a, b))
                lnbeta_set_result(result, val, 16.0)
                return 0
        n = _int(b - 1.0)
        z = 1.0
        for i in range(1, n + 1):
            b -= 1.0
            z *= _fdiv(b, a + b)
        val = w + _log(z) + (lnbeta_dgamln(a) + (lnbeta_dgamln(b) - lnbeta_dgsmln(a, b)))
        lnbeta_set_result(result, val, 16.0)
        return 0
    w = lnbeta_dbcorr(a, b)
    h = a / b if b else _fdiv(a, b)
    c = _fdiv(h, 1.0 + h)
    u = -(a - 0.5) * _log(c)
    v = b * gsl_sf_log1p(h)
    if u <= v:
        val = -0.5 * _log(b) + 0.9189385332046728 + w - u - v
    else:
        val = -0.5 * _log(b) + 0.9189385332046728 + w - v - u
    lnbeta_set_result(result, val, 12.0)
    return 0

def lnbeta_small(a, b, t):
    ga = lnbeta_dgamln(a)
    if b >= 10.0:
        d = lnbeta_dlgdiv(a, b)
        t[0][t[1]] = abs(ga) + abs(d)
    elif b < 1.0:
        ab = gsl_dd_two_sum(a, b)
        gb = gsl_sf_lngamma1p(b)
        gab = gsl_sf_lngamma1p(ab.hi) + (gsl_sf_psi(1.0 + ab.hi) * ab.lo if ab.lo != 0.0 else 0.0)
        l = gsl_sf_log1p(a / b if b else _fdiv(a, b))
        d = gb - gab + l
        t[0][t[1]] = abs(ga) + abs(gb) + abs(gab) + l
    else:
        n = _int(b) - 1 if b >= 2.0 else 0
        b0 = b - float(n)
        ab = gsl_dd_two_sum(a, b0)
        gb = lnbeta_dgamln(b0)
        gab = lnbeta_dgamln(ab.hi) + (gsl_sf_psi(ab.hi) * ab.lo if ab.lo != 0.0 else 0.0)
        s = 0.0
        for k in range(n):
            s += gsl_sf_log1p(_fdiv(a, b0 + float(k)))
        d = gb - gab - s
        t[0][t[1]] = abs(ga) + abs(gb) + abs(gab) + s
    return ga + d

def lnbeta_dlgdiv(a, b):
    s = [0.0] * 15
    if a <= b:
        h = a / b if b else _fdiv(a, b)
        c = _fdiv(h, 1.0 + h)
        x = _fdiv(1.0, 1.0 + h)
        d = b + (a - 0.5)
    else:
        h = b / a if a else _fdiv(b, a)
        c = _fdiv(1.0, 1.0 + h)
        x = _fdiv(h, 1.0 + h)
        d = a + (b - 0.5)
    x2 = x * x
    s[0] = 1.0
    for j in range(1, 15):
        s[j] = 1.0 + (x + x2 * s[j - 1])
    t = (10.0 / b if b else _fdiv(10.0, b)) * (10.0 / b if b else _fdiv(10.0, b))
    w = DELTA[14] * s[14]
    for j in range(14, 1 - 1, -1):
        w = t * w + DELTA[j - 1] * s[j - 1]
    w *= c / b if b else _fdiv(c, b)
    u = d * gsl_sf_log1p(a / b if b else _fdiv(a, b))
    v = a * (_log(b) - 1.0)
    return w - u - v if u <= v else w - v - u

def lnbeta_dbcorr(a0, b0):
    a = a0 if a0 < b0 else b0
    b = a0 if a0 > b0 else b0
    h = a / b if b else _fdiv(a, b)
    c = _fdiv(h, 1.0 + h)
    x = _fdiv(1.0, 1.0 + h)
    x2 = x * x
    s = [0.0] * 15
    s[0] = 1.0
    for j in range(1, 15):
        s[j] = 1.0 + (x + x2 * s[j - 1])
    t = (10.0 / b if b else _fdiv(10.0, b)) * (10.0 / b if b else _fdiv(10.0, b))
    w = DELTA[14] * s[14]
    for j in range(14, 1 - 1, -1):
        w = t * w + DELTA[j - 1] * s[j - 1]
    w *= c / b if b else _fdiv(c, b)
    return gamma_stirling_delta(a) + w

def lnbeta_dgamln(a):
    if a < 0.5:
        return gsl_sf_lngamma1p(a) - _log(a)
    if a <= 2.5:
        x = a - 0.5 - 0.5 if a < 1.0 else a - 1.0
        return gsl_sf_lngamma1p(x)
    if a < 10.0:
        n = _int(a - 1.5)
        x = a
        w = 1.0
        for i in range(n):
            x -= 1.0
            w *= x
        return gsl_sf_lngamma(x) + _log(w)
    return 0.4189385332046728 + gamma_stirling_delta(a) + (a - 0.5) * (_log(a) - 1.0)

def lnbeta_dgsmln(a, b):
    x = a - 1.0 + (b - 1.0)
    if x <= 0.5:
        return gsl_sf_lngamma1p(1.0 + x)
    if x <= 1.5:
        return gsl_sf_lngamma1p(x) + gsl_sf_log1p(x)
    return gsl_sf_lngamma1p(x - 1.0) + _log(x * (1.0 + x))

def lnbeta_set_result(r, val, factor):
    r.val = val
    r.err = factor * 2.220446049250313e-16 * (1.0 + abs(val))

def lnbeta_dd(x0, y0, mag):
    one = gsl_dd(1.0, 0.0)
    swap = 1 if x0.hi > y0.hi or (x0.hi == y0.hi and x0.lo > y0.lo) else 0
    x = y0.copy() if swap else x0.copy()
    y = x0.copy() if swap else y0.copy()
    xy = gsl_dd_add(x, y)
    P = one.copy()
    R = gsl_dd()
    z = gsl_dd()
    yp = gsl_dd()
    xyp = gsl_dd()
    s = gsl_dd()
    t = gsl_dd()
    if abs(x.hi - 1.0) < 0.04 and abs(y.hi - 1.0) < 0.04:
        p = gsl_dd_sub_d(x, 1.0)
        q = gsl_dd_sub_d(y, 1.0)
        mag[0][mag[1]] = 2.0 * (abs(p.hi) + abs(q.hi))
        return lnbeta_corner_11(p, q)
    N = _int(_ceil(30.0 - x.hi)) if x.hi < 30.0 else 0
    for k in range(N):
        P = gsl_dd_mul(P, gsl_dd_add_d(x, float(k)))
    z = gsl_dd_add_d(x, float(N))
    M = _int(_ceil(30.0 - y.hi)) if y.hi < 30.0 else 0
    num = one.copy()
    den = P.copy()
    for k in range(M):
        num = gsl_dd_mul(num, gsl_dd_add_d(xy, float(k)))
        den = gsl_dd_mul(den, gsl_dd_add_d(y, float(k)))
    R = gsl_dd_div(num, den)
    yp = gsl_dd_add_d(y, float(M))
    xyp = gsl_dd_add_d(xy, float(M))
    s = lnbeta_dd_stirling(z)
    d = gsl_dd()
    d = gsl_dd_mul(gsl_dd_sub_d(yp, 0.5), gsl_dd_log1p(gsl_dd_div(x, yp)))
    d = gsl_dd_add(d, gsl_dd_mul(gsl_dd_log(xyp), x))
    d = gsl_dd_sub(d, x)
    t = gsl_dd_sub(gsl_dd_sub(lnbeta_dd_delta(yp), lnbeta_dd_delta(xyp)), d)
    lr = gsl_dd_log(R)
    mag[0][mag[1]] = abs(s.hi) + abs(t.hi) + abs(lr.hi)
    return gsl_dd_add(gsl_dd_add(s, t), lr)

def lnbeta_neg_dd(a, b, s, mag):
    pi = gsl_dd(3.141592653589793, 1.2246467991473532e-16)
    one = gsl_dd(1.0, 0.0)
    sa = lnbeta_dd_abs_sin_pi(gsl_dd_two_sum(a, 0.0))
    ad = gsl_dd()
    bd = gsl_dd()
    ad.hi = a
    ad.lo = 0.0
    bd.hi = b
    bd.lo = 0.0
    if b > 0.0 and (s.hi > 0.0 or (s.hi == 0.0 and s.lo > 0.0)):
        le = gsl_dd_log(gsl_dd_div(pi, gsl_dd_mul_d(sa, b)))
        r = lnbeta_dd(gsl_dd_sub(one, ad), s, mag)
        mag[0][mag[1]] += abs(le.hi)
        return gsl_dd_sub(le, r)
    elif b > 0.0:
        le = gsl_dd_log(gsl_dd_div(lnbeta_dd_abs_sin_pi(s), sa))
        r = lnbeta_dd(bd, gsl_dd_sub(one, s), mag)
        mag[0][mag[1]] += abs(le.hi)
        return gsl_dd_add(le, r)
    else:
        num = gsl_dd_mul(pi, lnbeta_dd_abs_sin_pi(s))
        den = gsl_dd_mul(gsl_dd_mul(sa, lnbeta_dd_abs_sin_pi(bd)), gsl_dd_sub(one, s))
        le = gsl_dd_log(gsl_dd_div(num, den))
        r = lnbeta_dd(gsl_dd_sub(one, ad), gsl_dd_sub(one, bd), mag)
        mag[0][mag[1]] += abs(le.hi)
        return gsl_dd_sub(le, r)

def lnbeta_dd_abs_sin_pi(x):
    sn = gsl_dd_sin_pi(x)
    if sn.hi < 0.0:
        sn.hi = -sn.hi
        sn.lo = -sn.lo
    return sn

def lnbeta_dd_delta(z):
    one = gsl_dd(1.0, 0.0)
    w = gsl_dd_div(one, z)
    w2 = gsl_dd_mul(w, w)
    p = gsl_dd()
    ck = gsl_dd()
    p.hi = _lnbeta_dd_delta_c[28]
    p.lo = _lnbeta_dd_delta_c[29]
    for k in range(13, 0 - 1, -1):
        ck.hi = _lnbeta_dd_delta_c[2 * k]
        ck.lo = _lnbeta_dd_delta_c[2 * k + 1]
        p = gsl_dd_add(gsl_dd_mul(p, w2), ck)
    return gsl_dd_mul(p, w)

def lnbeta_dd_stirling(z):
    log_sqrt_2pi = gsl_dd(0.9189385332046728, -3.8782941580672414e-17)
    s = gsl_dd_mul(gsl_dd_sub_d(z, 0.5), gsl_dd_log(z))
    s = gsl_dd_sub(s, z)
    s = gsl_dd_add(s, log_sqrt_2pi)
    return gsl_dd_add(s, lnbeta_dd_delta(z))

def lnbeta_corner_11(p, q):
    r = gsl_dd_add(p, q)
    termp = p.copy()
    termq = q.copy()
    termr = r.copy()
    sum = gsl_dd()
    t = gsl_dd()
    c = gsl_dd()
    u = gsl_dd()
    sum = gsl_dd_mul_d(gsl_dd_log1p(r), -1.0)
    for n in range(2, 30 + 1):
        termp = gsl_dd_mul(termp, p)
        termq = gsl_dd_mul(termq, q)
        termr = gsl_dd_mul(termr, r)
        t = gsl_dd_sub(gsl_dd_add(termp, termq), termr)
        c.hi = _lnbeta_corner_11_zn[2 * (n - 2)]
        c.lo = _lnbeta_corner_11_zn[2 * (n - 2) + 1]
        u = gsl_dd_mul(t, c)
        if n & 1:
            sum = gsl_dd_sub(sum, u)
        else:
            sum = gsl_dd_add(sum, u)
    return sum
from ...dd.dd import gsl_dd_add, gsl_dd_add_d, gsl_dd_div, gsl_dd_log, gsl_dd_log1p, gsl_dd_mul, gsl_dd_mul_d, gsl_dd_sin_pi, gsl_dd_sub, gsl_dd_sub_d, gsl_dd_two_sum
from ..._err import gsl_error
from ...specfunc.sincos_pi import gsl_sf_cos_pi, gsl_sf_sin_pi
from ...specfunc.gamma_.lngamma import gsl_sf_lngamma, gsl_sf_lngamma1p
from ...specfunc.log_.log1p import gsl_sf_log1p
from ...specfunc.gamma_.psi import gsl_sf_psi
