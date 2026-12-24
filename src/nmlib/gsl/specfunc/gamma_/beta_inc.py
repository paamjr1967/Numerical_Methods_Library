"""Translated from specfunc/gamma/beta_inc.c of the GNU Scientific Library 2.9.
Copyright (C) 2007 Brian Gough
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Copyright (C) 2026 Patrick Alken
GNU General Public License, version 3 or later.
"""
from ..._rt import _ceil, _exp, _fdiv, _floor, _int, _log, _nan, _pow, _sqrt
from ..._types import gsl_dd, gsl_sf_result_struct

def isnegint(x):
    return 1 if x < 0.0 and x == _floor(x) else 0

def beta_inc_log1pmx(s, xd, p, q):
    if s.hi > -0.5:
        return gsl_dd_log1pmx(s)
    else:
        r = gsl_dd()
        r.hi = p
        r.lo = 0.0
        r = gsl_dd_log1p(gsl_dd_div_d(r, q))
        return gsl_dd_sub(gsl_dd_add(gsl_dd_log(xd), r), s)

def beta_inc_power_term(a, b, xd, yd, relerr):
    d = gsl_dd_sub(gsl_dd_mul_d(xd, b), gsl_dd_mul_d(yd, a))
    s = gsl_dd_div_d(d, a)
    t = gsl_dd_div_d(d, -b)
    E = gsl_dd_add(gsl_dd_mul_d(beta_inc_log1pmx(s, xd, b, a), a), gsl_dd_mul_d(beta_inc_log1pmx(t, yd, a, b), b))
    g = _fdiv(gsl_sf_gammastar(a + b), gsl_sf_gammastar(a) * gsl_sf_gammastar(b))
    pre = _sqrt(a / 6.283185307179586) * _sqrt(_fdiv(b, a + b)) * g
    ex = gsl_dd_exp(E)
    relerr[0][relerr[1]] = 1.7763568394002505e-15
    return pre * (ex.hi + ex.lo)

def beta_inc_cf(a, b, xd, yd, cf, nterms):
    tiny = 1e-300
    x = xd.hi + xd.lo
    y = yd.hi + yd.lo
    lam_dd = gsl_dd_sub(gsl_dd_mul_d(yd, a), gsl_dd_mul_d(xd, b))
    lam = lam_dd.hi + lam_dd.lo
    f = _fdiv(lam + 1.0, a + 1.0)
    if abs(f) < tiny:
        f = tiny
    C = f
    D = 0.0
    for k in range(1, 100000 + 1):
        a2k = a + 2.0 * k
        Ak = _fdiv((a + k - 1.0) * (a + b + k - 1.0) * k * (b - k) * x * x, (a2k - 2.0) * (a2k - 1.0) * (a2k - 1.0) * a2k)
        d2k = _fdiv(k * (b - k) * x, (a2k - 1.0) * a2k)
        Bk = d2k + _fdiv((a + k) * lam + k * (2.0 * a + 3.0 * k) + a2k + k * (a + k) * y, a2k * (a2k + 1.0))
        D = Bk + Ak * D
        if abs(D) < tiny:
            D = tiny
        C = Bk + (Ak / C if C else _fdiv(Ak, C))
        if abs(C) < tiny:
            C = tiny
        D = 1.0 / D if D else _fdiv(1.0, D)
        delta = C * D
        f *= delta
        if abs(delta - 1.0) < 2.220446049250313e-16:
            cf[0][cf[1]] = 1.0 / f if f else _fdiv(1.0, f)
            nterms[0][nterms[1]] = k
            return 0
    else:
        k = max(1, 100000 + 1)
    cf[0][cf[1]] = 1.0 / f if f else _fdiv(1.0, f)
    nterms[0][nterms[1]] = k
    return 11

def beta_inc_series(a, b, x, sum, nterms):
    t = 1.0
    s = 1.0
    for n in range(1, 100000 + 1):
        t *= (n - b) * x / n if n else _fdiv((n - b) * x, n)
        term = _fdiv(t * a, a + n)
        s += term
        if abs(term) <= 1.1102230246251565e-16 * abs(s):
            sum[0][sum[1]] = s
            nterms[0][nterms[1]] = n
            return 0
    else:
        n = max(1, 100000 + 1)
    sum[0][sum[1]] = s
    nterms[0][nterms[1]] = n
    return 11

def beta_inc_bgrat(a, b, xd, val, relerr, nterms):
    lnx = gsl_dd_log(xd)
    zd = gsl_dd_mul_d(lnx, -a)
    xi = -(lnx.hi + lnx.lo)
    z = zd.hi + zd.lo
    beta = b - 1.0
    c = [0.0] * 41
    d = [0.0] * 41
    Qr = gsl_sf_result_struct()
    E = gsl_dd()
    rd = gsl_dd()
    for k in range(40 + 1):
        t = 1.0
        J = _fdiv(1.0, k + 1.0)
        fact = 1.0
        for n in range(1, 200):
            t *= -xi / n if n else _fdiv(-xi, n)
            J += _fdiv(t, k + n + 1.0)
            if abs(t) < 1e-18 * J:
                break
        for m in range(2, k + 1):
            fact *= m
        c[k] = (-J if k & 1 else J) / fact if fact else _fdiv(-J if k & 1 else J, fact)
    else:
        k = max(0, 40 + 1)
    d[0] = _pow(c[0], beta)
    for k in range(1, 40 + 1):
        sum = 0.0
        for j in range(1, k + 1):
            sum += ((beta + 1.0) * j - k) * c[j] * d[k - j]
        d[k] = _fdiv(sum, k * c[0])
    else:
        k = max(1, 40 + 1)
    G = _fdiv(_sqrt(_fdiv(a, a + b)) * gsl_sf_gammastar(a + b), gsl_sf_gammastar(a)) * _exp((a + b) * gsl_sf_log1p(b / a if a else _fdiv(b, a)) - b)
    E = gsl_dd_sub(gsl_dd_mul_d(gsl_dd_log(zd), b), zd)
    E = gsl_dd_add_d(E, -gsl_sf_lngamma(b))
    rd = gsl_dd_exp(E)
    r = rd.hi + rd.lo
    status = gsl_sf_gamma_inc_Q_e(b, z, Qr)
    F0 = Qr.val
    F1 = ((b - z) / a if a else _fdiv(b - z, a)) * F0 + (r / a if a else _fdiv(r, a))
    S = d[0] * F0 + d[1] * F1
    prev = d[1] * F1
    Fm1 = F0
    for k in range(1, 40):
        F2 = ((k + b - z) * F1 + k * xi * Fm1) / a if a else _fdiv((k + b - z) * F1 + k * xi * Fm1, a)
        term = d[k + 1] * F2
        S += term
        Fm1 = F1
        F1 = F2
        if abs(term) <= 1.1102230246251565e-16 * abs(S) and abs(prev) <= 1.1102230246251565e-16 * abs(S):
            break
        prev = term
    else:
        k = max(1, 40)
    val[0][val[1]] = G * S
    relerr[0][relerr[1]] = (10.0 + k) * 2.220446049250313e-16 + _fdiv(Qr.err, abs(Qr.val))
    nterms[0][nterms[1]] = k
    return 11 if k >= 40 else status

def beta_inc_lower(a, b, xd, yd, lny, val, err):
    x = xd.hi + xd.lo
    v = [0.0]
    relerr = [0.0]
    nterms = [0]
    if (b <= 1.0 or b * x <= 0.7) and x <= 0.7:
        s = [0.0]
        status = beta_inc_series(a, b, x, (s, 0), (nterms, 0))
        pre = beta_inc_power_term(a, b, xd, yd, (relerr, 0)) * _exp(-b * lny) / a if a else _fdiv(beta_inc_power_term(a, b, xd, yd, (relerr, 0)) * _exp(-b * lny), a)
        v[0] = pre * s[0]
        relerr[0] += (2.0 + b * abs(lny) + nterms[0]) * 2.220446049250313e-16
    elif x * (a + b + 2.0) >= a + 1.0 and b <= 1.0:
        if a >= 15.0:
            status = beta_inc_bgrat(a, b, xd, (v, 0), (relerr, 0), (nterms, 0))
        else:
            n = _int(_ceil(15.0 - a))
            relerr2 = [0.0]
            status = beta_inc_bgrat(a + n, b, xd, (v, 0), (relerr, 0), (nterms, 0))
            t = beta_inc_power_term(a, b, xd, yd, (relerr2, 0)) / a if a else _fdiv(beta_inc_power_term(a, b, xd, yd, (relerr2, 0)), a)
            sum = t
            for i in range(n - 1):
                t *= _fdiv(x * (a + b + i), a + i + 1.0)
                sum += t
            relerr[0] = _fdiv(relerr[0] * v[0] + (relerr2[0] + n * 2.220446049250313e-16) * sum, v[0] + sum)
            v[0] += sum
    else:
        cf = [0.0]
        status = beta_inc_cf(a, b, xd, yd, (cf, 0), (nterms, 0))
        v[0] = beta_inc_power_term(a, b, xd, yd, (relerr, 0)) * cf[0] / a if a else _fdiv(beta_inc_power_term(a, b, xd, yd, (relerr, 0)) * cf[0], a)
        relerr[0] += (2.0 + 2.0 * nterms[0]) * 2.220446049250313e-16
    val[0][val[1]] = v[0]
    err[0][err[1]] = relerr[0] * abs(v[0])
    return status

def beta_inc_lower_ok(a, b, x):
    return 1 if ((b <= 1.0 or b * x <= 0.7) and x <= 0.7 or x * (a + b + 2.0) < a + 1.0) or b <= 1.0 else 0

def beta_inc_IJ(a, b, x, I, J):
    yd = gsl_dd_two_sum(1.0, -x)
    y = yd.hi
    lnx = _log(x)
    lny = gsl_sf_log1p(-x)
    xd = gsl_dd()
    v = [0.0]
    e = [0.0]
    xd.hi = x
    xd.lo = 0.0
    direct_I = x * (a + b) <= a
    if (direct_I and (not beta_inc_lower_ok(a, b, x))) and beta_inc_lower_ok(b, a, y):
        direct_I = 0
    elif (not direct_I and (not beta_inc_lower_ok(b, a, y))) and beta_inc_lower_ok(a, b, x):
        direct_I = 1
    if direct_I:
        status = beta_inc_lower(a, b, xd, yd, lny, (v, 0), (e, 0))
    else:
        status = beta_inc_lower(b, a, yd, xd, lnx, (v, 0), (e, 0))
    if v[0] > 0.9 and (beta_inc_lower_ok(b, a, y) if direct_I else beta_inc_lower_ok(a, b, x)):
        direct_I = 0 if direct_I else 1
        if direct_I:
            status = beta_inc_lower(a, b, xd, yd, lny, (v, 0), (e, 0))
        else:
            status = beta_inc_lower(b, a, yd, xd, lnx, (v, 0), (e, 0))
    if direct_I:
        I.val = v[0]
        I.err = e[0]
        J.val = 1.0 - v[0]
        J.err = e[0] + 2.220446049250313e-16 * abs(J.val)
    else:
        J.val = v[0]
        J.err = e[0]
        I.val = 1.0 - v[0]
        I.err = e[0] + 2.220446049250313e-16 * abs(I.val)
    return status

def beta_inc_nonpositive(a, b, x, result):
    f = gsl_sf_result_struct()
    beta = gsl_sf_result_struct()
    stat_f = gsl_sf_hyperg_2F1_e(a, 1.0 - b, a + 1.0, x, f)
    stat_beta = gsl_sf_beta_e(a, b, beta)
    prefactor = _pow(x, a) / a if a else _fdiv(_pow(x, a), a)
    result.val = prefactor * f.val / beta.val if beta.val else _fdiv(prefactor * f.val, beta.val)
    result.err = _fdiv(abs(prefactor) * f.err, abs(beta.val)) + abs(result.val / beta.val if beta.val else _fdiv(result.val, beta.val)) * beta.err
    stat = stat_f if stat_f != 0 else stat_beta if stat_beta != 0 else 0
    return stat

def beta_inc_impl(a, b, x, want_Q, result):
    if x < 0.0 or x > 1.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif (isnegint(a) or isnegint(b)) or isnegint(a + b):
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif x == 0.0:
        result.val = 1.0 if want_Q else 0.0
        result.err = 0.0
        return 0
    elif x == 1.0:
        result.val = 0.0 if want_Q else 1.0
        result.err = 0.0
        return 0
    elif a <= 0.0 or b <= 0.0:
        stat = beta_inc_nonpositive(a, b, x, result)
        if want_Q:
            result.val = 1.0 - result.val
            result.err += 2.220446049250313e-16 * abs(result.val)
        return stat
    elif a == b and x == 0.5:
        result.val = 0.5
        result.err = 0.0
        return 0
    else:
        I = gsl_sf_result_struct()
        J = gsl_sf_result_struct()
        stat = beta_inc_IJ(a, b, x, I, J)
        result._set(J.copy() if want_Q else I.copy())
        if stat == 11:
            gsl_error('too many iterations', 11)
            return 11
        result.err += 1e-323
        return 0

def gsl_sf_beta_inc_e(a, b, x, result):
    return beta_inc_impl(a, b, x, 0, result)

def gsl_sf_beta_inc_Q_e(a, b, x, result):
    return beta_inc_impl(a, b, x, 1, result)

def gsl_sf_beta_inc(a, b, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_beta_inc_e(a, b, x, result)
    if status != 0:
        gsl_error('gsl_sf_beta_inc_e (a, b, x, &result)', status)
        return result.val
    return result.val

def gsl_sf_beta_inc_Q(a, b, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_beta_inc_Q_e(a, b, x, result)
    if status != 0:
        gsl_error('gsl_sf_beta_inc_Q_e (a, b, x, &result)', status)
        return result.val
    return result.val
from ...dd.dd import gsl_dd_add, gsl_dd_add_d, gsl_dd_div_d, gsl_dd_exp, gsl_dd_log, gsl_dd_log1p, gsl_dd_log1pmx, gsl_dd_mul_d, gsl_dd_sub, gsl_dd_two_sum
from ..._err import gsl_error
from ...specfunc.gamma_.beta import gsl_sf_beta_e
from ...specfunc.gamma_.gamma_inc import gsl_sf_gamma_inc_Q_e
from ...specfunc.gamma_.gamma import gsl_sf_gammastar
from ...specfunc.hyperg_.hyperg_2F1 import gsl_sf_hyperg_2F1_e
from ...specfunc.gamma_.lngamma import gsl_sf_lngamma
from ...specfunc.log_.log1p import gsl_sf_log1p
