"""Translated from specfunc/gamma/beta.c of the GNU Scientific Library 2.9.
Copyright (C) 2026 Patrick Alken
GNU General Public License, version 3 or later.
"""
from ..._rt import _ceil, _exp, _fdiv, _floor, _inf, _int, _log, _nan, _pow, _sqrt
from ..._types import gsl_dd, gsl_sf_result_struct
_gamma_stirling_delta_c = [0.08333333333333333, -0.002777777777777778, 0.0007936507936507937, -0.0005952380952380953, 0.0008417508417508417, -0.0019175269175269176, 0.00641025641025641, -0.029550653594771242, 0.17964437236883057, -1.3924322169059011, 13.402864044168393]

def gamma_stirling_delta(x):
    z = _fdiv(1.0, x * x)
    p = _gamma_stirling_delta_c[10]
    for k in range(9, 0 - 1, -1):
        p = p * z + _gamma_stirling_delta_c[k]
    return p / x if x else _fdiv(p, x)

def gamma_div_rem(x, a, q):
    p = gsl_dd_two_prod(q, a)
    return x - p.hi - p.lo

def gamma_pow_exp_scaled(a, x, d, s, m_out, dm_out, k_out):
    q = x / a if a else _fdiv(x, a)
    base = q
    dm = 0.0
    eb = 0
    e = [0]
    p = gsl_dd()
    m_out[0][m_out[1]] = 0.0
    dm_out[0][dm_out[1]] = 0.0
    k_out[0][k_out[1]] = 0
    if not a < 1e+20 or not abs(d) <= 1000000.0:
        return 1 if (d < -1000000.0 and a < 1e+20) and a * _log(q) + d < -794.4400719213812 else 0
    m = _pow(base, a)
    if (not (m > 1e-300 and m < 1e+280) and a == _floor(a)) and a <= 1000000.0:
        base = gsl_frexp(q, (e, 0))
        if base < 0.7071067811865476:
            base *= 2.0
            e[0] -= 1
        eb = e[0] * _int(a)
        m = _pow(base, a)
    if not (m > 1e-300 and m < 1e+280):
        h = _pow(base, 0.5 * a)
        if h > 1e-280 and h < 1e+280:
            f = gsl_frexp(h, (e, 0))
            f2 = gsl_dd_two_prod(f, f)
            m = f2.hi
            dm = f2.lo / m if m else _fdiv(f2.lo, m)
            eb += 2 * e[0]
        else:
            return a * _log(q) + d + s < -794.4400719213812
    k = _floor(d / 0.6931471805599453 + 0.5)
    t = d - k * 0.6931471803691238 - k * 1.9082149292705877e-10 + ((gamma_div_rem(x, a, q) / q if q else _fdiv(gamma_div_rem(x, a, q), q)) + s)
    p = gsl_dd_two_prod(m, _exp(t))
    m_out[0][m_out[1]] = p.hi
    dm_out[0][dm_out[1]] = dm + (p.lo / p.hi if p.hi else _fdiv(p.lo, p.hi))
    k_out[0][k_out[1]] = _int(k + float(eb))
    return 1

def gsl_sf_beta_e(a0, b0, result):
    a = a0 if a0 < b0 else b0
    b = a0 if a0 > b0 else b0
    if beta_isnonposint(a) or beta_isnonposint(b):
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif a > 0.0:
        v = beta_pos(a, b)
        rel = 6.0
    else:
        one = gsl_dd(1.0, 0.0)
        s = gsl_dd_two_sum(a, b)
        ad = gsl_dd()
        bd = gsl_dd()
        if s.lo == 0.0 and beta_isnonposint(s.hi):
            result.val = 0.0
            result.err = 0.0
            return 0
        ad.hi = a
        ad.lo = 0.0
        bd.hi = b
        bd.lo = 0.0
        if b > 0.0 and (s.hi > 0.0 or (s.hi == 0.0 and s.lo > 0.0)):
            v = _fdiv(3.141592653589793, b * beta_sin_pi(ad) * beta_pos_dd(gsl_dd_sub(one, ad), s))
        elif b > 0.0:
            v = _fdiv(beta_sin_pi(s), beta_sin_pi(ad)) * beta_pos_dd(bd, gsl_dd_sub(one, s))
        else:
            y = gsl_dd_sub(one, s)
            d = beta_sin_pi(ad) * beta_sin_pi(bd) * (y.hi + y.lo)
            v = _fdiv(3.141592653589793 * beta_sin_pi(s), d * beta_pos_dd(gsl_dd_sub(one, ad), gsl_dd_sub(one, bd)))
        rel = 12.0
    if not gsl_finite(v):
        result.val = _inf
        result.err = _inf
        gsl_error('overflow', 16)
        return 16
    elif abs(v) < 2.2250738585072014e-308:
        result.val = 0.0
        result.err = 2.2250738585072014e-308
        gsl_error('underflow', 15)
        return 15
    result.val = v
    result.err = rel * 2.220446049250313e-16 * abs(v)
    return 0

def gsl_sf_beta(a, b):
    result = gsl_sf_result_struct()
    status = gsl_sf_beta_e(a, b, result)
    if status != 0:
        gsl_error('gsl_sf_beta_e(a, b, &result)', status)
        return result.val
    return result.val

def beta_pos(a0, b0):
    a = a0 if a0 < b0 else b0
    b = a0 if a0 > b0 else b0
    if a >= 10.0:
        return beta_pos_large(a, b)
    elif b >= 10.0:
        return beta_pos_mixed(a, b)
    else:
        return beta_pos_small(a, b)

def beta_reduce(x, xy, x0):
    n = _int(_ceil(x)) - 1 if x > 1.0 else 0
    f = gsl_dd(1.0, 0.0)
    for k in range(1, n + 1):
        num = gsl_dd()
        num.hi = x - float(k)
        num.lo = 0.0
        f = gsl_dd_mul(f, gsl_dd_div(num, gsl_dd_add_d(xy, -float(k))))
    x0[0][x0[1]] = x - float(n)
    return f.hi + f.lo

def beta_pos_small(a, b):
    ab = gsl_dd_two_sum(a, b)
    a0 = [0.0]
    b0 = [0.0]
    ab0 = gsl_dd()
    q = gsl_dd()
    fa = beta_reduce(a, ab, (a0, 0))
    ab0 = gsl_dd_two_sum(a0[0], b)
    fb = beta_reduce(b, ab0, (b0, 0))
    ab0 = gsl_dd_two_sum(a0[0], b0[0])
    e = gsl_sf_lngamma1p(a0[0]) + gsl_sf_lngamma1p(b0[0]) - gsl_sf_lngamma1p(ab0.hi)
    if ab0.lo != 0.0:
        e -= gsl_sf_psi(1.0 + ab0.hi) * ab0.lo
    one = gsl_dd(1.0, 0.0)
    ad = gsl_dd()
    bd = gsl_dd()
    ad.hi = a0[0]
    ad.lo = 0.0
    bd.hi = b0[0]
    bd.lo = 0.0
    q = gsl_dd_add(gsl_dd_div(one, ad), gsl_dd_div(one, bd))
    return fa * fb * (q.hi + q.lo) * _exp(e)

def beta_pos_mixed(a, b):
    ab = gsl_dd_two_sum(a, b)
    a0 = [0.0]
    s = gsl_dd()
    f = beta_reduce(a, ab, (a0, 0))
    s = gsl_dd_two_sum(a0[0], b)
    t = a0[0] / s.hi if s.hi else _fdiv(a0[0], s.hi)
    e = (b - 0.5) * gsl_sf_log1pmx(-t) + (a0[0] * (a0[0] + 0.5) / s.hi if s.hi else _fdiv(a0[0] * (a0[0] + 0.5), s.hi)) + (gamma_stirling_delta(b) - gamma_stirling_delta(s.hi)) - a0[0] * (s.lo / s.hi if s.hi else _fdiv(s.lo, s.hi))
    return (f / a0[0] if a0[0] else _fdiv(f, a0[0])) * (_pow(s.hi, -a0[0]) * _exp(gsl_sf_lngamma1p(a0[0]) + e))

def beta_pos_large(a, b):
    s = gsl_dd_two_sum(a, b)
    q1 = a / s.hi if s.hi else _fdiv(a, s.hi)
    q2 = b / s.hi if s.hi else _fdiv(b, s.hi)
    m1 = _pow(q1, a)
    m2 = _pow(q2, b)
    if m1 < 1e-290 or m2 < 1e-290:
        return _exp(gsl_sf_lnbeta(a, b))
    e = a * _fdiv(gamma_div_rem(a, s.hi, q1), q1 * s.hi) + b * _fdiv(gamma_div_rem(b, s.hi, q2), q2 * s.hi) - s.lo + gamma_stirling_delta(a) + (gamma_stirling_delta(b) - gamma_stirling_delta(s.hi))
    return 2.5066282746310007 * _sqrt((1.0 / a if a else _fdiv(1.0, a)) + (1.0 / b if b else _fdiv(1.0, b))) * (m1 * m2) * _exp(e)

def beta_isnonposint(x):
    return 1 if x <= 0.0 and x == _floor(x) else 0

def beta_sin_pi(x):
    v = gsl_sf_sin_pi(x.hi)
    if x.lo != 0.0:
        v += 3.141592653589793 * x.lo * gsl_sf_cos_pi(x.hi)
    return v

def beta_pos_dd(x, y):
    v = beta_pos(x.hi, y.hi)
    if x.lo != 0.0 or y.lo != 0.0:
        pxy = gsl_sf_psi(x.hi + y.hi)
        c = x.lo * (gsl_sf_psi(x.hi) - pxy) + y.lo * (gsl_sf_psi(y.hi) - pxy)
        return v * (1.0 + c)
    return v
from ...dd.dd import gsl_dd_add, gsl_dd_add_d, gsl_dd_div, gsl_dd_mul, gsl_dd_sub, gsl_dd_two_prod, gsl_dd_two_sum
from ..._err import gsl_error
from ...sys.infnan import gsl_finite
from ...sys.ldfrexp import gsl_frexp
from ...specfunc.sincos_pi import gsl_sf_cos_pi, gsl_sf_sin_pi
from ...specfunc.gamma_.lnbeta import gsl_sf_lnbeta
from ...specfunc.gamma_.lngamma import gsl_sf_lngamma1p
from ...specfunc.log_.log1pmx import gsl_sf_log1pmx
from ...specfunc.gamma_.psi import gsl_sf_psi
