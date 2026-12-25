"""beta

(C) Copyright John Maddock 2006.
(C) Copyright Matt Borland 2024.

Translated from boost/math/special_functions/beta.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isfinite, _isinf, _isnan

def beta_imp(a, b):
    if a <= 0.0:
        return _raise_domain_error('boost::math::beta<%1%>(%1%,%1%)', 'The arguments to the beta function must be greater than zero (got a=%1%).', a)
    if b <= 0.0:
        return _raise_domain_error('boost::math::beta<%1%>(%1%,%1%)', 'The arguments to the beta function must be greater than zero (got b=%1%).', b)
    result = 0.0
    prefix = 1.0
    c = a + b
    if c == a and b < 2.220446049250313e-16:
        return _div(1.0, b)
    elif c == b and a < 2.220446049250313e-16:
        return _div(1.0, a)
    if b == 1.0:
        return _div(1.0, a)
    elif a == 1.0:
        return _div(1.0, b)
    elif c < 2.220446049250313e-16:
        result = _div(c, a)
        result = _div(result, b)
        return result
    if a < b:
        a, b = b, a
    agh = a + lanczos13m53_g() - 0.5
    bgh = b + lanczos13m53_g() - 0.5
    cgh = c + lanczos13m53_g() - 0.5
    result = lanczos13m53_lanczos_sum_expG_scaled(a) * _div(lanczos13m53_lanczos_sum_expG_scaled(b), lanczos13m53_lanczos_sum_expG_scaled(c))
    ambh = a - 0.5 - b
    if abs(b * ambh) < cgh * 100.0 and a > 100.0:
        result *= _exp(ambh * log1p(_div(-b, cgh)))
    else:
        result *= _pow(_div(agh, cgh), a - 0.5 - b)
    if cgh > 10000000000.0:
        result *= _pow(_div(agh, cgh) * _div(bgh, cgh), b)
    else:
        result *= _pow(_div(agh * bgh, cgh * cgh), b)
    result *= _sqrt(_div(2.718281828459045, bgh))
    result *= prefix
    return result
def lbeta_imp(a, b):
    if _isnan(a) or _isnan(b):
        return _raise_domain_error('boost::math::lbeta<%1%>(%1%,%1%)', 'The arguments to the beta function must not be NaN (got %1%).', a if _isnan(a) else b)
    if a <= 0.0:
        return _raise_domain_error('boost::math::lbeta<%1%>(%1%,%1%)', 'The arguments to the beta function must be greater than zero (got a=%1%).', a)
    if b <= 0.0:
        return _raise_domain_error('boost::math::lbeta<%1%>(%1%,%1%)', 'The arguments to the beta function must be greater than zero (got b=%1%).', b)
    if _isinf(a) or _isinf(b):
        return -_raise_overflow_error('boost::math::lbeta<%1%>(%1%,%1%)', None)
    c = a + b
    if c == a and b < 2.220446049250313e-16:
        return -_log(b) - b * _log(a)
    elif c == b and a < 2.220446049250313e-16:
        return -_log(a) - a * _log(b)
    if b == 1.0:
        return -_log(a)
    elif a == 1.0:
        return -_log(b)
    elif c < 2.220446049250313e-16:
        return _log(c) - _log(a) - _log(b)
    if a < b:
        a, b = b, a
    bgh = b + lanczos13m53_g() - 0.5
    cgh = c + lanczos13m53_g() - 0.5
    result = _log(lanczos13m53_lanczos_sum_expG_scaled(a) * _div(lanczos13m53_lanczos_sum_expG_scaled(b), lanczos13m53_lanczos_sum_expG_scaled(c)))
    result += (a - 0.5) * log1p(_div(-b, cgh))
    result += b * _log(_div(bgh, cgh))
    result += (1.0 - _log(bgh))/2.0
    return result
def ibeta_power_bases(a, b, x, y, gh, agh, bgh, cgh, l1, l2):
    c = a + b
    agh_err = two_sum_error(a, gh, agh)
    bgh_err = two_sum_error(b, gh, bgh)
    cgh_err = two_sum_error(c, gh, cgh) + two_sum_error(a, b, c)
    if x <= y:
        l1[0][l1[1]] = _div(_fma(x, cgh, -agh) + (x * cgh_err - agh_err), agh)
        l2[0][l2[1]] = _div(-(_fma(x, cgh, -a) + x * cgh_err), bgh)
    else:
        l1[0][l1[1]] = _div(-(_fma(y, cgh, -b) + y * cgh_err), agh)
        l2[0][l2[1]] = _div(_fma(y, cgh, -bgh) + (y * cgh_err - bgh_err), bgh)
def ibeta_power_log_near_mean(a, b, l1, l2, gh, bgh, l_err):
    bgh_err = two_sum_error(b, gh, bgh)
    ab = a - b
    ab_err = two_sum_error(a, -b, ab)
    ph = _fma(l1, ab, 0.0)
    pl = _fma(l1, ab, -ph) + l1 * ab_err
    nh = ph - b
    nl = pl + two_sum_error(ph, -b, nh)
    wh = _div(nh, bgh)
    wl = _div(_fma(-wh, bgh, nh) + (nl - wh * bgh_err), bgh)
    lh = _fma(gh, wh, 0.0)
    ll = _fma(gh, wh, -lh) + gh * wl
    rest = ll + a * log1pmx(l1) + b * log1pmx(l2)
    l = lh + rest
    l_err[0][l_err[1]] = two_sum_error(lh, rest, l)
    return l
def ibeta_power_terms(a, b, x, y, normalised, prefix, function):
    if not normalised:
        return _pow(x, a) * _pow(y, b)
    result = 0.0
    c = a + b
    gh = lanczos13m53_g() - 0.5
    agh = a + gh
    bgh = b + gh
    cgh = c + gh
    if a < 2.2250738585072014e-308 or b < 2.2250738585072014e-308:
        result = 0.0
    else:
        result = _div(lanczos13m53_lanczos_sum_expG_scaled(c), lanczos13m53_lanczos_sum_expG_scaled(a) * lanczos13m53_lanczos_sum_expG_scaled(b))
    result *= prefix
    result *= _sqrt(bgh/2.718281828459045)
    result *= _sqrt(_div(agh, cgh))
    l1 = [0.0]
    l2 = [0.0]
    ibeta_power_bases(a, b, x, y, gh, agh, bgh, cgh, (l1, 0), (l2, 0))
    if max(abs(l1[0]), abs(l2[0])) < 0.5:
        l_err = [0.0]
        l = ibeta_power_log_near_mean(a, b, l1[0], l2[0], gh, bgh, (l_err, 0))
        if l <= log_min_value() or l >= log_max_value():
            l += l_err[0]
            l += _log(result)
            if l >= log_max_value():
                return _raise_overflow_error(function, None)
            result = _exp(l)
        else:
            result *= _exp(l)
            result = _fma(result, l_err[0], result)
    elif min(abs(l1[0]), abs(l2[0])) < 0.2:
        if l1[0] * l2[0] > 0.0 or min(a, b) < 1.0:
            if abs(l1[0]) < 0.1:
                result *= _exp(a * log1p(l1[0]))
            else:
                result *= _pow(_div(x * cgh, agh), a)
            if abs(l2[0]) < 0.1:
                result *= _exp(b * log1p(l2[0]))
            else:
                result *= _pow(_div(y * cgh, bgh), b)
        elif abs(l1[0]) < abs(l2[0]):
            l3 = a * log1p(l1[0]) + b * _log(_div(y * cgh, bgh))
            if l3 <= log_min_value() or l3 >= log_max_value():
                l3 += _log(result)
                if l3 >= log_max_value():
                    return _raise_overflow_error(function, None)
                result = _exp(l3)
            else:
                result *= _exp(l3)
        else:
            l4 = b * log1p(l2[0]) + a * _log(_div(x * cgh, agh))
            if l4 <= log_min_value() or l4 >= log_max_value():
                l4 += _log(result)
                if l4 >= log_max_value():
                    return _raise_overflow_error(function, None)
                result = _exp(l4)
            else:
                result *= _exp(l4)
    else:
        b1 = _div(x * cgh, agh)
        b2 = _div(y * cgh, bgh)
        l1[0] = a * _log(b1)
        l2[0] = b * _log(b2)
        if ((l1[0] >= log_max_value() or l1[0] <= log_min_value()) or l2[0] >= log_max_value()) or l2[0] <= log_min_value():
            if a < b:
                p1 = _pow(b2, _div(b, a))
                l3_2 = a * (_log(b1) + _log(p1)) if b1 != 0.0 and p1 != 0.0 else 1.7976931348623157e+308
                if l3_2 < log_max_value() and l3_2 > log_min_value():
                    result *= _pow(p1 * b1, a)
                else:
                    l2[0] += l1[0] + _log(result)
                    if l2[0] >= log_max_value():
                        return _raise_overflow_error(function, None)
                    result = _exp(l2[0])
            else:
                p1_2 = 0.0 if (b1 < 1.0 and b < 1.0) and 1.7976931348623157e+308 * b < a else _pow(b1, _div(a, b))
                l3_3 = (_log(p1_2) + _log(b2)) * b if p1_2 != 0.0 and b2 != 0.0 else 1.7976931348623157e+308
                if l3_3 < log_max_value() and l3_3 > log_min_value():
                    result *= _pow(p1_2 * b2, b)
                elif result != 0.0:
                    l2[0] += l1[0] + _log(result)
                    if l2[0] >= log_max_value():
                        return _raise_overflow_error(function, None)
                    result = _exp(l2[0])
        else:
            result *= _pow(b1, a) * _pow(b2, b)
    if 0.0 == result:
        if a > 1.0 and x == 0.0:
            return result
        if b > 1.0 and y == 0.0:
            return result
        return 0.0
    return result
class ibeta_series_t():
    def __init__(self, a_, b_, x_, mult):
        self.result = mult
        self.x = x_
        self.apn = a_
        self.poch = 1.0 - b_
        self.n = 1
    def __call__(self):
        r = _div(self.result, self.apn)
        self.apn += 1.0
        self.result *= _div(self.poch * self.x, float(self.n))
        self.n += 1
        self.poch += 1.0
        return r
def ibeta_series_sum(s, s0, max_iter):
    factor = 2.220446049250313e-16
    counter = max_iter[0][max_iter[1]]
    sum_ = compensated_sum(s0)
    term = 0.0
    while True:
        term = s()
        sum_.add(term)
        if not (abs(2.220446049250313e-16 * sum_.sum) < abs(term) and (counter := (counter - 1) & 0xffffffffffffffff) != 0): break
    max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - counter) & 0xffffffffffffffff
    return sum_.value()
def ibeta_series(a, b, x, s0, normalised, p_derivative, y):
    result = 0.0
    if normalised:
        c = a + b
        agh = a + lanczos13m53_g() - 0.5
        bgh = b + lanczos13m53_g() - 0.5
        cgh = c + lanczos13m53_g() - 0.5
        if a < 2.2250738585072014e-308 or b < 2.2250738585072014e-308:
            result = 0.0
        else:
            l1 = lanczos13m53_lanczos_sum_expG_scaled(c)
            l2 = lanczos13m53_lanczos_sum_expG_scaled(a)
            l3 = lanczos13m53_lanczos_sum_expG_scaled(b)
            if (l2 > 1.0 and l3 > 1.0) and _div(1.7976931348623157e+308, l2) < l3:
                result = _div(_div(l1, l2), l3)
            else:
                result = _div(l1, l2 * l3)
        if not _isfinite(result):
            result = 0.0
        l1_2 = _log(_div(cgh, bgh)) * (b - 0.5)
        l2_2 = _log(_div(x * cgh, agh)) * a
        if ((l1_2 > log_min_value() and l1_2 < log_max_value()) and l2_2 > log_min_value()) and l2_2 < log_max_value():
            if a * b < bgh * 10.0:
                result *= _exp((b - 0.5) * log1p(_div(a, bgh)))
            else:
                result *= _pow(_div(cgh, bgh), b - 0.5)
            result *= _pow(_div(x * cgh, agh), a)
            result *= _sqrt(agh/2.718281828459045)
            if p_derivative is not None:
                p_derivative[0][p_derivative[1]] = result * _pow(y, b)
        else:
            if result != 0.0:
                result = _log(result) + l1_2 + l2_2 + (_log(agh) - 1.0)/2.0
                if p_derivative is not None:
                    p_derivative[0][p_derivative[1]] = _exp(result + b * _log(y))
                result = _exp(result)
    else:
        result = _pow(x, a)
    if result < 2.2250738585072014e-308:
        return s0
    s = ibeta_series_t(a, b, x, result)
    max_iter = [1000000]
    result = ibeta_series_sum(s, s0, (max_iter, 0))
    check_series_iterations('boost::math::ibeta<%1%>(%1%, %1%, %1%) in ibeta_series (with lanczos)', max_iter[0])
    return result
class ibeta_fraction2_t():
    def __init__(self, a_, b_, x_, y_):
        self.a = a_
        self.b = b_
        self.x = x_
        self.y = y_
        self.m = 0
    def __call__(self):
        return self.term(_postinc((self.__dict__, 'm'), 1))
    def term(self, n):
        denom = self.a + float(2 * n) - 1.0
        aN = _div(float(n) * (self.a + float(n) - 1.0), denom) * _div(self.a + self.b + float(n) - 1.0, denom) * (self.b - float(n)) * self.x * self.x
        bN = float(n)
        bN += _div(float(n) * (self.b - float(n)) * self.x, self.a + float(2 * n) - 1.0)
        bN += _div((self.a + float(n)) * (self.a * self.y - self.b * self.x + 1.0 + float(n) * (2.0 - self.x)), self.a + float(2 * n) + 1.0)
        return [aN, bN]
def ibeta_fraction2_value(a, b, x, y, max_terms):
    f = ibeta_fraction2_t(a, b, x, y)
    limit = max_terms[0][max_terms[1]]
    fract = continued_fraction_b_4(f, 2.220446049250313e-16, max_terms)
    if max_terms[0][max_terms[1]] < limit//2:
        terms = 2 * max_terms[0][max_terms[1]]
        tail = 0.0
        for m in range(terms, 0, -1):
            t = f.term(_s32(m))
            tail = _div(t[0], t[1] + tail)
        refined = f.term(0)[1] + tail
        if _isfinite(refined):
            fract = refined
    return fract
def ibeta_fraction2(a, b, x, y, normalised, p_derivative):
    result = ibeta_power_terms(a, b, x, y, normalised, 1.0, 'boost::math::ibeta<%1%>(%1%, %1%, %1%)')
    if p_derivative is not None:
        p_derivative[0][p_derivative[1]] = result
    if result == 0.0:
        return result
    max_terms = [1000000]
    fract = ibeta_fraction2_value(a, b, x, y, (max_terms, 0))
    check_series_iterations('boost::math::ibeta', max_terms[0])
    return _div(result, fract)
def ibeta_series_complement(a, b, x, normalised, p_derivative, y):
    s = ibeta_series(a, b, x, 0.0, normalised, p_derivative, y)
    if (normalised and s > 0.5) and x >= 0.019999999552965164:
        return ibeta_fraction2(b, a, y, x, True, None)
    return (1.0 if normalised else beta_4(a, b)) - s
def ibeta_a_step(a, b, x, y, k, normalised, p_derivative):
    prefix = ibeta_power_terms(a, b, x, y, normalised, 1.0, 'boost::math::ibeta<%1%>(%1%, %1%, %1%)')
    if p_derivative is not None:
        p_derivative[0][p_derivative[1]] = prefix
    prefix = _div(prefix, a)
    if prefix == 0.0:
        return prefix
    sum_ = 1.0
    term = 1.0
    for i in range(k - 1):
        term *= _div((a + b + float(i)) * x, a + float(i) + 1.0)
        sum_ += term
    prefix *= sum_
    return prefix
def rising_factorial_ratio(a, b, k):
    result = 1.0
    for i in range(k):
        result *= _div(a + float(i), b + float(i))
    return result
def beta_small_b_large_a_series(a, b, x, y, s0, mult, normalised):
    bm1 = b - 1.0
    t = a + bm1/2.0
    lx = 0.0
    u = 0.0
    if y < 0.35:
        lx = log1p(-y)
    else:
        lx = _log(x)
    u = -t * lx
    prefix = 0.0
    h = regularised_gamma_prefix(b, u)
    if h <= 2.2250738585072014e-308:
        return s0
    if normalised:
        prefix = _div(h, tgamma_delta_ratio(a, b))
        prefix = _div(prefix, _pow(t, b))
    else:
        prefix = _div(full_igamma_prefix(b, u), _pow(t, b))
    prefix *= mult
    p = [1.0] + [0.0]*29
    j = _div(gamma_q(b, u), h)
    sum_ = compensated_sum(s0)
    sum_.add(prefix * j)
    tnp1 = 1
    lx2 = lx/2.0
    lx2 *= lx2
    lxp = 1.0
    t4 = 4.0 * t * t
    b2n = b
    for n in range(1, 30):
        tnp1 = tnp1 + 2
        p[n] = 0.0
        mbn = b - float(n)
        tmp1 = 3
        for m in range(1, n):
            mbn = float(m) * b - float(n)
            p[n] += _div(mbn * p[n - m], unchecked_factorial(tmp1))
            tmp1 = tmp1 + 2
        p[n] = _div(p[n], float(n))
        p[n] += _div(bm1, unchecked_factorial(tnp1))
        j = _div(b2n * (b2n + 1.0) * j + (u + b2n + 1.0) * lxp, t4)
        lxp *= lx2
        b2n += 2.0
        r = prefix * p[n] * j
        sum_.add(r)
        if abs(r/2.220446049250313e-16) < abs(sum_.sum):
            break
    return sum_.value()
def binomial_ccdf(n, k, x, y):
    result = _exp(n * log1p(-y)) if y < 0.5 else _pow(x, n)
    if result > 2.2250738585072014e-308:
        term = result
        i = itrunc_3(n - 1.0) & 0xffffffff
        while float(i) > k:
            term *= _div(float(i + 1) * y, (n - float(i)) * x)
            result += term
            i = (i - 1) & 0xffffffff
    else:
        start = itrunc_3(n * x)
        if float(start) <= k + 1.0:
            start = itrunc_3(k + 2.0)
        binomial_term = (lambda i2: _pow(x, float(i2//2)) * (_pow(y, n - float(i2)) * binomial_coefficient(itrunc_3(n) & 0xffffffff, i2)) * _pow(x, float((i2 - i2//2) & 0xffffffff)))
        result = binomial_term(start & 0xffffffff)
        if result == 0.0:
            i2 = itrunc_3(n) & 0xffffffff
            while float(i2) > k:
                result += binomial_term(i2)
                i2 = (i2 - 1) & 0xffffffff
        else:
            term2 = result
            start_term = result
            i3 = (start - 1) & 0xffffffff
            while float(i3) > k:
                term2 *= _div(float(i3 + 1) * y, (n - float(i3)) * x)
                result += term2
                i3 = (i3 - 1) & 0xffffffff
            term2 = start_term
            i4 = (start + 1) & 0xffffffff
            while float(i4) <= n:
                term2 *= _div((n - float(i4) + 1.0) * x, float(i4) * y)
                result += term2
                i4 += 1
    return result
def ibeta_large_ab(a, b, x, y, invert, normalised):
    x0 = _div(a, a + b)
    y0 = _div(b, a + b)
    nu = 0.0
    for i in range(2, 5):
        nu += _div(_pow(x - x0, i), float(i)) * (_pow(x0, -(i - 1)) - _pow(x0 - 1.0, -(i - 1))) * _pow(-1, i + 1)
    remainder = _pow(x - x0, 5)/5.0 * (_pow(x0, -4) - _pow(x0 - 1.0, 4))
    if remainder >= 0.0001220703125:
        nu = x0 * _log(_div(x, x0)) + y0 * _log(_div(y, y0))
    if (nu > 0.0 or x == x0) or y == y0:
        nu = 0.0
    nu = _sqrt(-2.0 * nu)
    if nu != 0.0 and _div(nu, x - x0) < 0.0:
        nu = -nu
    mul = 1.0
    if not normalised:
        mul = beta_4(a, b)
    return mul * ((1.0 + erf(-nu * _sqrt((a + b)/2.0)))/2.0 if invert else erfc(-nu * _sqrt((a + b)/2.0))/2.0)
def ibeta_imp(a, b, x, inv, normalised, p_derivative):
    function = 'boost::math::ibeta<%1%>(%1%, %1%, %1%)'
    invert = inv
    fract = 0.0
    y = 1.0 - x
    if not _isfinite(a):
        return _raise_domain_error(function, 'The argument a to the incomplete beta function must be finite (got a=%1%).', a)
    if not _isfinite(b):
        return _raise_domain_error(function, 'The argument b to the incomplete beta function must be finite (got b=%1%).', b)
    if not (0.0 <= x and x <= 1.0):
        return _raise_domain_error(function, 'The argument x to the incomplete beta function must be in [0,1] (got x=%1%).', x)
    if p_derivative is not None:
        p_derivative[0][p_derivative[1]] = -1.0
    if normalised:
        if a < 0.0:
            return _raise_domain_error(function, 'The argument a to the incomplete beta function must be >= zero (got a=%1%).', a)
        if b < 0.0:
            return _raise_domain_error(function, 'The argument b to the incomplete beta function must be >= zero (got b=%1%).', b)
        if a == 0.0:
            if b == 0.0:
                return _raise_domain_error(function, 'The arguments a and b to the incomplete beta function cannot both be zero, with x=%1%.', x)
            if b > 0.0:
                return float(0 if inv else 1)
        elif b == 0.0:
            if a > 0.0:
                return float(1 if inv else 0)
    else:
        if a <= 0.0:
            return _raise_domain_error(function, 'The argument a to the incomplete beta function must be greater than zero (got a=%1%).', a)
        if b <= 0.0:
            return _raise_domain_error(function, 'The argument b to the incomplete beta function must be greater than zero (got b=%1%).', b)
    if x == 0.0:
        if p_derivative is not None:
            p_derivative[0][p_derivative[1]] = 1.0 if a == 1.0 else (8.988465674311579e+307 if a < 1.0 else 4.450147717014403e-308)
        return (1.0 if normalised else beta_4(a, b)) if invert else 0.0
    if x == 1.0:
        if p_derivative is not None:
            p_derivative[0][p_derivative[1]] = 1.0 if b == 1.0 else (8.988465674311579e+307 if b < 1.0 else 4.450147717014403e-308)
        return (1.0 if normalised else beta_4(a, b)) if int(invert) == 0 else 0.0
    if a == 0.5 and b == 0.5:
        if p_derivative is not None:
            p_derivative[0][p_derivative[1]] = _div(1.0, 3.141592653589793 * _sqrt(y * x))
        p = 0.0
        if invert:
            p = _asin(_sqrt(y))/1.5707963267948966 if y < 0.75 else 1.0 - _asin(_sqrt(x))/1.5707963267948966
        else:
            p = 1.0 - _asin(_sqrt(y))/1.5707963267948966 if x > 0.75 else _asin(_sqrt(x))/1.5707963267948966
        if not normalised:
            p *= 3.141592653589793
        return p
    if a == 1.0:
        a, b = b, a
        x, y = y, x
        invert = not invert
    if b == 1.0:
        if a == 1.0:
            if p_derivative is not None:
                p_derivative[0][p_derivative[1]] = 1.0
            return y if invert else x
        if p_derivative is not None:
            p_derivative[0][p_derivative[1]] = a * _exp((a - 1.0) * log1p(-y)) if y < 0.5 else a * _pow(x, a - 1.0)
        p2 = 0.0
        if y < 0.5:
            p2 = -expm1(a * log1p(-y)) if invert else _exp(a * log1p(-y))
        else:
            p2 = -powm1_2(x, a) if invert else _pow(x, a)
        if not normalised:
            p2 = _div(p2, a)
        return p2
    if min(a, b) <= 1.0:
        if x > 0.5:
            a, b = b, a
            x, y = y, x
            invert = not invert
        if max(a, b) <= 1.0:
            if a >= min(0.2, b) or _pow(x, a) <= 0.9:
                if not invert:
                    fract = ibeta_series(a, b, x, 0.0, normalised, p_derivative, y)
                else:
                    invert = False
                    fract = ibeta_series_complement(a, b, x, normalised, p_derivative, y)
            else:
                a, b = b, a
                x, y = y, x
                invert = not invert
                if y >= 0.3:
                    if not invert:
                        fract = ibeta_series(a, b, x, 0.0, normalised, p_derivative, y)
                    else:
                        invert = False
                        fract = ibeta_series_complement(a, b, x, normalised, p_derivative, y)
                else:
                    prefix = 0.0
                    if not normalised:
                        prefix = rising_factorial_ratio(a + b, a, 20)
                    else:
                        prefix = 1.0
                    fract = ibeta_a_step(a, b, x, y, 20, normalised, p_derivative)
                    if not invert:
                        fract = beta_small_b_large_a_series(a + 20.0, b, x, y, fract, prefix, normalised)
                    else:
                        fract -= 1.0 if normalised else beta_4(a, b)
                        invert = False
                        fract = -beta_small_b_large_a_series(a + 20.0, b, x, y, fract, prefix, normalised)
        else:
            if b <= 1.0 or (x < 0.1 and _pow(b * x, a) <= 0.7):
                if not invert:
                    fract = ibeta_series(a, b, x, 0.0, normalised, p_derivative, y)
                else:
                    invert = False
                    fract = ibeta_series_complement(a, b, x, normalised, p_derivative, y)
            else:
                a, b = b, a
                x, y = y, x
                invert = not invert
                if y >= 0.3:
                    if not invert:
                        fract = ibeta_series(a, b, x, 0.0, normalised, p_derivative, y)
                    else:
                        invert = False
                        fract = ibeta_series_complement(a, b, x, normalised, p_derivative, y)
                elif a >= 15.0:
                    if not invert:
                        fract = beta_small_b_large_a_series(a, b, x, y, 0.0, 1.0, normalised)
                    else:
                        fract = -(1.0 if normalised else beta_4(a, b))
                        invert = False
                        fract = -beta_small_b_large_a_series(a, b, x, y, fract, 1.0, normalised)
                else:
                    prefix2 = 0.0
                    if not normalised:
                        prefix2 = rising_factorial_ratio(a + b, a, 20)
                    else:
                        prefix2 = 1.0
                    fract = ibeta_a_step(a, b, x, y, 20, normalised, p_derivative)
                    if not invert:
                        fract = beta_small_b_large_a_series(a + 20.0, b, x, y, fract, prefix2, normalised)
                    else:
                        fract -= 1.0 if normalised else beta_4(a, b)
                        invert = False
                        fract = -beta_small_b_large_a_series(a + 20.0, b, x, y, fract, prefix2, normalised)
    else:
        lambda_ = 0.0
        if a < b:
            lambda_ = a - (a + b) * x
        else:
            lambda_ = (a + b) * y - b
        if lambda_ < 0.0:
            a, b = b, a
            x, y = y, x
            invert = not invert
        if b < 40.0:
            if ((_floor(a) == a and _floor(b) == b) and a < 2147483547.0) and y != 1.0:
                k = a - 1.0
                n = b + k
                fract = binomial_ccdf(n, k, x, y)
                if not normalised:
                    fract *= beta_4(a, b)
            elif b * x <= 0.7:
                if not invert:
                    fract = ibeta_series(a, b, x, 0.0, normalised, p_derivative, y)
                else:
                    fract = -(1.0 if normalised else beta_4(a, b))
                    invert = False
                    fract = -ibeta_series(a, b, x, fract, normalised, p_derivative, y)
            elif ((a <= 15.0 and normalised) and False) and True:
                n2 = itrunc(_floor(b))
                bbar = b - float(n2)
                if bbar <= 0.0:
                    n2 -= 1
                    bbar += 1.0
                fract = ibeta_a_step(bbar, a, y, x, n2, normalised, None)
                fract += ibeta_a_step(a, bbar, x, y, 20, normalised, None)
                if invert:
                    fract -= 1.0
                fract = beta_small_b_large_a_series(a + 20.0, bbar, x, y, fract, 1.0, normalised)
                if invert:
                    fract = -fract
                    invert = False
            else:
                fract = ibeta_fraction2(a, b, x, y, normalised, p_derivative)
        else:
            ma = max(a, b)
            saddle = _div(ma, a + b)
            if (ma > 45035995136.0 and abs(saddle - x) < 1e-12) and 1.0 - saddle > 0.125:
                fract = ibeta_large_ab(a, b, x, y, invert, normalised)
                invert = False
            else:
                local_result = ibeta_power_terms(a, b, x, y, normalised, 1.0, 'boost::math::ibeta<%1%>(%1%, %1%, %1%)')
                if p_derivative is not None:
                    p_derivative[0][p_derivative[1]] = local_result
                if local_result != 0.0:
                    max_terms = [1000000]
                    local_fract = ibeta_fraction2_value(a, b, x, y, (max_terms, 0))
                    if max_terms[0] >= 1000000:
                        fract = ibeta_large_ab(a, b, x, y, invert, normalised)
                        invert = False
                    else:
                        fract = _div(local_result, local_fract)
                else:
                    fract = 0.0
    if p_derivative is not None:
        if p_derivative[0][p_derivative[1]] < 0.0:
            p_derivative[0][p_derivative[1]] = ibeta_power_terms(a, b, x, y, True, 1.0, 'boost::math::ibeta<%1%>(%1%, %1%, %1%)')
        div = y * x
        if p_derivative[0][p_derivative[1]] != 0.0:
            if 1.7976931348623157e+308 * div < p_derivative[0][p_derivative[1]]:
                p_derivative[0][p_derivative[1]] = 8.988465674311579e+307
            else:
                p_derivative[0][p_derivative[1]] = _div(p_derivative[0][p_derivative[1]], div)
    return (1.0 if normalised else beta_4(a, b)) - fract if invert else fract
def log_ibeta_power_terms(a, b, x, y):
    c = a + b
    gh = lanczos13m53_g() - 0.5
    agh = a + gh
    bgh = b + gh
    cgh = c + gh
    result = _log(_div(lanczos13m53_lanczos_sum_expG_scaled(c), lanczos13m53_lanczos_sum_expG_scaled(a) * lanczos13m53_lanczos_sum_expG_scaled(b)))
    result += (_log(bgh) - 1.0 + _log(_div(agh, cgh)))/2.0
    l1 = [0.0]
    l2 = [0.0]
    ibeta_power_bases(a, b, x, y, gh, agh, bgh, cgh, (l1, 0), (l2, 0))
    if max(abs(l1[0]), abs(l2[0])) < 0.5:
        l_err = [0.0]
        l = ibeta_power_log_near_mean(a, b, l1[0], l2[0], gh, bgh, (l_err, 0))
        result += l + l_err[0]
    elif min(abs(l1[0]), abs(l2[0])) < 0.2:
        if l1[0] * l2[0] > 0.0 or min(a, b) < 1.0:
            result += a * log1p(l1[0]) if abs(l1[0]) < 0.1 else a * _log(_div(x * cgh, agh))
            result += b * log1p(l2[0]) if abs(l2[0]) < 0.1 else b * _log(_div(y * cgh, bgh))
        elif abs(l1[0]) < abs(l2[0]):
            result += a * log1p(l1[0]) + b * _log(_div(y * cgh, bgh))
        else:
            result += b * log1p(l2[0]) + a * _log(_div(x * cgh, agh))
    else:
        result += a * _log(_div(x * cgh, agh)) + b * _log(_div(y * cgh, bgh))
    return result
def libeta_imp(a, b, x, invert):
    function = 'boost::math::libetac<%1%>(%1%, %1%, %1%)' if invert else 'boost::math::libeta<%1%>(%1%, %1%, %1%)'
    if not _isfinite(a):
        return _raise_domain_error(function, 'The argument a to the incomplete beta function must be finite (got a=%1%).', a)
    if not _isfinite(b):
        return _raise_domain_error(function, 'The argument b to the incomplete beta function must be finite (got b=%1%).', b)
    if not (0.0 <= x and x <= 1.0):
        return _raise_domain_error(function, 'The argument x to the incomplete beta function must be in [0,1] (got x=%1%).', x)
    if a < 0.0:
        return _raise_domain_error(function, 'The argument a to the incomplete beta function must be >= zero (got a=%1%).', a)
    if b < 0.0:
        return _raise_domain_error(function, 'The argument b to the incomplete beta function must be >= zero (got b=%1%).', b)
    if a == 0.0 and b == 0.0:
        return _raise_domain_error(function, 'The arguments a and b to the incomplete beta function cannot both be zero, with x=%1%.', x)
    p_is_zero = b == 0.0 or (a != 0.0 and x == 0.0)
    q_is_zero = a == 0.0 or (b != 0.0 and x == 1.0)
    target_is_zero = q_is_zero if invert else p_is_zero
    if target_is_zero:
        return -_raise_overflow_error(function, None)
    target_likely_small = int(x * (a + b) <= a) != int(invert)
    if not target_likely_small:
        other = ibeta_imp(a, b, x, not invert, True, None)
        if other <= 0.5:
            return log1p(-other)
    target = ibeta_imp(a, b, x, invert, True, None)
    if target > 0.5:
        return log1p(-ibeta_imp(a, b, x, not invert, True, None))
    if target >= 2.2250738585072014e-308:
        return _log(target)
    y = 1.0 - x
    if invert:
        a, b = b, a
        x, y = y, x
    if a == 1.0:
        return _log(b) + _log(-log1p(-x))
    max_terms = [1000000]
    fract = ibeta_fraction2_value(a, b, x, y, (max_terms, 0))
    check_series_iterations(function, max_terms[0])
    return log_ibeta_power_terms(a, b, x, y) - _log(fract)
def ibeta_imp_2(a, b, x, inv, normalised):
    return ibeta_imp(a, b, x, inv, normalised, None)
def ibeta_derivative_imp(a, b, x):
    function = 'ibeta_derivative<%1%>(%1%,%1%,%1%)'
    if not _isfinite(a):
        return _raise_domain_error(function, 'The argument a to the incomplete beta function must be finite (got a=%1%).', a)
    if not _isfinite(b):
        return _raise_domain_error(function, 'The argument b to the incomplete beta function must be finite (got b=%1%).', b)
    if not (0.0 <= x and x <= 1.0):
        return _raise_domain_error(function, 'The argument x to the incomplete beta function must be in [0,1] (got x=%1%).', x)
    if a <= 0.0:
        return _raise_domain_error(function, 'The argument a to the incomplete beta function must be greater than zero (got a=%1%).', a)
    if b <= 0.0:
        return _raise_domain_error(function, 'The argument b to the incomplete beta function must be greater than zero (got b=%1%).', b)
    if x == 0.0:
        return 0.0 if a > 1.0 else (_div(1.0, beta_4(a, b)) if a == 1.0 else _raise_overflow_error(function, None))
    elif x == 1.0:
        return 0.0 if b > 1.0 else (_div(1.0, beta_4(a, b)) if b == 1.0 else _raise_overflow_error(function, None))
    y = (1.0 - x) * x
    f1 = 0.0
    if not _isinf(_div(1.0, y)):
        f1 = ibeta_power_terms(a, b, x, 1.0 - x, True, _div(1.0, y), function)
    else:
        return 0.0 if a > 1.0 else (_div(1.0, beta_4(a, b)) if a == 1.0 else _raise_overflow_error(function, None))
    return f1
def beta(a, b):
    return checked_narrowing_cast(beta_imp(a, b), 'boost::math::beta<%1%>(%1%,%1%)')
def beta_2(a, b, x):
    return beta_6(a, b, x)
def beta_3(a, b, arg):
    return beta_2(a, b, arg)
def beta_4(a, b):
    return beta(a, b)
def beta_5(a, b):
    return beta_4(a, b)
def lbeta(a, b):
    return checked_narrowing_cast(lbeta_imp(a, b), 'boost::math::lbeta<%1%>(%1%,%1%)')
def beta_6(a, b, x):
    return checked_narrowing_cast(ibeta_imp_2(a, b, x, False, False), 'boost::math::beta<%1%>(%1%,%1%,%1%)')
def betac(a, b, x):
    return checked_narrowing_cast(ibeta_imp_2(a, b, x, True, False), 'boost::math::betac<%1%>(%1%,%1%,%1%)')
def betac_2(a, b, x):
    return betac(a, b, x)
def ibeta(a, b, x):
    return checked_narrowing_cast(ibeta_imp_2(a, b, x, False, True), 'boost::math::ibeta<%1%>(%1%,%1%,%1%)')
def ibeta_2(a, b, x):
    return ibeta(a, b, x)
def ibetac(a, b, x):
    return checked_narrowing_cast(ibeta_imp_2(a, b, x, True, True), 'boost::math::ibetac<%1%>(%1%,%1%,%1%)')
def libeta(a, b, x):
    result = libeta_imp(a, b, x, False)
    return checked_narrowing_cast(result, 'boost::math::libeta<%1%>(%1%,%1%,%1%)')
def libetac(a, b, x):
    result = libeta_imp(a, b, x, True)
    return checked_narrowing_cast(result, 'boost::math::libetac<%1%>(%1%,%1%,%1%)')
def ibetac_2(a, b, x):
    return ibetac(a, b, x)
def ibeta_derivative(a, b, x):
    return checked_narrowing_cast(ibeta_derivative_imp(a, b, x), 'boost::math::ibeta_derivative<%1%>(%1%,%1%,%1%)')
def ibeta_derivative_2(a, b, x):
    return ibeta_derivative(a, b, x)

# names of other modules; imported last because the modules refer to each other
from ..policies.error_handling import check_series_iterations, checked_narrowing_cast
from ..special_functions.binomial import binomial_coefficient
from ..special_functions.detail.unchecked_factorial import unchecked_factorial
from ..special_functions.erf import erf, erfc
from ..special_functions.expm1 import expm1
from ..special_functions.gamma import full_igamma_prefix, gamma_q, regularised_gamma_prefix, tgamma_delta_ratio
from ..special_functions.lanczos import lanczos13m53_g, lanczos13m53_lanczos_sum_expG_scaled
from ..special_functions.log1p import log1p, log1pmx
from ..special_functions.powm1 import powm1_2
from ..special_functions.trunc import itrunc, itrunc_3
from ..tools.compensated_arithmetic import compensated_sum, two_sum_error
from ..tools.fraction import continued_fraction_b_4
from ..tools.precision import log_max_value, log_min_value
