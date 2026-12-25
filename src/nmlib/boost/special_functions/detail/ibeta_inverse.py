"""ibeta_inverse

Copyright John Maddock 2006.
Copyright Paul A. Bristow 2007

Translated from boost/math/special_functions/detail/ibeta_inverse.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *
from ..._own import _isfinite

co1 = [-1, -5, 5]
co2 = [1, 21, -69, 46]
co3 = [7, -2, 33, -62, 31]
co4 = [25, -52, -17, 88, -115, 46]
co5 = [7, 12, -78, 52]
co6 = [-7, 2, 183, -370, 185]
co7 = [-533, 776, -1835, 10240, -13525, 5410]
co8 = [-1579, 3747, -3372, -15821, 45588, -45213, 15071]
co9 = [449, -1259, -769, 6686, -9260, 3704]
co10 = [63149, -151557, 140052, -727469, 2239932, -2251437, 750479]
co11 = [29233, -78755, 105222, 146879, -1602610, 3195183, -2554139, 729754]
co12 = [1, -13, 13]
co13 = [1, 21, -69, 46]
class temme_root_finder():
    def __init__(self, t_, a_):
        self.t = t_
        self.a = a_
    def __call__(self, x):
        y = 1.0 - x
        f = _log(x) + self.a * _log(y) + self.t
        f1 = _div(1.0, x) - _div(self.a, y)
        return [f, f1]
def temme_method_1_ibeta_inverse(a, b, z):
    r2 = _sqrt(2.0)
    eta0 = erfc_inv(2.0 * z)
    eta0 = _div(eta0, -_sqrt(a/2.0))
    terms = [eta0] + [0.0]*3
    workspace = [0.0]*7
    B = b - a
    B_2 = B * B
    B_3 = B_2 * B
    workspace[0] = (-B * r2)/2.0
    workspace[1] = (1.0 - 2.0 * B)/8.0
    workspace[2] = -((B * r2)/48.0)
    workspace[3] = -0.005208333333333333
    workspace[4] = (-B * r2)/3840.0
    terms[1] = evaluate_polynomial((workspace, 0), eta0, 5)
    workspace[0] = (B * r2 * (3.0 * B - 2.0))/12.0
    workspace[1] = (20.0 * B_2 - 12.0 * B + 1.0)/128.0
    workspace[2] = (B * r2 * (20.0 * B - 1.0))/960.0
    workspace[3] = (16.0 * B_2 + 30.0 * B - 15.0)/4608.0
    workspace[4] = (B * r2 * (21.0 * B + 32.0))/53760.0
    workspace[5] = (-32.0 * B_2 + 63.0)/368640.0
    workspace[6] = (-B * r2 * (120.0 * B + 17.0))/25804480.0
    terms[2] = evaluate_polynomial((workspace, 0), eta0, 7)
    workspace[0] = (B * r2 * (-75.0 * B_2 + 80.0 * B - 16.0))/480.0
    workspace[1] = (-1080.0 * B_3 + 868.0 * B_2 - 90.0 * B - 45.0)/9216.0
    workspace[2] = (B * r2 * (-1190.0 * B_2 + 84.0 * B + 373.0))/53760.0
    workspace[3] = (-2240.0 * B_3 - 2508.0 * B_2 + 2100.0 * B - 165.0)/368640.0
    terms[3] = evaluate_polynomial((workspace, 0), eta0, 4)
    eta = evaluate_polynomial((terms, 0), _div(1.0, a), 4)
    eta_2 = eta * eta
    c = -_exp((-eta_2)/2.0)
    x = 0.0
    if eta_2 == 0.0:
        x = 0.5
    else:
        x = (1.0 + eta * _sqrt(_div(1.0 + c, eta_2)))/2.0
    if x < 0.0:
        x = 0.0
    elif x > 1.0:
        x = 1.0
    return x
def temme_method_2_ibeta_inverse(_a, _a2, z, r, theta):
    eta0 = erfc_inv(2.0 * z)
    eta0 = _div(eta0, -_sqrt(r/2.0))
    s = _sin(theta)
    c = _cos(theta)
    terms = [eta0] + [0.0]*3
    workspace = [0.0]*6
    sc = s * c
    sc_2 = sc * sc
    sc_3 = sc_2 * sc
    sc_4 = sc_2 * sc_2
    sc_5 = sc_2 * sc_3
    sc_6 = sc_3 * sc_3
    sc_7 = sc_4 * sc_3
    workspace[0] = _div(2.0 * s * s - 1.0, 3.0 * s * c)
    workspace[1] = _div(-evaluate_even_polynomial_2((co1, 0), s, 3), 36.0 * sc_2)
    workspace[2] = _div(evaluate_even_polynomial_2((co2, 0), s, 4), 1620.0 * sc_3)
    workspace[3] = _div(-evaluate_even_polynomial_2((co3, 0), s, 5), 6480.0 * sc_4)
    workspace[4] = _div(evaluate_even_polynomial_2((co4, 0), s, 6), 90720.0 * sc_5)
    terms[1] = evaluate_polynomial((workspace, 0), eta0, 5)
    workspace[0] = _div(-evaluate_even_polynomial_2((co5, 0), s, 4), 405.0 * sc_3)
    workspace[1] = _div(evaluate_even_polynomial_2((co6, 0), s, 5), 2592.0 * sc_4)
    workspace[2] = _div(-evaluate_even_polynomial_2((co7, 0), s, 6), 204120.0 * sc_5)
    workspace[3] = _div(-evaluate_even_polynomial_2((co8, 0), s, 7), 2099520.0 * sc_6)
    terms[2] = evaluate_polynomial((workspace, 0), eta0, 4)
    workspace[0] = _div(evaluate_even_polynomial_2((co9, 0), s, 6), 102060.0 * sc_5)
    workspace[1] = _div(-evaluate_even_polynomial_2((co10, 0), s, 7), 20995200.0 * sc_6)
    workspace[2] = _div(evaluate_even_polynomial_2((co11, 0), s, 8), 36741600.0 * sc_7)
    terms[3] = evaluate_polynomial((workspace, 0), eta0, 3)
    eta = evaluate_polynomial((terms, 0), _div(1.0, r), 4)
    x = 0.0
    s_2 = s * s
    c_2 = c * c
    alpha = _div(c, s)
    alpha *= alpha
    lu = _div(-(eta * eta), 2.0 * s_2) + _log(s_2) + _div(c_2 * _log(c_2), s_2)
    if abs(eta) < 0.7:
        workspace[0] = s * s
        workspace[1] = s * c
        workspace[2] = (1.0 - 2.0 * workspace[0])/3.0
        workspace[3] = _div(evaluate_polynomial_2((co12, 0), workspace[0], 3), 36.0 * s * c)
        workspace[4] = _div(evaluate_polynomial_2((co13, 0), workspace[0], 4), 270.0 * workspace[0] * c * c)
        x = evaluate_polynomial((workspace, 0), eta, 5)
    else:
        u = _exp(lu)
        workspace[0] = u
        workspace[1] = alpha
        workspace[2] = 0.0
        workspace[3] = (3.0 * alpha * (3.0 * alpha + 1.0))/6.0
        workspace[4] = (4.0 * alpha * (4.0 * alpha + 1.0) * (4.0 * alpha + 2.0))/24.0
        workspace[5] = (5.0 * alpha * (5.0 * alpha + 1.0) * (5.0 * alpha + 2.0) * (5.0 * alpha + 3.0))/120.0
        x = evaluate_polynomial((workspace, 0), u, 6)
        if (x - s_2) * eta < 0.0:
            x = 1.0 - x
    lower = 0.0
    upper = 0.0
    if eta < 0.0:
        lower = 0.0
        upper = s_2
    else:
        lower = s_2
        upper = 1.0
    if x < lower or x > upper:
        x = (lower + upper)/2.0
    try:
        x = newton_raphson_iterate_14(temme_root_finder(-lu, alpha), x, lower, upper, 26)
    except _evaluation_error:
        pass
    return x
def temme_method_3_ibeta_inverse(a, b, p, q):
    eta0 = 0.0
    if p < q:
        eta0 = gamma_q_inv(b, p)
    else:
        eta0 = gamma_p_inv(b, q)
    eta0 = _div(eta0, a)
    mu = _div(b, a)
    w = _sqrt(1.0 + mu)
    w_2 = w * w
    w_3 = w_2 * w
    w_4 = w_2 * w_2
    w_5 = w_3 * w_2
    w_6 = w_3 * w_3
    w_7 = w_4 * w_3
    w_8 = w_4 * w_4
    w_9 = w_5 * w_4
    w_10 = w_5 * w_5
    d = eta0 - mu
    d_2 = d * d
    d_3 = d_2 * d
    d_4 = d_2 * d_2
    w1 = w + 1.0
    w1_2 = w1 * w1
    w1_3 = w1 * w1_2
    w1_4 = w1_2 * w1_2
    e1 = _div((w + 2.0) * (w - 1.0), 3.0 * w)
    e1 += _div((w_3 + 9.0 * w_2 + 21.0 * w + 5.0) * d, 36.0 * w_2 * w1)
    e1 -= _div((w_4 - 13.0 * w_3 + 69.0 * w_2 + 167.0 * w + 46.0) * d_2, 1620.0 * w1_2 * w_3)
    e1 -= _div((7.0 * w_5 + 21.0 * w_4 + 70.0 * w_3 + 26.0 * w_2 - 93.0 * w - 31.0) * d_3, 6480.0 * w1_3 * w_4)
    e1 -= _div((75.0 * w_6 + 202.0 * w_5 + 188.0 * w_4 - 888.0 * w_3 - 1345.0 * w_2 + 118.0 * w + 138.0) * d_4, 272160.0 * w1_4 * w_5)
    e2 = _div((28.0 * w_4 + 131.0 * w_3 + 402.0 * w_2 + 581.0 * w + 208.0) * (w - 1.0), 1620.0 * w1 * w_3)
    e2 -= _div((35.0 * w_6 - 154.0 * w_5 - 623.0 * w_4 - 1636.0 * w_3 - 3983.0 * w_2 - 3514.0 * w - 925.0) * d, 12960.0 * w1_2 * w_4)
    e2 -= _div((2132.0 * w_7 + 7915.0 * w_6 + 16821.0 * w_5 + 35066.0 * w_4 + 87490.0 * w_3 + 141183.0 * w_2 + 95993.0 * w + 21640.0) * d_2, 816480.0 * w_5 * w1_3)
    e2 -= _div((11053.0 * w_8 + 53308.0 * w_7 + 117010.0 * w_6 + 163924.0 * w_5 + 116188.0 * w_4 - 258428.0 * w_3 - 677042.0 * w_2 - 481940.0 * w - 105497.0) * d_3, 14696640.0 * w1_4 * w_6)
    e3 = _div(-((3592.0 * w_7 + 8375.0 * w_6 - 1323.0 * w_5 - 29198.0 * w_4 - 89578.0 * w_3 - 154413.0 * w_2 - 116063.0 * w - 29632.0) * (w - 1.0)), 816480.0 * w_5 * w1_2)
    e3 -= _div((442043.0 * w_9 + 2054169.0 * w_8 + 3803094.0 * w_7 + 3470754.0 * w_6 + 2141568.0 * w_5 - 2393568.0 * w_4 - 19904934.0 * w_3 - 34714674.0 * w_2 - 23128299.0 * w - 5253353.0) * d, 146966400.0 * w_6 * w1_3)
    e3 -= _div((116932.0 * w_10 + 819281.0 * w_9 + 2378172.0 * w_8 + 4341330.0 * w_7 + 6806004.0 * w_6 + 10622748.0 * w_5 + 18739500.0 * w_4 + 30651894.0 * w_3 + 30869976.0 * w_2 + 15431867.0 * w + 2919016.0) * d_2, 146966400.0 * w1_4 * w_7)
    eta = eta0 + _div(e1, a) + _div(e2, a * a) + _div(e3, a * a * a)
    if eta <= 0.0:
        eta = 2.2250738585072014e-308
    u = eta - mu * _log(eta) + (1.0 + mu) * _log(1.0 + mu) - mu
    cross = _div(1.0, 1.0 + mu)
    lower = cross if eta < mu else 0.0
    upper = 1.0 if eta < mu else cross
    x = (lower + upper)/2.0
    if cross == 0.0 or cross == 1.0:
        return cross
    x = newton_raphson_iterate_14(temme_root_finder(u, mu), x, lower, upper, 26)
    return x
class ibeta_roots():
    def __init__(self, _a, _b, t, inv):
        self.a = _a
        self.b = _b
        self.target = t
        self.invert = inv
    def __call__(self, x):
        f1 = [0.0]
        y = 1.0 - x
        f = ibeta_imp(self.a, self.b, x, self.invert, True, (f1, 0)) - self.target
        if self.invert:
            f1[0] = -f1[0]
        if y == 0.0:
            y = 1.424047269444609e-306
        if x == 0.0:
            x = 1.424047269444609e-306
        f2 = f1[0] * (y * self.a - (self.b - 2.0) * x - 1.0)
        if abs(f2) < y * x * 1.7976931348623157e+308:
            f2 = _div(f2, y * x)
        if f1[0] == 0.0:
            f1[0] = float(-1 if self.invert else 1) * 2.2250738585072014e-308 * 64.0
        return [f, f1[0], f2]
def ibeta_inv_small_x_estimate(a, b, p, px):
    bet = 0.0
    try:
        bet = beta_4(a, b)
    except _overflow_error:
        return False
    if not (bet > 2.2250738585072014e-308) or not _isfinite(bet):
        return False
    x = _exp(_div(_log(p) + _log(a) + _log(bet), a))
    if not (x * (1.0 + abs(b - 1.0)) < 0.1) or not (x > 2.2250738585072014e-308):
        return False
    px[0][px[1]] = x * (1.0 + _div((b - 1.0) * x, a + 1.0))
    return True
def ibeta_inv_imp(a, b, p, q, py):
    invert = False
    if q == 0.0:
        if py is not None:
            py[0][py[1]] = 0.0
        return 1.0
    elif p == 0.0:
        if py is not None:
            py[0][py[1]] = 1.0
        return 0.0
    elif a == 1.0:
        if b == 1.0:
            if py is not None:
                py[0][py[1]] = 1.0 - p
            return p
        a, b = b, a
        p, q = q, p
        invert = True
    x = [0.0]
    y = [0.0]
    lower = 0.0
    upper = 1.0
    if a == 0.5:
        if b == 0.5:
            x[0] = _sin(p * 1.5707963267948966)
            x[0] *= x[0]
            if py is not None:
                py[0][py[1]] = _sin(q * 1.5707963267948966)
                py[0][py[1]] *= py[0][py[1]]
            return x[0]
        elif b > 0.5:
            a, b = b, a
            p, q = q, p
            invert = not invert
    if (b == 0.5 and a >= 0.5) and p != 1.0:
        x[0] = find_ibeta_inv_from_t_dist(a, p, q, (y, 0))
    elif b == 1.0:
        if p < q:
            if a > 1.0:
                x[0] = _pow(p, _div(1.0, a))
                y[0] = -expm1(_div(_log(p), a))
            else:
                x[0] = _pow(p, _div(1.0, a))
                y[0] = 1.0 - x[0]
        else:
            x[0] = _exp(_div(log1p(-q), a))
            y[0] = -expm1(_div(log1p(-q), a))
        if invert:
            x[0], y[0] = y[0], x[0]
        if py is not None:
            py[0][py[1]] = y[0]
        return x[0]
    elif a + b > 5.0:
        if p > 0.5:
            a, b = b, a
            p, q = q, p
            invert = not invert
        minv = min(a, b)
        maxv = max(a, b)
        if p < 1e-20 and ibeta_inv_small_x_estimate(a, b, p, (x, 0)):
            y[0] = 1.0 - x[0]
        elif _sqrt(minv) > maxv - minv and minv > 5.0:
            x[0] = temme_method_1_ibeta_inverse(a, b, p)
            y[0] = 1.0 - x[0]
        else:
            r = a + b
            theta = _asin(_sqrt(_div(a, r)))
            lambda_ = _div(minv, r)
            if (lambda_ >= 0.2 and lambda_ <= 0.8) and r >= 10.0:
                ppa = _pow(p, _div(1.0, a))
                if ppa < 0.0025 and a + b < 200.0:
                    x[0] = ppa * _pow(a * beta_4(a, b), _div(1.0, a))
                else:
                    x[0] = temme_method_2_ibeta_inverse(a, b, p, r, theta)
                y[0] = 1.0 - x[0]
            else:
                if a < b:
                    a, b = b, a
                    p, q = q, p
                    invert = not invert
                bet = 0.0
                if b < 2.0:
                    try:
                        bet = beta_4(a, b)
                    except _overflow_error:
                        bet = 1.7976931348623157e+308
                if bet != 0.0:
                    y[0] = _pow(b * q * bet, _div(1.0, b))
                    x[0] = 1.0 - y[0]
                else:
                    y[0] = 1.0
                if y[0] > 1e-05 and min(a, b) < 1000.0:
                    x[0] = temme_method_3_ibeta_inverse(a, b, p, q)
                    y[0] = 1.0 - x[0]
                elif y[0] > 1e-05 and min(a, b) >= 1000.0:
                    x[0] = _div(max(a, b), a + b)
                    y[0] = _div(min(a, b), a + b)
    elif a < 1.0 and b < 1.0:
        xs = _div(1.0 - a, 2.0 - a - b)
        fs = ibeta(a, b, xs) - p
        if _div(abs(fs), p) < 6.661338147750939e-16:
            py[0][py[1]] = xs if invert else 1.0 - xs
            return 1.0 - xs if invert else xs
        if fs < 0.0:
            a, b = b, a
            p, q = q, p
            invert = not invert
            xs = 1.0 - xs
        if a < 2.2250738585072014e-308 and b > 2.2250738585072014e-308:
            if py is not None:
                py[0][py[1]] = float(0 if invert else 1)
            return float(1 if invert else 0)
        bet2 = 0.0
        xg = 0.0
        overflow = False
        try:
            bet2 = beta_4(a, b)
        except _runtime_error:
            overflow = True
        if overflow or not _isfinite(bet2):
            xg = _exp(_div(lgamma_4(a + 1.0) + lgamma_4(b) - lgamma_4(a + b) + _log(p), a))
            if xg > 9007199254740992.0:
                xg = 9007199254740992.0
        else:
            xg = _pow(a * p * bet2, _div(1.0, a))
        x[0] = _div(xg, 1.0 + xg)
        y[0] = _div(1.0, 1.0 + xg)
        if x[0] > xs:
            x[0] = xs
        upper = min(xs * 1.000100016593933, 1.0)
    elif a > 1.0 and b > 1.0:
        xs2 = _div(a - 1.0, a + b - 2.0)
        xs2_2 = _div(b - 1.0, a + b - 2.0)
        ps = ibeta(a, b, xs2) - p
        if ps < 0.0:
            a, b = b, a
            p, q = q, p
            xs2, xs2_2 = xs2_2, xs2
            invert = not invert
        lx = _div(_log(p * a * beta_4(a, b)), a)
        x[0] = _exp(lx)
        y[0] = 1.0 - x[0] if x[0] < 0.9 else -expm1(lx)
        if b < a and x[0] < 0.2:
            ap1 = a - 1.0
            bm1 = b - 1.0
            a_2 = a * a
            a_3 = a * a_2
            b_2 = b * b
            terms = [0.0, 1.0] + [0.0]*3
            terms[2] = _div(bm1, ap1)
            ap1 *= ap1
            terms[3] = _div(bm1 * (3.0 * a * b + 5.0 * b + a_2 - a - 4.0), 2.0 * (a + 2.0) * ap1)
            ap1 *= a + 1.0
            terms[4] = _div(bm1 * (33.0 * a * b_2 + 31.0 * b_2 + 8.0 * a_2 * b_2 - 30.0 * a * b - 47.0 * b + 11.0 * a_2 * b + 6.0 * a_3 * b + 18.0 + 4.0 * a - a_3 + a_2 * a_2 - 10.0 * a_2), 3.0 * (a + 3.0) * (a + 2.0) * ap1)
            x[0] = evaluate_polynomial((terms, 0), x[0], 5)
        if x[0] > xs2:
            x[0] = xs2
        upper = min(xs2 * 1.000100016593933, 1.0)
    else:
        if b < a:
            a, b = b, a
            p, q = q, p
            invert = not invert
        if a < 2.2250738585072014e-308:
            if p < 1.0:
                x[0] = 1.0
                y[0] = 0.0
            else:
                x[0] = 0.0
                y[0] = 1.0
        elif _pow(p, _div(1.0, a)) < 0.5:
            try:
                x[0] = _pow(p * a * beta_4(a, b), _div(1.0, a))
                if x[0] > 1.0 or not _isfinite(x[0]):
                    x[0] = 1.0
            except _overflow_error:
                x[0] = 1.0
            if x[0] == 0.0:
                x[0] = 2.2250738585072014e-308
            y[0] = 1.0 - x[0]
        else:
            try:
                y[0] = _pow(1.0 - _pow(p, b * beta_4(a, b)), _div(1.0, b))
                if y[0] > 1.0 or not _isfinite(y[0]):
                    y[0] = 1.0
            except _overflow_error:
                y[0] = 1.0
            if y[0] == 0.0:
                y[0] = 2.2250738585072014e-308
            x[0] = 1.0 - y[0]
    if x[0] > 0.5:
        a, b = b, a
        p, q = q, p
        x[0], y[0] = y[0], x[0]
        invert = not invert
        l = 1.0 - upper
        u = 1.0 - lower
        lower = l
        upper = u
    if lower == 0.0:
        if invert and py is None:
            lower = 2.220446049250313e-16
            if x[0] < lower:
                x[0] = lower
        else:
            lower = 2.2250738585072014e-308
        if x[0] < lower:
            x[0] = lower
    max_iter = [200]
    max_iter_used = 0
    digits = 26
    if x[0] < 1e-50 and (a < 1.0 or b < 1.0):
        digits *= 3
        digits = _idiv(digits, 2)
    x[0] = halley_iterate_3(ibeta_roots(a, b, p if p < q else q, False if p < q else True), x[0], lower, upper, digits, (max_iter, 0))
    check_root_iterations('boost::math::ibeta<%1%>(%1%, %1%, %1%)', max_iter[0] + max_iter_used)
    if x[0] == lower:
        x[0] = 0.0
    if py is not None:
        py[0][py[1]] = x[0] if invert else 1.0 - x[0]
    return 1.0 - x[0] if invert else x[0]
def ibeta_inv(a, b, p, py):
    function = 'boost::math::ibeta_inv<%1%>(%1%,%1%,%1%)'
    if a <= 0.0:
        return _raise_domain_error(function, 'The argument a to the incomplete beta function inverse must be greater than zero (got a=%1%).', a)
    if b <= 0.0:
        return _raise_domain_error(function, 'The argument b to the incomplete beta function inverse must be greater than zero (got b=%1%).', b)
    if p < 0.0 or p > 1.0:
        return _raise_domain_error(function, 'Argument p outside the range [0,1] in the incomplete beta function inverse (got p=%1%).', p)
    rx = 0.0
    ry = [0.0]
    rx = ibeta_inv_imp(a, b, p, 1.0 - p, (ry, 0))
    if py is not None:
        py[0][py[1]] = checked_narrowing_cast(ry[0], function)
    return checked_narrowing_cast(rx, function)
def ibeta_inv_2(a, b, p):
    return ibeta_inv(a, b, p, None)
def ibetac_inv(a, b, q, py):
    function = 'boost::math::ibetac_inv<%1%>(%1%,%1%,%1%)'
    if a <= 0.0:
        return _raise_domain_error(function, 'The argument a to the incomplete beta function inverse must be greater than zero (got a=%1%).', a)
    if b <= 0.0:
        return _raise_domain_error(function, 'The argument b to the incomplete beta function inverse must be greater than zero (got b=%1%).', b)
    if q < 0.0 or q > 1.0:
        return _raise_domain_error(function, 'Argument q outside the range [0,1] in the incomplete beta function inverse (got q=%1%).', q)
    rx = 0.0
    ry = [0.0]
    rx = ibeta_inv_imp(a, b, 1.0 - q, q, (ry, 0))
    if py is not None:
        py[0][py[1]] = checked_narrowing_cast(ry[0], function)
    return checked_narrowing_cast(rx, function)
def ibetac_inv_2(a, b, q):
    return ibetac_inv(a, b, q, None)

# names of other modules; imported last because the modules refer to each other
from ...policies.error_handling import check_root_iterations, checked_narrowing_cast
from ...special_functions.beta import beta_4, ibeta, ibeta_imp
from ...special_functions.detail.erf_inv import erfc_inv
from ...special_functions.detail.igamma_inverse import gamma_p_inv, gamma_q_inv
from ...special_functions.detail.t_distribution_inv import find_ibeta_inv_from_t_dist
from ...special_functions.expm1 import expm1
from ...special_functions.gamma import lgamma_4
from ...special_functions.log1p import log1p
from ...tools.rational import evaluate_even_polynomial_2, evaluate_polynomial, evaluate_polynomial_2
from ...tools.roots import halley_iterate_3, newton_raphson_iterate_14
