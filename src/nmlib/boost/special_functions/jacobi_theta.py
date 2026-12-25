"""jacobi_theta

Copyright Evan Miller 2020

Translated from boost/math/special_functions/jacobi_theta.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isfinite

_function_60 = None
def function_60():
    global _function_60
    if _function_60 is None:
        _function_60 = 'boost::math::jacobi_theta1<%1%>(%1%)'
    return _function_60
_function_61 = None
def function_61():
    global _function_61
    if _function_61 is None:
        _function_61 = 'boost::math::jacobi_theta2<%1%>(%1%)'
    return _function_61
_function_62 = None
def function_62():
    global _function_62
    if _function_62 is None:
        _function_62 = 'boost::math::jacobi_theta3<%1%>(%1%)'
    return _function_62
_function_63 = None
def function_63():
    global _function_63
    if _function_63 is None:
        _function_63 = 'boost::math::jacobi_theta4<%1%>(%1%)'
    return _function_63
_function_64 = None
def function_64():
    global _function_64
    if _function_64 is None:
        _function_64 = 'boost::math::jacobi_theta3m1<%1%>(%1%)'
    return _function_64
_function_65 = None
def function_65():
    global _function_65
    if _function_65 is None:
        _function_65 = 'boost::math::jacobi_theta4m1<%1%>(%1%)'
    return _function_65
_function_66 = None
def function_66():
    global _function_66
    if _function_66 is None:
        _function_66 = 'boost::math::jacobi_theta1tau<%1%>(%1%)'
    return _function_66
_function_67 = None
def function_67():
    global _function_67
    if _function_67 is None:
        _function_67 = 'boost::math::jacobi_theta2tau<%1%>(%1%)'
    return _function_67
_function_68 = None
def function_68():
    global _function_68
    if _function_68 is None:
        _function_68 = 'boost::math::jacobi_theta3tau<%1%>(%1%)'
    return _function_68
_function_69 = None
def function_69():
    global _function_69
    if _function_69 is None:
        _function_69 = 'boost::math::jacobi_theta4tau<%1%>(%1%)'
    return _function_69
_function_70 = None
def function_70():
    global _function_70
    if _function_70 is None:
        _function_70 = 'boost::math::jacobi_theta3m1tau<%1%>(%1%)'
    return _function_70
_function_71 = None
def function_71():
    global _function_71
    if _function_71 is None:
        _function_71 = 'boost::math::jacobi_theta4m1tau<%1%>(%1%)'
    return _function_71
pieces = [13176794, 10625384, 12727492, 13001355, 8444956, 13707522, 5113994, 6802548, 134078, 10894099, 10166865, 4851833, 9319428, 14544789, 1684429, 3818267]
_pi_hi = None
def pi_hi():
    global _pi_hi
    if _pi_hi is None:
        _pi_hi = _ldexp(13176794.0, -22)
    return _pi_hi
_pi_lo = None
def pi_lo():
    global _pi_lo
    if _pi_lo is None:
        def f1():
            s = 0.0
            for i in range(15, 0, -1):
                s += _ldexp(float(pieces[i]), -22 - 24 * i)
            return s
        _pi_lo = f1()
    return _pi_lo
_pi_lo2 = None
def pi_lo2():
    global _pi_lo2
    if _pi_lo2 is None:
        def f1():
            r = _ldexp(10625384.0, -46) - pi_lo()
            for i in range(2, 16):
                r += _ldexp(float(pieces[i]), -22 - 24 * i)
            return r
        _pi_lo2 = f1()
    return _pi_lo2
def jacobi_theta_converged(last_delta, delta, eps):
    return not (delta > eps * last_delta)
def jacobi_theta_check_z(z, function, result):
    if not _isfinite(z):
        result[0][result[1]] = _raise_domain_error(function, 'z must be finite but got %1%.', z)
        return False
    return True
def jacobi_theta_check_tau(tau, function, result):
    if not (tau > 0.0):
        result[0][result[1]] = _raise_domain_error(function, 'tau must be greater than 0 but got %1%.', tau)
        return False
    return True
def jacobi_theta_check_q(q, function, result):
    if not (q > 0.0 and q < 1.0):
        result[0][result[1]] = _raise_domain_error(function, 'q must be greater than 0 and less than 1 but got %1%.', q)
        return False
    return True
class jacobi_theta_q_power():
    def __init__(self):
        self.q = 0.0
    def __call__(self, exponent):
        return _pow(self.q, exponent)
def jacobi_theta_pi(lo, lo2):
    lo[0][lo[1]] = pi_lo()
    lo2[0][lo2[1]] = pi_lo2()
    return pi_hi()
class jacobi_theta_exponents():
    def __init__(self):
        self.tau = 0.0
        self.product = two_product()
        self.pi_hi = 0.0
        self.pi_lo = 0.0
        self.pi_lo2 = 0.0
        self.a_hi = 0.0
        self.a_lo = 0.0
        self.inv_a_hi = 0.0
    def pi_times(self, e, lo):
        p = [0.0]
        ep = [0.0]
        q = [0.0]
        eq = [0.0]
        self.product(self.pi_hi, e, (p, 0), (ep, 0))
        self.product(self.pi_lo, e, (q, 0), (eq, 0))
        hi = p[0] + q[0]
        lo[0][lo[1]] = q[0] - (hi - p[0]) + ep[0] + eq[0]
        return hi
    def divide_by_a(self, N, dN, dE):
        E = N * self.inv_a_hi
        Ea = [0.0]
        eEa = [0.0]
        self.product(E, self.a_hi, (Ea, 0), (eEa, 0))
        r = N - Ea[0] - eEa[0]
        dE[0][dE[1]] = (r + dN - E * self.a_lo) * self.inv_a_hi
        return E
    def direct(self, e):
        E = self.a_hi * e
        result = _exp(-E)
        if result == 0.0:
            return result
        dE = self.product.error(self.a_hi, e, E) + self.a_lo * e
        return result * (1.0 - dE)
    def inverse(self, e):
        dN = [0.0]
        dP = [0.0]
        N = self.pi_times(e, (dN, 0))
        P = self.pi_times(N, (dP, 0))
        dP[0] += self.pi_hi * dN[0]
        dE = [0.0]
        E = self.divide_by_a(P, dP[0], (dE, 0))
        result = _exp(-E)
        if result == 0.0:
            return result
        return result * (1.0 - dE[0])
    def reduce(self, z, half_pis, dz, k):
        period = ((self.pi_hi + self.pi_lo) * float(half_pis))/2.0
        reduced = z
        dz[0][dz[1]] = 0.0
        k[0][k[1]] = 0.0
        while True:
            m = _floor(_div(reduced, period) + 0.5)
            e = (m * float(half_pis))/2.0
            dc = [0.0]
            c = self.pi_times(e, (dc, 0))
            dc[0] += self.pi_lo2 * e
            r = reduced - c
            err = two_sum_error(reduced, -c, r) - dc[0] + dz[0][dz[1]]
            reduced = r + err
            dz[0][dz[1]] = two_sum_error(r, err, reduced)
            k[0][k[1]] += _fmod(m, 2.0)
            if not abs(reduced) > period: break
        return reduced
    def gaussian(self, z, dz, m):
        z_n = z
        if m != 0:
            dc = [0.0]
            c = self.pi_times(float(m), (dc, 0))/2.0
            z_n = z + c
            dz += two_sum_error(z, c, z_n) + dc[0]/2.0
        s = [0.0]
        ds = [0.0]
        self.product(z_n, z_n, (s, 0), (ds, 0))
        ds[0] += 2.0 * z_n * dz
        dE = [0.0]
        E = self.divide_by_a(s[0], ds[0], (dE, 0))
        result = _exp(-E)
        if result == 0.0:
            return result
        return result * (1.0 - dE[0])
    def expm1_scaled(self, z, dz, k):
        P = [0.0]
        dP = [0.0]
        self.product(z, k, (P, 0), (dP, 0))
        dP[0] += dz * k
        dN = [0.0]
        N = self.pi_times(P[0], (dN, 0))
        dN[0] += self.pi_hi * dP[0]
        dQ = [0.0]
        Q = self.divide_by_a(N, dN[0], (dQ, 0))
        result = expm1_2(-2.0 * Q)
        if result == -1.0:
            return result
        return result - 2.0 * dQ[0] * (1.0 + result)
    def init(self):
        self.product = two_product().init()
        self.tau = 0.0
        self.pi_hi = 0.0
        self.pi_lo = 0.0
        self.pi_lo2 = 0.0
        self.a_hi = 0.0
        self.a_lo = 0.0
        self.inv_a_hi = 0.0
        self.pi_hi = jacobi_theta_pi((self.__dict__, 'pi_lo'), (self.__dict__, 'pi_lo2'))
        return self
def jacobi_theta_exponents_from_tau(tau):
    x = jacobi_theta_exponents().init()
    x.tau = tau
    x.a_hi = x.pi_times(tau, (x.__dict__, 'a_lo'))
    x.inv_a_hi = _div(1.0, x.a_hi) if tau < 1.0 else 0.0
    return x
def jacobi_theta_exponents_from_nome(q):
    x = jacobi_theta_exponents().init()
    x.a_hi = -_log(q)
    x.a_lo = 0.0
    x.tau = x.a_hi/3.141592653589793
    x.inv_a_hi = _div(1.0, x.a_hi) if x.tau < 1.0 else 0.0
    return x
class jacobi_theta_tau_power():
    _shared = ('x',)
    def __init__(self):
        self.x = jacobi_theta_exponents()
    def __call__(self, exponent):
        return self.x.direct(exponent)
class jacobi_theta_inverse_tau_power():
    _shared = ('x',)
    def __init__(self):
        self.x = jacobi_theta_exponents()
    def __call__(self, exponent):
        return self.x.inverse(exponent)
def jacobi_theta1_series(z, q_pow):
    n = 0
    eps = 2.220446049250313e-16
    q_n = 0.0
    last_q_n = 0.0
    delta = 0.0
    result = 0.0
    while True:
        last_q_n = q_n
        q_n = q_pow((float(n) + 0.5) * (float(n) + 0.5))
        delta = q_n * _sin(float(2 * n + 1) * z)
        if (n % 2) != 0:
            delta = -delta
        result += delta + delta
        n += 1
        if not (not jacobi_theta_converged(last_q_n, q_n, eps)): break
    return result
def jacobi_theta1_series_2(z, q_pow):
    n = 0
    eps = 2.220446049250313e-16
    q_n = 0.0
    last_q_n = 0.0
    delta = 0.0
    result = 0.0
    while True:
        last_q_n = q_n
        q_n = q_pow((float(n) + 0.5) * (float(n) + 0.5))
        delta = q_n * _sin(float(2 * n + 1) * z)
        if (n % 2) != 0:
            delta = -delta
        result += delta + delta
        n += 1
        if not (not jacobi_theta_converged(last_q_n, q_n, eps)): break
    return result
def jacobi_theta2_series(z, q_pow):
    n = 0
    eps = 2.220446049250313e-16
    q_n = 0.0
    last_q_n = 0.0
    delta = 0.0
    result = 0.0
    while True:
        last_q_n = q_n
        q_n = q_pow((float(n) + 0.5) * (float(n) + 0.5))
        delta = q_n * _cos(float(2 * n + 1) * z)
        result += delta + delta
        n += 1
        if not (not jacobi_theta_converged(last_q_n, q_n, eps)): break
    return result
def jacobi_theta2_series_2(z, q_pow):
    n = 0
    eps = 2.220446049250313e-16
    q_n = 0.0
    last_q_n = 0.0
    delta = 0.0
    result = 0.0
    while True:
        last_q_n = q_n
        q_n = q_pow((float(n) + 0.5) * (float(n) + 0.5))
        delta = q_n * _cos(float(2 * n + 1) * z)
        result += delta + delta
        n += 1
        if not (not jacobi_theta_converged(last_q_n, q_n, eps)): break
    return result
def jacobi_theta2_series_3(z, q_pow):
    n = 0
    eps = 2.220446049250313e-16
    q_n = 0.0
    last_q_n = 0.0
    delta = 0.0
    result = 0.0
    while True:
        last_q_n = q_n
        q_n = q_pow((float(n) + 0.5) * (float(n) + 0.5))
        delta = q_n * _cos(float(2 * n + 1) * z)
        result += delta + delta
        n += 1
        if not (not jacobi_theta_converged(last_q_n, q_n, eps)): break
    return result
def jacobi_theta3m1_series(z, q_pow):
    n = 1
    eps = 2.220446049250313e-16
    q_n = 0.0
    last_q_n = 0.0
    delta = 0.0
    result = 0.0
    while True:
        last_q_n = q_n
        q_n = q_pow(float(n) * float(n))
        delta = q_n * _cos(float(2 * n) * z)
        result += delta + delta
        n += 1
        if not (not jacobi_theta_converged(last_q_n, q_n, eps)): break
    return result
def jacobi_theta3m1_series_2(z, q_pow):
    n = 1
    eps = 2.220446049250313e-16
    q_n = 0.0
    last_q_n = 0.0
    delta = 0.0
    result = 0.0
    while True:
        last_q_n = q_n
        q_n = q_pow(float(n) * float(n))
        delta = q_n * _cos(float(2 * n) * z)
        result += delta + delta
        n += 1
        if not (not jacobi_theta_converged(last_q_n, q_n, eps)): break
    return result
def jacobi_theta3m1_series_3(z, q_pow):
    n = 1
    eps = 2.220446049250313e-16
    q_n = 0.0
    last_q_n = 0.0
    delta = 0.0
    result = 0.0
    while True:
        last_q_n = q_n
        q_n = q_pow(float(n) * float(n))
        delta = q_n * _cos(float(2 * n) * z)
        result += delta + delta
        n += 1
        if not (not jacobi_theta_converged(last_q_n, q_n, eps)): break
    return result
def jacobi_theta4m1_series(z, q_pow):
    n = 1
    eps = 2.220446049250313e-16
    q_n = 0.0
    last_q_n = 0.0
    delta = 0.0
    result = 0.0
    while True:
        last_q_n = q_n
        q_n = q_pow(float(n) * float(n))
        delta = q_n * _cos(float(2 * n) * z)
        if (n % 2) != 0:
            delta = -delta
        result += delta + delta
        n += 1
        if not (not jacobi_theta_converged(last_q_n, q_n, eps)): break
    return result
def jacobi_theta4m1_series_2(z, q_pow):
    n = 1
    eps = 2.220446049250313e-16
    q_n = 0.0
    last_q_n = 0.0
    delta = 0.0
    result = 0.0
    while True:
        last_q_n = q_n
        q_n = q_pow(float(n) * float(n))
        delta = q_n * _cos(float(2 * n) * z)
        if (n % 2) != 0:
            delta = -delta
        result += delta + delta
        n += 1
        if not (not jacobi_theta_converged(last_q_n, q_n, eps)): break
    return result
def jacobi_theta4m1_series_3(z, q_pow):
    n = 1
    eps = 2.220446049250313e-16
    q_n = 0.0
    last_q_n = 0.0
    delta = 0.0
    result = 0.0
    while True:
        last_q_n = q_n
        q_n = q_pow(float(n) * float(n))
        delta = q_n * _cos(float(2 * n) * z)
        if (n % 2) != 0:
            delta = -delta
        result += delta + delta
        n += 1
        if not (not jacobi_theta_converged(last_q_n, q_n, eps)): break
    return result
def jacobi_theta_sum(x, z, dz, m, m_step, eps):
    delta = 0.0
    partial_result = 0.0
    last_delta = 0.0
    while True:
        last_delta = delta
        delta = x.gaussian(z, dz, m)
        partial_result += delta
        m += m_step
        if not (not jacobi_theta_converged(last_delta, delta, eps)): break
    return partial_result
def imaginary_jacobi_theta1tau(z, dz, x):
    eps = 2.220446049250313e-16
    result = 0.0
    g = 0.0
    last_g = 0.0
    pair = 0.0
    n = 0
    while True:
        last_g = g
        g = x.gaussian(z, dz, -_s32(2 * n + 1))
        pair = -g * x.expm1_scaled(z, dz, float(2 * n + 1))
        if (n % 2) != 0:
            pair = -pair
        result += pair
        n += 1
        if not (not jacobi_theta_converged(last_g, g, eps)): break
    return _div(result, _sqrt(x.tau))
def imaginary_jacobi_theta2tau(z, dz, x):
    eps = 2.220446049250313e-16
    result = 0.0
    result += jacobi_theta_sum(x, z, dz, 1, 2, eps)
    result += jacobi_theta_sum(x, z, dz, -1, -2, eps)
    return _div(result, _sqrt(x.tau))
def imaginary_jacobi_theta3tau(z, dz, x):
    eps = 2.220446049250313e-16
    result = 0.0
    result += x.gaussian(z, dz, 0)
    result += jacobi_theta_sum(x, z, dz, 2, 2, eps)
    result += jacobi_theta_sum(x, z, dz, -2, -2, eps)
    return _div(result, _sqrt(x.tau))
def imaginary_jacobi_theta4tau(z, dz, x):
    eps = 2.220446049250313e-16
    result = 0.0
    result += x.gaussian(z, dz, 0)
    result -= jacobi_theta_sum(x, z, dz, 2, 4, eps)
    result -= jacobi_theta_sum(x, z, dz, -2, -4, eps)
    result += jacobi_theta_sum(x, z, dz, 4, 4, eps)
    result += jacobi_theta_sum(x, z, dz, -4, -4, eps)
    return _div(result, _sqrt(x.tau))
def jacobi_theta1_dispatch(z, x):
    if x.tau < 1.0:
        dz = [0.0]
        k = [0.0]
        z = x.reduce(z, 2, (dz, 0), (k, 0))
        sign = float(1 if _fmod(k[0], 2.0) == 0.0 else -1)
        if z < 0.0:
            z = -z
            dz[0] = -dz[0]
            sign = -sign
        return sign * imaginary_jacobi_theta1tau(z, dz[0], x)
    return jacobi_theta1_series_2(z, _agg(jacobi_theta_tau_power(), ('x',), (x,)))
def jacobi_theta2_dispatch(z, x):
    if x.tau < 1.0 and abs(z) == 0.0:
        return _div(1.0 + jacobi_theta4m1_series_2(z, _agg(jacobi_theta_inverse_tau_power(), ('x',), (x,))), _sqrt(x.tau))
    elif x.tau < 1.0:
        dz = [0.0]
        k = [0.0]
        z = x.reduce(z, 4, (dz, 0), (k, 0))
        return imaginary_jacobi_theta4tau(z, dz[0], x)
    return jacobi_theta2_series_2(z, _agg(jacobi_theta_tau_power(), ('x',), (x,)))
def jacobi_theta3_dispatch(z, x):
    if x.tau < 1.0 and abs(z) == 0.0:
        return _div(1.0 + jacobi_theta3m1_series_2(z, _agg(jacobi_theta_inverse_tau_power(), ('x',), (x,))), _sqrt(x.tau))
    elif x.tau < 1.0:
        dz = [0.0]
        k = [0.0]
        z = x.reduce(z, 2, (dz, 0), (k, 0))
        return imaginary_jacobi_theta3tau(z, dz[0], x)
    return 1.0 + jacobi_theta3m1_series_3(z, _agg(jacobi_theta_tau_power(), ('x',), (x,)))
def jacobi_theta3m1_dispatch(z, x):
    if x.tau < 1.0:
        return jacobi_theta3_dispatch(z, x) - 1.0
    return jacobi_theta3m1_series_3(z, _agg(jacobi_theta_tau_power(), ('x',), (x,)))
def jacobi_theta4_dispatch(z, x):
    if x.tau < 1.0 and abs(z) == 0.0:
        return _div(jacobi_theta2_series_3(z, _agg(jacobi_theta_inverse_tau_power(), ('x',), (x,))), _sqrt(x.tau))
    elif x.tau < 1.0:
        dz = [0.0]
        k = [0.0]
        z = x.reduce(z, 2, (dz, 0), (k, 0))
        return imaginary_jacobi_theta2tau(z, dz[0], x)
    return 1.0 + jacobi_theta4m1_series_3(z, _agg(jacobi_theta_tau_power(), ('x',), (x,)))
def jacobi_theta4m1_dispatch(z, x):
    if x.tau < 1.0:
        return jacobi_theta4_dispatch(z, x) - 1.0
    return jacobi_theta4m1_series_3(z, _agg(jacobi_theta_tau_power(), ('x',), (x,)))
def jacobi_theta1tau_imp(z, tau, function):
    result = [0.0]
    if not jacobi_theta_check_tau(tau, function, (result, 0)):
        return result[0]
    if not jacobi_theta_check_z(z, function, (result, 0)):
        return result[0]
    if abs(z) == 0.0:
        return result[0]
    return jacobi_theta1_dispatch(z, jacobi_theta_exponents_from_tau(tau))
def jacobi_theta1_imp(z, q, function):
    result = [0.0]
    if not jacobi_theta_check_q(q, function, (result, 0)):
        return result[0]
    if not jacobi_theta_check_z(z, function, (result, 0)):
        return result[0]
    if abs(z) == 0.0:
        return result[0]
    if q < _exp(-3.141592653589793):
        return jacobi_theta1_series(z, _agg(jacobi_theta_q_power(), ('q',), (q,)))
    return jacobi_theta1_dispatch(z, jacobi_theta_exponents_from_nome(q))
def jacobi_theta2tau_imp(z, tau, function):
    result = [0.0]
    if not jacobi_theta_check_tau(tau, function, (result, 0)):
        return result[0]
    if not jacobi_theta_check_z(z, function, (result, 0)):
        return result[0]
    return jacobi_theta2_dispatch(z, jacobi_theta_exponents_from_tau(tau))
def jacobi_theta2_imp(z, q, function):
    result = [0.0]
    if not jacobi_theta_check_q(q, function, (result, 0)):
        return result[0]
    if not jacobi_theta_check_z(z, function, (result, 0)):
        return result[0]
    if q < _exp(-3.141592653589793):
        return jacobi_theta2_series(z, _agg(jacobi_theta_q_power(), ('q',), (q,)))
    return jacobi_theta2_dispatch(z, jacobi_theta_exponents_from_nome(q))
def jacobi_theta3tau_imp(z, tau, function):
    result = [0.0]
    if not jacobi_theta_check_tau(tau, function, (result, 0)):
        return result[0]
    if not jacobi_theta_check_z(z, function, (result, 0)):
        return result[0]
    return jacobi_theta3_dispatch(z, jacobi_theta_exponents_from_tau(tau))
def jacobi_theta3m1tau_imp(z, tau, function):
    result = [0.0]
    if not jacobi_theta_check_tau(tau, function, (result, 0)):
        return result[0]
    if not jacobi_theta_check_z(z, function, (result, 0)):
        return result[0]
    return jacobi_theta3m1_dispatch(z, jacobi_theta_exponents_from_tau(tau))
def jacobi_theta3m1_imp(z, q, function):
    result = [0.0]
    if not jacobi_theta_check_q(q, function, (result, 0)):
        return result[0]
    if not jacobi_theta_check_z(z, function, (result, 0)):
        return result[0]
    if q < _exp(-3.141592653589793):
        return jacobi_theta3m1_series(z, _agg(jacobi_theta_q_power(), ('q',), (q,)))
    return jacobi_theta3m1_dispatch(z, jacobi_theta_exponents_from_nome(q))
def jacobi_theta3_imp(z, q, function):
    result = [0.0]
    if not jacobi_theta_check_q(q, function, (result, 0)):
        return result[0]
    if not jacobi_theta_check_z(z, function, (result, 0)):
        return result[0]
    if q < _exp(-3.141592653589793):
        return 1.0 + jacobi_theta3m1_series(z, _agg(jacobi_theta_q_power(), ('q',), (q,)))
    return jacobi_theta3_dispatch(z, jacobi_theta_exponents_from_nome(q))
def jacobi_theta4tau_imp(z, tau, function):
    result = [0.0]
    if not jacobi_theta_check_tau(tau, function, (result, 0)):
        return result[0]
    if not jacobi_theta_check_z(z, function, (result, 0)):
        return result[0]
    return jacobi_theta4_dispatch(z, jacobi_theta_exponents_from_tau(tau))
def jacobi_theta4m1tau_imp(z, tau, function):
    result = [0.0]
    if not jacobi_theta_check_tau(tau, function, (result, 0)):
        return result[0]
    if not jacobi_theta_check_z(z, function, (result, 0)):
        return result[0]
    return jacobi_theta4m1_dispatch(z, jacobi_theta_exponents_from_tau(tau))
def jacobi_theta4m1_imp(z, q, function):
    result = [0.0]
    if not jacobi_theta_check_q(q, function, (result, 0)):
        return result[0]
    if not jacobi_theta_check_z(z, function, (result, 0)):
        return result[0]
    if q < _exp(-3.141592653589793):
        return jacobi_theta4m1_series(z, _agg(jacobi_theta_q_power(), ('q',), (q,)))
    return jacobi_theta4m1_dispatch(z, jacobi_theta_exponents_from_nome(q))
def jacobi_theta4_imp(z, q, function):
    result = [0.0]
    if not jacobi_theta_check_q(q, function, (result, 0)):
        return result[0]
    if not jacobi_theta_check_z(z, function, (result, 0)):
        return result[0]
    if q < _exp(-3.141592653589793):
        return 1.0 + jacobi_theta4m1_series(z, _agg(jacobi_theta_q_power(), ('q',), (q,)))
    return jacobi_theta4_dispatch(z, jacobi_theta_exponents_from_nome(q))
def jacobi_theta1tau(z, tau):
    return checked_narrowing_cast(jacobi_theta1tau_imp(z, tau, function_66()), function_66())
def jacobi_theta1tau_2(z, tau):
    return jacobi_theta1tau(z, tau)
def jacobi_theta1(z, q):
    return checked_narrowing_cast(jacobi_theta1_imp(z, q, function_60()), function_60())
def jacobi_theta1_2(z, q):
    return jacobi_theta1(z, q)
def jacobi_theta2tau(z, tau):
    return checked_narrowing_cast(jacobi_theta2tau_imp(z, tau, function_67()), function_67())
def jacobi_theta2tau_2(z, tau):
    return jacobi_theta2tau(z, tau)
def jacobi_theta2(z, q):
    return checked_narrowing_cast(jacobi_theta2_imp(z, q, function_61()), function_61())
def jacobi_theta2_2(z, q):
    return jacobi_theta2(z, q)
def jacobi_theta3m1tau(z, tau):
    return checked_narrowing_cast(jacobi_theta3m1tau_imp(z, tau, function_70()), function_70())
def jacobi_theta3m1tau_2(z, tau):
    return jacobi_theta3m1tau(z, tau)
def jacobi_theta3tau(z, tau):
    return checked_narrowing_cast(jacobi_theta3tau_imp(z, tau, function_68()), function_68())
def jacobi_theta3tau_2(z, tau):
    return jacobi_theta3tau(z, tau)
def jacobi_theta3m1(z, q):
    return checked_narrowing_cast(jacobi_theta3m1_imp(z, q, function_64()), function_64())
def jacobi_theta3m1_2(z, q):
    return jacobi_theta3m1(z, q)
def jacobi_theta3(z, q):
    return checked_narrowing_cast(jacobi_theta3_imp(z, q, function_62()), function_62())
def jacobi_theta3_2(z, q):
    return jacobi_theta3(z, q)
def jacobi_theta4m1tau(z, tau):
    return checked_narrowing_cast(jacobi_theta4m1tau_imp(z, tau, function_71()), function_71())
def jacobi_theta4m1tau_2(z, tau):
    return jacobi_theta4m1tau(z, tau)
def jacobi_theta4tau(z, tau):
    return checked_narrowing_cast(jacobi_theta4tau_imp(z, tau, function_69()), function_69())
def jacobi_theta4tau_2(z, tau):
    return jacobi_theta4tau(z, tau)
def jacobi_theta4m1(z, q):
    return checked_narrowing_cast(jacobi_theta4m1_imp(z, q, function_65()), function_65())
def jacobi_theta4m1_2(z, q):
    return jacobi_theta4m1(z, q)
def jacobi_theta4(z, q):
    return checked_narrowing_cast(jacobi_theta4_imp(z, q, function_63()), function_63())
def jacobi_theta4_2(z, q):
    return jacobi_theta4(z, q)

# names of other modules; imported last because the modules refer to each other
from ..policies.error_handling import checked_narrowing_cast
from ..special_functions.expm1 import expm1_2
from ..tools.compensated_arithmetic import two_product, two_sum_error
