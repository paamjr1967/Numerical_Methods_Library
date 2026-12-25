"""legendre_stieltjes

Copyright Nick Thompson 2017.

Translated from boost/math/special_functions/legendre_stieltjes.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

class legendre_stieltjes():
    def __init__(self, m):
        self.m_a = []
        self.m_m = 0
        if m == 0:
            raise _domain_error('The Legendre-Stieltjes polynomial is defined for order m > 0.\n')
        self.m_m = _s32(m)
        n = _s64((m - 1) & 0xffffffffffffffff)
        q = 0
        r = 0
        if n & 1 == 1:
            q = 1
            r = _idiv(n - 1, 2) + 2
        else:
            q = 0
            r = _idiv(n, 2) + 1
        _resize(self.m_a, (r + 1) & 0xffffffffffffffff, lambda: 0.0)
        self.m_a[r] = 1.0
        self.m_a[0] = _nan
        for k in range(1, r):
            ratio = 1.0
            self.m_a[r - k] = 0.0
            for i in range(r + 1 - k, r + 1):
                num = (n - q + 2 * (i + k - 1)) * (n + q + 2 * (k - i + 1)) * (n - 1 - q + 2 * (i - k)) * (2 * (k + i - 1) - 1 - q - n)
                den = (n - q + 2 * (i - k)) * (2 * (k + i - 1) - q - n) * (n + 1 + q + 2 * (k - i)) * (n - 1 - q + 2 * (i + k))
                ratio *= _div(float(num), float(den))
                self.m_a[r - k] -= ratio * self.m_a[i]
    def norm_sq(self):
        t = 0.0
        odd = self.m_m & 1 == 1
        i = 1
        while i < len(self.m_a):
            if odd:
                t += _div(2.0 * self.m_a[i] * self.m_a[i], float((4 * i - 1) & 0xffffffffffffffff))
            else:
                t += _div(2.0 * self.m_a[i] * self.m_a[i], float((4 * i - 3) & 0xffffffffffffffff))
            i += 1
        return t
    def __call__(self, x):
        r = (len(self.m_a) - 1) & 0xffffffffffffffff
        p0 = 1.0
        p1 = x
        Em = 0.0
        odd = self.m_m & 1 == 1
        if odd:
            Em = self.m_a[1] * p1
        else:
            Em = self.m_a[1] * p0
        n = 1
        for i in range(2, r + 1):
            p0, p1 = p1, p0
            p1 = legendre_next(n, x, p0, p1)
            n += 1
            if not odd:
                Em += self.m_a[i] * p1
            p0, p1 = p1, p0
            p1 = legendre_next(n, x, p0, p1)
            n += 1
            if odd:
                Em += self.m_a[i] * p1
        return Em
    def prime(self, x):
        Em_prime = 0.0
        i = 1
        while i < len(self.m_a):
            if (self.m_m & 1) != 0:
                Em_prime += self.m_a[i] * legendre_p_prime_imp(((2 * i - 1) & 0xffffffffffffffff) & 0xffffffff, x, None)
            else:
                Em_prime += self.m_a[i] * legendre_p_prime_imp(((2 * i - 2) & 0xffffffffffffffff) & 0xffffffff, x, None)
            i += 1
        return Em_prime
    def zeros(self):
        stieltjes_zeros = []
        legendre_zeros = legendre_p_zeros_2(self.m_m - 1)
        k = 0
        if (self.m_m & 1) != 0:
            _resize(stieltjes_zeros, len(legendre_zeros) + 1, lambda: _nan)
            stieltjes_zeros[0] = 0.0
            k = 1
        else:
            _resize(stieltjes_zeros, len(legendre_zeros), lambda: _nan)
            k = 0
        while k < len(stieltjes_zeros):
            lower_bound = 0.0
            upper_bound = 0.0
            if (self.m_m & 1) != 0:
                lower_bound = legendre_zeros[k - 1]
                if k == len(legendre_zeros):
                    upper_bound = 1.0
                else:
                    upper_bound = legendre_zeros[k]
            else:
                lower_bound = legendre_zeros[k]
                if k == (len(legendre_zeros) - 1) & 0xffffffffffffffff:
                    upper_bound = 1.0
                else:
                    upper_bound = legendre_zeros[k + 1]
            tol = eps_tolerance(6)
            g = (lambda t: self(t))
            p = bisect_7(g, lower_bound, upper_bound, _cp(tol))
            x_nk_guess = p[0] + (p[1] - p[0]) * 0.5
            number_of_iterations = [500]
            def f1(x):
                Pn = self(x)
                Pn_prime = self.prime(x)
                return [Pn, Pn_prime]
            f = f1
            x_nk = newton_raphson_iterate(f, x_nk_guess, p[0], p[1], 53, (number_of_iterations, 0))
            stieltjes_zeros[k] = x_nk
            k += 1
        return stieltjes_zeros

# names of other modules; imported last because the modules refer to each other
from ..special_functions.legendre import legendre_next, legendre_p_prime_imp, legendre_p_zeros_2
from ..tools.roots import bisect_7, newton_raphson_iterate
from ..tools.toms748_solve import eps_tolerance
