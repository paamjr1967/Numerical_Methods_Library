"""ibeta_inv_ab

(C) Copyright John Maddock 2006.

Translated from boost/math/special_functions/detail/ibeta_inv_ab.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *

class beta_inv_ab_t():
    def __init__(self, b_, z_, p_, invert_, swap_ab_):
        self.b = b_
        self.z = z_
        self.p = p_
        self.invert = invert_
        self.swap_ab = swap_ab_
    def __call__(self, a):
        return self.p - ibetac(self.b if self.swap_ab else a, a if self.swap_ab else self.b, self.z) if self.invert else ibeta(self.b if self.swap_ab else a, a if self.swap_ab else self.b, self.z) - self.p
def inverse_negative_binomial_cornish_fisher(n, sf, sfc, p, q):
    m = _div(n * sfc, sf)
    t = _sqrt(n * sfc)
    sigma = _div(t, sf)
    sk = _div(1.0 + sfc, t)
    k = _div(6.0 - sf * (5.0 + sfc), n * sfc)
    x = erfc_inv(2.0 * q if p > q else 2.0 * p) * 1.4142135623730951
    if p < 0.5:
        x = -x
    x2 = x * x
    w = x + (sk * (x2 - 1.0))/6.0
    if n >= 10.0:
        w += (k * x * (x2 - 3.0))/24.0 + (sk * sk * x * (2.0 * x2 - 5.0))/-36.0
    w = m + sigma * w
    if w < 2.2250738585072014e-308:
        return 2.2250738585072014e-308
    return w
def ibeta_inv_ab_imp(b, z, p, q, swap_ab):
    if p == 0.0:
        return 2.2250738585072014e-308 if swap_ab else 1.7976931348623157e+308
    if q == 0.0:
        return 1.7976931348623157e+308 if swap_ab else 2.2250738585072014e-308
    f = beta_inv_ab_t(b, z, p if p < q else q, False if p < q else True, swap_ab)
    tol = eps_tolerance(53)
    guess = 0.0
    factor = 5.0
    n = b
    sf = z if swap_ab else 1.0 - z
    sfc = 1.0 - z if swap_ab else z
    u = p if swap_ab else q
    v = q if swap_ab else p
    if u <= _pow(sf, n):
        if int(p < q) != int(swap_ab):
            guess = min(b * 2.0, 1.0)
        else:
            guess = min(b/2.0, 1.0)
    if n * n * n * u * sf > 0.005:
        guess = 1.0 + inverse_negative_binomial_cornish_fisher(n, sf, sfc, u, v)
    if guess < 10.0:
        if int(p < q) != int(swap_ab):
            guess = min(b * 2.0, 10.0)
        else:
            guess = min(b/2.0, 10.0)
    else:
        factor = 2.0 if v < _sqrt(2.220446049250313e-16) else (1.2000000476837158 if guess < 20.0 else 1.100000023841858)
    max_iter = [200]
    r = bracket_and_solve_root_6(_cp(f), guess, factor, True if swap_ab else False, _cp(tol), (max_iter, 0))
    if max_iter[0] >= 200:
        return _raise_evaluation_error('boost::math::ibeta_invab_imp<%1%>(%1%,%1%,%1%)', 'Unable to locate the root within a reasonable number of iterations, closest approximation so far was %1%', r[0])
    return (r[0] + r[1])/2.0
def ibeta_inva(b, x, p):
    function = 'boost::math::ibeta_inva<%1%>(%1%,%1%,%1%)'
    if p == 0.0:
        return _raise_overflow_error(function, None)
    if p == 1.0:
        return 2.2250738585072014e-308
    return checked_narrowing_cast(ibeta_inv_ab_imp(b, x, p, 1.0 - p, False), function)
def ibetac_inva(b, x, q):
    function = 'boost::math::ibetac_inva<%1%>(%1%,%1%,%1%)'
    if q == 1.0:
        return _raise_overflow_error(function, None)
    if q == 0.0:
        return 2.2250738585072014e-308
    return checked_narrowing_cast(ibeta_inv_ab_imp(b, x, 1.0 - q, q, False), function)
def ibeta_invb(a, x, p):
    function = 'boost::math::ibeta_invb<%1%>(%1%,%1%,%1%)'
    if p == 0.0:
        return 2.2250738585072014e-308
    if p == 1.0:
        return _raise_overflow_error(function, None)
    return checked_narrowing_cast(ibeta_inv_ab_imp(a, x, p, 1.0 - p, True), function)
def ibetac_invb(a, x, q):
    function = 'boost::math::ibeta_invb<%1%>(%1%, %1%, %1%)'
    if q == 1.0:
        return 2.2250738585072014e-308
    if q == 0.0:
        return _raise_overflow_error(function, None)
    return checked_narrowing_cast(ibeta_inv_ab_imp(a, x, 1.0 - q, q, True), function)
def ibeta_inva_2(b, x, p):
    return ibeta_inva(b, x, p)
def ibetac_inva_2(b, x, q):
    return ibetac_inva(b, x, q)
def ibeta_invb_2(a, x, p):
    return ibeta_invb(a, x, p)
def ibetac_invb_2(a, x, q):
    return ibetac_invb(a, x, q)

# names of other modules; imported last because the modules refer to each other
from ...policies.error_handling import checked_narrowing_cast
from ...special_functions.beta import ibeta, ibetac
from ...special_functions.detail.erf_inv import erfc_inv
from ...tools.toms748_solve import bracket_and_solve_root_6, eps_tolerance
