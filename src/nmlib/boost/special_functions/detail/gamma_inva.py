"""gamma_inva

(C) Copyright John Maddock 2006.
(C) Copyright Matt Borland 2024.

Translated from boost/math/special_functions/detail/gamma_inva.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *

class gamma_inva_t():
    def __init__(self, z_, p_, invert_):
        self.z = z_
        self.p = p_
        self.invert = invert_
    def __call__(self, a):
        return self.p - gamma_q(a, self.z) if self.invert else gamma_p(a, self.z) - self.p
def inverse_poisson_cornish_fisher(lambda_, p, q):
    m = lambda_
    sigma = _sqrt(lambda_)
    sk = _div(1.0, sigma)
    x = erfc_inv(2.0 * q if p > q else 2.0 * p) * 1.4142135623730951
    if p < 0.5:
        x = -x
    x2 = x * x
    w = x + (sk * (x2 - 1.0))/6.0
    w = m + sigma * w
    return w if w > 2.2250738585072014e-308 else 2.2250738585072014e-308
def gamma_inva_imp(z, p, q):
    if p == 0.0:
        return _raise_overflow_error('boost::math::gamma_p_inva<%1%>(%1%, %1%)', None)
    if q == 0.0:
        return 2.2250738585072014e-308
    f = gamma_inva_t(z, p if p < q else q, False if p < q else True)
    tol = eps_tolerance(53)
    guess = 0.0
    factor = 8.0
    if z >= 1.0:
        guess = 1.0 + inverse_poisson_cornish_fisher(z, q, p)
        if z > 5.0:
            if z > 1000.0:
                factor = 1.0099999904632568
            elif z > 50.0:
                factor = 1.100000023841858
            elif guess > 10.0:
                factor = 1.25
            else:
                factor = 2.0
            if guess < 1.1:
                factor = 8.0
    elif z > 0.5:
        guess = z * 1.2000000476837158
    else:
        guess = _div(-0.4000000059604645, _log(z))
    max_iter = [200]
    r = bracket_and_solve_root_5(_cp(f), guess, factor, False, _cp(tol), (max_iter, 0))
    if max_iter[0] >= 200:
        return _raise_evaluation_error('boost::math::gamma_p_inva<%1%>(%1%, %1%)', 'Unable to locate the root within a reasonable number of iterations, closest approximation so far was %1%', r[0])
    return (r[0] + r[1])/2.0
def gamma_p_inva(x, p):
    if p == 0.0:
        _raise_overflow_error('boost::math::gamma_p_inva<%1%>(%1%, %1%)', None)
    if p == 1.0:
        return 2.2250738585072014e-308
    return checked_narrowing_cast(gamma_inva_imp(x, p, 1.0 - p), 'boost::math::gamma_p_inva<%1%>(%1%, %1%)')
def gamma_q_inva(x, q):
    if q == 1.0:
        _raise_overflow_error('boost::math::gamma_q_inva<%1%>(%1%, %1%)', None)
    if q == 0.0:
        return 2.2250738585072014e-308
    return checked_narrowing_cast(gamma_inva_imp(x, 1.0 - q, q), 'boost::math::gamma_q_inva<%1%>(%1%, %1%)')
def gamma_p_inva_2(x, p):
    return gamma_p_inva(x, p)
def gamma_q_inva_2(x, q):
    return gamma_q_inva(x, q)

# names of other modules; imported last because the modules refer to each other
from ...policies.error_handling import checked_narrowing_cast
from ...special_functions.detail.erf_inv import erfc_inv
from ...special_functions.gamma import gamma_p, gamma_q
from ...tools.toms748_solve import bracket_and_solve_root_5, eps_tolerance
