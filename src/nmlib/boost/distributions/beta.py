"""beta

Copyright John Maddock 2006.
Copyright Paul A. Bristow 2006.
Copyright Matt Borland 2023.

Translated from boost/math/distributions/beta.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isfinite

def check_alpha(function, alpha, result):
    if not _isfinite(alpha) or alpha <= 0.0:
        result[0][result[1]] = _raise_domain_error(function, 'Alpha argument is %1%, but must be > 0 !', alpha)
        return False
    return True
def check_beta(function, beta, result):
    if not _isfinite(beta) or beta <= 0.0:
        result[0][result[1]] = _raise_domain_error(function, 'Beta argument is %1%, but must be > 0 !', beta)
        return False
    return True
def check_prob_2(function, p, result):
    if (p < 0.0 or p > 1.0) or not _isfinite(p):
        result[0][result[1]] = _raise_domain_error(function, 'Probability argument is %1%, but must be >= 0 and <= 1 !', p)
        return False
    return True
def check_x_2(function, x, result):
    if (not _isfinite(x) or x < 0.0) or x > 1.0:
        result[0][result[1]] = _raise_domain_error(function, 'x argument is %1%, but must be >= 0 and <= 1 !', x)
        return False
    return True
def check_dist_5(function, alpha, beta, result):
    return check_alpha(function, alpha, result) and check_beta(function, beta, result)
def check_dist_and_x_2(function, alpha, beta, x, result):
    return check_dist_5(function, alpha, beta, result) and check_x_2(function, x, result)
def check_dist_and_prob_3(function, alpha, beta, p, result):
    return check_dist_5(function, alpha, beta, result) and check_prob_2(function, p, result)
class beta_distribution():
    def __init__(self):
        self.m_alpha = 0.0
        self.m_beta = 0.0
    def init(self, l_alpha, l_beta):
        self.m_alpha = l_alpha
        self.m_beta = l_beta
        result = [0.0]
        check_dist_5('boost::math::beta_distribution<%1%>::beta_distribution', self.m_alpha, self.m_beta, (result, 0))
        return self
    def alpha(self):
        return self.m_alpha
    def beta(self):
        return self.m_beta
class beta_distribution_2():
    def __init__(self, l_alpha, l_beta):
        self.m_alpha = l_alpha
        self.m_beta = l_beta
        result = [0.0]
        check_dist_5('boost::math::beta_distribution<%1%>::beta_distribution', self.m_alpha, self.m_beta, (result, 0))
    def alpha(self):
        return self.m_alpha
    def beta(self):
        return self.m_beta
def support_beta(_a):
    return [0.0, 1.0]
def mean_beta(dist):
    return _div(dist.alpha(), dist.alpha() + dist.beta())
def variance_beta(dist):
    a = dist.alpha()
    b = dist.beta()
    return _div(a * b, (a + b) * (a + b) * (a + b + 1.0))
def mode_beta(dist):
    function = 'boost::math::mode(beta_distribution<%1%> const&)'
    result = 0.0
    if dist.alpha() <= 1.0:
        result = _raise_domain_error(function, 'mode undefined for alpha = %1%, must be > 1!', dist.alpha())
        return result
    if dist.beta() <= 1.0:
        result = _raise_domain_error(function, 'mode undefined for beta = %1%, must be > 1!', dist.beta())
        return result
    a = dist.alpha()
    b = dist.beta()
    return _div(a - 1.0, a + b - 2.0)
def skewness_beta(dist):
    a = dist.alpha()
    b = dist.beta()
    return _div(2.0 * (b - a) * _sqrt(a + b + 1.0), (a + b + 2.0) * _sqrt(a * b))
def kurtosis_excess_beta(dist):
    a = dist.alpha()
    b = dist.beta()
    a_2 = a * a
    n = 6.0 * (a_2 * a - a_2 * (2.0 * b - 1.0) + b * b * (b + 1.0) - 2.0 * a * b * (b + 2.0))
    d = a * b * (a + b + 2.0) * (a + b + 3.0)
    return _div(n, d)
def kurtosis_beta(dist):
    return 3.0 + kurtosis_excess_beta(dist)
def pdf_beta(dist, x):
    function = 'boost::math::pdf(beta_distribution<%1%> const&, %1%)'
    a = dist.alpha()
    b = dist.beta()
    result = [0.0]
    if 0 == int(check_dist_and_x_2(function, a, b, x, (result, 0))):
        return result[0]
    if x == 0.0:
        if a == 1.0:
            return _div(1.0, beta_5(a, b))
        elif a < 1.0:
            _raise_overflow_error(function, None)
        else:
            return 0.0
    elif x == 1.0:
        if b == 1.0:
            return _div(1.0, beta_5(a, b))
        elif b < 1.0:
            _raise_overflow_error(function, None)
        else:
            return 0.0
    return ibeta_derivative(a, b, x)
def pdf_beta_2(dist, x):
    function = 'boost::math::pdf(beta_distribution<%1%> const&, %1%)'
    a = dist.alpha()
    b = dist.beta()
    result = [0.0]
    if 0 == int(check_dist_and_x_2(function, a, b, x, (result, 0))):
        return result[0]
    if x == 0.0:
        if a == 1.0:
            return _div(1.0, beta_5(a, b))
        elif a < 1.0:
            _raise_overflow_error(function, None)
        else:
            return 0.0
    elif x == 1.0:
        if b == 1.0:
            return _div(1.0, beta_5(a, b))
        elif b < 1.0:
            _raise_overflow_error(function, None)
        else:
            return 0.0
    return ibeta_derivative(a, b, x)
def cdf_beta(dist, x):
    function = 'boost::math::cdf(beta_distribution<%1%> const&, %1%)'
    a = dist.alpha()
    b = dist.beta()
    result = [0.0]
    if 0 == int(check_dist_and_x_2(function, a, b, x, (result, 0))):
        return result[0]
    if x == 0.0:
        return 0.0
    elif x == 1.0:
        return 1.0
    return ibeta(a, b, x)
def cdf_beta_complement(c):
    function = 'boost::math::cdf(beta_distribution<%1%> const&, %1%)'
    x = c.param
    dist = c.dist
    a = dist.alpha()
    b = dist.beta()
    result = [0.0]
    if 0 == int(check_dist_and_x_2(function, a, b, x, (result, 0))):
        return result[0]
    if x == 0.0:
        return 1.0
    elif x == 1.0:
        return 0.0
    return ibetac(a, b, x)
def logcdf_beta(dist, x):
    function = 'boost::math::logcdf(beta_distribution<%1%> const&, %1%)'
    a = dist.alpha()
    b = dist.beta()
    result = [0.0]
    if 0 == int(check_dist_and_x_2(function, a, b, x, (result, 0))):
        return result[0]
    if x == 0.0:
        return _log(0.0)
    elif x == 1.0:
        return 0.0
    return libeta(a, b, x)
def quantile_beta(dist, p):
    function = 'boost::math::quantile(beta_distribution<%1%> const&, %1%)'
    result = [0.0]
    a = dist.alpha()
    b = dist.beta()
    if 0 == int(check_dist_and_prob_3(function, a, b, p, (result, 0))):
        return result[0]
    if p == 0.0:
        return 0.0
    if p == 1.0:
        return 1.0
    return ibeta_inv(a, b, p, None)
def quantile_beta_complement(c):
    function = 'boost::math::quantile(beta_distribution<%1%> const&, %1%)'
    q = c.param
    dist = c.dist
    result = [0.0]
    a = dist.alpha()
    b = dist.beta()
    if 0 == int(check_dist_and_prob_3(function, a, b, q, (result, 0))):
        return result[0]
    if q == 1.0:
        return 0.0
    if q == 0.0:
        return 1.0
    return ibetac_inv(a, b, q, None)

# names of other modules; imported last because the modules refer to each other
from ..special_functions.beta import beta_5, ibeta, ibeta_derivative, ibetac, libeta
from ..special_functions.detail.ibeta_inverse import ibeta_inv, ibetac_inv
