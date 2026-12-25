"""inverse_gaussian

Copyright John Maddock 2010.
Copyright Paul A. Bristow 2010.
Copyright Matt Borland 2024.

Translated from boost/math/distributions/inverse_gaussian.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

class inverse_gaussian_distribution():
    def __init__(self):
        self.m_mean = 0.0
        self.m_scale = 0.0
    def init(self, l_mean, l_scale):
        self.m_mean = l_mean
        self.m_scale = l_scale
        function = 'boost::math::inverse_gaussian_distribution<%1%>::inverse_gaussian_distribution'
        result = [0.0]
        check_scale(function, l_scale, (result, 0))
        check_location(function, l_mean, (result, 0))
        check_x_gt0(function, l_mean, (result, 0))
        return self
    def mean(self):
        return self.m_mean
    def scale(self):
        return self.m_scale
def support_inverse_gaussian(_a):
    return [0.0, 1.7976931348623157e+308]
def pdf_inverse_gaussian(dist, x):
    scale = dist.scale()
    mean = dist.mean()
    result = [0.0]
    function = 'boost::math::pdf(const inverse_gaussian_distribution<%1%>&, %1%)'
    if 0 == int(check_scale(function, scale, (result, 0))):
        return result[0]
    if 0 == int(check_location(function, mean, (result, 0))):
        return result[0]
    if 0 == int(check_x_gt0(function, mean, (result, 0))):
        return result[0]
    if 0 == int(check_positive_x(function, x, (result, 0))):
        return result[0]
    if x == 0.0:
        return 0.0
    result[0] = _sqrt(_div(scale, 6.283185307179586 * x * x * x)) * _exp(_div(-scale * (x - mean) * (x - mean), 2.0 * x * mean * mean))
    return result[0]
def logpdf_inverse_gaussian(dist, x):
    scale = dist.scale()
    mean = dist.mean()
    result = [-_inf]
    function = 'boost::math::logpdf(const inverse_gaussian_distribution<%1%>&, %1%)'
    if 0 == int(check_scale(function, scale, (result, 0))):
        return result[0]
    if 0 == int(check_location(function, mean, (result, 0))):
        return result[0]
    if 0 == int(check_x_gt0(function, mean, (result, 0))):
        return result[0]
    if 0 == int(check_positive_x(function, x, (result, 0))):
        return result[0]
    if x == 0.0:
        return _nan
    two_pi = 6.283185307179586
    result[0] = (_div(-scale * _pow(mean - x, 2.0), mean * mean * x) + _log(scale) - 3.0 * _log(x) - _log(6.283185307179586))/2.0
    return result[0]
def inverse_gaussian_cdf_second_term(a, b, shape):
    if shape < log_max_value()/4.0 and b * b < -log_min_value():
        return _exp(2.0 * shape) * cdf_normal_complement(complement(normal_distribution().init(0.0, 1.0), b))
    e = _exp((-a * a)/2.0)
    if e == 0.0:
        return 0.0
    z = b/1.4142135623730951
    z_squared = z * z
    return (e * z * upper_gamma_fraction(0.5, z_squared, 2.220446049250313e-16))/3.544907701811032
def cdf_inverse_gaussian(dist, x):
    scale = dist.scale()
    mean = dist.mean()
    function = 'boost::math::cdf(const inverse_gaussian_distribution<%1%>&, %1%)'
    result = [0.0]
    if 0 == int(check_scale(function, scale, (result, 0))):
        return result[0]
    if 0 == int(check_location(function, mean, (result, 0))):
        return result[0]
    if 0 == int(check_x_gt0(function, mean, (result, 0))):
        return result[0]
    if 0 == int(check_positive_x(function, x, (result, 0))):
        return result[0]
    if x == 0.0:
        return 0.0
    n01 = normal_distribution().init(0.0, 1.0)
    n0 = _sqrt(_div(scale, x))
    n0 *= _div(x, mean) - 1.0
    n1 = cdf_normal(n01, n0)
    n3 = _sqrt(_div(scale, x))
    n3 *= _div(x, mean) + 1.0
    result[0] = n1 + inverse_gaussian_cdf_second_term(n0, n3, _div(scale, mean))
    return result[0]
class inverse_gaussian_quantile_functor():
    def __init__(self, dist, p):
        self.distribution = _cp(dist)
        self.prob = p
    def __call__(self, x):
        c = cdf_inverse_gaussian(self.distribution, x)
        fx = c - self.prob
        dx = pdf_inverse_gaussian(self.distribution, x)
        return [fx, dx]
class inverse_gaussian_quantile_complement_functor():
    def __init__(self, dist, p):
        self.distribution = _cp(dist)
        self.prob = p
    def __call__(self, x):
        c = cdf_inverse_gaussian_complement(complement(self.distribution, x))
        fx = c - self.prob
        dx = -pdf_inverse_gaussian(self.distribution, x)
        return [fx, dx]
def guess_ig(p, q, mu, lambda_):
    x = 0.0
    phi = _div(lambda_, mu)
    if phi > 2.0:
        n01 = normal_distribution_2(0.0, 1.0)
        x = mu * _exp(_div(quantile_normal_2(n01, p), _sqrt(phi)) - _div(1.0, 2.0 * phi))
    else:
        ig = inverse_gaussian_distribution().init(mu, lambda_)
        m = mean_inverse_gaussian(ig)
        v = standard_deviation_inverse_gaussian(ig)
        k = _div(m * m, v)
        theta = _div(v, m)
        n01_2 = gamma_distribution().init(k, theta)
        x = quantile_gamma(n01_2, p) if p < q else quantile_gamma_complement(complement(n01_2, q))
    return x
def quantile_inverse_gaussian(dist, p):
    mean = dist.mean()
    scale = dist.scale()
    function = 'boost::math::quantile(const inverse_gaussian_distribution<%1%>&, %1%)'
    result = [0.0]
    if 0 == int(check_scale(function, scale, (result, 0))):
        return result[0]
    if 0 == int(check_location(function, mean, (result, 0))):
        return result[0]
    if 0 == int(check_x_gt0(function, mean, (result, 0))):
        return result[0]
    if 0 == int(check_probability(function, p, (result, 0))):
        return result[0]
    if p == 0.0:
        return 0.0
    if p == 1.0:
        result[0] = _raise_overflow_error(function, 'probability parameter is 1, but must be < 1!')
        return result[0]
    guess = guess_ig(p, 1.0 - p, dist.mean(), dist.scale())
    min_ = [0.0]
    max_ = [1.7976931348623157e+308]
    get_digits = 53
    max_iter = [200]
    func = inverse_gaussian_quantile_functor(_cp(dist), p)
    f0 = func(guess)[0]
    if f0 < 0.0:
        bracket_root_towards_max(_cp(func), guess, f0, (min_, 0), (max_, 0), (max_iter, 0))
    else:
        bracket_root_towards_min(_cp(func), guess, f0, (min_, 0), (max_, 0), (max_iter, 0))
    if guess < min_[0] or guess > max_[0]:
        guess = (min_[0] + max_[0])/2.0
    result[0] = newton_raphson_iterate_2(_cp(func), guess, min_[0], max_[0], get_digits, (max_iter, 0))
    if max_iter[0] >= 200:
        return _raise_evaluation_error(function, 'Unable to locate solution in a reasonable time: either there is no answer to quantile or the answer is infinite.  Current best guess is %1%', result[0])
    return result[0]
def cdf_inverse_gaussian_complement(c):
    scale = c.dist.scale()
    mean = c.dist.mean()
    x = c.param
    function = 'boost::math::cdf(const complement(inverse_gaussian_distribution<%1%>&), %1%)'
    result = [0.0]
    if 0 == int(check_scale(function, scale, (result, 0))):
        return result[0]
    if 0 == int(check_location(function, mean, (result, 0))):
        return result[0]
    if 0 == int(check_x_gt0(function, mean, (result, 0))):
        return result[0]
    if 0 == int(check_positive_x(function, x, (result, 0))):
        return result[0]
    n01 = normal_distribution().init(0.0, 1.0)
    n0 = _sqrt(_div(scale, x))
    n0 *= _div(x, mean) - 1.0
    cdf_1 = cdf_normal_complement(complement(n01, n0))
    n3 = _sqrt(_div(scale, x))
    n3 *= _div(x, mean) + 1.0
    result[0] = cdf_1 - inverse_gaussian_cdf_second_term(n0, n3, _div(scale, mean))
    return result[0]
def quantile_inverse_gaussian_complement(c):
    scale = c.dist.scale()
    mean = c.dist.mean()
    function = 'boost::math::quantile(const complement(inverse_gaussian_distribution<%1%>&), %1%)'
    result = [0.0]
    if 0 == int(check_scale(function, scale, (result, 0))):
        return result[0]
    if 0 == int(check_location(function, mean, (result, 0))):
        return result[0]
    if 0 == int(check_x_gt0(function, mean, (result, 0))):
        return result[0]
    q = c.param
    if 0 == int(check_probability(function, q, (result, 0))):
        return result[0]
    guess = guess_ig(1.0 - q, q, mean, scale)
    min_ = [0.0]
    max_ = [1.7976931348623157e+308]
    get_digits = 53
    max_iter = [200]
    func = inverse_gaussian_quantile_complement_functor(_cp(c.dist), q)
    f0 = func(guess)[0]
    if f0 > 0.0:
        bracket_root_towards_max_2(_cp(func), guess, f0, (min_, 0), (max_, 0), (max_iter, 0))
    else:
        bracket_root_towards_min_2(_cp(func), guess, f0, (min_, 0), (max_, 0), (max_iter, 0))
    if guess < min_[0] or guess > max_[0]:
        guess = (min_[0] + max_[0])/2.0
    result[0] = newton_raphson_iterate_3(_cp(func), guess, min_[0], max_[0], get_digits, (max_iter, 0))
    result[0] = newton_raphson_iterate_3(_cp(func), guess, min_[0], max_[0], get_digits, (max_iter, 0))
    if max_iter[0] >= 200:
        return _raise_evaluation_error(function, 'Unable to locate solution in a reasonable time: either there is no answer to quantile or the answer is infinite.  Current best guess is %1%', result[0])
    return result[0]
def mean_inverse_gaussian(dist):
    return dist.mean()
def standard_deviation_inverse_gaussian(dist):
    scale = dist.scale()
    mean = dist.mean()
    result = _sqrt(_div(mean * mean * mean, scale))
    return result
def mode_inverse_gaussian(dist):
    scale = dist.scale()
    mean = dist.mean()
    result = mean * (_sqrt(1.0 + _div(9.0 * mean * mean, 4.0 * scale * scale)) - _div(3.0 * mean, 2.0 * scale))
    return result
def skewness_inverse_gaussian(dist):
    scale = dist.scale()
    mean = dist.mean()
    result = 3.0 * _sqrt(_div(mean, scale))
    return result
def kurtosis_inverse_gaussian(dist):
    scale = dist.scale()
    mean = dist.mean()
    result = _div(15.0 * mean, scale) - 3.0
    return result
def kurtosis_excess_inverse_gaussian(dist):
    scale = dist.scale()
    mean = dist.mean()
    result = _div(15.0 * mean, scale)
    return result

# names of other modules; imported last because the modules refer to each other
from ..distributions.complement import complement
from ..distributions.detail.common_error_handling import check_location, check_positive_x, check_probability, check_scale, check_x_gt0
from ..distributions.gamma import gamma_distribution, quantile_gamma, quantile_gamma_complement
from ..distributions.normal import cdf_normal, cdf_normal_complement, normal_distribution, normal_distribution_2, quantile_normal_2
from ..special_functions.gamma import upper_gamma_fraction
from ..tools.precision import log_max_value, log_min_value
from ..tools.roots import bracket_root_towards_max, bracket_root_towards_max_2, bracket_root_towards_min, bracket_root_towards_min_2, newton_raphson_iterate_2, newton_raphson_iterate_3
