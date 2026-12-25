"""hyperexponential

Copyright 2014 Marco Guazzone (marco.guazzone@gmail.com)

Translated from boost/math/distributions/hyperexponential.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isfinite, _isnan

def normalize(v):
    if not (len(v) != 0):
        return
    sum_ = _accumulate((v, 0), (v, len(v)), 0.0)
    final_sum = 0.0
    end = _wr(([(v, len(v))], 0), ((v, len(v))[0], (v, len(v))[1] - 1))
    it = (v, 0)
    while it[1] != end[1]:
        it[0][it[1]] = _div(it[0][it[1]], sum_)
        final_sum += it[0][it[1]]
        it = (it[0], it[1] + 1)
    end[0][end[1]] = 1.0 - final_sum
def check_probabilities(function, probabilities, presult):
    n = len(probabilities)
    sum_ = 0.0
    for i in range(n):
        if (probabilities[i] < 0.0 or probabilities[i] > 1.0) or not _isfinite(probabilities[i]):
            presult[0][presult[1]] = _raise_domain_error(function, 'The elements of parameter "probabilities" must be >= 0 and <= 1, but at least one of them was: %1%.', probabilities[i])
            return False
        sum_ += probabilities[i]
    if abs(sum_ - 1.0) > 4.440892098500626e-16:
        presult[0][presult[1]] = _raise_domain_error(function, 'The elements of parameter "probabilities" must sum to 1, but their sum is: %1%.', sum_)
        return False
    return True
def check_rates(function, rates, presult):
    n = len(rates)
    for i in range(n):
        if rates[i] <= 0.0 or not _isfinite(rates[i]):
            presult[0][presult[1]] = _raise_domain_error(function, 'The elements of parameter "rates" must be > 0, but at least one of them is: %1%.', rates[i])
            return False
    return True
def check_dist_8(function, probabilities, rates, presult):
    if len(probabilities) != len(rates):
        presult[0][presult[1]] = _raise_domain_error(function, 'The parameters "probabilities" and "rates" must have the same length, but their size differ by: %1%.', abs(float(len(probabilities)) - float(len(rates))))
        return False
    return check_probabilities(function, probabilities, presult) and check_rates(function, rates, presult)
def check_x_4(function, x, presult):
    if x < 0.0 or _isnan(x):
        presult[0][presult[1]] = _raise_domain_error(function, 'The random variable must be >= 0, but is: %1%.', x)
        return False
    return True
def check_probability_2(function, p, presult):
    if (p < 0.0 or p > 1.0) or _isnan(p):
        presult[0][presult[1]] = _raise_domain_error(function, 'The probability be >= 0 and <= 1, but is: %1%.', p)
        return False
    return True
def quantile_impl(dist, p, comp):
    function = 'boost::math::quantile(const boost::math::complemented2_type<boost::math::hyperexponential_distribution<%1%>, %1%>&)' if comp else 'boost::math::quantile(const boost::math::hyperexponential_distribution<%1%>&, %1%)'
    result = [0.0]
    if not check_probability_2(function, p, (result, 0)):
        return result[0]
    n = dist.num_phases()
    probs = dist.probabilities()
    rates = dist.rates()
    guess = 0.0
    if comp:
        for i in range(n):
            exp = exponential_distribution().init(rates[i])
            guess += probs[i] * quantile_exponential_complement(complement(exp, p))
    else:
        for i2 in range(n):
            exp2 = exponential_distribution().init(rates[i2])
            guess += probs[i2] * quantile_exponential(exp2, p)
    if n == 1:
        return guess
    q = 0.0
    q = generic_quantile_hyperexponential(hyperexponential_distribution().init(probs, rates), p, guess, comp, function)
    result[0] = checked_narrowing_cast(q, function)
    return result[0]
class hyperexponential_distribution():
    def __init__(self):
        self.probs_ = []
        self.rates_ = []
    def init(self, prob_range, rate_range):
        self.probs_ = _slice((prob_range, 0), (prob_range, len(prob_range)))
        self.rates_ = _slice((rate_range, 0), (rate_range, len(rate_range)))
        normalize(self.probs_)
        err = [0.0]
        check_dist_8('boost::math::hyperexponential_distribution<%1%>::hyperexponential_distribution', self.probs_, self.rates_, (err, 0))
        return self
    def probabilities(self):
        return _cp(self.probs_)
    def rates(self):
        return _cp(self.rates_)
    def num_phases(self):
        return len(self.rates_)
def range__hyperexponential(_a):
    return [0.0, _inf]
def support_hyperexponential(_a):
    return [2.2250738585072014e-308, 1.7976931348623157e+308]
def pdf_hyperexponential(dist, x):
    result = [0.0]
    if not check_x_4('boost::math::pdf(const boost::math::hyperexponential_distribution<%1%>&, %1%)', x, (result, 0)):
        return result[0]
    n = dist.num_phases()
    probs = dist.probabilities()
    rates = dist.rates()
    for i in range(n):
        exp = exponential_distribution().init(rates[i])
        result[0] += probs[i] * pdf_exponential(exp, x)
    return result[0]
def cdf_hyperexponential(dist, x):
    result = [0.0]
    if not check_x_4('boost::math::cdf(const boost::math::hyperexponential_distribution<%1%>&, %1%)', x, (result, 0)):
        return result[0]
    n = dist.num_phases()
    probs = dist.probabilities()
    rates = dist.rates()
    for i in range(n):
        exp = exponential_distribution().init(rates[i])
        result[0] += probs[i] * cdf_exponential(exp, x)
    return result[0]
def quantile_hyperexponential(dist, p):
    return quantile_impl(dist, p, False)
def cdf_hyperexponential_complement(c):
    x = c.param
    dist = c.dist
    result = [0.0]
    if not check_x_4('boost::math::cdf(boost::math::complemented2_type<const boost::math::hyperexponential_distribution<%1%>&, %1%>)', x, (result, 0)):
        return result[0]
    n = dist.num_phases()
    probs = dist.probabilities()
    rates = dist.rates()
    for i in range(n):
        exp = exponential_distribution().init(rates[i])
        result[0] += probs[i] * cdf_exponential_complement(complement(exp, x))
    return result[0]
def quantile_hyperexponential_complement(c):
    p = c.param
    dist = c.dist
    return quantile_impl(dist, p, True)
def mean_hyperexponential(dist):
    result = 0.0
    n = dist.num_phases()
    probs = dist.probabilities()
    rates = dist.rates()
    for i in range(n):
        exp = exponential_distribution().init(rates[i])
        result += probs[i] * mean_exponential(exp)
    return result
def variance_hyperexponential(dist):
    result = 0.0
    n = dist.num_phases()
    probs = dist.probabilities()
    rates = dist.rates()
    for i in range(n):
        result += _div(probs[i], rates[i] * rates[i])
    mean_v = mean_hyperexponential(dist)
    result = 2.0 * result - mean_v * mean_v
    return result
def skewness_hyperexponential(dist):
    n = dist.num_phases()
    probs = dist.probabilities()
    rates = dist.rates()
    s1 = 0.0
    s2 = 0.0
    s3 = 0.0
    for i in range(n):
        p = probs[i]
        r = rates[i]
        r2 = r * r
        r3 = r2 * r
        s1 += _div(p, r)
        s2 += _div(p, r2)
        s3 += _div(p, r3)
    s1s1 = s1 * s1
    num = 6.0 * s3 - (3.0 * (2.0 * s2 - s1s1) + s1s1) * s1
    den = 2.0 * s2 - s1s1
    return _div(num, _pow(den, 1.5))
def kurtosis_hyperexponential(dist):
    n = dist.num_phases()
    probs = dist.probabilities()
    rates = dist.rates()
    s1 = 0.0
    s2 = 0.0
    s3 = 0.0
    s4 = 0.0
    for i in range(n):
        p = probs[i]
        r = rates[i]
        r2 = r * r
        r3 = r2 * r
        r4 = r3 * r
        s1 += _div(p, r)
        s2 += _div(p, r2)
        s3 += _div(p, r3)
        s4 += _div(p, r4)
    s1s1 = s1 * s1
    num = 24.0 * s4 - 24.0 * s3 * s1 + 3.0 * (2.0 * (2.0 * s2 - s1s1) + s1s1) * s1s1
    den = 2.0 * s2 - s1s1
    return _div(num, den * den)
def kurtosis_excess_hyperexponential(dist):
    return kurtosis_hyperexponential(dist) - 3.0
def mode_hyperexponential(_a):
    return 0.0

# names of other modules; imported last because the modules refer to each other
from ..distributions.complement import complement
from ..distributions.detail.generic_quantile import generic_quantile_hyperexponential
from ..distributions.exponential import cdf_exponential, cdf_exponential_complement, exponential_distribution, mean_exponential, pdf_exponential, quantile_exponential, quantile_exponential_complement
from ..policies.error_handling import checked_narrowing_cast
