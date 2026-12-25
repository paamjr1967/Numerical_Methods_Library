"""find_scale

Copyright John Maddock 2007.
Copyright Paul A. Bristow 2007.

Translated from boost/math/distributions/find_scale.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isfinite

_function_6 = None
def function_6():
    global _function_6
    if _function_6 is None:
        _function_6 = 'boost::math::find_scale<Dist, Policy>(%1%, %1%, %1%, Policy)'
    return _function_6
def find_scale(z, p, location):
    if (not _isfinite(p) or p < 0.0) or p > 1.0:
        return _raise_domain_error(function_6(), 'Probability parameter was %1%, but must be >= 0 and <= 1!', p)
    if not _isfinite(z):
        return _raise_domain_error(function_6(), 'find_scale z parameter was %1%, but must be finite!', z)
    if not _isfinite(location):
        return _raise_domain_error(function_6(), 'find_scale location parameter was %1%, but must be finite!', location)
    result = _div(z - location, quantile_normal(normal_distribution().init(0.0, 1.0), p))
    if result <= 0.0:
        _raise_evaluation_error(function_6(), 'Computed scale (%1%) is <= 0! Was the complement intended?', result)
    return result
def find_scale_2(z, p, location):
    if (not _isfinite(p) or p < 0.0) or p > 1.0:
        return _raise_domain_error(function_6(), 'Probability parameter was %1%, but must be >= 0 and <= 1!', p)
    if not _isfinite(z):
        return _raise_domain_error(function_6(), 'find_scale z parameter was %1%, but must be finite!', z)
    if not _isfinite(location):
        return _raise_domain_error(function_6(), 'find_scale location parameter was %1%, but must be finite!', location)
    result = _div(z - location, quantile_logistic(logistic_distribution().init(0.0, 1.0), p))
    if result <= 0.0:
        _raise_evaluation_error(function_6(), 'Computed scale (%1%) is <= 0! Was the complement intended?', result)
    return result
def find_scale_3(z, p, location):
    if (not _isfinite(p) or p < 0.0) or p > 1.0:
        return _raise_domain_error(function_6(), 'Probability parameter was %1%, but must be >= 0 and <= 1!', p)
    if not _isfinite(z):
        return _raise_domain_error(function_6(), 'find_scale z parameter was %1%, but must be finite!', z)
    if not _isfinite(location):
        return _raise_domain_error(function_6(), 'find_scale location parameter was %1%, but must be finite!', location)
    result = _div(z - location, quantile_laplace(laplace_distribution().init(0.0, 1.0), p))
    if result <= 0.0:
        _raise_evaluation_error(function_6(), 'Computed scale (%1%) is <= 0! Was the complement intended?', result)
    return result
def find_scale_4(z, p, location):
    if (not _isfinite(p) or p < 0.0) or p > 1.0:
        return _raise_domain_error(function_6(), 'Probability parameter was %1%, but must be >= 0 and <= 1!', p)
    if not _isfinite(z):
        return _raise_domain_error(function_6(), 'find_scale z parameter was %1%, but must be finite!', z)
    if not _isfinite(location):
        return _raise_domain_error(function_6(), 'find_scale location parameter was %1%, but must be finite!', location)
    result = _div(z - location, quantile_cauchy(cauchy_distribution().init(0.0, 1.0), p))
    if result <= 0.0:
        _raise_evaluation_error(function_6(), 'Computed scale (%1%) is <= 0! Was the complement intended?', result)
    return result
def find_scale_5(z, p, location):
    return find_scale(z, p, location)
def find_scale_6(z, p, location):
    return find_scale_2(z, p, location)
def find_scale_7(z, p, location):
    return find_scale_3(z, p, location)
def find_scale_8(z, p, location):
    return find_scale_4(z, p, location)

# names of other modules; imported last because the modules refer to each other
from ..distributions.cauchy import cauchy_distribution, quantile_cauchy
from ..distributions.laplace import laplace_distribution, quantile_laplace
from ..distributions.logistic import logistic_distribution, quantile_logistic
from ..distributions.normal import normal_distribution, quantile_normal
