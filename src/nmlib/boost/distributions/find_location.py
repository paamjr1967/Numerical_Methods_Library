"""find_location

Copyright John Maddock 2007.
Copyright Paul A. Bristow 2007.

Translated from boost/math/distributions/find_location.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isfinite

function_5 = 'boost::math::find_location<Dist, Policy>&, %1%)'
def find_location(z, p, scale):
    if (not _isfinite(p) or p < 0.0) or p > 1.0:
        return _raise_domain_error(function_5, 'Probability parameter was %1%, but must be >= 0 and <= 1!', p)
    if not _isfinite(z):
        return _raise_domain_error(function_5, 'z parameter was %1%, but must be finite!', z)
    result = [0.0]
    if not check_scale(function_5, scale, (result, 0)):
        return result[0]
    return z - quantile_normal(normal_distribution().init(0.0, 1.0), p) * scale
def find_location_2(z, p, scale):
    if (not _isfinite(p) or p < 0.0) or p > 1.0:
        return _raise_domain_error(function_5, 'Probability parameter was %1%, but must be >= 0 and <= 1!', p)
    if not _isfinite(z):
        return _raise_domain_error(function_5, 'z parameter was %1%, but must be finite!', z)
    result = [0.0]
    if not check_scale(function_5, scale, (result, 0)):
        return result[0]
    return z - quantile_logistic(logistic_distribution().init(0.0, 1.0), p) * scale
def find_location_3(z, p, scale):
    if (not _isfinite(p) or p < 0.0) or p > 1.0:
        return _raise_domain_error(function_5, 'Probability parameter was %1%, but must be >= 0 and <= 1!', p)
    if not _isfinite(z):
        return _raise_domain_error(function_5, 'z parameter was %1%, but must be finite!', z)
    result = [0.0]
    if not check_scale(function_5, scale, (result, 0)):
        return result[0]
    return z - quantile_laplace(laplace_distribution().init(0.0, 1.0), p) * scale
def find_location_4(z, p, scale):
    if (not _isfinite(p) or p < 0.0) or p > 1.0:
        return _raise_domain_error(function_5, 'Probability parameter was %1%, but must be >= 0 and <= 1!', p)
    if not _isfinite(z):
        return _raise_domain_error(function_5, 'z parameter was %1%, but must be finite!', z)
    result = [0.0]
    if not check_scale(function_5, scale, (result, 0)):
        return result[0]
    return z - quantile_cauchy(cauchy_distribution().init(0.0, 1.0), p) * scale
def find_location_5(z, p, scale):
    return find_location(z, p, scale)
def find_location_6(z, p, scale):
    return find_location_2(z, p, scale)
def find_location_7(z, p, scale):
    return find_location_3(z, p, scale)
def find_location_8(z, p, scale):
    return find_location_4(z, p, scale)

# names of other modules; imported last because the modules refer to each other
from ..distributions.cauchy import cauchy_distribution, quantile_cauchy
from ..distributions.detail.common_error_handling import check_scale
from ..distributions.laplace import laplace_distribution, quantile_laplace
from ..distributions.logistic import logistic_distribution, quantile_logistic
from ..distributions.normal import normal_distribution, quantile_normal
