"""common_error_handling

Copyright John Maddock 2006, 2007.
Copyright Paul A. Bristow 2006, 2007, 2012.
Copyright Matt Borland 2024

Translated from boost/math/distributions/detail/common_error_handling.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *
from ..._own import _isfinite, _isnan

def check_probability(function, prob, result):
    if (prob < 0.0 or prob > 1.0) or not _isfinite(prob):
        result[0][result[1]] = _raise_domain_error(function, 'Probability argument is %1%, but must be >= 0 and <= 1 !', prob)
        return False
    return True
def check_df(function, df, result):
    if df <= 0.0 or not _isfinite(df):
        result[0][result[1]] = _raise_domain_error(function, 'Degrees of freedom argument is %1%, but must be > 0 !', df)
        return False
    return True
def check_df_gt0_to_inf(function, df, result):
    if df <= 0.0 or _isnan(df):
        result[0][result[1]] = _raise_domain_error(function, 'Degrees of freedom argument is %1%, but must be > 0 !', df)
        return False
    return True
def check_scale(function, scale, result):
    if scale <= 0.0 or not _isfinite(scale):
        result[0][result[1]] = _raise_domain_error(function, 'Scale parameter is %1%, but must be > 0 !', scale)
        return False
    return True
def check_location(function, location, result):
    if not _isfinite(location):
        result[0][result[1]] = _raise_domain_error(function, 'Location parameter is %1%, but must be finite!', location)
        return False
    return True
def check_x_3(function, x, result):
    if not _isfinite(x):
        result[0][result[1]] = _raise_domain_error(function, 'Random variate x is %1%, but must be finite!', x)
        return False
    return True
def check_x_not_NaN(function, x, result):
    if _isnan(x):
        result[0][result[1]] = _raise_domain_error(function, 'Random variate x is %1%, but must be finite or + or - infinity!', x)
        return False
    return True
def check_x_gt0(function, x, result):
    if x <= 0.0:
        result[0][result[1]] = _raise_domain_error(function, 'Random variate x is %1%, but must be > 0!', x)
        return False
    return True
def check_positive_x(function, x, result):
    if not _isfinite(x) or x < 0.0:
        result[0][result[1]] = _raise_domain_error(function, 'Random variate x is %1%, but must be finite and >= 0!', x)
        return False
    return True
def check_non_centrality(function, ncp, result):
    if (ncp < 0.0 or not _isfinite(ncp)) or ncp > 9.223372036854776e+18:
        result[0][result[1]] = _raise_domain_error(function, 'Non centrality parameter is %1%, but must be > 0, and a countable value such that x+1 != x', ncp)
        return False
    return True
def check_finite(function, x, result):
    if not _isfinite(x):
        result[0][result[1]] = _raise_domain_error(function, 'Parameter is %1%, but must be finite !', x)
        return False
    return True
