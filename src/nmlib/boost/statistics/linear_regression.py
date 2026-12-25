"""linear_regression

Copyright Nick Thompson, 2019
Copyright Matt Borland, 2021

Translated from boost/math/statistics/linear_regression.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def simple_ordinary_least_squares_with_R_squared_impl(x, y):
    if len(x) <= 1:
        raise _domain_error('At least 2 samples are required to perform a linear regression.')
    if len(x) != len(y):
        raise _domain_error('The same number of samples must be in the independent and dependent variable.')
    temp = means_and_covariance_2(x, y)
    mu_x = temp[0]
    mu_y = temp[1]
    cov_xy = temp[2]
    var_x = variance_3(x)
    if var_x <= 0.0:
        raise _domain_error('Independent variable has no variance; this breaks linear regression.')
    c1 = _div(cov_xy, var_x)
    c0 = mu_y - c1 * mu_x
    squared_residuals = 0.0
    squared_mean_deviation = 0.0
    for i in range(len(y)):
        squared_mean_deviation += (y[i] - mu_y) * (y[i] - mu_y)
        ei = c0 + c1 * x[i] - y[i]
        squared_residuals += ei * ei
    Rsquared = 0.0
    if squared_mean_deviation == 0.0:
        Rsquared = 1.0
    else:
        Rsquared = 1.0 - _div(squared_residuals, squared_mean_deviation)
    return [c0, c1, Rsquared]
def simple_ordinary_least_squares_with_R_squared(x, y):
    return simple_ordinary_least_squares_with_R_squared_impl(x, y)

# names of other modules; imported last because the modules refer to each other
from ..statistics.bivariate_statistics import means_and_covariance_2
from ..statistics.univariate_statistics import variance_3
