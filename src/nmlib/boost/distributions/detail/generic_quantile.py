"""generic_quantile

Copyright John Maddock 2008.

Translated from boost/math/distributions/detail/generic_quantile.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *

class generic_quantile_finder():
    def __init__(self, d, t, c):
        self.dist = _cp(d)
        self.target = t
        self.comp = c
    def __call__(self, x):
        return self.target - cdf_hyperexponential_complement(complement(self.dist, x)) if self.comp else cdf_hyperexponential(self.dist, x) - self.target
class generic_quantile_finder_2():
    def __init__(self, d, t, c):
        self.dist = _cp(d)
        self.target = t
        self.comp = c
    def __call__(self, x):
        return self.target - cdf_non_central_chi_squared_complement(complement(self.dist, x)) if self.comp else cdf_non_central_chi_squared(self.dist, x) - self.target
class generic_quantile_finder_3():
    def __init__(self, d, t, c):
        self.dist = _cp(d)
        self.target = t
        self.comp = c
    def __call__(self, x):
        return self.target - cdf_non_central_t_complement(complement(self.dist, x)) if self.comp else cdf_non_central_t(self.dist, x) - self.target
def check_range_result(x, function):
    if x >= 0.0 and x < 2.2250738585072014e-308:
        return 0.0
    if x <= -1.7976931348623157e+308:
        return -_raise_overflow_error(function, None)
    if x >= 1.7976931348623157e+308:
        return _raise_overflow_error(function, None)
    return x
def generic_quantile_hyperexponential(dist, p, guess, comp, function):
    from ...distributions.hyperexponential import range__hyperexponential
    if p == 0.0:
        return check_range_result(range__hyperexponential(dist)[1], function) if comp else check_range_result(range__hyperexponential(dist)[0], function)
    if p == 1.0:
        return check_range_result(range__hyperexponential(dist)[1], function) if not comp else check_range_result(range__hyperexponential(dist)[0], function)
    f = generic_quantile_finder(dist, p, comp)
    tol = eps_tolerance(50)
    max_iter = [200]
    ir = bracket_and_solve_root_7(_cp(f), guess, 2.0, True, _cp(tol), (max_iter, 0))
    result = ir[0] + (ir[1] - ir[0])/2.0
    if max_iter[0] >= 200:
        return _raise_evaluation_error(function, 'Unable to locate solution in a reasonable time: either there is no answer to quantile or the answer is infinite.  Current best guess is %1%', result)
    return result
def generic_quantile_non_central_chi_squared(dist, p, guess, comp, function):
    from ...distributions.non_central_chi_squared import range__non_central_chi_squared
    if p == 0.0:
        return check_range_result(range__non_central_chi_squared(dist)[1], function) if comp else check_range_result(range__non_central_chi_squared(dist)[0], function)
    if p == 1.0:
        return check_range_result(range__non_central_chi_squared(dist)[1], function) if not comp else check_range_result(range__non_central_chi_squared(dist)[0], function)
    f = generic_quantile_finder_2(dist, p, comp)
    tol = eps_tolerance(50)
    max_iter = [200]
    ir = bracket_and_solve_root_8(_cp(f), guess, 2.0, True, _cp(tol), (max_iter, 0))
    result = ir[0] + (ir[1] - ir[0])/2.0
    if max_iter[0] >= 200:
        return _raise_evaluation_error(function, 'Unable to locate solution in a reasonable time: either there is no answer to quantile or the answer is infinite.  Current best guess is %1%', result)
    return result
def generic_quantile_non_central_t(dist, p, guess, comp, function):
    from ...distributions.non_central_t import range__non_central_t
    if p == 0.0:
        return check_range_result(range__non_central_t(dist)[1], function) if comp else check_range_result(range__non_central_t(dist)[0], function)
    if p == 1.0:
        return check_range_result(range__non_central_t(dist)[1], function) if not comp else check_range_result(range__non_central_t(dist)[0], function)
    f = generic_quantile_finder_3(dist, p, comp)
    tol = eps_tolerance(50)
    max_iter = [200]
    ir = bracket_and_solve_root_9(_cp(f), guess, 2.0, True, _cp(tol), (max_iter, 0))
    result = ir[0] + (ir[1] - ir[0])/2.0
    if max_iter[0] >= 200:
        return _raise_evaluation_error(function, 'Unable to locate solution in a reasonable time: either there is no answer to quantile or the answer is infinite.  Current best guess is %1%', result)
    return result

# names of other modules; imported last because the modules refer to each other
from ...distributions.complement import complement
from ...distributions.hyperexponential import cdf_hyperexponential, cdf_hyperexponential_complement
from ...distributions.non_central_chi_squared import cdf_non_central_chi_squared, cdf_non_central_chi_squared_complement
from ...distributions.non_central_t import cdf_non_central_t, cdf_non_central_t_complement
from ...tools.toms748_solve import bracket_and_solve_root_7, bracket_and_solve_root_8, bracket_and_solve_root_9, eps_tolerance
