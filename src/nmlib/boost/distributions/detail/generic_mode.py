"""generic_mode

Copyright John Maddock 2008.

Translated from boost/math/distributions/detail/generic_mode.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *

class pdf_minimizer():
    def __init__(self, d):
        self.dist = _cp(d)
    def __call__(self, x):
        return -pdf_non_central_beta(self.dist, x)
class pdf_minimizer_2():
    def __init__(self, d):
        self.dist = _cp(d)
    def __call__(self, x):
        return -pdf_non_central_chi_squared(self.dist, x)
class pdf_minimizer_3():
    def __init__(self, d):
        self.dist = _cp(d)
    def __call__(self, x):
        return -pdf_non_central_f(self.dist, x)
class pdf_minimizer_4():
    def __init__(self, d):
        self.dist = _cp(d)
    def __call__(self, x):
        return -pdf_non_central_t(self.dist, x)
def generic_find_mode_non_central_chi_squared(dist, guess, function, step):
    from ...distributions.non_central_chi_squared import pdf_non_central_chi_squared
    maxval = 0.0
    upper_bound = guess
    lower_bound = 0.0
    v = pdf_non_central_chi_squared(dist, guess)
    if v == 0.0:
        return _raise_evaluation_error(function, 'Could not locate a starting location for the search for the mode, original guess was %1%', guess)
    while True:
        maxval = v
        if step != 0.0:
            upper_bound += step
        else:
            upper_bound *= 2.0
        v = pdf_non_central_chi_squared(dist, upper_bound)
        if not maxval < v: break
    lower_bound = upper_bound
    while True:
        maxval = v
        if step != 0.0:
            lower_bound -= step
        else:
            lower_bound = lower_bound/2.0
        v = pdf_non_central_chi_squared(dist, lower_bound)
        if not maxval < v: break
    max_iter = [200]
    result = brent_find_minima_3(pdf_minimizer_2(dist), lower_bound, upper_bound, 53, (max_iter, 0))[0]
    if max_iter[0] >= 200:
        return _raise_evaluation_error(function, 'Unable to locate solution in a reasonable time: either there is no answer to the mode of the distribution or the answer is infinite.  Current best guess is %1%', result)
    return result
def generic_find_mode_non_central_f(dist, guess, function, step):
    from ...distributions.non_central_f import pdf_non_central_f
    maxval = 0.0
    upper_bound = guess
    lower_bound = 0.0
    v = pdf_non_central_f(dist, guess)
    if v == 0.0:
        return _raise_evaluation_error(function, 'Could not locate a starting location for the search for the mode, original guess was %1%', guess)
    while True:
        maxval = v
        if step != 0.0:
            upper_bound += step
        else:
            upper_bound *= 2.0
        v = pdf_non_central_f(dist, upper_bound)
        if not maxval < v: break
    lower_bound = upper_bound
    while True:
        maxval = v
        if step != 0.0:
            lower_bound -= step
        else:
            lower_bound = lower_bound/2.0
        v = pdf_non_central_f(dist, lower_bound)
        if not maxval < v: break
    max_iter = [200]
    result = brent_find_minima_4(pdf_minimizer_3(dist), lower_bound, upper_bound, 53, (max_iter, 0))[0]
    if max_iter[0] >= 200:
        return _raise_evaluation_error(function, 'Unable to locate solution in a reasonable time: either there is no answer to the mode of the distribution or the answer is infinite.  Current best guess is %1%', result)
    return result
def generic_find_mode_non_central_t(dist, guess, function, step):
    from ...distributions.non_central_t import pdf_non_central_t
    maxval = 0.0
    upper_bound = guess
    lower_bound = 0.0
    v = pdf_non_central_t(dist, guess)
    if v == 0.0:
        return _raise_evaluation_error(function, 'Could not locate a starting location for the search for the mode, original guess was %1%', guess)
    while True:
        maxval = v
        if step != 0.0:
            upper_bound += step
        else:
            upper_bound *= 2.0
        v = pdf_non_central_t(dist, upper_bound)
        if not maxval < v: break
    lower_bound = upper_bound
    while True:
        maxval = v
        if step != 0.0:
            lower_bound -= step
        else:
            lower_bound = lower_bound/2.0
        v = pdf_non_central_t(dist, lower_bound)
        if not maxval < v: break
    max_iter = [200]
    result = brent_find_minima_5(pdf_minimizer_4(dist), lower_bound, upper_bound, 53, (max_iter, 0))[0]
    if max_iter[0] >= 200:
        return _raise_evaluation_error(function, 'Unable to locate solution in a reasonable time: either there is no answer to the mode of the distribution or the answer is infinite.  Current best guess is %1%', result)
    return result
def generic_find_mode_01(dist, guess, function):
    from ...distributions.non_central_beta import pdf_non_central_beta
    maxval = 0.0
    upper_bound = guess
    lower_bound = 0.0
    v = pdf_non_central_beta(dist, guess)
    while True:
        maxval = v
        upper_bound = 1.0 - (1.0 - upper_bound)/2.0
        if upper_bound == 1.0:
            return 1.0
        v = pdf_non_central_beta(dist, upper_bound)
        if not maxval < v: break
    lower_bound = upper_bound
    while True:
        maxval = v
        lower_bound = lower_bound/2.0
        if lower_bound < 2.2250738585072014e-308:
            return 0.0
        v = pdf_non_central_beta(dist, lower_bound)
        if not maxval < v: break
    max_iter = [200]
    result = brent_find_minima_2(pdf_minimizer(dist), lower_bound, upper_bound, 53, (max_iter, 0))[0]
    if max_iter[0] >= 200:
        return _raise_evaluation_error(function, 'Unable to locate solution in a reasonable time: either there is no answer to the mode of the distribution or the answer is infinite.  Current best guess is %1%', result)
    return result

# names of other modules; imported last because the modules refer to each other
from ...distributions.non_central_beta import pdf_non_central_beta
from ...distributions.non_central_chi_squared import pdf_non_central_chi_squared
from ...distributions.non_central_f import pdf_non_central_f
from ...distributions.non_central_t import pdf_non_central_t
from ...tools.minima import brent_find_minima_2, brent_find_minima_3, brent_find_minima_4, brent_find_minima_5
