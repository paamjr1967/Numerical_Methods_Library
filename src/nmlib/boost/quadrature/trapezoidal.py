"""trapezoidal

Copyright Nick Thompson, 2017

Translated from boost/math/quadrature/trapezoidal.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isfinite

_function_48 = None
def function_48():
    global _function_48
    if _function_48 is None:
        _function_48 = 'boost::math::quadrature::trapezoidal<%1%>(F, %1%, %1%, %1%)'
    return _function_48
def trapezoidal(f, a, b, tol, max_refinements, error_estimate, L1):
    if not _isfinite(a):
        return _raise_domain_error(function_48(), 'Left endpoint of integration must be finite for adaptive trapezoidal integration but got a = %1%.\n', a)
    if not _isfinite(b):
        return _raise_domain_error(function_48(), 'Right endpoint of integration must be finite for adaptive trapezoidal integration but got b = %1%.\n', b)
    if a == b:
        return 0.0
    if a > b:
        return -trapezoidal(f, b, a, tol, max_refinements, error_estimate, L1)
    ya = f(a)
    yb = f(b)
    h = (b - a) * 0.5
    I0 = (ya + yb) * h
    IL0 = (abs(ya) + abs(yb)) * h
    yh = f(a + h)
    I1 = 0.0
    I1 = I0 * 0.5 + yh * h
    IL1 = IL0 * 0.5 + abs(yh) * h
    k = 2
    error = abs(I0 - I1)
    while k < 5 or (k < max_refinements and error > tol * IL1):
        I0 = I1
        IL0 = IL1
        I1 = I0 * 0.5
        IL1 = IL0 * 0.5
        p = (1 << k) & 0xffffffffffffffff
        h *= 0.5
        sum_ = 0.0
        absum = 0.0
        j = 1
        while j < p:
            y = f(a + float(j) * h)
            sum_ += y
            absum += abs(y)
            j = j + 2
        I1 += sum_ * h
        IL1 += absum * h
        k += 1
        error = abs(I0 - I1)
    if error_estimate is not None:
        error_estimate[0][error_estimate[1]] = error
    if L1 is not None:
        L1[0][L1[1]] = IL1
    return I1
def trapezoidal_2(f, a, b, tol, max_refinements, error_estimate, L1):
    return trapezoidal(f, a, b, tol, max_refinements, error_estimate, L1)
