"""differentiable_opt_utilties

Copyright Maksym Zhelyenzyakov 2025-2026.

Translated from boost/math/optimization/detail/differentiable_opt_utilties.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *

def dot(x, y):
    return _inner_product((x, 0), (x, len(x)), (y, 0), 0.0)
def norm_2(x):
    return _sqrt(dot(x, x))
def scale(x, alpha):
    _t1 = x
    for _t2 in range(len(_t1)):
        xi = (_t1, _t2)
        xi[0][xi[1]] *= alpha
def axpy(alpha, x, y):
    n = len(x)
    for i in range(n):
        y[i] += alpha * x[i]
