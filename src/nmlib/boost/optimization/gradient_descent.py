"""gradient_descent

Copyright Maksym Zhelyenzyakov 2025-2026.

Translated from boost/math/optimization/gradient_descent.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from ..optimization.detail.gradient_opt_base import abstract_optimizer

class gradient_descent_update_policy():
    def __init__(self):
        self.lr_ = 0.0
    def init(self, lr):
        self.lr_ = lr
        return self
    def __call__(self, x, g):
        x[0][x[1]] -= self.lr_ * g[0][g[1]]
class gradient_descent(abstract_optimizer):
    def __init__(self, _a, _a2, _a3, _a4, _a5, _a6):
        abstract_optimizer.__init__(self, _a, _a2, _a3, _a4, _a5, _a6)
    def step(self):
        self.step_impl()
def make_gradient_descent(obj, x, lr, ip, oep, gep):
    return gradient_descent(obj, x, ip, oep, gep, gradient_descent_update_policy().init(lr[0][lr[1]]))
