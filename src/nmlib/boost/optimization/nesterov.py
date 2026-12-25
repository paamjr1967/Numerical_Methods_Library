"""nesterov

Copyright Maksym Zhelyenzyakov 2025-2026.

Translated from boost/math/optimization/nesterov.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from ..optimization.detail.gradient_opt_base import abstract_optimizer

class nesterov_update_policy():
    def __init__(self):
        self.lr_ = 0.0
        self.mu_ = 0.0
    def init(self, lr, mu):
        self.lr_ = lr
        self.mu_ = mu
        return self
    def __call__(self, x, g, v):
        v_prev = v[0][v[1]]
        v[0][v[1]] = self.mu_ * v[0][v[1]] - self.lr_ * g[0][g[1]]
        x[0][x[1]] += -self.mu_ * v_prev + (1.0 + self.mu_) * v[0][v[1]]
class nesterov_accelerated_gradient(abstract_optimizer):
    def __init__(self, objective, x, ip, oep, gep, up):
        abstract_optimizer.__init__(self, objective, x, ip, oep, gep, up)
        self.v_ = [0.0]*len(x)
    def step(self):
        x = self.arguments()
        g = self.gradients()
        obj = self.objective_value()
        obj_eval = self.obj_eval_
        grad_eval = self.grad_eval_
        objective = (self.__dict__, 'objective_')
        update = self.update_
        grad_eval(objective, x, obj_eval, obj, g)
        for i in range(len(x)):
            update((x, i), (g, i), (self.v_, i))
def make_nag(obj, x, lr, mu, ip, oep, gep):
    return nesterov_accelerated_gradient(obj, x, ip, oep, gep, nesterov_update_policy().init(lr, mu))
