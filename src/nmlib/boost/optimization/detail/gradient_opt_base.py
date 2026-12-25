"""gradient_opt_base

Copyright Maksym Zhelyenzyakov 2025-2026.

Translated from boost/math/optimization/detail/gradient_opt_base.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *

class abstract_optimizer():
    _shared = ('objective_', 'x_')
    def derived(self):
        return self
    def step_impl(self):
        self.grad_eval_((self.__dict__, 'objective_'), self.x_, self.obj_eval_, (self.__dict__, 'obj_v_'), self.g_)
        i = 0
        while i < len(self.x_):
            self.update_((self.x_, i), (self.g_, i))
            i += 1
    def __init__(self, objective, x, ip, oep, gep, up):
        self.objective_ = objective
        self.x_ = x
        self.g_ = []
        self.obj_eval_ = oep
        self.grad_eval_ = gep
        self.init_ = ip
        self.update_ = up
        self.obj_v_ = 0.0
        self.init_(self.x_)
        _resize(self.g_, len(self.x_), lambda: 0.0)
    def arguments(self):
        return self.derived().x_
    def objective_value(self):
        return (self.derived().__dict__, 'obj_v_')
    def gradients(self):
        return self.derived().g_
