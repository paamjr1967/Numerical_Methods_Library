"""line_search_policies

Copyright Maksym Zhelyenzyakov 2025-2026.

Translated from boost/math/optimization/detail/line_search_policies.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *

class strong_wolfe_line_search_policy():
    def __init__(self):
        self.alpha0_ = 0.0
        self.c1_ = 0.0
        self.c2_ = 0.0
        self.rho_ = 0.0
        self.max_iter_ = 0
    def init(self, alpha0, c1, c2, rho, max_iter):
        self.alpha0_ = alpha0
        self.c1_ = c1
        self.c2_ = c2
        self.rho_ = rho
        self.max_iter_ = max_iter
        return self
    def __call__(self, objective, obj_eval, grad_eval, x, g, p, f_x):
        gTp0 = dot(g, p)
        alpha_prev = 0.0
        f_prev = f_x
        alpha = self.alpha0_
        x_trial = []
        g_trial = [0.0]*len(g)
        i = 0
        while i < self.max_iter_:
            x_trial = _cp(x)
            axpy(alpha, p, x_trial)
            f_trial = [obj_eval(objective, x_trial)]
            if f_trial[0] > f_x + self.c1_ * alpha * gTp0 or (i > 0 and f_trial[0] >= f_prev):
                return self.zoom(objective, obj_eval, grad_eval, x, p, f_x, gTp0, alpha_prev, alpha)
            grad_eval(objective, x_trial, obj_eval, (f_trial, 0), g_trial)
            gTp = dot(g_trial, p)
            if abs(gTp) <= self.c2_ * abs(gTp0):
                return alpha
            if gTp >= 0.0:
                return self.zoom(objective, obj_eval, grad_eval, x, p, f_x, gTp0, alpha, alpha_prev)
            alpha_prev = alpha
            f_prev = f_trial[0]
            alpha *= self.rho_
            i += 1
        return alpha
    def zoom(self, objective, obj_eval, grad_eval, x, p, f_x, gTp0, alpha_lo, alpha_hi):
        x_trial = []
        g_trial = [0.0]*len(p)
        iter_ = 0
        while iter_ < self.max_iter_:
            alpha_mid = 0.5 * (alpha_lo + alpha_hi)
            x_trial = _cp(x)
            axpy(alpha_mid, p, x_trial)
            f_mid = [0.0]
            grad_eval(objective, x_trial, obj_eval, (f_mid, 0), g_trial)
            gTp_mid = dot(g_trial, p)
            x_lo = _cp(x)
            axpy(alpha_lo, p, x_lo)
            f_lo = obj_eval(objective, x_lo)
            if f_mid[0] > f_x + self.c1_ * alpha_mid * gTp0 or f_mid[0] >= f_lo:
                alpha_hi = alpha_mid
            else:
                if abs(gTp_mid) <= self.c2_ * abs(gTp0):
                    return alpha_mid
                if gTp_mid * (alpha_hi - alpha_lo) >= 0.0:
                    alpha_hi = alpha_lo
                alpha_lo = alpha_mid
            iter_ += 1
        return 0.5 * (alpha_lo + alpha_hi)

# names of other modules; imported last because the modules refer to each other
from ...optimization.detail.differentiable_opt_utilties import axpy, dot
