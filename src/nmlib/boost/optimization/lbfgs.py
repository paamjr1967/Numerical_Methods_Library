"""lbfgs

Copyright Maksym Zhelyenzyakov 2025-2026.

Translated from boost/math/optimization/lbfgs.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from ..optimization.detail.gradient_opt_base import abstract_optimizer

class lbfgs_optimizer_state():
    def __init__(self):
        self.m = 10
        self.S = []
        self.Y = []
        self.rho = []
        self.g_prev = []
        self.x_prev = []
        self.f_prev = _nan
        self.EPS = 2.220446049250313e-16
    def init(self):
        self.m = 10
        self.S = []
        self.Y = []
        self.rho = []
        self.g_prev = []
        self.x_prev = []
        self.f_prev = _nan
        self.EPS = 2.220446049250313e-16
        return self
    def update_state(self, x, g_k, fk):
        if not self.g_prev:
            self.g_prev[:] = _slice((g_k, 0), (g_k, len(g_k)))
            _resize(self.x_prev, len(x), lambda: 0.0)
            _transform((x, 0), (x, len(x)), (self.x_prev, 0), (lambda xi: xi))
            self.f_prev = fk
            return
        s_k = [0.0]*len(x)
        y_k = [0.0]*len(g_k)
        for i in range(len(x)):
            s_k[i] = x[i] - self.x_prev[i]
            y_k[i] = g_k[i] - self.g_prev[i]
        ys = dot(y_k, s_k)
        sn = _sqrt(dot(s_k, s_k))
        yn = _sqrt(dot(y_k, y_k))
        threshold = self.EPS * sn * yn
        if ys > threshold and ys > 0.0:
            if len(self.S) == self.m:
                self.S.pop(0)
                self.Y.pop(0)
                self.rho.pop(0)
            self.S.append(s_k)
            self.Y.append(y_k)
            self.rho.append(_div(1.0, ys))
        self.g_prev[:] = _slice((g_k, 0), (g_k, len(g_k)))
        _transform((x, 0), (x, len(x)), (self.x_prev, 0), (lambda xi: xi))
        self.f_prev = fk
class lbfgs_update_policy():
    def __init__(self):
        pass
    def __call__(self, x, pk, alpha):
        x[0][x[1]] += alpha * pk
class lbfgs(abstract_optimizer):
    def compute_direction(self, gk):
        n = len(gk)
        L = len(self.state_.S)
        if L == 0:
            p = [0.0]*n
            _transform((gk, 0), (gk, len(gk)), (p, 0), (lambda gi: -gi))
            return p
        q = _cp(gk)
        alpha = [0.0]*L
        for t in range(L):
            i = (((L - 1) & 0xffffffffffffffff) - t) & 0xffffffffffffffff
            sTq = dot(self.state_.S[i], q)
            alpha[i] = self.state_.rho[i] * sTq
            axpy(-alpha[i], self.state_.Y[i], q)
        sTy = dot(self.state_.S[-1], self.state_.Y[-1])
        yTy = dot(self.state_.Y[-1], self.state_.Y[-1])
        gamma = _div(sTy, yTy) if yTy > 0.0 else 1.0
        r = _cp(q)
        scale(r, gamma)
        for i2 in range(L):
            yTr = dot(self.state_.Y[i2], r)
            beta = self.state_.rho[i2] * yTr
            axpy(alpha[i2] - beta, self.state_.S[i2], r)
        scale(r, -1.0)
        return r
    def __init__(self, objective, x, m, ip, oep, gep, up, lsp):
        abstract_optimizer.__init__(self, objective, x, ip, oep, gep, up)
        self.EPS = 2.220446049250313e-16
        self.state_ = lbfgs_optimizer_state().init()
        self.line_search_ = _cp(lsp)
        self.state_.m = m
        self.state_.S.clear()
        self.state_.Y.clear()
        self.state_.rho.clear()
        self.state_.g_prev.clear()
        self.state_.f_prev = _nan
    def step(self):
        x = self.arguments()
        g = self.gradients()
        obj = self.objective_value()
        obj_eval = self.obj_eval_
        grad_eval = self.grad_eval_
        objective = (self.__dict__, 'objective_')
        update = self.update_
        grad_eval(objective, x, obj_eval, obj, g)
        self.state_.update_state(x, g, obj[0][obj[1]])
        p = self.compute_direction(g)
        alpha = self.line_search_(objective, obj_eval, grad_eval, x, g, p, obj[0][obj[1]])
        for i in range(len(x)):
            update((x, i), p[i], alpha)
def make_lbfgs(obj, x, m, ip, fep, gep, lsp):
    return lbfgs(obj, x, m, ip, fep, gep, lbfgs_update_policy(), lsp)

# names of other modules; imported last because the modules refer to each other
from ..optimization.detail.differentiable_opt_utilties import axpy, dot, scale
