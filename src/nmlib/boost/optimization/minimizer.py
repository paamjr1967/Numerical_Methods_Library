"""minimizer

Copyright Maksym Zhelyenzyakov 2025-2026.

Translated from boost/math/optimization/minimizer.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

class optimization_result():
    def __init__(self):
        self.num_iter = 0
        self.objective_history = []
        self.objective_value = 0.0
        self.converged = False
class gradient_norm_convergence_policy():
    def __init__(self, tol):
        self.tol_ = tol
    def __call__(self, g, _a):
        return norm_2(g) < self.tol_
class max_iter_termination_policy():
    def __init__(self, max_iter):
        self.max_iter_ = max_iter
    def __call__(self, iter_):
        if iter_ < self.max_iter_:
            return False
        return True
class unconstrained_policy():
    def __init__(self):
        pass
    def __call__(self, _a):
        pass
def minimize_impl(opt, project, converged, terminate, history):
    result = optimization_result()
    iter_ = 0
    while True:
        opt.step()
        project(opt.arguments())
        iter_ += 1
        if history:
            result.objective_history.append((_t2 := opt.objective_value())[0][_t2[1]])
        if not (not converged(opt.gradients(), (_t1 := opt.objective_value())[0][_t1[1]]) and not terminate(iter_)): break
    result.num_iter = iter_
    result.objective_value = (_t3 := opt.objective_value())[0][_t3[1]]
    result.converged = converged(opt.gradients(), (_t4 := opt.objective_value())[0][_t4[1]])
    return result
def minimize_impl_2(opt, project, converged, terminate, history):
    result = optimization_result()
    iter_ = 0
    while True:
        opt.step()
        project(opt.arguments())
        iter_ += 1
        if history:
            result.objective_history.append((_t2 := opt.objective_value())[0][_t2[1]])
        if not (not converged(opt.gradients(), (_t1 := opt.objective_value())[0][_t1[1]]) and not terminate(iter_)): break
    result.num_iter = iter_
    result.objective_value = (_t3 := opt.objective_value())[0][_t3[1]]
    result.converged = converged(opt.gradients(), (_t4 := opt.objective_value())[0][_t4[1]])
    return result
def minimize_impl_3(opt, project, converged, terminate, history):
    result = optimization_result()
    iter_ = 0
    while True:
        opt.step()
        project(opt.arguments())
        iter_ += 1
        if history:
            result.objective_history.append((_t2 := opt.objective_value())[0][_t2[1]])
        if not (not converged(opt.gradients(), (_t1 := opt.objective_value())[0][_t1[1]]) and not terminate(iter_)): break
    result.num_iter = iter_
    result.objective_value = (_t3 := opt.objective_value())[0][_t3[1]]
    result.converged = converged(opt.gradients(), (_t4 := opt.objective_value())[0][_t4[1]])
    return result
def minimize(opt, project, converged, terminate, history):
    return minimize_impl(opt, _cp(project), _cp(converged), _cp(terminate), history)
def minimize_2(opt, project, converged, terminate, history):
    return minimize_impl_2(opt, _cp(project), _cp(converged), _cp(terminate), history)
def minimize_3(opt, project, converged, terminate, history):
    return minimize_impl_3(opt, _cp(project), _cp(converged), _cp(terminate), history)

# names of other modules; imported last because the modules refer to each other
from ..optimization.detail.differentiable_opt_utilties import norm_2
