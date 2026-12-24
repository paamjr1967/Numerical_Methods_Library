"""Translated from deriv/directionaldiff.c of the GNU Scientific Library 2.9.
Copyright (C) 2026 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _ps
from .._types import gsl_function_struct

class dd_parameters(_Struct):
    __slots__ = ('x', 'v', 'f', 'work')

    def __init__(self, x=None, v=None, f=None, work=None):
        self.x = x
        self.v = v
        self.f = f
        self.work = work

    def copy(self):
        return dd_parameters(self.x, self.v, self.f, self.work)

def gsl_deriv_directional_fixed(params, f, x, v, h, result, esterr, neval, work):
    n = x.size
    if n != v.size:
        gsl_error('v must have same length as x', 19)
        return 19
    elif n != work.size:
        gsl_error('work must have same length as x', 19)
        return 19
    else:
        F = gsl_function_struct()
        dd_params = dd_parameters()
        dd_params.x = x
        dd_params.v = v
        dd_params.f = f
        dd_params.work = work
        F.function = dd_func
        F.params = dd_params
        status = gsl_deriv_fixed(params, F, 0.0, h, result, esterr, neval)
        if status:
            return status
        return 0

def gsl_deriv_directional(params, f, x, v, result, esterr, final_step, neval, diag, work):
    n = x.size
    if n != v.size:
        gsl_error('v must have same length as x', 19)
        return 19
    elif n != work.size:
        gsl_error('work must have same length as x', 19)
        return 19
    elif params.step_policy == 2:
        gsl_error('step_policy cannot be USER_SCALE for directional derivative', 1)
        return 1
    else:
        F = gsl_function_struct()
        dd_params = dd_parameters()
        dd_params.x = x
        dd_params.v = v
        dd_params.f = f
        dd_params.work = work
        F.function = dd_func
        F.params = dd_params
        status = gsl_deriv_adaptive(params, F, 0.0, result, esterr, final_step, neval, diag)
        if status:
            return status
        return 0

def dd_func(t, vparams):
    params = _ps(vparams, dd_parameters)
    gsl_vector_axpby(t, params.v, 0.0, params.work)
    gsl_vector_add(params.work, params.x)
    return params.f.f(params.work, params.f.params)
from ..deriv.deriv import gsl_deriv_adaptive, gsl_deriv_fixed
from .._err import gsl_error
from ..vector.oper import gsl_vector_add, gsl_vector_axpby
