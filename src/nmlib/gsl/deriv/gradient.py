"""Translated from deriv/gradient.c of the GNU Scientific Library 2.9.
Copyright (C) 2026 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _nan, _ps
from .._types import gsl_deriv_diag, gsl_function_struct

class grad_parameters(_Struct):
    __slots__ = ('x', 'f', 'idx')

    def __init__(self, x=None, f=None, idx=0):
        self.x = x
        self.f = f
        self.idx = idx

    def copy(self):
        return grad_parameters(self.x, self.f, self.idx)

def gsl_deriv_gradient_fixed(params, f, x, h, result, esterr, neval, work):
    n = x.size
    if n != h.size:
        gsl_error('h must have same length as x', 19)
        return 19
    elif n != result.size:
        gsl_error('result must have same length as x', 19)
        return 19
    elif n != esterr.size:
        gsl_error('esterr must have same length as x', 19)
        return 19
    elif n != work.size:
        gsl_error('work must have same length as x', 19)
        return 19
    else:
        F = gsl_function_struct()
        grad_params = grad_parameters()
        gsl_vector_memcpy(work, x)
        grad_params.x = work
        grad_params.f = f
        F.function = grad_func
        F.params = grad_params
        for i in range(n):
            xi = x.data[0][x.data[1] + i * x.stride]
            hi = h.data[0][h.data[1] + i * h.stride]
            out_i = [0.0]
            err_i = [0.0]
            grad_params.idx = i
            status = gsl_deriv_fixed(params, F, xi, hi, (out_i, 0), (err_i, 0), neval)
            if status:
                return status
            gsl_vector_set(work, i, xi)
            gsl_vector_set(result, i, out_i[0])
            gsl_vector_set(esterr, i, err_i[0])
        return 0

def gsl_deriv_gradient(params, f, x, result, esterr, final_step, neval, work):
    n = x.size
    if n != result.size:
        gsl_error('result must have same length as x', 19)
        return 19
    elif n != esterr.size:
        gsl_error('esterr must have same length as x', 19)
        return 19
    elif n != final_step.size:
        gsl_error('final_step must have same length as x', 19)
        return 19
    elif n != work.size:
        gsl_error('work must have same length as x', 19)
        return 19
    else:
        F = gsl_function_struct()
        grad_params = grad_parameters()
        gsl_vector_memcpy(work, x)
        grad_params.x = work
        grad_params.f = f
        F.function = grad_func
        F.params = grad_params
        gsl_vector_set_all(result, _nan)
        gsl_vector_set_all(esterr, _nan)
        gsl_vector_set_all(final_step, _nan)
        for i in range(n):
            xi = x.data[0][x.data[1] + i * x.stride]
            out_i = [0.0]
            err_i = [0.0]
            step_i = [0.0]
            diag = gsl_deriv_diag()
            grad_params.idx = i
            status = gsl_deriv_adaptive(params, F, xi, (out_i, 0), (err_i, 0), (step_i, 0), neval, diag)
            if status:
                return status
            gsl_vector_set(work, i, xi)
            gsl_vector_set(result, i, out_i[0])
            gsl_vector_set(esterr, i, err_i[0])
            gsl_vector_set(final_step, i, step_i[0])
        return 0

def grad_func(x_idx, vparams):
    params = _ps(vparams, grad_parameters)
    gsl_vector_set(params.x, params.idx, x_idx)
    return params.f.f(params.x, params.f.params)
from ..deriv.deriv import gsl_deriv_adaptive, gsl_deriv_fixed
from .._err import gsl_error
from ..vector.vector import gsl_vector_get, gsl_vector_set
from ..vector.copy import gsl_vector_memcpy
from ..vector.init import gsl_vector_set_all
