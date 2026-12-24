"""Translated from min/quad_golden.c of the GNU Scientific Library 2.9.
Copyright (C) 2007 James Howse
Copyright (C) 2009 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _fdiv, _ps, _sqrt
from .._types import gsl_min_fminimizer_type

class quad_golden_state_t(_Struct):
    __slots__ = ('step_size', 'stored_step', 'prev_stored_step', 'x_prev_small', 'f_prev_small', 'x_small', 'f_small', 'num_iter')

    def __init__(self, step_size=0.0, stored_step=0.0, prev_stored_step=0.0, x_prev_small=0.0, f_prev_small=0.0, x_small=0.0, f_small=0.0, num_iter=0):
        self.step_size = step_size
        self.stored_step = stored_step
        self.prev_stored_step = prev_stored_step
        self.x_prev_small = x_prev_small
        self.f_prev_small = f_prev_small
        self.x_small = x_small
        self.f_small = f_small
        self.num_iter = num_iter

    def copy(self):
        return quad_golden_state_t(self.step_size, self.stored_step, self.prev_stored_step, self.x_prev_small, self.f_prev_small, self.x_small, self.f_small, self.num_iter)

def quad_golden_init(vstate, f, x_minimum, f_minimum, x_lower, f_lower, x_upper, f_upper):
    state = _ps(vstate, quad_golden_state_t)
    state.x_prev_small = x_minimum
    state.x_small = x_minimum
    state.f_prev_small = f_minimum
    state.f_small = f_minimum
    state.step_size = 0.0
    state.stored_step = 0.0
    state.prev_stored_step = 0.0
    state.num_iter = 0
    x_lower = 0.0
    x_upper = 0.0
    f_lower = 0.0
    f_upper = 0.0
    f = None
    return 0

def quad_golden_iterate(vstate, f, x_minimum, f_minimum, x_lower, f_lower, x_upper, f_upper):
    state = _ps(vstate, quad_golden_state_t)
    x_m = x_minimum[0][x_minimum[1]]
    f_m = f_minimum[0][f_minimum[1]]
    x_l = x_lower[0][x_lower[1]]
    x_u = x_upper[0][x_upper[1]]
    x_small = state.x_small
    f_small = state.f_small
    x_prev_small = state.x_prev_small
    f_prev_small = state.f_prev_small
    stored_step = state.stored_step
    prev_stored_step = state.prev_stored_step
    step_size = state.step_size
    quad_step_size = prev_stored_step
    f_eval = [0.0]
    x_midpoint = 0.5 * (x_l + x_u)
    tol = 1e-06 * abs(x_m) + 1e-10
    if abs(stored_step) - tol > -4.440892098500626e-16:
        c3 = (x_m - x_small) * (f_m - f_prev_small)
        c2 = (x_m - x_prev_small) * (f_m - f_small)
        c1 = (x_m - x_prev_small) * c2 - (x_m - x_small) * c3
        c2 = 2.0 * (c2 - c3)
        if abs(c2) > 2.220446049250313e-16:
            if c2 > 0.0:
                c1 = -c1
            c2 = abs(c2)
            quad_step_size = c1 / c2 if c2 else _fdiv(c1, c2)
        else:
            quad_step_size = stored_step
        prev_stored_step = stored_step
        stored_step = step_size
    x_trial = x_m + quad_step_size
    if (abs(quad_step_size) < abs(0.5 * prev_stored_step) and x_trial > x_l) and x_trial < x_u:
        step_size = quad_step_size
        if x_trial - x_l < 2.0 * tol or x_u - x_trial < 2.0 * tol:
            step_size = (1.0 if x_midpoint >= x_m else -1.0) * abs(tol)
    elif (x_small != x_prev_small and x_small < x_m) and x_prev_small < x_m or ((x_small != x_prev_small and x_small > x_m) and x_prev_small > x_m):
        if x_small < x_m:
            outside_interval = x_l - x_m
            inside_interval = x_u - x_m
        else:
            outside_interval = x_u - x_m
            inside_interval = x_l - x_m
        if abs(inside_interval) <= tol:
            tmp = outside_interval
            outside_interval = inside_interval
            inside_interval = tmp
        step = inside_interval
        if abs(outside_interval) < abs(inside_interval):
            scale_factor = 0.5 * _sqrt(-outside_interval / inside_interval if inside_interval else _fdiv(-outside_interval, inside_interval))
        else:
            scale_factor = 0.45454545454545453 * (0.1 - (inside_interval / outside_interval if outside_interval else _fdiv(inside_interval, outside_interval)))
        state.stored_step = step
        step_size = scale_factor * step
    else:
        if x_m < x_midpoint:
            step = x_u - x_m
        else:
            step = x_l - x_m
        state.stored_step = step
        step_size = 0.3819660112501052 * step
    if abs(step_size) > tol:
        x_eval = x_m + step_size
    else:
        x_eval = x_m + (1.0 if step_size >= 0.0 else -1.0) * abs(tol)
    f_eval[0] = f.function(x_eval, f.params)
    if not gsl_finite(f_eval[0]):
        gsl_error('computed function value is infinite or NaN', 9)
        return 9
    if f_eval[0] <= f_m:
        if x_eval < x_m:
            x_upper[0][x_upper[1]] = x_m
            f_upper[0][f_upper[1]] = f_m
        else:
            x_lower[0][x_lower[1]] = x_m
            f_lower[0][f_lower[1]] = f_m
        state.x_prev_small = x_small
        state.f_prev_small = f_small
        state.x_small = x_m
        state.f_small = f_m
        x_minimum[0][x_minimum[1]] = x_eval
        f_minimum[0][f_minimum[1]] = f_eval[0]
    else:
        if x_eval < x_m:
            x_lower[0][x_lower[1]] = x_eval
            f_lower[0][f_lower[1]] = f_eval[0]
        else:
            x_upper[0][x_upper[1]] = x_eval
            f_upper[0][f_upper[1]] = f_eval[0]
        if f_eval[0] <= f_small or abs(x_small - x_m) < 4.440892098500626e-16:
            state.x_prev_small = x_small
            state.f_prev_small = f_small
            state.x_small = x_eval
            state.f_small = f_eval[0]
        elif (f_eval[0] <= f_prev_small or abs(x_prev_small - x_m) < 4.440892098500626e-16) or abs(x_prev_small - x_small) < 4.440892098500626e-16:
            state.x_prev_small = x_eval
            state.f_prev_small = f_eval[0]
    state.stored_step = stored_step
    state.prev_stored_step = prev_stored_step
    state.step_size = step_size
    state.num_iter = state.num_iter + 1 & 4294967295
    return 0
quad_golden_type = gsl_min_fminimizer_type('quad-golden', 64, quad_golden_init, quad_golden_iterate)
gsl_min_fminimizer_quad_golden = quad_golden_type
from .._err import gsl_error
from ..sys.infnan import gsl_finite
