"""Translated from siman/siman.c of the GNU Scientific Library 2.9.
Copyright (C) 2007 Brian Gough
Copyright (C) 1996, 1997, 1998, 1999, 2000 Mark Galassi
GNU General Public License, version 3 or later.
"""
from .._rt import _Mem, _cptr, _exp, _fdiv, _printf, _vcpy

def boltzmann(E, new_E, T, params):
    x = _fdiv(-(new_E - E), params.k * T)
    return 0.0 if x < -708.3964185322641 else _exp(x)

def copy_state(src, dst, size, copyfunc):
    if copyfunc is not None:
        copyfunc(src, dst)
    else:
        _vcpy(dst, src, size)

def gsl_siman_solve(r, x0_p, Ef, take_step, distance, print_position, copyfunc, copy_constructor, destructor, element_size, params):
    params = params.copy()
    n_evals = 1
    n_iter = 0
    distance = None
    E = Ef(x0_p)
    if copyfunc is not None:
        x = copy_constructor(x0_p)
        new_x = copy_constructor(x0_p)
        best_x = copy_constructor(x0_p)
    else:
        x = _Mem(element_size)
        _vcpy(x, x0_p, element_size)
        new_x = _Mem(element_size)
        best_x = _Mem(element_size)
        _vcpy(best_x, x0_p, element_size)
    best_E = E
    T = params.t_initial
    T_factor = 1.0 / params.mu_t if params.mu_t else _fdiv(1.0, params.mu_t)
    if print_position is not None:
        _printf('#-iter  #-evals   temperature     position   energy\n')
    while True:
        n_accepts = 0
        n_rejects = 0
        n_eless = 0
        i = 0
        while i < params.iters_fixed_T:
            copy_state(x, new_x, element_size, copyfunc)
            take_step(r, new_x, params.step_size)
            new_E = Ef(new_x)
            if new_E <= best_E:
                if copyfunc is not None:
                    copyfunc(new_x, best_x)
                else:
                    _vcpy(best_x, new_x, element_size)
                best_E = new_E
            n_evals += 1
            if new_E < E:
                if new_E < best_E:
                    copy_state(new_x, best_x, element_size, copyfunc)
                    best_E = new_E
                copy_state(new_x, x, element_size, copyfunc)
                E = new_E
                n_eless += 1
            elif gsl_rng_uniform(r) < boltzmann(E, new_E, T, params):
                copy_state(new_x, x, element_size, copyfunc)
                E = new_E
                n_accepts += 1
            else:
                n_rejects += 1
            i += 1
        if print_position is not None:
            _printf('%5d   %7d  %12g', n_iter, n_evals, T)
            print_position(x)
            _printf('  %12g  %12g\n', E, best_E)
        T *= T_factor
        n_iter += 1
        if T < params.t_min:
            break
    copy_state(best_x, x0_p, element_size, copyfunc)
    if copyfunc is not None:
        destructor(x)
        destructor(new_x)
        destructor(best_x)

def gsl_siman_solve_many(r, x0_p, Ef, take_step, distance, print_position, element_size, params):
    params = params.copy()
    if print_position is not None:
        _printf('#-iter    temperature       position')
        _printf('         delta_pos        energy\n')
    x = _Mem(params.n_tries * element_size & 18446744073709551615)
    new_x = _Mem(params.n_tries * element_size & 18446744073709551615)
    energies = ([0.0] * (params.n_tries & 18446744073709551615), 0)
    probs = ([0.0] * (params.n_tries & 18446744073709551615), 0)
    sum_probs = ([0.0] * (params.n_tries & 18446744073709551615), 0)
    T = params.t_initial
    T_factor = 1.0 / params.mu_t if params.mu_t else _fdiv(1.0, params.mu_t)
    _vcpy(x, x0_p, element_size)
    n_iter = 0
    while True:
        Ex = Ef(x)
        i = 0
        while i < params.n_tries - 1:
            sum_probs[0][sum_probs[1] + i] = 0.0
            _vcpy(_cptr(new_x, i * element_size), x, element_size)
            take_step(r, _cptr(new_x, i * element_size), params.step_size)
            energies[0][energies[1] + i] = Ef(_cptr(new_x, i * element_size))
            probs[0][probs[1] + i] = boltzmann(Ex, energies[0][energies[1] + i], T, params)
            i += 1
        _vcpy(_cptr(new_x, (params.n_tries - 1) * element_size), x, element_size)
        energies[0][energies[1] + (params.n_tries - 1)] = Ex
        probs[0][probs[1] + (params.n_tries - 1)] = boltzmann(Ex, energies[0][energies[1] + i], T, params)
        sum_probs[0][sum_probs[1]] = probs[0][probs[1]]
        i = 1
        while i < params.n_tries:
            sum_probs[0][sum_probs[1] + i] = sum_probs[0][sum_probs[1] + (i - 1)] + probs[0][probs[1] + i]
            i += 1
        u = gsl_rng_uniform(r) * sum_probs[0][sum_probs[1] + (params.n_tries - 1)]
        i = 0
        while i < params.n_tries:
            if u < sum_probs[0][sum_probs[1] + i]:
                _vcpy(x, _cptr(new_x, i * element_size), element_size)
                break
            i += 1
        if print_position is not None:
            _printf('%5d\t%12g\t', n_iter, T)
            print_position(x)
            _printf('\t%12g\t%12g\n', distance(x, x0_p), Ex)
        T *= T_factor
        n_iter += 1
        if T < params.t_min:
            break
    _vcpy(x0_p, x, element_size)
from ..rng.inline import gsl_rng_uniform
