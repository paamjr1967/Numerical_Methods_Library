"""symplectic

Copyright Jacob Hass, 2026

Translated from boost/math/quadrature/symplectic.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isfinite

_function_46 = None
def function_46():
    global _function_46
    if _function_46 is None:
        _function_46 = 'boost::math::quadrature::integrate_hamiltonian(p0, q0, %1%, steps, dHdp, dHdq)'
    return _function_46
def add(vec1, vec2):
    for i in range(len(vec1)):
        vec1[i] = vec1[i] + vec2[i]
def mult_prefactor(vec1, prefactor):
    for i in range(len(vec1)):
        vec1[i] = vec1[i] * prefactor
def size_check(vec1, vec2, function):
    if len(vec1) != len(vec2):
        msg = str(str(str(str('Starting vectors (p0, q0) are not the same size but got (') + str(_to_string(len(vec1)))) + str('!=')) + str(_to_string(len(vec2)))) + str(')')
        _raise_evaluation_error(function, msg, 0)
def initialize_array(p0, N):
    initializedArr = [[0.0]*len(p0) for _ in range(N)]
    return initializedArr
def second_order_yoshida(p0, q0, dt, dHdp, dHdq):
    dq = dHdp(p0)
    mult_prefactor(dq, dt/2.0)
    add(q0, dq)
    dp = dHdq(q0)
    mult_prefactor(dp, -dt)
    add(p0, dp)
    dq = dHdp(p0)
    mult_prefactor(dq, dt/2.0)
    add(q0, dq)
def fourth_order_yoshida(p0, q0, dt, dHdp, dHdq):
    x1 = _div(1.0, 2.0 - cbrt_2(2.0))
    x0 = 1.0 - 2.0 * x1
    weights = [x1, x0, x1]
    for i in range(3):
        second_order_yoshida(p0, q0, weights[i] * dt, dHdp, dHdq)
def sixth_order_yoshida(p0, q0, dt, dHdp, dHdq):
    w1 = -1.177679984178871
    w2 = 0.23557321335935813
    w3 = 0.7845136104775573
    w0 = 1.0 - 2.0 * (w1 + w2 + w3)
    weights = [w3, w2, w1, w0, w1, w2, w3]
    for i in range(7):
        second_order_yoshida(p0, q0, weights[i] * dt, dHdp, dHdq)
def SRKN_b_6(p0, q0, dt, dHdp, dHdq):
    b1 = 0.0829844064174052
    b2 = 0.396309801498368
    b3 = -0.0390563049223486
    b4 = 1.0 - 2.0 * (b1 + b2 + b3)
    a1 = 0.245298957184271
    a2 = 0.60487266571108
    a3 = 0.5 - (a1 + a2)
    b_weights = [b1, b2, b3, b4, b3, b2]
    a_weights = [a1, a2, a3, a3, a2, a1]
    a = 0.0
    b = 0.0
    for i in range(6):
        b = b_weights[i]
        a = a_weights[i]
        dq = dHdp(p0)
        mult_prefactor(dq, dt * b)
        add(q0, dq)
        dp = dHdq(q0)
        mult_prefactor(dp, -a * dt)
        add(p0, dp)
    dq2 = dHdp(p0)
    mult_prefactor(dq2, dt * b1)
    add(q0, dq2)
def SRKN_b_11(p0, q0, dt, dHdp, dHdq):
    b1 = 0.0414649985182624
    b2 = 0.198128671918067
    b3 = -0.0400061921041533
    b4 = 0.0752539843015807
    b5 = -0.0115113874206879
    b6 = 0.5 - (b1 + b2 + b3 + b4 + b5)
    a1 = 0.123229775946271
    a2 = 0.290553797799558
    a3 = -0.127049212625417
    a4 = -0.246331761062075
    a5 = 0.357208872795928
    a6 = 1.0 - 2.0 * (a1 + a2 + a3 + a4 + a5)
    b_weights = [b1, b2, b3, b4, b5, b6, b6, b5, b4, b3, b2]
    a_weights = [a1, a2, a3, a4, a5, a6, a5, a4, a3, a2, a1]
    a = 0.0
    b = 0.0
    for i in range(11):
        b = b_weights[i]
        a = a_weights[i]
        dq = dHdp(p0)
        mult_prefactor(dq, dt * b)
        add(q0, dq)
        dp = dHdq(q0)
        mult_prefactor(dp, -a * dt)
        add(p0, dp)
    dq2 = dHdp(p0)
    mult_prefactor(dq2, dt * b1)
    add(q0, dq2)
def integrate_hamiltonian_imp(p0, q0, dt, steps, dHdp, dHdq, method):
    if dt <= 0.0 or not _isfinite(dt):
        _raise_domain_error(function_46(), 'Time step must be positive and finite but got: dt = %1%.\n', dt)
    size_check(p0, q0, function_46())
    stepper = None
    if method == 0:
        stepper = sixth_order_yoshida
    elif method == 1:
        stepper = fourth_order_yoshida
    elif method == 2:
        stepper = second_order_yoshida
    elif method == 3:
        stepper = SRKN_b_6
    elif method == 4:
        stepper = SRKN_b_11
    else:
        _raise_domain_error(function_46(), 'Incorrect method recieved. Must be in `available_methods` enum class.', 0)
    p = initialize_array(p0, steps)
    q = initialize_array(q0, steps)
    p[0] = _cp(p0)
    q[0] = _cp(q0)
    for i in range(1, steps):
        stepper(p0, q0, dt, dHdp, dHdq)
        p[i] = _cp(p0)
        q[i] = _cp(q0)
    return [_cp(p), _cp(q)]
def integrate_hamiltonian(p0, q0, dt, steps, dHdp, dHdq, method):
    return integrate_hamiltonian_imp(p0, q0, dt, steps, dHdp, dHdq, method)
def integrate_hamiltonian_2(p0, q0, dt, steps, dHdp, dHdq, method):
    return integrate_hamiltonian(_cp(p0), _cp(q0), dt, steps, dHdp, dHdq, method)

# names of other modules; imported last because the modules refer to each other
from ..special_functions.cbrt import cbrt_2
