"""bessel_jy_derivatives_asym

Copyright (c) 2013 Anton Bikineev

Translated from boost/math/special_functions/detail/bessel_jy_derivatives_asym.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *

def asymptotic_bessel_derivative_amplitude(v, x):
    s = 1.0
    mu = 4.0 * v * v
    txq = 2.0 * x
    txq *= txq
    s -= _div(mu - 3.0, 2.0 * txq)
    s -= _div((mu - 1.0) * (mu - 45.0), txq * txq * 8.0)
    return _sqrt(_div(s * 2.0, 3.141592653589793 * x))
def asymptotic_bessel_derivative_phase_mx(v, x):
    mu = 4.0 * v * v
    mu2 = mu * mu
    mu3 = mu2 * mu
    denom = 4.0 * x
    denom_mult = denom * denom
    s = 0.0
    s += _div(mu + 3.0, 2.0 * denom)
    denom *= denom_mult
    s += _div(mu2 + 46.0 * mu - 63.0, 6.0 * denom)
    denom *= denom_mult
    s += _div(mu3 + 185.0 * mu2 - 2053.0 * mu + 1899.0, 5.0 * denom)
    return s
def asymptotic_bessel_y_derivative_large_x_2(v, x):
    ampl = asymptotic_bessel_derivative_amplitude(v, x)
    phase = asymptotic_bessel_derivative_phase_mx(v, x)
    cx = _cos(x)
    sx = _sin(x)
    vd2shifted = v/2.0 - 0.25
    ci = cos_pi(vd2shifted)
    si = sin_pi(vd2shifted)
    sin_phase = _sin(phase) * (cx * ci + sx * si) + _cos(phase) * (sx * ci - cx * si)
    return sin_phase * ampl
def asymptotic_bessel_j_derivative_large_x_2(v, x):
    ampl = asymptotic_bessel_derivative_amplitude(v, x)
    phase = asymptotic_bessel_derivative_phase_mx(v, x)
    cx = _cos(x)
    sx = _sin(x)
    vd2shifted = v/2.0 - 0.25
    ci = cos_pi(vd2shifted)
    si = sin_pi(vd2shifted)
    sin_phase = _cos(phase) * (cx * ci + sx * si) - _sin(phase) * (sx * ci - cx * si)
    return sin_phase * ampl
def asymptotic_bessel_derivative_large_x_limit(v, x):
    return 2.0 * max(abs(v), 2.0) < x * _sqrt(0.0001220703125)

# names of other modules; imported last because the modules refer to each other
from ...special_functions.cos_pi import cos_pi
from ...special_functions.sin_pi import sin_pi
