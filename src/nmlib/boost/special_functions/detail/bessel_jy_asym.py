"""bessel_jy_asym

Copyright (c) 2007 John Maddock

Translated from boost/math/special_functions/detail/bessel_jy_asym.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *
from ..._own import _isfinite

def asymptotic_bessel_amplitude(v, x):
    s = 1.0
    mu = 4.0 * v * v
    txq = 2.0 * x
    txq *= txq
    s += _div(mu - 1.0, 2.0 * txq)
    s += _div(3.0 * (mu - 1.0) * (mu - 9.0), txq * txq * 8.0)
    s += _div(15.0 * (mu - 1.0) * (mu - 9.0) * (mu - 25.0), txq * txq * txq * 8.0 * 6.0)
    return _sqrt(_div(s * 2.0, 3.141592653589793 * x))
def asymptotic_bessel_phase_mx(v, x):
    mu = 4.0 * v * v
    denom = 4.0 * x
    denom_mult = denom * denom
    s = 0.0
    s += _div(mu - 1.0, 2.0 * denom)
    denom *= denom_mult
    s += _div((mu - 1.0) * (mu - 25.0), 6.0 * denom)
    denom *= denom_mult
    s += _div((mu - 1.0) * (mu * mu - 114.0 * mu + 1073.0), 5.0 * denom)
    denom *= denom_mult
    s += _div((mu - 1.0) * (5.0 * mu * mu * mu - 1535.0 * mu * mu + 54703.0 * mu - 375733.0), 14.0 * denom)
    return s
def asymptotic_bessel_y_large_x_2(v, x):
    ampl = asymptotic_bessel_amplitude(v, x)
    if 0.0 == ampl:
        return ampl
    phase = asymptotic_bessel_phase_mx(v, x)
    cx = _cos(x)
    sx = _sin(x)
    ci = cos_pi(v/2.0 + 0.25)
    si = sin_pi(v/2.0 + 0.25)
    sin_phase = _sin(phase) * (cx * ci + sx * si) + _cos(phase) * (sx * ci - cx * si)
    return sin_phase * ampl
def asymptotic_bessel_j_large_x_2(v, x):
    ampl = asymptotic_bessel_amplitude(v, x)
    if 0.0 == ampl:
        return ampl
    phase = asymptotic_bessel_phase_mx(v, x)
    cx = _cos(x)
    sx = _sin(x)
    ci = cos_pi(v/2.0 + 0.25)
    si = sin_pi(v/2.0 + 0.25)
    sin_phase = _cos(phase) * (cx * ci + sx * si) - _sin(phase) * (sx * ci - cx * si)
    return sin_phase * ampl
def asymptotic_bessel_large_x_limit(v, x):
    return float(v if v != 0 else 1) < x * 0.004000000189989805
def asymptotic_bessel_large_x_limit_2(v, x):
    return max(abs(v), 1.0) < x * _sqrt(0.0001220703125)
def asymptotic_bessel_i_large_x(v, x):
    s = 1.0
    mu = 4.0 * v * v
    ex = 8.0 * x
    num = mu - 1.0
    denom = ex
    s -= _div(num, denom)
    num *= mu - 9.0
    denom *= ex * 2.0
    s += _div(num, denom)
    num *= mu - 25.0
    denom *= ex * 3.0
    s -= _div(num, denom)
    e = _exp(x/2.0)
    s = e * _div(e * s, _sqrt(2.0 * x * 3.141592653589793))
    return s if _isfinite(s) else _raise_overflow_error('boost::math::asymptotic_bessel_i_large_x<%1%>(%1%,%1%)', None)

# names of other modules; imported last because the modules refer to each other
from ...special_functions.cos_pi import cos_pi
from ...special_functions.sin_pi import sin_pi
