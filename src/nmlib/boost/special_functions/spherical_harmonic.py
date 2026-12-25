"""spherical_harmonic

(C) Copyright John Maddock 2006.

Translated from boost/math/special_functions/spherical_harmonic.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

_function_81 = None
def function_81():
    global _function_81
    if _function_81 is None:
        _function_81 = 'boost::math::spherical_harmonic<%1%>(int, int, %1%, %1%)'
    return _function_81
def spherical_harmonic_prefix(n, m, theta):
    if m > n:
        return 0.0
    sin_theta = _sin(theta)
    x = _cos(theta)
    leg = legendre_p_imp(_s32(n), _s32(m), x, _pow(abs(sin_theta), float(m)))
    prefix = tgamma_delta_ratio(float((((n - m) & 0xffffffff) + 1) & 0xffffffff), float(2 * m))
    prefix *= float(2 * n + 1)/12.566370614359172
    prefix = _sqrt(prefix)
    return prefix * leg
def spherical_harmonic_r(n, m, theta, phi):
    sign = False
    if m < 0:
        sign = (m & 1) != 0
        m = abs(m)
    if (m & 1) != 0:
        mod = fmod_workaround(theta, 6.283185307179586)
        if mod < 0.0:
            mod += 6.283185307179586
        if mod > 3.141592653589793:
            sign = not sign
    prefix = spherical_harmonic_prefix(n, m & 0xffffffff, theta)
    prefix *= _cos(float(m) * phi)
    return -prefix if sign else prefix
def spherical_harmonic_i(n, m, theta, phi):
    sign = False
    if m < 0:
        sign = not ((m & 1) != 0)
        m = abs(m)
    if (m & 1) != 0:
        mod = fmod_workaround(theta, 6.283185307179586)
        if mod < 0.0:
            mod += 6.283185307179586
        if mod > 3.141592653589793:
            sign = not sign
    prefix = spherical_harmonic_prefix(n, m & 0xffffffff, theta)
    prefix *= _sin(float(m) * phi)
    return -prefix if sign else prefix
def spherical_harmonic(n, m, theta, phi):
    r_sign = False
    i_sign = False
    if m < 0:
        r_sign = (m & 1) != 0
        i_sign = not ((m & 1) != 0)
        m = abs(m)
    if (m & 1) != 0:
        mod = fmod_workaround(theta, 6.283185307179586)
        if mod < 0.0:
            mod += 6.283185307179586
        if mod > 3.141592653589793:
            r_sign = not r_sign
            i_sign = not i_sign
    prefix = spherical_harmonic_prefix(n, m & 0xffffffff, theta)
    r = prefix * _cos(float(m) * phi)
    i = prefix * _sin(float(m) * phi)
    if r_sign:
        r = -r
    if i_sign:
        i = -i
    return complex(checked_narrowing_cast(r, function_81()), checked_narrowing_cast(i, function_81()))
def spherical_harmonic_2(n, m, theta, phi):
    return spherical_harmonic(n, m, theta, phi)
def spherical_harmonic_3(n, m, theta, phi):
    return spherical_harmonic_2(n, m, theta, phi)
def spherical_harmonic_r_2(n, m, theta, phi):
    return checked_narrowing_cast(spherical_harmonic_r(n, m, theta, phi), 'boost::math::spherical_harmonic_r<%1%>(unsigned, int, %1%, %1%)')
def spherical_harmonic_r_3(n, m, theta, phi):
    return spherical_harmonic_r_2(n, m, theta, phi)
def spherical_harmonic_i_2(n, m, theta, phi):
    return checked_narrowing_cast(spherical_harmonic_i(n, m, theta, phi), 'boost::math::spherical_harmonic_i<%1%>(unsigned, int, %1%, %1%)')
def spherical_harmonic_i_3(n, m, theta, phi):
    return spherical_harmonic_i_2(n, m, theta, phi)

# names of other modules; imported last because the modules refer to each other
from ..policies.error_handling import checked_narrowing_cast
from ..special_functions.gamma import tgamma_delta_ratio
from ..special_functions.legendre import legendre_p_imp
from ..tools.workaround import fmod_workaround
