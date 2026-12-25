"""hypergeometric_0F1_bessel

Copyright 2014 Anton Bikineev
Copyright 2014 Christopher Kormanyos
Copyright 2014 John Maddock
Copyright 2014 Paul Bristow

Translated from boost/math/special_functions/detail/hypergeometric_0F1_bessel.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *

def hypergeometric_0F1_bessel(b, z):
    sqrt_z = _sqrt(-z)
    bessel_mult = cyl_bessel_j(b - 1.0, 2.0 * sqrt_z)
    if b > 170.0:
        lsqrt_z = _log(sqrt_z)
        lsqrt_z_pow_b = (b - 1.0) * lsqrt_z
        lg = lgamma_4(b) - lsqrt_z_pow_b
        lg = _exp(lg)
        return lg * bessel_mult
    sqrt_z_pow_b = _pow(sqrt_z, b - 1.0)
    return _div(tgamma_5(b), sqrt_z_pow_b) * bessel_mult

# names of other modules; imported last because the modules refer to each other
from ...special_functions.bessel import cyl_bessel_j
from ...special_functions.gamma import lgamma_4, tgamma_5
