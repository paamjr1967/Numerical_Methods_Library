"""hypergeometric_1F0

Copyright 2014 Anton Bikineev
Copyright 2014 Christopher Kormanyos
Copyright 2014 John Maddock
Copyright 2014 Paul Bristow

Translated from boost/math/special_functions/hypergeometric_1F0.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

_function_55 = None
def function_55():
    global _function_55
    if _function_55 is None:
        _function_55 = 'boost::math::hypergeometric_1F0<%1%,%1%>(%1%, %1%)'
    return _function_55
def hypergeometric_1F0_imp(a, z):
    if z == 1.0:
        return _raise_pole_error(function_55(), 'Evaluation of 1F0 with z = %1%.', z)
    if 1.0 - z < 0.0:
        if _floor(a) != a:
            return _raise_domain_error(function_55(), 'Result is complex when a is non-integral and z > 1, but got z = %1%', z)
    return _pow(1.0 - z, -a)
def hypergeometric_1F0(a, z):
    return checked_narrowing_cast(hypergeometric_1F0_imp(a, z), 'boost::math::hypergeometric_1F0<%1%>(%1%,%1%)')
def hypergeometric_1F0_2(a, z):
    return hypergeometric_1F0(a, z)

# names of other modules; imported last because the modules refer to each other
from ..policies.error_handling import checked_narrowing_cast
