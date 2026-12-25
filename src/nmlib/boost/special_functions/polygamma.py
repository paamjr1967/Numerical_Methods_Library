"""polygamma

Copyright 2013 Nikhar Agrawal
Copyright 2013 Christopher Kormanyos
Copyright 2014 John Maddock
Copyright 2013 Paul Bristow

Translated from boost/math/special_functions/polygamma.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def polygamma(n, x):
    if n == 0:
        return digamma(x)
    if n == 1:
        return trigamma(x)
    return checked_narrowing_cast(polygamma_imp(n, x), 'boost::math::polygamma<%1%>(int, %1%)')
def polygamma_2(n, x):
    return polygamma(n, x)

# names of other modules; imported last because the modules refer to each other
from ..policies.error_handling import checked_narrowing_cast
from ..special_functions.detail.polygamma import polygamma_imp
from ..special_functions.digamma import digamma
from ..special_functions.trigamma import trigamma
