"""expm1

(C) Copyright John Maddock 2006.
(C) Copyright Matt Borland 2024.

Translated from boost/math/special_functions/expm1.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isnan

def expm1(x):
    if _isnan(x):
        return _raise_domain_error('boost::math::expm1<%1%>(%1%)', 'expm1 requires a finite argument, but got %1%', x)
    if x >= log_max_value():
        return _raise_overflow_error('boost::math::expm1<%1%>(%1%)', None)
    return _expm1(x)
def expm1_2(x):
    return expm1(x)

# names of other modules; imported last because the modules refer to each other
from ..tools.precision import log_max_value
