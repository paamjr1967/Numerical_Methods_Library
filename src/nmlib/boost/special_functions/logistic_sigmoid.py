"""logistic_sigmoid

Copyright Matt Borland 2025.

Translated from boost/math/special_functions/logistic_sigmoid.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def logistic_sigmoid(x):
    if -x >= log_max_value():
        return 0.0
    if -x <= -log_max_value():
        return 1.0
    res = _div(1.0, 1.0 + _exp(-x))
    return res
def logistic_sigmoid_2(x):
    return logistic_sigmoid(x)

# names of other modules; imported last because the modules refer to each other
from ..tools.precision import log_max_value
