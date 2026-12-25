"""logaddexp

(C) Copyright Matt Borland 2022.

Translated from boost/math/special_functions/logaddexp.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isfinite

def logaddexp(x1, x2):
    if not _isfinite(x1):
        return x1
    elif not _isfinite(x2):
        return x2
    temp = x1 - x2
    if temp > 0.0:
        return x1 + _log1p(_exp(-temp))
    return x2 + _log1p(_exp(temp))
