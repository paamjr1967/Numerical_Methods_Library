"""details

(C) Copyright John Maddock 2005.

Translated from boost/math/complex/details.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _changesign, _isnan

def mult_minus_one(t):
    return t if _isnan(t) else _changesign(t)
def mult_i(t):
    return complex(mult_minus_one(t.imag), t.real)
def mult_minus_i(t):
    return complex(t.imag, mult_minus_one(t.real))
def safe_max(t):
    return _div(_sqrt(1.7976931348623157e+308), t)
def safe_min(t):
    return _sqrt(2.2250738585072014e-308) * t
