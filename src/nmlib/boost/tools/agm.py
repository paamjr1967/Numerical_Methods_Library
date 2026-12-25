"""agm

(C) Copyright Nick Thompson 2020.

Translated from boost/math/tools/agm.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def agm(a, g):
    if a < g:
        return agm(g, a)
    if a <= 0.0 or g <= 0.0:
        if a < 0.0 or g < 0.0:
            return _nan
        return 0.0
    scale = _sqrt(2.220446049250313e-16)/512.0
    while a - g > scale * g:
        anp1 = (a + g)/2.0
        g = _sqrt(a * g)
        a = anp1
    return (a + g)/2.0
