"""complement

(C) Copyright John Maddock 2006.
(C) Copyright Paul A. Bristow 2006.
(C) Copyright Matt Borland 2024

Translated from boost/math/distributions/complement.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

class complemented2_type():
    _shared = ('dist', 'param')
    def __init__(self, d, p1):
        self.dist = d
        self.param = p1
def complement(d, r):
    return complemented2_type(d, r)
