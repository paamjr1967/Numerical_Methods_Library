"""engel_expansion

(C) Copyright Nick Thompson 2020.

Translated from boost/math/tools/engel_expansion.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

class engel_expansion():
    def __init__(self, x):
        self.x_ = x
        self.a_ = []
        if not _isfinite(x):
            raise _domain_error('Cannot convert non-finites into an Engel expansion.')
        if x == 0.0:
            raise _domain_error('Zero does not have an Engel expansion.')
        i = 1.0
        computed = 0.0
        term = 1.0
        scale = (2.220446049250313e-16 * abs(self.x_))/2.0
        u = x
        while abs(self.x_ - computed) > (i, i := i + 1)[0] * scale:
            recip = _div(1.0, u)
            ak = _ceil(recip)
            self.a_.append(_i64(ak))
            u = u * ak - 1.0
            if u == 0.0:
                break
            term = _div(term, ak)
            computed += term
        j = 1
        while j < len(self.a_):
            if self.a_[j] < self.a_[j - 1]:
                raise _domain_error('The digits of an Engel expansion must form a non-decreasing sequence; consider increasing the wide of the integer type.')
            if self.a_[j] == 9223372036854775807:
                raise _domain_error('The integer type Z does not have enough width to hold the terms of the Engel expansion; please widen the type.')
            j += 1
    def digits(self):
        return self.a_
