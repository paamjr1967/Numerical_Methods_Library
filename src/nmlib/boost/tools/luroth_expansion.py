"""luroth_expansion

(C) Copyright Nick Thompson 2020.

Translated from boost/math/tools/luroth_expansion.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

class luroth_expansion():
    def __init__(self, x):
        self.x_ = x
        self.d_ = []
        if not _isfinite(x):
            raise _domain_error('Cannot convert non-finites into a Luroth representation.')
        dn1 = _floor(x)
        self.d_.append(_i64(dn1))
        if dn1 == x:
            return
        x = x - dn1
        computed = dn1
        prod = 1.0
        i = 1.0
        scale = (2.220446049250313e-16 * abs(self.x_))/2.0
        while abs(self.x_ - computed) > (i, i := i + 1)[0] * scale:
            recip = _div(1.0, x)
            dn = _floor(recip)
            if recip == dn:
                self.d_.append(_i64(dn - 1.0))
                break
            self.d_.append(_i64(dn))
            tmp = _div(1.0, dn + 1.0)
            computed += prod * tmp
            prod *= _div(tmp, dn)
            x = dn * (dn + 1.0) * (x - tmp)
        k = 1
        while k < len(self.d_):
            if self.d_[k] <= 0:
                raise _domain_error('Found a digit <= 0; this is an error.')
            k += 1
    def digits(self):
        return self.d_
