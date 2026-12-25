"""centered_continued_fraction

(C) Copyright Nick Thompson 2020.

Translated from boost/math/tools/centered_continued_fraction.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

class centered_continued_fraction():
    def __init__(self, x):
        self.x_ = x
        self.b_ = []
        if not _isfinite(x):
            raise _domain_error('Cannot convert non-finites into continued fractions.')
        bj = _round(x)
        self.b_.append(_i64(bj))
        if bj == x:
            return
        x = _div(1.0, x - bj)
        f = bj
        if bj == 0.0:
            f = 3.5601181736115222e-307
        C = f
        D = 0.0
        i = 0
        while abs(f - self.x_) >= float(1 + (i, i := i + 1)[0]) * 2.220446049250313e-16 * abs(self.x_):
            bj = _round(x)
            self.b_.append(_i64(bj))
            x = _div(1.0, x - bj)
            D += bj
            if D == 0.0:
                D = 3.5601181736115222e-307
            C = bj + _div(1.0, C)
            if C == 0.0:
                C = 3.5601181736115222e-307
            D = _div(1.0, D)
            f *= C * D
        if len(self.b_) > 2 and self.b_[-1] == 1:
            self.b_[len(self.b_) - 2] += 1
            _resize(self.b_, (len(self.b_) - 1) & 0xffffffffffffffff, lambda: 0)
        k = 1
        while k < len(self.b_):
            if self.b_[k] == 0:
                oss = _basic_ostringstream()
                _out(_out(_out(_out(_out(_out(_out(_out(_out(oss, 'Found a zero partial denominator: b['), k), '] = '), self.b_[k]), '.'), " This means the integer type '"), ('the integer type')), "' has overflowed and you need to use a wider type,"), ' or there is a bug.')
                raise _overflow_error(oss.str_())
            k += 1
    def partial_denominators(self):
        return self.b_
