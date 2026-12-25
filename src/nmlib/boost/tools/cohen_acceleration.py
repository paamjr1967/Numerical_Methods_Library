"""cohen_acceleration

(C) Copyright Nick Thompson 2020.

Translated from boost/math/tools/cohen_acceleration.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def cohen_acceleration(generator, n):
    n_ = float(n)
    if n < 0:
        n_ = _ceil(_log(1.8014398509481984e+16) * 0.5672963285532555)
        n = _i64(n_)
    d = _pow(3.0 + _sqrt(8.0), n_)
    d = (d + _div(1.0, d))/2.0
    b = -1.0
    c = -d
    s = 0.0
    k = 0.0
    while k < n_:
        c = b - c
        s += c * generator[0][generator[1]]()
        b = _div((k + n_) * (k - n_) * b, (k + 0.5) * (k + 1.0))
        k += 1
    return _div(s, d)
