"""bessel_kn

Copyright (c) 2006 Xiaogang Zhang

Translated from boost/math/special_functions/detail/bessel_kn.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *
from ..._own import _sign, _signbit

def bessel_kn(n, x):
    value = 0.0
    current = 0.0
    prev = 0.0
    function = 'boost::math::bessel_kn<%1%>(%1%,%1%)'
    if x < 0.0:
        return _raise_domain_error(function, 'Got x = %1%, but argument x must be non-negative, complex number result not supported.', x)
    if x == 0.0:
        return _raise_overflow_error(function, None) if n == 0 else _raise_domain_error(function, 'Got x = %1%, but argument x must be positive, complex number result not supported.', x)
    if n < 0:
        n = -n
    if n == 0:
        value = bessel_k0(x)
    elif n == 1:
        value = bessel_k1(x)
    else:
        prev = bessel_k0(x)
        current = bessel_k1(x)
        if prev < 2.2250738585072014e-308 or current < 2.2250738585072014e-308:
            Iv = [0.0]
            Kv = [0.0]
            bessel_ik(float(n), x, (Iv, 0), (Kv, 0), 2)
            return Kv[0]
        k = 1
        scale = 1.0
        while True:
            fact = _div(float(2 * k), x)
            if _div(1.7976931348623157e+308 - abs(prev), fact) < abs(current):
                scale = _div(scale, current)
                prev = _div(prev, current)
                current = 1.0
            value = fact * current + prev
            prev = current
            current = value
            k += 1
            if not k < n: break
        if 1.7976931348623157e+308 * scale < abs(value):
            return float((-1 if _signbit(scale) != 0 else 1) * _sign(value)) * _raise_overflow_error(function, None)
        value = _div(value, scale)
    return value

# names of other modules; imported last because the modules refer to each other
from ...special_functions.detail.bessel_ik import bessel_ik
from ...special_functions.detail.bessel_k0 import bessel_k0
from ...special_functions.detail.bessel_k1 import bessel_k1
