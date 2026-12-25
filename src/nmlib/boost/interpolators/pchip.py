"""pchip

Copyright Nick Thompson, 2020

Translated from boost/math/interpolators/pchip.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

class pchip():
    _shared = ('impl_',)
    def __init__(self, x, y, left_endpoint_derivative, right_endpoint_derivative):
        self.impl_ = None
        self.valid_ = False
        self.error_msg_ = ''
        if len(x) < 4:
            oss = _basic_ostringstream()
            _out(_out(_out(_out(_out(oss, 'boost/math/interpolators/pchip.hpp'), ':'), 33), ':'), 'pchip')
            _out(oss, ' This interpolator requires at least four data points.')
            self.error_msg_ = oss.str_()
            _raise_domain_error('boost::math::interpolators::pchip::pchip', self.error_msg_, False)
            self.valid_ = False
            return
        s = _cp(x)
        _t1 = s
        for _t2 in range(len(_t1)):
            si = (_t1, _t2)
            si[0][si[1]] = _nan
        if _isnan(left_endpoint_derivative):
            s[0] = _div(y[1] - y[0], x[1] - x[0])
        else:
            s[0] = left_endpoint_derivative
        for k in range(1, (len(s) - 1) & 0xffffffffffffffff):
            hkm1 = x[k] - x[k - 1]
            dkm1 = _div(y[k] - y[k - 1], hkm1)
            hk = x[k + 1] - x[k]
            dk = _div(y[k + 1] - y[k], hk)
            w1 = 2.0 * hk + hkm1
            w2 = hk + 2.0 * hkm1
            if (((dk > 0.0 and dkm1 < 0.0) or (dk < 0.0 and dkm1 > 0.0)) or dk == 0.0) or dkm1 == 0.0:
                s[k] = 0.0
            else:
                s[k] = _div(w1 + w2, _div(w1, dkm1) + _div(w2, dk))
        n = len(s)
        if _isnan(right_endpoint_derivative):
            s[n - 1] = _div(y[n - 1] - y[n - 2], x[n - 1] - x[n - 2])
        else:
            s[n - 1] = right_endpoint_derivative
        self.impl_ = cubic_hermite_detail().init(x, y, s)
        self.valid_ = self.impl_.valid()
        if not self.valid_:
            self.error_msg_ = self.impl_.error_msg()
    def __call__(self, x):
        if not self.valid_:
            return _nan
        return self.impl_(x)
    def prime(self, x):
        if not self.valid_:
            return _nan
        return self.impl_.prime(x)

# names of other modules; imported last because the modules refer to each other
from ..interpolators.detail.cubic_hermite_detail import cubic_hermite_detail
