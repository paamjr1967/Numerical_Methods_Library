"""makima

Copyright Nick Thompson, 2020

Translated from boost/math/interpolators/makima.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

function_41 = 'boost::math::interpolators::makima::makima'
class makima():
    _shared = ('impl_',)
    def __init__(self, x, y, left_endpoint_derivative, right_endpoint_derivative):
        self.impl_ = None
        self.valid_ = False
        self.error_msg_ = ''
        if len(x) < 4:
            self.error_msg_ = 'Must be at least four data points.'
            _raise_domain_error(function_41, self.error_msg_, False)
            self.valid_ = False
            return
        s = [_nan]*len(x)
        m2 = _div(y[3] - y[2], x[3] - x[2])
        m1 = _div(y[2] - y[1], x[2] - x[1])
        m0 = _div(y[1] - y[0], x[1] - x[0])
        mm1 = 2.0 * m0 - m1
        mm2 = 2.0 * mm1 - m0
        w1 = abs(m1 - m0) + abs(m1 + m0)/2.0
        w2 = abs(mm1 - mm2) + abs(mm1 + mm2)/2.0
        if _isnan(left_endpoint_derivative):
            s[0] = _div(w1 * mm1 + w2 * m0, w1 + w2)
            if _isnan(s[0]):
                s[0] = 0.0
        else:
            s[0] = left_endpoint_derivative
        w1 = abs(m2 - m1) + abs(m2 + m1)/2.0
        w2 = abs(m0 - mm1) + abs(m0 + mm1)/2.0
        s[1] = _div(w1 * m0 + w2 * m1, w1 + w2)
        if _isnan(s[1]):
            s[1] = 0.0
        for i in range(2, (len(s) - 2) & 0xffffffffffffffff):
            mim2 = _div(y[i - 1] - y[i - 2], x[i - 1] - x[i - 2])
            mim1 = _div(y[i] - y[i - 1], x[i] - x[i - 1])
            mi = _div(y[i + 1] - y[i], x[i + 1] - x[i])
            mip1 = _div(y[i + 2] - y[i + 1], x[i + 2] - x[i + 1])
            w1 = abs(mip1 - mi) + abs(mip1 + mi)/2.0
            w2 = abs(mim1 - mim2) + abs(mim1 + mim2)/2.0
            s[i] = _div(w1 * mim1 + w2 * mi, w1 + w2)
            if _isnan(s[i]):
                s[i] = 0.0
        n = len(s)
        mnm4 = _div(y[n - 3] - y[n - 4], x[n - 3] - x[n - 4])
        mnm3 = _div(y[n - 2] - y[n - 3], x[n - 2] - x[n - 3])
        mnm2 = _div(y[n - 1] - y[n - 2], x[n - 1] - x[n - 2])
        mnm1 = 2.0 * mnm2 - mnm3
        mn = 2.0 * mnm1 - mnm2
        w1 = abs(mnm1 - mnm2) + abs(mnm1 + mnm2)/2.0
        w2 = abs(mnm3 - mnm4) + abs(mnm3 + mnm4)/2.0
        s[n - 2] = _div(w1 * mnm3 + w2 * mnm2, w1 + w2)
        if _isnan(s[n - 2]):
            s[n - 2] = 0.0
        w1 = abs(mn - mnm1) + abs(mn + mnm1)/2.0
        w2 = abs(mnm2 - mnm3) + abs(mnm2 + mnm3)/2.0
        if _isnan(right_endpoint_derivative):
            s[n - 1] = _div(w1 * mnm2 + w2 * mnm1, w1 + w2)
            if _isnan(s[n - 1]):
                s[n - 1] = 0.0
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
