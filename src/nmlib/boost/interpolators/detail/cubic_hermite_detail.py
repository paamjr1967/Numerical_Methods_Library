"""cubic_hermite_detail

Copyright Nick Thompson, 2020

Translated from boost/math/interpolators/detail/cubic_hermite_detail.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *

function_36 = 'boost::math::interpolators::detail::cubic_hermite_detail::cubic_hermite_detail'
_function_37 = None
def function_37():
    global _function_37
    if _function_37 is None:
        _function_37 = 'boost::math::interpolators::detail::cubic_hermite_detail::operator()'
    return _function_37
function_38 = 'boost::math::interpolators::detail::cubic_hermite_detail::prime'
function_39 = 'boost::math::interpolators::detail::cardinal_cubic_hermite_detail_aos::cardinal_cubic_hermite_detail_aos'
_function_40 = None
def function_40():
    global _function_40
    if _function_40 is None:
        _function_40 = 'boost::math::interpolators::detail::cardinal_cubic_hermite_detail_aos::operator()'
    return _function_40
class cubic_hermite_detail():
    def __init__(self):
        self.x_ = []
        self.y_ = []
        self.dydx_ = []
        self.valid_ = False
        self.error_msg_ = ''
    def init(self, x, y, dydx):
        self.x_ = x
        self.y_ = y
        self.dydx_ = dydx
        self.valid_ = False
        self.error_msg_ = ''
        if len(self.x_) != len(self.y_):
            self.error_msg_ = 'There must be the same number of ordinates as abscissas.'
            _raise_domain_error(function_36, self.error_msg_, False)
            self.valid_ = False
            return self
        if len(self.x_) != len(self.dydx_):
            self.error_msg_ = 'There must be the same number of ordinates as derivative values.'
            _raise_domain_error(function_36, self.error_msg_, False)
            self.valid_ = False
            return self
        if len(self.x_) < 2:
            self.error_msg_ = 'Must be at least two data points.'
            _raise_domain_error(function_36, self.error_msg_, False)
            self.valid_ = False
            return self
        x0 = self.x_[0]
        i = 1
        while i < len(self.x_):
            x1 = self.x_[i]
            if x1 <= x0:
                oss = _basic_ostringstream()
                oss.precision(18)
                _out(oss, 'Abscissas must be listed in strictly increasing order x0 < x1 < ... < x_{n-1}, ')
                _out(_out(_out(_out(_out(_out(_out(_out(_out(oss, 'but at x['), (i - 1) & 0xffffffffffffffff), '] = '), x0), ', and x['), i), '] = '), x1), '.\n')
                self.error_msg_ = oss.str_()
                _raise_domain_error(function_36, self.error_msg_, False)
                self.valid_ = False
                return self
            x0 = x1
            i += 1
        self.valid_ = True
        return self
    def __call__(self, x):
        if not self.valid_:
            return _nan
        if x < self.x_[0] or x > self.x_[-1]:
            oss = _basic_ostringstream()
            oss.precision(18)
            _out(_out(_out(_out(_out(_out(_out(oss, 'Requested abscissa x = '), x), ', which is outside of allowed range ['), self.x_[0]), ', '), self.x_[-1]), ']')
            return _raise_domain_error(function_37(), oss.str_(), x)
        if x == self.x_[-1]:
            return self.y_[-1]
        it = _upper_bound((self.x_, 0), (self.x_, len(self.x_)), x)
        i = it[1] - (self.x_, 0)[1] - 1
        x0 = (_t1 := _padd(it, -1))[0][_t1[1]]
        x1 = it[0][it[1]]
        y0 = self.y_[i]
        y1 = self.y_[i + 1]
        s0 = self.dydx_[i]
        s1 = self.dydx_[i + 1]
        dx = x1 - x0
        t = _div(x - x0, dx)
        y = (1.0 - t) * (1.0 - t) * (y0 * (1.0 + 2.0 * t) + s0 * (x - x0)) + t * t * (y1 * (3.0 - 2.0 * t) + dx * s1 * (t - 1.0))
        return y
    def prime(self, x):
        if not self.valid_:
            return _nan
        if x < self.x_[0] or x > self.x_[-1]:
            oss = _basic_ostringstream()
            oss.precision(18)
            _out(_out(_out(_out(_out(_out(_out(oss, 'Requested abscissa x = '), x), ', which is outside of allowed range ['), self.x_[0]), ', '), self.x_[-1]), ']')
            return _raise_domain_error(function_38, oss.str_(), x)
        if x == self.x_[-1]:
            return self.dydx_[-1]
        it = _upper_bound((self.x_, 0), (self.x_, len(self.x_)), x)
        i = it[1] - (self.x_, 0)[1] - 1
        x0 = (_t1 := _padd(it, -1))[0][_t1[1]]
        x1 = it[0][it[1]]
        y0 = self.y_[i]
        y1 = self.y_[i + 1]
        s0 = self.dydx_[i]
        s1 = self.dydx_[i + 1]
        dx = x1 - x0
        d1 = _div(y1 - y0 - s0 * dx, dx * dx)
        d2 = _div(s1 - s0, 2.0 * dx)
        c2 = 3.0 * d1 - 2.0 * d2
        c3 = _div(2.0 * (d2 - d1), dx)
        return s0 + 2.0 * c2 * (x - x0) + 3.0 * c3 * (x - x0) * (x - x0)
    def valid(self):
        return self.valid_
    def error_msg(self):
        return self.error_msg_
class cardinal_cubic_hermite_detail_aos():
    def __init__(self):
        self.dat_ = []
        self.x0_ = 0.0
        self.inv_dx_ = 0.0
        self.valid_ = False
        self.error_msg_ = ''
    def init(self, dat, x0, dx):
        self.dat_ = dat
        self.x0_ = x0
        self.inv_dx_ = _div(1.0, dx)
        self.valid_ = False
        self.error_msg_ = ''
        if len(self.dat_) < 2:
            self.error_msg_ = 'Must be at least two data points.'
            _raise_domain_error(function_39, self.error_msg_, False)
            self.valid_ = False
            return self
        if len(self.dat_[0]) != 2:
            self.error_msg_ = "Each datum must contain (y, y'), and nothing else."
            _raise_domain_error(function_39, self.error_msg_, False)
            self.valid_ = False
            return self
        if dx <= 0.0:
            self.error_msg_ = 'dx > 0 is required.'
            _raise_domain_error(function_39, self.error_msg_, False)
            self.valid_ = False
            return self
        for d in self.dat_:
            d[1] *= dx
        self.valid_ = True
        return self
    def __call__(self, x):
        if not self.valid_:
            return _nan
        xf = self.x0_ + _div(float((len(self.dat_) - 1) & 0xffffffffffffffff), self.inv_dx_)
        if x < self.x0_ or x > xf:
            oss = _basic_ostringstream()
            oss.precision(18)
            _out(_out(_out(_out(_out(_out(_out(oss, 'Requested abscissa x = '), x), ', which is outside of allowed range ['), self.x0_), ', '), xf), ']')
            return _raise_domain_error(function_40(), oss.str_(), x)
        if x == xf:
            return self.dat_[-1][0]
        return self.unchecked_evaluation(x)
    def unchecked_evaluation(self, x):
        if not self.valid_:
            return _nan
        s = (x - self.x0_) * self.inv_dx_
        ii = _floor(s)
        i = _u64(ii)
        t = s - ii
        if t == 0.0:
            return self.dat_[i][0]
        y0 = self.dat_[i][0]
        y1 = self.dat_[i + 1][0]
        dy0 = self.dat_[i][1]
        dy1 = self.dat_[i + 1][1]
        r = 1.0 - t
        return r * r * (y0 * (1.0 + 2.0 * t) + dy0 * t) + t * t * (y1 * (3.0 - 2.0 * t) - dy1 * r)
