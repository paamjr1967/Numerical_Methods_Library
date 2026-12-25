"""quintic_hermite_detail

Copyright Nick Thompson, 2020

Translated from boost/math/interpolators/detail/quintic_hermite_detail.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *

class quintic_hermite_detail():
    def __init__(self):
        self.x_ = []
        self.y_ = []
        self.dydx_ = []
        self.d2ydx2_ = []
    def init(self, x, y, dydx, d2ydx2):
        self.x_ = x
        self.y_ = y
        self.dydx_ = dydx
        self.d2ydx2_ = d2ydx2
        if len(self.x_) != len(self.y_):
            raise _domain_error('Number of abscissas must = number of ordinates.')
        if len(self.x_) != len(self.dydx_):
            raise _domain_error('Numbers of derivatives must = number of abscissas.')
        if len(self.x_) != len(self.d2ydx2_):
            raise _domain_error('Number of second derivatives must equal number of abscissas.')
        if len(self.x_) < 2:
            raise _domain_error('At least 2 abscissas are required.')
        x0 = self.x_[0]
        i = 1
        while i < len(self.x_):
            x1 = self.x_[i]
            if x1 <= x0:
                raise _domain_error('Abscissas must be sorted in strictly increasing order x0 < x1 < ... < x_{n-1}')
            x0 = x1
            i += 1
        return self
    def __call__(self, x):
        if x < self.x_[0] or x > self.x_[-1]:
            oss = _basic_ostringstream()
            oss.precision(18)
            _out(_out(_out(_out(_out(_out(_out(oss, 'Requested abscissa x = '), x), ', which is outside of allowed range ['), self.x_[0]), ', '), self.x_[-1]), ']')
            raise _domain_error(oss.str_())
        if x == self.x_[-1]:
            return self.y_[-1]
        it = _upper_bound((self.x_, 0), (self.x_, len(self.x_)), x)
        i = it[1] - (self.x_, 0)[1] - 1
        x0 = (_t1 := _padd(it, -1))[0][_t1[1]]
        x1 = it[0][it[1]]
        y0 = self.y_[i]
        y1 = self.y_[i + 1]
        v0 = self.dydx_[i]
        v1 = self.dydx_[i + 1]
        a0 = self.d2ydx2_[i]
        a1 = self.d2ydx2_[i + 1]
        dx = x1 - x0
        t = _div(x - x0, dx)
        t2 = t * t
        t3 = t2 * t
        y = (1.0 - t3 * (10.0 + t * (-15.0 + 6.0 * t))) * y0
        y += t * (1.0 + t2 * (-6.0 + t * (8.0 - 3.0 * t))) * v0 * dx
        y += (t2 * (1.0 + t * (-3.0 + t * (3.0 - t))) * a0 * dx * dx)/2.0
        y += t3 * (((1.0 + t * (-2.0 + t)) * a1 * dx * dx)/2.0 + (-4.0 + t * (7.0 - 3.0 * t)) * v1 * dx + (10.0 + t * (-15.0 + 6.0 * t)) * y1)
        return y
    def prime(self, x):
        if x < self.x_[0] or x > self.x_[-1]:
            oss = _basic_ostringstream()
            oss.precision(18)
            _out(_out(_out(_out(_out(_out(_out(oss, 'Requested abscissa x = '), x), ', which is outside of allowed range ['), self.x_[0]), ', '), self.x_[-1]), ']')
            raise _domain_error(oss.str_())
        if x == self.x_[-1]:
            return self.dydx_[-1]
        it = _upper_bound((self.x_, 0), (self.x_, len(self.x_)), x)
        i = it[1] - (self.x_, 0)[1] - 1
        x0 = (_t1 := _padd(it, -1))[0][_t1[1]]
        x1 = it[0][it[1]]
        dx = x1 - x0
        y0 = self.y_[i]
        y1 = self.y_[i + 1]
        v0 = self.dydx_[i]
        v1 = self.dydx_[i + 1]
        a0 = self.d2ydx2_[i]
        a1 = self.d2ydx2_[i + 1]
        t = _div(x - x0, dx)
        u = 1.0 - t
        z0 = 30.0 * t * t * u * u
        z1 = u * u * (1.0 + t * (2.0 - 15.0 * t))
        z2 = t * t * (1.0 + u * (2.0 - 15.0 * u))
        m = _div(y1 - y0, dx)
        dydx = v0 + (z0 * (m - v0) + z2 * (v1 - v0)) if t < 0.5 else v1 + (z0 * (m - v1) + z1 * (v0 - v1))
        dydx += (t * dx)/2.0 * (u * u * (2.0 - 5.0 * t) * a0 + t * u * (3.0 - 5.0 * t) * a1)
        return dydx
class cardinal_quintic_hermite_detail_aos():
    def __init__(self):
        self.data_ = []
        self.x0_ = 0.0
        self.inv_dx_ = 0.0
    def init(self, data, x0, dx):
        self.data_ = data
        self.x0_ = x0
        self.inv_dx_ = _div(1.0, dx)
        if len(self.data_) < 2:
            raise _domain_error('At least two points are required to interpolate using cardinal_quintic_hermite_aos')
        if len(self.data_[0]) != 3:
            raise _domain_error("Each datum passed to the cardinal_quintic_hermite_aos must have three elements: {y, y', y''}")
        if dx <= 0.0:
            raise _domain_error('dx > 0 is required.')
        for datum in self.data_:
            datum[1] *= dx
            datum[2] *= (dx * dx)/2.0
        return self
    def __call__(self, x):
        xf = self.x0_ + _div(float((len(self.data_) - 1) & 0xffffffffffffffff), self.inv_dx_)
        if x < self.x0_ or x > xf:
            oss = _basic_ostringstream()
            oss.precision(18)
            _out(_out(_out(_out(_out(_out(_out(oss, 'Requested abscissa x = '), x), ', which is outside of allowed range ['), self.x0_), ', '), xf), ']')
            raise _domain_error(oss.str_())
        if x == xf:
            return self.data_[-1][0]
        return self.unchecked_evaluation(x)
    def unchecked_evaluation(self, x):
        s = (x - self.x0_) * self.inv_dx_
        ii = _floor(s)
        i = _u64(ii)
        t = s - ii
        if t == 0.0:
            return self.data_[i][0]
        y0 = self.data_[i][0]
        dy0 = self.data_[i][1]
        d2y0 = self.data_[i][2]
        y1 = self.data_[i + 1][0]
        dy1 = self.data_[i + 1][1]
        d2y1 = self.data_[i + 1][2]
        y = (1.0 - t * t * t * (10.0 + t * (-15.0 + 6.0 * t))) * y0
        y += t * (1.0 + t * t * (-6.0 + t * (8.0 - 3.0 * t))) * dy0
        y += t * t * (1.0 + t * (-3.0 + t * (3.0 - t))) * d2y0
        y += t * t * t * ((1.0 + t * (-2.0 + t)) * d2y1 + (-4.0 + t * (7.0 - 3.0 * t)) * dy1 + (10.0 + t * (-15.0 + 6.0 * t)) * y1)
        return y
