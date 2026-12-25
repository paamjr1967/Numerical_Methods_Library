"""septic_hermite_detail

Copyright Nick Thompson, 2020

Translated from boost/math/interpolators/detail/septic_hermite_detail.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *

class septic_hermite_detail():
    def __init__(self):
        self.x_ = []
        self.y_ = []
        self.dydx_ = []
        self.d2ydx2_ = []
        self.d3ydx3_ = []
    def init(self, x, y, dydx, d2ydx2, d3ydx3):
        self.x_ = x
        self.y_ = y
        self.dydx_ = dydx
        self.d2ydx2_ = d2ydx2
        self.d3ydx3_ = d3ydx3
        if len(self.x_) != len(self.y_):
            raise _domain_error('Number of abscissas must = number of ordinates.')
        if len(self.x_) != len(self.dydx_):
            raise _domain_error('Numbers of derivatives must = number of abscissas.')
        if len(self.x_) != len(self.d2ydx2_):
            raise _domain_error('Number of second derivatives must equal number of abscissas.')
        if len(self.x_) != len(self.d3ydx3_):
            raise _domain_error('Number of third derivatives must equal number of abscissas.')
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
        dx = x1 - x0
        t = _div(x - x0, dx)
        t2 = t * t
        t3 = t2 * t
        t4 = t3 * t
        dx2 = (dx * dx)/2.0
        dx3 = (dx2 * dx)/3.0
        s = t4 * (-35.0 + t * (84.0 + t * (-70.0 + 20.0 * t)))
        z4 = -s
        z0 = s + 1.0
        z1 = t * (1.0 + t3 * (-20.0 + t * (45.0 + t * (-36.0 + 10.0 * t))))
        z2 = t2 * (1.0 + t2 * (-10.0 + t * (20.0 + t * (-15.0 + 4.0 * t))))
        z3 = t3 * (1.0 + t * (-4.0 + t * (6.0 + t * (-4.0 + t))))
        z5 = t4 * (-15.0 + t * (39.0 + t * (-34.0 + 10.0 * t)))
        z6 = t4 * (5.0 + t * (-14.0 + t * (13.0 - 4.0 * t)))
        z7 = t4 * (-1.0 + t * (3.0 + t * (-3.0 + t)))
        y0 = self.y_[i]
        y1 = self.y_[i + 1]
        v0 = self.dydx_[i]
        v1 = self.dydx_[i + 1]
        a0 = self.d2ydx2_[i]
        a1 = self.d2ydx2_[i + 1]
        j0 = self.d3ydx3_[i]
        j1 = self.d3ydx3_[i + 1]
        return z0 * y0 + z4 * y1 + (z1 * v0 + z5 * v1) * dx + (z2 * a0 + z6 * a1) * dx2 + (z3 * j0 + z7 * j1) * dx3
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
        y0 = self.y_[i]
        y1 = self.y_[i + 1]
        v0 = self.dydx_[i]
        v1 = self.dydx_[i + 1]
        a0 = self.d2ydx2_[i]
        a1 = self.d2ydx2_[i + 1]
        j0 = self.d3ydx3_[i]
        j1 = self.d3ydx3_[i + 1]
        dx = x1 - x0
        t = _div(x - x0, dx)
        t2 = t * t
        t3 = t2 * t
        u = 1.0 - t
        u2 = u * u
        u3 = u2 * u
        z1 = u3 * (1.0 + t * (3.0 + t * (6.0 - 70.0 * t)))
        z2 = t3 * (1.0 + u * (3.0 + u * (6.0 - 70.0 * u)))
        z3 = u3 * (1.0 + t * (3.0 - 14.0 * t))
        z4 = t2 * u * (10.0 + t * (-25.0 + 14.0 * t))
        z5 = u3 * (3.0 - 7.0 * t)
        z6 = t * u2 * (-4.0 + 7.0 * t)
        m = _div(y1 - y0, dx)
        z0 = 140.0 * t3 * u3
        dydx = v0 + (z0 * (m - v0) + z2 * (v1 - v0)) if t < 0.5 else v1 + (z0 * (m - v1) + z1 * (v0 - v1))
        dydx += (x - x0) * (z3 * a0 + z4 * a1)
        dydx += ((x - x0) * (x - x0) * (z5 * j0 + z6 * j1))/6.0
        return dydx
class cardinal_septic_hermite_detail_aos():
    def __init__(self):
        self.data_ = []
        self.x0_ = 0.0
        self.inv_dx_ = 0.0
    def init(self, dat, x0, dx):
        self.data_ = dat
        self.x0_ = x0
        self.inv_dx_ = _div(1.0, dx)
        if len(self.data_) < 2:
            raise _domain_error('At least 2 abscissas are required.')
        if len(self.data_[0]) != 4:
            raise _domain_error('There must be 4 data items per struct.')
        for datum in self.data_:
            datum[1] *= dx
            datum[2] *= (dx * dx)/2.0
            datum[3] *= (dx * dx * dx)/6.0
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
        s3 = (x - self.x0_) * self.inv_dx_
        ii = _floor(s3)
        i = _u64(ii)
        t = s3 - ii
        if t == 0.0:
            return self.data_[i][0]
        t2 = t * t
        t3 = t2 * t
        t4 = t3 * t
        s = t4 * (-35.0 + t * (84.0 + t * (-70.0 + 20.0 * t)))
        z4 = -s
        z0 = s + 1.0
        z1 = t * (1.0 + t3 * (-20.0 + t * (45.0 + t * (-36.0 + 10.0 * t))))
        z2 = t2 * (1.0 + t2 * (-10.0 + t * (20.0 + t * (-15.0 + 4.0 * t))))
        z3 = t3 * (1.0 + t * (-4.0 + t * (6.0 + t * (-4.0 + t))))
        z5 = t4 * (-15.0 + t * (39.0 + t * (-34.0 + 10.0 * t)))
        z6 = t4 * (5.0 + t * (-14.0 + t * (13.0 - 4.0 * t)))
        z7 = t4 * (-1.0 + t * (3.0 + t * (-3.0 + t)))
        y0 = self.data_[i][0]
        dy0 = self.data_[i][1]
        a0 = self.data_[i][2]
        j0 = self.data_[i][3]
        y1 = self.data_[i + 1][0]
        dy1 = self.data_[i + 1][1]
        a1 = self.data_[i + 1][2]
        j1 = self.data_[i + 1][3]
        return z0 * y0 + z1 * dy0 + z2 * a0 + z3 * j0 + z4 * y1 + z5 * dy1 + z6 * a1 + z7 * j1
