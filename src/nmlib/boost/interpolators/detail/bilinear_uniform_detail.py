"""bilinear_uniform_detail

Copyright Nick Thompson, 2021

Translated from boost/math/interpolators/detail/bilinear_uniform_detail.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *

class bilinear_uniform_imp():
    def __init__(self):
        self.fieldData_ = []
        self.rows_ = 0
        self.cols_ = 0
        self.x0_ = 0.0
        self.y0_ = 0.0
        self.dx_ = 0.0
        self.dy_ = 0.0
    def init(self, fieldData, rows, cols, dx, dy, x0, y0):
        self.fieldData_ = []
        self.rows_ = 0
        self.cols_ = 0
        self.x0_ = 0.0
        self.y0_ = 0.0
        self.dx_ = 0.0
        self.dy_ = 0.0
        if len(fieldData) != rows * cols:
            err = str(str(str(str(str(str(str(str(str(str('boost/math/interpolators/detail/bilinear_uniform_detail.hpp')) + str(':')) + str(_to_string(35))) + str(' The field data must have rows*cols elements. There are ')) + str(_to_string(rows))) + str(' rows and ')) + str(_to_string(cols))) + str(' columns but ')) + str(_to_string(len(fieldData)))) + str(' elements in the field data.')
            raise _logic_error(err)
        if rows < 2:
            raise _logic_error('There must be at least two rows of data for bilinear interpolation to be well-defined.')
        if cols < 2:
            raise _logic_error('There must be at least two columns of data for bilinear interpolation to be well-defined.')
        self.fieldData_ = fieldData
        self.rows_ = rows
        self.cols_ = cols
        self.x0_ = x0
        self.y0_ = y0
        self.dx_ = dx
        self.dy_ = dy
        if self.dx_ <= 0.0:
            err2 = str(str(str(str(str(str('boost/math/interpolators/detail/bilinear_uniform_detail.hpp')) + str(':')) + str(_to_string(55))) + str(' dx = ')) + str(_to_string(dx))) + str(', but dx > 0 is required. Are the arguments out of order?')
            raise _logic_error(err2)
        if self.dy_ <= 0.0:
            err3 = str(str(str(str(str(str('boost/math/interpolators/detail/bilinear_uniform_detail.hpp')) + str(':')) + str(_to_string(59))) + str(' dy = ')) + str(_to_string(dy))) + str(', but dy > 0 is required. Are the arguments out of order?')
            raise _logic_error(err3)
        return self
    def __call__(self, x, y):
        if x > self.x0_ + float((self.cols_ - 1) & 0xffffffffffffffff) * self.dx_ or x < self.x0_:
            _out(_out(_out(_out(_out(_out(_cerr, 'boost/math/interpolators/detail/bilinear_uniform_detail.hpp'), ':'), 68), ':'), 'operator()'), '\n')
            _out(_out(_out(_out(_out(_cerr, 'Querying the bilinear_uniform interpolator at (x,y) = ('), x), ', '), y), ') is not allowed.\n')
            _out(_out(_out(_out(_out(_cerr, 'x must lie in the interval ['), self.x0_), ', '), self.x0_ + float((self.cols_ - 1) & 0xffffffffffffffff) * self.dx_), ']\n')
            return _nan
        if y > self.y0_ + float((self.rows_ - 1) & 0xffffffffffffffff) * self.dy_ or y < self.y0_:
            _out(_out(_out(_out(_out(_out(_cerr, 'boost/math/interpolators/detail/bilinear_uniform_detail.hpp'), ':'), 74), ':'), 'operator()'), '\n')
            _out(_out(_out(_out(_out(_cerr, 'Querying the bilinear_uniform interpolator at (x,y) = ('), x), ', '), y), ') is not allowed.\n')
            _out(_out(_out(_out(_out(_cerr, 'y must lie in the interval ['), self.y0_), ', '), self.y0_ + float((self.rows_ - 1) & 0xffffffffffffffff) * self.dy_), ']\n')
            return _nan
        s = _div(x - self.x0_, self.dx_)
        s0 = _floor(s)
        t = _div(y - self.y0_, self.dy_)
        t0 = _floor(t)
        xidx = _u64(s0)
        yidx = _u64(t0)
        idx = yidx * self.cols_ + xidx
        alpha = s - s0
        beta = t - t0
        fhi = 0.0
        if alpha <= 2.0 * s0 * 2.220446049250313e-16:
            fhi = self.fieldData_[idx]
        else:
            fhi = (1.0 - alpha) * self.fieldData_[idx] + alpha * self.fieldData_[idx + 1]
        if beta <= 2.0 * t0 * 2.220446049250313e-16:
            return fhi
        bottom_left = self.fieldData_[idx + self.cols_]
        flo = 0.0
        if alpha <= 2.0 * s0 * 2.220446049250313e-16:
            flo = bottom_left
        else:
            flo = (1.0 - alpha) * bottom_left + alpha * self.fieldData_[idx + self.cols_ + 1]
        return (1.0 - beta) * fhi + beta * flo
