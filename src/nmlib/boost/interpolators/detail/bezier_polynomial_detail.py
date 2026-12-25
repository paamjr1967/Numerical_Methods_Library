"""bezier_polynomial_detail

Copyright Nick Thompson, 2021

Translated from boost/math/interpolators/detail/bezier_polynomial_detail.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *

the_storage = []
def get_bezier_storage(size):
    if len(the_storage) < size:
        _resize(the_storage, size, lambda: [0.0]*3)
    return the_storage
class bezier_polynomial_imp():
    def __init__(self):
        self.control_points_ = []
    def init(self, control_points):
        self.control_points_ = []
        if len(control_points) < 2:
            err = str(str(str(str(str(str('boost/math/interpolators/detail/bezier_polynomial_detail.hpp')) + str(':')) + str(_to_string(46))) + str(' At least two points are required to form a Bezier curve. Only ')) + str(_to_string(len(control_points)))) + str(' points have been provided.')
            raise _logic_error(err)
        dimension = len(control_points[0])
        for i in range(len(control_points)):
            if len(control_points[i]) != dimension:
                err2 = str(str(str(str('boost/math/interpolators/detail/bezier_polynomial_detail.hpp')) + str(':')) + str(_to_string(53))) + str(' All points passed to the Bezier polynomial must have the same dimension.')
                raise _logic_error(err2)
        self.control_points_ = control_points
        return self
    def __call__(self, t):
        if t < 0.0 or t > 1.0:
            _out(_out(_out(_out(_out(_out(_cerr, 'boost/math/interpolators/detail/bezier_polynomial_detail.hpp'), ':'), 64), ':'), 'operator()'), '\n')
            _out(_out(_out(_cerr, 'Querying the Bezier curve interpolator at t = '), t), ' is not allowed; t in [0,1] is required.\n')
            p = [0.0]*3
            for i in range(3):
                p[i] = _nan
            return p
        scratch_space = get_bezier_storage((len(self.control_points_) - 1) & 0xffffffffffffffff)
        i2 = 0
        while i2 < (len(self.control_points_) - 1) & 0xffffffffffffffff:
            j = 0
            while j < len(self.control_points_[0]):
                scratch_space[i2][j] = (1.0 - t) * self.control_points_[i2][j] + t * self.control_points_[i2 + 1][j]
                j += 1
            i2 += 1
        self.decasteljau_recursion(scratch_space, (len(self.control_points_) - 1) & 0xffffffffffffffff, t)
        return _cp(scratch_space[0])
    def prime(self, t):
        scratch_space = get_bezier_storage((len(self.control_points_) - 1) & 0xffffffffffffffff)
        i = 0
        while i < (len(self.control_points_) - 1) & 0xffffffffffffffff:
            j = 0
            while j < len(self.control_points_[0]):
                scratch_space[i][j] = self.control_points_[i + 1][j] - self.control_points_[i][j]
                j += 1
            i += 1
        self.decasteljau_recursion(scratch_space, (len(self.control_points_) - 1) & 0xffffffffffffffff, t)
        j2 = 0
        while j2 < len(self.control_points_[0]):
            scratch_space[0][j2] *= float((len(self.control_points_) - 1) & 0xffffffffffffffff)
            j2 += 1
        return _cp(scratch_space[0])
    def decasteljau_recursion(self, points, n, t):
        if n <= 1:
            return
        for i in range((n - 1) & 0xffffffffffffffff):
            j = 0
            while j < len(points[0]):
                points[i][j] = (1.0 - t) * points[i][j] + t * points[i + 1][j]
                j += 1
        self.decasteljau_recursion(points, (n - 1) & 0xffffffffffffffff, t)
