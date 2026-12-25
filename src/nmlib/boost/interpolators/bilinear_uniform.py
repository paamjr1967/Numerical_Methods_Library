"""bilinear_uniform

Copyright Nick Thompson, 2021

Translated from boost/math/interpolators/bilinear_uniform.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

class bilinear_uniform():
    _shared = ('m_imp',)
    def __init__(self, fieldData, rows, cols, dx, dy, x0, y0):
        rows = [rows]
        cols = [cols]
        dx = [dx]
        dy = [dy]
        x0 = [x0]
        y0 = [y0]
        self.m_imp = bilinear_uniform_imp().init(fieldData, rows[0], cols[0], dx[0], dy[0], x0[0], y0[0])
    def __call__(self, x, y):
        return self.m_imp(x, y)

# names of other modules; imported last because the modules refer to each other
from ..interpolators.detail.bilinear_uniform_detail import bilinear_uniform_imp
