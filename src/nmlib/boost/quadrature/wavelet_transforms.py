"""wavelet_transforms

Copyright Nick Thompson, 2020

Translated from boost/math/quadrature/wavelet_transforms.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

class daubechies_wavelet_transform():
    _shared = ('f_',)
    def __init__(self, f, grid_refinements, tol, max_refinements):
        self.f_ = f
        self.psi_ = daubechies_wavelet().init(grid_refinements)
        self.tol_ = tol
        self.max_refinements_ = max_refinements
    def __call__(self, s, t):
        g = (lambda u: self.f_(s * u + t) * self.psi_(u))
        _tup = self.psi_.support()
        a = _tup[0]
        b = _tup[1]
        return _sqrt(abs(s)) * trapezoidal_2(g, a, b, self.tol_, self.max_refinements_ & 0xffffffffffffffff, None, None)
class daubechies_wavelet_transform_2():
    _shared = ('f_',)
    def __init__(self, f, grid_refinements, tol, max_refinements):
        self.f_ = f
        self.psi_ = daubechies_wavelet_2().init(grid_refinements)
        self.tol_ = tol
        self.max_refinements_ = max_refinements
    def __call__(self, s, t):
        g = (lambda u: self.f_(s * u + t) * self.psi_(u))
        _tup = self.psi_.support()
        a = _tup[0]
        b = _tup[1]
        return _sqrt(abs(s)) * trapezoidal_2(g, a, b, self.tol_, self.max_refinements_ & 0xffffffffffffffff, None, None)
class daubechies_wavelet_transform_3():
    _shared = ('f_',)
    def __init__(self, f, grid_refinements, tol, max_refinements):
        self.f_ = f
        self.psi_ = daubechies_wavelet_3().init(grid_refinements)
        self.tol_ = tol
        self.max_refinements_ = max_refinements
    def __call__(self, s, t):
        g = (lambda u: self.f_(s * u + t) * self.psi_(u))
        _tup = self.psi_.support()
        a = _tup[0]
        b = _tup[1]
        return _sqrt(abs(s)) * trapezoidal_2(g, a, b, self.tol_, self.max_refinements_ & 0xffffffffffffffff, None, None)
class daubechies_wavelet_transform_4():
    _shared = ('f_',)
    def __init__(self, f, grid_refinements, tol, max_refinements):
        self.f_ = f
        self.psi_ = daubechies_wavelet_4().init(grid_refinements)
        self.tol_ = tol
        self.max_refinements_ = max_refinements
    def __call__(self, s, t):
        g = (lambda u: self.f_(s * u + t) * self.psi_(u))
        _tup = self.psi_.support()
        a = _tup[0]
        b = _tup[1]
        return _sqrt(abs(s)) * trapezoidal_2(g, a, b, self.tol_, self.max_refinements_ & 0xffffffffffffffff, None, None)
class daubechies_wavelet_transform_5():
    _shared = ('f_',)
    def __init__(self, f, grid_refinements, tol, max_refinements):
        self.f_ = f
        self.psi_ = daubechies_wavelet_5().init(grid_refinements)
        self.tol_ = tol
        self.max_refinements_ = max_refinements
    def __call__(self, s, t):
        g = (lambda u: self.f_(s * u + t) * self.psi_(u))
        _tup = self.psi_.support()
        a = _tup[0]
        b = _tup[1]
        return _sqrt(abs(s)) * trapezoidal_2(g, a, b, self.tol_, self.max_refinements_ & 0xffffffffffffffff, None, None)
class daubechies_wavelet_transform_6():
    _shared = ('f_',)
    def __init__(self, f, grid_refinements, tol, max_refinements):
        self.f_ = f
        self.psi_ = daubechies_wavelet_6().init(grid_refinements)
        self.tol_ = tol
        self.max_refinements_ = max_refinements
    def __call__(self, s, t):
        g = (lambda u: self.f_(s * u + t) * self.psi_(u))
        _tup = self.psi_.support()
        a = _tup[0]
        b = _tup[1]
        return _sqrt(abs(s)) * trapezoidal_2(g, a, b, self.tol_, self.max_refinements_ & 0xffffffffffffffff, None, None)

# names of other modules; imported last because the modules refer to each other
from ..quadrature.trapezoidal import trapezoidal_2
from ..special_functions.daubechies_wavelet import daubechies_wavelet, daubechies_wavelet_2, daubechies_wavelet_3, daubechies_wavelet_4, daubechies_wavelet_5, daubechies_wavelet_6
