"""ooura_fourier_integrals

Copyright Nick Thompson, 2019

Translated from boost/math/quadrature/ooura_fourier_integrals.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

class ooura_fourier_sin():
    _shared = ('impl_',)
    def __init__(self, relative_error_tolerance, levels):
        levels = [levels]
        self.impl_ = ooura_fourier_sin_detail().init(relative_error_tolerance, levels[0])
    def integrate(self, f, omega):
        return self.impl_.integrate(f, omega)
class ooura_fourier_cos():
    _shared = ('impl_',)
    def __init__(self, relative_error_tolerance, levels):
        levels = [levels]
        self.impl_ = ooura_fourier_cos_detail().init(relative_error_tolerance, levels[0])
    def integrate(self, f, omega):
        return self.impl_.integrate(f, omega)

# names of other modules; imported last because the modules refer to each other
from ..quadrature.detail.ooura_fourier_integrals_detail import ooura_fourier_cos_detail, ooura_fourier_sin_detail
