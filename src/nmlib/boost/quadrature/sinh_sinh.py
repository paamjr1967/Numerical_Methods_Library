"""sinh_sinh

Copyright Nick Thompson, 2017
Copyright Matt Borland, 2024

Translated from boost/math/quadrature/sinh_sinh.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

class sinh_sinh():
    _shared = ('m_imp',)
    def __init__(self, max_refinements):
        max_refinements = [max_refinements]
        self.m_imp = sinh_sinh_detail().init(max_refinements[0])
    def integrate(self, f, tol, error, L1, levels):
        return self.m_imp.integrate(f, tol, error, L1, levels)

# names of other modules; imported last because the modules refer to each other
from ..quadrature.detail.sinh_sinh_detail import sinh_sinh_detail
