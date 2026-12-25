"""exp_sinh

Copyright Nick Thompson, 2017

Translated from boost/math/quadrature/exp_sinh.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isfinite, _isnan

function_43 = 'boost::math::quadrature::exp_sinh<%1%>::integrate'
class exp_sinh():
    _shared = ('m_imp',)
    def __init__(self, max_refinements):
        max_refinements = [max_refinements]
        self.m_imp = exp_sinh_detail().init(max_refinements[0])
    def integrate(self, f, a, b, tolerance, error, L1, levels):
        if _isnan(a) or _isnan(b):
            return _raise_domain_error(function_43, "NaN supplied as one limit of integration - sorry I don't know what to do", a)
        if _isfinite(a) and b >= 1.7976931348623157e+308:
            if a == 0.0:
                return self.m_imp.integrate(f, error, L1, function_43, tolerance, levels)
            u = (lambda t: f(t + a))
            return self.m_imp.integrate(u, error, L1, function_43, tolerance, levels)
        if _isfinite(b) and a <= -1.7976931348623157e+308:
            u2 = (lambda t: f(b - t))
            return self.m_imp.integrate(u2, error, L1, function_43, tolerance, levels)
        if a <= -1.7976931348623157e+308 and b >= 1.7976931348623157e+308:
            return _raise_domain_error(function_43, 'Use sinh_sinh quadrature for integration over the whole real line; exp_sinh is for half infinite integrals.', a)
        return _raise_domain_error(function_43, 'Use tanh_sinh quadrature for integration over finite domains; exp_sinh is for half infinite integrals.', a)
    def integrate_2(self, f, tolerance, error, L1, levels):
        if abs(tolerance) > 1.0:
            return _raise_domain_error(function_43, 'The tolerance provided (%1%) is unusually large; did you confuse it with a domain bound?', tolerance)
        return self.m_imp.integrate(f, error, L1, function_43, tolerance, levels)

# names of other modules; imported last because the modules refer to each other
from ..quadrature.detail.exp_sinh_detail import exp_sinh_detail
