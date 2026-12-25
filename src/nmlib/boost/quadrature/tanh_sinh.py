"""tanh_sinh

Copyright Nick Thompson, 2017

Translated from boost/math/quadrature/tanh_sinh.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isfinite, _isnan

function_47 = 'tanh_sinh<%1%>::integrate'
class tanh_sinh():
    _shared = ('m_imp',)
    def __init__(self, max_refinements, min_complement):
        max_refinements = [max_refinements]
        self.m_imp = tanh_sinh_detail().init(max_refinements[0], min_complement)
    def integrate(self, f, a, b, tolerance, error, L1, levels):
        if not _isnan(a) and not _isnan(b):
            if a <= -1.7976931348623157e+308 and b >= 1.7976931348623157e+308:
                def f1(t, tc):
                    t_sq = t * t
                    inv = 0.0
                    if t > 0.5:
                        inv = _div(1.0, (2.0 - tc) * tc)
                    elif t < -0.5:
                        inv = _div(1.0, (2.0 + tc) * -tc)
                    else:
                        inv = _div(1.0, 1.0 - t_sq)
                    return f(t * inv) * (1.0 + t_sq) * inv * inv
                u = f1
                limit = _sqrt(2.2250738585072014e-308) * 4.0
                return self.m_imp.integrate(u, error, L1, function_47, limit, limit, tolerance, levels)
            if _isfinite(a) and b >= 1.7976931348623157e+308:
                def f2(t, tc):
                    z = 0.0
                    arg = 0.0
                    if t > -0.5:
                        z = _div(1.0, t + 1.0)
                    else:
                        z = _div(-1.0, tc)
                    if t < 0.5:
                        arg = 2.0 * z + a - 1.0
                    else:
                        arg = a + _div(tc, 2.0 - tc)
                    return f(arg) * z * z
                u2 = f2
                left_limit = _sqrt(2.2250738585072014e-308) * 4.0
                Q = 2.0 * self.m_imp.integrate(u2, error, L1, function_47, left_limit, 2.2250738585072014e-308, tolerance, levels)
                if L1 is not None:
                    L1[0][L1[1]] *= 2.0
                if error is not None:
                    error[0][error[1]] *= 2.0
                return Q
            if _isfinite(b) and a <= -1.7976931348623157e+308:
                def f3(t, tc):
                    z = 0.0
                    if t > -0.5:
                        z = _div(1.0, t + 1.0)
                    else:
                        z = _div(-1.0, tc)
                    arg = 0.0
                    if t < 0.5:
                        arg = 2.0 * z - 1.0
                    else:
                        arg = _div(tc, 2.0 - tc)
                    return f(b - arg) * z * z
                v = f3
                left_limit2 = _sqrt(2.2250738585072014e-308) * 4.0
                Q2 = 2.0 * self.m_imp.integrate(v, error, L1, function_47, left_limit2, 2.2250738585072014e-308, tolerance, levels)
                if L1 is not None:
                    L1[0][L1[1]] *= 2.0
                if error is not None:
                    error[0][error[1]] *= 2.0
                return Q2
            if _isfinite(a) and _isfinite(b):
                if a == b:
                    return 0.0
                if b < a:
                    return -self.integrate(f, b, a, tolerance, error, L1, levels)
                avg = (a + b) * 0.5
                diff = (b - a) * 0.5
                avg_over_diff_m1 = _div(a, diff)
                avg_over_diff_p1 = _div(b, diff)
                have_small_left = abs(a) < 0.5
                have_small_right = abs(b) < 0.5
                left_min_complement = float_next_2(avg_over_diff_m1) - avg_over_diff_m1
                min_complement_limit = max(2.2250738585072014e-308, float_next_2(_div(2.2250738585072014e-308, diff)))
                if left_min_complement < min_complement_limit:
                    left_min_complement = min_complement_limit
                right_min_complement = avg_over_diff_p1 - float_prior_2(avg_over_diff_p1)
                if right_min_complement < min_complement_limit:
                    right_min_complement = min_complement_limit
                def f4(z, zc):
                    position = 0.0
                    if z < -0.5:
                        if have_small_left:
                            return f(diff * (avg_over_diff_m1 - zc))
                        position = a - diff * zc
                    elif z > 0.5:
                        if have_small_right:
                            return f(diff * (avg_over_diff_p1 - zc))
                        position = b - diff * zc
                    else:
                        position = avg + diff * z
                    return f(position)
                u3 = f4
                Q3 = diff * self.m_imp.integrate(u3, error, L1, function_47, left_min_complement, right_min_complement, tolerance, levels)
                if L1 is not None:
                    L1[0][L1[1]] *= diff
                if error is not None:
                    error[0][error[1]] *= diff
                return Q3
        return _raise_domain_error(function_47, 'The domain of integration is not sensible; please check the bounds.', a)

# names of other modules; imported last because the modules refer to each other
from ..quadrature.detail.tanh_sinh_detail import tanh_sinh_detail
from ..special_functions.next import float_next_2, float_prior_2
