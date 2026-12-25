"""ooura_fourier_integrals_detail

Copyright Nick Thompson, 2019

Translated from boost/math/quadrature/detail/ooura_fourier_integrals_detail.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *
from ..._own import _isnan

def ooura_eta(x, alpha):
    expx = _exp(x)
    eta_prime = 2.0 + _div(alpha, expx) + expx/4.0
    eta = 0.0
    if abs(x) > 0.125:
        eta = 2.0 * x - alpha * (_div(1.0, expx) - 1.0) + (expx - 1.0)/4.0
    else:
        eta = 2.0 * x - alpha * _expm1(-x) + _expm1(x)/4.0
    return [eta, eta_prime]
def calculate_ooura_alpha(h):
    x = _sqrt(16.0 + _div(4.0 * _log1p(_div(3.141592653589793, h)), h))
    return _div(1.0, x)
def ooura_sin_node_and_weight(n, h, alpha):
    if n == 0:
        eta_prime_0 = 2.0 + alpha + 0.25
        node = _div(3.141592653589793, eta_prime_0 * h)
        weight = 3.141592653589793 * sin_pi_2(_div(1.0, eta_prime_0 * h))
        eta_dbl_prime = -alpha + 0.25
        phi_prime_0 = (1.0 - _div(eta_dbl_prime, eta_prime_0 * eta_prime_0))/2.0
        weight *= phi_prime_0
        return [node, weight]
    x = float(n) * h
    p = ooura_eta(x, alpha)
    eta = p[0]
    eta_prime = p[1]
    expm1_meta = _expm1(-eta)
    exp_meta = _exp(-eta)
    node2 = _div(float(-n) * 3.141592653589793, expm1_meta)
    phi_prime = _div(-(expm1_meta + x * exp_meta * eta_prime), expm1_meta * expm1_meta)
    s = 3.141592653589793
    arg = 0.0
    if eta > 1.0:
        arg = _div(float(n), _div(1.0, exp_meta) - 1.0)
        s *= sin_pi_2(arg)
        if (n & 1) != 0:
            s *= -1.0
    elif eta < -1.0:
        arg = _div(float(n), 1.0 - exp_meta)
        s *= sin_pi_2(arg)
    else:
        arg = _div(float(-n) * exp_meta, expm1_meta)
        s *= sin_pi_2(arg)
        if (n & 1) != 0:
            s *= -1.0
    weight2 = s * phi_prime
    return [node2, weight2]
def ooura_cos_node_and_weight(n, h, alpha):
    x = h * (float(n) - 0.5)
    p = ooura_eta(x, alpha)
    eta = p[0]
    eta_prime = p[1]
    expm1_meta = _expm1(-eta)
    exp_meta = _exp(-eta)
    node = _div(3.141592653589793 * (0.5 - float(n)), expm1_meta)
    phi_prime = _div(-(expm1_meta + x * exp_meta * eta_prime), expm1_meta * expm1_meta)
    s = 3.141592653589793
    arg = 0.0
    if eta < -1.0:
        arg = _div(-(float(n) - 0.5), expm1_meta)
        s *= cos_pi_2(arg)
    else:
        arg = _div(-(float(n) - 0.5) * exp_meta, expm1_meta)
        s *= sin_pi_2(arg)
        if (n & 1) != 0:
            s *= -1.0
    weight = s * phi_prime
    return [node, weight]
class ooura_fourier_sin_detail():
    def __init__(self):
        self.node_weight_mutex_ = _mutex()
        self.big_nodes_ = []
        self.bweights_ = []
        self.little_nodes_ = []
        self.lweights_ = []
        self.rel_err_goal_ = 0.0
        self.starting_level_ = _Atomic(0)
        self.requested_levels_ = 0
    def init(self, relative_error_goal, levels):
        self.node_weight_mutex_ = _mutex()
        self.big_nodes_ = []
        self.bweights_ = []
        self.little_nodes_ = []
        self.lweights_ = []
        self.starting_level_ = _Atomic(0)
        self.rel_err_goal_ = 0.0
        self.requested_levels_ = 0
        if relative_error_goal < 4.440892098500626e-16:
            raise _domain_error('The relative error goal cannot be smaller than the unit roundoff.')
        self.requested_levels_ = levels
        self.starting_level_.store(0)
        self.rel_err_goal_ = relative_error_goal
        for i in range(levels):
            self.add_level(i)
        return self
    def integrate(self, f, omega):
        if omega == 0.0:
            return [0.0, 0.0]
        if omega < 0.0:
            p = self.integrate(f, -omega)
            return [-p[0], p[1]]
        I1 = _nan
        relative_error_estimate = _nan
        i = self.starting_level_.v & 0xffffffffffffffff
        while True:
            I0 = self.estimate_integral(f, omega, i)
            absolute_error_estimate = abs(I0 - I1)
            scale = max(abs(I0), abs(I1))
            if not _isnan(I1) and absolute_error_estimate <= self.rel_err_goal_ * scale:
                self.starting_level_.store(max(_s64(i) - 1, 0))
                return [_div(I0, omega), _div(absolute_error_estimate, scale)]
            I1 = I0
            if not (i := i + 1) < len(self.big_nodes_): break
        max_additional_levels = 4
        while len(self.big_nodes_) < self.requested_levels_ + max_additional_levels:
            ii = len(self.big_nodes_)
            self.add_level(ii)
            I0_2 = self.estimate_integral(f, omega, ii)
            absolute_error_estimate2 = abs(I0_2 - I1)
            scale2 = max(abs(I0_2), abs(I1))
            if absolute_error_estimate2 <= self.rel_err_goal_ * scale2:
                self.starting_level_.store(max(_s64(ii) - 1, 0))
                return [_div(I0_2, omega), _div(absolute_error_estimate2, scale2)]
            I1 = I0_2
            ii += 1
        self.starting_level_.store(_s64((len(self.big_nodes_) - 2) & 0xffffffffffffffff))
        return [_div(I1, omega), relative_error_estimate]
    def add_level(self, i):
        current_num_levels = len(self.big_nodes_)
        unit_roundoff = 1.1102230246251565e-16
        h = _div(1.0, float(1 << i))
        bnode_row = []
        bweight_row = []
        lnode_row = []
        lweight_row = []
        max_weight = 1.0
        alpha = calculate_ooura_alpha(h)
        n = 0
        w = 0.0
        while True:
            precise_nw = ooura_sin_node_and_weight(n, h, alpha)
            node = precise_nw[0]
            weight = precise_nw[1]
            w = weight
            len(bnode_row) == len(bnode_row)
            bnode_row.append(node)
            bweight_row.append(weight)
            if abs(weight) > max_weight:
                max_weight = abs(weight)
            n += 1
            if not abs(w) > unit_roundoff * max_weight: break
        n = -1
        while True:
            precise_nw2 = ooura_sin_node_and_weight(n, h, alpha)
            node2 = precise_nw2[0]
            if node2 <= 0.0:
                break
            weight2 = precise_nw2[1]
            w = weight2
            if _isnan(node2):
                break
            if len(lnode_row) > 0:
                if lnode_row[len(lnode_row) - 1] == node2:
                    break
            len(lnode_row) == len(lnode_row)
            lnode_row.append(node2)
            lweight_row.append(weight2)
            if abs(weight2) > max_weight:
                max_weight = abs(weight2)
            n -= 1
            if not abs(w) > 2.2250738585072014e-308 * max_weight: break
        lock = None
        if current_num_levels == len(self.big_nodes_):
            self.big_nodes_.append(_cp(bnode_row))
            self.bweights_.append(_cp(bweight_row))
            self.little_nodes_.append(_cp(lnode_row))
            self.lweights_.append(_cp(lweight_row))
    def estimate_integral(self, f, omega, i):
        I0 = 0.0
        b_nodes = self.big_nodes_[i]
        b_weights = self.bweights_[i]
        inv_omega = _div(1.0, omega)
        for j in range(len(b_nodes)):
            I0 += f(b_nodes[j] * inv_omega) * b_weights[j]
        l_nodes = self.little_nodes_[i]
        l_weights = self.lweights_[i]
        for j2 in range(len(l_nodes)):
            I0 += f(l_nodes[j2] * inv_omega) * l_weights[j2]
        return I0
class ooura_fourier_cos_detail():
    def __init__(self):
        self.node_weight_mutex_ = _mutex()
        self.big_nodes_ = []
        self.bweights_ = []
        self.little_nodes_ = []
        self.lweights_ = []
        self.rel_err_goal_ = 0.0
        self.starting_level_ = _Atomic(0)
        self.requested_levels_ = 0
    def init(self, relative_error_goal, levels):
        self.node_weight_mutex_ = _mutex()
        self.big_nodes_ = []
        self.bweights_ = []
        self.little_nodes_ = []
        self.lweights_ = []
        self.starting_level_ = _Atomic(0)
        self.rel_err_goal_ = 0.0
        self.requested_levels_ = 0
        if relative_error_goal < 4.440892098500626e-16:
            raise _domain_error('The relative error goal cannot be smaller than the unit roundoff!')
        self.requested_levels_ = levels
        self.starting_level_.store(0)
        self.rel_err_goal_ = relative_error_goal
        for i in range(levels):
            self.add_level(i)
        return self
    def integrate(self, f, omega):
        if omega == 0.0:
            raise _domain_error('At omega = 0, the integral is not oscillatory. The user must choose an appropriate method for this case.\n')
        if omega < 0.0:
            return self.integrate(f, -omega)
        I1 = _nan
        absolute_error_estimate = _nan
        scale = _nan
        i = self.starting_level_.v & 0xffffffffffffffff
        while True:
            I0 = self.estimate_integral(f, omega, i)
            absolute_error_estimate = abs(I0 - I1)
            scale = max(abs(I0), abs(I1))
            if not _isnan(I1) and absolute_error_estimate <= self.rel_err_goal_ * scale:
                self.starting_level_.store(max(_s64(i) - 1, 0))
                return [_div(I0, omega), _div(absolute_error_estimate, scale)]
            I1 = I0
            if not (i := i + 1) < len(self.big_nodes_): break
        max_additional_levels = 4
        while len(self.big_nodes_) < self.requested_levels_ + max_additional_levels:
            ii = len(self.big_nodes_)
            self.add_level(ii)
            I0_2 = self.estimate_integral(f, omega, ii)
            absolute_error_estimate = abs(I0_2 - I1)
            scale = max(abs(I0_2), abs(I1))
            if absolute_error_estimate <= self.rel_err_goal_ * scale:
                self.starting_level_.store(max(_s64(ii) - 1, 0))
                return [_div(I0_2, omega), _div(absolute_error_estimate, scale)]
            I1 = I0_2
            ii += 1
        self.starting_level_.store(_s64((len(self.big_nodes_) - 2) & 0xffffffffffffffff))
        return [_div(I1, omega), _div(absolute_error_estimate, scale)]
    def add_level(self, i):
        current_num_levels = len(self.big_nodes_)
        unit_roundoff = 1.1102230246251565e-16
        h = _div(1.0, float(1 << i))
        bnode_row = []
        bweight_row = []
        lnode_row = []
        lweight_row = []
        max_weight = 1.0
        alpha = calculate_ooura_alpha(h)
        n = 0
        w = 0.0
        while True:
            precise_nw = ooura_cos_node_and_weight(n, h, alpha)
            node = precise_nw[0]
            weight = precise_nw[1]
            w = weight
            len(bnode_row) == len(bnode_row)
            bnode_row.append(node)
            bweight_row.append(weight)
            if abs(weight) > max_weight:
                max_weight = abs(weight)
            n += 1
            if not abs(w) > unit_roundoff * max_weight: break
        n = -1
        while True:
            precise_nw2 = ooura_cos_node_and_weight(n, h, alpha)
            node2 = precise_nw2[0]
            if node2 < 0.0:
                break
            weight2 = precise_nw2[1]
            w = weight2
            if len(lnode_row) > 0:
                if lnode_row[-1] == node2:
                    break
            len(lnode_row) == len(lnode_row)
            lnode_row.append(node2)
            lweight_row.append(weight2)
            if abs(weight2) > max_weight:
                max_weight = abs(weight2)
            n -= 1
            if not abs(w) > 2.2250738585072014e-308 * max_weight: break
        lock = None
        if current_num_levels == len(self.big_nodes_):
            self.big_nodes_.append(_cp(bnode_row))
            self.bweights_.append(_cp(bweight_row))
            self.little_nodes_.append(_cp(lnode_row))
            self.lweights_.append(_cp(lweight_row))
    def estimate_integral(self, f, omega, i):
        I0 = 0.0
        b_nodes = self.big_nodes_[i]
        b_weights = self.bweights_[i]
        inv_omega = _div(1.0, omega)
        for j in range(len(b_nodes)):
            I0 += f(b_nodes[j] * inv_omega) * b_weights[j]
        l_nodes = self.little_nodes_[i]
        l_weights = self.lweights_[i]
        for j2 in range(len(l_nodes)):
            I0 += f(l_nodes[j2] * inv_omega) * l_weights[j2]
        return I0

# names of other modules; imported last because the modules refer to each other
from ...special_functions.cos_pi import cos_pi_2
from ...special_functions.sin_pi import sin_pi_2
