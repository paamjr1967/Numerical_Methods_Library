"""daubechies_scaling

Copyright Nick Thompson, John Maddock 2020

Translated from boost/math/special_functions/daubechies_scaling.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def daubechies_scaling_dyadic_grid(j_max):
    c = daubechies_scaling_filter()
    scale = _sqrt(2.0) * 1.0
    _t1 = c
    for _t2 in range(len(_t1)):
        x = (_t1, _t2)
        x[0][x[1]] *= scale
    phik = daubechies_scaling_integer_grid()
    v = [_nan]*((4 + 3 * ((1 << j_max) - 1)) & 0xffffffffffffffff)
    v[0] = 0.0
    v[len(v) - 1] = 0.0
    for i in range(4):
        v[(i & 0xffffffffffffffff) * ((1 << j_max) & 0xffffffffffffffff)] = phik[i]
    for j in range(1, j_max + 1):
        k_max = _s64(len(v)//((1 << j_max - j) & 0xffffffffffffffff))
        k = 1
        while k < k_max:
            delivery_idx = _s64((k & 0xffffffffffffffff) * ((1 << j_max - j) & 0xffffffffffffffff))
            term = 0.0
            for l in range(4):
                idx = k * (1 << j_max - j + 1) - l * (1 << j_max)
                if idx < 0:
                    break
                if idx < _s64(len(v)):
                    term += c[l] * v[idx]
            v[delivery_idx] = term
            k += 2
    return v
def daubechies_scaling_dyadic_grid_2(j_max):
    c = daubechies_scaling_filter()
    scale = _sqrt(2.0) * 2.0
    _t1 = c
    for _t2 in range(len(_t1)):
        x = (_t1, _t2)
        x[0][x[1]] *= scale
    phik = daubechies_scaling_integer_grid_2()
    v = [_nan]*((4 + 3 * ((1 << j_max) - 1)) & 0xffffffffffffffff)
    v[0] = 0.0
    v[len(v) - 1] = 0.0
    for i in range(4):
        v[(i & 0xffffffffffffffff) * ((1 << j_max) & 0xffffffffffffffff)] = phik[i]
    for j in range(1, j_max + 1):
        k_max = _s64(len(v)//((1 << j_max - j) & 0xffffffffffffffff))
        k = 1
        while k < k_max:
            delivery_idx = _s64((k & 0xffffffffffffffff) * ((1 << j_max - j) & 0xffffffffffffffff))
            term = 0.0
            for l in range(4):
                idx = k * (1 << j_max - j + 1) - l * (1 << j_max)
                if idx < 0:
                    break
                if idx < _s64(len(v)):
                    term += c[l] * v[idx]
            v[delivery_idx] = term
            k += 2
    return v
def daubechies_scaling_dyadic_grid_3(j_max):
    c = daubechies_scaling_filter_2()
    scale = _sqrt(2.0) * 1.0
    _t1 = c
    for _t2 in range(len(_t1)):
        x = (_t1, _t2)
        x[0][x[1]] *= scale
    phik = daubechies_scaling_integer_grid_3()
    v = [_nan]*((6 + 5 * ((1 << j_max) - 1)) & 0xffffffffffffffff)
    v[0] = 0.0
    v[len(v) - 1] = 0.0
    for i in range(6):
        v[(i & 0xffffffffffffffff) * ((1 << j_max) & 0xffffffffffffffff)] = phik[i]
    for j in range(1, j_max + 1):
        k_max = _s64(len(v)//((1 << j_max - j) & 0xffffffffffffffff))
        k = 1
        while k < k_max:
            delivery_idx = _s64((k & 0xffffffffffffffff) * ((1 << j_max - j) & 0xffffffffffffffff))
            term = 0.0
            for l in range(6):
                idx = k * (1 << j_max - j + 1) - l * (1 << j_max)
                if idx < 0:
                    break
                if idx < _s64(len(v)):
                    term += c[l] * v[idx]
            v[delivery_idx] = term
            k += 2
    return v
def daubechies_scaling_dyadic_grid_4(j_max):
    c = daubechies_scaling_filter_2()
    scale = _sqrt(2.0) * 2.0
    _t1 = c
    for _t2 in range(len(_t1)):
        x = (_t1, _t2)
        x[0][x[1]] *= scale
    phik = daubechies_scaling_integer_grid_4()
    v = [_nan]*((6 + 5 * ((1 << j_max) - 1)) & 0xffffffffffffffff)
    v[0] = 0.0
    v[len(v) - 1] = 0.0
    for i in range(6):
        v[(i & 0xffffffffffffffff) * ((1 << j_max) & 0xffffffffffffffff)] = phik[i]
    for j in range(1, j_max + 1):
        k_max = _s64(len(v)//((1 << j_max - j) & 0xffffffffffffffff))
        k = 1
        while k < k_max:
            delivery_idx = _s64((k & 0xffffffffffffffff) * ((1 << j_max - j) & 0xffffffffffffffff))
            term = 0.0
            for l in range(6):
                idx = k * (1 << j_max - j + 1) - l * (1 << j_max)
                if idx < 0:
                    break
                if idx < _s64(len(v)):
                    term += c[l] * v[idx]
            v[delivery_idx] = term
            k += 2
    return v
def daubechies_scaling_dyadic_grid_5(j_max):
    c = daubechies_scaling_filter_3()
    scale = _sqrt(2.0) * 1.0
    _t1 = c
    for _t2 in range(len(_t1)):
        x = (_t1, _t2)
        x[0][x[1]] *= scale
    phik = daubechies_scaling_integer_grid_5()
    v = [_nan]*((8 + 7 * ((1 << j_max) - 1)) & 0xffffffffffffffff)
    v[0] = 0.0
    v[len(v) - 1] = 0.0
    for i in range(8):
        v[(i & 0xffffffffffffffff) * ((1 << j_max) & 0xffffffffffffffff)] = phik[i]
    for j in range(1, j_max + 1):
        k_max = _s64(len(v)//((1 << j_max - j) & 0xffffffffffffffff))
        k = 1
        while k < k_max:
            delivery_idx = _s64((k & 0xffffffffffffffff) * ((1 << j_max - j) & 0xffffffffffffffff))
            term = 0.0
            for l in range(8):
                idx = k * (1 << j_max - j + 1) - l * (1 << j_max)
                if idx < 0:
                    break
                if idx < _s64(len(v)):
                    term += c[l] * v[idx]
            v[delivery_idx] = term
            k += 2
    return v
def daubechies_scaling_dyadic_grid_6(j_max):
    c = daubechies_scaling_filter_3()
    scale = _sqrt(2.0) * 2.0
    _t1 = c
    for _t2 in range(len(_t1)):
        x = (_t1, _t2)
        x[0][x[1]] *= scale
    phik = daubechies_scaling_integer_grid_6()
    v = [_nan]*((8 + 7 * ((1 << j_max) - 1)) & 0xffffffffffffffff)
    v[0] = 0.0
    v[len(v) - 1] = 0.0
    for i in range(8):
        v[(i & 0xffffffffffffffff) * ((1 << j_max) & 0xffffffffffffffff)] = phik[i]
    for j in range(1, j_max + 1):
        k_max = _s64(len(v)//((1 << j_max - j) & 0xffffffffffffffff))
        k = 1
        while k < k_max:
            delivery_idx = _s64((k & 0xffffffffffffffff) * ((1 << j_max - j) & 0xffffffffffffffff))
            term = 0.0
            for l in range(8):
                idx = k * (1 << j_max - j + 1) - l * (1 << j_max)
                if idx < 0:
                    break
                if idx < _s64(len(v)):
                    term += c[l] * v[idx]
            v[delivery_idx] = term
            k += 2
    return v
def daubechies_scaling_dyadic_grid_7(j_max):
    c = daubechies_scaling_filter_4()
    scale = _sqrt(2.0) * 1.0
    _t1 = c
    for _t2 in range(len(_t1)):
        x = (_t1, _t2)
        x[0][x[1]] *= scale
    phik = daubechies_scaling_integer_grid_7()
    v = [_nan]*((10 + 9 * ((1 << j_max) - 1)) & 0xffffffffffffffff)
    v[0] = 0.0
    v[len(v) - 1] = 0.0
    for i in range(10):
        v[(i & 0xffffffffffffffff) * ((1 << j_max) & 0xffffffffffffffff)] = phik[i]
    for j in range(1, j_max + 1):
        k_max = _s64(len(v)//((1 << j_max - j) & 0xffffffffffffffff))
        k = 1
        while k < k_max:
            delivery_idx = _s64((k & 0xffffffffffffffff) * ((1 << j_max - j) & 0xffffffffffffffff))
            term = 0.0
            for l in range(10):
                idx = k * (1 << j_max - j + 1) - l * (1 << j_max)
                if idx < 0:
                    break
                if idx < _s64(len(v)):
                    term += c[l] * v[idx]
            v[delivery_idx] = term
            k += 2
    return v
def daubechies_scaling_dyadic_grid_8(j_max):
    c = daubechies_scaling_filter_4()
    scale = _sqrt(2.0) * 2.0
    _t1 = c
    for _t2 in range(len(_t1)):
        x = (_t1, _t2)
        x[0][x[1]] *= scale
    phik = daubechies_scaling_integer_grid_8()
    v = [_nan]*((10 + 9 * ((1 << j_max) - 1)) & 0xffffffffffffffff)
    v[0] = 0.0
    v[len(v) - 1] = 0.0
    for i in range(10):
        v[(i & 0xffffffffffffffff) * ((1 << j_max) & 0xffffffffffffffff)] = phik[i]
    for j in range(1, j_max + 1):
        k_max = _s64(len(v)//((1 << j_max - j) & 0xffffffffffffffff))
        k = 1
        while k < k_max:
            delivery_idx = _s64((k & 0xffffffffffffffff) * ((1 << j_max - j) & 0xffffffffffffffff))
            term = 0.0
            for l in range(10):
                idx = k * (1 << j_max - j + 1) - l * (1 << j_max)
                if idx < 0:
                    break
                if idx < _s64(len(v)):
                    term += c[l] * v[idx]
            v[delivery_idx] = term
            k += 2
    return v
def daubechies_scaling_dyadic_grid_9(j_max):
    c = daubechies_scaling_filter_5()
    scale = _sqrt(2.0) * 1.0
    _t1 = c
    for _t2 in range(len(_t1)):
        x = (_t1, _t2)
        x[0][x[1]] *= scale
    phik = daubechies_scaling_integer_grid_9()
    v = [_nan]*((12 + 11 * ((1 << j_max) - 1)) & 0xffffffffffffffff)
    v[0] = 0.0
    v[len(v) - 1] = 0.0
    for i in range(12):
        v[(i & 0xffffffffffffffff) * ((1 << j_max) & 0xffffffffffffffff)] = phik[i]
    for j in range(1, j_max + 1):
        k_max = _s64(len(v)//((1 << j_max - j) & 0xffffffffffffffff))
        k = 1
        while k < k_max:
            delivery_idx = _s64((k & 0xffffffffffffffff) * ((1 << j_max - j) & 0xffffffffffffffff))
            term = 0.0
            for l in range(12):
                idx = k * (1 << j_max - j + 1) - l * (1 << j_max)
                if idx < 0:
                    break
                if idx < _s64(len(v)):
                    term += c[l] * v[idx]
            v[delivery_idx] = term
            k += 2
    return v
def daubechies_scaling_dyadic_grid_10(j_max):
    c = daubechies_scaling_filter_5()
    scale = _sqrt(2.0) * 2.0
    _t1 = c
    for _t2 in range(len(_t1)):
        x = (_t1, _t2)
        x[0][x[1]] *= scale
    phik = daubechies_scaling_integer_grid_10()
    v = [_nan]*((12 + 11 * ((1 << j_max) - 1)) & 0xffffffffffffffff)
    v[0] = 0.0
    v[len(v) - 1] = 0.0
    for i in range(12):
        v[(i & 0xffffffffffffffff) * ((1 << j_max) & 0xffffffffffffffff)] = phik[i]
    for j in range(1, j_max + 1):
        k_max = _s64(len(v)//((1 << j_max - j) & 0xffffffffffffffff))
        k = 1
        while k < k_max:
            delivery_idx = _s64((k & 0xffffffffffffffff) * ((1 << j_max - j) & 0xffffffffffffffff))
            term = 0.0
            for l in range(12):
                idx = k * (1 << j_max - j + 1) - l * (1 << j_max)
                if idx < 0:
                    break
                if idx < _s64(len(v)):
                    term += c[l] * v[idx]
            v[delivery_idx] = term
            k += 2
    return v
def daubechies_scaling_dyadic_grid_11(j_max):
    c = daubechies_scaling_filter_5()
    scale = _sqrt(2.0) * 4.0
    _t1 = c
    for _t2 in range(len(_t1)):
        x = (_t1, _t2)
        x[0][x[1]] *= scale
    phik = daubechies_scaling_integer_grid_11()
    v = [_nan]*((12 + 11 * ((1 << j_max) - 1)) & 0xffffffffffffffff)
    v[0] = 0.0
    v[len(v) - 1] = 0.0
    for i in range(12):
        v[(i & 0xffffffffffffffff) * ((1 << j_max) & 0xffffffffffffffff)] = phik[i]
    for j in range(1, j_max + 1):
        k_max = _s64(len(v)//((1 << j_max - j) & 0xffffffffffffffff))
        k = 1
        while k < k_max:
            delivery_idx = _s64((k & 0xffffffffffffffff) * ((1 << j_max - j) & 0xffffffffffffffff))
            term = 0.0
            for l in range(12):
                idx = k * (1 << j_max - j + 1) - l * (1 << j_max)
                if idx < 0:
                    break
                if idx < _s64(len(v)):
                    term += c[l] * v[idx]
            v[delivery_idx] = term
            k += 2
    return v
def daubechies_scaling_dyadic_grid_12(j_max):
    c = daubechies_scaling_filter_6()
    scale = _sqrt(2.0) * 1.0
    _t1 = c
    for _t2 in range(len(_t1)):
        x = (_t1, _t2)
        x[0][x[1]] *= scale
    phik = daubechies_scaling_integer_grid_12()
    v = [_nan]*((16 + 15 * ((1 << j_max) - 1)) & 0xffffffffffffffff)
    v[0] = 0.0
    v[len(v) - 1] = 0.0
    for i in range(16):
        v[(i & 0xffffffffffffffff) * ((1 << j_max) & 0xffffffffffffffff)] = phik[i]
    for j in range(1, j_max + 1):
        k_max = _s64(len(v)//((1 << j_max - j) & 0xffffffffffffffff))
        k = 1
        while k < k_max:
            delivery_idx = _s64((k & 0xffffffffffffffff) * ((1 << j_max - j) & 0xffffffffffffffff))
            term = 0.0
            for l in range(16):
                idx = k * (1 << j_max - j + 1) - l * (1 << j_max)
                if idx < 0:
                    break
                if idx < _s64(len(v)):
                    term += c[l] * v[idx]
            v[delivery_idx] = term
            k += 2
    return v
def daubechies_scaling_dyadic_grid_13(j_max):
    c = daubechies_scaling_filter_6()
    scale = _sqrt(2.0) * 2.0
    _t1 = c
    for _t2 in range(len(_t1)):
        x = (_t1, _t2)
        x[0][x[1]] *= scale
    phik = daubechies_scaling_integer_grid_13()
    v = [_nan]*((16 + 15 * ((1 << j_max) - 1)) & 0xffffffffffffffff)
    v[0] = 0.0
    v[len(v) - 1] = 0.0
    for i in range(16):
        v[(i & 0xffffffffffffffff) * ((1 << j_max) & 0xffffffffffffffff)] = phik[i]
    for j in range(1, j_max + 1):
        k_max = _s64(len(v)//((1 << j_max - j) & 0xffffffffffffffff))
        k = 1
        while k < k_max:
            delivery_idx = _s64((k & 0xffffffffffffffff) * ((1 << j_max - j) & 0xffffffffffffffff))
            term = 0.0
            for l in range(16):
                idx = k * (1 << j_max - j + 1) - l * (1 << j_max)
                if idx < 0:
                    break
                if idx < _s64(len(v)):
                    term += c[l] * v[idx]
            v[delivery_idx] = term
            k += 2
    return v
def daubechies_scaling_dyadic_grid_14(j_max):
    c = daubechies_scaling_filter_6()
    scale = _sqrt(2.0) * 4.0
    _t1 = c
    for _t2 in range(len(_t1)):
        x = (_t1, _t2)
        x[0][x[1]] *= scale
    phik = daubechies_scaling_integer_grid_14()
    v = [_nan]*((16 + 15 * ((1 << j_max) - 1)) & 0xffffffffffffffff)
    v[0] = 0.0
    v[len(v) - 1] = 0.0
    for i in range(16):
        v[(i & 0xffffffffffffffff) * ((1 << j_max) & 0xffffffffffffffff)] = phik[i]
    for j in range(1, j_max + 1):
        k_max = _s64(len(v)//((1 << j_max - j) & 0xffffffffffffffff))
        k = 1
        while k < k_max:
            delivery_idx = _s64((k & 0xffffffffffffffff) * ((1 << j_max - j) & 0xffffffffffffffff))
            term = 0.0
            for l in range(16):
                idx = k * (1 << j_max - j + 1) - l * (1 << j_max)
                if idx < 0:
                    break
                if idx < _s64(len(v)):
                    term += c[l] * v[idx]
            v[delivery_idx] = term
            k += 2
    return v
def daubechies_scaling_dyadic_grid_15(j_max):
    c = daubechies_scaling_filter_7()
    scale = _sqrt(2.0) * 1.0
    _t1 = c
    for _t2 in range(len(_t1)):
        x = (_t1, _t2)
        x[0][x[1]] *= scale
    phik = daubechies_scaling_integer_grid_15()
    v = [_nan]*((20 + 19 * ((1 << j_max) - 1)) & 0xffffffffffffffff)
    v[0] = 0.0
    v[len(v) - 1] = 0.0
    for i in range(20):
        v[(i & 0xffffffffffffffff) * ((1 << j_max) & 0xffffffffffffffff)] = phik[i]
    for j in range(1, j_max + 1):
        k_max = _s64(len(v)//((1 << j_max - j) & 0xffffffffffffffff))
        k = 1
        while k < k_max:
            delivery_idx = _s64((k & 0xffffffffffffffff) * ((1 << j_max - j) & 0xffffffffffffffff))
            term = 0.0
            for l in range(20):
                idx = k * (1 << j_max - j + 1) - l * (1 << j_max)
                if idx < 0:
                    break
                if idx < _s64(len(v)):
                    term += c[l] * v[idx]
            v[delivery_idx] = term
            k += 2
    return v
def daubechies_scaling_dyadic_grid_16(j_max):
    c = daubechies_scaling_filter_7()
    scale = _sqrt(2.0) * 2.0
    _t1 = c
    for _t2 in range(len(_t1)):
        x = (_t1, _t2)
        x[0][x[1]] *= scale
    phik = daubechies_scaling_integer_grid_16()
    v = [_nan]*((20 + 19 * ((1 << j_max) - 1)) & 0xffffffffffffffff)
    v[0] = 0.0
    v[len(v) - 1] = 0.0
    for i in range(20):
        v[(i & 0xffffffffffffffff) * ((1 << j_max) & 0xffffffffffffffff)] = phik[i]
    for j in range(1, j_max + 1):
        k_max = _s64(len(v)//((1 << j_max - j) & 0xffffffffffffffff))
        k = 1
        while k < k_max:
            delivery_idx = _s64((k & 0xffffffffffffffff) * ((1 << j_max - j) & 0xffffffffffffffff))
            term = 0.0
            for l in range(20):
                idx = k * (1 << j_max - j + 1) - l * (1 << j_max)
                if idx < 0:
                    break
                if idx < _s64(len(v)):
                    term += c[l] * v[idx]
            v[delivery_idx] = term
            k += 2
    return v
def daubechies_scaling_dyadic_grid_17(j_max):
    c = daubechies_scaling_filter_7()
    scale = _sqrt(2.0) * 4.0
    _t1 = c
    for _t2 in range(len(_t1)):
        x = (_t1, _t2)
        x[0][x[1]] *= scale
    phik = daubechies_scaling_integer_grid_17()
    v = [_nan]*((20 + 19 * ((1 << j_max) - 1)) & 0xffffffffffffffff)
    v[0] = 0.0
    v[len(v) - 1] = 0.0
    for i in range(20):
        v[(i & 0xffffffffffffffff) * ((1 << j_max) & 0xffffffffffffffff)] = phik[i]
    for j in range(1, j_max + 1):
        k_max = _s64(len(v)//((1 << j_max - j) & 0xffffffffffffffff))
        k = 1
        while k < k_max:
            delivery_idx = _s64((k & 0xffffffffffffffff) * ((1 << j_max - j) & 0xffffffffffffffff))
            term = 0.0
            for l in range(20):
                idx = k * (1 << j_max - j + 1) - l * (1 << j_max)
                if idx < 0:
                    break
                if idx < _s64(len(v)):
                    term += c[l] * v[idx]
            v[delivery_idx] = term
            k += 2
    return v
def daubechies_scaling_dyadic_grid_18(j_max):
    c = daubechies_scaling_filter_7()
    scale = _sqrt(2.0) * 8.0
    _t1 = c
    for _t2 in range(len(_t1)):
        x = (_t1, _t2)
        x[0][x[1]] *= scale
    phik = daubechies_scaling_integer_grid_18()
    v = [_nan]*((20 + 19 * ((1 << j_max) - 1)) & 0xffffffffffffffff)
    v[0] = 0.0
    v[len(v) - 1] = 0.0
    for i in range(20):
        v[(i & 0xffffffffffffffff) * ((1 << j_max) & 0xffffffffffffffff)] = phik[i]
    for j in range(1, j_max + 1):
        k_max = _s64(len(v)//((1 << j_max - j) & 0xffffffffffffffff))
        k = 1
        while k < k_max:
            delivery_idx = _s64((k & 0xffffffffffffffff) * ((1 << j_max - j) & 0xffffffffffffffff))
            term = 0.0
            for l in range(20):
                idx = k * (1 << j_max - j + 1) - l * (1 << j_max)
                if idx < 0:
                    break
                if idx < _s64(len(v)):
                    term += c[l] * v[idx]
            v[delivery_idx] = term
            k += 2
    return v
class matched_holder_aos():
    def __init__(self):
        self.x0_ = 0.0
        self.inv_h_ = 0.0
        self.data_ = []
    def init(self, data, grid_refinements, x0):
        self.x0_ = x0
        self.data_ = data
        self.inv_h_ = 0.0
        self.inv_h_ = float((1 << grid_refinements) & 0xffffffffffffffff)
        h = _div(1.0, self.inv_h_)
        for datum in self.data_:
            datum[1] *= h
        return self
    def __call__(self, x):
        s = (x - self.x0_) * self.inv_h_
        ii = _floor(s)
        i = _u64(ii)
        t = s - ii
        y0 = self.data_[i][0]
        y1 = self.data_[i + 1][0]
        dphi = self.data_[i + 1][1]
        diff = y1 - y0
        return y0 + (2.0 * dphi - diff) * t + 2.0 * _sqrt(t) * (diff - dphi)
class linear_interpolation_aos():
    def __init__(self):
        self.x0_ = 0.0
        self.s_ = 0.0
        self.data_ = []
    def init(self, data, grid_refinements, x0):
        self.x0_ = x0
        self.data_ = data
        self.s_ = 0.0
        self.s_ = float((1 << grid_refinements) & 0xffffffffffffffff)
        return self
    def __call__(self, x):
        y = (x - self.x0_) * self.s_
        k = _floor(y)
        kk = _i64(k)
        t = y - k
        return (1.0 - t) * self.data_[kk][0] + t * self.data_[kk + 1][0] if t != 0.0 else self.data_[kk][0]
def daubechies_eval_type_vector_cast(v):
    result = [0.0]*len(v)
    for i in range(len(v)):
        result[i] = v[i]
    return result
class daubechies_scaling():
    _shared = ('m_interpolator',)
    def __init__(self, grid_refinements):
        grid_refinements = [grid_refinements]
        self.m_interpolator = None
        if grid_refinements[0] < 0:
            r = [-1, -1, 21, 21, 21, 21, 21, 21, 21, 21, 20, 20, 19, 19, 18, 18, 18, 18, 18, 18]
            grid_refinements[0] = 21
        def f1():
            v = daubechies_scaling_dyadic_grid(grid_refinements[0])
            return daubechies_eval_type_vector_cast(v)
        t0 = _async(1, f1)
        def f2():
            v = daubechies_scaling_dyadic_grid_2(grid_refinements[0])
            return daubechies_eval_type_vector_cast(v)
        t1 = _async(1, f2)
        d2ydx2 = []
        d3ydx3 = []
        y = t0.get()
        dydx = t1.get()
        data = [[0.0]*2 for _ in range(len(y))]
        for i in range(len(y)):
            data[i][0] = y[i]
            data[i][1] = dydx[i]
        self.m_interpolator = matched_holder_aos().init(data, grid_refinements[0], 0.0)
    def __call__(self, x):
        if x <= 0.0 or x >= 3.0:
            return 0.0
        return self.m_interpolator(x)
    def support(self):
        return [0.0, 3.0]
class daubechies_scaling_2():
    _shared = ('m_interpolator',)
    def __init__(self, grid_refinements):
        grid_refinements = [grid_refinements]
        self.m_interpolator = None
        if grid_refinements[0] < 0:
            r = [-1, -1, 21, 21, 21, 21, 21, 21, 21, 21, 20, 20, 19, 19, 18, 18, 18, 18, 18, 18]
            grid_refinements[0] = 21
        def f1():
            v = daubechies_scaling_dyadic_grid_3(grid_refinements[0])
            return daubechies_eval_type_vector_cast(v)
        t0 = _async(1, f1)
        def f2():
            v = daubechies_scaling_dyadic_grid_4(grid_refinements[0])
            return daubechies_eval_type_vector_cast(v)
        t1 = _async(1, f2)
        d2ydx2 = []
        d3ydx3 = []
        y = t0.get()
        dydx = t1.get()
        data = [[0.0]*2 for _ in range(len(y))]
        for i in range(len(y)):
            data[i][0] = y[i]
            data[i][1] = dydx[i]
        self.m_interpolator = linear_interpolation_aos().init(data, grid_refinements[0], 0.0)
    def __call__(self, x):
        if x <= 0.0 or x >= 5.0:
            return 0.0
        return self.m_interpolator(x)
    def support(self):
        return [0.0, 5.0]
class daubechies_scaling_3():
    _shared = ('m_interpolator',)
    def __init__(self, grid_refinements):
        self.m_interpolator = None
        if grid_refinements < 0:
            r = [-1, -1, 21, 21, 21, 21, 21, 21, 21, 21, 20, 20, 19, 19, 18, 18, 18, 18, 18, 18]
            grid_refinements = 21
        def f1():
            v = daubechies_scaling_dyadic_grid_5(grid_refinements)
            return daubechies_eval_type_vector_cast(v)
        t0 = _async(1, f1)
        def f2():
            v = daubechies_scaling_dyadic_grid_6(grid_refinements)
            return daubechies_eval_type_vector_cast(v)
        t1 = _async(1, f2)
        d2ydx2 = []
        d3ydx3 = []
        y = t0.get()
        dydx = t1.get()
        data = [[0.0]*2 for _ in range(len(y))]
        for i in range(len(y)):
            data[i][0] = y[i]
            data[i][1] = dydx[i]
        self.m_interpolator = cardinal_cubic_hermite_detail_aos().init(data, 0.0, _div(1.0, float(1 << grid_refinements)))
    def __call__(self, x):
        if x <= 0.0 or x >= 7.0:
            return 0.0
        return self.m_interpolator(x)
    def support(self):
        return [0.0, 7.0]
class daubechies_scaling_4():
    _shared = ('m_interpolator',)
    def __init__(self, grid_refinements):
        self.m_interpolator = None
        if grid_refinements < 0:
            r = [-1, -1, 21, 21, 21, 21, 21, 21, 21, 21, 20, 20, 19, 19, 18, 18, 18, 18, 18, 18]
            grid_refinements = 21
        def f1():
            v = daubechies_scaling_dyadic_grid_7(grid_refinements)
            return daubechies_eval_type_vector_cast(v)
        t0 = _async(1, f1)
        def f2():
            v = daubechies_scaling_dyadic_grid_8(grid_refinements)
            return daubechies_eval_type_vector_cast(v)
        t1 = _async(1, f2)
        d2ydx2 = []
        d3ydx3 = []
        y = t0.get()
        dydx = t1.get()
        data = [[0.0]*2 for _ in range(len(y))]
        for i in range(len(y)):
            data[i][0] = y[i]
            data[i][1] = dydx[i]
        self.m_interpolator = cardinal_cubic_hermite_detail_aos().init(data, 0.0, _div(1.0, float(1 << grid_refinements)))
    def __call__(self, x):
        if x <= 0.0 or x >= 9.0:
            return 0.0
        return self.m_interpolator(x)
    def support(self):
        return [0.0, 9.0]
class daubechies_scaling_5():
    _shared = ('m_interpolator',)
    def __init__(self, grid_refinements):
        self.m_interpolator = None
        if grid_refinements < 0:
            r = [-1, -1, 21, 21, 21, 21, 21, 21, 21, 21, 20, 20, 19, 19, 18, 18, 18, 18, 18, 18]
            grid_refinements = 21
        def f1():
            v = daubechies_scaling_dyadic_grid_9(grid_refinements)
            return daubechies_eval_type_vector_cast(v)
        t0 = _async(1, f1)
        def f2():
            v = daubechies_scaling_dyadic_grid_10(grid_refinements)
            return daubechies_eval_type_vector_cast(v)
        t1 = _async(1, f2)
        d2ydx2 = []
        d3ydx3 = []
        def f3():
            v = daubechies_scaling_dyadic_grid_11(grid_refinements)
            return daubechies_eval_type_vector_cast(v)
        t3 = _async(1, f3)
        d2ydx2 = t3.get()
        y = t0.get()
        dydx = t1.get()
        data = [[0.0]*3 for _ in range(len(y))]
        for i in range(len(y)):
            data[i][0] = y[i]
            data[i][1] = dydx[i]
            data[i][2] = d2ydx2[i]
        self.m_interpolator = cardinal_quintic_hermite_detail_aos().init(data, 0.0, _div(1.0, float(1 << grid_refinements)))
    def __call__(self, x):
        if x <= 0.0 or x >= 11.0:
            return 0.0
        return self.m_interpolator(x)
    def support(self):
        return [0.0, 11.0]
class daubechies_scaling_6():
    _shared = ('m_interpolator',)
    def __init__(self, grid_refinements):
        self.m_interpolator = None
        if grid_refinements < 0:
            r = [-1, -1, 21, 21, 21, 21, 21, 21, 21, 21, 20, 20, 19, 19, 18, 18, 18, 18, 18, 18]
            grid_refinements = 21
        def f1():
            v = daubechies_scaling_dyadic_grid_12(grid_refinements)
            return daubechies_eval_type_vector_cast(v)
        t0 = _async(1, f1)
        def f2():
            v = daubechies_scaling_dyadic_grid_13(grid_refinements)
            return daubechies_eval_type_vector_cast(v)
        t1 = _async(1, f2)
        d2ydx2 = []
        d3ydx3 = []
        def f3():
            v = daubechies_scaling_dyadic_grid_14(grid_refinements)
            return daubechies_eval_type_vector_cast(v)
        t3 = _async(1, f3)
        d2ydx2 = t3.get()
        y = t0.get()
        dydx = t1.get()
        data = [[0.0]*3 for _ in range(len(y))]
        for i in range(len(y)):
            data[i][0] = y[i]
            data[i][1] = dydx[i]
            data[i][2] = d2ydx2[i]
        self.m_interpolator = cardinal_quintic_hermite_detail_aos().init(data, 0.0, _div(1.0, float(1 << grid_refinements)))
    def __call__(self, x):
        if x <= 0.0 or x >= 15.0:
            return 0.0
        return self.m_interpolator(x)
    def support(self):
        return [0.0, 15.0]
class daubechies_scaling_7():
    _shared = ('m_interpolator',)
    def __init__(self, grid_refinements):
        self.m_interpolator = None
        if grid_refinements < 0:
            r = [-1, -1, 21, 21, 21, 21, 21, 21, 21, 21, 20, 20, 19, 19, 18, 18, 18, 18, 18, 18]
            grid_refinements = 20
        def f1():
            v = daubechies_scaling_dyadic_grid_15(grid_refinements)
            return daubechies_eval_type_vector_cast(v)
        t0 = _async(1, f1)
        def f2():
            v = daubechies_scaling_dyadic_grid_16(grid_refinements)
            return daubechies_eval_type_vector_cast(v)
        t1 = _async(1, f2)
        d2ydx2 = []
        d3ydx3 = []
        def f3():
            v = daubechies_scaling_dyadic_grid_17(grid_refinements)
            return daubechies_eval_type_vector_cast(v)
        t3 = _async(1, f3)
        def f4():
            v = daubechies_scaling_dyadic_grid_18(grid_refinements)
            return daubechies_eval_type_vector_cast(v)
        t4 = _async(1, f4)
        d3ydx3 = t4.get()
        d2ydx2 = t3.get()
        y = t0.get()
        dydx = t1.get()
        data = [[0.0]*4 for _ in range(len(y))]
        for i in range(len(y)):
            data[i][0] = y[i]
            data[i][1] = dydx[i]
            data[i][2] = d2ydx2[i]
            data[i][3] = d3ydx3[i]
        self.m_interpolator = cardinal_septic_hermite_detail_aos().init(data, 0.0, _div(1.0, float(1 << grid_refinements)))
    def __call__(self, x):
        if x <= 0.0 or x >= 19.0:
            return 0.0
        return self.m_interpolator(x)
    def support(self):
        return [0.0, 19.0]

# names of other modules; imported last because the modules refer to each other
from ..filters.daubechies import daubechies_scaling_filter, daubechies_scaling_filter_2, daubechies_scaling_filter_3, daubechies_scaling_filter_4, daubechies_scaling_filter_5, daubechies_scaling_filter_6, daubechies_scaling_filter_7
from ..interpolators.detail.cubic_hermite_detail import cardinal_cubic_hermite_detail_aos
from ..interpolators.detail.quintic_hermite_detail import cardinal_quintic_hermite_detail_aos
from ..interpolators.detail.septic_hermite_detail import cardinal_septic_hermite_detail_aos
from ..special_functions.detail.daubechies_scaling_integer_grid import daubechies_scaling_integer_grid, daubechies_scaling_integer_grid_10, daubechies_scaling_integer_grid_11, daubechies_scaling_integer_grid_12, daubechies_scaling_integer_grid_13, daubechies_scaling_integer_grid_14, daubechies_scaling_integer_grid_15, daubechies_scaling_integer_grid_16, daubechies_scaling_integer_grid_17, daubechies_scaling_integer_grid_18, daubechies_scaling_integer_grid_2, daubechies_scaling_integer_grid_3, daubechies_scaling_integer_grid_4, daubechies_scaling_integer_grid_5, daubechies_scaling_integer_grid_6, daubechies_scaling_integer_grid_7, daubechies_scaling_integer_grid_8, daubechies_scaling_integer_grid_9
