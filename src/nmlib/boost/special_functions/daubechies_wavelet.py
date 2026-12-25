"""daubechies_wavelet

Copyright Nick Thompson, 2020

Translated from boost/math/special_functions/daubechies_wavelet.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def daubechies_wavelet_dyadic_grid(j_max):
    if j_max == 0:
        raise _domain_error('The wavelet dyadic grid is refined from the scaling integer grid, so its minimum amount of data is half integer widths.')
    phijk = daubechies_scaling_dyadic_grid(j_max - 1)
    d = daubechies_scaling_filter()
    scale = 1.4142135623730951
    for i in range(4):
        d[i] *= scale
        if not ((i & 1) != 0):
            d[i] = -d[i]
    v = [_nan]*((4 + 3 * ((1 << j_max) - 1)) & 0xffffffffffffffff)
    v[0] = 0.0
    v[len(v) - 1] = 0.0
    for l in range(1, _s64((len(v) - 1) & 0xffffffffffffffff)):
        term = 0.0
        for k in range(4):
            idx = (1 << j_max - 1) * (-3 + k) + l
            if idx < 0 or idx >= _s64(len(phijk)):
                continue
            term += d[k] * phijk[idx]
        v[l] = term
    return v
def daubechies_wavelet_dyadic_grid_2(j_max):
    if j_max == 0:
        raise _domain_error('The wavelet dyadic grid is refined from the scaling integer grid, so its minimum amount of data is half integer widths.')
    phijk = daubechies_scaling_dyadic_grid_2(j_max - 1)
    d = daubechies_scaling_filter()
    scale = 2.8284271247461903
    for i in range(4):
        d[i] *= scale
        if not ((i & 1) != 0):
            d[i] = -d[i]
    v = [_nan]*((4 + 3 * ((1 << j_max) - 1)) & 0xffffffffffffffff)
    v[0] = 0.0
    v[len(v) - 1] = 0.0
    for l in range(1, _s64((len(v) - 1) & 0xffffffffffffffff)):
        term = 0.0
        for k in range(4):
            idx = (1 << j_max - 1) * (-3 + k) + l
            if idx < 0 or idx >= _s64(len(phijk)):
                continue
            term += d[k] * phijk[idx]
        v[l] = term
    return v
def daubechies_wavelet_dyadic_grid_3(j_max):
    if j_max == 0:
        raise _domain_error('The wavelet dyadic grid is refined from the scaling integer grid, so its minimum amount of data is half integer widths.')
    phijk = daubechies_scaling_dyadic_grid_3(j_max - 1)
    d = daubechies_scaling_filter_2()
    scale = 1.4142135623730951
    for i in range(6):
        d[i] *= scale
        if not ((i & 1) != 0):
            d[i] = -d[i]
    v = [_nan]*((6 + 5 * ((1 << j_max) - 1)) & 0xffffffffffffffff)
    v[0] = 0.0
    v[len(v) - 1] = 0.0
    for l in range(1, _s64((len(v) - 1) & 0xffffffffffffffff)):
        term = 0.0
        for k in range(6):
            idx = (1 << j_max - 1) * (-5 + k) + l
            if idx < 0 or idx >= _s64(len(phijk)):
                continue
            term += d[k] * phijk[idx]
        v[l] = term
    return v
def daubechies_wavelet_dyadic_grid_4(j_max):
    if j_max == 0:
        raise _domain_error('The wavelet dyadic grid is refined from the scaling integer grid, so its minimum amount of data is half integer widths.')
    phijk = daubechies_scaling_dyadic_grid_4(j_max - 1)
    d = daubechies_scaling_filter_2()
    scale = 2.8284271247461903
    for i in range(6):
        d[i] *= scale
        if not ((i & 1) != 0):
            d[i] = -d[i]
    v = [_nan]*((6 + 5 * ((1 << j_max) - 1)) & 0xffffffffffffffff)
    v[0] = 0.0
    v[len(v) - 1] = 0.0
    for l in range(1, _s64((len(v) - 1) & 0xffffffffffffffff)):
        term = 0.0
        for k in range(6):
            idx = (1 << j_max - 1) * (-5 + k) + l
            if idx < 0 or idx >= _s64(len(phijk)):
                continue
            term += d[k] * phijk[idx]
        v[l] = term
    return v
def daubechies_wavelet_dyadic_grid_5(j_max):
    if j_max == 0:
        raise _domain_error('The wavelet dyadic grid is refined from the scaling integer grid, so its minimum amount of data is half integer widths.')
    phijk = daubechies_scaling_dyadic_grid_5(j_max - 1)
    d = daubechies_scaling_filter_3()
    scale = 1.4142135623730951
    for i in range(8):
        d[i] *= scale
        if not ((i & 1) != 0):
            d[i] = -d[i]
    v = [_nan]*((8 + 7 * ((1 << j_max) - 1)) & 0xffffffffffffffff)
    v[0] = 0.0
    v[len(v) - 1] = 0.0
    for l in range(1, _s64((len(v) - 1) & 0xffffffffffffffff)):
        term = 0.0
        for k in range(8):
            idx = (1 << j_max - 1) * (-7 + k) + l
            if idx < 0 or idx >= _s64(len(phijk)):
                continue
            term += d[k] * phijk[idx]
        v[l] = term
    return v
def daubechies_wavelet_dyadic_grid_6(j_max):
    if j_max == 0:
        raise _domain_error('The wavelet dyadic grid is refined from the scaling integer grid, so its minimum amount of data is half integer widths.')
    phijk = daubechies_scaling_dyadic_grid_6(j_max - 1)
    d = daubechies_scaling_filter_3()
    scale = 2.8284271247461903
    for i in range(8):
        d[i] *= scale
        if not ((i & 1) != 0):
            d[i] = -d[i]
    v = [_nan]*((8 + 7 * ((1 << j_max) - 1)) & 0xffffffffffffffff)
    v[0] = 0.0
    v[len(v) - 1] = 0.0
    for l in range(1, _s64((len(v) - 1) & 0xffffffffffffffff)):
        term = 0.0
        for k in range(8):
            idx = (1 << j_max - 1) * (-7 + k) + l
            if idx < 0 or idx >= _s64(len(phijk)):
                continue
            term += d[k] * phijk[idx]
        v[l] = term
    return v
def daubechies_wavelet_dyadic_grid_7(j_max):
    if j_max == 0:
        raise _domain_error('The wavelet dyadic grid is refined from the scaling integer grid, so its minimum amount of data is half integer widths.')
    phijk = daubechies_scaling_dyadic_grid_7(j_max - 1)
    d = daubechies_scaling_filter_4()
    scale = 1.4142135623730951
    for i in range(10):
        d[i] *= scale
        if not ((i & 1) != 0):
            d[i] = -d[i]
    v = [_nan]*((10 + 9 * ((1 << j_max) - 1)) & 0xffffffffffffffff)
    v[0] = 0.0
    v[len(v) - 1] = 0.0
    for l in range(1, _s64((len(v) - 1) & 0xffffffffffffffff)):
        term = 0.0
        for k in range(10):
            idx = (1 << j_max - 1) * (-9 + k) + l
            if idx < 0 or idx >= _s64(len(phijk)):
                continue
            term += d[k] * phijk[idx]
        v[l] = term
    return v
def daubechies_wavelet_dyadic_grid_8(j_max):
    if j_max == 0:
        raise _domain_error('The wavelet dyadic grid is refined from the scaling integer grid, so its minimum amount of data is half integer widths.')
    phijk = daubechies_scaling_dyadic_grid_8(j_max - 1)
    d = daubechies_scaling_filter_4()
    scale = 2.8284271247461903
    for i in range(10):
        d[i] *= scale
        if not ((i & 1) != 0):
            d[i] = -d[i]
    v = [_nan]*((10 + 9 * ((1 << j_max) - 1)) & 0xffffffffffffffff)
    v[0] = 0.0
    v[len(v) - 1] = 0.0
    for l in range(1, _s64((len(v) - 1) & 0xffffffffffffffff)):
        term = 0.0
        for k in range(10):
            idx = (1 << j_max - 1) * (-9 + k) + l
            if idx < 0 or idx >= _s64(len(phijk)):
                continue
            term += d[k] * phijk[idx]
        v[l] = term
    return v
def daubechies_wavelet_dyadic_grid_9(j_max):
    if j_max == 0:
        raise _domain_error('The wavelet dyadic grid is refined from the scaling integer grid, so its minimum amount of data is half integer widths.')
    phijk = daubechies_scaling_dyadic_grid_9(j_max - 1)
    d = daubechies_scaling_filter_5()
    scale = 1.4142135623730951
    for i in range(12):
        d[i] *= scale
        if not ((i & 1) != 0):
            d[i] = -d[i]
    v = [_nan]*((12 + 11 * ((1 << j_max) - 1)) & 0xffffffffffffffff)
    v[0] = 0.0
    v[len(v) - 1] = 0.0
    for l in range(1, _s64((len(v) - 1) & 0xffffffffffffffff)):
        term = 0.0
        for k in range(12):
            idx = (1 << j_max - 1) * (-11 + k) + l
            if idx < 0 or idx >= _s64(len(phijk)):
                continue
            term += d[k] * phijk[idx]
        v[l] = term
    return v
def daubechies_wavelet_dyadic_grid_10(j_max):
    if j_max == 0:
        raise _domain_error('The wavelet dyadic grid is refined from the scaling integer grid, so its minimum amount of data is half integer widths.')
    phijk = daubechies_scaling_dyadic_grid_10(j_max - 1)
    d = daubechies_scaling_filter_5()
    scale = 2.8284271247461903
    for i in range(12):
        d[i] *= scale
        if not ((i & 1) != 0):
            d[i] = -d[i]
    v = [_nan]*((12 + 11 * ((1 << j_max) - 1)) & 0xffffffffffffffff)
    v[0] = 0.0
    v[len(v) - 1] = 0.0
    for l in range(1, _s64((len(v) - 1) & 0xffffffffffffffff)):
        term = 0.0
        for k in range(12):
            idx = (1 << j_max - 1) * (-11 + k) + l
            if idx < 0 or idx >= _s64(len(phijk)):
                continue
            term += d[k] * phijk[idx]
        v[l] = term
    return v
def daubechies_wavelet_dyadic_grid_11(j_max):
    if j_max == 0:
        raise _domain_error('The wavelet dyadic grid is refined from the scaling integer grid, so its minimum amount of data is half integer widths.')
    phijk = daubechies_scaling_dyadic_grid_11(j_max - 1)
    d = daubechies_scaling_filter_5()
    scale = 5.656854249492381
    for i in range(12):
        d[i] *= scale
        if not ((i & 1) != 0):
            d[i] = -d[i]
    v = [_nan]*((12 + 11 * ((1 << j_max) - 1)) & 0xffffffffffffffff)
    v[0] = 0.0
    v[len(v) - 1] = 0.0
    for l in range(1, _s64((len(v) - 1) & 0xffffffffffffffff)):
        term = 0.0
        for k in range(12):
            idx = (1 << j_max - 1) * (-11 + k) + l
            if idx < 0 or idx >= _s64(len(phijk)):
                continue
            term += d[k] * phijk[idx]
        v[l] = term
    return v
def daubechies_wavelet_dyadic_grid_12(j_max):
    if j_max == 0:
        raise _domain_error('The wavelet dyadic grid is refined from the scaling integer grid, so its minimum amount of data is half integer widths.')
    phijk = daubechies_scaling_dyadic_grid_12(j_max - 1)
    d = daubechies_scaling_filter_6()
    scale = 1.4142135623730951
    for i in range(16):
        d[i] *= scale
        if not ((i & 1) != 0):
            d[i] = -d[i]
    v = [_nan]*((16 + 15 * ((1 << j_max) - 1)) & 0xffffffffffffffff)
    v[0] = 0.0
    v[len(v) - 1] = 0.0
    for l in range(1, _s64((len(v) - 1) & 0xffffffffffffffff)):
        term = 0.0
        for k in range(16):
            idx = (1 << j_max - 1) * (-15 + k) + l
            if idx < 0 or idx >= _s64(len(phijk)):
                continue
            term += d[k] * phijk[idx]
        v[l] = term
    return v
def daubechies_wavelet_dyadic_grid_13(j_max):
    if j_max == 0:
        raise _domain_error('The wavelet dyadic grid is refined from the scaling integer grid, so its minimum amount of data is half integer widths.')
    phijk = daubechies_scaling_dyadic_grid_13(j_max - 1)
    d = daubechies_scaling_filter_6()
    scale = 2.8284271247461903
    for i in range(16):
        d[i] *= scale
        if not ((i & 1) != 0):
            d[i] = -d[i]
    v = [_nan]*((16 + 15 * ((1 << j_max) - 1)) & 0xffffffffffffffff)
    v[0] = 0.0
    v[len(v) - 1] = 0.0
    for l in range(1, _s64((len(v) - 1) & 0xffffffffffffffff)):
        term = 0.0
        for k in range(16):
            idx = (1 << j_max - 1) * (-15 + k) + l
            if idx < 0 or idx >= _s64(len(phijk)):
                continue
            term += d[k] * phijk[idx]
        v[l] = term
    return v
def daubechies_wavelet_dyadic_grid_14(j_max):
    if j_max == 0:
        raise _domain_error('The wavelet dyadic grid is refined from the scaling integer grid, so its minimum amount of data is half integer widths.')
    phijk = daubechies_scaling_dyadic_grid_14(j_max - 1)
    d = daubechies_scaling_filter_6()
    scale = 5.656854249492381
    for i in range(16):
        d[i] *= scale
        if not ((i & 1) != 0):
            d[i] = -d[i]
    v = [_nan]*((16 + 15 * ((1 << j_max) - 1)) & 0xffffffffffffffff)
    v[0] = 0.0
    v[len(v) - 1] = 0.0
    for l in range(1, _s64((len(v) - 1) & 0xffffffffffffffff)):
        term = 0.0
        for k in range(16):
            idx = (1 << j_max - 1) * (-15 + k) + l
            if idx < 0 or idx >= _s64(len(phijk)):
                continue
            term += d[k] * phijk[idx]
        v[l] = term
    return v
def daubechies_wavelet_dyadic_grid_15(j_max):
    if j_max == 0:
        raise _domain_error('The wavelet dyadic grid is refined from the scaling integer grid, so its minimum amount of data is half integer widths.')
    phijk = daubechies_scaling_dyadic_grid_15(j_max - 1)
    d = daubechies_scaling_filter_7()
    scale = 1.4142135623730951
    for i in range(20):
        d[i] *= scale
        if not ((i & 1) != 0):
            d[i] = -d[i]
    v = [_nan]*((20 + 19 * ((1 << j_max) - 1)) & 0xffffffffffffffff)
    v[0] = 0.0
    v[len(v) - 1] = 0.0
    for l in range(1, _s64((len(v) - 1) & 0xffffffffffffffff)):
        term = 0.0
        for k in range(20):
            idx = (1 << j_max - 1) * (-19 + k) + l
            if idx < 0 or idx >= _s64(len(phijk)):
                continue
            term += d[k] * phijk[idx]
        v[l] = term
    return v
def daubechies_wavelet_dyadic_grid_16(j_max):
    if j_max == 0:
        raise _domain_error('The wavelet dyadic grid is refined from the scaling integer grid, so its minimum amount of data is half integer widths.')
    phijk = daubechies_scaling_dyadic_grid_16(j_max - 1)
    d = daubechies_scaling_filter_7()
    scale = 2.8284271247461903
    for i in range(20):
        d[i] *= scale
        if not ((i & 1) != 0):
            d[i] = -d[i]
    v = [_nan]*((20 + 19 * ((1 << j_max) - 1)) & 0xffffffffffffffff)
    v[0] = 0.0
    v[len(v) - 1] = 0.0
    for l in range(1, _s64((len(v) - 1) & 0xffffffffffffffff)):
        term = 0.0
        for k in range(20):
            idx = (1 << j_max - 1) * (-19 + k) + l
            if idx < 0 or idx >= _s64(len(phijk)):
                continue
            term += d[k] * phijk[idx]
        v[l] = term
    return v
def daubechies_wavelet_dyadic_grid_17(j_max):
    if j_max == 0:
        raise _domain_error('The wavelet dyadic grid is refined from the scaling integer grid, so its minimum amount of data is half integer widths.')
    phijk = daubechies_scaling_dyadic_grid_17(j_max - 1)
    d = daubechies_scaling_filter_7()
    scale = 5.656854249492381
    for i in range(20):
        d[i] *= scale
        if not ((i & 1) != 0):
            d[i] = -d[i]
    v = [_nan]*((20 + 19 * ((1 << j_max) - 1)) & 0xffffffffffffffff)
    v[0] = 0.0
    v[len(v) - 1] = 0.0
    for l in range(1, _s64((len(v) - 1) & 0xffffffffffffffff)):
        term = 0.0
        for k in range(20):
            idx = (1 << j_max - 1) * (-19 + k) + l
            if idx < 0 or idx >= _s64(len(phijk)):
                continue
            term += d[k] * phijk[idx]
        v[l] = term
    return v
def daubechies_wavelet_dyadic_grid_18(j_max):
    if j_max == 0:
        raise _domain_error('The wavelet dyadic grid is refined from the scaling integer grid, so its minimum amount of data is half integer widths.')
    phijk = daubechies_scaling_dyadic_grid_18(j_max - 1)
    d = daubechies_scaling_filter_7()
    scale = 11.313708498984761
    for i in range(20):
        d[i] *= scale
        if not ((i & 1) != 0):
            d[i] = -d[i]
    v = [_nan]*((20 + 19 * ((1 << j_max) - 1)) & 0xffffffffffffffff)
    v[0] = 0.0
    v[len(v) - 1] = 0.0
    for l in range(1, _s64((len(v) - 1) & 0xffffffffffffffff)):
        term = 0.0
        for k in range(20):
            idx = (1 << j_max - 1) * (-19 + k) + l
            if idx < 0 or idx >= _s64(len(phijk)):
                continue
            term += d[k] * phijk[idx]
        v[l] = term
    return v
class daubechies_wavelet():
    _shared = ('m_interpolator',)
    def __init__(self):
        self.m_interpolator = None
    def init(self, grid_refinements):
        grid_refinements = [grid_refinements]
        self.m_interpolator = None
        if grid_refinements[0] == 0:
            raise _domain_error('The wavelet requires at least 1 grid refinement.')
        if grid_refinements[0] < 0:
            r = [-1, -1, 21, 21, 21, 21, 21, 21, 21, 21, 20, 20, 19, 18, 18, 18, 18, 18, 18, 18]
            grid_refinements[0] = r[2]
        def f1():
            v = daubechies_wavelet_dyadic_grid(grid_refinements[0])
            return daubechies_eval_type_vector_cast(v)
        t0 = _async(1, f1)
        def f2():
            v = daubechies_wavelet_dyadic_grid_2(grid_refinements[0])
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
        self.m_interpolator = matched_holder_aos().init(data, grid_refinements[0], -1.0)
        return self
    def __call__(self, x):
        if x <= -1.0 or x >= 2.0:
            return 0.0
        return self.m_interpolator(x)
    def support(self):
        return [-1.0, 2.0]
class daubechies_wavelet_2():
    _shared = ('m_interpolator',)
    def __init__(self):
        self.m_interpolator = None
    def init(self, grid_refinements):
        grid_refinements = [grid_refinements]
        self.m_interpolator = None
        if grid_refinements[0] == 0:
            raise _domain_error('The wavelet requires at least 1 grid refinement.')
        if grid_refinements[0] < 0:
            r = [-1, -1, 21, 21, 21, 21, 21, 21, 21, 21, 20, 20, 19, 18, 18, 18, 18, 18, 18, 18]
            grid_refinements[0] = r[3]
        def f1():
            v = daubechies_wavelet_dyadic_grid_3(grid_refinements[0])
            return daubechies_eval_type_vector_cast(v)
        t0 = _async(1, f1)
        def f2():
            v = daubechies_wavelet_dyadic_grid_4(grid_refinements[0])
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
        self.m_interpolator = linear_interpolation_aos().init(data, grid_refinements[0], -2.0)
        return self
    def __call__(self, x):
        if x <= -2.0 or x >= 3.0:
            return 0.0
        return self.m_interpolator(x)
    def support(self):
        return [-2.0, 3.0]
class daubechies_wavelet_3():
    _shared = ('m_interpolator',)
    def __init__(self):
        self.m_interpolator = None
    def init(self, grid_refinements):
        self.m_interpolator = None
        if grid_refinements == 0:
            raise _domain_error('The wavelet requires at least 1 grid refinement.')
        if grid_refinements < 0:
            r = [-1, -1, 21, 21, 21, 21, 21, 21, 21, 21, 20, 20, 19, 18, 18, 18, 18, 18, 18, 18]
            grid_refinements = r[4]
        def f1():
            v = daubechies_wavelet_dyadic_grid_5(grid_refinements)
            return daubechies_eval_type_vector_cast(v)
        t0 = _async(1, f1)
        def f2():
            v = daubechies_wavelet_dyadic_grid_6(grid_refinements)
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
        self.m_interpolator = cardinal_cubic_hermite_detail_aos().init(data, -3.0, _div(1.0, float(1 << grid_refinements)))
        return self
    def __call__(self, x):
        if x <= -3.0 or x >= 4.0:
            return 0.0
        return self.m_interpolator(x)
    def support(self):
        return [-3.0, 4.0]
class daubechies_wavelet_4():
    _shared = ('m_interpolator',)
    def __init__(self):
        self.m_interpolator = None
    def init(self, grid_refinements):
        self.m_interpolator = None
        if grid_refinements == 0:
            raise _domain_error('The wavelet requires at least 1 grid refinement.')
        if grid_refinements < 0:
            r = [-1, -1, 21, 21, 21, 21, 21, 21, 21, 21, 20, 20, 19, 18, 18, 18, 18, 18, 18, 18]
            grid_refinements = r[5]
        def f1():
            v = daubechies_wavelet_dyadic_grid_7(grid_refinements)
            return daubechies_eval_type_vector_cast(v)
        t0 = _async(1, f1)
        def f2():
            v = daubechies_wavelet_dyadic_grid_8(grid_refinements)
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
        self.m_interpolator = cardinal_cubic_hermite_detail_aos().init(data, -4.0, _div(1.0, float(1 << grid_refinements)))
        return self
    def __call__(self, x):
        if x <= -4.0 or x >= 5.0:
            return 0.0
        return self.m_interpolator(x)
    def support(self):
        return [-4.0, 5.0]
class daubechies_wavelet_5():
    _shared = ('m_interpolator',)
    def __init__(self):
        self.m_interpolator = None
    def init(self, grid_refinements):
        self.m_interpolator = None
        if grid_refinements == 0:
            raise _domain_error('The wavelet requires at least 1 grid refinement.')
        if grid_refinements < 0:
            r = [-1, -1, 21, 21, 21, 21, 21, 21, 21, 21, 20, 20, 19, 18, 18, 18, 18, 18, 18, 18]
            grid_refinements = r[6]
        def f1():
            v = daubechies_wavelet_dyadic_grid_9(grid_refinements)
            return daubechies_eval_type_vector_cast(v)
        t0 = _async(1, f1)
        def f2():
            v = daubechies_wavelet_dyadic_grid_10(grid_refinements)
            return daubechies_eval_type_vector_cast(v)
        t1 = _async(1, f2)
        d2ydx2 = []
        d3ydx3 = []
        def f3():
            v = daubechies_wavelet_dyadic_grid_11(grid_refinements)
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
        self.m_interpolator = cardinal_quintic_hermite_detail_aos().init(data, -5.0, _div(1.0, float(1 << grid_refinements)))
        return self
    def __call__(self, x):
        if x <= -5.0 or x >= 6.0:
            return 0.0
        return self.m_interpolator(x)
    def support(self):
        return [-5.0, 6.0]
class daubechies_wavelet_6():
    _shared = ('m_interpolator',)
    def __init__(self):
        self.m_interpolator = None
    def init(self, grid_refinements):
        self.m_interpolator = None
        if grid_refinements == 0:
            raise _domain_error('The wavelet requires at least 1 grid refinement.')
        if grid_refinements < 0:
            r = [-1, -1, 21, 21, 21, 21, 21, 21, 21, 21, 20, 20, 19, 18, 18, 18, 18, 18, 18, 18]
            grid_refinements = r[8]
        def f1():
            v = daubechies_wavelet_dyadic_grid_12(grid_refinements)
            return daubechies_eval_type_vector_cast(v)
        t0 = _async(1, f1)
        def f2():
            v = daubechies_wavelet_dyadic_grid_13(grid_refinements)
            return daubechies_eval_type_vector_cast(v)
        t1 = _async(1, f2)
        d2ydx2 = []
        d3ydx3 = []
        def f3():
            v = daubechies_wavelet_dyadic_grid_14(grid_refinements)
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
        self.m_interpolator = cardinal_quintic_hermite_detail_aos().init(data, -7.0, _div(1.0, float(1 << grid_refinements)))
        return self
    def __call__(self, x):
        if x <= -7.0 or x >= 8.0:
            return 0.0
        return self.m_interpolator(x)
    def support(self):
        return [-7.0, 8.0]
class daubechies_wavelet_7():
    _shared = ('m_interpolator',)
    def __init__(self, grid_refinements):
        self.m_interpolator = None
        if grid_refinements == 0:
            raise _domain_error('The wavelet requires at least 1 grid refinement.')
        if grid_refinements < 0:
            r = [-1, -1, 21, 21, 21, 21, 21, 21, 21, 21, 20, 20, 19, 18, 18, 18, 18, 18, 18, 18]
            grid_refinements = r[10]
        def f1():
            v = daubechies_wavelet_dyadic_grid_15(grid_refinements)
            return daubechies_eval_type_vector_cast(v)
        t0 = _async(1, f1)
        def f2():
            v = daubechies_wavelet_dyadic_grid_16(grid_refinements)
            return daubechies_eval_type_vector_cast(v)
        t1 = _async(1, f2)
        d2ydx2 = []
        d3ydx3 = []
        def f3():
            v = daubechies_wavelet_dyadic_grid_17(grid_refinements)
            return daubechies_eval_type_vector_cast(v)
        t3 = _async(1, f3)
        def f4():
            v = daubechies_wavelet_dyadic_grid_18(grid_refinements)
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
        self.m_interpolator = cardinal_septic_hermite_detail_aos().init(data, -9.0, _div(1.0, float(1 << grid_refinements)))
    def __call__(self, x):
        if x <= -9.0 or x >= 10.0:
            return 0.0
        return self.m_interpolator(x)
    def support(self):
        return [-9.0, 10.0]

# names of other modules; imported last because the modules refer to each other
from ..filters.daubechies import daubechies_scaling_filter, daubechies_scaling_filter_2, daubechies_scaling_filter_3, daubechies_scaling_filter_4, daubechies_scaling_filter_5, daubechies_scaling_filter_6, daubechies_scaling_filter_7
from ..interpolators.detail.cubic_hermite_detail import cardinal_cubic_hermite_detail_aos
from ..interpolators.detail.quintic_hermite_detail import cardinal_quintic_hermite_detail_aos
from ..interpolators.detail.septic_hermite_detail import cardinal_septic_hermite_detail_aos
from ..special_functions.daubechies_scaling import daubechies_eval_type_vector_cast, daubechies_scaling_dyadic_grid, daubechies_scaling_dyadic_grid_10, daubechies_scaling_dyadic_grid_11, daubechies_scaling_dyadic_grid_12, daubechies_scaling_dyadic_grid_13, daubechies_scaling_dyadic_grid_14, daubechies_scaling_dyadic_grid_15, daubechies_scaling_dyadic_grid_16, daubechies_scaling_dyadic_grid_17, daubechies_scaling_dyadic_grid_18, daubechies_scaling_dyadic_grid_2, daubechies_scaling_dyadic_grid_3, daubechies_scaling_dyadic_grid_4, daubechies_scaling_dyadic_grid_5, daubechies_scaling_dyadic_grid_6, daubechies_scaling_dyadic_grid_7, daubechies_scaling_dyadic_grid_8, daubechies_scaling_dyadic_grid_9, linear_interpolation_aos, matched_holder_aos
