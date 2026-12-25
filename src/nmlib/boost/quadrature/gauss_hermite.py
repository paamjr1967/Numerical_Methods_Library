"""gauss_hermite

Copyright Jacob Hass 2026.
Copyright Nick Thompson 2026.

Translated from boost/math/quadrature/gauss_hermite.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isfinite

data_13 = [0.6108626337353258, 0.24013861108231468, 0.033874394455481065, 0.0013436457467812326, 7.64043285523262e-06]
data_14 = [0.3429013272237046, 1.0366108297895136, 1.7566836492998819, 2.5327316742327897, 3.4361591188377374]
_data_15 = None
def data_15():
    global _data_15
    if _data_15 is None:
        _data_15 = gauss_hermite_detail_calculate_values()
    return _data_15
_data_16 = None
def data_16():
    global _data_16
    if _data_16 is None:
        _data_16 = gauss_hermite_detail_calculate_values_2()
    return _data_16
_data_17 = None
def data_17():
    global _data_17
    if _data_17 is None:
        _data_17 = gauss_hermite_detail_calculate_values_3()
    return _data_17
_data_18 = None
def data_18():
    global _data_18
    if _data_18 is None:
        _data_18 = gauss_hermite_detail_calculate_values_4()
    return _data_18
class recurrence():
    def __init__(self):
        self.p = 0.0
        self.p_prime = 0.0
        self.zeros_above = 0
class orthonormal_hermite():
    def __init__(self):
        self.a = [0.0]*5
        self.b = [0.0]*5
        self.p0 = 0.0
        self.derivative_scale = 0.0
        for k in range(5):
            self.a[k] = _sqrt(_div(2.0, float(k + 1)))
            self.b[k] = _sqrt(_div(float(k), float(k + 1)))
        self.p0 = _div(1.0, _sqrt(_sqrt(3.141592653589793)))
        self.derivative_scale = _sqrt(10.0)
    def __call__(self, x):
        p = self.p0
        p_previous = 0.0
        last_negative = False
        sign_changes = 0
        for k in range(5):
            p_next = x * self.a[k] * p - self.b[k] * p_previous
            p_previous = p
            p = p_next
            if p != 0.0 and int(p < 0.0) != int(last_negative):
                sign_changes += 1
                last_negative = not last_negative
        return _agg(recurrence(), ('p', 'p_prime', 'zeros_above'), (p, self.derivative_scale * p_previous, sign_changes,))
class orthonormal_hermite_2():
    def __init__(self):
        self.a = [0.0]*20
        self.b = [0.0]*20
        self.p0 = 0.0
        self.derivative_scale = 0.0
        for k in range(20):
            self.a[k] = _sqrt(_div(2.0, float(k + 1)))
            self.b[k] = _sqrt(_div(float(k), float(k + 1)))
        self.p0 = _div(1.0, _sqrt(_sqrt(3.141592653589793)))
        self.derivative_scale = _sqrt(40.0)
    def __call__(self, x):
        p = self.p0
        p_previous = 0.0
        last_negative = False
        sign_changes = 0
        for k in range(20):
            p_next = x * self.a[k] * p - self.b[k] * p_previous
            p_previous = p
            p = p_next
            if p != 0.0 and int(p < 0.0) != int(last_negative):
                sign_changes += 1
                last_negative = not last_negative
        return _agg(recurrence(), ('p', 'p_prime', 'zeros_above'), (p, self.derivative_scale * p_previous, sign_changes,))
class orthonormal_hermite_3():
    def __init__(self):
        self.a = [0.0]*40
        self.b = [0.0]*40
        self.p0 = 0.0
        self.derivative_scale = 0.0
        for k in range(40):
            self.a[k] = _sqrt(_div(2.0, float(k + 1)))
            self.b[k] = _sqrt(_div(float(k), float(k + 1)))
        self.p0 = _div(1.0, _sqrt(_sqrt(3.141592653589793)))
        self.derivative_scale = _sqrt(80.0)
    def __call__(self, x):
        p = self.p0
        p_previous = 0.0
        last_negative = False
        sign_changes = 0
        for k in range(40):
            p_next = x * self.a[k] * p - self.b[k] * p_previous
            p_previous = p
            p = p_next
            if p != 0.0 and int(p < 0.0) != int(last_negative):
                sign_changes += 1
                last_negative = not last_negative
        return _agg(recurrence(), ('p', 'p_prime', 'zeros_above'), (p, self.derivative_scale * p_previous, sign_changes,))
class orthonormal_hermite_4():
    def __init__(self):
        self.a = [0.0]*80
        self.b = [0.0]*80
        self.p0 = 0.0
        self.derivative_scale = 0.0
        for k in range(80):
            self.a[k] = _sqrt(_div(2.0, float(k + 1)))
            self.b[k] = _sqrt(_div(float(k), float(k + 1)))
        self.p0 = _div(1.0, _sqrt(_sqrt(3.141592653589793)))
        self.derivative_scale = _sqrt(160.0)
    def __call__(self, x):
        p = self.p0
        p_previous = 0.0
        last_negative = False
        sign_changes = 0
        for k in range(80):
            p_next = x * self.a[k] * p - self.b[k] * p_previous
            p_previous = p
            p = p_next
            if p != 0.0 and int(p < 0.0) != int(last_negative):
                sign_changes += 1
                last_negative = not last_negative
        return _agg(recurrence(), ('p', 'p_prime', 'zeros_above'), (p, self.derivative_scale * p_previous, sign_changes,))
def gauss_hermite_detail_weight(z, r):
    delta = _div(-r.p, r.p_prime)
    p_prime = r.p_prime + (2.0 * z * r.p_prime - 10.0 * r.p) * delta
    return _div(2.0, p_prime * p_prime)
def gauss_hermite_detail_weight_2(z, r):
    delta = _div(-r.p, r.p_prime)
    p_prime = r.p_prime + (2.0 * z * r.p_prime - 40.0 * r.p) * delta
    return _div(2.0, p_prime * p_prime)
def gauss_hermite_detail_weight_3(z, r):
    delta = _div(-r.p, r.p_prime)
    p_prime = r.p_prime + (2.0 * z * r.p_prime - 80.0 * r.p) * delta
    return _div(2.0, p_prime * p_prime)
def gauss_hermite_detail_weight_4(z, r):
    delta = _div(-r.p, r.p_prime)
    p_prime = r.p_prime + (2.0 * z * r.p_prime - 160.0 * r.p) * delta
    return _div(2.0, p_prime * p_prime)
def gauss_hermite_detail_calculate_values():
    positive_zeros = 2
    offset = 1
    x = [0.0]*3
    w = [0.0]*3
    evaluate = orthonormal_hermite()
    upper = _sqrt(12.0)
    top = evaluate(upper)
    if not _isfinite(top.p) or not _isfinite(top.p_prime):
        _fill((x, 0), (x, len(x)), _nan)
        _fill((w, 0), (w, len(w)), _nan)
        return [_cp(x), _cp(w)]
    w[0] = gauss_hermite_detail_weight(0.0, evaluate(0.0))
    for t in range(1, 3):
        lower = 0.0
        high = upper
        for i in range(53):
            mid = (lower + high)/2.0
            above = evaluate(mid).zeros_above
            if above >= t:
                lower = mid
            else:
                high = mid
            if above == t:
                break
        lower_negative = evaluate(lower).p < 0.0
        z = (lower + high)/2.0
        r = evaluate(z)
        i2 = 0
        while r.p != 0.0 and i2 < 212:
            if int(r.p < 0.0) == int(lower_negative):
                lower = z
            else:
                high = z
            u = _div(r.p, r.p_prime)
            v = 2.0 * z - 10.0 * u
            next_ = z - _div(u, 1.0 - (u * v)/2.0)
            if not (next_ > lower and next_ < high):
                next_ = (lower + high)/2.0
            converged = abs(next_ - z) <= 4.440892098500626e-16 * abs(next_)
            z = next_
            r = evaluate(z)
            if converged:
                break
            i2 += 1
        x[3 - t] = z
        w[3 - t] = gauss_hermite_detail_weight(z, r)
        upper = lower
    sum_ = compensated_sum(0.0)
    i3 = len(w)
    while (i3, i3 := (i3 - 1) & 0xffffffffffffffff)[0] > 0:
        sum_.add(w[i3] if True and i3 == 0 else 2.0 * w[i3])
    scale = _div(1.772453850905516, sum_.value())
    _t1 = w
    for _t2 in range(len(_t1)):
        weight_i = (_t1, _t2)
        weight_i[0][weight_i[1]] *= scale
    return [_cp(x), _cp(w)]
def gauss_hermite_detail_calculate_values_2():
    positive_zeros = 10
    offset = 0
    x = [0.0]*10
    w = [0.0]*10
    evaluate = orthonormal_hermite_2()
    upper = _sqrt(42.0)
    top = evaluate(upper)
    if not _isfinite(top.p) or not _isfinite(top.p_prime):
        _fill((x, 0), (x, len(x)), _nan)
        _fill((w, 0), (w, len(w)), _nan)
        return [_cp(x), _cp(w)]
    for t in range(1, 11):
        lower = 0.0
        high = upper
        for i in range(53):
            mid = (lower + high)/2.0
            above = evaluate(mid).zeros_above
            if above >= t:
                lower = mid
            else:
                high = mid
            if above == t:
                break
        lower_negative = evaluate(lower).p < 0.0
        z = (lower + high)/2.0
        r = evaluate(z)
        i2 = 0
        while r.p != 0.0 and i2 < 212:
            if int(r.p < 0.0) == int(lower_negative):
                lower = z
            else:
                high = z
            u = _div(r.p, r.p_prime)
            v = 2.0 * z - 40.0 * u
            next_ = z - _div(u, 1.0 - (u * v)/2.0)
            if not (next_ > lower and next_ < high):
                next_ = (lower + high)/2.0
            converged = abs(next_ - z) <= 4.440892098500626e-16 * abs(next_)
            z = next_
            r = evaluate(z)
            if converged:
                break
            i2 += 1
        x[10 - t] = z
        w[10 - t] = gauss_hermite_detail_weight_2(z, r)
        upper = lower
    sum_ = compensated_sum(0.0)
    i3 = len(w)
    while (i3, i3 := (i3 - 1) & 0xffffffffffffffff)[0] > 0:
        sum_.add(w[i3] if False else 2.0 * w[i3])
    scale = _div(1.772453850905516, sum_.value())
    _t1 = w
    for _t2 in range(len(_t1)):
        weight_i = (_t1, _t2)
        weight_i[0][weight_i[1]] *= scale
    return [_cp(x), _cp(w)]
def gauss_hermite_detail_calculate_values_3():
    positive_zeros = 20
    offset = 0
    x = [0.0]*20
    w = [0.0]*20
    evaluate = orthonormal_hermite_3()
    upper = _sqrt(82.0)
    top = evaluate(upper)
    if not _isfinite(top.p) or not _isfinite(top.p_prime):
        _fill((x, 0), (x, len(x)), _nan)
        _fill((w, 0), (w, len(w)), _nan)
        return [_cp(x), _cp(w)]
    for t in range(1, 21):
        lower = 0.0
        high = upper
        for i in range(53):
            mid = (lower + high)/2.0
            above = evaluate(mid).zeros_above
            if above >= t:
                lower = mid
            else:
                high = mid
            if above == t:
                break
        lower_negative = evaluate(lower).p < 0.0
        z = (lower + high)/2.0
        r = evaluate(z)
        i2 = 0
        while r.p != 0.0 and i2 < 212:
            if int(r.p < 0.0) == int(lower_negative):
                lower = z
            else:
                high = z
            u = _div(r.p, r.p_prime)
            v = 2.0 * z - 80.0 * u
            next_ = z - _div(u, 1.0 - (u * v)/2.0)
            if not (next_ > lower and next_ < high):
                next_ = (lower + high)/2.0
            converged = abs(next_ - z) <= 4.440892098500626e-16 * abs(next_)
            z = next_
            r = evaluate(z)
            if converged:
                break
            i2 += 1
        x[20 - t] = z
        w[20 - t] = gauss_hermite_detail_weight_3(z, r)
        upper = lower
    sum_ = compensated_sum(0.0)
    i3 = len(w)
    while (i3, i3 := (i3 - 1) & 0xffffffffffffffff)[0] > 0:
        sum_.add(w[i3] if False else 2.0 * w[i3])
    scale = _div(1.772453850905516, sum_.value())
    _t1 = w
    for _t2 in range(len(_t1)):
        weight_i = (_t1, _t2)
        weight_i[0][weight_i[1]] *= scale
    return [_cp(x), _cp(w)]
def gauss_hermite_detail_calculate_values_4():
    positive_zeros = 40
    offset = 0
    x = [0.0]*40
    w = [0.0]*40
    evaluate = orthonormal_hermite_4()
    upper = _sqrt(162.0)
    top = evaluate(upper)
    if not _isfinite(top.p) or not _isfinite(top.p_prime):
        _fill((x, 0), (x, len(x)), _nan)
        _fill((w, 0), (w, len(w)), _nan)
        return [_cp(x), _cp(w)]
    for t in range(1, 41):
        lower = 0.0
        high = upper
        for i in range(53):
            mid = (lower + high)/2.0
            above = evaluate(mid).zeros_above
            if above >= t:
                lower = mid
            else:
                high = mid
            if above == t:
                break
        lower_negative = evaluate(lower).p < 0.0
        z = (lower + high)/2.0
        r = evaluate(z)
        i2 = 0
        while r.p != 0.0 and i2 < 212:
            if int(r.p < 0.0) == int(lower_negative):
                lower = z
            else:
                high = z
            u = _div(r.p, r.p_prime)
            v = 2.0 * z - 160.0 * u
            next_ = z - _div(u, 1.0 - (u * v)/2.0)
            if not (next_ > lower and next_ < high):
                next_ = (lower + high)/2.0
            converged = abs(next_ - z) <= 4.440892098500626e-16 * abs(next_)
            z = next_
            r = evaluate(z)
            if converged:
                break
            i2 += 1
        x[40 - t] = z
        w[40 - t] = gauss_hermite_detail_weight_4(z, r)
        upper = lower
    sum_ = compensated_sum(0.0)
    i3 = len(w)
    while (i3, i3 := (i3 - 1) & 0xffffffffffffffff)[0] > 0:
        sum_.add(w[i3] if False else 2.0 * w[i3])
    scale = _div(1.772453850905516, sum_.value())
    _t1 = w
    for _t2 in range(len(_t1)):
        weight_i = (_t1, _t2)
        weight_i[0][weight_i[1]] *= scale
    return [_cp(x), _cp(w)]
def gauss_hermite_detail_values():
    return data_15()
def gauss_hermite_detail_values_2():
    return data_16()
def gauss_hermite_detail_values_3():
    return data_17()
def gauss_hermite_detail_values_4():
    return data_18()
def gauss_hermite_detail_abscissa():
    return gauss_hermite_detail_values()[0]
def gauss_hermite_detail_abscissa_2():
    return gauss_hermite_detail_values_2()[0]
def gauss_hermite_detail_abscissa_3():
    return gauss_hermite_detail_values_3()[0]
def gauss_hermite_detail_abscissa_4():
    return gauss_hermite_detail_values_4()[0]
def gauss_hermite_detail_weights():
    return gauss_hermite_detail_values()[1]
def gauss_hermite_detail_weights_2():
    return gauss_hermite_detail_values_2()[1]
def gauss_hermite_detail_weights_3():
    return gauss_hermite_detail_values_3()[1]
def gauss_hermite_detail_weights_4():
    return gauss_hermite_detail_values_4()[1]
def gauss_hermite_detail_abscissa_5():
    return data_14
def gauss_hermite_detail_weights_5():
    return data_13
def gauss_hermite_overflowed():
    return not _isfinite(gauss_hermite_detail_abscissa()[-1])
def gauss_hermite_overflowed_2():
    return not _isfinite(gauss_hermite_detail_abscissa_5()[-1])
def gauss_hermite_overflowed_3():
    return not _isfinite(gauss_hermite_detail_abscissa_2()[-1])
def gauss_hermite_overflowed_4():
    return not _isfinite(gauss_hermite_detail_abscissa_3()[-1])
def gauss_hermite_overflowed_5():
    return not _isfinite(gauss_hermite_detail_abscissa_4()[-1])
def gauss_hermite_overflow_error():
    return _raise_evaluation_error('boost::math::quadrature::gauss_hermite<%1%>::integrate', 'The Hermite recurrence overflows with this many points; use fewer points or a type with a wider exponent range.', _nan)
def gauss_hermite_integrate(f, pL1):
    if gauss_hermite_overflowed():
        error = gauss_hermite_overflow_error()
        if pL1 is not None:
            pL1[0][pL1[1]] = error
        return error
    non_zero_start = 1
    result = 0.0
    result = f(0.0) * gauss_hermite_detail_weights()[0]
    L1 = abs(result)
    i = non_zero_start
    while i < len(gauss_hermite_detail_abscissa()):
        fp = f(gauss_hermite_detail_abscissa()[i])
        fm = f(-gauss_hermite_detail_abscissa()[i])
        result += (fp + fm) * gauss_hermite_detail_weights()[i]
        L1 += (abs(fp) + abs(fm)) * gauss_hermite_detail_weights()[i]
        i += 1
    if pL1 is not None:
        pL1[0][pL1[1]] = L1
    return result
def gauss_hermite_integrate_2(f, pL1):
    if gauss_hermite_overflowed_2():
        error = gauss_hermite_overflow_error()
        if pL1 is not None:
            pL1[0][pL1[1]] = error
        return error
    non_zero_start = 1
    result = 0.0
    non_zero_start = 0
    L1 = abs(result)
    i = non_zero_start
    while i < len(gauss_hermite_detail_abscissa_5()):
        fp = f(gauss_hermite_detail_abscissa_5()[i])
        fm = f(-gauss_hermite_detail_abscissa_5()[i])
        result += (fp + fm) * gauss_hermite_detail_weights_5()[i]
        L1 += (abs(fp) + abs(fm)) * gauss_hermite_detail_weights_5()[i]
        i += 1
    if pL1 is not None:
        pL1[0][pL1[1]] = L1
    return result
def gauss_hermite_integrate_3(f, pL1):
    if gauss_hermite_overflowed_3():
        error = gauss_hermite_overflow_error()
        if pL1 is not None:
            pL1[0][pL1[1]] = error
        return error
    non_zero_start = 1
    result = 0.0
    non_zero_start = 0
    L1 = abs(result)
    i = non_zero_start
    while i < len(gauss_hermite_detail_abscissa_2()):
        fp = f(gauss_hermite_detail_abscissa_2()[i])
        fm = f(-gauss_hermite_detail_abscissa_2()[i])
        result += (fp + fm) * gauss_hermite_detail_weights_2()[i]
        L1 += (abs(fp) + abs(fm)) * gauss_hermite_detail_weights_2()[i]
        i += 1
    if pL1 is not None:
        pL1[0][pL1[1]] = L1
    return result
def gauss_hermite_integrate_4(f, pL1):
    if gauss_hermite_overflowed_4():
        error = gauss_hermite_overflow_error()
        if pL1 is not None:
            pL1[0][pL1[1]] = error
        return error
    non_zero_start = 1
    result = 0.0
    non_zero_start = 0
    L1 = abs(result)
    i = non_zero_start
    while i < len(gauss_hermite_detail_abscissa_3()):
        fp = f(gauss_hermite_detail_abscissa_3()[i])
        fm = f(-gauss_hermite_detail_abscissa_3()[i])
        result += (fp + fm) * gauss_hermite_detail_weights_3()[i]
        L1 += (abs(fp) + abs(fm)) * gauss_hermite_detail_weights_3()[i]
        i += 1
    if pL1 is not None:
        pL1[0][pL1[1]] = L1
    return result
def gauss_hermite_integrate_5(f, pL1):
    if gauss_hermite_overflowed_5():
        error = gauss_hermite_overflow_error()
        if pL1 is not None:
            pL1[0][pL1[1]] = error
        return error
    non_zero_start = 1
    result = 0.0
    non_zero_start = 0
    L1 = abs(result)
    i = non_zero_start
    while i < len(gauss_hermite_detail_abscissa_4()):
        fp = f(gauss_hermite_detail_abscissa_4()[i])
        fm = f(-gauss_hermite_detail_abscissa_4()[i])
        result += (fp + fm) * gauss_hermite_detail_weights_4()[i]
        L1 += (abs(fp) + abs(fm)) * gauss_hermite_detail_weights_4()[i]
        i += 1
    if pL1 is not None:
        pL1[0][pL1[1]] = L1
    return result

# names of other modules; imported last because the modules refer to each other
from ..tools.compensated_arithmetic import compensated_sum
