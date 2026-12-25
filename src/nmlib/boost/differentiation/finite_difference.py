"""finite_difference

(C) Copyright Nick Thompson 2018.

Translated from boost/math/differentiation/finite_difference.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def make_xph_representable(x, h):
    temp = x + h
    h = temp - x
    if h == 0.0:
        h = nextafter_2(x, 1.7976931348623157e+308) - x
    return h
def complex_step_derivative(f, x):
    step = 2.220446049250313e-16
    inv_step = 4503599627370496.0
    return f(complex(x, 2.220446049250313e-16)).imag * 4503599627370496.0
def finite_difference_derivative(f, x, error):
    eps = 2.220446049250313e-16
    h = 2.0 * _sqrt(2.220446049250313e-16)
    h = make_xph_representable(x, h)
    yh = f(x + h)
    y0 = f(x)
    diff = yh - y0
    if error is not None:
        ym = f(x - h)
        ypph = _div(abs(yh - 2.0 * y0 + ym), h)
        error[0][error[1]] = ypph/2.0 + _div((abs(yh) + abs(y0)) * 2.220446049250313e-16, h)
    return _div(diff, h)
def finite_difference_derivative_2(f, x, error):
    eps = 2.220446049250313e-16
    h = _pow(6.661338147750939e-16, 0.3333333333333333)
    h = make_xph_representable(x, h)
    yh = f(x + h)
    ymh = f(x - h)
    diff = yh - ymh
    if error is not None:
        yth = f(x + 2.0 * h)
        ymth = f(x - 2.0 * h)
        error[0][error[1]] = _div(2.220446049250313e-16 * (abs(yh) + abs(ymh)), 2.0 * h) + _div(abs((yth - ymth)/2.0 - diff), 6.0 * h)
    return _div(diff, 2.0 * h)
def finite_difference_derivative_3(f, x, error):
    eps = 2.220446049250313e-16
    h = _pow(2.4980018054066022e-15, 0.2)
    h = make_xph_representable(x, h)
    ymth = f(x - 2.0 * h)
    yth = f(x + 2.0 * h)
    yh = f(x + h)
    ymh = f(x - h)
    y2 = ymth - yth
    y1 = yh - ymh
    if error is not None:
        y_three_h = f(x + 3.0 * h)
        y_m_three_h = f(x - 3.0 * h)
        error[0][error[1]] = _div(abs((y_three_h - y_m_three_h)/2.0 + 2.0 * (ymth - yth) + (5.0 * (yh - ymh))/2.0), 30.0 * h)
        error[0][error[1]] += _div(2.220446049250313e-16 * (abs(yth) + abs(ymth) + 8.0 * (abs(ymh) + abs(yh))), 12.0 * h)
    return _div(y2 + 8.0 * y1, 12.0 * h)
def finite_difference_derivative_4(f, x, error):
    eps = 2.220446049250313e-16
    h = _pow(1.32169407693471e-18, 0.14285714285714285)
    h = make_xph_representable(x, h)
    yh = f(x + h)
    ymh = f(x - h)
    y1 = yh - ymh
    y2 = f(x - 2.0 * h) - f(x + 2.0 * h)
    y3 = f(x + 3.0 * h) - f(x - 3.0 * h)
    if error is not None:
        y7 = (f(x + 4.0 * h) - f(x - 4.0 * h) - 6.0 * y3 - 14.0 * y1 - 14.0 * y2)/2.0
        error[0][error[1]] = _div(abs(y7), 140.0 * h) + _div(5.0 * (abs(yh) + abs(ymh)) * 2.220446049250313e-16, h)
    return _div(y3 + 9.0 * y2 + 45.0 * y1, 60.0 * h)
def finite_difference_derivative_5(f, x, error):
    eps = 2.220446049250313e-16
    h = _pow(1.224020884649235e-13, 0.1111111111111111)
    h = make_xph_representable(x, h)
    yh = f(x + h)
    ymh = f(x - h)
    y1 = yh - ymh
    y2 = f(x - 2.0 * h) - f(x + 2.0 * h)
    y3 = f(x + 3.0 * h) - f(x - 3.0 * h)
    y4 = f(x - 4.0 * h) - f(x + 4.0 * h)
    tmp1 = (3.0 * y4)/8.0 + 4.0 * y3
    tmp2 = 21.0 * y2 + 84.0 * y1
    if error is not None:
        f9 = (f(x + 5.0 * h) - f(x - 5.0 * h))/2.0 + 4.0 * y4 + (27.0 * y3)/2.0 + 24.0 * y2 + 21.0 * y1
        error[0][error[1]] = _div(abs(f9), 630.0 * h) + _div(7.0 * (abs(yh) + abs(ymh)) * 2.220446049250313e-16, h)
    return _div(tmp1 + tmp2, 105.0 * h)
def finite_difference_derivative_6(f, x, error):
    return finite_difference_derivative_4(f, x, error)
def finite_difference_derivative_7(f, x, error):
    return finite_difference_derivative(f, x, error)
def finite_difference_derivative_8(f, x, error):
    return finite_difference_derivative_2(f, x, error)
def finite_difference_derivative_9(f, x, error):
    return finite_difference_derivative_3(f, x, error)
def finite_difference_derivative_10(f, x, error):
    return finite_difference_derivative_5(f, x, error)

# names of other modules; imported last because the modules refer to each other
from ..special_functions.next import nextafter_2
