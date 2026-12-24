"""Translated from fft/dft.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _cos, _fdiv, _sin

def gsl_dft_complex_forward(data, stride, n, result):
    sign = -1
    status = gsl_dft_complex_transform(data, stride, n, result, sign)
    return status

def gsl_dft_complex_backward(data, stride, n, result):
    sign = 1
    status = gsl_dft_complex_transform(data, stride, n, result, sign)
    return status

def gsl_dft_complex_inverse(data, stride, n, result):
    result_b, result_o = result or _N
    sign = 1
    status = gsl_dft_complex_transform(data, stride, n, result, sign)
    norm = _fdiv(1.0, float(n))
    for i in range(n):
        result_b[result_o + 2 * stride * i] *= norm
        result_b[result_o + (2 * stride * i + 1)] *= norm
    return status

def gsl_dft_complex_transform(data, stride, n, result, sign):
    data_b, data_o = data or _N
    result_b, result_o = result or _N
    d_theta = _fdiv(2.0 * sign * 3.141592653589793, float(n))
    for i in range(n):
        sum_real = 0.0
        sum_imag = 0.0
        exponent = 0
        for j in range(n):
            theta = d_theta * float(exponent)
            w_real = _cos(theta)
            w_imag = _sin(theta)
            data_real = data_b[data_o + 2 * stride * j]
            data_imag = data_b[data_o + (2 * stride * j + 1)]
            sum_real += w_real * data_real - w_imag * data_imag
            sum_imag += w_real * data_imag + w_imag * data_real
            exponent = (exponent + i) % n
        result_b[result_o + 2 * stride * i] = sum_real
        result_b[result_o + (2 * stride * i + 1)] = sum_imag
    return 0
