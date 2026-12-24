"""Translated from fft/signals.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _cos, _fdiv, _sin
_urand_x = 1

def urand():
    global _urand_x
    _urand_x = 1103515245 * _urand_x + 12345 & 18446744073709551615 & 2147483647
    return _urand_x / 2147483648.0

def fft_signal_complex_pulse(k, n, stride, z_real, z_imag, data, fft):
    data_b, data_o = data or _N
    fft_b, fft_o = fft or _N
    if n == 0:
        gsl_error('length n must be positive integer', 1)
        return 1
    for j in range(n):
        data_b[data_o + 2 * stride * j] = 0.0
        data_b[data_o + (2 * stride * j + 1)] = 0.0
    data_b[data_o + 2 * stride * (k % n)] = z_real
    data_b[data_o + (2 * stride * (k % n) + 1)] = z_imag
    for j in range(n):
        arg = _fdiv(-6.283185307179586 * float(j * k % n), float(n))
        w_real = _cos(arg)
        w_imag = _sin(arg)
        fft_b[fft_o + 2 * stride * j] = w_real * z_real - w_imag * z_imag
        fft_b[fft_o + (2 * stride * j + 1)] = w_real * z_imag + w_imag * z_real
    return 0

def fft_signal_complex_constant(n, stride, z_real, z_imag, data, fft):
    data_b, data_o = data or _N
    fft_b, fft_o = fft or _N
    if n == 0:
        gsl_error('length n must be positive integer', 1)
        return 1
    for j in range(n):
        data_b[data_o + 2 * stride * j] = z_real
        data_b[data_o + (2 * stride * j + 1)] = z_imag
    for j in range(n):
        fft_b[fft_o + 2 * stride * j] = 0.0
        fft_b[fft_o + (2 * stride * j + 1)] = 0.0
    fft_b[fft_o + 2 * stride * 0] = float(n) * z_real
    fft_b[fft_o + (2 * stride * 0 + 1)] = float(n) * z_imag
    return 0

def fft_signal_complex_exp(k, n, stride, z_real, z_imag, data, fft):
    data_b, data_o = data or _N
    fft_b, fft_o = fft or _N
    if n == 0:
        gsl_error('length n must be positive integer', 1)
        return 1
    for j in range(n):
        arg = _fdiv(6.283185307179586 * float((j * k & 18446744073709551615) % n), float(n))
        w_real = _cos(arg)
        w_imag = _sin(arg)
        data_b[data_o + 2 * stride * j] = w_real * z_real - w_imag * z_imag
        data_b[data_o + (2 * stride * j + 1)] = w_real * z_imag + w_imag * z_real
    for j in range(n):
        fft_b[fft_o + 2 * stride * j] = 0.0
        fft_b[fft_o + (2 * stride * j + 1)] = 0.0
    if k <= 0:
        freq = (n - k & 18446744073709551615) % n
    else:
        freq = (k & 18446744073709551615) % n
    fft_b[fft_o + 2 * stride * freq] = float(n) * z_real
    fft_b[fft_o + (2 * stride * freq + 1)] = float(n) * z_imag
    return 0

def fft_signal_complex_exppair(k1, k2, n, stride, z1_real, z1_imag, z2_real, z2_imag, data, fft):
    data_b, data_o = data or _N
    fft_b, fft_o = fft or _N
    if n == 0:
        gsl_error('length n must be positive integer', 1)
        return 1
    for j in range(n):
        arg1 = _fdiv(6.283185307179586 * float((j * k1 & 18446744073709551615) % n), float(n))
        w1_real = _cos(arg1)
        w1_imag = _sin(arg1)
        arg2 = _fdiv(6.283185307179586 * float((j * k2 & 18446744073709551615) % n), float(n))
        w2_real = _cos(arg2)
        w2_imag = _sin(arg2)
        data_b[data_o + 2 * stride * j] = w1_real * z1_real - w1_imag * z1_imag
        data_b[data_o + (2 * stride * j + 1)] = w1_real * z1_imag + w1_imag * z1_real
        data_b[data_o + 2 * stride * j] += w2_real * z2_real - w2_imag * z2_imag
        data_b[data_o + (2 * stride * j + 1)] += w2_real * z2_imag + w2_imag * z2_real
    for j in range(n):
        fft_b[fft_o + 2 * stride * j] = 0.0
        fft_b[fft_o + (2 * stride * j + 1)] = 0.0
    if k1 <= 0:
        freq1 = (n - k1 & 18446744073709551615) % n
    else:
        freq1 = (k1 & 18446744073709551615) % n
    if k2 <= 0:
        freq2 = (n - k2 & 18446744073709551615) % n
    else:
        freq2 = (k2 & 18446744073709551615) % n
    fft_b[fft_o + 2 * stride * freq1] += float(n) * z1_real
    fft_b[fft_o + (2 * stride * freq1 + 1)] += float(n) * z1_imag
    fft_b[fft_o + 2 * stride * freq2] += float(n) * z2_real
    fft_b[fft_o + (2 * stride * freq2 + 1)] += float(n) * z2_imag
    return 0

def fft_signal_complex_noise(n, stride, data, fft):
    data_b, data_o = data or _N
    if n == 0:
        gsl_error('length n must be positive integer', 1)
        return 1
    for i in range(n):
        data_b[data_o + 2 * stride * i] = urand()
        data_b[data_o + (2 * stride * i + 1)] = urand()
    status = gsl_dft_complex_forward(data, stride, n, fft)
    return status

def fft_signal_real_noise(n, stride, data, fft):
    data_b, data_o = data or _N
    if n == 0:
        gsl_error('length n must be positive integer', 1)
        return 1
    for i in range(n):
        data_b[data_o + 2 * stride * i] = urand()
        data_b[data_o + (2 * stride * i + 1)] = 0.0
    status = gsl_dft_complex_forward(data, stride, n, fft)
    return status
from ..fft.dft import gsl_dft_complex_forward
from .._err import gsl_error
