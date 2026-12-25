"""fourier_transform_daubechies

Copyright Nick Thompson, Matt Borland, 2023

Translated from boost/math/special_functions/fourier_transform_daubechies.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def ft_daubechies_scaling_polynomial_coefficients():
    return [1.3660254037844386, -0.36602540378443865]
def ft_daubechies_scaling_polynomial_coefficients_2():
    return [1.8818688311366547, -1.0811388300841898, 0.19926999894753494]
def ft_daubechies_scaling_polynomial_coefficients_3():
    return [2.606427424410387, -2.3381439769069163, 0.8516124671394212, -0.11989591464289177]
def ft_daubechies_scaling_polynomial_coefficients_4():
    return [3.6227037213369337, -4.450421923404216, 2.4143035117988925, -0.6620641567566968, 0.07547884702508595]
def ft_daubechies_scaling_polynomial_coefficients_5():
    return [5.047757824092845, -7.902424894149531, 5.69062231972012, -2.2959146541735276, 0.5087124862893733, -0.04875308177928021]
def ft_daubechies_scaling_polynomial_coefficients_6():
    return [9.850319629843517, -22.16674940326015, 23.827272845214427, -15.606582591601907, 6.639239437612383, -1.8146283070449807, 0.2923939586924871, -0.021265569455772848]
def ft_daubechies_scaling_polynomial_coefficients_7():
    return [19.311184687227584, -56.857289281828855, 81.30401849411822, -73.30673703057023, 45.502991357789256, -20.004893812295826, 6.186743723987114, -1.2902223534665564, 0.16380852384056876, -0.00960430880128021]
def fourier_transform_daubechies_scaling(omega):
    if omega == 0.0:
        return complex(0.3989422804014327)
    if abs(omega) >= _sqrt(1.7976931348623157e+308):
        return complex(0.0)
    lxi = ft_daubechies_scaling_polynomial_coefficients()
    xi = (-omega)/2.0
    phi = complex(0.3989422804014327)
    while True:
        arg = complex(0.0, xi)
        z = _cexp(arg)
        phi = phi * evaluate_polynomial_estrin_2(lxi, z)
        xi = xi/2.0
        if not abs(xi) > 2.220446049250313e-16: break
    arg2 = complex(0.0, omega)
    prefactor = _cdiv(1.0 - _cexp(-arg2), arg2)
    return phi * _cpow(prefactor, 2)
def fourier_transform_daubechies_scaling_2(omega):
    if omega == 0.0:
        return complex(0.3989422804014327)
    if abs(omega) >= _sqrt(1.7976931348623157e+308):
        return complex(0.0)
    lxi = ft_daubechies_scaling_polynomial_coefficients_2()
    xi = (-omega)/2.0
    phi = complex(0.3989422804014327)
    while True:
        arg = complex(0.0, xi)
        z = _cexp(arg)
        phi = phi * evaluate_polynomial_estrin_3(lxi, z)
        xi = xi/2.0
        if not abs(xi) > 2.220446049250313e-16: break
    arg2 = complex(0.0, omega)
    prefactor = _cdiv(1.0 - _cexp(-arg2), arg2)
    return phi * _cpow(prefactor, 3)
def fourier_transform_daubechies_scaling_3(omega):
    if omega == 0.0:
        return complex(0.3989422804014327)
    if abs(omega) >= _sqrt(1.7976931348623157e+308):
        return complex(0.0)
    lxi = ft_daubechies_scaling_polynomial_coefficients_3()
    xi = (-omega)/2.0
    phi = complex(0.3989422804014327)
    while True:
        arg = complex(0.0, xi)
        z = _cexp(arg)
        phi = phi * evaluate_polynomial_estrin_3(lxi, z)
        xi = xi/2.0
        if not abs(xi) > 2.220446049250313e-16: break
    arg2 = complex(0.0, omega)
    prefactor = _cdiv(1.0 - _cexp(-arg2), arg2)
    return phi * _cpow(prefactor, 4)
def fourier_transform_daubechies_scaling_4(omega):
    if omega == 0.0:
        return complex(0.3989422804014327)
    if abs(omega) >= _sqrt(1.7976931348623157e+308):
        return complex(0.0)
    lxi = ft_daubechies_scaling_polynomial_coefficients_4()
    xi = (-omega)/2.0
    phi = complex(0.3989422804014327)
    while True:
        arg = complex(0.0, xi)
        z = _cexp(arg)
        phi = phi * evaluate_polynomial_estrin_4(lxi, z)
        xi = xi/2.0
        if not abs(xi) > 2.220446049250313e-16: break
    arg2 = complex(0.0, omega)
    prefactor = _cdiv(1.0 - _cexp(-arg2), arg2)
    return phi * _cpow(prefactor, 5)
def fourier_transform_daubechies_scaling_5(omega):
    if omega == 0.0:
        return complex(0.3989422804014327)
    if abs(omega) >= _sqrt(1.7976931348623157e+308):
        return complex(0.0)
    lxi = ft_daubechies_scaling_polynomial_coefficients_5()
    xi = (-omega)/2.0
    phi = complex(0.3989422804014327)
    while True:
        arg = complex(0.0, xi)
        z = _cexp(arg)
        phi = phi * evaluate_polynomial_estrin_4(lxi, z)
        xi = xi/2.0
        if not abs(xi) > 2.220446049250313e-16: break
    arg2 = complex(0.0, omega)
    prefactor = _cdiv(1.0 - _cexp(-arg2), arg2)
    return phi * _cpow(prefactor, 6)
def fourier_transform_daubechies_scaling_6(omega):
    if omega == 0.0:
        return complex(0.3989422804014327)
    if abs(omega) >= _sqrt(1.7976931348623157e+308):
        return complex(0.0)
    lxi = ft_daubechies_scaling_polynomial_coefficients_6()
    xi = (-omega)/2.0
    phi = complex(0.3989422804014327)
    while True:
        arg = complex(0.0, xi)
        z = _cexp(arg)
        phi = phi * evaluate_polynomial_estrin_5(lxi, z)
        xi = xi/2.0
        if not abs(xi) > 2.220446049250313e-16: break
    arg2 = complex(0.0, omega)
    prefactor = _cdiv(1.0 - _cexp(-arg2), arg2)
    return phi * _cpow(prefactor, 8)
def fourier_transform_daubechies_scaling_7(omega):
    if omega == 0.0:
        return complex(0.3989422804014327)
    if abs(omega) >= _sqrt(1.7976931348623157e+308):
        return complex(0.0)
    lxi = ft_daubechies_scaling_polynomial_coefficients_7()
    xi = (-omega)/2.0
    phi = complex(0.3989422804014327)
    while True:
        arg = complex(0.0, xi)
        z = _cexp(arg)
        phi = phi * evaluate_polynomial_estrin_6(lxi, z)
        xi = xi/2.0
        if not abs(xi) > 2.220446049250313e-16: break
    arg2 = complex(0.0, omega)
    prefactor = _cdiv(1.0 - _cexp(-arg2), arg2)
    return phi * _cpow(prefactor, 10)
def fourier_transform_daubechies_wavelet(omega):
    Fphi = fourier_transform_daubechies_scaling(omega/2.0)
    phase = -_cexp(complex(0.0, (-omega)/2.0))
    z = phase
    lxi = ft_daubechies_scaling_polynomial_coefficients()
    m0 = _cpow(_cdiv(1.0 + z, 2.0), 2) * evaluate_polynomial_estrin_2(lxi, z)
    return Fphi * _conj(m0) * phase
def fourier_transform_daubechies_wavelet_2(omega):
    Fphi = fourier_transform_daubechies_scaling_2(omega/2.0)
    phase = -_cexp(complex(0.0, (-omega)/2.0))
    z = phase
    lxi = ft_daubechies_scaling_polynomial_coefficients_2()
    m0 = _cpow(_cdiv(1.0 + z, 2.0), 3) * evaluate_polynomial_estrin_3(lxi, z)
    return Fphi * _conj(m0) * phase
def fourier_transform_daubechies_wavelet_3(omega):
    Fphi = fourier_transform_daubechies_scaling_3(omega/2.0)
    phase = -_cexp(complex(0.0, (-omega)/2.0))
    z = phase
    lxi = ft_daubechies_scaling_polynomial_coefficients_3()
    m0 = _cpow(_cdiv(1.0 + z, 2.0), 4) * evaluate_polynomial_estrin_3(lxi, z)
    return Fphi * _conj(m0) * phase
def fourier_transform_daubechies_wavelet_4(omega):
    Fphi = fourier_transform_daubechies_scaling_4(omega/2.0)
    phase = -_cexp(complex(0.0, (-omega)/2.0))
    z = phase
    lxi = ft_daubechies_scaling_polynomial_coefficients_4()
    m0 = _cpow(_cdiv(1.0 + z, 2.0), 5) * evaluate_polynomial_estrin_4(lxi, z)
    return Fphi * _conj(m0) * phase
def fourier_transform_daubechies_wavelet_5(omega):
    Fphi = fourier_transform_daubechies_scaling_5(omega/2.0)
    phase = -_cexp(complex(0.0, (-omega)/2.0))
    z = phase
    lxi = ft_daubechies_scaling_polynomial_coefficients_5()
    m0 = _cpow(_cdiv(1.0 + z, 2.0), 6) * evaluate_polynomial_estrin_4(lxi, z)
    return Fphi * _conj(m0) * phase
def fourier_transform_daubechies_wavelet_6(omega):
    Fphi = fourier_transform_daubechies_scaling_6(omega/2.0)
    phase = -_cexp(complex(0.0, (-omega)/2.0))
    z = phase
    lxi = ft_daubechies_scaling_polynomial_coefficients_6()
    m0 = _cpow(_cdiv(1.0 + z, 2.0), 8) * evaluate_polynomial_estrin_5(lxi, z)
    return Fphi * _conj(m0) * phase
def fourier_transform_daubechies_wavelet_7(omega):
    Fphi = fourier_transform_daubechies_scaling_7(omega/2.0)
    phase = -_cexp(complex(0.0, (-omega)/2.0))
    z = phase
    lxi = ft_daubechies_scaling_polynomial_coefficients_7()
    m0 = _cpow(_cdiv(1.0 + z, 2.0), 10) * evaluate_polynomial_estrin_6(lxi, z)
    return Fphi * _conj(m0) * phase

# names of other modules; imported last because the modules refer to each other
from ..tools.estrin import evaluate_polynomial_estrin_2, evaluate_polynomial_estrin_3, evaluate_polynomial_estrin_4, evaluate_polynomial_estrin_5, evaluate_polynomial_estrin_6
