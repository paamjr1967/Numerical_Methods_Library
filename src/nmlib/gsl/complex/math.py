"""Translated from complex/math.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 Jorma Olavi T�htinen, Brian Gough
Modified for GSL by Brian Gough, 3/2000
GNU General Public License, version 3 or later.
"""
from .._rt import _acos, _acosh, _asin, _atan, _atan2, _atanh, _cos, _cosh, _exp, _fdiv, _hypot, _log, _pow, _sin, _sinh, _sqrt, _tanh

def gsl_complex_polar(r, theta):
    z = [0.0, 0.0]
    z[0] = r * _cos(theta)
    z[1] = r * _sin(theta)
    return z

def gsl_complex_arg(z):
    x = z[0]
    y = z[1]
    if x == 0.0 and y == 0.0:
        return 0.0
    return _atan2(y, x)

def gsl_complex_abs(z):
    return _hypot(z[0], z[1])

def gsl_complex_abs2(z):
    x = z[0]
    y = z[1]
    return x * x + y * y

def gsl_complex_logabs(z):
    xabs = abs(z[0])
    yabs = abs(z[1])
    if xabs >= yabs:
        max_ = xabs
        u = yabs / xabs if xabs else _fdiv(yabs, xabs)
    else:
        max_ = yabs
        u = xabs / yabs if yabs else _fdiv(xabs, yabs)
    return _log(max_) + 0.5 * gsl_log1p(u * u)

def gsl_complex_add(a, b):
    ar = a[0]
    ai = a[1]
    br = b[0]
    bi = b[1]
    z = [0.0, 0.0]
    z[0] = ar + br
    z[1] = ai + bi
    return z

def gsl_complex_add_real(a, x):
    z = [0.0, 0.0]
    z[0] = a[0] + x
    z[1] = a[1]
    return z

def gsl_complex_add_imag(a, y):
    z = [0.0, 0.0]
    z[0] = a[0]
    z[1] = a[1] + y
    return z

def gsl_complex_sub(a, b):
    ar = a[0]
    ai = a[1]
    br = b[0]
    bi = b[1]
    z = [0.0, 0.0]
    z[0] = ar - br
    z[1] = ai - bi
    return z

def gsl_complex_sub_real(a, x):
    z = [0.0, 0.0]
    z[0] = a[0] - x
    z[1] = a[1]
    return z

def gsl_complex_sub_imag(a, y):
    z = [0.0, 0.0]
    z[0] = a[0]
    z[1] = a[1] - y
    return z

def gsl_complex_mul(a, b):
    ar = a[0]
    ai = a[1]
    br = b[0]
    bi = b[1]
    z = [0.0, 0.0]
    z[0] = ar * br - ai * bi
    z[1] = ar * bi + ai * br
    return z

def gsl_complex_mul_real(a, x):
    z = [0.0, 0.0]
    z[0] = x * a[0]
    z[1] = x * a[1]
    return z

def gsl_complex_mul_imag(a, y):
    z = [0.0, 0.0]
    z[0] = -y * a[1]
    z[1] = y * a[0]
    return z

def gsl_complex_div(a, b):
    ar = a[0]
    ai = a[1]
    br = b[0]
    bi = b[1]
    s = _fdiv(1.0, gsl_complex_abs(b))
    sbr = s * br
    sbi = s * bi
    zr = (ar * sbr + ai * sbi) * s
    zi = (ai * sbr - ar * sbi) * s
    z = [0.0, 0.0]
    z[0] = zr
    z[1] = zi
    return z

def gsl_complex_div_real(a, x):
    z = [0.0, 0.0]
    z[0] = a[0] / x if x else _fdiv(a[0], x)
    z[1] = a[1] / x if x else _fdiv(a[1], x)
    return z

def gsl_complex_div_imag(a, y):
    z = [0.0, 0.0]
    z[0] = a[1] / y if y else _fdiv(a[1], y)
    z[1] = -a[0] / y if y else _fdiv(-a[0], y)
    return z

def gsl_complex_conjugate(a):
    z = [0.0, 0.0]
    z[0] = a[0]
    z[1] = -a[1]
    return z

def gsl_complex_negative(a):
    z = [0.0, 0.0]
    z[0] = -a[0]
    z[1] = -a[1]
    return z

def gsl_complex_inverse(a):
    s = _fdiv(1.0, gsl_complex_abs(a))
    z = [0.0, 0.0]
    z[0] = a[0] * s * s
    z[1] = -(a[1] * s) * s
    return z

def gsl_complex_sqrt(a):
    z = [0.0, 0.0]
    if a[0] == 0.0 and a[1] == 0.0:
        z[0] = 0.0
        z[1] = 0.0
    else:
        x = abs(a[0])
        y = abs(a[1])
        if x >= y:
            t = y / x if x else _fdiv(y, x)
            w = _sqrt(x) * _sqrt(0.5 * (1.0 + _sqrt(1.0 + t * t)))
        else:
            t = x / y if y else _fdiv(x, y)
            w = _sqrt(y) * _sqrt(0.5 * (t + _sqrt(1.0 + t * t)))
        if a[0] >= 0.0:
            ai = a[1]
            z[0] = w
            z[1] = _fdiv(ai, 2.0 * w)
        else:
            ai = a[1]
            vi = w if ai >= 0.0 else -w
            z[0] = _fdiv(ai, 2.0 * vi)
            z[1] = vi
    return z

def gsl_complex_sqrt_real(x):
    z = [0.0, 0.0]
    if x >= 0.0:
        z[0] = _sqrt(x)
        z[1] = 0.0
    else:
        z[0] = 0.0
        z[1] = _sqrt(-x)
    return z

def gsl_complex_exp(a):
    rho = _exp(a[0])
    theta = a[1]
    z = [0.0, 0.0]
    z[0] = rho * _cos(theta)
    z[1] = rho * _sin(theta)
    return z

def gsl_complex_pow(a, b):
    z = [0.0, 0.0]
    if a[0] == 0.0 and a[1] == 0.0:
        if b[0] == 0.0 and b[1] == 0.0:
            z[0] = 1.0
            z[1] = 0.0
        else:
            z[0] = 0.0
            z[1] = 0.0
    elif b[0] == 1.0 and b[1] == 0.0:
        return a
    elif b[0] == -1.0 and b[1] == 0.0:
        return gsl_complex_inverse(a)
    else:
        logr = gsl_complex_logabs(a)
        theta = gsl_complex_arg(a)
        br = b[0]
        bi = b[1]
        rho = _exp(logr * br - bi * theta)
        beta = theta * br + bi * logr
        z[0] = rho * _cos(beta)
        z[1] = rho * _sin(beta)
    return z

def gsl_complex_pow_real(a, b):
    z = [0.0, 0.0]
    if a[0] == 0.0 and a[1] == 0.0:
        if b == 0.0:
            z[0] = 1.0
            z[1] = 0.0
        else:
            z[0] = 0.0
            z[1] = 0.0
    else:
        logr = gsl_complex_logabs(a)
        theta = gsl_complex_arg(a)
        rho = _exp(logr * b)
        beta = theta * b
        z[0] = rho * _cos(beta)
        z[1] = rho * _sin(beta)
    return z

def gsl_complex_log(a):
    logr = gsl_complex_logabs(a)
    theta = gsl_complex_arg(a)
    z = [0.0, 0.0]
    z[0] = logr
    z[1] = theta
    return z

def gsl_complex_log10(a):
    return gsl_complex_mul_real(gsl_complex_log(a), _fdiv(1.0, _log(10.0)))

def gsl_complex_log_b(a, b):
    return gsl_complex_div(gsl_complex_log(a), gsl_complex_log(b))

def gsl_complex_sin(a):
    R = a[0]
    I = a[1]
    z = [0.0, 0.0]
    if I == 0.0:
        z[0] = _sin(R)
        z[1] = 0.0
    else:
        z[0] = _sin(R) * _cosh(I)
        z[1] = _cos(R) * _sinh(I)
    return z

def gsl_complex_cos(a):
    R = a[0]
    I = a[1]
    z = [0.0, 0.0]
    if I == 0.0:
        z[0] = _cos(R)
        z[1] = 0.0
    else:
        z[0] = _cos(R) * _cosh(I)
        z[1] = _sin(R) * _sinh(-I)
    return z

def gsl_complex_tan(a):
    R = a[0]
    I = a[1]
    z = [0.0, 0.0]
    if abs(I) < 1.0:
        D = _pow(_cos(R), 2.0) + _pow(_sinh(I), 2.0)
        z[0] = 0.5 * _sin(2.0 * R) / D if D else _fdiv(0.5 * _sin(2.0 * R), D)
        z[1] = 0.5 * _sinh(2.0 * I) / D if D else _fdiv(0.5 * _sinh(2.0 * I), D)
    else:
        D = _pow(_cos(R), 2.0) + _pow(_sinh(I), 2.0)
        F = 1.0 + _pow(_fdiv(_cos(R), _sinh(I)), 2.0)
        z[0] = 0.5 * _sin(2.0 * R) / D if D else _fdiv(0.5 * _sin(2.0 * R), D)
        z[1] = _fdiv(1.0, _tanh(I) * F)
    return z

def gsl_complex_sec(a):
    z = gsl_complex_cos(a)
    return gsl_complex_inverse(z)

def gsl_complex_csc(a):
    z = gsl_complex_sin(a)
    return gsl_complex_inverse(z)

def gsl_complex_cot(a):
    z = gsl_complex_tan(a)
    return gsl_complex_inverse(z)

def gsl_complex_arcsin(a):
    R = a[0]
    I = a[1]
    z = [0.0, 0.0]
    if I == 0.0:
        z[:] = gsl_complex_arcsin_real(R)
    else:
        x = abs(R)
        y = abs(I)
        r = _hypot(x + 1.0, y)
        s = _hypot(x - 1.0, y)
        A = 0.5 * (r + s)
        B = x / A if A else _fdiv(x, A)
        y2 = y * y
        A_crossover = 1.5
        B_crossover = 0.6417
        if B <= B_crossover:
            real = _asin(B)
        elif x <= 1.0:
            D = 0.5 * (A + x) * (_fdiv(y2, r + x + 1.0) + (s + (1.0 - x)))
            real = _atan(_fdiv(x, _sqrt(D)))
        else:
            Apx = A + x
            D = 0.5 * (_fdiv(Apx, r + x + 1.0) + _fdiv(Apx, s + (x - 1.0)))
            real = _atan(_fdiv(x, y * _sqrt(D)))
        if A <= A_crossover:
            if x < 1.0:
                Am1 = 0.5 * (_fdiv(y2, r + (x + 1.0)) + _fdiv(y2, s + (1.0 - x)))
            else:
                Am1 = 0.5 * (_fdiv(y2, r + (x + 1.0)) + (s + (x - 1.0)))
            imag = gsl_log1p(Am1 + _sqrt(Am1 * (A + 1.0)))
        else:
            imag = _log(A + _sqrt(A * A - 1.0))
        z[0] = real if R >= 0.0 else -real
        z[1] = imag if I >= 0.0 else -imag
    return z

def gsl_complex_arcsin_real(a):
    z = [0.0, 0.0]
    if abs(a) <= 1.0:
        z[0] = _asin(a)
        z[1] = 0.0
    elif a < 0.0:
        z[0] = -1.5707963267948966
        z[1] = _acosh(-a)
    else:
        z[0] = 1.5707963267948966
        z[1] = -_acosh(a)
    return z

def gsl_complex_arccos(a):
    R = a[0]
    I = a[1]
    z = [0.0, 0.0]
    if I == 0.0:
        z[:] = gsl_complex_arccos_real(R)
    else:
        x = abs(R)
        y = abs(I)
        r = _hypot(x + 1.0, y)
        s = _hypot(x - 1.0, y)
        A = 0.5 * (r + s)
        B = x / A if A else _fdiv(x, A)
        y2 = y * y
        A_crossover = 1.5
        B_crossover = 0.6417
        if B <= B_crossover:
            real = _acos(B)
        elif x <= 1.0:
            D = 0.5 * (A + x) * (_fdiv(y2, r + x + 1.0) + (s + (1.0 - x)))
            real = _atan(_sqrt(D) / x if x else _fdiv(_sqrt(D), x))
        else:
            Apx = A + x
            D = 0.5 * (_fdiv(Apx, r + x + 1.0) + _fdiv(Apx, s + (x - 1.0)))
            real = _atan(y * _sqrt(D) / x if x else _fdiv(y * _sqrt(D), x))
        if A <= A_crossover:
            if x < 1.0:
                Am1 = 0.5 * (_fdiv(y2, r + (x + 1.0)) + _fdiv(y2, s + (1.0 - x)))
            else:
                Am1 = 0.5 * (_fdiv(y2, r + (x + 1.0)) + (s + (x - 1.0)))
            imag = gsl_log1p(Am1 + _sqrt(Am1 * (A + 1.0)))
        else:
            imag = _log(A + _sqrt(A * A - 1.0))
        z[0] = real if R >= 0.0 else 3.141592653589793 - real
        z[1] = -imag if I >= 0.0 else imag
    return z

def gsl_complex_arccos_real(a):
    z = [0.0, 0.0]
    if abs(a) <= 1.0:
        z[0] = _acos(a)
        z[1] = 0.0
    elif a < 0.0:
        z[0] = 3.141592653589793
        z[1] = -_acosh(-a)
    else:
        z[0] = 0.0
        z[1] = _acosh(a)
    return z

def gsl_complex_arctan(a):
    R = a[0]
    I = a[1]
    z = [0.0, 0.0]
    if I == 0.0:
        z[0] = _atan(R)
        z[1] = 0.0
    else:
        r = _hypot(R, I)
        u = _fdiv(2.0 * I, 1.0 + r * r)
        if abs(u) < 0.1:
            imag = 0.25 * (gsl_log1p(u) - gsl_log1p(-u))
        else:
            A = _hypot(R, I + 1.0)
            B = _hypot(R, I - 1.0)
            imag = 0.5 * _log(A / B if B else _fdiv(A, B))
        if R == 0.0:
            if I > 1.0:
                z[0] = 1.5707963267948966
                z[1] = imag
            elif I < -1.0:
                z[0] = -1.5707963267948966
                z[1] = imag
            else:
                z[0] = 0.0
                z[1] = imag
        else:
            z[0] = 0.5 * _atan2(2.0 * R, (1.0 + r) * (1.0 - r))
            z[1] = imag
    return z

def gsl_complex_arcsec(a):
    z = gsl_complex_inverse(a)
    return gsl_complex_arccos(z)

def gsl_complex_arcsec_real(a):
    z = [0.0, 0.0]
    if a <= -1.0 or a >= 1.0:
        z[0] = _acos(1.0 / a if a else _fdiv(1.0, a))
        z[1] = 0.0
    elif a >= 0.0:
        z[0] = 0.0
        z[1] = _acosh(1.0 / a if a else _fdiv(1.0, a))
    else:
        z[0] = 3.141592653589793
        z[1] = -_acosh(-1.0 / a if a else _fdiv(-1.0, a))
    return z

def gsl_complex_arccsc(a):
    z = gsl_complex_inverse(a)
    return gsl_complex_arcsin(z)

def gsl_complex_arccsc_real(a):
    z = [0.0, 0.0]
    if a <= -1.0 or a >= 1.0:
        z[0] = _asin(1.0 / a if a else _fdiv(1.0, a))
        z[1] = 0.0
    elif a >= 0.0:
        z[0] = 1.5707963267948966
        z[1] = -_acosh(1.0 / a if a else _fdiv(1.0, a))
    else:
        z[0] = -1.5707963267948966
        z[1] = _acosh(-1.0 / a if a else _fdiv(-1.0, a))
    return z

def gsl_complex_arccot(a):
    z = [0.0, 0.0]
    if a[0] == 0.0 and a[1] == 0.0:
        z[0] = 1.5707963267948966
        z[1] = 0.0
    else:
        z[:] = gsl_complex_inverse(a)
        z[:] = gsl_complex_arctan(z)
    return z

def gsl_complex_sinh(a):
    R = a[0]
    I = a[1]
    z = [0.0, 0.0]
    z[0] = _sinh(R) * _cos(I)
    z[1] = _cosh(R) * _sin(I)
    return z

def gsl_complex_cosh(a):
    R = a[0]
    I = a[1]
    z = [0.0, 0.0]
    z[0] = _cosh(R) * _cos(I)
    z[1] = _sinh(R) * _sin(I)
    return z

def gsl_complex_tanh(a):
    R = a[0]
    I = a[1]
    z = [0.0, 0.0]
    if abs(R) < 1.0:
        D = _pow(_cos(I), 2.0) + _pow(_sinh(R), 2.0)
        z[0] = _sinh(R) * _cosh(R) / D if D else _fdiv(_sinh(R) * _cosh(R), D)
        z[1] = 0.5 * _sin(2.0 * I) / D if D else _fdiv(0.5 * _sin(2.0 * I), D)
    else:
        D = _pow(_cos(I), 2.0) + _pow(_sinh(R), 2.0)
        F = 1.0 + _pow(_fdiv(_cos(I), _sinh(R)), 2.0)
        z[0] = _fdiv(1.0, _tanh(R) * F)
        z[1] = 0.5 * _sin(2.0 * I) / D if D else _fdiv(0.5 * _sin(2.0 * I), D)
    return z

def gsl_complex_sech(a):
    z = gsl_complex_cosh(a)
    return gsl_complex_inverse(z)

def gsl_complex_csch(a):
    z = gsl_complex_sinh(a)
    return gsl_complex_inverse(z)

def gsl_complex_coth(a):
    z = gsl_complex_tanh(a)
    return gsl_complex_inverse(z)

def gsl_complex_arcsinh(a):
    z = gsl_complex_mul_imag(a, 1.0)
    z = gsl_complex_arcsin(z)
    z = gsl_complex_mul_imag(z, -1.0)
    return z

def gsl_complex_arccosh(a):
    z = gsl_complex_arccos(a)
    u = abs(z[0])
    v = abs(z[1])
    z[0] = v
    z[1] = -u if a[1] < 0.0 else u
    return z

def gsl_complex_arccosh_real(a):
    z = [0.0, 0.0]
    if a >= 1.0:
        z[0] = _acosh(a)
        z[1] = 0.0
    elif a >= -1.0:
        z[0] = 0.0
        z[1] = _acos(a)
    else:
        z[0] = _acosh(-a)
        z[1] = 3.141592653589793
    return z

def gsl_complex_arctanh(a):
    if a[1] == 0.0:
        return gsl_complex_arctanh_real(a[0])
    else:
        z = gsl_complex_mul_imag(a, 1.0)
        z = gsl_complex_arctan(z)
        z = gsl_complex_mul_imag(z, -1.0)
        return z

def gsl_complex_arctanh_real(a):
    z = [0.0, 0.0]
    if a > -1.0 and a < 1.0:
        z[0] = _atanh(a)
        z[1] = 0.0
    else:
        z[0] = _atanh(1.0 / a if a else _fdiv(1.0, a))
        z[1] = 1.5707963267948966 if a < 0.0 else -1.5707963267948966
    return z

def gsl_complex_arcsech(a):
    t = gsl_complex_inverse(a)
    return gsl_complex_arccosh(t)

def gsl_complex_arccsch(a):
    t = gsl_complex_inverse(a)
    return gsl_complex_arcsinh(t)

def gsl_complex_arccoth(a):
    t = gsl_complex_inverse(a)
    return gsl_complex_arctanh(t)
from ..sys.log1p import gsl_log1p
