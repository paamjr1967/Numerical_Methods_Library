"""gauss

Copyright John Maddock 2015.

Translated from boost/math/quadrature/gauss.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isfinite, _isnan

_function_44 = None
def function_44():
    global _function_44
    if _function_44 is None:
        _function_44 = 'boost::math::quadrature::gauss<%1%>::integrate(f, %1%, %1%)'
    return _function_44
data = [0.4179591836734694, 0.3818300505051189, 0.27970539148927664, 0.1294849661688697]
data_2 = [0.0, 0.4058451513773972, 0.7415311855993945, 0.9491079123427585]
data_3 = [0.29552422471475287, 0.26926671930999635, 0.21908636251598204, 0.1494513491505806, 0.06667134430868814]
data_4 = [0.14887433898163122, 0.4333953941292472, 0.6794095682990244, 0.8650633666889845, 0.9739065285171717]
data_5 = [0.2025782419255613, 0.19843148532711158, 0.1861610000155622, 0.16626920581699392, 0.13957067792615432, 0.10715922046717194, 0.07036604748810812, 0.03075324199611727]
data_6 = [0.0, 0.20119409399743451, 0.3941513470775634, 0.5709721726085388, 0.7244177313601701, 0.8482065834104272, 0.937273392400706, 0.9879925180204854]
data_7 = [0.15275338713072584, 0.14917298647260374, 0.14209610931838204, 0.13168863844917664, 0.11819453196151841, 0.10193011981724044, 0.08327674157670475, 0.06267204833410907, 0.04060142980038694, 0.017614007139152118]
data_8 = [0.07652652113349734, 0.22778585114164507, 0.37370608871541955, 0.5108670019508271, 0.636053680726515, 0.7463319064601508, 0.8391169718222188, 0.912234428251326, 0.9639719272779138, 0.9931285991850949]
data_9 = [0.12317605372671545, 0.12224244299031004, 0.11945576353578477, 0.11485825914571164, 0.10851962447426365, 0.10053594906705064, 0.09102826198296365, 0.08014070033500102, 0.06803833381235691, 0.054904695975835194, 0.040939156701306316, 0.026354986615032137, 0.011393798501026288]
data_10 = [0.0, 0.1228646926107104, 0.24386688372098844, 0.36117230580938786, 0.473002731445715, 0.577662930241223, 0.6735663684734684, 0.7592592630373576, 0.833442628760834, 0.8949919978782753, 0.9429745712289743, 0.9766639214595175, 0.9955569697904981]
data_11 = [0.10285265289355884, 0.1017623897484055, 0.09959342058679527, 0.09636873717464425, 0.09212252223778612, 0.08689978720108298, 0.08075589522942021, 0.0737559747377052, 0.06597422988218049, 0.057493156217619065, 0.04840267283059405, 0.03879919256962705, 0.02878470788332337, 0.01846646831109096, 0.007968192496166605]
data_12 = [0.0514718425553177, 0.15386991360858354, 0.25463692616788985, 0.3527047255308781, 0.44703376953808915, 0.5366241481420199, 0.6205261829892429, 0.6978504947933158, 0.7677774321048262, 0.8295657623827684, 0.8825605357920527, 0.9262000474292743, 0.9600218649683075, 0.9836681232797472, 0.9968934840746495]
def gauss_detail_abscissa():
    return data_2
def gauss_detail_weights():
    return data
def gauss_detail_abscissa_2():
    return data_4
def gauss_detail_weights_2():
    return data_3
def gauss_detail_abscissa_3():
    return data_6
def gauss_detail_weights_3():
    return data_5
def gauss_detail_abscissa_4():
    return data_8
def gauss_detail_weights_4():
    return data_7
def gauss_detail_abscissa_5():
    return data_10
def gauss_detail_weights_5():
    return data_9
def gauss_detail_abscissa_6():
    return data_12
def gauss_detail_weights_6():
    return data_11
def gauss_integrate(f, pL1):
    non_zero_start = 1
    result = 0.0
    result = f(0.0) * gauss_detail_weights()[0]
    L1 = abs(result)
    i = non_zero_start
    while i < len(gauss_detail_abscissa()):
        fp = f(gauss_detail_abscissa()[i])
        fm = f(-gauss_detail_abscissa()[i])
        result += (fp + fm) * gauss_detail_weights()[i]
        L1 += (abs(fp) + abs(fm)) * gauss_detail_weights()[i]
        i += 1
    if pL1 is not None:
        pL1[0][pL1[1]] = L1
    return result
def gauss_integrate_2(f, pL1):
    non_zero_start = 1
    result = 0.0
    result = 0.0
    non_zero_start = 0
    L1 = abs(result)
    i = non_zero_start
    while i < len(gauss_detail_abscissa_2()):
        fp = f(gauss_detail_abscissa_2()[i])
        fm = f(-gauss_detail_abscissa_2()[i])
        result += (fp + fm) * gauss_detail_weights_2()[i]
        L1 += (abs(fp) + abs(fm)) * gauss_detail_weights_2()[i]
        i += 1
    if pL1 is not None:
        pL1[0][pL1[1]] = L1
    return result
def gauss_integrate_3(f, pL1):
    non_zero_start = 1
    result = 0.0
    result = f(0.0) * gauss_detail_weights_3()[0]
    L1 = abs(result)
    i = non_zero_start
    while i < len(gauss_detail_abscissa_3()):
        fp = f(gauss_detail_abscissa_3()[i])
        fm = f(-gauss_detail_abscissa_3()[i])
        result += (fp + fm) * gauss_detail_weights_3()[i]
        L1 += (abs(fp) + abs(fm)) * gauss_detail_weights_3()[i]
        i += 1
    if pL1 is not None:
        pL1[0][pL1[1]] = L1
    return result
def gauss_integrate_4(f, pL1):
    non_zero_start = 1
    result = 0.0
    result = 0.0
    non_zero_start = 0
    L1 = abs(result)
    i = non_zero_start
    while i < len(gauss_detail_abscissa_4()):
        fp = f(gauss_detail_abscissa_4()[i])
        fm = f(-gauss_detail_abscissa_4()[i])
        result += (fp + fm) * gauss_detail_weights_4()[i]
        L1 += (abs(fp) + abs(fm)) * gauss_detail_weights_4()[i]
        i += 1
    if pL1 is not None:
        pL1[0][pL1[1]] = L1
    return result
def gauss_integrate_5(f, pL1):
    non_zero_start = 1
    result = 0.0
    result = f(0.0) * gauss_detail_weights_5()[0]
    L1 = abs(result)
    i = non_zero_start
    while i < len(gauss_detail_abscissa_5()):
        fp = f(gauss_detail_abscissa_5()[i])
        fm = f(-gauss_detail_abscissa_5()[i])
        result += (fp + fm) * gauss_detail_weights_5()[i]
        L1 += (abs(fp) + abs(fm)) * gauss_detail_weights_5()[i]
        i += 1
    if pL1 is not None:
        pL1[0][pL1[1]] = L1
    return result
def gauss_integrate_6(f, pL1):
    non_zero_start = 1
    result = 0.0
    result = 0.0
    non_zero_start = 0
    L1 = abs(result)
    i = non_zero_start
    while i < len(gauss_detail_abscissa_6()):
        fp = f(gauss_detail_abscissa_6()[i])
        fm = f(-gauss_detail_abscissa_6()[i])
        result += (fp + fm) * gauss_detail_weights_6()[i]
        L1 += (abs(fp) + abs(fm)) * gauss_detail_weights_6()[i]
        i += 1
    if pL1 is not None:
        pL1[0][pL1[1]] = L1
    return result
def gauss_integrate_7(f, a, b, pL1):
    if not _isnan(a) and not _isnan(b):
        min_inf = -1.7976931348623157e+308
        if a <= min_inf and b >= 1.7976931348623157e+308:
            def f1(t):
                t_sq = t * t
                inv = _div(1.0, 1.0 - t_sq)
                res = f(t * inv) * (1.0 + t_sq) * inv * inv
                return res
            u = f1
            return gauss_integrate(u, pL1)
        if _isfinite(a) and b >= 1.7976931348623157e+308:
            def f2(t):
                z = _div(1.0, t + 1.0)
                arg = 2.0 * z + a - 1.0
                res = f(arg) * z * z
                return res
            u2 = f2
            Q = 2.0 * gauss_integrate(u2, pL1)
            if pL1 is not None:
                pL1[0][pL1[1]] *= 2.0
            return Q
        if _isfinite(b) and a <= -1.7976931348623157e+308:
            def f3(t):
                z = _div(1.0, t + 1.0)
                arg = 2.0 * z - 1.0
                res = f(b - arg) * z * z
                return res
            v = f3
            Q2 = 2.0 * gauss_integrate(v, pL1)
            if pL1 is not None:
                pL1[0][pL1[1]] *= 2.0
            return Q2
        if _isfinite(a) and _isfinite(b):
            if a == b:
                return 0.0
            if b < a:
                return -gauss_integrate_7(f, b, a, pL1)
            avg = (a + b) * 0.5
            scale = (b - a) * 0.5
            u3 = (lambda z: f(avg + scale * z))
            Q3 = scale * gauss_integrate(u3, pL1)
            if pL1 is not None:
                pL1[0][pL1[1]] *= scale
            return Q3
    return _raise_domain_error(function_44(), 'The domain of integration is not sensible; please check the bounds.', a)
def gauss_integrate_8(f, a, b, pL1):
    if not _isnan(a) and not _isnan(b):
        min_inf = -1.7976931348623157e+308
        if a <= min_inf and b >= 1.7976931348623157e+308:
            def f1(t):
                t_sq = t * t
                inv = _div(1.0, 1.0 - t_sq)
                res = f(t * inv) * (1.0 + t_sq) * inv * inv
                return res
            u = f1
            return gauss_integrate_2(u, pL1)
        if _isfinite(a) and b >= 1.7976931348623157e+308:
            def f2(t):
                z = _div(1.0, t + 1.0)
                arg = 2.0 * z + a - 1.0
                res = f(arg) * z * z
                return res
            u2 = f2
            Q = 2.0 * gauss_integrate_2(u2, pL1)
            if pL1 is not None:
                pL1[0][pL1[1]] *= 2.0
            return Q
        if _isfinite(b) and a <= -1.7976931348623157e+308:
            def f3(t):
                z = _div(1.0, t + 1.0)
                arg = 2.0 * z - 1.0
                res = f(b - arg) * z * z
                return res
            v = f3
            Q2 = 2.0 * gauss_integrate_2(v, pL1)
            if pL1 is not None:
                pL1[0][pL1[1]] *= 2.0
            return Q2
        if _isfinite(a) and _isfinite(b):
            if a == b:
                return 0.0
            if b < a:
                return -gauss_integrate_8(f, b, a, pL1)
            avg = (a + b) * 0.5
            scale = (b - a) * 0.5
            u3 = (lambda z: f(avg + scale * z))
            Q3 = scale * gauss_integrate_2(u3, pL1)
            if pL1 is not None:
                pL1[0][pL1[1]] *= scale
            return Q3
    return _raise_domain_error(function_44(), 'The domain of integration is not sensible; please check the bounds.', a)
def gauss_integrate_9(f, a, b, pL1):
    if not _isnan(a) and not _isnan(b):
        min_inf = -1.7976931348623157e+308
        if a <= min_inf and b >= 1.7976931348623157e+308:
            def f1(t):
                t_sq = t * t
                inv = _div(1.0, 1.0 - t_sq)
                res = f(t * inv) * (1.0 + t_sq) * inv * inv
                return res
            u = f1
            return gauss_integrate_3(u, pL1)
        if _isfinite(a) and b >= 1.7976931348623157e+308:
            def f2(t):
                z = _div(1.0, t + 1.0)
                arg = 2.0 * z + a - 1.0
                res = f(arg) * z * z
                return res
            u2 = f2
            Q = 2.0 * gauss_integrate_3(u2, pL1)
            if pL1 is not None:
                pL1[0][pL1[1]] *= 2.0
            return Q
        if _isfinite(b) and a <= -1.7976931348623157e+308:
            def f3(t):
                z = _div(1.0, t + 1.0)
                arg = 2.0 * z - 1.0
                res = f(b - arg) * z * z
                return res
            v = f3
            Q2 = 2.0 * gauss_integrate_3(v, pL1)
            if pL1 is not None:
                pL1[0][pL1[1]] *= 2.0
            return Q2
        if _isfinite(a) and _isfinite(b):
            if a == b:
                return 0.0
            if b < a:
                return -gauss_integrate_9(f, b, a, pL1)
            avg = (a + b) * 0.5
            scale = (b - a) * 0.5
            u3 = (lambda z: f(avg + scale * z))
            Q3 = scale * gauss_integrate_3(u3, pL1)
            if pL1 is not None:
                pL1[0][pL1[1]] *= scale
            return Q3
    return _raise_domain_error(function_44(), 'The domain of integration is not sensible; please check the bounds.', a)
def gauss_integrate_10(f, a, b, pL1):
    if not _isnan(a) and not _isnan(b):
        min_inf = -1.7976931348623157e+308
        if a <= min_inf and b >= 1.7976931348623157e+308:
            def f1(t):
                t_sq = t * t
                inv = _div(1.0, 1.0 - t_sq)
                res = f(t * inv) * (1.0 + t_sq) * inv * inv
                return res
            u = f1
            return gauss_integrate_4(u, pL1)
        if _isfinite(a) and b >= 1.7976931348623157e+308:
            def f2(t):
                z = _div(1.0, t + 1.0)
                arg = 2.0 * z + a - 1.0
                res = f(arg) * z * z
                return res
            u2 = f2
            Q = 2.0 * gauss_integrate_4(u2, pL1)
            if pL1 is not None:
                pL1[0][pL1[1]] *= 2.0
            return Q
        if _isfinite(b) and a <= -1.7976931348623157e+308:
            def f3(t):
                z = _div(1.0, t + 1.0)
                arg = 2.0 * z - 1.0
                res = f(b - arg) * z * z
                return res
            v = f3
            Q2 = 2.0 * gauss_integrate_4(v, pL1)
            if pL1 is not None:
                pL1[0][pL1[1]] *= 2.0
            return Q2
        if _isfinite(a) and _isfinite(b):
            if a == b:
                return 0.0
            if b < a:
                return -gauss_integrate_10(f, b, a, pL1)
            avg = (a + b) * 0.5
            scale = (b - a) * 0.5
            u3 = (lambda z: f(avg + scale * z))
            Q3 = scale * gauss_integrate_4(u3, pL1)
            if pL1 is not None:
                pL1[0][pL1[1]] *= scale
            return Q3
    return _raise_domain_error(function_44(), 'The domain of integration is not sensible; please check the bounds.', a)
def gauss_integrate_11(f, a, b, pL1):
    if not _isnan(a) and not _isnan(b):
        min_inf = -1.7976931348623157e+308
        if a <= min_inf and b >= 1.7976931348623157e+308:
            def f1(t):
                t_sq = t * t
                inv = _div(1.0, 1.0 - t_sq)
                res = f(t * inv) * (1.0 + t_sq) * inv * inv
                return res
            u = f1
            return gauss_integrate_5(u, pL1)
        if _isfinite(a) and b >= 1.7976931348623157e+308:
            def f2(t):
                z = _div(1.0, t + 1.0)
                arg = 2.0 * z + a - 1.0
                res = f(arg) * z * z
                return res
            u2 = f2
            Q = 2.0 * gauss_integrate_5(u2, pL1)
            if pL1 is not None:
                pL1[0][pL1[1]] *= 2.0
            return Q
        if _isfinite(b) and a <= -1.7976931348623157e+308:
            def f3(t):
                z = _div(1.0, t + 1.0)
                arg = 2.0 * z - 1.0
                res = f(b - arg) * z * z
                return res
            v = f3
            Q2 = 2.0 * gauss_integrate_5(v, pL1)
            if pL1 is not None:
                pL1[0][pL1[1]] *= 2.0
            return Q2
        if _isfinite(a) and _isfinite(b):
            if a == b:
                return 0.0
            if b < a:
                return -gauss_integrate_11(f, b, a, pL1)
            avg = (a + b) * 0.5
            scale = (b - a) * 0.5
            u3 = (lambda z: f(avg + scale * z))
            Q3 = scale * gauss_integrate_5(u3, pL1)
            if pL1 is not None:
                pL1[0][pL1[1]] *= scale
            return Q3
    return _raise_domain_error(function_44(), 'The domain of integration is not sensible; please check the bounds.', a)
def gauss_integrate_12(f, a, b, pL1):
    if not _isnan(a) and not _isnan(b):
        min_inf = -1.7976931348623157e+308
        if a <= min_inf and b >= 1.7976931348623157e+308:
            def f1(t):
                t_sq = t * t
                inv = _div(1.0, 1.0 - t_sq)
                res = f(t * inv) * (1.0 + t_sq) * inv * inv
                return res
            u = f1
            return gauss_integrate_6(u, pL1)
        if _isfinite(a) and b >= 1.7976931348623157e+308:
            def f2(t):
                z = _div(1.0, t + 1.0)
                arg = 2.0 * z + a - 1.0
                res = f(arg) * z * z
                return res
            u2 = f2
            Q = 2.0 * gauss_integrate_6(u2, pL1)
            if pL1 is not None:
                pL1[0][pL1[1]] *= 2.0
            return Q
        if _isfinite(b) and a <= -1.7976931348623157e+308:
            def f3(t):
                z = _div(1.0, t + 1.0)
                arg = 2.0 * z - 1.0
                res = f(b - arg) * z * z
                return res
            v = f3
            Q2 = 2.0 * gauss_integrate_6(v, pL1)
            if pL1 is not None:
                pL1[0][pL1[1]] *= 2.0
            return Q2
        if _isfinite(a) and _isfinite(b):
            if a == b:
                return 0.0
            if b < a:
                return -gauss_integrate_12(f, b, a, pL1)
            avg = (a + b) * 0.5
            scale = (b - a) * 0.5
            u3 = (lambda z: f(avg + scale * z))
            Q3 = scale * gauss_integrate_6(u3, pL1)
            if pL1 is not None:
                pL1[0][pL1[1]] *= scale
            return Q3
    return _raise_domain_error(function_44(), 'The domain of integration is not sensible; please check the bounds.', a)
