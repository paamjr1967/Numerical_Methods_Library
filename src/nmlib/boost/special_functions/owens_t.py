"""owens_t

Copyright Benjamin Sobotta 2012

Translated from boost/math/special_functions/owens_t.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

meth = [1, 1, 1, 1, 1, 1, 1, 1, 2, 2, 2, 3, 4, 4, 4, 4, 5, 6]
hrange = [0.019999999552965164, 0.05999999865889549, 0.09000000357627869, 0.125, 0.25999999046325684, 0.4000000059604645, 0.6000000238418579, 1.600000023841858, 1.7000000476837158, 2.3299999237060547, 2.4000000953674316, 3.359999895095825, 3.4000000953674316, 4.800000190734863]
arange = [0.02500000037252903, 0.09000000357627869, 0.15000000596046448, 0.36000001430511475, 0.5, 0.8999999761581421, 0.9999899864196777]
select = [0, 0, 1, 12, 12, 12, 12, 12, 12, 12, 12, 15, 15, 15, 8, 0, 1, 1, 2, 2, 4, 4, 13, 13, 14, 14, 15, 15, 15, 8, 1, 1, 2, 2, 2, 4, 4, 14, 14, 14, 14, 15, 15, 15, 9, 1, 1, 2, 4, 4, 4, 4, 6, 6, 15, 15, 15, 15, 15, 9, 1, 2, 2, 4, 4, 5, 5, 7, 7, 16, 16, 16, 11, 11, 10, 1, 2, 4, 4, 4, 5, 5, 7, 7, 16, 16, 16, 11, 11, 11, 1, 2, 3, 3, 5, 5, 7, 7, 16, 16, 16, 16, 16, 11, 11, 1, 2, 3, 3, 5, 5, 17, 17, 17, 17, 16, 16, 16, 11, 11]
ord = [2, 3, 4, 5, 7, 10, 12, 18, 10, 20, 30, 0, 4, 7, 8, 20, 0, 0]
c2 = [0.9999999999999999, -0.999999999999888, 0.9999999999829075, -0.999999998962825, 0.9999999666045937, -0.9999993398627247, 0.9999912561113696, -0.9999177762446338, 0.9994283555587014, -0.99697311720723, 0.987514480372753, -0.9591585798057288, 0.8924630551100671, -0.76893425990464, 0.5889352846848469, -0.38380345160440255, 0.203176017010453, -0.08281363160700499, 0.024167984735759578, -0.004467656666397183, 0.00039141169402373836]
pts = [0.0035082039676451716, 0.031279042338030756, 0.08526682628321945, 0.16245071730812277, 0.25851196049125436, 0.3680755384069753, 0.485010929056047, 0.6027751415261857, 0.7147788421775323, 0.814755109887601, 0.8971102975594897, 0.9572380808594426, 0.991788329746297]
wts = [0.018831438115323503, 0.01856708624397765, 0.018042093461223385, 0.017263829606398752, 0.016243219975989858, 0.014994592034116705, 0.01353547446966209, 0.011886351605820165, 0.010070377242777432, 0.008113054574229958, 0.006041900952847024, 0.0038862217010742057, 0.001679303108454609]
def owens_t_znorm1(x):
    return erf(x * 0.7071067811865476) * 0.5
def owens_t_znorm2(x):
    return erfc(x * 0.7071067811865476) * 0.5
def owens_t_compute_code(h, a):
    ihint = 14
    iaint = 7
    for i in range(14):
        if h <= hrange[i]:
            ihint = i
            break
    for i2 in range(7):
        if a <= arange[i2]:
            iaint = i2
            break
    return select[iaint * 15 + ihint]
def owens_t_get_order_imp(icode, _a):
    return ord[icode]
def owens_t_get_order(icode, r):
    return owens_t_get_order_imp(icode, r)
def owens_t_T1(h, a, m):
    hs = -h * h * 0.5
    dhs = _exp(hs)
    as_ = a * a
    j = 1
    jj = 1.0
    aj = a * 0.15915494309189535
    dj = expm1(hs)
    gj = hs * dhs
    val = _atan(a) * 0.15915494309189535
    while True:
        val += _div(dj * aj, jj)
        if m <= j:
            break
        j += 1
        jj += 2.0
        aj *= as_
        dj = gj - dj
        gj *= _div(hs, float(j))
    return val
def owens_t_T2(h, a, m, ah):
    maxii = (m + m + 1) & 0xffff
    hs = h * h
    as_ = -a * a
    y = _div(1.0, hs)
    ii = 1
    val = 0.0
    vi = a * _exp(-ah * ah * 0.5) * 0.3989422804014327
    z = _div(owens_t_znorm1(ah), h)
    while True:
        val += z
        if maxii <= ii:
            val *= _exp(-hs * 0.5) * 0.3989422804014327
            break
        z = y * (vi - float(ii) * z)
        vi *= as_
        ii = (ii + 2) & 0xffff
    return val
def owens_t_T3_imp(h, a, ah):
    m = 20
    as_ = a * a
    hs = h * h
    y = _div(1.0, hs)
    ii = 1.0
    i = 0
    vi = a * _exp(-ah * ah * 0.5) * 0.3989422804014327
    zi = _div(owens_t_znorm1(ah), h)
    val = 0.0
    while True:
        val += zi * c2[i]
        if 20 <= i:
            val *= _exp(-hs * 0.5) * 0.3989422804014327
            break
        zi = y * (ii * zi - vi)
        vi *= as_
        ii += 2.0
        i += 1
    return val
def owens_t_T3(h, a, ah):
    return owens_t_T3_imp(h, a, ah)
def owens_t_T4(h, a, m):
    maxii = (m + m + 1) & 0xffff
    hs = h * h
    as_ = -a * a
    ii = 1
    ai = a * _exp(-hs * (1.0 - as_) * 0.5) * 0.15915494309189535
    yi = 1.0
    val = 0.0
    while True:
        val += ai * yi
        if maxii <= ii:
            break
        ii = (ii + 2) & 0xffff
        yi = _div(1.0 - hs * yi, float(ii))
        ai *= as_
    return val
def owens_t_T5_imp(h, a):
    m = 13
    as_ = a * a
    hs = -h * h * 0.5
    val = 0.0
    for i in range(13):
        r = 1.0 + as_ * pts[i]
        val += _div(wts[i] * _exp(hs * r), r)
    return val * a
def owens_t_T5(h, a):
    return owens_t_T5_imp(h, a)
def owens_t_T6(h, a):
    normh = owens_t_znorm2(h)
    y = 1.0 - a
    r = _atan2(y, 1.0 + a)
    val = normh * (1.0 - normh) * 0.5
    if r != 0.0:
        val -= r * _exp(_div(-y * h * h * 0.5, r)) * 0.15915494309189535
    return val
def owens_t_dispatch(h, a, ah):
    if h == 0.0:
        return _atan(a) * 0.15915494309189535
    if a == 0.0:
        return 0.0
    if a == 1.0:
        return (owens_t_znorm2(-h) * owens_t_znorm2(h))/2.0
    val = 0.0
    icode = owens_t_compute_code(h, a)
    m = owens_t_get_order(icode, val)
    _t1 = meth[icode]
    if _t1 == 1:
        val = owens_t_T1(h, a, m)
    elif _t1 == 2:
        val = owens_t_T2(h, a, m, ah)
    elif _t1 == 3:
        val = owens_t_T3(h, a, ah)
    elif _t1 == 4:
        val = owens_t_T4(h, a, m)
    elif _t1 == 5:
        val = owens_t_T5(h, a)
    elif _t1 == 6:
        val = owens_t_T6(h, a)
    return val
def owens_t_dispatch_2(h, a, ah):
    return owens_t_dispatch(h, a, ah)
def owens_t(h, a):
    h = abs(h)
    fabs_a = abs(a)
    fabs_ah = fabs_a * h
    val = 0.0
    if fabs_a <= 1.0:
        val = owens_t_dispatch_2(h, fabs_a, fabs_ah)
    else:
        if h <= 0.67:
            normh = owens_t_znorm1(h)
            normah = owens_t_znorm1(fabs_ah)
            val = 0.25 - normh * normah - owens_t_dispatch_2(fabs_ah, _div(1.0, fabs_a), h)
        else:
            normh2 = owens_t_znorm2(h)
            normah2 = owens_t_znorm2(fabs_ah)
            val = 0.5 * (normh2 + normah2) - normh2 * normah2 - owens_t_dispatch_2(fabs_ah, _div(1.0, fabs_a), h)
    if a < 0.0:
        return -val
    return val
def owens_t_2(h, a):
    return checked_narrowing_cast(owens_t(h, a), 'boost::math::owens_t<%1%>(%1%,%1%)')
def owens_t_3(h, a):
    return owens_t_2(h, a)

# names of other modules; imported last because the modules refer to each other
from ..policies.error_handling import checked_narrowing_cast
from ..special_functions.erf import erf, erfc
from ..special_functions.expm1 import expm1
