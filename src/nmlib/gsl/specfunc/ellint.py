"""Translated from specfunc/ellint.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author: G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _floor, _log, _nan, _pow, _sin, _sqrt
from .._types import gsl_sf_result_struct
_gsl_sf_ellint_Kcomp_e_a = [1.38629436112, 0.09666344259, 0.03590092383]
_gsl_sf_ellint_Kcomp_e_b = [0.5, 0.12498593597, 0.06880248576]
_gsl_sf_ellint_Ecomp_e_a = [0.44325141463, 0.0626060122, 0.04757383546]
_gsl_sf_ellint_Ecomp_e_b = [0.2499836831, 0.09200180037, 0.04069697526]

def locMAX3(x, y, z):
    xy = x if x > y else y
    return xy if xy > z else z

def locMAX4(x, y, z, w):
    xy = x if x > y else y
    xyz = xy if xy > z else z
    return xyz if xyz > w else w

def gsl_sf_ellint_RC_e(x, y, mode, result):
    lolim = 1.1125369292536007e-307
    uplim = 3.5953862697246315e+307
    goal = mode & 7
    errtol = 0.001 if goal == 0 else 0.03
    prec = gsl_prec_eps[goal]
    nmax = 10000
    if (x < 0.0 or y < 0.0) or x + y < lolim:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif (x if x > y else y) < uplim:
        c1 = 0.14285714285714285
        c2 = 0.4090909090909091
        xn = x
        yn = y
        n = 0
        while True:
            mu = (xn + yn + yn) / 3.0
            sn = ((yn + mu) / mu if mu else _fdiv(yn + mu, mu)) - 2.0
            if abs(sn) < errtol:
                break
            lamda = 2.0 * _sqrt(xn) * _sqrt(yn) + yn
            xn = (xn + lamda) * 0.25
            yn = (yn + lamda) * 0.25
            n += 1
            if n == nmax:
                result.val = _nan
                result.err = _nan
                gsl_error('too many iterations error', 11)
                return 11
        s = sn * sn * (0.3 + sn * (c1 + sn * (0.375 + sn * c2)))
        result.val = _fdiv(1.0 + s, _sqrt(mu))
        result.err = prec * abs(result.val)
        return 0
    else:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1

def gsl_sf_ellint_RD_e(x, y, z, mode, result):
    goal = mode & 7
    errtol = 0.001 if goal == 0 else 0.03
    prec = gsl_prec_eps[goal]
    lolim = _fdiv(2.0, _pow(1.7976931348623157e+308, 0.6666666666666666))
    uplim = _pow(0.1 * errtol / 2.2250738585072014e-308, 0.6666666666666666)
    nmax = 10000
    if (x if x < y else y) < 0.0 or (x + y if x + y < z else z) < lolim:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif locMAX3(x, y, z) < uplim:
        c1 = 0.21428571428571427
        c2 = 0.16666666666666666
        c3 = 0.4090909090909091
        c4 = 0.11538461538461539
        xn = x
        yn = y
        zn = z
        sigma = 0.0
        power4 = 1.0
        n = 0
        while True:
            mu = (xn + yn + 3.0 * zn) * 0.2
            xndev = (mu - xn) / mu if mu else _fdiv(mu - xn, mu)
            yndev = (mu - yn) / mu if mu else _fdiv(mu - yn, mu)
            zndev = (mu - zn) / mu if mu else _fdiv(mu - zn, mu)
            epslon = locMAX3(abs(xndev), abs(yndev), abs(zndev))
            if epslon < errtol:
                break
            xnroot = _sqrt(xn)
            ynroot = _sqrt(yn)
            znroot = _sqrt(zn)
            lamda = xnroot * (ynroot + znroot) + ynroot * znroot
            sigma += _fdiv(power4, znroot * (zn + lamda))
            power4 *= 0.25
            xn = (xn + lamda) * 0.25
            yn = (yn + lamda) * 0.25
            zn = (zn + lamda) * 0.25
            n += 1
            if n == nmax:
                result.val = _nan
                result.err = _nan
                gsl_error('too many iterations error', 11)
                return 11
        ea = xndev * yndev
        eb = zndev * zndev
        ec = ea - eb
        ed = ea - 6.0 * eb
        ef = ed + ec + ec
        s1 = ed * (-c1 + 0.25 * c3 * ed - 1.5 * c4 * zndev * ef)
        s2 = zndev * (c2 * ef + zndev * (-c3 * ec + zndev * c4 * ea))
        result.val = 3.0 * sigma + _fdiv(power4 * (1.0 + s1 + s2), mu * _sqrt(mu))
        result.err = prec * abs(result.val)
        return 0
    else:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1

def gsl_sf_ellint_RF_e(x, y, z, mode, result):
    lolim = 1.1125369292536007e-307
    uplim = 3.5953862697246315e+307
    goal = mode & 7
    errtol = 0.001 if goal == 0 else 0.03
    prec = gsl_prec_eps[goal]
    nmax = 10000
    if (x < 0.0 or y < 0.0) or z < 0.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif (x + y < lolim or x + z < lolim) or y + z < lolim:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif locMAX3(x, y, z) < uplim:
        c1 = 0.041666666666666664
        c2 = 0.06818181818181818
        c3 = 0.07142857142857142
        xn = x
        yn = y
        zn = z
        n = 0
        while True:
            mu = (xn + yn + zn) / 3.0
            xndev = 2.0 - ((mu + xn) / mu if mu else _fdiv(mu + xn, mu))
            yndev = 2.0 - ((mu + yn) / mu if mu else _fdiv(mu + yn, mu))
            zndev = 2.0 - ((mu + zn) / mu if mu else _fdiv(mu + zn, mu))
            epslon = locMAX3(abs(xndev), abs(yndev), abs(zndev))
            if epslon < errtol:
                break
            xnroot = _sqrt(xn)
            ynroot = _sqrt(yn)
            znroot = _sqrt(zn)
            lamda = xnroot * (ynroot + znroot) + ynroot * znroot
            xn = (xn + lamda) * 0.25
            yn = (yn + lamda) * 0.25
            zn = (zn + lamda) * 0.25
            n += 1
            if n == nmax:
                result.val = _nan
                result.err = _nan
                gsl_error('too many iterations error', 11)
                return 11
        e2 = xndev * yndev - zndev * zndev
        e3 = xndev * yndev * zndev
        s = 1.0 + (c1 * e2 - 0.1 - c2 * e3) * e2 + c3 * e3
        result.val = _fdiv(s, _sqrt(mu))
        result.err = prec * abs(result.val)
        return 0
    else:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1

def gsl_sf_ellint_RJ_e(x, y, z, p, mode, result):
    goal = mode & 7
    errtol = 0.001 if goal == 0 else 0.03
    prec = gsl_prec_eps[goal]
    lolim = _pow(1.1125369292536007e-307, 0.3333333333333333)
    uplim = 0.3 * _pow(3.5953862697246315e+307, 0.3333333333333333)
    nmax = 10000
    if (x < 0.0 or y < 0.0) or z < 0.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif ((x + y < lolim or x + z < lolim) or y + z < lolim) or p < lolim:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif locMAX4(x, y, z, p) < uplim:
        c1 = 0.21428571428571427
        c2 = 0.3333333333333333
        c3 = 0.13636363636363635
        c4 = 0.11538461538461539
        xn = x
        yn = y
        zn = z
        pn = p
        sigma = 0.0
        power4 = 1.0
        n = 0
        while True:
            rcresult = gsl_sf_result_struct()
            mu = (xn + yn + zn + pn + pn) * 0.2
            xndev = (mu - xn) / mu if mu else _fdiv(mu - xn, mu)
            yndev = (mu - yn) / mu if mu else _fdiv(mu - yn, mu)
            zndev = (mu - zn) / mu if mu else _fdiv(mu - zn, mu)
            pndev = (mu - pn) / mu if mu else _fdiv(mu - pn, mu)
            epslon = locMAX4(abs(xndev), abs(yndev), abs(zndev), abs(pndev))
            if epslon < errtol:
                break
            xnroot = _sqrt(xn)
            ynroot = _sqrt(yn)
            znroot = _sqrt(zn)
            lamda = xnroot * (ynroot + znroot) + ynroot * znroot
            alfa = pn * (xnroot + ynroot + znroot) + xnroot * ynroot * znroot
            alfa = alfa * alfa
            beta = pn * (pn + lamda) * (pn + lamda)
            rcstatus = gsl_sf_ellint_RC_e(alfa, beta, mode, rcresult)
            if rcstatus != 0:
                result.val = 0.0
                result.err = 0.0
                return rcstatus
            sigma += power4 * rcresult.val
            power4 *= 0.25
            xn = (xn + lamda) * 0.25
            yn = (yn + lamda) * 0.25
            zn = (zn + lamda) * 0.25
            pn = (pn + lamda) * 0.25
            n += 1
            if n == nmax:
                result.val = _nan
                result.err = _nan
                gsl_error('too many iterations error', 11)
                return 11
        ea = xndev * (yndev + zndev) + yndev * zndev
        eb = xndev * yndev * zndev
        ec = pndev * pndev
        e2 = ea - 3.0 * ec
        e3 = eb + 2.0 * pndev * (ea - ec)
        s1 = 1.0 + e2 * (-c1 + 0.75 * c3 * e2 - 1.5 * c4 * e3)
        s2 = eb * (0.5 * c2 + pndev * (-c3 - c3 + pndev * c4))
        s3 = pndev * ea * (c2 - pndev * c3) - c2 * pndev * ec
        result.val = 3.0 * sigma + _fdiv(power4 * (s1 + s2 + s3), mu * _sqrt(mu))
        result.err = prec * abs(result.val)
        return 0
    else:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1

def gsl_sf_ellint_F_e(phi, k, mode, result):
    nc = _floor(phi / 3.141592653589793 + 0.5)
    phi_red = phi - nc * 3.141592653589793
    phi = phi_red
    sin_phi = _sin(phi)
    sin2_phi = sin_phi * sin_phi
    x = 1.0 - sin2_phi
    y = 1.0 - k * k * sin2_phi
    rf = gsl_sf_result_struct()
    status = gsl_sf_ellint_RF_e(x, y, 1.0, mode, rf)
    result.val = sin_phi * rf.val
    result.err = 2.220446049250313e-16 * abs(result.val) + abs(sin_phi * rf.err)
    if nc == 0.0:
        return status
    else:
        rk = gsl_sf_result_struct()
        rkstatus = gsl_sf_ellint_Kcomp_e(k, mode, rk)
        result.val += 2.0 * nc * rk.val
        result.err += 2.0 * abs(nc) * rk.err
        return status if status != 0 else rkstatus if rkstatus != 0 else 0

def gsl_sf_ellint_E_e(phi, k, mode, result):
    nc = _floor(phi / 3.141592653589793 + 0.5)
    phi_red = phi - nc * 3.141592653589793
    phi = phi_red
    sin_phi = _sin(phi)
    sin2_phi = sin_phi * sin_phi
    x = 1.0 - sin2_phi
    y = 1.0 - k * k * sin2_phi
    if x < 2.220446049250313e-16:
        re = gsl_sf_result_struct()
        status = gsl_sf_ellint_Ecomp_e(k, mode, re)
        result.val = 2.0 * nc * re.val + (1 if sin_phi >= 0.0 else -1) * re.val
        result.err = 2.0 * abs(nc) * re.err + re.err
        return status
    else:
        rf = gsl_sf_result_struct()
        rd = gsl_sf_result_struct()
        sin3_phi = sin2_phi * sin_phi
        rfstatus = gsl_sf_ellint_RF_e(x, y, 1.0, mode, rf)
        rdstatus = gsl_sf_ellint_RD_e(x, y, 1.0, mode, rd)
        result.val = sin_phi * rf.val - k * k / 3.0 * sin3_phi * rd.val
        result.err = 2.220446049250313e-16 * abs(sin_phi * rf.val)
        result.err += abs(sin_phi * rf.err)
        result.err += k * k / 3.0 * 2.220446049250313e-16 * abs(sin3_phi * rd.val)
        result.err += k * k / 3.0 * abs(sin3_phi * rd.err)
        if nc == 0.0:
            return rfstatus if rfstatus != 0 else rdstatus if rdstatus != 0 else 0
        else:
            re = gsl_sf_result_struct()
            restatus = gsl_sf_ellint_Ecomp_e(k, mode, re)
            result.val += 2.0 * nc * re.val
            result.err += 2.0 * abs(nc) * re.err
            return rfstatus if rfstatus != 0 else rdstatus if rdstatus != 0 else restatus if restatus != 0 else 0

def gsl_sf_ellint_P_e(phi, k, n, mode, result):
    nc = _floor(phi / 3.141592653589793 + 0.5)
    phi_red = phi - nc * 3.141592653589793
    phi = phi_red
    sin_phi = _sin(phi)
    sin2_phi = sin_phi * sin_phi
    sin3_phi = sin2_phi * sin_phi
    x = 1.0 - sin2_phi
    y = 1.0 - k * k * sin2_phi
    rf = gsl_sf_result_struct()
    rj = gsl_sf_result_struct()
    rfstatus = gsl_sf_ellint_RF_e(x, y, 1.0, mode, rf)
    rjstatus = gsl_sf_ellint_RJ_e(x, y, 1.0, 1.0 + n * sin2_phi, mode, rj)
    result.val = sin_phi * rf.val - n / 3.0 * sin3_phi * rj.val
    result.err = 2.220446049250313e-16 * abs(sin_phi * rf.val)
    result.err += abs(sin_phi * rf.err)
    result.err += n / 3.0 * 2.220446049250313e-16 * abs(sin3_phi * rj.val)
    result.err += n / 3.0 * abs(sin3_phi * rj.err)
    if nc == 0.0:
        return rfstatus if rfstatus != 0 else rjstatus if rjstatus != 0 else 0
    else:
        rp = gsl_sf_result_struct()
        rpstatus = gsl_sf_ellint_Pcomp_e(k, n, mode, rp)
        result.val += 2.0 * nc * rp.val
        result.err += 2.0 * abs(nc) * rp.err
        return rfstatus if rfstatus != 0 else rjstatus if rjstatus != 0 else rpstatus if rpstatus != 0 else 0

def gsl_sf_ellint_D_e(phi, k, mode, result):
    nc = _floor(phi / 3.141592653589793 + 0.5)
    phi_red = phi - nc * 3.141592653589793
    phi = phi_red
    sin_phi = _sin(phi)
    sin2_phi = sin_phi * sin_phi
    sin3_phi = sin2_phi * sin_phi
    x = 1.0 - sin2_phi
    y = 1.0 - k * k * sin2_phi
    rd = gsl_sf_result_struct()
    status = gsl_sf_ellint_RD_e(x, y, 1.0, mode, rd)
    result.val = sin3_phi / 3.0 * rd.val
    result.err = 2.220446049250313e-16 * abs(result.val) + abs(sin3_phi / 3.0 * rd.err)
    if nc == 0.0:
        return status
    else:
        rd_1 = gsl_sf_result_struct()
        rdstatus = gsl_sf_ellint_Dcomp_e(k, mode, rd_1)
        result.val += 2.0 * nc * rd_1.val
        result.err += 2.0 * abs(nc) * rd_1.err
        return status if status != 0 else rdstatus if rdstatus != 0 else 0

def gsl_sf_ellint_Dcomp_e(k, mode, result):
    if k * k >= 1.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    else:
        y = 1.0 - k * k
        rd = gsl_sf_result_struct()
        status = gsl_sf_ellint_RD_e(0.0, y, 1.0, mode, rd)
        result.val = 0.3333333333333333 * rd.val
        result.err = 2.220446049250313e-16 * abs(result.val) + abs(0.3333333333333333 * rd.err)
        return status

def gsl_sf_ellint_Kcomp_e(k, mode, result):
    if k * k >= 1.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif k * k >= 0.9999999850988388:
        y = 1.0 - k * k
        ta = _gsl_sf_ellint_Kcomp_e_a[0] + y * (_gsl_sf_ellint_Kcomp_e_a[1] + y * _gsl_sf_ellint_Kcomp_e_a[2])
        tb = -_log(y) * (_gsl_sf_ellint_Kcomp_e_b[0] + y * (_gsl_sf_ellint_Kcomp_e_b[1] + y * _gsl_sf_ellint_Kcomp_e_b[2]))
        result.val = ta + tb
        result.err = 4.440892098500626e-16 * (abs(result.val) + abs(k / y if y else _fdiv(k, y)))
        return 0
    else:
        y = 1.0 - k * k
        status = gsl_sf_ellint_RF_e(0.0, y, 1.0, mode, result)
        result.err += 1.1102230246251565e-16 / y if y else _fdiv(1.1102230246251565e-16, y)
        return status

def gsl_sf_ellint_Ecomp_e(k, mode, result):
    if k * k >= 1.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif k * k >= 0.9999999850988388:
        y = 1.0 - k * k
        ta = 1.0 + y * (_gsl_sf_ellint_Ecomp_e_a[0] + y * (_gsl_sf_ellint_Ecomp_e_a[1] + _gsl_sf_ellint_Ecomp_e_a[2] * y))
        tb = -y * _log(y) * (_gsl_sf_ellint_Ecomp_e_b[0] + y * (_gsl_sf_ellint_Ecomp_e_b[1] + _gsl_sf_ellint_Ecomp_e_b[2] * y))
        result.val = ta + tb
        result.err = 4.440892098500626e-16 * result.val
        return 0
    else:
        rf = gsl_sf_result_struct()
        rd = gsl_sf_result_struct()
        y = 1.0 - k * k
        rfstatus = gsl_sf_ellint_RF_e(0.0, y, 1.0, mode, rf)
        rdstatus = gsl_sf_ellint_RD_e(0.0, y, 1.0, mode, rd)
        result.val = rf.val - k * k / 3.0 * rd.val
        result.err = rf.err + k * k / 3.0 * rd.err
        return rfstatus if rfstatus != 0 else rdstatus if rdstatus != 0 else 0

def gsl_sf_ellint_Pcomp_e(k, n, mode, result):
    if k * k >= 1.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    else:
        rf = gsl_sf_result_struct()
        rj = gsl_sf_result_struct()
        y = 1.0 - k * k
        rfstatus = gsl_sf_ellint_RF_e(0.0, y, 1.0, mode, rf)
        rjstatus = gsl_sf_ellint_RJ_e(0.0, y, 1.0, 1.0 + n, mode, rj)
        result.val = rf.val - n / 3.0 * rj.val
        result.err = rf.err + abs(n / 3.0) * rj.err
        return rfstatus if rfstatus != 0 else rjstatus if rjstatus != 0 else 0

def gsl_sf_ellint_Kcomp(k, mode):
    result = gsl_sf_result_struct()
    status = gsl_sf_ellint_Kcomp_e(k, mode, result)
    if status != 0:
        gsl_error('gsl_sf_ellint_Kcomp_e(k, mode, &result)', status)
        return result.val
    return result.val

def gsl_sf_ellint_Ecomp(k, mode):
    result = gsl_sf_result_struct()
    status = gsl_sf_ellint_Ecomp_e(k, mode, result)
    if status != 0:
        gsl_error('gsl_sf_ellint_Ecomp_e(k, mode, &result)', status)
        return result.val
    return result.val

def gsl_sf_ellint_Pcomp(k, n, mode):
    result = gsl_sf_result_struct()
    status = gsl_sf_ellint_Pcomp_e(k, n, mode, result)
    if status != 0:
        gsl_error('gsl_sf_ellint_Pcomp_e(k, n, mode, &result)', status)
        return result.val
    return result.val

def gsl_sf_ellint_Dcomp(k, mode):
    result = gsl_sf_result_struct()
    status = gsl_sf_ellint_Dcomp_e(k, mode, result)
    if status != 0:
        gsl_error('gsl_sf_ellint_Dcomp_e(k, mode, &result)', status)
        return result.val
    return result.val

def gsl_sf_ellint_F(phi, k, mode):
    result = gsl_sf_result_struct()
    status = gsl_sf_ellint_F_e(phi, k, mode, result)
    if status != 0:
        gsl_error('gsl_sf_ellint_F_e(phi, k, mode, &result)', status)
        return result.val
    return result.val

def gsl_sf_ellint_E(phi, k, mode):
    result = gsl_sf_result_struct()
    status = gsl_sf_ellint_E_e(phi, k, mode, result)
    if status != 0:
        gsl_error('gsl_sf_ellint_E_e(phi, k, mode, &result)', status)
        return result.val
    return result.val

def gsl_sf_ellint_P(phi, k, n, mode):
    result = gsl_sf_result_struct()
    status = gsl_sf_ellint_P_e(phi, k, n, mode, result)
    if status != 0:
        gsl_error('gsl_sf_ellint_P_e(phi, k, n, mode, &result)', status)
        return result.val
    return result.val

def gsl_sf_ellint_D(phi, k, mode):
    result = gsl_sf_result_struct()
    status = gsl_sf_ellint_D_e(phi, k, mode, result)
    if status != 0:
        gsl_error('gsl_sf_ellint_D_e(phi, k, mode, &result)', status)
        return result.val
    return result.val

def gsl_sf_ellint_RC(x, y, mode):
    result = gsl_sf_result_struct()
    status = gsl_sf_ellint_RC_e(x, y, mode, result)
    if status != 0:
        gsl_error('gsl_sf_ellint_RC_e(x, y, mode, &result)', status)
        return result.val
    return result.val

def gsl_sf_ellint_RD(x, y, z, mode):
    result = gsl_sf_result_struct()
    status = gsl_sf_ellint_RD_e(x, y, z, mode, result)
    if status != 0:
        gsl_error('gsl_sf_ellint_RD_e(x, y, z, mode, &result)', status)
        return result.val
    return result.val

def gsl_sf_ellint_RF(x, y, z, mode):
    result = gsl_sf_result_struct()
    status = gsl_sf_ellint_RF_e(x, y, z, mode, result)
    if status != 0:
        gsl_error('gsl_sf_ellint_RF_e(x, y, z, mode, &result)', status)
        return result.val
    return result.val

def gsl_sf_ellint_RJ(x, y, z, p, mode):
    result = gsl_sf_result_struct()
    status = gsl_sf_ellint_RJ_e(x, y, z, p, mode, result)
    if status != 0:
        gsl_error('gsl_sf_ellint_RJ_e(x, y, z, p, mode, &result)', status)
        return result.val
    return result.val
from .._err import gsl_error
from ..sys.prec import gsl_prec_eps
