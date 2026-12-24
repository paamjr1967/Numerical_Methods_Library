"""Translated from specfunc/hermite.c of the GNU Scientific Library 2.9.
Copyright (C) 2011, 2012, 2013, 2014, 2019 Konrad Griessinger (konradg(at)gmx.net)
Copyright (C) 2019 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _acos, _ceil, _cos, _exp, _fdiv, _idiv, _inf, _int, _log, _nan, _pow, _sin, _sqrt
from .._types import gsl_sf_result_struct
He_zero_tab = [1.7320508075688772, 0.7419637843027258, 2.3344142183389773, 1.355626179974266, 2.8569700138728056, 0.6167065901925941, 1.8891758777537107, 3.324257433552119, 1.1544053947399682, 2.366759410734541, 3.7504397177257425, 0.5390798113513751, 1.636519042435108, 2.8024858612875416, 4.1445471861258945, 1.0232556637891326, 2.07684797867783, 3.20542900285647, 4.512745863399783, 0.48493570751549764, 1.4659890943911582, 2.4843258416389546, 3.581823483551927, 4.859462828332312, 0.928868997381064, 1.876035020154846, 2.865123160643645, 3.936166607129977, 5.1880012243748705, 0.44440300194413895, 1.3403751971516167, 2.2594644510007993, 3.2237098287700974, 4.2718258479322815, 5.500901704467748, 0.85667949351945, 1.7254183795882392, 2.620689973432215, 3.5634443802816342, 4.591398448936521, 5.8001672523865, 0.41259045795460186, 1.242688955485464, 2.088344745701944, 2.9630365798386675, 3.886924575059769, 4.896936397345565, 6.087409546901291, 0.799129068324548, 1.6067100690287297, 2.432436827009758, 3.2890824243987664, 4.1962077112690155, 5.190093591304781, 6.363947888829839, 0.3867606045005573, 1.1638291005549648, 1.9519803457163334, 2.7602450476307014, 3.600873624171548, 4.492955302520011, 5.472225705949343, 6.630878198393129, 0.7518426007038962, 1.5098833077967408, 2.281019440252989, 3.0737971753281936, 3.90006571719801, 4.778531589629984, 5.744460078659406, 6.889122439895332, 0.3652457555076976, 1.0983955180915013, 1.8397799215086454, 2.5958336889112403, 3.374736535778091, 4.1880202316294035, 5.05407268544274, 6.0077459113595975, 7.139464849146479, 0.7120850440423799, 1.4288766760783729, 2.155502761316935, 2.898051276515753, 3.6644165474506383, 4.465872626831032, 5.320536377336038, 6.262891156513252, 7.382579024030432, 0.3469641570813559, 1.0429453488027511, 1.7452473208141268, 2.458663611172368, 3.1890148165533896, 3.9439673506573163, 4.734581334046055, 5.5787388058932015, 6.510590157013654, 7.619048541679758]
H_zero_tab = [1.224744871391589, 0.5246476232752904, 1.6506801238857844, 0.9585724646138185, 2.0201828704560856, 0.4360774119276165, 1.335849074013697, 2.3506049736744923, 0.8162878828589647, 1.6735516287674714, 2.6519613568352334, 0.3811869902073221, 1.1571937124467802, 1.981656756695843, 2.930637420257244, 0.7235510187528376, 1.468553289216668, 2.266580584531843, 3.1909932017815277, 0.3429013272237046, 1.0366108297895136, 1.7566836492998819, 2.5327316742327897, 3.4361591188377374, 0.6568095668820998, 1.3265570844949328, 2.0259480158257555, 2.783290099781652, 3.6684708465595826, 0.31424037625435913, 0.9477883912401638, 1.5976826351526048, 2.2795070805010598, 3.0206370251208896, 3.889724897869782, 0.6057638791710601, 1.2200550365907483, 1.8531076516015121, 2.519735685678238, 3.24660897837241, 4.10133759617864, 0.2917455106725621, 0.8787137873293994, 1.4766827311411408, 2.095183258507717, 2.7484707249854026, 3.4626569336022706, 4.304448570473632, 0.5650695832555758, 1.1361155852109206, 1.7199925751864888, 2.3257324861738575, 2.967166927905603, 3.6699503734044527, 4.499990707309392, 0.27348104613815244, 0.8229514491446559, 1.3802585391988809, 1.9517879909162539, 2.5462021578474814, 3.176999161979956, 3.869447904860123, 4.688738939305819, 0.5316330013426547, 1.0676487257434506, 1.6129243142212313, 2.173502826666621, 2.7577629157038888, 3.378932091141494, 4.0619466758754745, 4.871345193674403, 0.2582677505190968, 0.7766829192674116, 1.3009208583896175, 1.835531604261629, 2.386299089166686, 2.961377505531607, 3.573769068486266, 4.248117873568127, 5.048364008874467, 0.5035201634238882, 1.0103683871343114, 1.524170619393533, 2.0492317098506194, 2.591133789794543, 3.157848818347602, 3.76218735196402, 4.428532806603779, 5.220271690537482, 0.24534070830090124, 0.7374737285453944, 1.234076215395323, 1.7385377121165861, 2.2549740020892757, 2.7888060584281305, 3.3478545673832163, 3.944764040115625, 4.603682449550744, 5.387480890011233]

def gsl_sf_hermite_prob_e(n, x, result):
    if n < 0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif n == 0:
        result.val = 1.0
        result.err = 0.0
        return 0
    elif n == 1:
        result.val = x
        result.err = 0.0
        return 0
    elif x == 0.0:
        if n & 1:
            result.val = 0.0
            result.err = 0.0
            return 0
        else:
            status = 0
            if n - 1 > 300:
                status = 16
                result.val = -_inf if _idiv(n, 2) & 1 else _inf
                result.err = _inf
            else:
                gsl_sf_doublefact_e(n - 1 & 4294967295, result)
                if _idiv(n, 2) & 1:
                    result.val = -result.val
            return status
    else:
        status = 0
        abs_x = abs(x)
        thresh1 = (1.6179238213760842e+308 / abs_x if abs_x else _fdiv(1.6179238213760842e+308, abs_x)) if abs_x > 1.0 else 1.7976931348623157e+308
        thresh2 = 1.6179238213760842e+308
        p_n0 = 1.0
        p_n1 = x
        p_n = p_n1
        e_n0 = 2.220446049250313e-16
        e_n1 = abs(x) * 2.220446049250313e-16
        e_n = e_n1
        for j in range(1, n):
            if abs(p_n1) > thresh1 or abs(p_n0) > (thresh2 / j if j else _fdiv(thresh2, j)):
                status = 16
                break
            p_n = x * p_n1 - j * p_n0
            p_n0 = p_n1
            p_n1 = p_n
            e_n = abs(x) * e_n1 + j * e_n0
            e_n0 = e_n1
            e_n1 = e_n
        result.val = p_n
        result.err = e_n + abs(result.val) * 2.220446049250313e-16
        return status

def gsl_sf_hermite_prob(n, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_hermite_prob_e(n, x, result)
    if status != 0:
        gsl_error('gsl_sf_hermite_prob_e(n, x, &result)', status)
        return result.val
    return result.val

def gsl_sf_hermite_prob_deriv_e(m, n, x, result):
    if n < 0 or m < 0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif n < m:
        result.val = 0.0
        result.err = 0.0
        return 0
    else:
        f = gsl_sf_choose(n & 4294967295, m & 4294967295) * gsl_sf_fact(m & 4294967295)
        He = gsl_sf_result_struct()
        status = gsl_sf_hermite_prob_e(n - m, x, He)
        if status == 0:
            result.val = He.val * f
            result.err = He.err * f + 2.220446049250313e-16 * abs(result.val)
        else:
            result.val = He.val
            result.err = _inf
        return status

def gsl_sf_hermite_prob_deriv(m, n, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_hermite_prob_deriv_e(m, n, x, result)
    if status != 0:
        gsl_error('gsl_sf_hermite_prob_deriv_e(m, n, x, &result)', status)
        return result.val
    return result.val

def gsl_sf_hermite_e(n, x, result):
    if n < 0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif n == 0:
        result.val = 1.0
        result.err = 0.0
        return 0
    elif n == 1:
        result.val = 2.0 * x
        result.err = 0.0
        return 0
    elif x == 0.0:
        if n & 1:
            result.val = 0.0
            result.err = 0.0
            return 0
        else:
            status = 0
            m = n >> 1
            if n - 1 > 300:
                status = 16
                result.val = -_inf if m & 1 else _inf
                result.err = _inf
            else:
                f = gsl_pow_int(2.0, m)
                gsl_sf_doublefact_e(n - 1 & 4294967295, result)
                if result.val > (1.6179238213760842e+308 / f if f else _fdiv(1.6179238213760842e+308, f)):
                    status = 16
                    result.val = -_inf if m & 1 else _inf
                    result.err = _inf
                else:
                    result.val *= f
                    result.err *= f
                    if m & 1:
                        result.val = -result.val
            return status
    else:
        status = 0
        two_x = 2.0 * x
        abs_two_x = abs(two_x)
        thresh1 = (1.6179238213760842e+308 / abs_two_x if abs_two_x else _fdiv(1.6179238213760842e+308, abs_two_x)) if abs_two_x > 1.0 else 1.7976931348623157e+308
        thresh2 = 8.089619106880421e+307
        p_n0 = 1.0
        p_n1 = two_x
        p_n = p_n1
        e_n0 = 2.220446049250313e-16
        e_n1 = 2.0 * abs(x) * 2.220446049250313e-16
        e_n = e_n1
        for j in range(1, n - 1 + 1):
            if abs(p_n1) > thresh1 or abs(p_n0) > (thresh2 / j if j else _fdiv(thresh2, j)):
                status = 16
                break
            p_n = two_x * p_n1 - 2.0 * j * p_n0
            p_n0 = p_n1
            p_n1 = p_n
            e_n = 2.0 * (abs(x) * e_n1 + j * e_n0)
            e_n0 = e_n1
            e_n1 = e_n
        result.val = p_n
        result.err = e_n + abs(result.val) * 2.220446049250313e-16
        return status

def gsl_sf_hermite(n, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_hermite_e(n, x, result)
    if status != 0:
        gsl_error('gsl_sf_hermite_e(n, x, &result)', status)
        return result.val
    return result.val

def gsl_sf_hermite_deriv_e(m, n, x, result):
    if n < 0 or m < 0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif n < m:
        result.val = 0.0
        result.err = 0.0
        return 0
    else:
        f = gsl_sf_choose(n & 4294967295, m & 4294967295) * gsl_sf_fact(m & 4294967295) * gsl_sf_pow_int(2.0, m)
        H = gsl_sf_result_struct()
        status = gsl_sf_hermite_e(n - m, x, H)
        if status == 0:
            result.val = H.val * f
            result.err = H.err * f + 2.220446049250313e-16 * abs(result.val)
        else:
            result.val = H.val
            result.err = _inf
        return status

def gsl_sf_hermite_deriv(m, n, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_hermite_deriv_e(m, n, x, result)
    if status != 0:
        gsl_error('gsl_sf_hermite_deriv_e(m, n, x, &result)', status)
        return result.val
    return result.val

def gsl_sf_hermite_func_e(n, x, result):
    if n < 0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif x == 0.0:
        if n & 1:
            result.val = 0.0
            result.err = 0.0
            return 0
        else:
            f = -1.0 if _idiv(n, 2) & 1 else 1.0
            for j in range(1, n, 2):
                f *= _sqrt(_fdiv(j, j + 1.0))
            result.val = _fdiv(f, _sqrt(1.772453850905516))
            result.err = 2.220446049250313e-16 * abs(result.val)
            return 0
    elif n == 0:
        result.val = _fdiv(_exp(-0.5 * x * x), _sqrt(1.772453850905516))
        result.err = 2.220446049250313e-16 * abs(result.val)
        return 0
    elif n == 1:
        result.val = _fdiv(1.4142135623730951 * x * _exp(-0.5 * x * x), _sqrt(1.772453850905516))
        result.err = 2.220446049250313e-16 * abs(result.val)
        return 0
    else:
        hi2 = _fdiv(1.0, _sqrt(1.772453850905516))
        hi1 = 1.4142135623730951 * x * hi2
        hi = 0.0
        sum_log_scale = 0.0
        for i in range(2, n + 1):
            hi = _sqrt(2.0 / i if i else _fdiv(2.0, i)) * x * hi1 - _sqrt((i - 1.0) / i if i else _fdiv(i - 1.0, i)) * hi2
            hi2 = hi1
            hi1 = hi
            abshi = abs(hi)
            if abshi > 1.0:
                log_scale = float(_int(_log(abshi) + 0.5) if _log(abshi) >= 0.0 else _int(_log(abshi) - 0.5))
                scale = _exp(-log_scale)
                hi *= scale
                hi1 *= scale
                hi2 *= scale
                sum_log_scale += log_scale
        result.val = hi * _exp(-0.5 * x * x + sum_log_scale)
        result.err = n * 2.220446049250313e-16 * abs(result.val)
        return 0

def gsl_sf_hermite_func(n, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_hermite_func_e(n, x, result)
    if status != 0:
        gsl_error('gsl_sf_hermite_func_e(n, x, &result)', status)
        return result.val
    return result.val

def gsl_sf_hermite_func_fast_e(n, x, result):
    if n < 1000 or x == 0.0:
        return gsl_sf_hermite_func_e(n, x, result)
    else:
        k = _sqrt(0.5 * n)
        steps = _int(_ceil(6.211 * _sqrt(float(n))))
        dt = 3.141592653589793 / steps if steps else _fdiv(3.141592653589793, steps)
        invn2 = _fdiv(1.0, float(n) * n)
        lngamma = gsl_sf_result_struct()
        if n < 36:
            gsl_sf_lnfact_e(n & 4294967295, lngamma)
            lngamma.val *= 0.5
            lngamma.err *= 0.5
            t = 0.5 * n * _log(float(n)) + 0.28618247146235004
            cs = 0.5 * n
            lngamma.val += cs - t
            lngamma.err += (cs + t) * 2.220446049250313e-16
        else:
            lngamma.val = 0.25 * _log(float(2 * n))
            lngamma.err = (lngamma.val + ((((invn2 / 3360.0 + 0.0003968253968253968) * invn2 + 0.001388888888888889) * invn2 + 0.041666666666666664) / n if n else _fdiv(((invn2 / 3360.0 + 0.0003968253968253968) * invn2 + 0.001388888888888889) * invn2 + 0.041666666666666664, n))) * 2.220446049250313e-16
            lngamma.val -= (((invn2 / 3360.0 - 0.0003968253968253968) * invn2 + 0.001388888888888889) * invn2 - 0.041666666666666664) / n if n else _fdiv(((invn2 / 3360.0 - 0.0003968253968253968) * invn2 + 0.001388888888888889) * invn2 - 0.041666666666666664, n)
        ex = _exp(lngamma.val - n - 0.5 * x * x - 2.0 * x * k)
        cs = float(-1 if n & 1 else 1)
        result.val = 0.5 * ex * cs
        result.err = 0.5 * ex * (lngamma.err + (n + 0.5 * x * x + abs(2.0 * x * k) + 1.0) * 2.220446049250313e-16)
        ex = _exp(lngamma.val - n - 0.5 * x * x + 2.0 * x * k)
        result.val += 0.5 * ex
        result.err += 0.5 * ex * (lngamma.err + (n + 0.5 * x * x + abs(2.0 * x * k) + 1.0) * 2.220446049250313e-16)
        for j in range(1, steps):
            t = j * dt
            cs = _cos(t)
            ex = _exp(lngamma.val - 0.5 * x * x + (2.0 * x * k - n * cs) * cs)
            ex_e = ex * (lngamma.err + 2.220446049250313e-16 * (1.0 + 0.5 * x * x + (abs(2.0 * x * k) + abs(n * cs)) * abs(cs)))
            sn = _sin(t)
            sn2 = _sin(2.0 * t)
            cs = _cos(2.0 * x * k * sn - 0.5 * n * sn2 - n * t)
            cs_e = 1.0 + abs(cs) if 1.0 + abs(cs) < 2.220446049250313e-16 * (abs(cs) + (abs(2.0 * x * k * sn) + abs(0.5 * n * sn2) + n * t) * abs(_sin(2.0 * x * k * sn - 0.5 * n * sn2 - n * t))) else 2.220446049250313e-16 * (abs(cs) + (abs(2.0 * x * k * sn) + abs(0.5 * n * sn2) + n * t) * abs(_sin(2.0 * x * k * sn - 0.5 * n * sn2 - n * t)))
            result.val += ex * cs
            result.err += ex * cs_e + ex_e * abs(cs) + 2.220446049250313e-16 * abs(ex * cs)
        result.val *= 0.3183098861837907 * dt
        result.err = 0.3183098861837907 * dt * result.err + 2.220446049250313e-16 * abs(result.val)
        return 0

def gsl_sf_hermite_func_fast(n, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_hermite_func_fast_e(n, x, result)
    if status != 0:
        gsl_error('gsl_sf_hermite_func_fast_e(n, x, &result)', status)
        return result.val
    return result.val

def gsl_sf_hermite_prob_array(nmax, x, result_array):
    result_array_b, result_array_o = result_array or _N
    if nmax < 0:
        gsl_error('domain error', 1)
        return 1
    elif nmax == 0:
        result_array_b[result_array_o] = 1.0
        return 0
    elif nmax == 1:
        result_array_b[result_array_o] = 1.0
        result_array_b[result_array_o + 1] = x
        return 0
    else:
        status = 0
        abs_x = abs(x)
        thresh1 = (1.6179238213760842e+308 / abs_x if abs_x else _fdiv(1.6179238213760842e+308, abs_x)) if abs_x > 1.0 else 1.7976931348623157e+308
        thresh2 = 1.6179238213760842e+308
        p_n0 = 1.0
        p_n1 = x
        p_n = p_n1
        result_array_b[result_array_o] = 1.0
        result_array_b[result_array_o + 1] = x
        for j in range(1, nmax):
            if abs(p_n1) > thresh1 or abs(p_n0) > (thresh2 / j if j else _fdiv(thresh2, j)):
                status = 16
                break
            p_n = x * p_n1 - j * p_n0
            p_n0 = p_n1
            p_n1 = p_n
            result_array_b[result_array_o + (j + 1)] = p_n
        return status

def gsl_sf_hermite_prob_array_deriv(m, nmax, x, result_array):
    result_array_b, result_array_o = result_array or _N
    if nmax < 0 or m < 0:
        gsl_error('domain error', 1)
        return 1
    elif m == 0:
        gsl_sf_hermite_prob_array(nmax, x, result_array)
        return 0
    elif nmax < m:
        for j in range(nmax + 1):
            result_array_b[result_array_o + j] = 0.0
        return 0
    elif nmax == m:
        for j in range(m):
            result_array_b[result_array_o + j] = 0.0
        result_array_b[result_array_o + nmax] = gsl_sf_fact(m & 4294967295)
        return 0
    elif nmax == m + 1:
        for j in range(m):
            result_array_b[result_array_o + j] = 0.0
        result_array_b[result_array_o + (nmax - 1)] = gsl_sf_fact(m & 4294967295)
        result_array_b[result_array_o + nmax] = result_array_b[result_array_o + (nmax - 1)] * (m + 1) * x
        return 0
    else:
        p_n0 = gsl_sf_fact(m & 4294967295)
        p_n1 = p_n0 * (m + 1) * x
        p_n = p_n1
        for j in range(m):
            result_array_b[result_array_o + j] = 0.0
        result_array_b[result_array_o + m] = p_n0
        result_array_b[result_array_o + (m + 1)] = p_n1
        for j in range(m + 1, nmax - 1 + 1):
            p_n = _fdiv((x * p_n1 - j * p_n0) * (j + 1.0), j - m + 1.0)
            p_n0 = p_n1
            p_n1 = p_n
            result_array_b[result_array_o + (j + 1)] = p_n
        return 0

def gsl_sf_hermite_prob_deriv_array(mmax, n, x, result_array):
    result_array_b, result_array_o = result_array or _N
    if n < 0 or mmax < 0:
        gsl_error('domain error', 1)
        return 1
    elif n == 0:
        result_array_b[result_array_o] = 1.0
        for j in range(1, mmax + 1):
            result_array_b[result_array_o + j] = 0.0
        return 0
    elif n == 1 and mmax > 0:
        result_array_b[result_array_o] = x
        result_array_b[result_array_o + 1] = 1.0
        for j in range(2, mmax + 1):
            result_array_b[result_array_o + j] = 0.0
        return 0
    elif mmax == 0:
        result_array_b[result_array_o] = gsl_sf_hermite_prob(n, x)
        return 0
    elif mmax == 1:
        result_array_b[result_array_o] = gsl_sf_hermite_prob(n, x)
        result_array_b[result_array_o + 1] = n * gsl_sf_hermite_prob(n - 1, x)
        return 0
    else:
        k = 0 if 0 > n - mmax else n - mmax
        p_n0 = gsl_sf_hermite_prob(k, x)
        p_n1 = gsl_sf_hermite_prob(k + 1, x)
        p_n = p_n1
        for j in range(n + 1, mmax + 1):
            result_array_b[result_array_o + j] = 0.0
        result_array_b[result_array_o + (n if n < mmax else mmax)] = p_n0
        result_array_b[result_array_o + ((n if n < mmax else mmax) - 1)] = p_n1
        for j in range((mmax if mmax < n else n) - 1, 0, -1):
            k += 1
            p_n = x * p_n1 - k * p_n0
            p_n0 = p_n1
            p_n1 = p_n
            result_array_b[result_array_o + (j - 1)] = p_n
        p_n = 1.0
        for j in range(1, (n if n < mmax else mmax) + 1):
            p_n = p_n * (n - j + 1)
            result_array_b[result_array_o + j] = p_n * result_array_b[result_array_o + j]
        return 0

def gsl_sf_hermite_prob_series_e(n, x, a, result):
    a_b, a_o = a or _N
    if n < 0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif n == 0:
        result.val = a_b[a_o]
        result.err = 0.0
        return 0
    elif n == 1:
        result.val = a_b[a_o] + a_b[a_o + 1] * x
        result.err = 4.440892098500626e-16 * (abs(a_b[a_o]) + abs(a_b[a_o + 1] * x))
        return 0
    else:
        b0 = 0.0
        b1 = 0.0
        btmp = 0.0
        e0 = 0.0
        e1 = 0.0
        etmp = e1
        for j in range(n, 0 - 1, -1):
            btmp = b0
            b0 = a_b[a_o + j] + x * b0 - (j + 1) * b1
            b1 = btmp
            etmp = e0
            e0 = 2.220446049250313e-16 * abs(a_b[a_o + j]) + abs(x) * e0 + (j + 1) * e1
            e1 = etmp
        result.val = b0
        result.err = e0 + abs(b0) * 2.220446049250313e-16
        return 0

def gsl_sf_hermite_prob_series(n, x, a):
    result = gsl_sf_result_struct()
    status = gsl_sf_hermite_prob_series_e(n, x, a, result)
    if status != 0:
        gsl_error('gsl_sf_hermite_prob_series_e(n, x, a, &result)', status)
        return result.val
    return result.val

def gsl_sf_hermite_array(nmax, x, result_array):
    result_array_b, result_array_o = result_array or _N
    if nmax < 0:
        gsl_error('domain error', 1)
        return 1
    elif nmax == 0:
        result_array_b[result_array_o] = 1.0
        return 0
    elif nmax == 1:
        result_array_b[result_array_o] = 1.0
        result_array_b[result_array_o + 1] = 2.0 * x
        return 0
    else:
        status = 0
        two_x = 2.0 * x
        abs_two_x = abs(two_x)
        thresh1 = (1.6179238213760842e+308 / abs_two_x if abs_two_x else _fdiv(1.6179238213760842e+308, abs_two_x)) if abs_two_x > 1.0 else 1.7976931348623157e+308
        thresh2 = 8.089619106880421e+307
        p_n0 = 1.0
        p_n1 = two_x
        p_n = p_n1
        result_array_b[result_array_o] = 1.0
        result_array_b[result_array_o + 1] = 2.0 * x
        for j in range(1, nmax):
            if abs(p_n1) > thresh1 or abs(p_n0) > (thresh2 / j if j else _fdiv(thresh2, j)):
                status = 16
            p_n = two_x * p_n1 - 2.0 * j * p_n0
            p_n0 = p_n1
            p_n1 = p_n
            result_array_b[result_array_o + (j + 1)] = p_n
        return status

def gsl_sf_hermite_array_deriv(m, nmax, x, result_array):
    result_array_b, result_array_o = result_array or _N
    if nmax < 0 or m < 0:
        gsl_error('domain error', 1)
        return 1
    elif m == 0:
        gsl_sf_hermite_array(nmax, x, result_array)
        return 0
    elif nmax < m:
        for j in range(nmax + 1):
            result_array_b[result_array_o + j] = 0.0
        return 0
    elif nmax == m:
        for j in range(m):
            result_array_b[result_array_o + j] = 0.0
        result_array_b[result_array_o + nmax] = gsl_sf_pow_int(2.0, m) * gsl_sf_fact(m & 4294967295)
        return 0
    elif nmax == m + 1:
        for j in range(m):
            result_array_b[result_array_o + j] = 0.0
        result_array_b[result_array_o + (nmax - 1)] = gsl_sf_pow_int(2.0, m) * gsl_sf_fact(m & 4294967295)
        result_array_b[result_array_o + nmax] = result_array_b[result_array_o + (nmax - 1)] * 2.0 * (m + 1) * x
        return 0
    else:
        p_n0 = gsl_sf_pow_int(2.0, m) * gsl_sf_fact(m & 4294967295)
        p_n1 = p_n0 * 2.0 * (m + 1) * x
        for j in range(m):
            result_array_b[result_array_o + j] = 0.0
        result_array_b[result_array_o + m] = p_n0
        result_array_b[result_array_o + (m + 1)] = p_n1
        for j in range(m + 1, nmax):
            p_n = _fdiv((x * p_n1 - j * p_n0) * 2.0 * (j + 1.0), j - m + 1.0)
            p_n0 = p_n1
            p_n1 = p_n
            result_array_b[result_array_o + (j + 1)] = p_n
        return 0

def gsl_sf_hermite_deriv_array(mmax, n, x, result_array):
    result_array_b, result_array_o = result_array or _N
    if n < 0 or mmax < 0:
        gsl_error('domain error', 1)
        return 1
    elif n == 0:
        result_array_b[result_array_o] = 1.0
        for j in range(1, mmax + 1):
            result_array_b[result_array_o + j] = 0.0
        return 0
    elif n == 1 and mmax > 0:
        result_array_b[result_array_o] = 2.0 * x
        result_array_b[result_array_o + 1] = 1.0
        for j in range(2, mmax + 1):
            result_array_b[result_array_o + j] = 0.0
        return 0
    elif mmax == 0:
        result_array_b[result_array_o] = gsl_sf_hermite(n, x)
        return 0
    elif mmax == 1:
        result_array_b[result_array_o] = gsl_sf_hermite(n, x)
        result_array_b[result_array_o + 1] = 2 * n * gsl_sf_hermite(n - 1, x)
        return 0
    else:
        k = 0 if 0 > n - mmax else n - mmax
        p_n0 = gsl_sf_hermite(k, x)
        p_n1 = gsl_sf_hermite(k + 1, x)
        p_n = p_n1
        for j in range(n + 1, mmax + 1):
            result_array_b[result_array_o + j] = 0.0
        result_array_b[result_array_o + (n if n < mmax else mmax)] = p_n0
        result_array_b[result_array_o + ((n if n < mmax else mmax) - 1)] = p_n1
        for j in range((mmax if mmax < n else n) - 1, 0, -1):
            k += 1
            p_n = 2.0 * x * p_n1 - 2 * k * p_n0
            p_n0 = p_n1
            p_n1 = p_n
            result_array_b[result_array_o + (j - 1)] = p_n
        p_n = 1.0
        for j in range(1, (n if n < mmax else mmax) + 1):
            p_n *= 2.0 * (n - j + 1.0)
            result_array_b[result_array_o + j] *= p_n
        return 0

def gsl_sf_hermite_series_e(n, x, a, result):
    a_b, a_o = a or _N
    if n < 0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif n == 0:
        result.val = a_b[a_o]
        result.err = 0.0
        return 0
    elif n == 1:
        result.val = a_b[a_o] + a_b[a_o + 1] * 2.0 * x
        result.err = 4.440892098500626e-16 * (abs(a_b[a_o]) + abs(a_b[a_o + 1] * 2.0 * x))
        return 0
    else:
        b0 = 0.0
        b1 = 0.0
        btmp = 0.0
        e0 = 0.0
        e1 = 0.0
        etmp = e1
        for j in range(n, 0 - 1, -1):
            btmp = b0
            b0 = a_b[a_o + j] + 2.0 * x * b0 - 2.0 * (j + 1) * b1
            b1 = btmp
            etmp = e0
            e0 = 2.220446049250313e-16 * abs(a_b[a_o + j]) + abs(2.0 * x) * e0 + 2.0 * (j + 1) * e1
            e1 = etmp
        result.val = b0
        result.err = e0 + abs(b0) * 2.220446049250313e-16
        return 0

def gsl_sf_hermite_series(n, x, a):
    result = gsl_sf_result_struct()
    status = gsl_sf_hermite_series_e(n, x, a, result)
    if status != 0:
        gsl_error('gsl_sf_hermite_series_e(n, x, a, &result)', status)
        return result.val
    return result.val

def gsl_sf_hermite_func_array(nmax, x, result_array):
    result_array_b, result_array_o = result_array or _N
    if nmax < 0:
        gsl_error('domain error', 1)
        return 1
    elif nmax == 0:
        result_array_b[result_array_o] = _fdiv(_exp(-0.5 * x * x), _sqrt(1.772453850905516))
        return 0
    elif nmax == 1:
        result_array_b[result_array_o] = _fdiv(_exp(-0.5 * x * x), _sqrt(1.772453850905516))
        result_array_b[result_array_o + 1] = result_array_b[result_array_o] * 1.4142135623730951 * x
        return 0
    else:
        arg = -0.5 * x * x
        hi2 = _fdiv(1.0, _sqrt(1.772453850905516))
        hi1 = 1.4142135623730951 * x * hi2
        hi = 0.0
        sum_log_scale = 0.0
        result_array_b[result_array_o] = _exp(arg) * hi2
        result_array_b[result_array_o + 1] = result_array_b[result_array_o] * 1.4142135623730951 * x
        for i in range(2, nmax + 1):
            hi = _sqrt(2.0 / i if i else _fdiv(2.0, i)) * x * hi1 - _sqrt((i - 1.0) / i if i else _fdiv(i - 1.0, i)) * hi2
            hi2 = hi1
            hi1 = hi
            abshi = abs(hi)
            if abshi > 1.0:
                log_scale = float(_int(_log(abshi) + 0.5) if _log(abshi) >= 0.0 else _int(_log(abshi) - 0.5))
                scale = _exp(-log_scale)
                hi *= scale
                hi1 *= scale
                hi2 *= scale
                sum_log_scale += log_scale
            result_array_b[result_array_o + i] = hi * _exp(arg + sum_log_scale)
        return 0

def gsl_sf_hermite_func_series_e(n, x, a, result):
    a_b, a_o = a or _N
    if n < 0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif n == 0:
        result.val = _fdiv(a_b[a_o] * _exp(-0.5 * x * x), _sqrt(1.772453850905516))
        result.err = 2.220446049250313e-16 * abs(result.val)
        return 0
    elif n == 1:
        result.val = _fdiv((a_b[a_o] + a_b[a_o + 1] * 1.4142135623730951 * x) * _exp(-0.5 * x * x), _sqrt(1.772453850905516))
        result.err = _fdiv(4.440892098500626e-16 * (abs(a_b[a_o]) + abs(a_b[a_o + 1] * 1.4142135623730951 * x)) * _exp(-0.5 * x * x), _sqrt(1.772453850905516))
        return 0
    else:
        b0 = 0.0
        b1 = 0.0
        btmp = 0.0
        e0 = 0.0
        e1 = 0.0
        etmp = e1
        for j in range(n, 0 - 1, -1):
            btmp = b0
            b0 = a_b[a_o + j] + _sqrt(_fdiv(2.0, j + 1)) * x * b0 - _sqrt(_fdiv(j + 1.0, j + 2.0)) * b1
            b1 = btmp
            etmp = e0
            e0 = 2.220446049250313e-16 * abs(a_b[a_o + j]) + _sqrt(_fdiv(2.0, j + 1)) * abs(x) * e0 + _sqrt(_fdiv(j + 1.0, j + 2.0)) * e1
            e1 = etmp
        result.val = _fdiv(b0 * _exp(-0.5 * x * x), _sqrt(1.772453850905516))
        result.err = e0 + abs(result.val) * 2.220446049250313e-16
        return 0

def gsl_sf_hermite_func_series(n, x, a):
    result = gsl_sf_result_struct()
    status = gsl_sf_hermite_func_series_e(n, x, a, result)
    if status != 0:
        gsl_error('gsl_sf_hermite_func_series_e(n, x, a, &result)', status)
        return result.val
    return result.val

def gsl_sf_hermite_func_der_e(m, n, x, result):
    if m < 0 or n < 0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif m == 0:
        return gsl_sf_hermite_func_e(n, x, result)
    elif m == 1:
        hi2 = _fdiv(1.0, _sqrt(1.772453850905516))
        hi1 = 1.4142135623730951 * x * hi2
        hi = hi2 if n == 0 else hi1
        sum_log_scale = 0.0
        for i in range(2, n + 1):
            hi = _sqrt(2.0 / i if i else _fdiv(2.0, i)) * x * hi1 - _sqrt((i - 1.0) / i if i else _fdiv(i - 1.0, i)) * hi2
            hi2 = hi1
            hi1 = hi
            abshi = abs(hi)
            if abshi > 1.0:
                log_scale = float(_int(_log(abshi) + 0.5) if _log(abshi) >= 0.0 else _int(_log(abshi) - 0.5))
                scale = _exp(-log_scale)
                hi *= scale
                hi1 *= scale
                hi2 *= scale
                sum_log_scale += log_scale
        t1 = _sqrt(2.0 * n) * hi2
        t2 = x * hi
        L = -0.5 * x * x + sum_log_scale
        e = _exp(L)
        result.val = (t1 - t2) * e
        result.err = 2.220446049250313e-16 * ((n + 2.0) * (abs(t1) + abs(t2)) * e + (0.5 * x * x + abs(sum_log_scale)) * abs(result.val))
        return 0
    else:
        h0 = 1.0
        h1 = x
        eh0 = 2.220446049250313e-16
        eh1 = 2.220446049250313e-16
        p0 = 1.0
        p1 = 1.4142135623730951 * x
        ep0 = 2.220446049250313e-16
        ep1 = 3.1401849173675503e-16
        f = 1.0
        for j in range(1 if 1 > n - m + 1 else n - m + 1, n + 1):
            f *= _sqrt(2.0 * j)
        if m > n:
            f = -f if m - n & 1 else f
            for j in range(n if n < m - n else m - n):
                f *= _fdiv(m - j, j + 1.0)
        for j in range(1, m - n + 1):
            b = x * h1 - j * h0
            h0 = h1
            h1 = b
            b = abs(x) * eh1 + j * eh0
            eh0 = eh1
            eh1 = b
        b = 0.0
        for j in range(1, n - m + 1):
            b = _fdiv(1.4142135623730951 * x * p1 - _sqrt(float(j)) * p0, _sqrt(j + 1.0))
            p0 = p1
            p1 = b
            b = _fdiv(1.4142135623730951 * abs(x) * ep1 + _sqrt(float(j)) * ep0, _sqrt(j + 1.0))
            ep0 = ep1
            ep1 = b
        b = 0.0
        r = 0.0
        er = 0.0
        for j in range(0 if 0 > m - n else m - n, m + 1):
            r += f * h0 * p0
            er += eh0 * abs(f * p0) + ep0 * abs(f * h0) + 2.220446049250313e-16 * abs(f * h0 * p0)
            b = x * h1 - (j + 1.0) * h0
            h0 = h1
            h1 = b
            b = 0.5 * (abs(x) * eh1 + (j + 1.0) * eh0)
            eh0 = eh1
            eh1 = b
            b = _fdiv(1.4142135623730951 * x * p1 - _sqrt(n - m + j + 1.0) * p0, _sqrt(n - m + j + 2.0))
            p0 = p1
            p1 = b
            b = _fdiv(0.5 * (1.4142135623730951 * abs(x) * ep1 + _sqrt(n - m + j + 1.0) * ep0), _sqrt(n - m + j + 2.0))
            ep0 = ep1
            ep1 = b
            f *= _fdiv(_fdiv(-(m - j), j + 1.0), _sqrt(n - m + j + 1.0)) * 0.7071067811865476
        result.val = _fdiv(r * _exp(-0.5 * x * x), _sqrt(1.772453850905516))
        result.err = er * abs(_fdiv(_exp(-0.5 * x * x), _sqrt(1.772453850905516))) + 2.220446049250313e-16 * abs(result.val)
        return 0

def gsl_sf_hermite_func_der(m, n, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_hermite_func_der_e(m, n, x, result)
    if status != 0:
        gsl_error('gsl_sf_hermite_func_der_e(m, n, x, &result)', status)
        return result.val
    return result.val

def H_zero_init(n, k):
    p = 1.0
    x = 1.0
    y = 1.0
    if k == 1 and n > 50:
        x = _fdiv(1.0, _sqrt((n - 1) / 6.0)) if n & 1 else _fdiv(1.0, _sqrt(0.5 * n))
    else:
        p = -0.7937005259840998 * gsl_sf_airy_zero_Ai(_idiv(n, 2) - k + 1 & 4294967295)
        x = _sqrt(2 * n + 1.0)
        y = _pow(2 * n + 1.0, 0.16666666666666666)
        x = x - (p / y if y else _fdiv(p, y)) - _fdiv(0.1 * p * p, x * y * y) + _fdiv(0.03214285714285714 - p * p * p * 11.0 / 350.0, x * x * x) + (_fdiv(p * 277.0 / 12600.0 - gsl_sf_pow_int(p, 4) * 823.0 / 63000.0, gsl_sf_pow_int(x, 4)) / y if y else _fdiv(_fdiv(p * 277.0 / 12600.0 - gsl_sf_pow_int(p, 4) * 823.0 / 63000.0, gsl_sf_pow_int(x, 4)), y))
    p = _acos(_fdiv(x, _sqrt(2 * n + 1.0)))
    y = _fdiv(3.141592653589793 * (-2 * (_idiv(n, 2) - k) - 1.5), n + 0.5)
    if gsl_fcmp(y, _sin(2.0 * p) - 2.0 * p, 1.4901161193847656e-08) == 0:
        return x
    if y > -2.220446049250313e-16:
        return _sqrt(2 * n + 1.0)
    if p < 2.220446049250313e-16:
        p = 2.220446049250313e-16
    if p > 1.5707963267948966:
        p = 1.5707963267948966
    if _sin(2.0 * p) - 2.0 * p > y:
        x = (_sin(2.0 * p) - 2.0 * p - y) / 4.0 if (_sin(2.0 * p) - 2.0 * p - y) / 4.0 > 1.4901161193847656e-08 else 1.4901161193847656e-08
        while True:
            x *= 2.0
            p += x
            if not _sin(2.0 * p) - 2.0 * p > y:
                break
    while True:
        x = p
        p -= _fdiv(_sin(2.0 * p) - 2.0 * p - y, 2.0 * _cos(2.0 * p) - 2.0)
        if p < 0.0 or p > 1.5707963267948966:
            p = 1.5707963267948966
        if not gsl_fcmp(x, p, 2.220446049250313e-14) != 0:
            break
    return _sqrt(2 * n + 1.0) * _cos(p)

def gsl_sf_hermite_prob_zero_e(n, s, result):
    if (n <= 0 or s < 0) or s > _idiv(n, 2):
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif s == 0:
        if n & 1 == 1:
            result.val = 0.0
            result.err = 0.0
            return 0
        else:
            result.val = _nan
            result.err = _nan
            gsl_error('domain error', 1)
            return 1
    elif n == 2:
        result.val = 1.0
        result.err = 0.0
        return 0
    elif n < 21:
        result.val = He_zero_tab[(_idiv(n, 2) if n & 1 else 0) + _idiv(n, 2) * (_idiv(n, 2) - 1) + s - 2]
        result.err = 2.220446049250313e-16 * result.val
        return 0
    else:
        d = 1.0
        x = 1.0
        x0 = 1.0
        x = H_zero_init(n, s) * 1.4142135623730951
        while True:
            x0 = x
            d = 0.0
            for j in range(1, n):
                d = _fdiv(j, x - d)
            x -= (x - d) / n if n else _fdiv(x - d, n)
            if not gsl_fcmp(x, x0, 2.220446049250313e-15) != 0:
                break
        result.val = x
        result.err = 4.440892098500626e-16 * x + abs(x - x0)
        return 0

def gsl_sf_hermite_prob_zero(n, s):
    result = gsl_sf_result_struct()
    status = gsl_sf_hermite_prob_zero_e(n, s, result)
    if status != 0:
        gsl_error('gsl_sf_hermite_prob_zero_e(n, s, &result)', status)
        return result.val
    return result.val

def gsl_sf_hermite_zero_e(n, s, result):
    if (n <= 0 or s < 0) or s > _idiv(n, 2):
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif s == 0:
        if n & 1 == 1:
            result.val = 0.0
            result.err = 0.0
            return 0
        else:
            result.val = _nan
            result.err = _nan
            gsl_error('domain error', 1)
            return 1
    elif n == 2:
        result.val = 0.7071067811865476
        result.err = 0.0
        return 0
    elif n < 21:
        result.val = H_zero_tab[(_idiv(n, 2) if n & 1 else 0) + _idiv(n, 2) * (_idiv(n, 2) - 1) + s - 2]
        result.err = 2.220446049250313e-16 * result.val
        return 0
    else:
        d = 1.0
        x = 1.0
        x0 = 1.0
        x = H_zero_init(n, s)
        while True:
            x0 = x
            d = 0.0
            for j in range(1, n):
                d = _fdiv(2 * j, 2.0 * x - d)
            x -= (2.0 * x - d) * 0.5 / n if n else _fdiv((2.0 * x - d) * 0.5, n)
            if not gsl_fcmp(x, x0, 2.220446049250313e-15) != 0:
                break
        result.val = x
        result.err = 4.440892098500626e-16 * x + abs(x - x0)
        return 0

def gsl_sf_hermite_zero(n, s):
    result = gsl_sf_result_struct()
    status = gsl_sf_hermite_zero_e(n, s, result)
    if status != 0:
        gsl_error('gsl_sf_hermite_zero_e(n, s, &result)', status)
        return result.val
    return result.val

def gsl_sf_hermite_func_zero_e(n, s, result):
    return gsl_sf_hermite_zero_e(n, s, result)

def gsl_sf_hermite_func_zero(n, s):
    result = gsl_sf_result_struct()
    status = gsl_sf_hermite_func_zero_e(n, s, result)
    if status != 0:
        gsl_error('gsl_sf_hermite_func_zero_e(n, s, &result)', status)
        return result.val
    return result.val

def gsl_sf_hermite_phys_e(n, x, result):
    return gsl_sf_hermite_e(n, x, result)

def gsl_sf_hermite_phys(n, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_hermite_phys_e(n, x, result)
    if status != 0:
        gsl_error('gsl_sf_hermite_phys_e(n, x, &result)', status)
        return result.val
    return result.val

def gsl_sf_hermite_phys_der_e(m, n, x, result):
    return gsl_sf_hermite_deriv_e(m, n, x, result)

def gsl_sf_hermite_phys_der(m, n, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_hermite_phys_der_e(m, n, x, result)
    if status != 0:
        gsl_error('gsl_sf_hermite_phys_der_e(m, n, x, &result)', status)
        return result.val
    return result.val

def gsl_sf_hermite_phys_array(nmax, x, result_array):
    return gsl_sf_hermite_array(nmax, x, result_array)

def gsl_sf_hermite_phys_series_e(n, x, a, result):
    return gsl_sf_hermite_series_e(n, x, a, result)

def gsl_sf_hermite_phys_series(n, x, a):
    result = gsl_sf_result_struct()
    status = gsl_sf_hermite_phys_series_e(n, x, a, result)
    if status != 0:
        gsl_error('gsl_sf_hermite_phys_series_e(n, x, a, &result)', status)
        return result.val
    return result.val

def gsl_sf_hermite_phys_array_der(m, nmax, x, result_array):
    return gsl_sf_hermite_array_deriv(m, nmax, x, result_array)

def gsl_sf_hermite_phys_der_array(mmax, n, x, result_array):
    return gsl_sf_hermite_deriv_array(mmax, n, x, result_array)

def gsl_sf_hermite_phys_zero_e(n, s, result):
    return gsl_sf_hermite_zero_e(n, s, result)

def gsl_sf_hermite_phys_zero(n, s):
    result = gsl_sf_result_struct()
    status = gsl_sf_hermite_zero_e(n, s, result)
    if status != 0:
        gsl_error('gsl_sf_hermite_zero_e(n, s, &result)', status)
        return result.val
    return result.val

def gsl_sf_hermite_prob_array_der(m, nmax, x, result_array):
    return gsl_sf_hermite_prob_array_deriv(m, nmax, x, result_array)

def gsl_sf_hermite_prob_der_array(mmax, n, x, result_array):
    return gsl_sf_hermite_prob_deriv_array(mmax, n, x, result_array)

def gsl_sf_hermite_prob_der_e(m, n, x, result):
    return gsl_sf_hermite_prob_deriv_e(m, n, x, result)

def gsl_sf_hermite_prob_der(m, n, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_hermite_prob_deriv_e(m, n, x, result)
    if status != 0:
        gsl_error('gsl_sf_hermite_prob_deriv_e(m, n, x, &result)', status)
        return result.val
    return result.val
from .._err import gsl_error
from ..sys.fcmp import gsl_fcmp
from ..sys.pow_int import gsl_pow_int
from ..specfunc.airy_zero import gsl_sf_airy_zero_Ai
from ..specfunc.gamma import gsl_sf_choose
from ..specfunc.gamma_.gamma import gsl_sf_doublefact_e, gsl_sf_fact, gsl_sf_lnfact_e
from ..specfunc.pow_int import gsl_sf_pow_int
