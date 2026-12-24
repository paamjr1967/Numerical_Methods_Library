"""Translated from specfunc/zeta.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2004 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _exp, _fdiv, _floor, _fmod, _idiv, _inf, _int, _log, _nan, _pow, _sin
from .._types import gsl_sf_result_struct

class cheb_series_struct(_Struct):
    __slots__ = ('c', 'order', 'a', 'b', 'order_sp')

    def __init__(self, c=None, order=0, a=0.0, b=0.0, order_sp=0):
        self.c = c
        self.order = order
        self.a = a
        self.b = b
        self.order_sp = order_sp

    def copy(self):
        return cheb_series_struct(self.c, self.order, self.a, self.b, self.order_sp)
_gsl_sf_zeta_e_twopi_pow = [1.0, 95895600.61550902, 9195966217409212.0, 8.81852703658387e+23, 8.45657946717315e+31, 8.109487671573504e+39, 7.77664190949607e+47, 7.457457466828644e+55, 7.151373628461452e+63, 6.85785269327223e+71, 6.576379029540266e+79, 6.306458169130021e+87, 6.047615938853066e+95, 5.799397627482402e+103, 5.56136718695583e+111, 5.333106466365131e+119, 5.114214477385392e+127, 4.9043066898540365e+135]
zeta_xlt1_data = [1.4801867715693156, 0.2501206253988943, 0.009911375021353608, -0.0001208475965667641, -4.7585866367662555e-06, 2.2229946694466392e-07, -2.2237496498030257e-09, -1.0173226513229029e-10, 4.375664345042456e-12, -6.222963259310055e-14, -6.611620100327221e-16, 4.947727953337391e-17, -1.042981909345619e-18, 6.992521616658002e-21]
zeta_xlt1_cs = cheb_series_struct((zeta_xlt1_data, 0), 13, -1.0, 1.0, 8)
zeta_xgt1_data = [19.39185157267241, 9.152532969251075, 0.242789765886738, -0.13390006882620273, 0.05778270640650286, -0.01876259837540023, 0.003940301425832036, -5.81508273158128e-05, -0.00037561489072148206, 0.00018925305481092144, -5.490321996955135e-05, 8.708648400893904e-06, 6.460947792481189e-07, -9.674977391505908e-07, 3.658540076676726e-07, -8.459251642727517e-08, 9.995678614449794e-09, 1.4260036420951117e-09, -1.176196882338288e-09, 3.7114575899785206e-10, -7.475685519421097e-11, 7.85369342091837e-12, 9.982718225968553e-13, -7.527668703019222e-13, 2.195502639396428e-13, -4.193485985283465e-14, 4.634114963593355e-15, 2.374248850904834e-16, -2.7276516388124784e-16, 7.847357013463604e-17]
zeta_xgt1_cs = cheb_series_struct((zeta_xgt1_data, 0), 29, -1.0, 1.0, 17)
zetam1_inter_data = [-21.750943565308848, -5.630368776981218, 0.05280413586842294, -0.01563818091796708, 0.004082184743723558, -0.0010264867349474875, 0.0002604698804098869, -6.761758472099688e-05, 1.7928447258783352e-05, -4.832386513185562e-06, 1.3191378896499929e-06, -3.6376050065633e-07, 1.0114684751319475e-07, -2.832152251418065e-08, 7.977337102520215e-09, -2.258501685539569e-09, 6.422693929501643e-10, -1.833638618461273e-10, 5.253097638952832e-11, -1.5095868704258983e-11, 4.3499754551604925e-12, -1.2559778274819042e-12, 3.6128074007222265e-13, -9.664372392057452e-14]
zetam1_inter_cs = cheb_series_struct((zetam1_inter_data, 0), 22, -1.0, 1.0, 12)
zetam1_pos_int_table = [-1.5, 0.0, 0.6449340668482264, 0.2020569031595943, 0.08232323371113819, 0.03692775514336993, 0.01734306198444914, 0.008349277381922827, 0.00407735619794434, 0.0020083928260822143, 0.0009945751278180853, 0.0004941886041194645, 0.0002460865533080483, 0.00012271334757848915, 6.124813505870483e-05, 3.058823630702049e-05, 1.528225940865187e-05, 7.637197637899763e-06, 3.81729326499984e-06, 1.908212716553939e-06, 9.539620338727962e-07, 4.769329867878064e-07, 2.38450502727733e-07, 1.1921992596531106e-07, 5.960818905125948e-08, 2.980350351465228e-08, 1.4901554828365043e-08, 7.45071178983543e-09, 3.725334024788457e-09, 1.862659723513049e-09, 9.313274324196682e-10, 4.656629065033784e-10, 2.3283118336765053e-10, 1.164155017270052e-10, 5.820772087902701e-11, 2.9103850444971e-11, 1.4551921891041985e-11, 7.275959835057482e-12, 3.637979547378651e-12, 1.818989650307066e-12, 9.094947840263888e-13, 4.547473783042154e-13, 2.2737368458246524e-13, 1.136868407680228e-13, 5.684341987627585e-14, 2.842170976889302e-14, 1.4210854828031608e-14, 7.105427395210853e-15, 3.552713691337114e-15, 1.7763568435791204e-15, 8.881784210930816e-16, 4.440892103143813e-16, 2.220446050798042e-16, 1.1102230251410661e-16, 5.551115124845481e-17, 2.775557562136124e-17, 1.3877787809725232e-17, 6.938893904544153e-18, 3.4694469521659225e-18, 1.7347234760475765e-18, 8.673617380119933e-19, 4.336808690020651e-19, 2.16840434499722e-19, 1.0842021724942414e-19, 5.421010862456646e-20, 2.710505431223469e-20, 1.3552527156101164e-20, 6.77626357804519e-21, 3.388131789020797e-21, 1.694065894509799e-21, 8.470329472546998e-22, 4.235164736272833e-22, 2.1175823681361947e-22, 1.0587911840680233e-22, 5.293955920339871e-23, 2.646977960169853e-23, 1.323488980084899e-23, 6.617444900424404e-24, 3.308722450212172e-24, 1.6543612251060756e-24, 8.271806125530345e-25, 4.135903062765161e-25, 2.0679515313825765e-25, 1.0339757656912871e-25, 5.169878828456431e-26, 2.5849394142282144e-26, 1.2924697071141066e-26, 6.462348535570532e-27, 3.231174267785265e-27, 1.6155871338926325e-27, 8.077935669463163e-28, 4.0389678347315804e-28, 2.0194839173657902e-28, 1.0097419586828951e-28, 5.048709793414476e-29, 2.524354896707238e-29, 1.262177448353619e-29, 6.310887241768095e-30, 3.1554436208840472e-30, 1.5777218104420236e-30, 7.888609052210118e-31]
zeta_neg_int_table = [-0.08333333333333333, 0.008333333333333333, -0.003968253968253968, 0.004166666666666667, -0.007575757575757576, 0.021092796092796094, -0.08333333333333333, 0.4432598039215686, -3.0539543302701198, 26.456212121212122, -281.46014492753625, 3607.5105463980462, -54827.583333333336, 974936.8238505747, -20052695.79668808, 472384867.7216299, -12635724795.916666, 380879311252.4537, -12850850499305.084, 482414483548501.7, -2.0040310656516252e+16, 9.16774360319533e+17, -4.5979888343656505e+19, 2.5180471921451095e+21, -1.5001733492153928e+23, 9.689957887463594e+24, -6.764588237929281e+26, 5.089065946866229e+28, -4.114728879255798e+30, 3.566658209537556e+32, -3.306608987657758e+34, 3.271563423647872e+36, -3.447378255827806e+38, 3.861427983270526e+40, -4.589297443245433e+42, 5.777538634277043e+44, -7.691985875950714e+46, 1.0813635449971654e+49, -1.6029364522008964e+51, 2.5019479041560463e+53, -4.1067052335810215e+55, 7.079877440849458e+57, -1.280454688793951e+60, 2.4267340392333523e+62, -4.814321887404577e+64, 9.987557417572752e+66, -2.1645634868435186e+69, 4.896232703962055e+71, -1.154902392396352e+74, 2.8382249570693706e+76]
hzeta_c = [1.0, 0.08333333333333333, -0.001388888888888889, 3.306878306878307e-05, -8.267195767195768e-07, 2.08767569878681e-08, -5.284190138687493e-10, 1.3382536530684679e-11, -3.3896802963225827e-13, 8.586062056277845e-15, -2.174868698558062e-16, 5.5090028283602295e-18, -1.3954464685812522e-19, 3.534707039629467e-21, -8.953517427037546e-23]
eta_pos_int_table = [0.5, 0.6931471805599453, 0.8224670334241132, 0.9015426773696957, 0.9470328294972459, 0.9721197704469093, 0.9855510912974351, 0.9925938199228302, 0.9962330018526478, 0.9980942975416053, 0.9990395075982715, 0.9995171434980608, 0.9997576851438582, 0.9998785427632652, 0.9999391703459797, 0.9999695512130993, 0.9999847642149061, 0.999992378292041, 0.9999961878696101, 0.9999980935081717, 0.9999990466115816, 0.9999995232582155, 0.9999997616132308, 0.9999998808013184, 0.9999999403988924, 0.999999970198857, 0.999999985099232, 0.9999999925495505, 0.9999999962747534, 0.9999999981373694, 0.9999999990686823, 0.9999999995343404, 0.9999999997671699, 0.9999999998835849, 0.9999999999417925, 0.9999999999708962, 0.9999999999854481, 0.999999999992724, 0.999999999996362, 0.999999999998181, 0.9999999999990905, 0.9999999999995453, 0.9999999999997726, 0.9999999999998863, 0.9999999999999432, 0.9999999999999716, 0.9999999999999858, 0.9999999999999929, 0.9999999999999964, 0.9999999999999982, 0.9999999999999991, 0.9999999999999996, 0.9999999999999998, 0.9999999999999999, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0]
eta_neg_int_table = [0.25, -0.125, 0.25, -1.0625, 7.75, -86.375, 1365.25, -29049.03125, 800572.75, -27741322.625, 1180529130.25, -60523980051.6875, 3679416778537.75, -261707609906583.88, 2.1531418140800296e+16, -2.0288775575173015e+18, 2.1708009902623772e+20, -2.6173826968455817e+22, 3.532414887686388e+24, -5.3042033406864905e+26, 8.813821836431158e+28, -1.6128065107490778e+31, 3.2355470001722734e+33, -7.087672747653749e+35, 1.6890450341293965e+38, -4.363969073121683e+40, 1.218599882706126e+43, -3.667058480315301e+45, 1.18598985263021e+48, -4.1120769493584016e+50, 1.524904243678762e+53, -6.034969319694131e+55, 2.54371617642107e+58, -1.1396923802632288e+61, 5.418086106475398e+63, -2.7283654799994372e+66, 1.4529750514918544e+69, -8.170551937106745e+71, 4.844578160667836e+74, -3.024669420664952e+77, 1.9858807961690494e+80, -1.3694474620720087e+83, 9.907038298429581e+85, -7.510378079659264e+88, 5.959841826426088e+91, -4.945598888750002e+94, 4.287359692702024e+97, -3.879195203771616e+100, 3.660031777315634e+103, -3.5978775704117282e+106]

def cheb_eval_e(cs, x, result):
    d = 0.0
    dd = 0.0
    y = _fdiv(2.0 * x - cs.a - cs.b, cs.b - cs.a)
    y2 = 2.0 * y
    e = 0.0
    for j in range(cs.order, 1 - 1, -1):
        temp = d
        d = y2 * d - dd + cs.c[0][cs.c[1] + j]
        e += abs(y2 * temp) + abs(dd) + abs(cs.c[0][cs.c[1] + j])
        dd = temp
    temp = d
    d = y * d - dd + 0.5 * cs.c[0][cs.c[1]]
    e += abs(y * temp) + abs(dd) + 0.5 * abs(cs.c[0][cs.c[1]])
    result.val = d
    result.err = 2.220446049250313e-16 * e + abs(cs.c[0][cs.c[1] + cs.order])
    return 0

def riemann_zeta_sgt0(s, result):
    if s < 1.0:
        c = gsl_sf_result_struct()
        cheb_eval_e(zeta_xlt1_cs, 2.0 * s - 1.0, c)
        result.val = _fdiv(c.val, s - 1.0)
        result.err = _fdiv(c.err, abs(s - 1.0)) + 2.220446049250313e-16 * abs(result.val)
        return 0
    elif s <= 20.0:
        x = (2.0 * s - 21.0) / 19.0
        c = gsl_sf_result_struct()
        cheb_eval_e(zeta_xgt1_cs, x, c)
        result.val = _fdiv(c.val, s - 1.0)
        result.err = _fdiv(c.err, s - 1.0) + 2.220446049250313e-16 * abs(result.val)
        return 0
    else:
        f2 = 1.0 - _pow(2.0, -s)
        f3 = 1.0 - _pow(3.0, -s)
        f5 = 1.0 - _pow(5.0, -s)
        f7 = 1.0 - _pow(7.0, -s)
        result.val = _fdiv(1.0, f2 * f3 * f5 * f7)
        result.err = 6.661338147750939e-16 * abs(result.val)
        return 0

def riemann_zeta1ms_slt0(s, result):
    if s > -19.0:
        x = (-19.0 - 2.0 * s) / 19.0
        c = gsl_sf_result_struct()
        cheb_eval_e(zeta_xgt1_cs, x, c)
        result.val = _fdiv(c.val, -s)
        result.err = _fdiv(c.err, -s) + 2.220446049250313e-16 * abs(result.val)
        return 0
    else:
        f2 = 1.0 - _pow(2.0, -(1.0 - s))
        f3 = 1.0 - _pow(3.0, -(1.0 - s))
        f5 = 1.0 - _pow(5.0, -(1.0 - s))
        f7 = 1.0 - _pow(7.0, -(1.0 - s))
        result.val = _fdiv(1.0, f2 * f3 * f5 * f7)
        result.err = 6.661338147750939e-16 * abs(result.val)
        return 0

def riemann_zeta_minus_1_intermediate_s(s, result):
    t = (s - 10.0) / 5.0
    c = gsl_sf_result_struct()
    cheb_eval_e(zetam1_inter_cs, t, c)
    result.val = _exp(c.val) + _pow(2.0, -s)
    result.err = (c.err + 4.440892098500626e-16) * result.val
    return 0

def riemann_zeta_minus1_large_s(s, result):
    a = _pow(2.0, -s)
    b = _pow(3.0, -s)
    c = _pow(5.0, -s)
    d = _pow(7.0, -s)
    e = _pow(11.0, -s)
    f = _pow(13.0, -s)
    t1 = a + b + c + d + e + f
    t2 = a * (b + c + d + e + f) + b * (c + d + e + f) + c * (d + e + f) + d * (e + f) + e * f
    numt = t1 - t2
    zeta = _fdiv(1.0, (1.0 - a) * (1.0 - b) * (1.0 - c) * (1.0 - d) * (1.0 - e) * (1.0 - f))
    result.val = numt * zeta
    result.err = ((15.0 / s if s else _fdiv(15.0, s)) + 1.0) * 6.0 * 2.220446049250313e-16 * result.val
    return 0

def gsl_sf_hzeta_e(s, q, result):
    if s <= 1.0 or q <= 0.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    else:
        max_bits = 54.0
        ln_term0 = -s * _log(q)
        if ln_term0 < -707.3964185322641:
            result.val = 0.0
            result.err = 2.2250738585072014e-308
            gsl_error('underflow', 15)
            return 15
        elif ln_term0 > 708.782712893384:
            result.val = _inf
            result.err = _inf
            gsl_error('overflow', 16)
            return 16
        elif s > max_bits and q < 1.0 or (s > 0.5 * max_bits and q < 0.25):
            result.val = _pow(q, -s)
            result.err = 4.440892098500626e-16 * abs(result.val)
            return 0
        elif s > 0.5 * max_bits and q < 1.0:
            p1 = _pow(q, -s)
            p2 = _pow(_fdiv(q, 1.0 + q), s)
            p3 = _pow(_fdiv(q, 2.0 + q), s)
            result.val = p1 * (1.0 + p2 + p3)
            result.err = 2.220446049250313e-16 * (0.5 * s + 2.0) * abs(result.val)
            return 0
        else:
            jmax = 12
            kmax = 10
            pmax = _pow(kmax + q, -s)
            scp = s
            pcp = _fdiv(pmax, kmax + q)
            ans = pmax * (_fdiv(kmax + q, s - 1.0) + 0.5)
            for k in range(kmax):
                ans += _pow(k + q, -s)
            for j in range(jmax + 1):
                delta = hzeta_c[j + 1] * scp * pcp
                ans += delta
                if abs(delta / ans if ans else _fdiv(delta, ans)) < 1.1102230246251565e-16:
                    break
                scp *= (s + 2 * j + 1.0) * (s + 2 * j + 2.0)
                pcp = _fdiv(pcp, (kmax + q) * (kmax + q))
            result.val = ans
            result.err = 2.0 * (jmax + 1.0) * 2.220446049250313e-16 * abs(ans)
            return 0

def gsl_sf_zeta_e(s, result):
    if s == 1.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif s >= 0.0:
        return riemann_zeta_sgt0(s, result)
    else:
        zeta_one_minus_s = gsl_sf_result_struct()
        stat_zoms = riemann_zeta1ms_slt0(s, zeta_one_minus_s)
        sin_term = 0.0 if _fmod(s, 2.0) == 0.0 else _sin(1.5707963267948966 * _fmod(s, 4.0)) / 3.141592653589793
        if sin_term == 0.0:
            result.val = 0.0
            result.err = 0.0
            return 0
        elif s > -170.0:
            n = _int(_floor(-s / 10.0))
            fs = s + 10.0 * n
            p = _pow(6.283185307179586, fs) / _gsl_sf_zeta_e_twopi_pow[n] if _gsl_sf_zeta_e_twopi_pow[n] else _fdiv(_pow(6.283185307179586, fs), _gsl_sf_zeta_e_twopi_pow[n])
            g = gsl_sf_result_struct()
            stat_g = gsl_sf_gamma_e(1.0 - s, g)
            result.val = p * g.val * sin_term * zeta_one_minus_s.val
            result.err = abs(p * g.val * sin_term) * zeta_one_minus_s.err
            result.err += abs(p * sin_term * zeta_one_minus_s.val) * g.err
            result.err += 2.220446049250313e-16 * (abs(s) + 2.0) * abs(result.val)
            return stat_g if stat_g != 0 else stat_zoms if stat_zoms != 0 else 0
        else:
            result.val = _inf
            result.err = _inf
            gsl_error('overflow', 16)
            return 16

def gsl_sf_zeta_int_e(n, result):
    if n < 0:
        if not n & 1:
            result.val = 0.0
            result.err = 0.0
            return 0
        elif n > -99:
            result.val = zeta_neg_int_table[_idiv(-(n + 1), 2)]
            result.err = 4.440892098500626e-16 * abs(result.val)
            return 0
        else:
            return gsl_sf_zeta_e(float(n), result)
    elif n == 1:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif n <= 100:
        result.val = 1.0 + zetam1_pos_int_table[n]
        result.err = 4.440892098500626e-16 * abs(result.val)
        return 0
    else:
        result.val = 1.0
        result.err = 2.220446049250313e-16
        return 0

def gsl_sf_zetam1_e(s, result):
    if s <= 5.0:
        stat = gsl_sf_zeta_e(s, result)
        result.val = result.val - 1.0
        return stat
    elif s < 15.0:
        return riemann_zeta_minus_1_intermediate_s(s, result)
    else:
        return riemann_zeta_minus1_large_s(s, result)

def gsl_sf_zetam1_int_e(n, result):
    if n < 0:
        if not n & 1:
            result.val = -1.0
            result.err = 0.0
            return 0
        elif n > -99:
            result.val = zeta_neg_int_table[_idiv(-(n + 1), 2)] - 1.0
            result.err = 4.440892098500626e-16 * abs(result.val)
            return 0
        else:
            return gsl_sf_zeta_e(float(n), result)
    elif n == 1:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif n <= 100:
        result.val = zetam1_pos_int_table[n]
        result.err = 4.440892098500626e-16 * abs(result.val)
        return 0
    else:
        return gsl_sf_zetam1_e(float(n), result)

def gsl_sf_eta_int_e(n, result):
    if n > 100:
        result.val = 1.0
        result.err = 2.220446049250313e-16
        return 0
    elif n >= 0:
        result.val = eta_pos_int_table[n]
        result.err = 4.440892098500626e-16 * abs(result.val)
        return 0
    elif not n & 1:
        result.val = 0.0
        result.err = 0.0
        return 0
    elif n > -99:
        result.val = eta_neg_int_table[_idiv(-(n + 1), 2)]
        result.err = 4.440892098500626e-16 * abs(result.val)
        return 0
    else:
        z = gsl_sf_result_struct()
        p = gsl_sf_result_struct()
        stat_z = gsl_sf_zeta_int_e(n, z)
        stat_p = gsl_sf_exp_e((1.0 - n) * 0.6931471805599453, p)
        stat_m = gsl_sf_multiply_e(-p.val, z.val, result)
        result.err = abs(p.err * (0.6931471805599453 * (1.0 - n)) * z.val) + z.err * abs(p.val)
        result.err += 4.440892098500626e-16 * abs(result.val)
        return stat_m if stat_m != 0 else stat_p if stat_p != 0 else stat_z if stat_z != 0 else 0

def gsl_sf_eta_e(s, result):
    if s > 100.0:
        result.val = 1.0
        result.err = 2.220446049250313e-16
        return 0
    elif abs(s - 1.0) < 0.00740095979741405:
        del_ = s - 1.0
        c0 = 0.6931471805599453
        c1 = 0.15986890374243098
        c2 = -0.0326862962794493
        c3 = 0.001568991705415515
        c4 = 0.0007498724211204754
        result.val = c0 + del_ * (c1 + del_ * (c2 + del_ * (c3 + del_ * c4)))
        result.err = 4.440892098500626e-16 * abs(result.val)
        return 0
    else:
        z = gsl_sf_result_struct()
        p = gsl_sf_result_struct()
        stat_z = gsl_sf_zeta_e(s, z)
        stat_p = gsl_sf_exp_e((1.0 - s) * 0.6931471805599453, p)
        stat_m = gsl_sf_multiply_e(1.0 - p.val, z.val, result)
        result.err = abs(p.err * (0.6931471805599453 * (1.0 - s)) * z.val) + z.err * abs(p.val)
        result.err += 4.440892098500626e-16 * abs(result.val)
        return stat_m if stat_m != 0 else stat_p if stat_p != 0 else stat_z if stat_z != 0 else 0

def gsl_sf_zeta(s):
    result = gsl_sf_result_struct()
    status = gsl_sf_zeta_e(s, result)
    if status != 0:
        gsl_error('gsl_sf_zeta_e(s, &result)', status)
        return result.val
    return result.val

def gsl_sf_hzeta(s, a):
    result = gsl_sf_result_struct()
    status = gsl_sf_hzeta_e(s, a, result)
    if status != 0:
        gsl_error('gsl_sf_hzeta_e(s, a, &result)', status)
        return result.val
    return result.val

def gsl_sf_zeta_int(s):
    result = gsl_sf_result_struct()
    status = gsl_sf_zeta_int_e(s, result)
    if status != 0:
        gsl_error('gsl_sf_zeta_int_e(s, &result)', status)
        return result.val
    return result.val

def gsl_sf_zetam1(s):
    result = gsl_sf_result_struct()
    status = gsl_sf_zetam1_e(s, result)
    if status != 0:
        gsl_error('gsl_sf_zetam1_e(s, &result)', status)
        return result.val
    return result.val

def gsl_sf_zetam1_int(s):
    result = gsl_sf_result_struct()
    status = gsl_sf_zetam1_int_e(s, result)
    if status != 0:
        gsl_error('gsl_sf_zetam1_int_e(s, &result)', status)
        return result.val
    return result.val

def gsl_sf_eta_int(s):
    result = gsl_sf_result_struct()
    status = gsl_sf_eta_int_e(s, result)
    if status != 0:
        gsl_error('gsl_sf_eta_int_e(s, &result)', status)
        return result.val
    return result.val

def gsl_sf_eta(s):
    result = gsl_sf_result_struct()
    status = gsl_sf_eta_e(s, result)
    if status != 0:
        gsl_error('gsl_sf_eta_e(s, &result)', status)
        return result.val
    return result.val
from .._err import gsl_error
from ..specfunc.exp import gsl_sf_exp_e
from ..specfunc.gamma_.gamma import gsl_sf_gamma_e
from ..specfunc.elementary import gsl_sf_multiply_e
