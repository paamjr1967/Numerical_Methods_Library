"""Translated from specfunc/fermi_dirac.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _Struct, _cos, _exp, _fdiv, _floor, _inf, _log, _nan, _pow, _sqrt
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
fd_1_a_data = [1.8949340668482264, 0.7237719066890053, 0.125, 0.010106519643597394, 0.0, -6.00615242174119e-05, 0.0, 6.816528764623e-07, 0.0, -9.5895779195e-09, 0.0, 1.515104135e-10, 0.0, -2.5785616e-12, 0.0, 4.6227e-14, 0.0, -8.612e-16, 0.0, 1.65e-17, 0.0, -3e-19]
fd_1_a_cs = cheb_series_struct((fd_1_a_data, 0), 21, -1.0, 1.0, 12)
fd_1_b_data = [10.409136795234613, 3.899445098225162, 0.5135109355105212, 0.010618736770218426, -0.001584468020659694, 0.00014613929716164, -1.408095734499e-06, -2.177993899484e-06, 3.9142366064e-07, -2.386026266e-08, -4.138309573e-09, 1.283965236e-09, -1.3969599e-10, -4.907743e-12, 4.399878e-12, -7.17291e-13, 2.432e-14, 1.423e-14, -3.446e-15, 2.93e-16, 3.7e-17, -1.6e-17]
fd_1_b_cs = cheb_series_struct((fd_1_b_data, 0), 21, -1.0, 1.0, 11)
fd_1_c_data = [56.780994491243, 21.00718468237668, 2.2459245706319346, 0.00173793640425994, -0.00058716468739423, 0.00016306958492437, -3.81742558302e-05, 7.64527252009e-06, -1.31348500162e-06, 1.9000646056e-07, -2.141328223e-08, 1.23906372e-09, 2.1848049e-10, -1.0134282e-10, 2.484728e-11, -4.73067e-12, 7.3555e-13, -8.74e-14, 4.85e-15, 1.23e-15, -5.6e-16, 1.4e-16, -3e-17]
fd_1_c_cs = cheb_series_struct((fd_1_c_data, 0), 22, -1.0, 1.0, 13)
fd_1_d_data = [1.0126626021151375, -0.006331252553643379, 0.0024837319237084325, -0.0008764333697726109, 0.0002913344438921266, -9.31877907705692e-05, 2.90151342040275e-05, -8.8548707259955e-06, 2.6603474114517e-06, -7.891415690452e-07, 2.315730237195e-07, -6.73179452963e-08, 1.94048035606e-08, -5.5507129189e-09, 1.5766090896e-09, -4.449310875e-10, 1.248292745e-10, -3.48392894e-11, 9.679155e-12, -2.678624e-12, 7.388852e-13, -2.032828e-13, 5.58115e-14, -1.52987e-14, 4.1886e-15, -1.1458e-15, 3.132e-16, -8.56e-17, 2.33e-17, -5.9e-18]
fd_1_d_cs = cheb_series_struct((fd_1_d_data, 0), 29, -1.0, 1.0, 14)
fd_1_e_data = [1.0013707783890402, 0.000913852259360106, 0.0002284630648400133, -1.57e-17, -1.27e-17, -9.7e-18, -6.9e-18, -4.6e-18, -2.9e-18, -1.7e-18]
fd_1_e_cs = cheb_series_struct((fd_1_e_data, 0), 9, -1.0, 1.0, 4)
fd_2_a_data = [2.157366191714846, 0.8849670334241132, 0.17841634676135198, 0.020833333333333332, 0.0012708226459768508, 0.0, -5.0619314244895e-06, 0.0, 4.32026533989e-08, 0.0, -4.870544166e-10, 0.0, 6.420374e-12, 0.0, -9.37424e-14, 0.0, 1.4715e-15, 0.0, -2.44e-17, 0.0, 4e-19]
fd_2_a_cs = cheb_series_struct((fd_2_a_data, 0), 20, -1.0, 1.0, 12)
fd_2_b_data = [16.508258811798623, 7.421719394793068, 1.4583098855456038, 0.12877385088279522, 0.001963612026198147, -0.000237458988738779, 1.8539661382641e-05, -1.92805649479e-07, -2.01950028452e-07, 3.2963497518e-08, -1.885817092e-09, -2.72632744e-10, 8.0554561e-11, -8.313223e-12, -2.24489e-13, 2.18778e-13, -3.429e-14, 1.225e-15, 5.81e-16, -1.37e-16, 1.2e-17, 1e-18]
fd_2_b_cs = cheb_series_struct((fd_2_b_data, 0), 21, -1.0, 1.0, 12)
fd_2_c_data = [168.87129776686442, 81.80260488091659, 15.754085059479316, 1.1232558676596645, 0.00059057505725084, -0.00016469712946921, 3.885607810107e-05, -7.89873660613e-06, 1.39786238616e-06, -2.1534528656e-07, 2.831510953e-08, -2.94978583e-09, 1.6755082e-10, 2.234229e-11, -1.03513e-11, 2.41117e-12, -4.3531e-13, 6.447e-14, -7.39e-15, 4.3e-16]
fd_2_c_cs = cheb_series_struct((fd_2_c_data, 0), 19, -1.0, 1.0, 12)
fd_2_d_data = [0.34599605189652777, -0.00633136397691958, 0.002483829590475944, -0.0008765119188400511, 0.0002913925535171993, -9.322746111846198e-05, 2.904021914564786e-05, -8.86962264810663e-06, 2.66844972574613e-06, -7.9331564996004e-07, 2.3359868615516e-07, -6.824790880436e-08, 1.981036528154e-08, -5.719404263e-09, 1.64379426579e-09, -4.7064937566e-10, 1.3432614122e-10, -3.823400534e-11, 1.085771994e-11, -3.07727465e-12, 8.7064848e-13, -2.4595431e-13, 6.938531e-14, -1.954939e-14, 5.50162e-15, -1.54657e-15, 4.3429e-16, -1.2178e-16, 3.394e-17, -8.81e-18]
fd_2_d_cs = cheb_series_struct((fd_2_d_data, 0), 29, -1.0, 1.0, 14)
fd_2_e_data = [0.3347041117223735, 0.0009138522593601264, 0.00022846306484003204, 5.2e-19]
fd_2_e_cs = cheb_series_struct((fd_2_e_data, 0), 3, -1.0, 1.0, 3)
fd_mhalf_a_data = [1.2663290042859743, 0.3697876251911153, 0.027813101121440507, -0.0033332848565672006, -0.0004438108265412038, 6.16495177243839e-05, 8.7589611449897e-06, -1.2622936986172e-06, -1.837464037221e-07, 2.694950914e-08, 3.9760866257e-09, -5.894468795e-10, -8.77321638e-11, 1.31016571e-11, 1.9621619e-12, -2.945887e-13, -4.43234e-14, 6.6816e-15, 1.0084e-15, -1.561e-16]
fd_mhalf_a_cs = cheb_series_struct((fd_mhalf_a_data, 0), 19, -1.0, 1.0, 12)
fd_mhalf_b_data = [3.2707961319420713, 0.5809004935853418, -0.0299313438794695, -0.0013287935412612199, 0.0009910221228704198, -0.0001690954939688554, 6.5955849946915e-06, 3.5953966033618e-06, -9.430672023181e-07, 8.75773958291e-08, 1.06247652607e-08, -4.9587006215e-09, 7.160432795e-10, 4.5072219e-12, -2.3695425e-11, 4.9122208e-12, -2.905277e-13, -9.59291e-14, 3.00028e-14, -3.497e-15]
fd_mhalf_b_cs = cheb_series_struct((fd_mhalf_b_data, 0), 19, -1.0, 1.0, 12)
fd_mhalf_c_data = [5.828283273430595, 0.6775211182932647, -0.04394624873648156, 0.005825595781828244, -0.000864858907380668, 0.000110017890076539, -6.973305225404e-06, -1.716267414672e-06, 8.59811582041e-07, -2.33066786976e-07, 4.8503191159e-08, -8.130620247e-09, 1.02106825e-09, -5.3188423e-11, -1.9430559e-11, 8.750506e-12, -2.324897e-12, 4.83102e-13, -8.1207e-14, 1.0132e-14, -4.64e-16, -2.24e-16, 9.7e-17, -2.6e-17, 5e-18]
fd_mhalf_c_cs = cheb_series_struct((fd_mhalf_c_data, 0), 24, -1.0, 1.0, 13)
fd_mhalf_d_data = [2.253074420286244, 0.0018745152720114691, -0.0007550198497498902, 0.0002759818676644382, -9.59406283465913e-05, 3.24056855537065e-05, -1.07462396145761e-05, 3.5126865219224e-06, -1.1313072730092e-06, 3.577454162766e-07, -1.104926666238e-07, 3.31304165692e-08, -9.5837381008e-09, 2.6575790141e-09, -7.015201447e-10, 1.747111336e-10, -4.04909605e-11, 8.5104999e-12, -1.5261885e-12, 1.876851e-13, 1.00574e-14, -1.82002e-14, 8.6634e-15, -3.2058e-15, 1.0572e-15, -3.259e-16, 9.6e-17, -2.74e-17, 7.6e-18, -1.9e-18]
fd_mhalf_d_cs = cheb_series_struct((fd_mhalf_d_data, 0), 29, -1.0, 1.0, 15)
fd_half_a_data = [1.717713887130619, 0.6192579515822668, 0.09328022751192062, 0.004709485324663618, -0.0004243667967864481, -4.52569787686193e-05, 5.2426509519168e-06, 6.38764824908e-07, -8.05777004848e-08, -1.04290272415e-08, 1.376947801e-09, 1.847190359e-10, -2.5106189e-11, -3.4497818e-12, 4.784373e-13, 6.68828e-14, -9.4147e-15, -1.3333e-15, 1.898e-16, 2.72e-17, -3.9e-18, -6e-19, 1e-19]
fd_half_a_cs = cheb_series_struct((fd_half_a_data, 0), 22, -1.0, 1.0, 11)
fd_half_b_data = [7.651013792074984, 2.475545606866156, 0.21833598267247611, -0.00773059150058498, -0.000217443383867318, 0.000147663980681359, -2.1586361321527e-05, 8.07712735394e-07, 3.28858050706e-07, -7.9474330632e-08, 6.940207234e-09, 6.75594681e-10, -3.1020049e-10, 4.2677233e-11, -2.1696e-14, -1.170245e-12, 2.34757e-13, -1.4139e-14, -3.864e-15, 1.202e-15]
fd_half_b_cs = cheb_series_struct((fd_half_b_data, 0), 19, -1.0, 1.0, 12)
fd_half_c_data = [29.584339348839816, 8.808344283250616, 0.5037716418835773, -0.02154069491455044, 0.00214334170940689, -0.000257365680646579, 2.7933539372803e-05, -1.678525030167e-06, -2.78100117693e-07, 1.35218065147e-07, -3.3740425009e-08, 6.474834942e-09, -1.009678978e-09, 1.20057555e-10, -6.636314e-12, -1.710566e-12, 7.75069e-13, -1.97973e-13, 3.9414e-14, -6.374e-15, 7.77e-16, -4e-17, -1.4e-17]
fd_half_c_cs = cheb_series_struct((fd_half_c_data, 0), 22, -1.0, 1.0, 13)
fd_half_d_data = [1.511690943414551, -0.003604340537163047, 0.0014207743256393359, -0.000504539905240026, 0.0001690758006957347, -5.46305872688307e-05, 1.72223228484571e-05, -5.3352603788706e-06, 1.6315287543662e-06, -4.939021084898e-07, 1.482515450316e-07, -4.41552276226e-08, 1.30503160961e-08, -3.8262599802e-09, 1.1123226976e-09, -3.204765534e-10, 9.14870489e-11, -2.58778946e-11, 7.2550731e-12, -2.0172226e-12, 5.566891e-13, -1.526247e-13, 4.16121e-14, -1.12933e-14, 3.0537e-15, -8.234e-16, 2.215e-16, -5.95e-17, 1.59e-17, -4e-18]
fd_half_d_cs = cheb_series_struct((fd_half_d_data, 0), 29, -1.0, 1.0, 15)
fd_3half_a_data = [2.0404775940601705, 0.8122168298093492, 0.1536371165644008, 0.015617432384784512, 0.0005943427879290297, -4.29609447738365e-05, -3.8246452994606e-06, 3.802306180287e-07, 4.05746157593e-08, -4.5530360159e-09, -5.306873139e-10, 6.37297268e-11, 7.8403674e-12, -9.840241e-13, -1.255952e-13, 1.62617e-14, 2.1318e-15, -2.825e-16, -3.78e-17, 5.1e-18]
fd_3half_a_cs = cheb_series_struct((fd_3half_a_data, 0), 19, -1.0, 1.0, 11)
fd_3half_b_data = [13.403206654624176, 5.574508357051881, 0.9312285743875278, 0.05463835651408586, -0.001477172902737439, -2.9378553381869e-05, 1.8357033493246e-05, -2.348059218454e-06, 8.317378744e-08, 2.6826486956e-08, -6.011244398e-09, 4.94345981e-10, 3.955734e-11, -1.789493e-11, 2.348972e-12, -1.2823e-14, -5.4192e-14, 1.0527e-14, -6.39e-16, -1.47e-16, 4.5e-17, -5e-18]
fd_3half_b_cs = cheb_series_struct((fd_3half_b_data, 0), 21, -1.0, 1.0, 12)
fd_3half_c_data = [101.03685253378877, 43.62085156043436, 6.622413733623874, 0.2508141500870852, -0.00798124846271395, 0.00063462245101023, -6.39217889041e-05, 6.04535131939e-06, -3.4007683037e-07, -4.072661545e-08, 1.931148453e-08, -4.46328355e-09, 7.9434717e-10, -1.1573569e-10, 1.304658e-11, -7.4114e-13, -1.4181e-13, 6.491e-14, -1.597e-14, 3.05e-15, -4.8e-16]
fd_3half_c_cs = cheb_series_struct((fd_3half_c_data, 0), 20, -1.0, 1.0, 12)
fd_3half_d_data = [0.6160645215171853, -0.0071239478492671465, 0.0027906866139659845, -0.0009829521424317717, 0.0003260229808519545, -0.000104016091291089, 3.22931223232439e-05, -9.8243506588102e-06, 2.9420132351277e-06, -8.699154670418e-07, 2.545460071999e-07, -7.38305056331e-08, 2.1254567031e-08, -6.0796532462e-09, 1.7294556741e-09, -4.896540687e-10, 1.380786037e-10, -3.88057305e-11, 1.08753212e-11, -3.0407308e-12, 8.485626e-13, -2.364275e-13, 6.57636e-14, -1.81807e-14, 4.6884e-15]
fd_3half_d_cs = cheb_series_struct((fd_3half_d_data, 0), 24, -1.0, 1.0, 16)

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

def fd_whiz(term, iterm, qnum, qden, result, s):
    qnum_b, qnum_o = qnum or _N
    qden_b, qden_o = qden or _N
    if iterm == 0:
        s[0][s[1]] = 0.0
    s[0][s[1]] += term
    qden_b[qden_o + iterm] = _fdiv(1.0, term * (iterm + 1.0) * (iterm + 1.0))
    qnum_b[qnum_o + iterm] = s[0][s[1]] * qden_b[qden_o + iterm]
    if iterm > 0:
        factor = 1.0
        ratio = _fdiv(iterm, iterm + 1.0)
        for j in range(iterm - 1, 0 - 1, -1):
            c = _fdiv(factor * (j + 1.0), iterm + 1.0)
            factor *= ratio
            qden_b[qden_o + j] = qden_b[qden_o + (j + 1)] - c * qden_b[qden_o + j]
            qnum_b[qnum_o + j] = qnum_b[qnum_o + (j + 1)] - c * qnum_b[qnum_o + j]
    result[0][result[1]] = qnum_b[qnum_o] / qden_b[qden_o] if qden_b[qden_o] else _fdiv(qnum_b[qnum_o], qden_b[qden_o])
    return 0

def fd_nint(j, x, result):
    qcoeff = [0.0] * 101
    if j >= -1:
        result.val = 0.0
        result.err = 0.0
        gsl_error('error', 7)
        return 7
    elif j < -101:
        result.val = 0.0
        result.err = 0.0
        gsl_error('error', 24)
        return 24
    else:
        n = -(j + 1)
        qcoeff[1] = 1.0
        for k in range(2, n + 1):
            qcoeff[k] = -qcoeff[k - 1]
            for i in range(k - 1, 2 - 1, -1):
                qcoeff[i] = i * qcoeff[i] - (k - (i - 1)) * qcoeff[i - 1]
        if x >= 0.0:
            a = _exp(-x)
            f = qcoeff[1]
            for i in range(2, n + 1):
                f = f * a + qcoeff[i]
        else:
            a = _exp(x)
            f = qcoeff[n]
            for i in range(n - 1, 1 - 1, -1):
                f = f * a + qcoeff[i]
        p = gsl_sf_pow_int(1.0 + a, j)
        result.val = f * a * p
        result.err = 6.661338147750939e-16 * abs(f * a * p)
        return 0

def fd_neg(j, x, result):
    qnum = [0.0] * 101
    qden = [0.0] * 101
    if x < -708.3964185322641:
        result.val = 0.0
        result.err = 0.0
        return 0
    elif x < -1.0 and x < -abs(j + 1.0):
        ex = _exp(x)
        term = ex
        sum = term
        for n in range(2, 100):
            rat = (n - 1.0) / n if n else _fdiv(n - 1.0, n)
            p = _pow(rat, j + 1.0)
            term *= -ex * p
            sum += term
            if abs(term / sum if sum else _fdiv(term, sum)) < 2.220446049250313e-16:
                break
        result.val = sum
        result.err = 4.440892098500626e-16 * abs(sum)
        return 0
    else:
        s = [0.0]
        xn = x
        ex = -_exp(x)
        enx = -ex
        f = [0.0]
        for jterm in range(100 + 1):
            p = _pow(jterm + 1.0, j + 1.0)
            term = enx / p if p else _fdiv(enx, p)
            f_previous = f[0]
            fd_whiz(term, jterm, (qnum, 0), (qden, 0), (f, 0), (s, 0))
            xn += x
            if abs(f[0] - f_previous) < abs(f[0]) * 2.0 * 2.220446049250313e-16 or xn < -708.3964185322641:
                break
            enx *= ex
        else:
            jterm = max(0, 100 + 1)
        result.val = f[0]
        result.err = abs(f[0] - f_previous)
        result.err += 4.440892098500626e-16 * abs(f[0])
        if jterm == 100:
            gsl_error('error', 11)
            return 11
        else:
            return 0

def fd_asymp(j, x, result):
    j_integer = abs(j - _floor(j + 0.5)) < 2.220446049250313e-14
    itmax = 200
    lg = gsl_sf_result_struct()
    stat_lg = gsl_sf_lngamma_e(j + 2.0, lg)
    seqn_val = 0.5
    seqn_err = 0.0
    xm2 = (1.0 / x if x else _fdiv(1.0, x)) / x if x else _fdiv(1.0 / x if x else _fdiv(1.0, x), x)
    xgam = 1.0
    add = 1.7976931348623157e+308
    fneg = gsl_sf_result_struct()
    ex_arg = gsl_sf_result_struct()
    ex = gsl_sf_result_struct()
    for n in range(1, itmax + 1):
        add_previous = add
        eta = gsl_sf_result_struct()
        gsl_sf_eta_int_e(2 * n, eta)
        xgam = xgam * xm2 * (j + 1.0 - (2 * n - 2)) * (j + 1.0 - (2 * n - 1))
        add = eta.val * xgam
        if not j_integer and abs(add) > abs(add_previous):
            break
        if abs(add / seqn_val if seqn_val else _fdiv(add, seqn_val)) < 2.220446049250313e-16:
            break
        seqn_val += add
        seqn_err += 4.440892098500626e-16 * abs(add)
    seqn_err += abs(add)
    stat_fneg = fd_neg(j, -x, fneg)
    ln_x = _log(x)
    ex_term_1 = (j + 1.0) * ln_x
    ex_term_2 = lg.val
    ex_arg.val = ex_term_1 - ex_term_2
    ex_arg.err = 2.220446049250313e-16 * (abs(ex_term_1) + abs(ex_term_2)) + lg.err
    stat_e = gsl_sf_exp_err_e(ex_arg.val, ex_arg.err, ex)
    cos_term = _cos(j * 3.141592653589793)
    result.val = cos_term * fneg.val + 2.0 * seqn_val * ex.val
    result.err = abs(2.0 * ex.err * seqn_val)
    result.err += abs(2.0 * ex.val * seqn_err)
    result.err += abs(cos_term) * fneg.err
    result.err += 8.881784197001252e-16 * abs(result.val)
    return stat_e if stat_e != 0 else stat_fneg if stat_fneg != 0 else stat_lg if stat_lg != 0 else 0

def fd_series_int(j, x, result):
    sum = 0.0
    pow_factor = 1.0
    eta_factor = gsl_sf_result_struct()
    gsl_sf_eta_int_e(j + 1, eta_factor)
    del_ = pow_factor * eta_factor.val
    sum += del_
    for n in range(1, j + 2 + 1):
        gsl_sf_eta_int_e(j + 1 - n, eta_factor)
        pow_factor *= x / n if n else _fdiv(x, n)
        del_ = pow_factor * eta_factor.val
        sum += del_
        if abs(del_ / sum if sum else _fdiv(del_, sum)) < 2.220446049250313e-16:
            break
    if j < 32:
        jfact = gsl_sf_result_struct()
        gsl_sf_fact_e(j & 4294967295, jfact)
        pre2 = gsl_sf_pow_int(x, j) / jfact.val if jfact.val else _fdiv(gsl_sf_pow_int(x, j), jfact.val)
        gsl_sf_eta_int_e(-3, eta_factor)
        pow_factor = _fdiv(x * x * x * x, (j + 4) * (j + 3) * (j + 2) * (j + 1))
        sum2 = eta_factor.val * pow_factor
        for m in range(3, 24):
            gsl_sf_eta_int_e(1 - 2 * m, eta_factor)
            pow_factor *= _fdiv(x * x, (j + 2 * m) * (j + 2 * m - 1))
            sum2 += eta_factor.val * pow_factor
        sum += pre2 * sum2
    result.val = sum
    result.err = 4.440892098500626e-16 * abs(sum)
    return 0

def fd_UMseries_int(j, x, result):
    nmax = 2000
    sum_even_val = 1.0
    sum_even_err = 0.0
    sum_odd_val = 0.0
    sum_odd_err = 0.0
    stat_h = 0
    if x < 500.0 and j < 80:
        p = gsl_sf_pow_int(x, j + 1)
        g = gsl_sf_result_struct()
        gsl_sf_fact_e(j + 1 & 4294967295, g)
        lnpre_val = 0.0
        lnpre_err = 0.0
        pre = p / g.val if g.val else _fdiv(p, g.val)
    else:
        lnx = _log(x)
        lg = gsl_sf_result_struct()
        gsl_sf_lngamma_e(j + 2.0, lg)
        lnpre_val = (j + 1.0) * lnx - lg.val
        lnpre_err = 4.440892098500626e-16 * abs((j + 1.0) * lnx) + lg.err
        pre = 1.0
    n = 1
    while n < nmax:
        U = gsl_sf_result_struct()
        M = gsl_sf_result_struct()
        stat_h_U = gsl_sf_hyperg_U_int_e(1, j + 2, n * x, U)
        stat_h_F = gsl_sf_hyperg_1F1_int_e(1, j + 2, -n * x, M)
        stat_h = stat_h if stat_h != 0 else stat_h_U if stat_h_U != 0 else stat_h_F if stat_h_F != 0 else 0
        del_val = (j + 1.0) * U.val - M.val
        del_err = abs(j + 1.0) * U.err + M.err
        sum_odd_val += del_val
        sum_odd_err += del_err
        if abs(del_val / sum_odd_val if sum_odd_val else _fdiv(del_val, sum_odd_val)) < 2.220446049250313e-16:
            break
        n += 2
    n = 2
    while n < nmax:
        U = gsl_sf_result_struct()
        M = gsl_sf_result_struct()
        stat_h_U = gsl_sf_hyperg_U_int_e(1, j + 2, n * x, U)
        stat_h_F = gsl_sf_hyperg_1F1_int_e(1, j + 2, -n * x, M)
        stat_h = stat_h if stat_h != 0 else stat_h_U if stat_h_U != 0 else stat_h_F if stat_h_F != 0 else 0
        del_val = (j + 1.0) * U.val - M.val
        del_err = abs(j + 1.0) * U.err + M.err
        sum_even_val -= del_val
        sum_even_err += del_err
        if abs(del_val / sum_even_val if sum_even_val else _fdiv(del_val, sum_even_val)) < 2.220446049250313e-16:
            break
        n += 2
    stat_sum = 11 if n >= nmax else 0
    stat_e = gsl_sf_exp_mult_err_e(lnpre_val, lnpre_err, pre * (sum_even_val + sum_odd_val), pre * (sum_even_err + sum_odd_err), result)
    result.err += 4.440892098500626e-16 * abs(result.val)
    return stat_e if stat_e != 0 else stat_h if stat_h != 0 else stat_sum if stat_sum != 0 else 0

def gsl_sf_fermi_dirac_m1_e(x, result):
    if x < -708.3964185322641:
        result.val = 0.0
        result.err = 2.2250738585072014e-308
        gsl_error('underflow', 15)
        return 15
    elif x < 0.0:
        ex = _exp(x)
        result.val = _fdiv(ex, 1.0 + ex)
        result.err = 2.0 * (abs(x) + 1.0) * 2.220446049250313e-16 * abs(result.val)
        return 0
    else:
        ex = _exp(-x)
        result.val = _fdiv(1.0, 1.0 + ex)
        result.err = 4.440892098500626e-16 * (x + 1.0) * ex
        return 0

def gsl_sf_fermi_dirac_0_e(x, result):
    if x < -708.3964185322641:
        result.val = 0.0
        result.err = 2.2250738585072014e-308
        gsl_error('underflow', 15)
        return 15
    elif x < -5.0:
        ex = _exp(x)
        ser = 1.0 - ex * (0.5 - ex * (0.3333333333333333 - ex * (0.25 - ex * (0.2 - ex / 6.0))))
        result.val = ex * ser
        result.err = 4.440892098500626e-16 * abs(result.val)
        return 0
    elif x < 10.0:
        result.val = _log(1.0 + _exp(x))
        result.err = abs(x * 2.220446049250313e-16)
        return 0
    else:
        ex = _exp(-x)
        result.val = x + ex * (1.0 - 0.5 * ex + ex * ex / 3.0 - ex * ex * ex / 4.0)
        result.err = (x + ex) * 2.220446049250313e-16
        return 0

def gsl_sf_fermi_dirac_1_e(x, result):
    if x < -708.3964185322641:
        result.val = 0.0
        result.err = 2.2250738585072014e-308
        gsl_error('underflow', 15)
        return 15
    elif x < -1.0:
        ex = _exp(x)
        term = ex
        sum = term
        for n in range(2, 100):
            rat = (n - 1.0) / n if n else _fdiv(n - 1.0, n)
            term *= -ex * rat * rat
            sum += term
            if abs(term / sum if sum else _fdiv(term, sum)) < 2.220446049250313e-16:
                break
        result.val = sum
        result.err = 2.0 * abs(sum) * 2.220446049250313e-16
        return 0
    elif x < 1.0:
        return cheb_eval_e(fd_1_a_cs, x, result)
    elif x < 4.0:
        t = 0.6666666666666666 * (x - 1.0) - 1.0
        return cheb_eval_e(fd_1_b_cs, t, result)
    elif x < 10.0:
        t = 0.3333333333333333 * (x - 4.0) - 1.0
        return cheb_eval_e(fd_1_c_cs, t, result)
    elif x < 30.0:
        t = 0.1 * x - 2.0
        c = gsl_sf_result_struct()
        cheb_eval_e(fd_1_d_cs, t, c)
        result.val = c.val * x * x
        result.err = c.err * x * x + 2.220446049250313e-16 * abs(result.val)
        return 0
    elif x < 67108864.0:
        t = (60.0 / x if x else _fdiv(60.0, x)) - 1.0
        c = gsl_sf_result_struct()
        cheb_eval_e(fd_1_e_cs, t, c)
        result.val = c.val * x * x
        result.err = c.err * x * x + 2.220446049250313e-16 * abs(result.val)
        return 0
    elif x < 1.3407807929942596e+154:
        result.val = 0.5 * x * x
        result.err = 4.440892098500626e-16 * abs(result.val)
        return 0
    else:
        result.val = _inf
        result.err = _inf
        gsl_error('overflow', 16)
        return 16

def gsl_sf_fermi_dirac_2_e(x, result):
    if x < -708.3964185322641:
        result.val = 0.0
        result.err = 2.2250738585072014e-308
        gsl_error('underflow', 15)
        return 15
    elif x < -1.0:
        ex = _exp(x)
        term = ex
        sum = term
        for n in range(2, 100):
            rat = (n - 1.0) / n if n else _fdiv(n - 1.0, n)
            term *= -ex * rat * rat * rat
            sum += term
            if abs(term / sum if sum else _fdiv(term, sum)) < 2.220446049250313e-16:
                break
        result.val = sum
        result.err = 4.440892098500626e-16 * abs(sum)
        return 0
    elif x < 1.0:
        return cheb_eval_e(fd_2_a_cs, x, result)
    elif x < 4.0:
        t = 0.6666666666666666 * (x - 1.0) - 1.0
        return cheb_eval_e(fd_2_b_cs, t, result)
    elif x < 10.0:
        t = 0.3333333333333333 * (x - 4.0) - 1.0
        return cheb_eval_e(fd_2_c_cs, t, result)
    elif x < 30.0:
        t = 0.1 * x - 2.0
        c = gsl_sf_result_struct()
        cheb_eval_e(fd_2_d_cs, t, c)
        result.val = c.val * x * x * x
        result.err = c.err * x * x * x + 6.661338147750939e-16 * abs(result.val)
        return 0
    elif x < 165140.3718518207:
        t = (60.0 / x if x else _fdiv(60.0, x)) - 1.0
        c = gsl_sf_result_struct()
        cheb_eval_e(fd_2_e_cs, t, c)
        result.val = c.val * x * x * x
        result.err = c.err * x * x * x + 6.661338147750939e-16 * abs(result.val)
        return 0
    elif x < 5.64380309412229e+102:
        result.val = 0.16666666666666666 * x * x * x
        result.err = 6.661338147750939e-16 * abs(result.val)
        return 0
    else:
        result.val = _inf
        result.err = _inf
        gsl_error('overflow', 16)
        return 16

def gsl_sf_fermi_dirac_int_e(j, x, result):
    if j < -1:
        return fd_nint(j, x, result)
    elif j == -1:
        return gsl_sf_fermi_dirac_m1_e(x, result)
    elif j == 0:
        return gsl_sf_fermi_dirac_0_e(x, result)
    elif j == 1:
        return gsl_sf_fermi_dirac_1_e(x, result)
    elif j == 2:
        return gsl_sf_fermi_dirac_2_e(x, result)
    elif x < 0.0:
        return fd_neg(float(j), x, result)
    elif x == 0.0:
        return gsl_sf_eta_int_e(j + 1, result)
    elif x < 1.5:
        return fd_series_int(j, x, result)
    else:
        fasymp = gsl_sf_result_struct()
        stat_asymp = fd_asymp(float(j), x, fasymp)
        if stat_asymp == 0:
            result.val = fasymp.val
            result.err = fasymp.err
            result.err += 4.440892098500626e-16 * abs(result.val)
            return stat_asymp
        else:
            return fd_UMseries_int(j, x, result)

def gsl_sf_fermi_dirac_mhalf_e(x, result):
    if x < -708.3964185322641:
        result.val = 0.0
        result.err = 2.2250738585072014e-308
        gsl_error('underflow', 15)
        return 15
    elif x < -1.0:
        ex = _exp(x)
        term = ex
        sum = term
        for n in range(2, 200):
            rat = (n - 1.0) / n if n else _fdiv(n - 1.0, n)
            term *= -ex * _sqrt(rat)
            sum += term
            if abs(term / sum if sum else _fdiv(term, sum)) < 2.220446049250313e-16:
                break
        result.val = sum
        result.err = 2.0 * abs(sum) * 2.220446049250313e-16
        return 0
    elif x < 1.0:
        return cheb_eval_e(fd_mhalf_a_cs, x, result)
    elif x < 4.0:
        t = 0.6666666666666666 * (x - 1.0) - 1.0
        return cheb_eval_e(fd_mhalf_b_cs, t, result)
    elif x < 10.0:
        t = 0.3333333333333333 * (x - 4.0) - 1.0
        return cheb_eval_e(fd_mhalf_c_cs, t, result)
    elif x < 30.0:
        rtx = _sqrt(x)
        t = 0.1 * x - 2.0
        c = gsl_sf_result_struct()
        cheb_eval_e(fd_mhalf_d_cs, t, c)
        result.val = c.val * rtx
        result.err = c.err * rtx + 1.1102230246251565e-16 * abs(result.val)
        return 0
    else:
        return fd_asymp(-0.5, x, result)

def gsl_sf_fermi_dirac_half_e(x, result):
    if x < -708.3964185322641:
        result.val = 0.0
        result.err = 2.2250738585072014e-308
        gsl_error('underflow', 15)
        return 15
    elif x < -1.0:
        ex = _exp(x)
        term = ex
        sum = term
        for n in range(2, 100):
            rat = (n - 1.0) / n if n else _fdiv(n - 1.0, n)
            term *= -ex * rat * _sqrt(rat)
            sum += term
            if abs(term / sum if sum else _fdiv(term, sum)) < 2.220446049250313e-16:
                break
        result.val = sum
        result.err = 2.0 * abs(sum) * 2.220446049250313e-16
        return 0
    elif x < 1.0:
        return cheb_eval_e(fd_half_a_cs, x, result)
    elif x < 4.0:
        t = 0.6666666666666666 * (x - 1.0) - 1.0
        return cheb_eval_e(fd_half_b_cs, t, result)
    elif x < 10.0:
        t = 0.3333333333333333 * (x - 4.0) - 1.0
        return cheb_eval_e(fd_half_c_cs, t, result)
    elif x < 30.0:
        x32 = x * _sqrt(x)
        t = 0.1 * x - 2.0
        c = gsl_sf_result_struct()
        cheb_eval_e(fd_half_d_cs, t, c)
        result.val = c.val * x32
        result.err = c.err * x32 + 3.3306690738754696e-16 * abs(result.val)
        return 0
    else:
        return fd_asymp(0.5, x, result)

def gsl_sf_fermi_dirac_3half_e(x, result):
    if x < -708.3964185322641:
        result.val = 0.0
        result.err = 2.2250738585072014e-308
        gsl_error('underflow', 15)
        return 15
    elif x < -1.0:
        ex = _exp(x)
        term = ex
        sum = term
        for n in range(2, 100):
            rat = (n - 1.0) / n if n else _fdiv(n - 1.0, n)
            term *= -ex * rat * rat * _sqrt(rat)
            sum += term
            if abs(term / sum if sum else _fdiv(term, sum)) < 2.220446049250313e-16:
                break
        result.val = sum
        result.err = 2.0 * abs(sum) * 2.220446049250313e-16
        return 0
    elif x < 1.0:
        return cheb_eval_e(fd_3half_a_cs, x, result)
    elif x < 4.0:
        t = 0.6666666666666666 * (x - 1.0) - 1.0
        return cheb_eval_e(fd_3half_b_cs, t, result)
    elif x < 10.0:
        t = 0.3333333333333333 * (x - 4.0) - 1.0
        return cheb_eval_e(fd_3half_c_cs, t, result)
    elif x < 30.0:
        x52 = x * x * _sqrt(x)
        t = 0.1 * x - 2.0
        c = gsl_sf_result_struct()
        cheb_eval_e(fd_3half_d_cs, t, c)
        result.val = c.val * x52
        result.err = c.err * x52 + 5.551115123125783e-16 * abs(result.val)
        return 0
    else:
        return fd_asymp(1.5, x, result)

def gsl_sf_fermi_dirac_inc_0_e(x, b, result):
    if b < 0.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    else:
        arg = b - x
        f0 = gsl_sf_result_struct()
        status = gsl_sf_fermi_dirac_0_e(arg, f0)
        result.val = f0.val - arg
        result.err = f0.err + 2.220446049250313e-16 * (abs(x) + abs(b))
        return status

def gsl_sf_fermi_dirac_m1(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_fermi_dirac_m1_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_fermi_dirac_m1_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_fermi_dirac_0(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_fermi_dirac_0_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_fermi_dirac_0_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_fermi_dirac_1(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_fermi_dirac_1_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_fermi_dirac_1_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_fermi_dirac_2(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_fermi_dirac_2_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_fermi_dirac_2_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_fermi_dirac_int(j, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_fermi_dirac_int_e(j, x, result)
    if status != 0:
        gsl_error('gsl_sf_fermi_dirac_int_e(j, x, &result)', status)
        return result.val
    return result.val

def gsl_sf_fermi_dirac_mhalf(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_fermi_dirac_mhalf_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_fermi_dirac_mhalf_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_fermi_dirac_half(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_fermi_dirac_half_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_fermi_dirac_half_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_fermi_dirac_3half(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_fermi_dirac_3half_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_fermi_dirac_3half_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_fermi_dirac_inc_0(x, b):
    result = gsl_sf_result_struct()
    status = gsl_sf_fermi_dirac_inc_0_e(x, b, result)
    if status != 0:
        gsl_error('gsl_sf_fermi_dirac_inc_0_e(x, b, &result)', status)
        return result.val
    return result.val
from .._err import gsl_error
from ..specfunc.zeta import gsl_sf_eta_int_e
from ..specfunc.exp import gsl_sf_exp_err_e
from ..specfunc.exp_.exp_mult import gsl_sf_exp_mult_err_e
from ..specfunc.gamma_.gamma import gsl_sf_fact_e
from ..specfunc.hyperg_.hyperg_1F1 import gsl_sf_hyperg_1F1_int_e
from ..specfunc.hyperg_U import gsl_sf_hyperg_U_int_e
from ..specfunc.gamma_.lngamma import gsl_sf_lngamma_e
from ..specfunc.pow_int import gsl_sf_pow_int
