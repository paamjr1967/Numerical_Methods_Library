"""Translated from specfunc/gamma/lngamma.c of the GNU Scientific Library 2.9.
Copyright (C) 2026 Patrick Alken
GNU General Public License, version 3 or later.
"""
from ..._rt import _cos, _fdiv, _floor, _i32, _idiv, _int, _log, _nan, _sin
from ..._types import gsl_sf_result_struct
_lngamma1p_near0_P = [-0.40068563438653143, -1.331735474977809, -1.7317839983677255, -1.1101413603861376, -0.3615451242244997, -0.054715760099736194, -0.002834632275368716, -1.4216517515929312e-06]
_lngamma1p_near0_Q = [1.0, 3.9989361881136944, 6.504934567870273, 5.516762311710083, 2.5936645483667635, 0.6609582727048722, 0.08168770224281724, 0.0035683051537767777]
_lngamma1p_near1_y_P = [-0.06735230105319809, -0.09192223417832407, -0.046406838296033974, -0.010577524223260432, -0.0010489596561228218, -3.409145672888354e-05, -1.432184551033521e-08]
_lngamma1p_near1_y_Q = [1.0, 1.6703667261085602, 1.0897739752584232, 0.3498007478244577, 0.05693968635483895, 0.004303059701513149, 0.00011127415620254067]
_gamma_stirling_delta_c = [0.08333333333333333, -0.002777777777777778, 0.0007936507936507937, -0.0005952380952380953, 0.0008417508417508417, -0.0019175269175269176, 0.00641025641025641, -0.029550653594771242, 0.17964437236883057, -1.3924322169059011, 13.402864044168393]
_lngamma_near1_P = [-0.40068563438653143, -1.3065794365856416, -1.6629722854496651, -1.0404616751782134, -0.329645090655958, -0.04834535578151999, -0.0024159678721449394, -1.120053248848792e-06]
_lngamma_near1_Q = [1.0, 3.9361537067035925, 6.290802989071669, 5.230754050938658, 2.4051731267770275, 0.5977607965221533, 0.07181157767978388, 0.003037457442975794]
_lngamma_near2_P = [-0.0673523010531981, -0.09297580366286692, -0.047615895291610255, -0.011055234163430142, -0.0011235070349367331, -3.7770340220235853e-05, -1.7551736720551585e-08]
_lngamma_near2_Q = [1.0, 1.6860093911410539, 1.112505131640162, 0.36212409537463236, 0.05999088134290344, 0.0046372282886668606, 0.00012354709515568425]
_lngamma_middle_P = [0.0, 0.03648997397857652, 0.5447031128143504, 0.915071194830233, 0.5983086299313563, 0.17840126635278516, 0.023055571531318063, 0.0009526937144704317]
_lngamma_middle_Q = [1.0, 2.118445263550891, 1.7276066531558707, 0.677938929482977, 0.13002530543896998, 0.010787676186197808, 0.00025286104764050813, -9.36317666312046e-07]
_lngamma_neg_large_W = [0.4189385332046727, 0.08333333333333297, -0.0027777777772877554, 0.0007936505586430196, -0.00059518755745034, 0.0008363399189962821, -0.0016309293409657527]
lgamma_zeros = [-2.4570247382208006, -3.7075610815513266e-17, -2.7476826467274127, 9.055340329338315e-17, -3.14358088834998, -2.1818179852331714e-16, -3.955294284858598, -1.999428391746348e-17, -4.039361839740537, 2.1143995503980602e-16, -4.991544640560048, 1.5174411760571722e-16, -5.0082181683225935, -4.3926353491015815e-17, -5.998607480080875, -3.311862478893795e-16, -6.001385294453155, 6.415847287933042e-17, -6.999801507890638, 1.0550130037400023e-17, -7.000198333407325, 2.504354173632409e-16, -7.999975197095821, -5.261737128572354e-17, -8.000024800270682, -4.354586297860107e-16, -8.999997244250977, -2.2185620509727132e-16, -9.000002755714823, -9.491348611623208e-17, -9.99999972442663, 4.883037618642443e-16, -10.000000275573013, -3.4909708332642057e-16, -10.99999997494789, 1.9843998306985407e-16, -11.000000025052106, -6.850849812286175e-16, -11.999999997912324, -1.0020693920103036e-16, -12.000000002087676, 1.2222548112048185e-16, -12.99999999983941, 6.747262033096337e-16, -13.00000000016059, -6.745919484964342e-16, -13.99999999998853, 8.094860741926607e-16, -14.00000000001147, -8.094853704222662e-16, -14.999999999999236, 8.82932241476868e-16, -15.000000000000764, -8.829322382710274e-16, -15.999999999999952, -1.668613399265054e-16, -16.000000000000046, -1.6094954994609367e-15, -16.999999999999996, -7.412564244549576e-16, -17.000000000000004, 7.412564244550028e-16, -18.0, 1.5619206968586233e-16, -18.0, -1.561920696858622e-16, -19.0, 8.22063524662433e-18, -19.0, -8.22063524662433e-18, -20.0, 4.110317623312165e-19, -20.0, -4.110317623312165e-19, -21.0, 1.9572941063391263e-20, -21.0, -1.9572941063391263e-20, -22.0, 8.896791392450574e-22, -22.0, -8.896791392450574e-22, -23.0, 3.868170170630684e-23, -23.0, -3.868170170630684e-23, -24.0, 1.6117375710961184e-24, -24.0, -1.6117375710961184e-24, -25.0, 6.446950284384474e-26, -25.0, -6.446950284384474e-26, -26.0, 2.4795962632247976e-27, -26.0, -2.4795962632247976e-27, -27.0, 9.183689863795546e-29, -27.0, -9.183689863795546e-29, -28.0, 3.279889237069838e-30, 0.0, 0.0]
e_hi = 2.718281828459045
e_lo = 1.4456468917292502e-16
lgamma_coeff = [0.08333333333333333, -0.002777777777777778, 0.0007936507936507937, -0.0005952380952380953, 0.0008417508417508417, -0.0019175269175269176, 0.00641025641025641, -0.029550653594771242, 0.17964437236883057, -1.3924322169059011, 13.402864044168393, -156.84828462600203]
lgamma_neg_poly_coeff = [-1.044704781216989, -0.7782305330904057, -0.12024314713662344, -0.8886202355427312, -0.0634284310181484, -0.9176282204872979, 0.03785861085708515, -0.9341733618747365, 0.1520007117912068, -0.9697252578163962, 0.2788205613765887, -0.9475560525532617, -0.7904814408001736, 0.2257366771626494, -1.0103405242276635, 0.5895033531088183, -1.3027831864606605, 1.1095669683297373, -1.7877052471853463, 1.8431672522093314, -2.5702507974153646, 2.96272465324091, -3.881766977228748, -0.8430565186694192, -0.9007307074535097, 0.6907850597415766, -1.5714574536637218, 1.830491229184273, -3.033580501343015, 4.126868004210013, -6.226302470384837, 8.886294054752328, -13.053005331565737, 18.88301757578076, -28.307470864453226, 41.414460300822604, -0.7160435758996516, -1.1660574285890255, 1.5312814420426584, -3.1959170708555393, 5.342476029602517, -9.760480704063543, 17.17216724690779, -30.661346099348908, 54.41945910419376, -96.81174791840648, 171.93252618616302, -305.5345717488169, 567.9666269469928, -1021.9400375390136, -0.23852637693191414, 1.8020856790170219, 3.506275674054837, 6.5196196839645, 11.75663604365609, 21.040338743111032, 37.47998021215248, 66.69270764646357, 118.5969214540074, 210.87032902786933, 374.60019140329274, 664.9256300730046, 1237.1418040297096, 2281.3857338180756, -0.41939003261259933, 1.1595155903726009, 1.8570110606166135, 2.8831644988756584, 4.2695476278469915, 6.292870578714175, 9.178552045830783, 13.385745422880152, 19.476442300735183, 28.33631449884831, 41.203812298055986, 61.61278288501628, 90.72645743800207, -0.5400649246179795, 0.8033521909763831, 1.079905352604728, 1.4614073971249786, 1.8221702551313768, 2.306106582214321, 2.8338217338082505, 3.5198542506181716, 4.3206153590673, 5.335365175493835, 6.675528681738811, 8.282177097586464, -0.626080894817651, 0.5900197543087655, 0.6661716257481942, 0.8240481145327041, 0.861963874099599, 0.988046418719251, 1.0183290454104954, 1.1355790463453328, 1.1731378031024609, 1.291562533161419, 1.3603386607285806, 1.4923120245250903]
lgamma_neg_poly_deg = [10, 11, 12, 13, 13, 12, 11, 11]
lgamma_neg_poly_end = [10, 22, 35, 49, 63, 76, 88, 100]

def lngamma1p_near0(x, result):
    p = _lngamma1p_near0_P[0] + x * (_lngamma1p_near0_P[1] + x * (_lngamma1p_near0_P[2] + x * (_lngamma1p_near0_P[3] + x * (_lngamma1p_near0_P[4] + x * (_lngamma1p_near0_P[5] + x * (_lngamma1p_near0_P[6] + x * _lngamma1p_near0_P[7]))))))
    q = _lngamma1p_near0_Q[0] + x * (_lngamma1p_near0_Q[1] + x * (_lngamma1p_near0_Q[2] + x * (_lngamma1p_near0_Q[3] + x * (_lngamma1p_near0_Q[4] + x * (_lngamma1p_near0_Q[5] + x * (_lngamma1p_near0_Q[6] + x * _lngamma1p_near0_Q[7]))))))
    result.val = x * (-0.5772156649015329 + x * (0.8224670334241132 + x * (p / q if q else _fdiv(p, q))))
    result.err = 3.552713678800501e-15 * abs(result.val)
    return 0

def lngamma1p_near1_y(y, result):
    p = _lngamma1p_near1_y_P[0] + y * (_lngamma1p_near1_y_P[1] + y * (_lngamma1p_near1_y_P[2] + y * (_lngamma1p_near1_y_P[3] + y * (_lngamma1p_near1_y_P[4] + y * (_lngamma1p_near1_y_P[5] + y * _lngamma1p_near1_y_P[6])))))
    q = _lngamma1p_near1_y_Q[0] + y * (_lngamma1p_near1_y_Q[1] + y * (_lngamma1p_near1_y_Q[2] + y * (_lngamma1p_near1_y_Q[3] + y * (_lngamma1p_near1_y_Q[4] + y * (_lngamma1p_near1_y_Q[5] + y * _lngamma1p_near1_y_Q[6])))))
    result.val = y * (0.42278433509846713 + y * (0.3224670334241132 + y * (p / q if q else _fdiv(p, q))))
    result.err = 3.552713678800501e-15 * abs(result.val)
    return 0

def lngamma1p_near1(x, result):
    return lngamma1p_near1_y(x - 1.0, result)

def lngamma1p_recurrence(x, result):
    r = gsl_sf_result_struct()
    l1px = gsl_sf_log1p(x)
    if x < -0.6:
        t = 1.0 + x
        status = lngamma1p_near0(t, r)
    else:
        status = lngamma1p_near1_y(x, r)
    if status:
        result.val = _nan
        result.err = _nan
        return status
    result.val = r.val - l1px
    result.err = r.err + 2.220446049250313e-16 * (abs(r.val) + 2.0 * (abs(l1px) + abs(result.val)))
    return 0

def gamma_stirling_delta(x):
    z = _fdiv(1.0, x * x)
    p = _gamma_stirling_delta_c[10]
    for k in range(9, 0 - 1, -1):
        p = p * z + _gamma_stirling_delta_c[k]
    return p / x if x else _fdiv(p, x)

def lngamma_fallback_e(x, result):
    r = gsl_sf_result_struct()
    if x == 0.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    if x <= -28.0:
        return lngamma_neg_large(x, result)
    elif x > -28.0 and x < -3.0:
        return lngamma_neg(x, result)
    elif x >= -3.0 and x < -2.0:
        return lngamma_neg_minus3_minus2(x, result)
    elif x >= -2.0 and x <= -1.0:
        return lngamma_neg_minus2_minus1(x, result)
    elif x > -1.0 and x < -0.4:
        lx = _log(-x)
        status = lngamma1p_recurrence(x, r)
        if status:
            return status
        result.val = r.val - lx
        result.err = r.err + 2.220446049250313e-16 * (abs(r.val) + 2.0 * (abs(lx) + abs(result.val)))
        return 0
    elif x < 0.0:
        lx = _log(-x)
        status = lngamma1p_near0(x, r)
        if status:
            return status
        result.val = r.val - lx
        result.err = r.err + 2.220446049250313e-16 * (abs(r.val) + 2.0 * (abs(lx) + abs(result.val)))
        return 0
    elif x <= 0.4:
        lx = _log(x)
        status = lngamma1p_near0(x, r)
        if status:
            return status
        result.val = r.val - lx
        result.err = r.err + 2.220446049250313e-16 * (abs(r.val) + 2.0 * (abs(lx) + abs(result.val)))
        return 0
    elif x <= 0.8:
        lx = _log(x)
        status = lngamma1p_near1(x, r)
        if status:
            return status
        result.val = r.val - lx
        result.err = r.err + 2.220446049250313e-16 * (abs(r.val) + 2.0 * (abs(lx) + abs(result.val)))
        return 0
    elif x <= 1.23395:
        return lngamma_near1(x, result)
    elif x <= 1.67895:
        return lngamma_middle(x, result)
    elif x < 2.3:
        return lngamma_near2(x, result)
    elif x < 8.0:
        return lngamma_recurrence(x, result)
    else:
        return lngamma_stirling(x, result)

def lngamma_near1(x, result):
    z = x - 1.0
    p = _lngamma_near1_P[0] + z * (_lngamma_near1_P[1] + z * (_lngamma_near1_P[2] + z * (_lngamma_near1_P[3] + z * (_lngamma_near1_P[4] + z * (_lngamma_near1_P[5] + z * (_lngamma_near1_P[6] + z * _lngamma_near1_P[7]))))))
    q = _lngamma_near1_Q[0] + z * (_lngamma_near1_Q[1] + z * (_lngamma_near1_Q[2] + z * (_lngamma_near1_Q[3] + z * (_lngamma_near1_Q[4] + z * (_lngamma_near1_Q[5] + z * (_lngamma_near1_Q[6] + z * _lngamma_near1_Q[7]))))))
    result.val = z * (-0.5772156649015329 + z * (0.8224670334241132 + z * (p / q if q else _fdiv(p, q))))
    result.err = 3.552713678800501e-15 * abs(result.val)
    return 0

def lngamma_near2(x, result):
    z = x - 2.0
    p = _lngamma_near2_P[0] + z * (_lngamma_near2_P[1] + z * (_lngamma_near2_P[2] + z * (_lngamma_near2_P[3] + z * (_lngamma_near2_P[4] + z * (_lngamma_near2_P[5] + z * _lngamma_near2_P[6])))))
    q = _lngamma_near2_Q[0] + z * (_lngamma_near2_Q[1] + z * (_lngamma_near2_Q[2] + z * (_lngamma_near2_Q[3] + z * (_lngamma_near2_Q[4] + z * (_lngamma_near2_Q[5] + z * _lngamma_near2_Q[6])))))
    result.val = z * (0.42278433509846713 + z * (0.3224670334241132 + z * (p / q if q else _fdiv(p, q))))
    result.err = 3.552713678800501e-15 * abs(result.val)
    return 0

def lngamma_middle(x, result):
    t = x - 1.5
    p = _lngamma_middle_P[0] + t * (_lngamma_middle_P[1] + t * (_lngamma_middle_P[2] + t * (_lngamma_middle_P[3] + t * (_lngamma_middle_P[4] + t * (_lngamma_middle_P[5] + t * (_lngamma_middle_P[6] + t * _lngamma_middle_P[7]))))))
    q = _lngamma_middle_Q[0] + t * (_lngamma_middle_Q[1] + t * (_lngamma_middle_Q[2] + t * (_lngamma_middle_Q[3] + t * (_lngamma_middle_Q[4] + t * (_lngamma_middle_Q[5] + t * (_lngamma_middle_Q[6] + t * _lngamma_middle_Q[7]))))))
    ratio = p / q if q else _fdiv(p, q)
    result.val = -0.12078223763524522 + ratio
    result.err = 1.7763568394002505e-15 * (0.12078223763524522 + abs(ratio))
    return 0

def lngamma_reduce(x, lo, hi, hi_closed, y):
    n = _int(_floor(x - lo))
    y[0][y[1]] = x - float(n)
    if hi_closed and y[0][y[1]] > hi or (not hi_closed and y[0][y[1]] >= hi):
        n += 1
        y[0][y[1]] -= 1.0
    return n

def lngamma_recurrence(x, result):
    status = 0
    f = x - _floor(x)
    f0 = 0.2999999999999998
    f1 = 0.6789499999999999
    r = gsl_sf_result_struct()
    y = [0.0]
    p = 1.0
    if f >= f0 and f < f1:
        n = lngamma_reduce(x, 1.23395, 1.67895, 1, (y, 0))
        status = lngamma_middle(y[0], r)
    else:
        n = lngamma_reduce(x, 1.67895, 2.3, 0, (y, 0))
        status = lngamma_near2(y[0], r)
    if status:
        result.val = _nan
        result.err = _nan
        return status
    for j in range(n):
        p *= y[0] + float(j)
    lnp = _log(p)
    result.val = r.val + lnp
    result.err = r.err + 2.220446049250313e-16 * (float(n) + 2.0 * (abs(lnp) + abs(result.val)))
    return 0

def lngamma_stirling(x, result):
    l = _log(x)
    a = (x - 0.5) * (l - 1.0)
    r = gamma_stirling_delta(x)
    result.val = a - 0.5 + 0.9189385332046728 + r
    result.err = 4.440892098500626e-16 * (abs(a) + 0.5 + 0.9189385332046728 + abs(r) + abs(result.val))
    return 0

def lngamma_neg_minus3_minus2(x, result):
    i = _int(_floor(-2.0 * x))
    if i & 1 == 0 and float(i) == -2.0 * x:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    xn = -float(i) / 2.0 if i & 1 == 0 else (-float(i) - 1.0) / 2.0
    k = i - 4
    x0_hi = lgamma_zeros[2 * k]
    x0_lo = lgamma_zeros[2 * k + 1]
    xdiff = x - x0_hi - x0_lo
    j = _int(_floor(-8.0 * x)) - 16
    if j < 0:
        j = 0
    if j > 7:
        j = 7
    xm = (-33.0 - 2.0 * float(j)) * 0.0625
    x_adj = x - xm
    g = lgamma_neg_poly_coeff[lgamma_neg_poly_end[j]]
    for k in range(1, _i32(lgamma_neg_poly_deg[j]) + 1):
        g = g * x_adj + lgamma_neg_poly_coeff[lgamma_neg_poly_end[j] - k]
    else:
        k = max(1, _i32(lgamma_neg_poly_deg[j]) + 1)
    den = x - xn
    q = g * xdiff / den if den else _fdiv(g * xdiff, den)
    result.val = gsl_sf_log1p(q)
    result.err = 3.552713678800501e-15 * (abs(result.val) + abs(_fdiv(q, 1.0 + q)) + 1.0)
    return 0

def lngamma_neg_minus2_minus1(x, result):
    ax = -x
    rs = gsl_sf_result_struct()
    rg = gsl_sf_result_struct()
    status = gsl_sf_sin_pi_e(x, rs)
    if status:
        result.val = _nan
        result.err = _nan
        return status
    if rs.val == 0.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    if ax <= 1.23395:
        status = lngamma_near1(ax, rg)
    elif ax <= 1.67895:
        status = lngamma_middle(ax, rg)
    else:
        status = lngamma_near2(ax, rg)
    if status:
        result._set(rg)
        return status
    nadj = _log(_fdiv(3.141592653589793, abs(x * rs.val)))
    err_nadj = _fdiv(rs.err, abs(rs.val)) + 8.881784197001252e-16 * (abs(nadj) + 1.0)
    result.val = nadj - rg.val
    result.err = err_nadj + rg.err + 2.220446049250313e-16 * (abs(nadj) + abs(rg.val) + abs(result.val))
    return 0

def lngamma_product(t, x, x_eps, n):
    ret = 0.0
    ret_eps = 0.0
    for i in range(n):
        xi = x + float(i)
        quot = t / xi if xi else _fdiv(t, xi)
        m = gsl_dd_two_prod(quot, xi)
        rq = gsl_dd_two_prod(ret, quot)
        rhi = rq.hi
        rlo = rq.lo
        quot_lo = ((t - m.hi - m.lo) / xi if xi else _fdiv(t - m.hi - m.lo, xi)) - _fdiv(t * x_eps, xi * xi)
        rpq = ret + quot
        rpq_eps = ret - rpq + quot
        nret = rpq + rhi
        nret_eps = rpq - nret + rhi
        ret_eps += rpq_eps + nret_eps + rlo + ret_eps * quot + quot_lo + quot_lo * (ret + ret_eps)
        ret = nret
    return ret + ret_eps

def lngamma_neg_sinpi(x):
    if x <= 0.25:
        return _sin(3.141592653589793 * x)
    else:
        return _cos(3.141592653589793 * (0.5 - x))

def lngamma_neg_cospi(x):
    if x <= 0.25:
        return _cos(3.141592653589793 * x)
    else:
        return _sin(3.141592653589793 * (0.5 - x))

def lngamma_neg_cotpi(x):
    return _fdiv(lngamma_neg_cospi(x), lngamma_neg_sinpi(x))

def lngamma_neg(x, result):
    log_gamma_adj = 0.0
    bterm = [0.0] * 12
    log_gamma_low = 0.0
    i = _int(_floor(-2.0 * x))
    if i & 1 == 0 and float(i) == -2.0 * x:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    xn = -float(i) / 2.0 if i & 1 == 0 else (-float(i) - 1.0) / 2.0
    i -= 4
    x0_hi = lgamma_zeros[2 * i]
    x0_lo = lgamma_zeros[2 * i + 1]
    xdiff = x - x0_hi - x0_lo
    x_idiff = abs(xn - x)
    x0_idiff = abs(xn - x0_hi - x0_lo)
    if x0_idiff < x_idiff * 0.5:
        log_sinpi_ratio = _log(_fdiv(lngamma_neg_sinpi(x0_idiff), lngamma_neg_sinpi(x_idiff)))
    else:
        x0diff2 = (xdiff if i & 1 == 0 else -xdiff) * 0.5
        sx0d2 = lngamma_neg_sinpi(x0diff2)
        cx0d2 = lngamma_neg_cospi(x0diff2)
        log_sinpi_ratio = gsl_sf_log1p(2.0 * sx0d2 * (-sx0d2 + cx0d2 * lngamma_neg_cotpi(x_idiff)))
    y0 = 1.0 - x0_hi
    y0_eps = -x0_hi + (1.0 - y0) - x0_lo
    y = 1.0 - x
    y_eps = -x + (1.0 - y)
    if i < 6:
        n_up = _idiv(7 - i, 2)
        ny0 = y0 + float(n_up)
        ny0_eps = y0 - (ny0 - float(n_up)) + y0_eps
        y0 = ny0
        y0_eps = ny0_eps
        ny = y + float(n_up)
        ny_eps = y - (ny - float(n_up)) + y_eps
        y = ny
        y_eps = ny_eps
        prodm1 = lngamma_product(xdiff, y - float(n_up), y_eps, n_up)
        log_gamma_adj = -gsl_sf_log1p(prodm1)
    log_gamma_high = xdiff * gsl_sf_log1p((y0 - e_hi - e_lo + y0_eps) / e_hi if e_hi else _fdiv(y0 - e_hi - e_lo + y0_eps, e_hi)) + (y - 0.5 + y_eps) * gsl_sf_log1p(xdiff / y if y else _fdiv(xdiff, y)) + log_gamma_adj
    y0r = 1.0 / y0 if y0 else _fdiv(1.0, y0)
    yr = 1.0 / y if y else _fdiv(1.0, y)
    y0r2 = y0r * y0r
    yr2 = yr * yr
    rdiff = _fdiv(-xdiff, y * y0)
    dlast = rdiff
    elast = rdiff * yr * (yr + y0r)
    bterm[0] = dlast * lgamma_coeff[0]
    j = 1
    while j < 12:
        dnext = dlast * y0r2 + elast
        enext = elast * yr2
        bterm[j] = dnext * lgamma_coeff[j]
        dlast = dnext
        elast = enext
        j += 1
    for j in range(12):
        log_gamma_low += bterm[11 - j]
    log_gamma_ratio = log_gamma_high + log_gamma_low
    result.val = log_sinpi_ratio + log_gamma_ratio
    result.err = 1.7763568394002505e-15 * (abs(log_sinpi_ratio) + abs(log_gamma_high) + abs(log_gamma_low) + abs(result.val))
    return 0

def lngamma_neg_large(x, result):
    ax = -x
    z = 1.0 / ax if ax else _fdiv(1.0, ax)
    z2 = z * z
    w = _lngamma_neg_large_W[0] + z * (_lngamma_neg_large_W[1] + z2 * (_lngamma_neg_large_W[2] + z2 * (_lngamma_neg_large_W[3] + z2 * (_lngamma_neg_large_W[4] + z2 * (_lngamma_neg_large_W[5] + z2 * _lngamma_neg_large_W[6])))))
    l = _log(ax)
    a = (ax - 0.5) * (l - 1.0)
    lg = a + w
    glibc_bound = 2.077294420884752e-18
    rs = gsl_sf_result_struct()
    status = gsl_sf_sin_pi_e(x, rs)
    if status:
        result.val = _nan
        result.err = _nan
        return status
    if rs.val == 0.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    nadj = _log(_fdiv(3.141592653589793, abs(x * rs.val)))
    err_nadj = _fdiv(rs.err, abs(rs.val)) + 8.881784197001252e-16 * (abs(nadj) + 1.0)
    err_lg = glibc_bound + 8.881784197001252e-16 * (abs(a) + abs(w) + abs(lg) + 1.0)
    result.val = nadj - lg
    result.err = err_nadj + err_lg + 2.220446049250313e-16 * (abs(nadj) + abs(lg) + abs(result.val))
    return 0

def lngamma_sgn_fallback_e(x, result, sgn):
    if x > 0.0:
        sgn[0][sgn[1]] = 1.0
        return lngamma_fallback_e(x, result)
    else:
        rs = gsl_sf_result_struct()
        status = gsl_sf_sin_pi_e(x, rs)
        if status:
            result.val = _nan
            result.err = _nan
            sgn[0][sgn[1]] = _nan
            return status
        if rs.val == 0.0:
            sgn[0][sgn[1]] = 0.0
            result.val = _nan
            result.err = _nan
            gsl_error('domain error', 1)
            return 1
        sgn[0][sgn[1]] = -1.0 if rs.val < 0.0 else 1.0
        return lngamma_fallback_e(x, result)

def gsl_sf_lngamma_e(x, result):
    return lngamma_fallback_e(x, result)

def gsl_sf_lngamma_sgn_e(x, result, sgn):
    return lngamma_sgn_fallback_e(x, result, sgn)

def gsl_sf_lngamma1p_e(x, result):
    if x <= -1.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif x < -0.4:
        return lngamma1p_recurrence(x, result)
    elif x < 0.4:
        return lngamma1p_near0(x, result)
    elif x <= 2.0:
        return lngamma1p_near1(x, result)
    else:
        return gsl_sf_lngamma_e(1.0 + x, result)

def gsl_sf_lngamma(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_lngamma_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_lngamma_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_lngamma1p(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_lngamma1p_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_lngamma1p_e(x, &result)', status)
        return result.val
    return result.val
from ...dd.dd import gsl_dd_two_prod
from ..._err import gsl_error
from ...specfunc.log_.log1p import gsl_sf_log1p
from ...specfunc.sincos_pi import gsl_sf_sin_pi_e
