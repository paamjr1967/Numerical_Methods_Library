"""Translated from specfunc/gamma/psi.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2004, 2005, 2006 Gerard Jungman
Copyright (C) 2026 Patrick Alken
GNU General Public License, version 3 or later.
"""
from ..._rt import _Struct, _ceil, _fdiv, _floor, _inf, _int, _log, _nan, _sqrt
from ..._types import gsl_dd, gsl_sf_result_struct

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
_gsl_sf_psi_1piy_e_z = [1.2020569031595942, 1.03692775514337, 1.008349277381923, 1.0020083928260821, 1.0004941886041194, 1.0001227133475785, 1.000030588236307, 1.0000076371976379, 1.0000019082127165, 1.0000004769329869, 1.000000119219926, 1.0000000298035034, 1.0000000074507118, 1.0000000018626598, 1.0000000004656628, 1.0000000001164155, 1.0000000000291038, 1.000000000007276, 1.000000000001819, 1.0000000000004547, 1.0000000000001137, 1.0000000000000284, 1.000000000000007, 1.0000000000000018, 1.0000000000000004, 1.0000000000000002, 1.0, 1.0, 1.0, 1.0]
_gsl_sf_psi_1piy_e_d = [0.8339357939112115, -0.1527243575768862, -0.13450416471668394, 0.2182800650912971, -0.15818689794526725, 0.041787593415390886, 0.04726114825872147, -0.07171946379910903, 0.04519551964351944, -0.004528140420333273, -0.021017416357157984, 0.023440348627127894, -0.011449299117885513, -0.0018111821271101366, 0.00822773730817464, -0.00714653257078362, 0.0024718062034436287, 0.001559293588057495, -0.002935003816790822, 0.0020372193108955387, -0.00037397194294551747, -0.0007726099280283101, 0.0009767109842804527, -0.0005355394138859814, -1.6879695968530327e-05, 0.0003174239685319616, -0.00030554199659961945, 0.00012501273366563386, 4.7477680489177044e-05, -0.00011730490091536783, 8.976016964604439e-05, -2.3220464247743165e-05, -2.735032426039642e-05, 4.017992482602626e-05, -2.4519911197940557e-05, 1.7755389456403172e-06, 1.2004338948189107e-05, -1.2910224775354732e-05, 6.0726915015794306e-06, 1.2216254386508197e-06, -4.621810765243225e-06, 3.900918651959969e-06]
_gsl_sf_psi_1piy_e_b = [0.08333333333333333, -0.008333333333333333, 0.003968253968253968, -0.004166666666666667, 0.007575757575757576, -0.021092796092796094, 0.08333333333333333, -0.4432598039215686, 3.0539543302701198, -26.456212121212122]
_gsl_sf_psi_1piy_e_cs1 = [1.8173891444602546, 0.5435589202117077, -0.07047631350266047, 0.01135293600125031, -0.0018120086438345995, 0.00022723737896139203, 7.704414997800082e-07, -1.5383306902848883e-05, 7.657900912269516e-06, -2.7561421922954247e-06, 8.310047109642719e-07, -2.1562054891366694e-07, 4.711646106747619e-08, -7.827247556665262e-09, 5.154970259940417e-10, 2.8759205836980094e-10, -1.7108876755915077e-10, 6.147469064789731e-11, -1.7545752071083618e-11, 4.175403580005945e-12, -8.043748648608517e-13, 1.0357296585700606e-13, 3.95169514813429e-15, -8.578576438208142e-15, 3.75400257634764e-15, -1.1985274198075083e-15, 3.1680230406827754e-16, -7.031897383464743e-17, 1.2291399796926257e-17, -1.1697956079442933e-18, -2.5553908547548402e-19, 1.967144600609758e-19, -7.567287213043221e-20, 2.26555302111408e-20]
_gsl_sf_psi_1piy_e_cs2 = [3.797552936677861, 0.44830700682807706, -0.05002880177694909, 0.007410564201371545, -0.0012290248130898528, 0.00021629841638476805, -3.942734198805133e-05, 7.3449440529517015e-06, -1.386536972820118e-06, 2.636029484279134e-07, -5.021463948683638e-08, 9.537985026770519e-09, -1.796747524432352e-09, 3.3337317583645924e-10, -6.031428382087572e-11, 1.0463051446054601e-11, -1.6839317225749678e-12, 2.3149261474561714e-13, -1.9050641715977077e-14, -3.2532834077230304e-15, 2.4809483202859736e-15, -9.692342141951956e-16, 3.154822829368793e-16, -9.412033749490853e-17, 2.6646022239994987e-17, -7.271188272785952e-18, 1.9269994050282434e-18, -4.977178611250689e-19, 1.2544253558964728e-19]
_gsl_sf_psi_1piy_e_cs_lo = cheb_series_struct((_gsl_sf_psi_1piy_e_cs1, 0), 33, 1.25, 4.0, 33)
_gsl_sf_psi_1piy_e_cs_hi = cheb_series_struct((_gsl_sf_psi_1piy_e_cs2, 0), 28, 4.0, 10.0, 28)
_psi_complex_asymp_c1 = -0.1
_psi_complex_asymp_c2 = 0.047619047619047616
_psi_complex_asymp_c3 = -0.05
_psi_x0_series_c = [0.9676722454476212, -0.4427631689835921, 0.258499760955651, -0.16394270544240652, 0.10782405069126237, -0.07219956125645471, 0.04880428816414311, -0.03316112647484736, 0.022597648232218104, -0.01542476590494896, 0.010538791616612175, -0.007204534386356869, 0.004926781395729853, -0.003369801655439328, 0.002305126326734928, -0.0015769367714301972, 0.0010788252019162967, -0.0007380709389960052, 0.000504953265834602, -0.0003454680251063077, 0.00023635601564027053, -0.00016170622091974803, 0.0001106337276874741, -7.569179582195066e-05, 5.178575795222081e-05, -3.5430070947659604e-05, 2.424006611860132e-05, -1.6584242271854135e-05, 1.134638458466385e-05, -7.762817668462094e-06, 5.3110609208898636e-06, -3.6336507898010456e-06, 2.486022733129538e-06, -1.7008538854332607e-06, 1.1636675363548843e-06, -7.96142543124197e-07, 5.446941930669446e-07, -3.7266161283438227e-07, 2.549626552021554e-07, -1.7443695117727745e-07]
_psi_pos_b = [0.08333333333333333, -0.008333333333333333, 0.003968253968253968, -0.004166666666666667, 0.007575757575757576, -0.021092796092796094, 0.08333333333333333, -0.4432598039215686, 3.0539543302701198, -26.456212121212122]
_psi_dd_bdd = [0.08333333333333333, 4.625929269271485e-18, -0.008333333333333333, -1.1564823173178714e-19, 0.003968253968253968, 2.20282346155785e-19, -0.004166666666666667, -5.782411586589357e-20, 0.007575757575757576, -2.1026951223961299e-19, -0.021092796092796094, 1.3911677399530732e-18, 0.08333333333333333, 4.625929269271485e-18, -0.4432598039215686, -2.0462934179365632e-17, 3.0539543302701198, -1.0882720820608607e-17, -26.456212121212122, 7.449932926454383e-16, 281.46014492753625, -1.647635329298783e-14, -3607.5105463980462, -1.5347029033579816e-13, 54827.583333333336, -2.4253192047278085e-12, -974936.8238505747, -4.2284185858978625e-11, 20052695.79668808, -8.878409127275055e-10]
_psi1_pos_b1 = [0.16666666666666666, -0.03333333333333333, 0.023809523809523808, -0.03333333333333333, 0.07575757575757576, -0.2531135531135531, 1.1666666666666667, -7.092156862745098, 54.971177944862156, -529.1242424242424]
psi_table = [0.0, -0.5772156649015329, 0.42278433509846713, 0.9227843350984671, 1.2561176684318005, 1.5061176684318005, 1.7061176684318005, 1.8727843350984672, 2.01564147795561, 2.14064147795561, 2.251752589066721, 2.351752589066721, 2.442661679975812, 2.5259950133091453, 2.6029180902322224, 2.6743466616607936, 2.7410133283274605, 2.8035133283274605, 2.862336857739225, 2.9178924132947808, 2.970523992242149, 3.020523992242149, 3.0681430398611966, 3.113597585315742, 3.1570758461853075, 3.198742512851974, 3.238742512851974, 3.2772040513135123, 3.3142410883505495, 3.349955374064835, 3.384438132685525, 3.4177714660188583, 3.4500295305349873, 3.4812795305349873, 3.5115825608380176, 3.5409943255439, 3.5695657541153283, 3.5973435318931064, 3.624370558920133, 3.6506863483938177, 3.676327374034843, 3.701327374034843, 3.725717617937282, 3.749527141746806, 3.7727829557002943, 3.7955102284275672, 3.8177324506497894, 3.839471581084572, 3.8607481768292526, 3.881581510162586, 3.901989673427892, 3.921989673427892, 3.941597516565147, 3.9608282857959165, 3.979696210324218, 3.9982147288427368, 4.016396547024555, 4.034253689881698, 4.0517975495308205, 4.069038928841166, 4.0859880813835385, 4.102654748050205, 4.119048190673156, 4.135177222931221, 4.1510502388042365, 4.1666752388042365, 4.182059854188852, 4.1972113693403665, 4.212136742474695, 4.226842624827636, 4.241335378450825, 4.255621092736539, 4.269705599778792, 4.283594488667681, 4.297293118804667, 4.310806632318181, 4.324139965651515, 4.3372978603883565, 4.35028487337537, 4.363105386195882, 4.375763614043984, 4.388263614043984, 4.40060929305633, 4.412804415007549, 4.424852607778633, 4.436757369683395, 4.448522075565748, 4.460149982542492, 4.471644235416055, 4.483007871779692, 4.494243826835872, 4.505354937946983, 4.516343948935994, 4.527213514153385, 4.537966202325428, 4.548604500197769, 4.559130815987242, 4.569547482653909, 4.579856761004424, 4.590060842637078, 4.600161852738087]
psi_1_table = [0.0, 1.6449340668482264, 0.6449340668482264, 0.39493406684822646, 0.2838229557371153, 0.22132295573711533, 0.18132295573711532, 0.15354517795933756, 0.1331370146940314, 0.11751201469403143, 0.10516633568168575, 0.09516633568168574, 0.08690187287176838, 0.07995742842732395, 0.07404026866401034, 0.0689382278476838, 0.06449378340323936, 0.060587533403239364, 0.05712732579078261, 0.05404090603769619, 0.05127082293520312, 0.04877082293520312, 0.04650324923905799, 0.04443713353657865, 0.04254677436833669, 0.04081066325722558, 0.03921066325722558, 0.03773137331639718, 0.036359631203914326, 0.03508412099983269, 0.033895060357739946, 0.032783949246628835, 0.03174336652030209, 0.03076680402030209, 0.029848530374755718, 0.02898347847164153, 0.028167151941029287, 0.027395547002757682, 0.02666508681283803, 0.02597256603721476, 0.02531510384129103, 0.024690103841291028, 0.024095219843670565, 0.023528326419634284, 0.02298749353699502, 0.022470964611375183, 0.021977137450881357, 0.021504547658820865, 0.021051854132338295, 0.020617826354560515, 0.020201333226697125, 0.019801333226697127, 0.019416865714201932, 0.01904704322899483, 0.018691044652989135, 0.018348109124868422, 0.018017530612471726, 0.017698653061451318, 0.0173908660500632, 0.017093600889540015, 0.016806327117635387, 0.01652854933985761, 0.01625980437882563, 0.015999658697243943, 0.01574770606433893, 0.01550356543933893, 0.015266879048806387, 0.015037310637419792, 0.014814543874220862, 0.014598280898442315, 0.014388240990859875, 0.014184159358206813, 0.013985786019583524, 0.013792884785015624, 0.013605232317385673, 0.01342261726990576, 0.013244839492127984, 0.013071709298222167, 0.012903046791897322, 0.012738681242916388, 0.012578450510661943, 0.012422200510661943, 0.012269784720386069, 0.012121063720980953, 0.011975904771931745, 0.011834181415922674, 0.011695773111424404, 0.01156056489076459, 0.011428447041643173, 0.011299314810238213, 0.011173068124213722, 0.011049611334090265, 0.010928852971573661, 0.010810705523558537, 0.010695085220633345, 0.0105819118390127, 0.010471108514912978, 0.010362601570468534, 0.010256320350360127, 0.01015219706839428, 0.010050166663333571]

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

def gsl_sf_psi_int_e(n, result):
    if n <= 0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif n <= 100:
        result.val = psi_table[n]
        result.err = 2.220446049250313e-16 * abs(result.val)
        return 0
    else:
        c2 = -0.08333333333333333
        c3 = 0.008333333333333333
        c4 = -0.003968253968253968
        c5 = 0.004166666666666667
        ni2 = (1.0 / n if n else _fdiv(1.0, n)) * (1.0 / n if n else _fdiv(1.0, n))
        ser = ni2 * (c2 + ni2 * (c3 + ni2 * (c4 + ni2 * c5)))
        result.val = _log(float(n)) - (0.5 / n if n else _fdiv(0.5, n)) + ser
        result.err = 2.220446049250313e-16 * (abs(_log(float(n))) + abs(0.5 / n if n else _fdiv(0.5, n)) + abs(ser))
        result.err += 2.220446049250313e-16 * abs(result.val)
        return 0

def gsl_sf_psi_e(x, result):
    if x <= 0.0 and x == _floor(x):
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif x > 0.0:
        return psi_pos(x, result)
    else:
        return psi_neg(x, result)

def gsl_sf_psi_1piy_e(y, result):
    ay = abs(y)
    if ay <= 0.5:
        y2 = ay * ay
        s = _gsl_sf_psi_1piy_e_z[29]
        for k in range(28, 0 - 1, -1):
            s = _gsl_sf_psi_1piy_e_z[k] - y2 * s
        result.val = y2 * s - 0.5772156649015329
        result.err = 4.440892098500626e-16 * (0.5772156649015329 + abs(result.val))
        return 0
    elif ay <= 1.25:
        t = ay - 0.8838206378941847 - -9.311717376427243e-19
        p = _gsl_sf_psi_1piy_e_d[41]
        for k in range(40, 0 - 1, -1):
            p = p * t + _gsl_sf_psi_1piy_e_d[k]
        result.val = t * p
        result.err = 4.440892098500626e-16 * abs(result.val)
        return 0
    elif ay <= 10.0:
        status = cheb_eval_e(_gsl_sf_psi_1piy_e_cs_lo if ay <= 4.0 else _gsl_sf_psi_1piy_e_cs_hi, ay, result)
        result.err += 4.440892098500626e-16 * abs(result.val)
        return status
    else:
        w = _fdiv(1.0, ay * ay)
        ly = _log(ay)
        s = _gsl_sf_psi_1piy_e_b[9]
        for k in range(8, 0 - 1, -1):
            s = _gsl_sf_psi_1piy_e_b[k] - w * s
        s *= w
        result.val = ly + s
        result.err = 4.440892098500626e-16 * (abs(ly) + abs(s))
        return 0

def gsl_sf_psi_1_int_e(n, result):
    if n <= 0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif n <= 100:
        result.val = psi_1_table[n]
        result.err = 2.220446049250313e-16 * result.val
        return 0
    else:
        result.val = psi1_pos(float(n))
        result.err = 6.661338147750939e-16 * result.val
        return 0

def gsl_sf_psi_1_e(x, result):
    if x <= 0.0 and x == _floor(x):
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif x > 0.0:
        v = psi1_pos(x)
        if not gsl_finite(v):
            result.val = _inf
            result.err = _inf
            gsl_error('overflow', 16)
            return 16
        result.val = v
        result.err = 6.661338147750939e-16 * v
        return 0
    else:
        s = gsl_sf_sin_pi(x)
        q = 3.141592653589793 / s if s else _fdiv(3.141592653589793, s)
        d = q * q
        r = psi1_pos(1.0 - x)
        if not gsl_finite(d):
            result.val = _inf
            result.err = _inf
            gsl_error('overflow', 16)
            return 16
        result.val = d - r
        result.err = 6.661338147750939e-16 * (d + r)
        return 0

def gsl_sf_psi_n_e(n, x, result):
    if n == 0:
        return gsl_sf_psi_e(x, result)
    elif n == 1:
        return gsl_sf_psi_1_e(x, result)
    elif n < 0 or x <= 0.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    else:
        ln_nf = gsl_sf_result_struct()
        hzeta = gsl_sf_result_struct()
        stat_hz = gsl_sf_hzeta_e(n + 1.0, x, hzeta)
        stat_nf = gsl_sf_lnfact_e(n & 4294967295, ln_nf)
        stat_e = gsl_sf_exp_mult_err_e(ln_nf.val, ln_nf.err, hzeta.val, hzeta.err, result)
        if not n & 1:
            result.val = -result.val
        return stat_e if stat_e != 0 else stat_nf if stat_nf != 0 else stat_hz if stat_hz != 0 else 0

def psi_complex_asymp(z):
    zi = gsl_complex_inverse(z)
    w = gsl_complex_mul(zi, zi)
    cs = [0.0, 0.0]
    sum = [0.0, 0.0]
    sum = gsl_complex_mul_real(w, _psi_complex_asymp_c3 / _psi_complex_asymp_c2 if _psi_complex_asymp_c2 else _fdiv(_psi_complex_asymp_c3, _psi_complex_asymp_c2))
    sum = gsl_complex_add_real(sum, 1.0)
    sum = gsl_complex_mul_real(sum, _psi_complex_asymp_c2 / _psi_complex_asymp_c1 if _psi_complex_asymp_c1 else _fdiv(_psi_complex_asymp_c2, _psi_complex_asymp_c1))
    sum = gsl_complex_mul(sum, w)
    sum = gsl_complex_add_real(sum, 1.0)
    sum = gsl_complex_mul_real(sum, _psi_complex_asymp_c1)
    sum = gsl_complex_mul(sum, w)
    sum = gsl_complex_add_real(sum, 1.0)
    cs = gsl_complex_mul(sum, w)
    cs = gsl_complex_mul_real(cs, -0.08333333333333333)
    cs = gsl_complex_add(cs, gsl_complex_mul_real(zi, -0.5))
    return gsl_complex_add(gsl_complex_log(z), cs)

def psi_complex_rhp(z, result_re, result_im):
    n_recurse = 0
    a = [0.0, 0.0]
    if z[0] == 0.0 and z[1] == 0.0:
        result_re.val = 0.0
        result_im.val = 0.0
        result_re.err = 0.0
        result_im.err = 0.0
        return 1
    if z[0] < 20.0 and abs(z[1]) < 20.0:
        sp = _sqrt(20.0 + z[1])
        sn = _sqrt(20.0 - z[1])
        rhs = sp * sn - z[0]
        if rhs > 0.0:
            n_recurse = _int(_ceil(rhs))
    a = psi_complex_asymp(gsl_complex_add_real(z, float(n_recurse)))
    result_re.err = 4.440892098500626e-16 * abs(a[0])
    result_im.err = 4.440892098500626e-16 * abs(a[1])
    for i in range(n_recurse, 1 - 1, -1):
        zn = gsl_complex_add_real(z, i - 1.0)
        zn_inverse = gsl_complex_inverse(zn)
        a = gsl_complex_sub(a, zn_inverse)
        result_re.err += 4.440892098500626e-16 * abs(zn_inverse[0])
        result_im.err += 4.440892098500626e-16 * abs(zn_inverse[1])
    result_re.val = a[0]
    result_im.val = a[1]
    result_re.err += 4.440892098500626e-16 * abs(result_re.val)
    result_im.err += 4.440892098500626e-16 * abs(result_im.val)
    return 0

def gsl_sf_complex_psi_e(x, y, result_re, result_im):
    if x >= 0.0:
        z = gsl_complex_rect(x, y)
        return psi_complex_rhp(z, result_re, result_im)
    else:
        z = gsl_complex_rect(x, y)
        omz = gsl_complex_rect(1.0 - x, -y)
        zpi = gsl_complex_mul_real(z, 3.141592653589793)
        cotzpi = gsl_complex_cot(zpi)
        ret_val = psi_complex_rhp(omz, result_re, result_im)
        if gsl_finite(cotzpi[0]) and gsl_finite(cotzpi[1]):
            result_re.val -= 3.141592653589793 * cotzpi[0]
            result_im.val -= 3.141592653589793 * cotzpi[1]
            return ret_val
        else:
            gsl_error('singularity', 1)
            return 1

def gsl_sf_psi_int(n):
    result = gsl_sf_result_struct()
    status = gsl_sf_psi_int_e(n, result)
    if status != 0:
        gsl_error('gsl_sf_psi_int_e(n, &result)', status)
        return result.val
    return result.val

def gsl_sf_psi(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_psi_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_psi_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_psi_1piy(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_psi_1piy_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_psi_1piy_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_psi_1_int(n):
    result = gsl_sf_result_struct()
    status = gsl_sf_psi_1_int_e(n, result)
    if status != 0:
        gsl_error('gsl_sf_psi_1_int_e(n, &result)', status)
        return result.val
    return result.val

def gsl_sf_psi_1(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_psi_1_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_psi_1_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_psi_n(n, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_psi_n_e(n, x, result)
    if status != 0:
        gsl_error('gsl_sf_psi_n_e(n, x, &result)', status)
        return result.val
    return result.val

def psi_x0_series(th, tl):
    p = _psi_x0_series_c[39]
    dp = 40.0 * _psi_x0_series_c[39]
    for k in range(38, 0 - 1, -1):
        p = p * th + _psi_x0_series_c[k]
        dp = dp * th + (k + 1) * _psi_x0_series_c[k]
    return th * p + tl * dp

def psi_pos(x, result):
    if x < 1.0:
        t = gsl_dd_two_sum(x, -0.46163214496836225)
        p = psi_x0_series(t.hi, t.lo - 9.549995429965697e-17)
        r = 1.0 / x if x else _fdiv(1.0, x)
        if not gsl_finite(r):
            result.val = _inf
            result.err = _inf
            gsl_error('overflow', 16)
            return 16
        result.val = p - r
        result.err = 4.440892098500626e-16 * (abs(p) + r + abs(result.val))
        return 0
    elif x <= 2.0:
        result.val = psi_x0_series(x - 1.4616321449683622, -9.549995429965697e-17)
        result.err = 4.440892098500626e-16 * abs(result.val)
        return 0
    elif x < 10.0:
        n = _int(x) - 1
        y = x - n
        p = psi_x0_series(y - 1.4616321449683622, -9.549995429965697e-17)
        s = 0.0
        for k in range(n - 1, 0 - 1, -1):
            s += _fdiv(1.0, y + k)
        result.val = p + s
        result.err = 4.440892098500626e-16 * (abs(p) + s + abs(result.val))
        return 0
    else:
        w = _fdiv(1.0, x * x)
        lx = _log(x)
        s = _psi_pos_b[9]
        for k in range(8, 0 - 1, -1):
            s = s * w + _psi_pos_b[k]
        s = s * w + (0.5 / x if x else _fdiv(0.5, x))
        result.val = lx - s
        result.err = 4.440892098500626e-16 * (abs(lx) + abs(s))
        return 0

def psi_neg(x, result):
    u = gsl_dd_two_sum(1.0, -x)
    c = _fdiv(3.141592653589793 * gsl_sf_cos_pi(x), gsl_sf_sin_pi(x))
    p = gsl_sf_result_struct()
    status = psi_pos(u.hi, p)
    if status:
        result.val = _nan
        result.err = _nan
        return status
    if u.lo != 0.0:
        p.val += psi1_pos(u.hi) * u.lo
    if not gsl_finite(c):
        result.val = _inf
        result.err = _inf
        gsl_error('overflow', 16)
        return 16
    result.val = p.val - c
    t = abs(p.val) + abs(c)
    if t > 2.0 * abs(result.val):
        mag = [0.0]
        v = gsl_dd_sub(psi_dd(u, (mag, 0)), psi_dd_pi_cot_pi(x))
        result.val = v.hi + v.lo
        result.err = 4.440892098500626e-16 * abs(result.val) + 4e-32 * (mag[0] + abs(c))
    else:
        result.err = p.err + 6.661338147750939e-16 * (abs(c) + abs(result.val))
    return 0

def psi_dd(x, mag):
    one = gsl_dd(1.0, 0.0)
    n = _int(_ceil(20.0 - x.hi)) if x.hi < 20.0 else 0
    s = gsl_dd(0.0, 0.0)
    z = gsl_dd()
    w = gsl_dd()
    w2 = gsl_dd()
    a = gsl_dd()
    bk = gsl_dd()
    k = 0
    while k + 1 < n:
        a_1 = gsl_dd_add_d(x, float(k))
        s = gsl_dd_add(s, gsl_dd_div(gsl_dd_add_d(gsl_dd_mul_d(a_1, 2.0), 1.0), gsl_dd_mul(a_1, gsl_dd_add_d(a_1, 1.0))))
        k += 2
    if k < n:
        s = gsl_dd_add(s, gsl_dd_div(one, gsl_dd_add_d(x, float(k))))
    z = gsl_dd_add_d(x, float(n))
    w = gsl_dd_div(one, z)
    w2 = gsl_dd_mul(w, w)
    a.hi = _psi_dd_bdd[28]
    a.lo = _psi_dd_bdd[29]
    for k in range(13, 0 - 1, -1):
        bk.hi = _psi_dd_bdd[2 * k]
        bk.lo = _psi_dd_bdd[2 * k + 1]
        a = gsl_dd_add(gsl_dd_mul(a, w2), bk)
    else:
        k = min(13, 0 - 1)
    a = gsl_dd_add(gsl_dd_mul(a, w2), gsl_dd_mul_d(w, 0.5))
    lz = gsl_dd_log(z)
    mag[0][mag[1]] = abs(lz.hi) + abs(s.hi)
    return gsl_dd_sub(gsl_dd_sub(lz, a), s)

def psi_dd_pi_cot_pi(x):
    pi = gsl_dd(3.141592653589793, 1.2246467991473532e-16)
    xd = gsl_dd()
    sn = gsl_dd()
    cs = gsl_dd()
    xd.hi = x
    xd.lo = 0.0
    gsl_dd_sincos_pi(xd, sn, cs)
    return gsl_dd_div(gsl_dd_mul(pi, cs), sn)

def psi1_pos(x):
    z = x
    s = 0.0
    n = 0
    if x < 10.0:
        n = _int(_ceil(10.0 - x))
        z = x + n
    w = _fdiv(1.0, z * z)
    a = _psi1_pos_b1[9]
    for k in range(8, 0 - 1, -1):
        a = a * w + _psi1_pos_b1[k]
    s = (a * w + (0.5 / z if z else _fdiv(0.5, z)) + 1.0) / z if z else _fdiv(a * w + (0.5 / z if z else _fdiv(0.5, z)) + 1.0, z)
    for k in range(n - 1, 0 - 1, -1):
        y = x + k
        s += _fdiv(1.0, y * y)
    return s
from ...complex.math import gsl_complex_add, gsl_complex_add_real, gsl_complex_cot, gsl_complex_inverse, gsl_complex_log, gsl_complex_mul, gsl_complex_mul_real, gsl_complex_sub
from ...complex.inline import gsl_complex_rect
from ...dd.dd import gsl_dd_add, gsl_dd_add_d, gsl_dd_div, gsl_dd_log, gsl_dd_mul, gsl_dd_mul_d, gsl_dd_sincos_pi, gsl_dd_sub, gsl_dd_two_sum
from ..._err import gsl_error
from ...sys.infnan import gsl_finite
from ...specfunc.sincos_pi import gsl_sf_cos_pi, gsl_sf_sin_pi
from ...specfunc.exp_.exp_mult import gsl_sf_exp_mult_err_e
from ...specfunc.zeta import gsl_sf_hzeta_e
from ...specfunc.gamma_.gamma import gsl_sf_lnfact_e
