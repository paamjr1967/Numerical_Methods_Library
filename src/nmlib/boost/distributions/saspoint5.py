"""saspoint5

Copyright Takuma Yoshimura 2024.
Copyright Matt Borland 2024.

Translated from boost/math/distributions/saspoint5.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

P_122 = [0.6366197723675814, 217.27569971351346, 34906.316336134456, 3403329.0693269847, 219485577.04435745, 9660864359.487305, 290571833690.383, 5830893155931.061, 73791102271377.58, 526757196603002.5, 1757803536830635.2, 1858830419421443.0, 419828222275972.7]
Q_122 = [1.0, 341.2958710117791, 54890.71348273491, 5366414.553244103, 348045461.0049604, 15492074734.970175, 476490595358.64453, 10010482312840.273, 139703522470411.8, 1237248813341602.2, 6474375809211384.0, 1.776273182600376e+16, 2.0479281583253816e+16, 7451025346386407.0, 368496090049571.2]
P_123 = [0.4356684017686232, 7.124773573896554, 40.2466317948739, 90.48884976282059, 75.61753872886192, 12.69502539996945, -0.6593048021329333]
Q_123 = [1.0, 19.86238180415451, 152.85638301763262, 570.7069021116597, 1064.5492768019792, 913.1603527497649, 258.8724668372091]
P_124 = [0.29564544568174755, 2.237795375907916, 5.01302198171248, 2.7636313111634063, 0.11813485831107468, 0.02002870834621394, -0.007539798005553757, 0.0013729464877772952]
Q_124 = [1.0, 10.287962621478167, 38.51252745097846, 61.847436736780026, 37.71000500873025, 5.418663607400664]
P_125 = [0.17076240172520624, 0.843343631021919, 1.3970381915256436, 0.875843324574692, 0.18619955244374756, 0.007358582801815799, -0.00010369360769426608]
Q_125 = [1.0, 6.733634409525573, 17.42889666192093, 21.594326803508366, 12.981872698138186, 3.4070721142694604, 0.28022901254172944]
P_126 = [0.08610714691260411, 0.16968958594624534, 0.10949483329189222, 0.02766196224531306, 0.002449727480069131, 4.098536057722884e-05, -2.6356141515895485e-07]
Q_126 = [1.0, 3.0408285601885625, 3.5255866332395627, 1.9479552307970143, 0.5239567334007454, 0.06194535975939989, 0.0023106198419234774]
P_127 = [0.03914285804965134, 0.04071624840347801, 0.014334273334275309, 0.002016221781153947, 0.00010064801346775774, 9.515450467508923e-07, -3.5659894093643903e-09]
Q_127 = [1.0, 1.6390443161718702, 1.0381200319667732, 0.31814431079021066, 0.04819301556156665, 0.003254353915899414, 7.016269571281816e-05]
P_128 = [0.016505738422126288, 0.00805429762031496, 0.0013524923464785278, 9.186852526827868e-05, 2.234477909378066e-06, 1.0317691611139508e-08, -1.949131825924413e-11]
Q_128 = [1.0, 0.810113554189626, 0.25417532540996834, 0.0387119072807895, 0.0029252077016279246, 9.890941305266844e-05, 1.0714851331107072e-06]
P_129 = [0.0066004481049729054, 0.001593426449949503, 0.00013242970692296612, 4.453781369784359e-06, 5.364099581113946e-08, 1.2229378767991007e-10, -1.1630044304416523e-13]
Q_129 = [1.0, 0.4104464858030396, 0.06518873423998593, 0.005021512253086439, 0.00019174117963955114, 3.273166003115982e-06, 1.7884030121310222e-08]
P_130 = [0.0025433946177795576, 0.0003100695253578526, 1.3008268279608574e-05, 2.2071586847925558e-07, 1.3399665975602645e-09, 1.5350536046382798e-12, -7.426494163569655e-16]
Q_130 = [1.0, 0.2092033844508598, 0.01694226268976313, 0.0006656490596706898, 1.2965478566600985e-05, 1.1288613947456097e-07, 3.144201048991704e-10]
P_131 = [0.0009550856950678836, 5.8612549673320275e-05, 1.2375397132581093e-06, 1.0564381974593304e-08, 3.22502949410095e-11, 1.8536614468015795e-14, -4.539758073174031e-18]
Q_131 = [1.0, 0.10598085038647483, 0.004349660426520001, 8.663415383874465e-05, 8.556080822022361e-07, 3.777199683785093e-09, 5.332873615595717e-12]
P_132 = [0.19947114020071635, -0.019331009413143748, -0.008442826143090732, 0.0034729602428235605, -0.0004053980116898219]
Q_132 = [1.0, 0.7009732512585772, 0.26696968125883574, 0.05517851475036122, 0.006501300309799663]
P_133 = [0.5, 111.53008254958148, 11856.41675335235, 751503.7930777017, 30564823.367843848, 812176734.5300909, 13953318283.623451, 150394359286.07797, 979057903542.9355, 3738009928551.5015, 8126970903294.329, 9631540586438.184, 5777149040176.427, 1533219582520.9182, 136220966258.71822, 1707666550.65405]
Q_133 = [1.0, 224.33340464389815, 23998.4636687021, 1533537.9143208687, 63076495.247986175, 1704057691.693096, 30038122701.019527, 337519046677.5074, 2350016105181.091, 9909619482007.678, 24706667397854.484, 35144259393288.26, 26889143110611.773, 9997234842535.824, 1491902294092.3677, 56875298014.6894]
P_134 = [0.33130955000075807, 1.6301216230762212, 2.9776316146724877, 2.4927794873957527, 0.9496192623026496, 0.13836014898408758, 0.004008128640756523, -4.8205197876596046e-05]
Q_134 = [1.0, 5.435653831280464, 11.326516067213014, 11.335231624672643, 5.566714651704097, 1.2101170838950148, 0.08346182828724288]
P_135 = [0.2712803126893433, 0.7446108379741393, 0.717844128359407, 0.29878906094528884, 0.05227474114391023, 0.0030644798443778642, 2.604070710210449e-05]
Q_135 = [1.0, 3.062212575071883, 3.448273722314723, 1.7816611333893067, 0.42558047849290725, 0.04099838477311285, 0.0010434317218346765]
P_136 = [0.21392816227538372, 0.23513910923582818, 0.09359675151349327, 0.016431048959275385, 0.0012318672898921589, 3.1350096926103255e-05, 1.1702134675896598e-07]
Q_136 = [1.0, 1.2821218317782952, 0.6173210094068504, 0.13840031801931998, 0.014499479453589684, 0.0006177744462825466, 7.005210501692393e-06]
P_137 = [0.1637728029790872, 0.09690096039422143, 0.020826172571982812, 0.0019796518269314697, 8.054992735322042e-05, 1.1140197114577788e-06, 2.259320827705887e-09]
Q_137 = [1.0, 0.6924635638728656, 0.18072098716675597, 0.022041664732453104, 0.0012605207014066307, 2.939675342658754e-05, 1.8270699504225954e-07]
P_138 = [0.12261012256487427, 0.037027322212157224, 0.004060836184617896, 0.00019689813421593213, 4.08421066512187e-06, 2.8770741985322624e-08, 2.968501261803877e-11]
Q_138 = [1.0, 0.35582519130136303, 0.04772517661760467, 0.002991366051312261, 8.788957854323219e-05, 1.052357706240065e-06, 3.354238777699135e-09]
P_139 = [0.0903056141356415, 0.013756890441765264, 0.0007609472713832475, 1.8604830296756008e-05, 1.9453786049657543e-07, 6.905240939159963e-10, 3.5880843447781714e-13]
Q_139 = [1.0, 0.1805013477352723, 0.012280795828614693, 0.0003904215411152757, 5.816694492349151e-06, 3.530054156762018e-08, 5.698830254358739e-11]
P_140 = [0.06573335717669415, 0.00502795551798163, 0.0001396336160379971, 1.7138656463453386e-06, 8.995081563572471e-09, 1.6022946057229716e-11, 4.177117096229605e-15]
Q_140 = [1.0, 0.09101986373473683, 0.0031226347235757826, 5.005247951303256e-05, 3.759131887471497e-07, 1.1497013209889339e-09, 9.349571192713001e-13]
P_141 = [0.3989422804014327, 0.08122223887836215, 0.01685157037072717, 0.002198016272053748, -5.633217058549683e-05]
Q_141 = [1.0, 0.6025362409027686, 0.1992844714001211, 0.034801257796175544, 0.003385450044730589]
P_142 = [0.13609913064397514, 21.963443449831153, 1702.769548483432, 80218.73417863544, 2487501.121984568, 52061785.83004432, 731202030.6851673, 6660614031.383556, 36568789272.55908, 106061776220.3056, 123930642673.46147, 14998640814.952013, -617325587.2193571]
Q_142 = [1.0, 163.11114675382524, 12786.446150968544, 610371.5332417992, 19242211.59635077, 411544185.50225073, 5953433029.92055, 56561585888.97584, 330833154992.29315, 1060323921360.5421, 1500712820120.9546, 543552396263.9892, 95743491576.86609]
P_143 = [0.014669865074892024, 0.35838013178838557, 3.391537500295532, 15.545742487395728, 34.44038970396571, 30.188153196496298, 2.776790522946063, -0.07766652882329725]
Q_143 = [1.0, 17.25842803238762, 111.98351880014765, 325.96989305404816, 391.97880968067204, 129.8742527207149, 20.87401145196101]
P_144 = [0.026962786668934646, 0.32309118050744523, 1.4216401953354987, 2.7461317082812, 2.07865023346181, 0.25326717686374084, -0.025581625018630184, 0.0030268375047039836]
Q_144 = [1.0, 8.55049920135376, 24.87261191390479, 27.9519589592199, 9.882129161618238, 1.3974941795625195]
P_145 = [0.0479518653373241, 0.38183712579376594, 1.1337035370814632, 1.5521814576218684, 0.9609382711410365, 0.2118117554644256, 0.008845339606039157, 0.0017331461457100916, -3.63491208733877e-05]
Q_145 = [1.0, 6.369544630002537, 14.060189730683314, 13.383807510691666, 5.60958095533108, 1.1179603562337521, 0.11250848263748886, 0.005185039759497997]
P_146 = [0.08023954844933298, 0.24613293306835127, 0.28182017686711924, 0.14775406102837102, 0.0354638964490281, 0.0039999873009339375, 0.00038158192843482704, 1.8252092015435423e-05, -2.0615139674569034e-07, 6.7798654813801134e-09]
Q_146 = [1.0, 2.3924432903783, 2.1268346541637664, 0.9026122723345544, 0.2066679591914888, 0.02793289685252579, 0.002282162862165379, 0.00010419569053143776]
P_147 = [0.13929349326619556, 0.1267413809386617, 0.043111704030720024, 0.007505282692694981, 0.0008631004971785703, 6.75686286034522e-05, 3.1110262547312076e-06, 9.635136553999801e-08, -6.402236090130053e-11]
Q_147 = [1.0, 0.811234548272889, 0.2635255169917538, 0.04771182265331473, 0.00546090741266889, 0.000415325425646862, 2.0237768199844238e-05, 5.798233111548761e-07]
P_148 = [0.15791166061303777, 0.05597409556950992, 0.008928958540085604, 0.0008887952992738558, 5.663583355966077e-05, 2.4673319525394155e-06, 6.448298701818258e-08, 7.621932428643804e-10, -7.820354133316999e-14]
Q_148 = [1.0, 0.3490077825660026, 0.056530370287626044, 0.005543164426618013, 0.0003584989955017032, 1.5387291396833634e-05, 4.0851215232648257e-07, 4.7295961575647085e-09]
P_149 = [0.15915008607023456, 0.06071440025069111, 0.011002644372389174, 0.0012489273920933239, 9.829225186551713e-05, 5.583668375263472e-06, 2.290054086475802e-07, 6.443257183175183e-09, 1.0511036131623006e-10, 1.4808345062943286e-18]
Q_149 = [1.0, 0.3814703159773412, 0.0691330250512168, 0.007847122091825877, 0.0006175954796768211, 3.508293611790412e-05, 1.438891530715715e-06, 4.0484025488823586e-08, 6.604296364070451e-10]
P_150 = [0.15915494301778302, 0.0691506515614472, 0.014459018611115593, 0.0019261613832772403, 0.0001796401479067757, 1.3085253507063983e-05, 5.552596578840383e-07, 3.50107118687545e-08, -1.471025929337296e-22]
Q_150 = [1.0, 0.4344863577523305, 0.0908486933075321, 0.01210242890172433, 0.0011287123379477753, 8.221707257517768e-05, 3.488799324106501e-06, 2.1997879040745198e-07]
def saspoint5_pdf_plus_imp_prec(x):
    result = 0.0
    if x < 0.125:
        result = _div(evaluate_polynomial_11(P_122, x), evaluate_polynomial_13(Q_122, x))
    elif x < 0.25:
        t = x - 0.125
        result = _div(evaluate_polynomial_5(P_123, t), evaluate_polynomial_5(Q_123, t))
    elif x < 0.5:
        t2 = x - 0.25
        result = _div(evaluate_polynomial_6(P_124, t2), evaluate_polynomial_4(Q_124, t2))
    elif x < 1.0:
        t3 = x - 0.5
        result = _div(evaluate_polynomial_5(P_125, t3), evaluate_polynomial_5(Q_125, t3))
    elif x < 2.0:
        t4 = x - 1.0
        result = _div(evaluate_polynomial_5(P_126, t4), evaluate_polynomial_5(Q_126, t4))
    elif x < 4.0:
        t5 = x - 2.0
        result = _div(evaluate_polynomial_5(P_127, t5), evaluate_polynomial_5(Q_127, t5))
    elif x < 8.0:
        t6 = x - 4.0
        result = _div(evaluate_polynomial_5(P_128, t6), evaluate_polynomial_5(Q_128, t6))
    elif x < 16.0:
        t7 = x - 8.0
        result = _div(evaluate_polynomial_5(P_129, t7), evaluate_polynomial_5(Q_129, t7))
    elif x < 32.0:
        t8 = x - 16.0
        result = _div(evaluate_polynomial_5(P_130, t8), evaluate_polynomial_5(Q_130, t8))
    elif x < 64.0:
        t9 = x - 32.0
        result = _div(evaluate_polynomial_5(P_131, t9), evaluate_polynomial_5(Q_131, t9))
    else:
        t10 = _div(1.0, _sqrt(x))
        result = _div(_div(evaluate_polynomial_3(P_132, t10), evaluate_polynomial_3(Q_132, t10)) * t10, x)
    return result
def saspoint5_pdf_imp_prec(x):
    return saspoint5_pdf_plus_imp_prec(abs(x))
def saspoint5_pdf_imp(dist, x):
    function = 'boost::math::pdf(saspoint5<%1%>&, %1%)'
    result = [0.0]
    location = dist.location()
    scale = dist.scale()
    if 0 == int(check_location(function, location, (result, 0))):
        return result[0]
    if 0 == int(check_scale(function, scale, (result, 0))):
        return result[0]
    if 0 == int(check_x_3(function, x, (result, 0))):
        return result[0]
    u = _div(x - location, scale)
    result[0] = _div(saspoint5_pdf_imp_prec(u), scale)
    return result[0]
def saspoint5_cdf_plus_imp_prec(x):
    result = 0.0
    if x < 0.5:
        result = _div(evaluate_polynomial_16(P_133, x), evaluate_polynomial_16(Q_133, x))
    elif x < 1.0:
        t = x - 0.5
        result = _div(evaluate_polynomial_6(P_134, t), evaluate_polynomial_5(Q_134, t))
    elif x < 2.0:
        t2 = x - 1.0
        result = _div(evaluate_polynomial_5(P_135, t2), evaluate_polynomial_5(Q_135, t2))
    elif x < 4.0:
        t3 = x - 2.0
        result = _div(evaluate_polynomial_5(P_136, t3), evaluate_polynomial_5(Q_136, t3))
    elif x < 8.0:
        t4 = x - 4.0
        result = _div(evaluate_polynomial_5(P_137, t4), evaluate_polynomial_5(Q_137, t4))
    elif x < 16.0:
        t5 = x - 8.0
        result = _div(evaluate_polynomial_5(P_138, t5), evaluate_polynomial_5(Q_138, t5))
    elif x < 32.0:
        t6 = x - 16.0
        result = _div(evaluate_polynomial_5(P_139, t6), evaluate_polynomial_5(Q_139, t6))
    elif x < 64.0:
        t7 = x - 32.0
        result = _div(evaluate_polynomial_5(P_140, t7), evaluate_polynomial_5(Q_140, t7))
    else:
        t8 = _div(1.0, _sqrt(x))
        result = _div(evaluate_polynomial_3(P_141, t8), evaluate_polynomial_3(Q_141, t8)) * t8
    return result
def saspoint5_cdf_imp_prec(x, complement):
    if x >= 0.0:
        return saspoint5_cdf_plus_imp_prec(x) if complement else 1.0 - saspoint5_cdf_plus_imp_prec(x)
    if x <= 0.0:
        return 1.0 - saspoint5_cdf_plus_imp_prec(-x) if complement else saspoint5_cdf_plus_imp_prec(-x)
    return _nan
def saspoint5_cdf_imp(dist, x, complement):
    function = 'boost::math::cdf(saspoint5<%1%>&, %1%)'
    result = [0.0]
    location = dist.location()
    scale = dist.scale()
    if 0 == int(check_location(function, location, (result, 0))):
        return result[0]
    if 0 == int(check_scale(function, scale, (result, 0))):
        return result[0]
    if 0 == int(check_x_3(function, x, (result, 0))):
        return result[0]
    u = _div(x - location, scale)
    result[0] = saspoint5_cdf_imp_prec(u, complement)
    return result[0]
def saspoint5_quantile_upper_imp_prec(p):
    result = 0.0
    if _ilogb(p) >= -2:
        u = -_log2(_ldexp(p, 1))
        if u < 0.125:
            result = _div(u * evaluate_polynomial_11(P_142, u), evaluate_polynomial_11(Q_142, u) * (p * p))
        elif u < 0.25:
            t = u - 0.125
            result = _div(evaluate_polynomial_6(P_143, t), evaluate_polynomial_5(Q_143, t) * (p * p))
        elif u < 0.5:
            t2 = u - 0.25
            result = _div(evaluate_polynomial_6(P_144, t2), evaluate_polynomial_4(Q_144, t2) * (p * p))
        else:
            t3 = u - 0.5
            result = _div(evaluate_polynomial_8(P_145, t3), evaluate_polynomial_6(Q_145, t3) * (p * p))
    elif _ilogb(p) >= -4:
        t4 = -_log2(_ldexp(p, 2))
        result = _div(evaluate_polynomial_7(P_146, t4), evaluate_polynomial_6(Q_146, t4) * (p * p))
    elif _ilogb(p) >= -8:
        t5 = -_log2(_ldexp(p, 4))
        result = _div(evaluate_polynomial_8(P_147, t5), evaluate_polynomial_6(Q_147, t5) * (p * p))
    elif _ilogb(p) >= -16:
        t6 = -_log2(_ldexp(p, 8))
        result = _div(evaluate_polynomial_8(P_148, t6), evaluate_polynomial_6(Q_148, t6) * (p * p))
    elif _ilogb(p) >= -32:
        t7 = -_log2(_ldexp(p, 16))
        result = _div(evaluate_polynomial_7(P_149, t7), evaluate_polynomial_8(Q_149, t7) * (p * p))
    elif _ilogb(p) >= -64:
        t8 = -_log2(_ldexp(p, 32))
        result = _div(evaluate_polynomial_8(P_150, t8), evaluate_polynomial_6(Q_150, t8) * (p * p))
    else:
        result = _div(1.0, p * p * 6.283185307179586)
    return result
def saspoint5_quantile_imp_prec(p, complement):
    if p > 0.5:
        return saspoint5_quantile_upper_imp_prec(1.0 - p) if not complement else -saspoint5_quantile_upper_imp_prec(1.0 - p)
    return saspoint5_quantile_upper_imp_prec(p) if complement else -saspoint5_quantile_upper_imp_prec(p)
def saspoint5_quantile_imp(dist, p, complement):
    function = 'boost::math::quantile(saspoint5<%1%>&, %1%)'
    result = [0.0]
    scale = dist.scale()
    location = dist.location()
    if 0 == int(check_location(function, location, (result, 0))):
        return result[0]
    if 0 == int(check_scale(function, scale, (result, 0))):
        return result[0]
    if 0 == int(check_probability(function, p, (result, 0))):
        return result[0]
    result[0] = location + scale * saspoint5_quantile_imp_prec(p, complement)
    return result[0]
class saspoint5_distribution():
    def __init__(self):
        self.mu = 0.0
        self.c = 0.0
    def init(self, l_location, l_scale):
        self.mu = l_location
        self.c = l_scale
        function = 'boost::math::saspoint5_distribution<%1%>::saspoint5_distribution'
        result = [0.0]
        check_location(function, l_location, (result, 0))
        check_scale(function, l_scale, (result, 0))
        return self
    def location(self):
        return self.mu
    def scale(self):
        return self.c
def support_saspoint5(_a):
    return [-_inf, _inf]
def pdf_saspoint5(dist, x):
    return saspoint5_pdf_imp(dist, x)
def cdf_saspoint5(dist, x):
    return saspoint5_cdf_imp(dist, x, False)
def quantile_saspoint5(dist, p):
    return saspoint5_quantile_imp(dist, p, False)
def cdf_saspoint5_complement(c):
    return saspoint5_cdf_imp(c.dist, c.param, True)
def quantile_saspoint5_complement(c):
    return saspoint5_quantile_imp(c.dist, c.param, True)
def mean_saspoint5(_a):
    return _raise_domain_error('boost::math::mean(saspoint5<%1%>&)', 'The SaS point5 distribution does not have a mean: the only possible return value is %1%.', _nan)
def variance_saspoint5(_a):
    return _raise_domain_error('boost::math::variance(saspoint5<%1%>&)', 'The SaS point5 distribution does not have a variance: the only possible return value is %1%.', _nan)
def mode_saspoint5(dist):
    return dist.location()
def median_saspoint5(dist):
    return dist.location()
def skewness_saspoint5(_a):
    return _raise_domain_error('boost::math::skewness(saspoint5<%1%>&)', 'The SaS point5 distribution does not have a skewness: the only possible return value is %1%.', _nan)
def kurtosis_saspoint5(_a):
    return _raise_domain_error('boost::math::kurtosis(saspoint5<%1%>&)', 'The SaS point5 distribution does not have a kurtosis: the only possible return value is %1%.', _nan)
def kurtosis_excess_saspoint5(_a):
    return _raise_domain_error('boost::math::kurtosis_excess(saspoint5<%1%>&)', 'The SaS point5 distribution does not have a kurtosis: the only possible return value is %1%.', _nan)

# names of other modules; imported last because the modules refer to each other
from ..distributions.detail.common_error_handling import check_location, check_probability, check_scale, check_x_3
from ..tools.rational import evaluate_polynomial_11, evaluate_polynomial_13, evaluate_polynomial_16, evaluate_polynomial_3, evaluate_polynomial_4, evaluate_polynomial_5, evaluate_polynomial_6, evaluate_polynomial_7, evaluate_polynomial_8
