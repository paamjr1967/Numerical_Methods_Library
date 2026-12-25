"""holtsmark

Copyright Takuma Yoshimura 2024.
Copyright Matt Borland 2024.

Translated from boost/math/distributions/holtsmark.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isnormal

P = [0.28735275145216443, 0.0011857739816063602, -0.021652659922682015, 0.0020646209337122313, 0.002433821280137101, -0.00021593071144460356, -0.00010419783674080969, 1.746790782470266e-05]
Q = [1.0, 0.00412654472808215, 0.29389186303335474, 0.008708672221551417, 0.031502751542184265, 0.002111418323126722, 0.0012354552135556943, 0.00015818111386534865]
P_2 = [0.20203815960784013, -0.012036854126012311, -0.0031923549741406, 0.008885462221402574, -0.0005372875998246023, -0.00023905914997292225, 9.195510148491094e-05, -8.452105446489864e-06]
Q_2 = [1.0, 0.6116347012340795, 0.4399221628281154, 0.1736090687911541, 0.061583180847340394, 0.01643649495503148, 0.002943996155621374, 0.0004996627970335148]
P_3 = [0.08453962312613753, -0.009155096287972059, 0.018205293328490756, -0.00024415791407602115, 0.0008408718854141777, 7.265926158820605e-05, -1.8776835921460001e-06, 1.6571696120626867e-06, -1.7397964014694885e-07, 7.243511421633966e-09]
Q_3 = [1.0, 0.8880995278968388, 0.6538969485468773, 0.29629698258538184, 0.11410758522934149, 0.03089146713312075, 0.007031393847692009, 0.0010120181427791858, 0.00011220011327039868]
P_4 = [0.01367294179180394, 0.011974911768340842, 0.006267809215924142, 0.001848461374408576, 0.0003393078297972625, 2.736069604633621e-05, -1.144198384717135e-07, 1.6455233687561057e-08, -7.955017978737394e-10, 2.5542288533876025e-11, -4.1219648720192876e-13]
Q_4 = [1.0, 1.613340038641495, 1.283488689129759, 0.6365945452913212, 0.21147893743627724, 0.047155089720031136, 0.006646796771970593, 0.0004937068328586157, 9.269194650592044e-06]
P_5 = [0.0019064977468556828, 0.0007437084093898062, 9.537773477661289e-05, 3.79800193823253e-06, 2.8483665608857276e-08, -1.2271541124172119e-10, 8.567899064192208e-13, -4.177848588917149e-15]
Q_5 = [1.0, 0.7293838492357888, 0.216287201867831, 0.03287890408727057, 0.002646607898016648, 0.0001036627240488749, 1.476581256325664e-06]
P_6 = [0.0003072315829882076, 5.1610884848582354e-05, 3.0577601422086228e-06, 7.647874443250882e-08, 7.404263550290908e-10, 1.5745112210211508e-12, -2.145056757505728e-15, 5.112046010130387e-18, -9.008260230952239e-21]
Q_6 = [1.0, 0.32896678983548644, 0.04469816342586016, 0.0032252129738047424, 0.00013198520343389, 3.0150712108794215e-06, 3.477772385238418e-08, 1.507805037779792e-10]
P_7 = [5.2574131240793374e-05, 2.3442580234245406e-06, 3.300427479654977e-08, 1.5856482009568325e-10, 1.540707583847352e-13, -8.892324352504372e-17, 8.140999480000805e-20, -4.6182816439917836e-23]
Q_7 = [1.0, 0.12354497428312716, 0.0060121046518457665, 0.00014539092666538306, 1.8059470969511787e-06, 1.0608898554298215e-08, 2.202878817246131e-11]
P_8 = [0.2992067103010745, -0.862469397757826, 0.17466199542362906, 0.8759091649474134]
Q_8 = [1.0, -6.074058481110023, 13.406840197270357]
P_9 = [0.5, -0.13475258067478663, 0.01863184182521634, 0.010449979813251239, -0.0016083191001459293, 0.00013882366236443833]
Q_9 = [1.0, 0.3052003415547538, 0.21266399943042136, 0.07238360009848725, 0.01679410724127963, 0.004712136443187906, 0.0005868251309597775]
P_10 = [0.3605957735187284, 0.5752386268432188, -0.33124531994302125, 0.14813296631021636, -0.02328751226177134, 0.0020803830314883556, 6.015113105813029e-06]
Q_10 = [1.0, 2.3226436045673986, 0.6397154438647499, 0.5039404581639589, 0.08847808930314137, 0.030149777403120862, 0.003458860056121082]
P_11 = [0.24365797560072955, -0.060228626362653234, 0.04683612313927433, -0.0011349717988583888, 0.001201415956891362, 0.0003024023046893334, -1.2265217386564682e-06, 2.2952183268344006e-06]
Q_11 = [1.0, 0.5820024273597483, 0.39652968655882515, 0.14969029452611737, 0.05150499539377649, 0.013021821653045064, 0.0025364033791903744, 0.0003795750423177207, 2.9403499718598213e-05]
P_12 = [0.10503982965482916, 0.0166621813028423, 0.029382004910427514, 0.0033685026030318937, 0.0022792581939832697, 0.000166394162680544, 4.514004156427031e-05, 2.1216473471405945e-07, 1.6930688176024277e-08]
Q_12 = [1.0, 0.9634612390512961, 0.6541833449738012, 0.2920077625942479, 0.10091875113202241, 0.02558991359106707, 0.004857404169192836, 0.0006114351904895896, 4.1095324885997376e-05]
P_13 = [0.030575456211409516, 0.032546261799000276, 0.017820552429720474, 0.005615653690888164, 0.0010569529734006735, 9.935885798045112e-05, 2.943021072053793e-06, 1.0901607687692801e-08]
Q_13 = [1.0, 1.5116439562251516, 1.0939191123321352, 0.4779503460627448, 0.13408268495685277, 0.02375725798956396, 0.002418062183883373, 0.00011037814045664628, 1.3155937383282213e-06]
P_14 = [0.009474084702482358, 0.00470888722333356, 0.0008663978316929132, 7.117210566564248e-05, 2.5632058235514925e-06, 3.377491860355521e-08, 8.321828448379522e-11, -8.805413604844285e-14]
Q_14 = [1.0, 0.6982611173463471, 0.19782395973869524, 0.02893117350968484, 0.0023008705537999746, 9.605925227003775e-05, 1.8447441518742806e-06, 1.1433999808452315e-08]
P_15 = [0.0031961099174732674, 0.0005118800742513411, 2.807040929776629e-05, 6.313101554663462e-07, 5.2961844679545714e-09, 9.202923378475627e-12, -9.167617194483603e-15, 1.2043339612160648e-17]
Q_15 = [1.0, 0.25628394466705656, 0.025681181830446268, 0.0012667806226125356, 3.170013448275411e-05, 3.6873720122481103e-07, 1.476253526053128e-09]
P_16 = [0.001111720370563414, 7.845456431886951e-05, 1.9486294024222324e-06, 2.027049587372595e-08, 7.997723789553351e-11, 6.625442309499713e-14, -3.182341187273255e-17, 2.034244570393088e-20]
Q_16 = [1.0, 0.11786119875923325, 0.005459622635836632, 0.00012527465187637827, 1.46857544539612e-06, 8.06441204620772e-09, 1.5368277946028645e-11]
P_17 = [0.19947114020071635, -0.6909337993471844, 0.43038524588433685, 0.3527901311160137]
Q_17 = [1.0, -5.059597516289526, 8.044081137193418]
P_18 = [0.7597897697598149, 1.2751500864298537, 0.43861924709727557, -0.1255215378630318, -0.025855559912722387, 0.012024993243730393, -0.0013675310418813688, 6.574912778600926e-05]
Q_18 = [1.0, 2.486965019120623, 2.062393701288717, 0.5675779047950539, -0.028902282808703474, -0.021720794328608524, 0.000314098307020815, 0.0003514483814066769, 5.7199551460656876e-05]
P_19 = [0.38452138798475904, 0.41576372780966764, -0.017361024012404642, -0.03899157641287881, 0.01072529112484519, 0.0007626137270897954, -0.0003113824035810736, 3.930930628431774e-05]
Q_19 = [1.0, 0.6761938974424848, 0.03709534996022578, -0.02842117957454776, 0.002661461010145512, 0.0018543672797393742, 0.00020031868764982543]
P_20 = [0.44694330149777334, -0.01072676144174244, -0.07210970210646318, 0.02939487454413342, -0.0007332593050104859, -0.0013866072557908362, 0.0002954104328087395, -2.8868801739129247e-05]
Q_20 = [1.0, -0.027280942901707364, -0.0785526213469763, 0.024136090047828348, 0.0034459779712517962, -0.0008650464286897804, -0.00010414738203731552]
P_21 = [0.4253444699806773, 0.034205547000829, 0.09336072176443705, 0.04570570925877943, 0.011614997670833602, 0.006404797979620358, 0.001585261538282714, 0.00038403290899331326, 6.989608390339912e-05, 9.666905874778254e-06]
Q_21 = [1.0, 0.16004461000449777, 0.24167549096206545, 0.1137526423822906, 0.04050587590314348, 0.015943281622529566, 0.004792866789469921, 0.0011604815107015482, 0.0002017555209128872, 2.8288456102690905e-05]
P_22 = [0.36852043559972686, 0.8266827250613272, 0.6852358268895439, 0.32864040839966174, 0.09048012428974075, 0.015747008850295813, 0.0016154102317688054, 9.789192039159543e-05, 9.713713092612135e-08]
Q_22 = [1.0, 2.291327553037537, 1.9553011822623296, 0.9550296858835453, 0.26825403658858565, 0.046139841964023126, 0.004661317105815684, 0.000294491397241311]
P_23 = [0.34843271816895144, 0.29968070341919395, 0.10953189699185244, 0.022876613321597555, 0.003098369699417108, 0.0002893461866748535, 1.963445830802437e-05, 9.484156012716526e-07, 3.0882109123235674e-08, 5.580034656563399e-10]
Q_23 = [1.0, 0.873938978582311, 0.3217718882102509, 0.06704324018448218, 0.009053696482188317, 0.0008500983908287268, 5.735688048405715e-05, 2.7837412015559086e-06, 9.034276461352634e-08, 1.6355645712094485e-09]
P_24 = [0.34141981313878694, 0.13021941201972229, 0.023604767134210964, 0.0026791305172121096, 0.00021089626033730114, 1.1980459576161177e-05, 4.914707564602875e-07, 1.382998449477076e-08, 2.2576628355681683e-10, -8.465106083868066e-18]
Q_24 = [1.0, 0.38146195083135187, 0.06913904388665207, 0.007847985968294491, 0.0006177351174005369, 3.5093732817743924e-05, 1.4395865432145252e-06, 4.0510974992271625e-08, 6.613062479241094e-10]
P_25 = [0.341392032051576, 0.15337225618338843, 0.033382224003871835, 0.004663287869297352, 0.0004679812078643677, 3.481194630632807e-05, 2.177558502820527e-06, 7.404243426702892e-08, 4.61294046336533e-09]
Q_25 = [1.0, 0.4492555246692516, 0.09778266889662625, 0.013659627167576434, 0.0013708029610535542, 0.00010197058830320134, 6.378469035805394e-06, 2.168838971259623e-07, 1.3512150360896736e-08]
_c = None
def c():
    global _c
    if _c is None:
        _c = _ldexp(cbrt_2(3.141592653589793), 1)
    return _c
def holtsmark_pdf_plus_imp_prec(x):
    result = 0.0
    if x < 1.0:
        result = _div(evaluate_polynomial_6(P, x), evaluate_polynomial_6(Q, x))
    elif x < 2.0:
        t = x - 1.0
        result = _div(evaluate_polynomial_6(P_2, t), evaluate_polynomial_6(Q_2, t))
    elif x < 4.0:
        t2 = x - 2.0
        result = _div(evaluate_polynomial_7(P_3, t2), evaluate_polynomial_8(Q_3, t2))
    elif x < 8.0:
        t3 = x - 4.0
        result = _div(evaluate_polynomial_9(P_4, t3), evaluate_polynomial_8(Q_4, t3))
    elif x < 16.0:
        t4 = x - 8.0
        result = _div(evaluate_polynomial_6(P_5, t4), evaluate_polynomial_5(Q_5, t4))
    elif x < 32.0:
        t5 = x - 16.0
        result = _div(evaluate_polynomial_8(P_6, t5), evaluate_polynomial_6(Q_6, t5))
    elif x < 64.0:
        t6 = x - 32.0
        result = _div(evaluate_polynomial_6(P_7, t6), evaluate_polynomial_5(Q_7, t6))
    else:
        t7 = _div(1.0, _sqrt(x * x * x))
        result = _div(_div(evaluate_polynomial_17(P_8, t7), evaluate_polynomial_18(Q_8, t7)) * t7, x)
    return result
def holtsmark_pdf_imp_prec(x):
    return holtsmark_pdf_plus_imp_prec(abs(x))
def holtsmark_pdf_imp(dist, x):
    function = 'boost::math::pdf(holtsmark<%1%>&, %1%)'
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
    result[0] = _div(holtsmark_pdf_imp_prec(u), scale)
    return result[0]
def holtsmark_cdf_plus_imp_prec(x):
    result = 0.0
    if x < 0.5:
        result = _div(evaluate_polynomial_4(P_9, x), evaluate_polynomial_5(Q_9, x))
    elif x < 1.0:
        t = x - 0.5
        result = _div(evaluate_polynomial_5(P_10, t), evaluate_polynomial_5(Q_10, t))
    elif x < 2.0:
        t2 = x - 1.0
        result = _div(evaluate_polynomial_6(P_11, t2), evaluate_polynomial_8(Q_11, t2))
    elif x < 4.0:
        t3 = x - 2.0
        result = _div(evaluate_polynomial_8(P_12, t3), evaluate_polynomial_8(Q_12, t3))
    elif x < 8.0:
        t4 = x - 4.0
        result = _div(evaluate_polynomial_6(P_13, t4), evaluate_polynomial_8(Q_13, t4))
    elif x < 16.0:
        t5 = x - 8.0
        result = _div(evaluate_polynomial_6(P_14, t5), evaluate_polynomial_6(Q_14, t5))
    elif x < 32.0:
        t6 = x - 16.0
        result = _div(evaluate_polynomial_6(P_15, t6), evaluate_polynomial_5(Q_15, t6))
    elif x < 64.0:
        t7 = x - 32.0
        result = _div(evaluate_polynomial_6(P_16, t7), evaluate_polynomial_5(Q_16, t7))
    else:
        x_cube = x * x * x
        t8 = _div(1.0, _sqrt(x_cube)) if _isnormal(x_cube) else _div(1.0, _pow(_sqrt(x), 3))
        result = _div(evaluate_polynomial_17(P_17, t8), evaluate_polynomial_18(Q_17, t8)) * t8
    return result
def holtsmark_cdf_imp_prec(x, complement):
    if x >= 0.0:
        return holtsmark_cdf_plus_imp_prec(x) if complement else 1.0 - holtsmark_cdf_plus_imp_prec(x)
    if x <= 0.0:
        return 1.0 - holtsmark_cdf_plus_imp_prec(-x) if complement else holtsmark_cdf_plus_imp_prec(-x)
    return _nan
def holtsmark_cdf_imp(dist, x, complement):
    function = 'boost::math::cdf(holtsmark<%1%>&, %1%)'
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
    result[0] = holtsmark_cdf_imp_prec(u, complement)
    return result[0]
def holtsmark_quantile_upper_imp_prec(p):
    result = 0.0
    if _ilogb(p) >= -2:
        t = -_log2(_ldexp(p, 1))
        result = _div(t * evaluate_polynomial_6(P_18, t), evaluate_polynomial_8(Q_18, t) * cbrt_2(p * p))
    elif _ilogb(p) >= -3:
        t2 = -_log2(_ldexp(p, 2))
        result = _div(evaluate_polynomial_6(P_19, t2), evaluate_polynomial_5(Q_19, t2) * cbrt_2(p * p))
    elif _ilogb(p) >= -4:
        t3 = -_log2(_ldexp(p, 3))
        result = _div(evaluate_polynomial_6(P_20, t3), evaluate_polynomial_5(Q_20, t3) * cbrt_2(p * p))
    elif _ilogb(p) >= -6:
        t4 = -_log2(_ldexp(p, 4))
        result = _div(evaluate_polynomial_7(P_21, t4), evaluate_polynomial_7(Q_21, t4) * cbrt_2(p * p))
    elif _ilogb(p) >= -8:
        t5 = -_log2(_ldexp(p, 6))
        result = _div(evaluate_polynomial_8(P_22, t5), evaluate_polynomial_6(Q_22, t5) * cbrt_2(p * p))
    elif _ilogb(p) >= -16:
        t6 = -_log2(_ldexp(p, 8))
        result = _div(evaluate_polynomial_7(P_23, t6), evaluate_polynomial_7(Q_23, t6) * cbrt_2(p * p))
    elif _ilogb(p) >= -32:
        t7 = -_log2(_ldexp(p, 16))
        result = _div(evaluate_polynomial_7(P_24, t7), evaluate_polynomial_8(Q_24, t7) * cbrt_2(p * p))
    elif _ilogb(p) >= -64:
        t8 = -_log2(_ldexp(p, 32))
        result = _div(evaluate_polynomial_8(P_25, t8), evaluate_polynomial_8(Q_25, t8) * cbrt_2(p * p))
    else:
        p_square = p * p
        if _isnormal(p_square):
            result = _div(1.0, cbrt_2(p_square) * c())
        elif p > 0.0:
            result = _div(1.0, cbrt_2(p) * cbrt_2(p) * c())
        else:
            result = _inf
    return result
def holtsmark_quantile_imp_prec(p, complement):
    if p > 0.5:
        return holtsmark_quantile_upper_imp_prec(1.0 - p) if not complement else -holtsmark_quantile_upper_imp_prec(1.0 - p)
    return holtsmark_quantile_upper_imp_prec(p) if complement else -holtsmark_quantile_upper_imp_prec(p)
def holtsmark_quantile_imp(dist, p, complement):
    function = 'boost::math::quantile(holtsmark<%1%>&, %1%)'
    result = [0.0]
    scale = dist.scale()
    location = dist.location()
    if 0 == int(check_location(function, location, (result, 0))):
        return result[0]
    if 0 == int(check_scale(function, scale, (result, 0))):
        return result[0]
    if 0 == int(check_probability(function, p, (result, 0))):
        return result[0]
    result[0] = location + scale * holtsmark_quantile_imp_prec(p, complement)
    return result[0]
class holtsmark_distribution():
    def __init__(self):
        self.mu = 0.0
        self.c = 0.0
    def init(self, l_location, l_scale):
        self.mu = l_location
        self.c = l_scale
        function = 'boost::math::holtsmark_distribution<%1%>::holtsmark_distribution'
        result = [0.0]
        check_location(function, l_location, (result, 0))
        check_scale(function, l_scale, (result, 0))
        return self
    def location(self):
        return self.mu
    def scale(self):
        return self.c
def support_holtsmark(_a):
    return [-_inf, _inf]
def pdf_holtsmark(dist, x):
    return holtsmark_pdf_imp(dist, x)
def cdf_holtsmark(dist, x):
    return holtsmark_cdf_imp(dist, x, False)
def quantile_holtsmark(dist, p):
    return holtsmark_quantile_imp(dist, p, False)
def cdf_holtsmark_complement(c):
    return holtsmark_cdf_imp(c.dist, c.param, True)
def quantile_holtsmark_complement(c):
    return holtsmark_quantile_imp(c.dist, c.param, True)
def mean_holtsmark(dist):
    return dist.location()
def variance_holtsmark(_a):
    return _inf
def mode_holtsmark(dist):
    return dist.location()
def median_holtsmark(dist):
    return dist.location()
def skewness_holtsmark(_a):
    return _raise_domain_error('boost::math::skewness(holtsmark<%1%>&)', 'The Holtsmark distribution does not have a skewness: the only possible return value is %1%.', _nan)
def kurtosis_holtsmark(_a):
    return _raise_domain_error('boost::math::kurtosis(holtsmark<%1%>&)', 'The Holtsmark distribution does not have a kurtosis: the only possible return value is %1%.', _nan)
def kurtosis_excess_holtsmark(_a):
    return _raise_domain_error('boost::math::kurtosis_excess(holtsmark<%1%>&)', 'The Holtsmark distribution does not have a kurtosis: the only possible return value is %1%.', _nan)

# names of other modules; imported last because the modules refer to each other
from ..distributions.detail.common_error_handling import check_location, check_probability, check_scale, check_x_3
from ..special_functions.cbrt import cbrt_2
from ..tools.rational import evaluate_polynomial_17, evaluate_polynomial_18, evaluate_polynomial_4, evaluate_polynomial_5, evaluate_polynomial_6, evaluate_polynomial_7, evaluate_polynomial_8, evaluate_polynomial_9
