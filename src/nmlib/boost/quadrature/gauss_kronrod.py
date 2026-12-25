"""gauss_kronrod

Copyright John Maddock 2017.
Copyright Nick Thompson 2017.

Translated from boost/math/quadrature/gauss_kronrod.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isfinite, _isnan

_function_45 = None
def function_45():
    global _function_45
    if _function_45 is None:
        _function_45 = 'boost::math::quadrature::gauss_kronrod<%1%>::integrate(f, %1%, %1%)'
    return _function_45
data_19 = [0.20948214108472782, 0.20443294007529889, 0.19035057806478542, 0.1690047266392679, 0.14065325971552592, 0.10479001032225019, 0.06309209262997856, 0.022935322010529224]
data_20 = [0.0, 0.20778495500789848, 0.4058451513773972, 0.5860872354676911, 0.7415311855993945, 0.8648644233597691, 0.9491079123427585, 0.9914553711208126]
data_21 = [0.1494455540029169, 0.14773910490133849, 0.14277593857706009, 0.13470921731147334, 0.12349197626206584, 0.10938715880229764, 0.0931254545836976, 0.07503967481091996, 0.054755896574351995, 0.032558162307964725, 0.011694638867371874]
data_22 = [0.0, 0.14887433898163122, 0.2943928627014602, 0.4333953941292472, 0.5627571346686047, 0.6794095682990244, 0.7808177265864169, 0.8650633666889845, 0.9301574913557082, 0.9739065285171717, 0.9956571630258081]
data_23 = [0.10133000701479154, 0.10076984552387559, 0.09917359872179196, 0.09664272698362368, 0.09312659817082532, 0.08856444305621176, 0.08308050282313302, 0.07684968075772038, 0.06985412131872826, 0.06200956780067064, 0.05348152469092809, 0.04458975132476488, 0.03534636079137585, 0.02546084732671532, 0.015007947329316122, 0.005377479872923349]
data_24 = [0.0, 0.1011420669187175, 0.20119409399743451, 0.29918000715316884, 0.3941513470775634, 0.4850818636402397, 0.5709721726085388, 0.650996741297417, 0.7244177313601701, 0.790418501442466, 0.8482065834104272, 0.8972645323440819, 0.937273392400706, 0.9677390756791391, 0.9879925180204854, 0.9980022986933971]
data_25 = [0.07660071191799965, 0.07637786767208074, 0.07570449768455667, 0.07458287540049918, 0.07303069033278667, 0.07105442355344407, 0.06864867292852161, 0.06583459713361842, 0.06265323755478117, 0.05911140088063957, 0.05519510534828599, 0.05094457392372869, 0.04643482186749767, 0.041668873327973685, 0.036600169758200796, 0.0312873067770328, 0.02588213360495116, 0.020388373461266523, 0.014626169256971253, 0.008600269855642943, 0.0030735837185205317]
data_26 = [0.0, 0.07652652113349734, 0.15260546524092267, 0.22778585114164507, 0.301627868114913, 0.37370608871541955, 0.4435931752387251, 0.5108670019508271, 0.5751404468197103, 0.636053680726515, 0.6932376563347514, 0.7463319064601508, 0.7950414288375512, 0.8391169718222188, 0.878276811252282, 0.912234428251326, 0.9408226338317548, 0.9639719272779138, 0.9815078774502503, 0.9931285991850949, 0.9988590315882777]
data_27 = [0.061580818067832936, 0.061471189871425316, 0.061128509717053046, 0.06053945537604586, 0.05972034032417406, 0.058689680022394206, 0.057437116361567835, 0.055950811220412316, 0.05425112988854549, 0.05236288580640747, 0.05027767908071567, 0.04798253713883671, 0.04550291304992179, 0.04287284502017005, 0.04008382550403238, 0.03711627148341554, 0.034002130274329335, 0.030792300167387487, 0.02747531758785174, 0.024009945606953215, 0.020435371145882834, 0.0168478177091283, 0.013236229195571676, 0.009473973386174152, 0.005561932135356714, 0.001987383892330316]
data_28 = [0.0, 0.06154448300568508, 0.1228646926107104, 0.1837189394210489, 0.24386688372098844, 0.30308953893110785, 0.36117230580938786, 0.4178853821930377, 0.473002731445715, 0.5263252843347191, 0.577662930241223, 0.6268100990103174, 0.6735663684734684, 0.7177664068130843, 0.7592592630373576, 0.7978737979985001, 0.833442628760834, 0.8658470652932756, 0.8949919978782753, 0.9207471152817016, 0.9429745712289743, 0.9616149864258425, 0.9766639214595175, 0.9880357945340772, 0.9955569697904981, 0.9992621049926098]
data_29 = [0.05149472942945157, 0.05142612853745902, 0.051221547849258774, 0.05088179589874961, 0.05040592140278235, 0.04979568342707421, 0.04905543455502978, 0.04818586175708713, 0.04718554656929915, 0.04605923827100699, 0.04481480013316266, 0.04345253970135607, 0.041969810215164244, 0.040374538951535956, 0.038678945624727595, 0.03688236465182123, 0.034979338028060025, 0.03298144705748372, 0.030907257562387762, 0.02875404876504129, 0.0265099548823331, 0.0241911620780806, 0.021828035821609193, 0.019414141193942382, 0.01692088918905327, 0.014369729507045804, 0.011823015253496341, 0.009273279659517764, 0.0066307039159312926, 0.003890461127099884, 0.0013890136986770077]
data_30 = [0.0, 0.0514718425553177, 0.10280693796673702, 0.15386991360858354, 0.20452511668230988, 0.25463692616788985, 0.30407320227362505, 0.3527047255308781, 0.4004012548303944, 0.44703376953808915, 0.49248046786177857, 0.5366241481420199, 0.5793452358263617, 0.6205261829892429, 0.6600610641266269, 0.6978504947933158, 0.7337900624532268, 0.7677774321048262, 0.799727835821839, 0.8295657623827684, 0.8572052335460612, 0.8825605357920527, 0.9055733076999078, 0.9262000474292743, 0.94437444474856, 0.9600218649683075, 0.9731163225011262, 0.9836681232797472, 0.9916309968704046, 0.9968934840746495, 0.9994844100504906]
def gauss_kronrod_detail_abscissa():
    return data_20
def gauss_kronrod_detail_weights():
    return data_19
def gauss_kronrod_detail_abscissa_2():
    return data_22
def gauss_kronrod_detail_weights_2():
    return data_21
def gauss_kronrod_detail_abscissa_3():
    return data_24
def gauss_kronrod_detail_weights_3():
    return data_23
def gauss_kronrod_detail_abscissa_4():
    return data_26
def gauss_kronrod_detail_weights_4():
    return data_25
def gauss_kronrod_detail_abscissa_5():
    return data_28
def gauss_kronrod_detail_weights_5():
    return data_27
def gauss_kronrod_detail_abscissa_6():
    return data_30
def gauss_kronrod_detail_weights_6():
    return data_29
def gauss_kronrod_integrate_non_adaptive_m1_1(f, error, pL1):
    gauss_start = 2
    kronrod_start = 1
    gauss_order = 7
    kronrod_result = 0.0
    gauss_result = 0.0
    fp = 0.0
    fm = 0.0
    if (gauss_order & 1) != 0:
        fp = f(0.0)
        kronrod_result = fp * gauss_kronrod_detail_weights()[0]
        gauss_result += fp * gauss_detail_weights()[0]
    else:
        fp = f(0.0)
        kronrod_result = fp * gauss_kronrod_detail_weights()[0]
        gauss_start = 1
        kronrod_start = 2
    L1 = abs(kronrod_result)
    i = gauss_start
    while i < len(gauss_kronrod_detail_abscissa()):
        fp = f(gauss_kronrod_detail_abscissa()[i])
        fm = f(-gauss_kronrod_detail_abscissa()[i])
        kronrod_result += (fp + fm) * gauss_kronrod_detail_weights()[i]
        L1 += (abs(fp) + abs(fm)) * gauss_kronrod_detail_weights()[i]
        gauss_result += (fp + fm) * gauss_detail_weights()[i//2]
        i = i + 2
    i2 = kronrod_start
    while i2 < len(gauss_kronrod_detail_abscissa()):
        fp = f(gauss_kronrod_detail_abscissa()[i2])
        fm = f(-gauss_kronrod_detail_abscissa()[i2])
        kronrod_result += (fp + fm) * gauss_kronrod_detail_weights()[i2]
        L1 += (abs(fp) + abs(fm)) * gauss_kronrod_detail_weights()[i2]
        i2 = i2 + 2
    if pL1 is not None:
        pL1[0][pL1[1]] = L1
    if error is not None:
        error[0][error[1]] = max(abs(kronrod_result - gauss_result), abs(kronrod_result * 2.220446049250313e-16 * 2.0))
    return kronrod_result
def gauss_kronrod_integrate_non_adaptive_m1_1_2(f, error, pL1):
    gauss_start = 2
    kronrod_start = 1
    gauss_order = 10
    kronrod_result = 0.0
    gauss_result = 0.0
    fp = 0.0
    fm = 0.0
    if (gauss_order & 1) != 0:
        fp = f(0.0)
        kronrod_result = fp * gauss_kronrod_detail_weights_2()[0]
        gauss_result += fp * gauss_detail_weights_2()[0]
    else:
        fp = f(0.0)
        kronrod_result = fp * gauss_kronrod_detail_weights_2()[0]
        gauss_start = 1
        kronrod_start = 2
    L1 = abs(kronrod_result)
    i = gauss_start
    while i < len(gauss_kronrod_detail_abscissa_2()):
        fp = f(gauss_kronrod_detail_abscissa_2()[i])
        fm = f(-gauss_kronrod_detail_abscissa_2()[i])
        kronrod_result += (fp + fm) * gauss_kronrod_detail_weights_2()[i]
        L1 += (abs(fp) + abs(fm)) * gauss_kronrod_detail_weights_2()[i]
        gauss_result += (fp + fm) * gauss_detail_weights_2()[i//2]
        i = i + 2
    i2 = kronrod_start
    while i2 < len(gauss_kronrod_detail_abscissa_2()):
        fp = f(gauss_kronrod_detail_abscissa_2()[i2])
        fm = f(-gauss_kronrod_detail_abscissa_2()[i2])
        kronrod_result += (fp + fm) * gauss_kronrod_detail_weights_2()[i2]
        L1 += (abs(fp) + abs(fm)) * gauss_kronrod_detail_weights_2()[i2]
        i2 = i2 + 2
    if pL1 is not None:
        pL1[0][pL1[1]] = L1
    if error is not None:
        error[0][error[1]] = max(abs(kronrod_result - gauss_result), abs(kronrod_result * 2.220446049250313e-16 * 2.0))
    return kronrod_result
def gauss_kronrod_integrate_non_adaptive_m1_1_3(f, error, pL1):
    gauss_start = 2
    kronrod_start = 1
    gauss_order = 15
    kronrod_result = 0.0
    gauss_result = 0.0
    fp = 0.0
    fm = 0.0
    if (gauss_order & 1) != 0:
        fp = f(0.0)
        kronrod_result = fp * gauss_kronrod_detail_weights_3()[0]
        gauss_result += fp * gauss_detail_weights_3()[0]
    else:
        fp = f(0.0)
        kronrod_result = fp * gauss_kronrod_detail_weights_3()[0]
        gauss_start = 1
        kronrod_start = 2
    L1 = abs(kronrod_result)
    i = gauss_start
    while i < len(gauss_kronrod_detail_abscissa_3()):
        fp = f(gauss_kronrod_detail_abscissa_3()[i])
        fm = f(-gauss_kronrod_detail_abscissa_3()[i])
        kronrod_result += (fp + fm) * gauss_kronrod_detail_weights_3()[i]
        L1 += (abs(fp) + abs(fm)) * gauss_kronrod_detail_weights_3()[i]
        gauss_result += (fp + fm) * gauss_detail_weights_3()[i//2]
        i = i + 2
    i2 = kronrod_start
    while i2 < len(gauss_kronrod_detail_abscissa_3()):
        fp = f(gauss_kronrod_detail_abscissa_3()[i2])
        fm = f(-gauss_kronrod_detail_abscissa_3()[i2])
        kronrod_result += (fp + fm) * gauss_kronrod_detail_weights_3()[i2]
        L1 += (abs(fp) + abs(fm)) * gauss_kronrod_detail_weights_3()[i2]
        i2 = i2 + 2
    if pL1 is not None:
        pL1[0][pL1[1]] = L1
    if error is not None:
        error[0][error[1]] = max(abs(kronrod_result - gauss_result), abs(kronrod_result * 2.220446049250313e-16 * 2.0))
    return kronrod_result
def gauss_kronrod_integrate_non_adaptive_m1_1_4(f, error, pL1):
    gauss_start = 2
    kronrod_start = 1
    gauss_order = 20
    kronrod_result = 0.0
    gauss_result = 0.0
    fp = 0.0
    fm = 0.0
    if (gauss_order & 1) != 0:
        fp = f(0.0)
        kronrod_result = fp * gauss_kronrod_detail_weights_4()[0]
        gauss_result += fp * gauss_detail_weights_4()[0]
    else:
        fp = f(0.0)
        kronrod_result = fp * gauss_kronrod_detail_weights_4()[0]
        gauss_start = 1
        kronrod_start = 2
    L1 = abs(kronrod_result)
    i = gauss_start
    while i < len(gauss_kronrod_detail_abscissa_4()):
        fp = f(gauss_kronrod_detail_abscissa_4()[i])
        fm = f(-gauss_kronrod_detail_abscissa_4()[i])
        kronrod_result += (fp + fm) * gauss_kronrod_detail_weights_4()[i]
        L1 += (abs(fp) + abs(fm)) * gauss_kronrod_detail_weights_4()[i]
        gauss_result += (fp + fm) * gauss_detail_weights_4()[i//2]
        i = i + 2
    i2 = kronrod_start
    while i2 < len(gauss_kronrod_detail_abscissa_4()):
        fp = f(gauss_kronrod_detail_abscissa_4()[i2])
        fm = f(-gauss_kronrod_detail_abscissa_4()[i2])
        kronrod_result += (fp + fm) * gauss_kronrod_detail_weights_4()[i2]
        L1 += (abs(fp) + abs(fm)) * gauss_kronrod_detail_weights_4()[i2]
        i2 = i2 + 2
    if pL1 is not None:
        pL1[0][pL1[1]] = L1
    if error is not None:
        error[0][error[1]] = max(abs(kronrod_result - gauss_result), abs(kronrod_result * 2.220446049250313e-16 * 2.0))
    return kronrod_result
def gauss_kronrod_integrate_non_adaptive_m1_1_5(f, error, pL1):
    gauss_start = 2
    kronrod_start = 1
    gauss_order = 25
    kronrod_result = 0.0
    gauss_result = 0.0
    fp = 0.0
    fm = 0.0
    if (gauss_order & 1) != 0:
        fp = f(0.0)
        kronrod_result = fp * gauss_kronrod_detail_weights_5()[0]
        gauss_result += fp * gauss_detail_weights_5()[0]
    else:
        fp = f(0.0)
        kronrod_result = fp * gauss_kronrod_detail_weights_5()[0]
        gauss_start = 1
        kronrod_start = 2
    L1 = abs(kronrod_result)
    i = gauss_start
    while i < len(gauss_kronrod_detail_abscissa_5()):
        fp = f(gauss_kronrod_detail_abscissa_5()[i])
        fm = f(-gauss_kronrod_detail_abscissa_5()[i])
        kronrod_result += (fp + fm) * gauss_kronrod_detail_weights_5()[i]
        L1 += (abs(fp) + abs(fm)) * gauss_kronrod_detail_weights_5()[i]
        gauss_result += (fp + fm) * gauss_detail_weights_5()[i//2]
        i = i + 2
    i2 = kronrod_start
    while i2 < len(gauss_kronrod_detail_abscissa_5()):
        fp = f(gauss_kronrod_detail_abscissa_5()[i2])
        fm = f(-gauss_kronrod_detail_abscissa_5()[i2])
        kronrod_result += (fp + fm) * gauss_kronrod_detail_weights_5()[i2]
        L1 += (abs(fp) + abs(fm)) * gauss_kronrod_detail_weights_5()[i2]
        i2 = i2 + 2
    if pL1 is not None:
        pL1[0][pL1[1]] = L1
    if error is not None:
        error[0][error[1]] = max(abs(kronrod_result - gauss_result), abs(kronrod_result * 2.220446049250313e-16 * 2.0))
    return kronrod_result
def gauss_kronrod_integrate_non_adaptive_m1_1_6(f, error, pL1):
    gauss_start = 2
    kronrod_start = 1
    gauss_order = 30
    kronrod_result = 0.0
    gauss_result = 0.0
    fp = 0.0
    fm = 0.0
    if (gauss_order & 1) != 0:
        fp = f(0.0)
        kronrod_result = fp * gauss_kronrod_detail_weights_6()[0]
        gauss_result += fp * gauss_detail_weights_6()[0]
    else:
        fp = f(0.0)
        kronrod_result = fp * gauss_kronrod_detail_weights_6()[0]
        gauss_start = 1
        kronrod_start = 2
    L1 = abs(kronrod_result)
    i = gauss_start
    while i < len(gauss_kronrod_detail_abscissa_6()):
        fp = f(gauss_kronrod_detail_abscissa_6()[i])
        fm = f(-gauss_kronrod_detail_abscissa_6()[i])
        kronrod_result += (fp + fm) * gauss_kronrod_detail_weights_6()[i]
        L1 += (abs(fp) + abs(fm)) * gauss_kronrod_detail_weights_6()[i]
        gauss_result += (fp + fm) * gauss_detail_weights_6()[i//2]
        i = i + 2
    i2 = kronrod_start
    while i2 < len(gauss_kronrod_detail_abscissa_6()):
        fp = f(gauss_kronrod_detail_abscissa_6()[i2])
        fm = f(-gauss_kronrod_detail_abscissa_6()[i2])
        kronrod_result += (fp + fm) * gauss_kronrod_detail_weights_6()[i2]
        L1 += (abs(fp) + abs(fm)) * gauss_kronrod_detail_weights_6()[i2]
        i2 = i2 + 2
    if pL1 is not None:
        pL1[0][pL1[1]] = L1
    if error is not None:
        error[0][error[1]] = max(abs(kronrod_result - gauss_result), abs(kronrod_result * 2.220446049250313e-16 * 2.0))
    return kronrod_result
def gauss_kronrod_integrate_non_adaptive_m1_1_7(f, error, pL1):
    gauss_start = 2
    kronrod_start = 1
    gauss_order = 15
    kronrod_result = complex(0.0)
    gauss_result = complex(0.0)
    fp = complex(0.0)
    fm = complex(0.0)
    if (gauss_order & 1) != 0:
        fp = f(0.0)
        kronrod_result = fp * gauss_kronrod_detail_weights_3()[0]
        gauss_result = gauss_result + fp * gauss_detail_weights_3()[0]
    else:
        fp = f(0.0)
        kronrod_result = fp * gauss_kronrod_detail_weights_3()[0]
        gauss_start = 1
        kronrod_start = 2
    L1 = abs(kronrod_result)
    i = gauss_start
    while i < len(gauss_kronrod_detail_abscissa_3()):
        fp = f(gauss_kronrod_detail_abscissa_3()[i])
        fm = f(-gauss_kronrod_detail_abscissa_3()[i])
        kronrod_result = kronrod_result + (fp + fm) * gauss_kronrod_detail_weights_3()[i]
        L1 += (abs(fp) + abs(fm)) * gauss_kronrod_detail_weights_3()[i]
        gauss_result = gauss_result + (fp + fm) * gauss_detail_weights_3()[i//2]
        i = i + 2
    i2 = kronrod_start
    while i2 < len(gauss_kronrod_detail_abscissa_3()):
        fp = f(gauss_kronrod_detail_abscissa_3()[i2])
        fm = f(-gauss_kronrod_detail_abscissa_3()[i2])
        kronrod_result = kronrod_result + (fp + fm) * gauss_kronrod_detail_weights_3()[i2]
        L1 += (abs(fp) + abs(fm)) * gauss_kronrod_detail_weights_3()[i2]
        i2 = i2 + 2
    if pL1 is not None:
        pL1[0][pL1[1]] = L1
    if error is not None:
        error[0][error[1]] = max(abs(kronrod_result - gauss_result), abs(kronrod_result * 2.220446049250313e-16 * 2.0))
    return kronrod_result
class recursive_info():
    _shared = ('f',)
    def __init__(self):
        self.f = None
        self.tol = 0.0
def gauss_kronrod_recursive_adaptive_integrate(info, a, b, max_levels, abs_tol, error, L1):
    error_local = [0.0]
    mean = (b + a)/2.0
    scale = (b - a)/2.0
    ff = (lambda x: (info[0][info[1]].f)(scale * x + mean))
    r1 = gauss_kronrod_integrate_non_adaptive_m1_1(ff, (error_local, 0), L1)
    estimate = scale * r1
    tmp = estimate * info[0][info[1]].tol
    abs_tol1 = abs(tmp)
    if abs_tol == 0.0:
        abs_tol = abs_tol1
    if (max_levels != 0 and abs_tol1 < error_local[0]) and abs_tol < error_local[0]:
        mid = (a + b)/2.0
        L1_local = [0.0]
        estimate = gauss_kronrod_recursive_adaptive_integrate(info, a, mid, (max_levels - 1) & 0xffffffff, abs_tol/2.0, error, L1)
        estimate += gauss_kronrod_recursive_adaptive_integrate(info, mid, b, (max_levels - 1) & 0xffffffff, abs_tol/2.0, (error_local, 0), (L1_local, 0))
        if error is not None:
            error[0][error[1]] += error_local[0]
        if L1 is not None:
            L1[0][L1[1]] += L1_local[0]
        return estimate
    if L1 is not None:
        L1[0][L1[1]] *= scale
    if error is not None:
        error[0][error[1]] = error_local[0]
    return estimate
def gauss_kronrod_recursive_adaptive_integrate_2(info, a, b, max_levels, abs_tol, error, L1):
    error_local = [0.0]
    mean = (b + a)/2.0
    scale = (b - a)/2.0
    ff = (lambda x: (info[0][info[1]].f)(scale * x + mean))
    r1 = gauss_kronrod_integrate_non_adaptive_m1_1_2(ff, (error_local, 0), L1)
    estimate = scale * r1
    tmp = estimate * info[0][info[1]].tol
    abs_tol1 = abs(tmp)
    if abs_tol == 0.0:
        abs_tol = abs_tol1
    if (max_levels != 0 and abs_tol1 < error_local[0]) and abs_tol < error_local[0]:
        mid = (a + b)/2.0
        L1_local = [0.0]
        estimate = gauss_kronrod_recursive_adaptive_integrate_2(info, a, mid, (max_levels - 1) & 0xffffffff, abs_tol/2.0, error, L1)
        estimate += gauss_kronrod_recursive_adaptive_integrate_2(info, mid, b, (max_levels - 1) & 0xffffffff, abs_tol/2.0, (error_local, 0), (L1_local, 0))
        if error is not None:
            error[0][error[1]] += error_local[0]
        if L1 is not None:
            L1[0][L1[1]] += L1_local[0]
        return estimate
    if L1 is not None:
        L1[0][L1[1]] *= scale
    if error is not None:
        error[0][error[1]] = error_local[0]
    return estimate
def gauss_kronrod_recursive_adaptive_integrate_3(info, a, b, max_levels, abs_tol, error, L1):
    error_local = [0.0]
    mean = (b + a)/2.0
    scale = (b - a)/2.0
    ff = (lambda x: (info[0][info[1]].f)(scale * x + mean))
    r1 = gauss_kronrod_integrate_non_adaptive_m1_1_3(ff, (error_local, 0), L1)
    estimate = scale * r1
    tmp = estimate * info[0][info[1]].tol
    abs_tol1 = abs(tmp)
    if abs_tol == 0.0:
        abs_tol = abs_tol1
    if (max_levels != 0 and abs_tol1 < error_local[0]) and abs_tol < error_local[0]:
        mid = (a + b)/2.0
        L1_local = [0.0]
        estimate = gauss_kronrod_recursive_adaptive_integrate_3(info, a, mid, (max_levels - 1) & 0xffffffff, abs_tol/2.0, error, L1)
        estimate += gauss_kronrod_recursive_adaptive_integrate_3(info, mid, b, (max_levels - 1) & 0xffffffff, abs_tol/2.0, (error_local, 0), (L1_local, 0))
        if error is not None:
            error[0][error[1]] += error_local[0]
        if L1 is not None:
            L1[0][L1[1]] += L1_local[0]
        return estimate
    if L1 is not None:
        L1[0][L1[1]] *= scale
    if error is not None:
        error[0][error[1]] = error_local[0]
    return estimate
def gauss_kronrod_recursive_adaptive_integrate_4(info, a, b, max_levels, abs_tol, error, L1):
    error_local = [0.0]
    mean = (b + a)/2.0
    scale = (b - a)/2.0
    ff = (lambda x: (info[0][info[1]].f)(scale * x + mean))
    r1 = gauss_kronrod_integrate_non_adaptive_m1_1_4(ff, (error_local, 0), L1)
    estimate = scale * r1
    tmp = estimate * info[0][info[1]].tol
    abs_tol1 = abs(tmp)
    if abs_tol == 0.0:
        abs_tol = abs_tol1
    if (max_levels != 0 and abs_tol1 < error_local[0]) and abs_tol < error_local[0]:
        mid = (a + b)/2.0
        L1_local = [0.0]
        estimate = gauss_kronrod_recursive_adaptive_integrate_4(info, a, mid, (max_levels - 1) & 0xffffffff, abs_tol/2.0, error, L1)
        estimate += gauss_kronrod_recursive_adaptive_integrate_4(info, mid, b, (max_levels - 1) & 0xffffffff, abs_tol/2.0, (error_local, 0), (L1_local, 0))
        if error is not None:
            error[0][error[1]] += error_local[0]
        if L1 is not None:
            L1[0][L1[1]] += L1_local[0]
        return estimate
    if L1 is not None:
        L1[0][L1[1]] *= scale
    if error is not None:
        error[0][error[1]] = error_local[0]
    return estimate
def gauss_kronrod_recursive_adaptive_integrate_5(info, a, b, max_levels, abs_tol, error, L1):
    error_local = [0.0]
    mean = (b + a)/2.0
    scale = (b - a)/2.0
    ff = (lambda x: (info[0][info[1]].f)(scale * x + mean))
    r1 = gauss_kronrod_integrate_non_adaptive_m1_1_5(ff, (error_local, 0), L1)
    estimate = scale * r1
    tmp = estimate * info[0][info[1]].tol
    abs_tol1 = abs(tmp)
    if abs_tol == 0.0:
        abs_tol = abs_tol1
    if (max_levels != 0 and abs_tol1 < error_local[0]) and abs_tol < error_local[0]:
        mid = (a + b)/2.0
        L1_local = [0.0]
        estimate = gauss_kronrod_recursive_adaptive_integrate_5(info, a, mid, (max_levels - 1) & 0xffffffff, abs_tol/2.0, error, L1)
        estimate += gauss_kronrod_recursive_adaptive_integrate_5(info, mid, b, (max_levels - 1) & 0xffffffff, abs_tol/2.0, (error_local, 0), (L1_local, 0))
        if error is not None:
            error[0][error[1]] += error_local[0]
        if L1 is not None:
            L1[0][L1[1]] += L1_local[0]
        return estimate
    if L1 is not None:
        L1[0][L1[1]] *= scale
    if error is not None:
        error[0][error[1]] = error_local[0]
    return estimate
def gauss_kronrod_recursive_adaptive_integrate_6(info, a, b, max_levels, abs_tol, error, L1):
    error_local = [0.0]
    mean = (b + a)/2.0
    scale = (b - a)/2.0
    ff = (lambda x: (info[0][info[1]].f)(scale * x + mean))
    r1 = gauss_kronrod_integrate_non_adaptive_m1_1_6(ff, (error_local, 0), L1)
    estimate = scale * r1
    tmp = estimate * info[0][info[1]].tol
    abs_tol1 = abs(tmp)
    if abs_tol == 0.0:
        abs_tol = abs_tol1
    if (max_levels != 0 and abs_tol1 < error_local[0]) and abs_tol < error_local[0]:
        mid = (a + b)/2.0
        L1_local = [0.0]
        estimate = gauss_kronrod_recursive_adaptive_integrate_6(info, a, mid, (max_levels - 1) & 0xffffffff, abs_tol/2.0, error, L1)
        estimate += gauss_kronrod_recursive_adaptive_integrate_6(info, mid, b, (max_levels - 1) & 0xffffffff, abs_tol/2.0, (error_local, 0), (L1_local, 0))
        if error is not None:
            error[0][error[1]] += error_local[0]
        if L1 is not None:
            L1[0][L1[1]] += L1_local[0]
        return estimate
    if L1 is not None:
        L1[0][L1[1]] *= scale
    if error is not None:
        error[0][error[1]] = error_local[0]
    return estimate
def gauss_kronrod_recursive_adaptive_integrate_7(info, a, b, max_levels, abs_tol, error, L1):
    error_local = [0.0]
    mean = (b + a)/2.0
    scale = (b - a)/2.0
    ff = (lambda x: (info[0][info[1]].f)(scale * x + mean))
    r1 = gauss_kronrod_integrate_non_adaptive_m1_1_7(ff, (error_local, 0), L1)
    estimate = scale * r1
    tmp = estimate * info[0][info[1]].tol
    abs_tol1 = abs(tmp)
    if abs_tol == 0.0:
        abs_tol = abs_tol1
    if (max_levels != 0 and abs_tol1 < error_local[0]) and abs_tol < error_local[0]:
        mid = (a + b)/2.0
        L1_local = [0.0]
        estimate = gauss_kronrod_recursive_adaptive_integrate_7(info, a, mid, (max_levels - 1) & 0xffffffff, abs_tol/2.0, error, L1)
        estimate = estimate + gauss_kronrod_recursive_adaptive_integrate_7(info, mid, b, (max_levels - 1) & 0xffffffff, abs_tol/2.0, (error_local, 0), (L1_local, 0))
        if error is not None:
            error[0][error[1]] += error_local[0]
        if L1 is not None:
            L1[0][L1[1]] += L1_local[0]
        return estimate
    if L1 is not None:
        L1[0][L1[1]] *= scale
    if error is not None:
        error[0][error[1]] = error_local[0]
    return estimate
def gauss_kronrod_integrate(f, a, b, max_depth, tol, error, pL1):
    if not _isnan(a) and not _isnan(b):
        if a <= -1.7976931348623157e+308 and b >= 1.7976931348623157e+308:
            def f1(t):
                t_sq = t * t
                inv = _div(1.0, 1.0 - t_sq)
                w = (1.0 + t_sq) * inv * inv
                arg = t * inv
                res = f(arg) * w
                return res
            u = f1
            info = _agg(recursive_info(), ('f', 'tol'), (u, tol,))
            res = gauss_kronrod_recursive_adaptive_integrate(([info], 0), -1.0, 1.0, max_depth, 0.0, error, pL1)
            return res
        if _isfinite(a) and b >= 1.7976931348623157e+308:
            def f2(t):
                z = _div(1.0, t + 1.0)
                arg = 2.0 * z + a - 1.0
                res2 = f(arg) * z * z
                return res2
            u2 = f2
            info2 = _agg(recursive_info(), ('f', 'tol'), (u2, tol,))
            Q = 2.0 * gauss_kronrod_recursive_adaptive_integrate(([info2], 0), -1.0, 1.0, max_depth, 0.0, error, pL1)
            if pL1 is not None:
                pL1[0][pL1[1]] *= 2.0
            return Q
        if _isfinite(b) and a <= -1.7976931348623157e+308:
            def f3(t):
                z = _div(1.0, t + 1.0)
                arg = 2.0 * z - 1.0
                return f(b - arg) * z * z
            v = f3
            info3 = _agg(recursive_info(), ('f', 'tol'), (v, tol,))
            Q2 = 2.0 * gauss_kronrod_recursive_adaptive_integrate(([info3], 0), -1.0, 1.0, max_depth, 0.0, error, pL1)
            if pL1 is not None:
                pL1[0][pL1[1]] *= 2.0
            return Q2
        if _isfinite(a) and _isfinite(b):
            if a == b:
                return 0.0
            info4 = _agg(recursive_info(), ('f', 'tol'), (f, tol,))
            if b < a:
                return -gauss_kronrod_recursive_adaptive_integrate(([info4], 0), b, a, max_depth, 0.0, error, pL1)
            return gauss_kronrod_recursive_adaptive_integrate(([info4], 0), a, b, max_depth, 0.0, error, pL1)
    return _raise_domain_error(function_45(), 'The domain of integration is not sensible; please check the bounds.', a)
def gauss_kronrod_integrate_2(f, a, b, max_depth, tol, error, pL1):
    if not _isnan(a) and not _isnan(b):
        if a <= -1.7976931348623157e+308 and b >= 1.7976931348623157e+308:
            def f1(t):
                t_sq = t * t
                inv = _div(1.0, 1.0 - t_sq)
                w = (1.0 + t_sq) * inv * inv
                arg = t * inv
                res = f(arg) * w
                return res
            u = f1
            info = _agg(recursive_info(), ('f', 'tol'), (u, tol,))
            res = gauss_kronrod_recursive_adaptive_integrate_2(([info], 0), -1.0, 1.0, max_depth, 0.0, error, pL1)
            return res
        if _isfinite(a) and b >= 1.7976931348623157e+308:
            def f2(t):
                z = _div(1.0, t + 1.0)
                arg = 2.0 * z + a - 1.0
                res2 = f(arg) * z * z
                return res2
            u2 = f2
            info2 = _agg(recursive_info(), ('f', 'tol'), (u2, tol,))
            Q = 2.0 * gauss_kronrod_recursive_adaptive_integrate_2(([info2], 0), -1.0, 1.0, max_depth, 0.0, error, pL1)
            if pL1 is not None:
                pL1[0][pL1[1]] *= 2.0
            return Q
        if _isfinite(b) and a <= -1.7976931348623157e+308:
            def f3(t):
                z = _div(1.0, t + 1.0)
                arg = 2.0 * z - 1.0
                return f(b - arg) * z * z
            v = f3
            info3 = _agg(recursive_info(), ('f', 'tol'), (v, tol,))
            Q2 = 2.0 * gauss_kronrod_recursive_adaptive_integrate_2(([info3], 0), -1.0, 1.0, max_depth, 0.0, error, pL1)
            if pL1 is not None:
                pL1[0][pL1[1]] *= 2.0
            return Q2
        if _isfinite(a) and _isfinite(b):
            if a == b:
                return 0.0
            info4 = _agg(recursive_info(), ('f', 'tol'), (f, tol,))
            if b < a:
                return -gauss_kronrod_recursive_adaptive_integrate_2(([info4], 0), b, a, max_depth, 0.0, error, pL1)
            return gauss_kronrod_recursive_adaptive_integrate_2(([info4], 0), a, b, max_depth, 0.0, error, pL1)
    return _raise_domain_error(function_45(), 'The domain of integration is not sensible; please check the bounds.', a)
def gauss_kronrod_integrate_3(f, a, b, max_depth, tol, error, pL1):
    if not _isnan(a) and not _isnan(b):
        if a <= -1.7976931348623157e+308 and b >= 1.7976931348623157e+308:
            def f1(t):
                t_sq = t * t
                inv = _div(1.0, 1.0 - t_sq)
                w = (1.0 + t_sq) * inv * inv
                arg = t * inv
                res = f(arg) * w
                return res
            u = f1
            info = _agg(recursive_info(), ('f', 'tol'), (u, tol,))
            res = gauss_kronrod_recursive_adaptive_integrate_3(([info], 0), -1.0, 1.0, max_depth, 0.0, error, pL1)
            return res
        if _isfinite(a) and b >= 1.7976931348623157e+308:
            def f2(t):
                z = _div(1.0, t + 1.0)
                arg = 2.0 * z + a - 1.0
                res2 = f(arg) * z * z
                return res2
            u2 = f2
            info2 = _agg(recursive_info(), ('f', 'tol'), (u2, tol,))
            Q = 2.0 * gauss_kronrod_recursive_adaptive_integrate_3(([info2], 0), -1.0, 1.0, max_depth, 0.0, error, pL1)
            if pL1 is not None:
                pL1[0][pL1[1]] *= 2.0
            return Q
        if _isfinite(b) and a <= -1.7976931348623157e+308:
            def f3(t):
                z = _div(1.0, t + 1.0)
                arg = 2.0 * z - 1.0
                return f(b - arg) * z * z
            v = f3
            info3 = _agg(recursive_info(), ('f', 'tol'), (v, tol,))
            Q2 = 2.0 * gauss_kronrod_recursive_adaptive_integrate_3(([info3], 0), -1.0, 1.0, max_depth, 0.0, error, pL1)
            if pL1 is not None:
                pL1[0][pL1[1]] *= 2.0
            return Q2
        if _isfinite(a) and _isfinite(b):
            if a == b:
                return 0.0
            info4 = _agg(recursive_info(), ('f', 'tol'), (f, tol,))
            if b < a:
                return -gauss_kronrod_recursive_adaptive_integrate_3(([info4], 0), b, a, max_depth, 0.0, error, pL1)
            return gauss_kronrod_recursive_adaptive_integrate_3(([info4], 0), a, b, max_depth, 0.0, error, pL1)
    return _raise_domain_error(function_45(), 'The domain of integration is not sensible; please check the bounds.', a)
def gauss_kronrod_integrate_4(f, a, b, max_depth, tol, error, pL1):
    if not _isnan(a) and not _isnan(b):
        if a <= -1.7976931348623157e+308 and b >= 1.7976931348623157e+308:
            def f1(t):
                t_sq = t * t
                inv = _div(1.0, 1.0 - t_sq)
                w = (1.0 + t_sq) * inv * inv
                arg = t * inv
                res = f(arg) * w
                return res
            u = f1
            info = _agg(recursive_info(), ('f', 'tol'), (u, tol,))
            res = gauss_kronrod_recursive_adaptive_integrate_4(([info], 0), -1.0, 1.0, max_depth, 0.0, error, pL1)
            return res
        if _isfinite(a) and b >= 1.7976931348623157e+308:
            def f2(t):
                z = _div(1.0, t + 1.0)
                arg = 2.0 * z + a - 1.0
                res2 = f(arg) * z * z
                return res2
            u2 = f2
            info2 = _agg(recursive_info(), ('f', 'tol'), (u2, tol,))
            Q = 2.0 * gauss_kronrod_recursive_adaptive_integrate_4(([info2], 0), -1.0, 1.0, max_depth, 0.0, error, pL1)
            if pL1 is not None:
                pL1[0][pL1[1]] *= 2.0
            return Q
        if _isfinite(b) and a <= -1.7976931348623157e+308:
            def f3(t):
                z = _div(1.0, t + 1.0)
                arg = 2.0 * z - 1.0
                return f(b - arg) * z * z
            v = f3
            info3 = _agg(recursive_info(), ('f', 'tol'), (v, tol,))
            Q2 = 2.0 * gauss_kronrod_recursive_adaptive_integrate_4(([info3], 0), -1.0, 1.0, max_depth, 0.0, error, pL1)
            if pL1 is not None:
                pL1[0][pL1[1]] *= 2.0
            return Q2
        if _isfinite(a) and _isfinite(b):
            if a == b:
                return 0.0
            info4 = _agg(recursive_info(), ('f', 'tol'), (f, tol,))
            if b < a:
                return -gauss_kronrod_recursive_adaptive_integrate_4(([info4], 0), b, a, max_depth, 0.0, error, pL1)
            return gauss_kronrod_recursive_adaptive_integrate_4(([info4], 0), a, b, max_depth, 0.0, error, pL1)
    return _raise_domain_error(function_45(), 'The domain of integration is not sensible; please check the bounds.', a)
def gauss_kronrod_integrate_5(f, a, b, max_depth, tol, error, pL1):
    if not _isnan(a) and not _isnan(b):
        if a <= -1.7976931348623157e+308 and b >= 1.7976931348623157e+308:
            def f1(t):
                t_sq = t * t
                inv = _div(1.0, 1.0 - t_sq)
                w = (1.0 + t_sq) * inv * inv
                arg = t * inv
                res = f(arg) * w
                return res
            u = f1
            info = _agg(recursive_info(), ('f', 'tol'), (u, tol,))
            res = gauss_kronrod_recursive_adaptive_integrate_5(([info], 0), -1.0, 1.0, max_depth, 0.0, error, pL1)
            return res
        if _isfinite(a) and b >= 1.7976931348623157e+308:
            def f2(t):
                z = _div(1.0, t + 1.0)
                arg = 2.0 * z + a - 1.0
                res2 = f(arg) * z * z
                return res2
            u2 = f2
            info2 = _agg(recursive_info(), ('f', 'tol'), (u2, tol,))
            Q = 2.0 * gauss_kronrod_recursive_adaptive_integrate_5(([info2], 0), -1.0, 1.0, max_depth, 0.0, error, pL1)
            if pL1 is not None:
                pL1[0][pL1[1]] *= 2.0
            return Q
        if _isfinite(b) and a <= -1.7976931348623157e+308:
            def f3(t):
                z = _div(1.0, t + 1.0)
                arg = 2.0 * z - 1.0
                return f(b - arg) * z * z
            v = f3
            info3 = _agg(recursive_info(), ('f', 'tol'), (v, tol,))
            Q2 = 2.0 * gauss_kronrod_recursive_adaptive_integrate_5(([info3], 0), -1.0, 1.0, max_depth, 0.0, error, pL1)
            if pL1 is not None:
                pL1[0][pL1[1]] *= 2.0
            return Q2
        if _isfinite(a) and _isfinite(b):
            if a == b:
                return 0.0
            info4 = _agg(recursive_info(), ('f', 'tol'), (f, tol,))
            if b < a:
                return -gauss_kronrod_recursive_adaptive_integrate_5(([info4], 0), b, a, max_depth, 0.0, error, pL1)
            return gauss_kronrod_recursive_adaptive_integrate_5(([info4], 0), a, b, max_depth, 0.0, error, pL1)
    return _raise_domain_error(function_45(), 'The domain of integration is not sensible; please check the bounds.', a)
def gauss_kronrod_integrate_6(f, a, b, max_depth, tol, error, pL1):
    if not _isnan(a) and not _isnan(b):
        if a <= -1.7976931348623157e+308 and b >= 1.7976931348623157e+308:
            def f1(t):
                t_sq = t * t
                inv = _div(1.0, 1.0 - t_sq)
                w = (1.0 + t_sq) * inv * inv
                arg = t * inv
                res = f(arg) * w
                return res
            u = f1
            info = _agg(recursive_info(), ('f', 'tol'), (u, tol,))
            res = gauss_kronrod_recursive_adaptive_integrate_6(([info], 0), -1.0, 1.0, max_depth, 0.0, error, pL1)
            return res
        if _isfinite(a) and b >= 1.7976931348623157e+308:
            def f2(t):
                z = _div(1.0, t + 1.0)
                arg = 2.0 * z + a - 1.0
                res2 = f(arg) * z * z
                return res2
            u2 = f2
            info2 = _agg(recursive_info(), ('f', 'tol'), (u2, tol,))
            Q = 2.0 * gauss_kronrod_recursive_adaptive_integrate_6(([info2], 0), -1.0, 1.0, max_depth, 0.0, error, pL1)
            if pL1 is not None:
                pL1[0][pL1[1]] *= 2.0
            return Q
        if _isfinite(b) and a <= -1.7976931348623157e+308:
            def f3(t):
                z = _div(1.0, t + 1.0)
                arg = 2.0 * z - 1.0
                return f(b - arg) * z * z
            v = f3
            info3 = _agg(recursive_info(), ('f', 'tol'), (v, tol,))
            Q2 = 2.0 * gauss_kronrod_recursive_adaptive_integrate_6(([info3], 0), -1.0, 1.0, max_depth, 0.0, error, pL1)
            if pL1 is not None:
                pL1[0][pL1[1]] *= 2.0
            return Q2
        if _isfinite(a) and _isfinite(b):
            if a == b:
                return 0.0
            info4 = _agg(recursive_info(), ('f', 'tol'), (f, tol,))
            if b < a:
                return -gauss_kronrod_recursive_adaptive_integrate_6(([info4], 0), b, a, max_depth, 0.0, error, pL1)
            return gauss_kronrod_recursive_adaptive_integrate_6(([info4], 0), a, b, max_depth, 0.0, error, pL1)
    return _raise_domain_error(function_45(), 'The domain of integration is not sensible; please check the bounds.', a)
def gauss_kronrod_integrate_7(f, a, b, max_depth, tol, error, pL1):
    if not _isnan(a) and not _isnan(b):
        if a <= -1.7976931348623157e+308 and b >= 1.7976931348623157e+308:
            def f1(t):
                t_sq = t * t
                inv = _div(1.0, 1.0 - t_sq)
                w = (1.0 + t_sq) * inv * inv
                arg = t * inv
                res = f(arg) * w
                return res
            u = f1
            info = _agg(recursive_info(), ('f', 'tol'), (u, tol,))
            res = gauss_kronrod_recursive_adaptive_integrate_7(([info], 0), -1.0, 1.0, max_depth, 0.0, error, pL1)
            return res
        if _isfinite(a) and b >= 1.7976931348623157e+308:
            def f2(t):
                z = _div(1.0, t + 1.0)
                arg = 2.0 * z + a - 1.0
                res2 = f(arg) * z * z
                return res2
            u2 = f2
            info2 = _agg(recursive_info(), ('f', 'tol'), (u2, tol,))
            Q = 2.0 * gauss_kronrod_recursive_adaptive_integrate_7(([info2], 0), -1.0, 1.0, max_depth, 0.0, error, pL1)
            if pL1 is not None:
                pL1[0][pL1[1]] *= 2.0
            return Q
        if _isfinite(b) and a <= -1.7976931348623157e+308:
            def f3(t):
                z = _div(1.0, t + 1.0)
                arg = 2.0 * z - 1.0
                return f(b - arg) * z * z
            v = f3
            info3 = _agg(recursive_info(), ('f', 'tol'), (v, tol,))
            Q2 = 2.0 * gauss_kronrod_recursive_adaptive_integrate_7(([info3], 0), -1.0, 1.0, max_depth, 0.0, error, pL1)
            if pL1 is not None:
                pL1[0][pL1[1]] *= 2.0
            return Q2
        if _isfinite(a) and _isfinite(b):
            if a == b:
                return complex(0.0)
            info4 = _agg(recursive_info(), ('f', 'tol'), (f, tol,))
            if b < a:
                return -gauss_kronrod_recursive_adaptive_integrate_7(([info4], 0), b, a, max_depth, 0.0, error, pL1)
            return gauss_kronrod_recursive_adaptive_integrate_7(([info4], 0), a, b, max_depth, 0.0, error, pL1)
    return complex(_raise_domain_error(function_45(), 'The domain of integration is not sensible; please check the bounds.', a))

# names of other modules; imported last because the modules refer to each other
from ..quadrature.gauss import gauss_detail_weights, gauss_detail_weights_2, gauss_detail_weights_3, gauss_detail_weights_4, gauss_detail_weights_5, gauss_detail_weights_6
