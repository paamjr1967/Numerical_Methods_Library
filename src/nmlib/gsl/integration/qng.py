"""Translated from integration/qng.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _pow
x1 = [0.9739065285171717, 0.8650633666889845, 0.6794095682990244, 0.4333953941292472, 0.14887433898163122]
w10 = [0.06667134430868814, 0.1494513491505806, 0.21908636251598204, 0.26926671930999635, 0.29552422471475287]
x2 = [0.9956571630258081, 0.9301574913557082, 0.7808177265864169, 0.5627571346686047, 0.2943928627014602]
w21a = [0.032558162307964725, 0.07503967481091996, 0.10938715880229764, 0.13470921731147334, 0.14773910490133849]
w21b = [0.011694638867371874, 0.054755896574351995, 0.0931254545836976, 0.12349197626206584, 0.14277593857706009, 0.1494455540029169]
x3 = [0.999333360901932, 0.9874334029080889, 0.9548079348142663, 0.9001486957483283, 0.8251983149831141, 0.732148388989305, 0.6228479705377252, 0.4994795740710565, 0.36490166134658075, 0.2222549197766013, 0.07465061746138332]
w43a = [0.016296734289666565, 0.0375228761208695, 0.05469490205825544, 0.06735541460947808, 0.07387019963239395, 0.005768556059769796, 0.027371890593248842, 0.04656082691042883, 0.06174499520144257, 0.07138726726869339]
w43b = [0.001844477640212414, 0.010798689585891651, 0.021895363867795427, 0.032597463975345686, 0.04216313793519181, 0.050741939600184575, 0.05837939554261925, 0.06474640495144589, 0.06956619791235648, 0.07282444147183322, 0.07450775101417512, 0.07472214751740301]
x4 = [0.9999029772627293, 0.9979898959866788, 0.9921754978606873, 0.9813581635727128, 0.9650576238583847, 0.9431676131336706, 0.9158064146855072, 0.8832216577713164, 0.8457107484624157, 0.8035576580352309, 0.7570057306854956, 0.7062732097873218, 0.6515894665011779, 0.5932233740579611, 0.531493605970832, 0.46676362304202285, 0.3994248478592188, 0.3298748771061883, 0.25850355920216156, 0.18569539656834666, 0.11184221317990747, 0.03735212339461987]
w87a = [0.008148377384149173, 0.018761438201562824, 0.027347451050052287, 0.03367770731163793, 0.036935099820427905, 0.0028848724302115306, 0.013685946022712702, 0.02328041350288831, 0.03087249761171336, 0.03569363363941877, 0.0009152833452022414, 0.005399280219300471, 0.01094767960111893, 0.016298731696787336, 0.021081568889203834, 0.025370969769253827, 0.029189697756475754, 0.03237320246720279, 0.034783098950365146, 0.03641222073135179, 0.037253875503047706]
w87b = [0.00027414556376207234, 0.0018071241550579428, 0.0040968692827591646, 0.006758290051847379, 0.009549957672201646, 0.012329447652244854, 0.015010447346388952, 0.01754896798624319, 0.019938037786440887, 0.022194935961012286, 0.024339147126000805, 0.026374505414839208, 0.0282869107887712, 0.030052581128092695, 0.03164675137143993, 0.033050413419978504, 0.034255099704226064, 0.03526241266015668, 0.0360769896228887, 0.03669860449845609, 0.037120549269832576, 0.03733422875193504, 0.037361073762679026]

def rescale_error(err, result_abs, result_asc):
    err = abs(err)
    if result_asc != 0.0 and err != 0.0:
        scale = _pow(200.0 * err / result_asc if result_asc else _fdiv(200.0 * err, result_asc), 1.5)
        if scale < 1.0:
            err = result_asc * scale
        else:
            err = result_asc
    if result_abs > 2.0041683600089728e-294:
        min_err = 1.1102230246251565e-14 * result_abs
        if min_err > err:
            err = min_err
    return err

def gsl_integration_qng(f, a, b, epsabs, epsrel, result, abserr, neval):
    fv1 = [0.0] * 5
    fv2 = [0.0] * 5
    fv3 = [0.0] * 5
    fv4 = [0.0] * 5
    savfun = [0.0] * 21
    half_length = 0.5 * (b - a)
    abs_half_length = abs(half_length)
    center = 0.5 * (b + a)
    f_center = f.function(center, f.params)
    if epsabs <= 0.0 and (epsrel < 1.1102230246251565e-14 or epsrel < 5e-29):
        result[0][result[1]] = 0.0
        abserr[0][abserr[1]] = 0.0
        neval[0][neval[1]] = 0
        gsl_error('tolerance cannot be achieved with given epsabs and epsrel', 13)
        return 13
    res10 = 0.0
    res21 = w21b[5] * f_center
    resabs = w21b[5] * abs(f_center)
    for k in range(5):
        abscissa = half_length * x1[k]
        fval1 = f.function(center + abscissa, f.params)
        fval2 = f.function(center - abscissa, f.params)
        fval = fval1 + fval2
        res10 += w10[k] * fval
        res21 += w21a[k] * fval
        resabs += w21a[k] * (abs(fval1) + abs(fval2))
        savfun[k] = fval
        fv1[k] = fval1
        fv2[k] = fval2
    for k in range(5):
        abscissa = half_length * x2[k]
        fval1 = f.function(center + abscissa, f.params)
        fval2 = f.function(center - abscissa, f.params)
        fval = fval1 + fval2
        res21 += w21b[k] * fval
        resabs += w21b[k] * (abs(fval1) + abs(fval2))
        savfun[k + 5] = fval
        fv3[k] = fval1
        fv4[k] = fval2
    resabs *= abs_half_length
    mean = 0.5 * res21
    resasc = w21b[5] * abs(f_center - mean)
    for k in range(5):
        resasc += w21a[k] * (abs(fv1[k] - mean) + abs(fv2[k] - mean)) + w21b[k] * (abs(fv3[k] - mean) + abs(fv4[k] - mean))
    resasc *= abs_half_length
    result_kronrod = res21 * half_length
    err = rescale_error((res21 - res10) * half_length, resabs, resasc)
    if err < epsabs or err < epsrel * abs(result_kronrod):
        result[0][result[1]] = result_kronrod
        abserr[0][abserr[1]] = err
        neval[0][neval[1]] = 21
        return 0
    res43 = w43b[11] * f_center
    for k in range(10):
        res43 += savfun[k] * w43a[k]
    for k in range(11):
        abscissa = half_length * x3[k]
        fval = f.function(center + abscissa, f.params) + f.function(center - abscissa, f.params)
        res43 += fval * w43b[k]
        savfun[k + 10] = fval
    result_kronrod = res43 * half_length
    err = rescale_error((res43 - res21) * half_length, resabs, resasc)
    if err < epsabs or err < epsrel * abs(result_kronrod):
        result[0][result[1]] = result_kronrod
        abserr[0][abserr[1]] = err
        neval[0][neval[1]] = 43
        return 0
    res87 = w87b[22] * f_center
    for k in range(21):
        res87 += savfun[k] * w87a[k]
    for k in range(22):
        abscissa = half_length * x4[k]
        res87 += w87b[k] * (f.function(center + abscissa, f.params) + f.function(center - abscissa, f.params))
    result_kronrod = res87 * half_length
    err = rescale_error((res87 - res43) * half_length, resabs, resasc)
    if err < epsabs or err < epsrel * abs(result_kronrod):
        result[0][result[1]] = result_kronrod
        abserr[0][abserr[1]] = err
        neval[0][neval[1]] = 87
        return 0
    result[0][result[1]] = result_kronrod
    abserr[0][abserr[1]] = err
    neval[0][neval[1]] = 87
    gsl_error('failed to reach tolerance with highest-order rule', 14)
    return 14
from .._err import gsl_error
