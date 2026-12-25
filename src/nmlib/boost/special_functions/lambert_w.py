"""lambert_w

Copyright John Maddock 2017.
Copyright Paul A. Bristow 2016, 2017, 2018.
Copyright Nicholas Thompson 2018

Translated from boost/math/special_functions/lambert_w.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isinf, _isnan, _isnormal, _own_has_denorm_now

function_72 = 'boost::math::lambert_w0<%1%>'
P_186 = [0.18034076690668518, 0.3281782414931193, -2.191536206871397, -7.24750929074564, -7.283958762625242, -2.574171694925129, -0.2316069488887045]
Q_178 = [1.0, 7.364825293074366, 20.368600785643068, 26.28645920966573, 15.974204138085833, 4.037605347883746, 0.29132734675047534]
P_187 = [0.44966408394409835, 1.9041766619677691, 1.99951368798256, -0.6912173102992702, -1.8853393599861705, -0.7967439680477508, -0.10289172603105526, -0.003091560135926366]
Q_179 = [1.0, 6.45854489419584, 15.473923242211605, 17.260616425333783, 9.29427055609544, 2.2904082464974813, 0.22161062099541898, 0.005705976699081942]
P_188 = [-1.1623049498209947, -3.3852814443256114, -2.5565371729316158, -0.3067551729892142, 0.1731497437652683, 0.03769060428600142, 0.0018455221762470667, 1.694341269048221e-05]
Q_180 = [1.0, 3.7718761671122083, 4.587999602601437, 2.2410122846229243, 0.4547941954262124, 0.0360761772095964, 0.0009251764995183886, 4.4361134470550935e-06]
P_189 = [-1.8069093542479364, -3.6699592938031462, -1.9384295794014978, -0.29426998437579405, 0.0018122471062767779, 0.0024816679860354745, 0.00011580659241539725, 1.4310557321681554e-06, 3.472814834283696e-09]
Q_181 = [1.0, 2.573190807239086, 1.9672452844268067, 0.5845013528826507, 0.07371528379392063, 0.003973684309404168, 8.549418381870851e-05, 6.057132256084267e-07, 8.175172838166158e-10]
P_190 = [1.9701182627931193, 1.0563994570154671, 0.3334345290731963, 0.033461915320038685, -0.005362383537813267, -0.002439012948713086, -0.0002137620956190854, -4.855319364955423e-06, -2.0247351849190537e-08]
Q_182 = [1.0, 0.8601072758339217, 0.41042046798550436, 0.11844488408199484, 0.021696650555602104, 0.002245297666307691, 9.820450902264376e-05, 1.363635151254895e-06, 3.4420074905323796e-09]
P_191 = [3.305476384240762, 1.6405007127755016, 0.45714957647073606, 0.040382122774542485, -0.0004996649768825144, -0.00012852789380305294, -2.9547032537333875e-06, -1.7666202555020277e-08, -1.9872197246370928e-11]
Q_183 = [1.0, 0.6914725594124588, 0.24815457889167677, 0.04608935782843353, 0.0036020783898230197, 0.00011300115324243048, 1.3369094826348846e-06, 4.972532259685489e-09, 3.3946072373197056e-12]
P_192 = [5.077148583543097, -3.3299441451870146, -0.8611704169098644, -0.04011397053094862, -0.0001853742017718346, 1.0882414584427066e-05, 1.172169058104524e-07, 2.97998248101386e-10, 1.4229485643417667e-13]
Q_184 = [1.0, -0.4858407706398615, -0.31871485060482757, -0.03209661292646105, -0.001062761780442679, -1.3359782864264495e-05, -6.279009053462195e-08, -9.352714980753783e-11, -2.6064833109007683e-14]
P_193 = [6.422756601451167, 1.3304796407336794, 0.06720089234016528, 0.001164440699581259, 7.069667602374705e-06, 5.489748961490392e-09, -7.003796520188536e-11, -1.8924763591365956e-13, -1.558987707901706e-16, -4.0610920881530314e-20, -2.2155269900649674e-24]
Q_185 = [1.0, 0.3344985884166329, 0.025151986245638497, 0.0006812238106224162, 7.944508971069035e-06, 4.306750398728813e-08, 1.1066766945846762e-10, 1.3101224069419229e-13, 6.532820471777272e-17, 1.11775518708172e-20, 3.7825039561783606e-25]
P_194 = [-0.08633995056150143, -1.6430387181481647, -7.712479139182737, -14.101449554538245, -10.226907994925762, -2.172360028363067]
Q_186 = [1.0, 7.4477540694573925, 20.439264308726653, 25.100196107777418, 13.125608084902332, 2.116403248436016]
P_195 = [-0.20359611510846565, -2.9502908293720185, -15.428792218867164, -38.118580957111696, -46.6384358235576, -25.928206998964246, -4.701404512665532]
Q_187 = [1.0, 9.579214360745999, 36.09881192902344, 67.3977699505546, 64.11049920681488, 28.20601272251536, 4.106776106577243]
P_196 = [-0.349729841718749, -62.820740776070906, -2572.2617802966915, -25027.100862309373, 111949.2391547114, 1856845.6660784432, 4808024.904276387, 2766247.521346364]
Q_188 = [1.0, 182.717661215113, 8001.211198102801, 106073.26671701013, 322848.9939260577, -805684.8145141712, -2592231.9292726573, -561719.6452115709, 62776.53692926368]
P_197 = [-0.05001735706823721, -44.424246187007206, -9511.85533619946, -588605.6990154294, -1907608.4359742776, 579797663.8183115, 11138335250.845913, 56779125367.87164, 63269450071.658455]
Q_189 = [1.0, 908.9105174899815, 210170.16375334014, 16785861.24164703, 490435561.73322797, 4549781426.229399, 2877165857.087392, -45941424795.11431, -17284521640.48743]
def lambert_w_halley_step(w_est, z):
    e = _exp(w_est)
    w_est -= _div(2.0 * (w_est + 1.0) * (e * w_est - z), z * (w_est + 2.0) + e * (w_est * (w_est + 2.0) + 2.0))
    return w_est
def lambert_w_halley_iterate(w_est, z):
    max_diff = 1.4901161193847656e-08 * abs(w_est)
    w_new = lambert_w_halley_step(w_est, z)
    diff = abs(w_est - w_new)
    while diff > max_diff:
        w_est = w_new
        w_new = lambert_w_halley_step(w_est, z)
        diff = abs(w_est - w_new)
    return w_new
def schroeder_update(w, y):
    f0 = w - y
    f1 = 1.0 + y
    f00 = f0 * f0
    f11 = f1 * f1
    f0y = f0 * y
    result = w - _div(4.0 * f0 * (6.0 * f1 * (f11 + f0y) + f00 * y), f11 * (24.0 * f11 + 36.0 * f0y) + f00 * (6.0 * y * y + 8.0 * f1 * y + f0y))
    return result
def lambert_w_singularity_series(p):
    absp = abs(p)
    if absp < 0.01159:
        return -1.0 + p * (1.0 + p * (-0.3333333333333333 + p * (0.1527777777777778 + p * (-0.07962962962962963 + p * (0.044502314814814814 + p * -0.02598471487360376)))))
    elif absp < 0.0766:
        return -1.0 + p * (1.0 + p * (-0.3333333333333333 + p * (0.1527777777777778 + p * (-0.07962962962962963 + p * (0.044502314814814814 + p * (-0.02598471487360376 + p * (0.01563563253233392 + p * (-0.009616892024299432 + p * (0.006014543252956118 + p * -0.0038112980348919993)))))))))
    return -1.0 + p * (1.0 + p * (-0.3333333333333333 + p * (0.1527777777777778 + p * (-0.07962962962962963 + p * (0.044502314814814814 + p * (-0.02598471487360376 + p * (0.01563563253233392 + p * (-0.009616892024299432 + p * (0.006014543252956118 + p * (-0.0038112980348919993 + p * (0.0024408779911439826 + p * (-0.0015769303446867841 + p * (0.0010262633205076071 + p * (-0.0006720616311561362 + p * (0.0004424730618146209 + p * (-0.00029267722472962746 + p * (0.00019438727605453933 + p * (-0.00012957426685274883 + p * (8.665035805208128e-05 + p * -5.811360750441382e-05)))))))))))))))))))
def lambert_w0_small_z(x):
    return lambert_w0_small_z_2(x)
def lambert_w0_small_z_2(z):
    result = z * (1.0 - z * (1.0 - z * (1.5 - z * (2.6666666666666665 - z * (5.208333333333333 - z * (10.8 - z * (23.343055555555555 - z * (52.01269841269841 - z * (118.62522321428571 - z * (275.5731922398589 - z * (649.7871723434745 - z * (1551.1605194805195 - z * (3741.4497029592385 - z * (9104.500241158019 - z * (22324.3085127066 - z * (55103.621972903835 - z * 136808.86090394293))))))))))))))))
    return result
def lambert_w_positive_rational_double(z):
    if z < 2.0:
        if z < 0.5:
            return z * (0.8196592330932617 + _div(evaluate_polynomial_5(P_186, z), evaluate_polynomial_5(Q_178, z)))
        return z * (0.5503358840942383 + evaluate_rational(P_187, Q_179, z))
    if z < 6.0:
        return 1.162393569946289 + evaluate_rational(P_188, Q_180, z)
    if z < 18.0:
        return 1.8093719482421875 + evaluate_rational_2(P_189, Q_181, z)
    if z < 9897.12905874:
        log_w = _log(z)
        return log_w + -1.4029731750488281 + evaluate_rational_2(P_190, Q_182, log_w)
    if z < 78962960000000.0:
        log_w2 = _log(z)
        return log_w2 + -2.735729217529297 + evaluate_rational_2(P_191, Q_183, log_w2)
    if z < 2.6881171e+43:
        log_w3 = _log(z)
        return log_w3 + -4.0128631591796875 + evaluate_rational_2(P_192, Q_184, log_w3)
    log_w4 = _log(z)
    return log_w4 + -5.7011566162109375 + evaluate_rational_3(P_193, Q_185, log_w4)
def lambert_w_negative_rational_double(z):
    if z > -0.1:
        if z < -0.051:
            return z * (1.0863399505615234 + evaluate_rational_4(P_194, Q_186, z))
        return lambert_w0_small_z(z)
    if z > -0.2:
        return z * (1.2035961151123047 + evaluate_rational_5(P_195, Q_187, z))
    if z > -0.31787944117144235:
        d = z + 0.36787944117144233
        return _div(-d, 0.34968042373657227 + _div(evaluate_polynomial_6(P_196, d), evaluate_polynomial_8(Q_188, d)))
    if z > -0.3578794411714423:
        d2 = z + 0.36787944117144233
        return _div(-d2, 0.05001264810562134 + _div(evaluate_polynomial_8(P_197, d2), evaluate_polynomial_8(Q_189, d2)))
    p2 = 2.0 * (2.718281828459045 * z + 1.0)
    p = _sqrt(p2)
    return lambert_w_singularity_series(p)
def lambert_w0_imp(z):
    if _isnan(z):
        return _raise_domain_error(function_72, 'Expected a value > -e^-1 (-0.367879...) but got %1%.', z)
    if _isinf(z):
        return _raise_overflow_error(function_72, 'Expected a finite value but got %1%.', z)
    if z >= 0.05:
        return lambert_w_positive_rational_double(z)
    if z <= -0.36787944117144233:
        if z < -0.36787944117144233:
            return _raise_domain_error(function_72, 'Expected z >= -e^-1 (-0.367879...) but got %1%.', z)
        return -1.0
    return lambert_w_negative_rational_double(z)
def lambert_wm1_imp(z):
    function = 'boost::math::lambert_wm1<RealType>(<RealType>)'
    if _isnan(z):
        return _raise_domain_error(function, 'Argument z is NaN!', z)
    if _isinf(z):
        return _raise_domain_error(function, 'Argument z is infinite!', z)
    if z == 0.0:
        return -_raise_overflow_error(function, None, z)
    if _own_has_denorm_now():
        if not _isnormal(z):
            return -_raise_overflow_error(function, 'Argument z =  %1% is denormalized! (must be z > (std::numeric_limits<RealType>::min)() or z == 0)', z)
    if z > 0.0:
        return _raise_domain_error(function, 'Argument z = %1% is out of range (z <= 0) for Lambert W-1 branch! (Try Lambert W0 branch?)', z)
    if z == -0.36787944117144233:
        return -1.0
    if z < -0.36787944117144233:
        return _raise_domain_error(function, 'Argument z = %1% is out of range (require -exp(-1) = -0.36787944... < z <= 0) for Lambert W-1 (or W0) branch!', z)
    if z < -0.35:
        p2 = 2.0 * (2.718281828459045 * z + 1.0)
        w_series = lambert_w_singularity_series(-_sqrt(p2))
        return w_series
    if z >= -1.0264389699511283e-26:
        guess = 0.0
        lz = _log(-z)
        llz = _log(-lz)
        guess = lz - llz + _div(llz, lz)
        result = lambert_w_halley_iterate(guess, z)
        return result
    try:
        try:
            n = 2
            if wm1zs[n - 1] > z:
                raise _Goto('bisect')
            for j in range(1, 6):
                n *= 2
                if wm1zs[n - 1] > z:
                    raise _Goto('overshot')
            return _raise_evaluation_error(function, 'Argument z = %1% is too small (< -1.026439e-26) (logic error - please report!)', z)
        except _Goto as _g:
            if _g.args[0] != 'overshot': raise
        nh = _idiv(n, 2)
        for j2 in range(1, 6):
            nh = _idiv(nh, 2)
            if nh <= 0:
                break
            if wm1zs[n - nh - 1] > z:
                n -= nh
    except _Goto as _g:
        if _g.args[0] != 'bisect': raise
    n -= 1
    bisections = 11
    if n >= 8:
        bisections = 8
    elif n >= 3:
        bisections = 9
    elif n >= 2:
        bisections = 10
    w = -float(n)
    y = z * wm1es[n - 1]
    for j3 in range(bisections):
        wj = w - halves[j3]
        yj = y * sqrtwm1s[j3]
        if wj < yj:
            w = wj
            y = yj
    return schroeder_update(w, y)
def lambert_w0(z):
    return lambert_w0_imp(z)
def lambert_w0_2(z):
    return lambert_w0_imp(z)
def lambert_wm1(z):
    return lambert_wm1_imp(z)
def lambert_wm1_2(z):
    return lambert_wm1_imp(z)
def lambert_w0_prime(z):
    if z == 0.0:
        return 1.0
    if z == -0.36787944117144233:
        return _raise_overflow_error('lambert_w0_prime', None, z)
    w = lambert_w0(z)
    return _div(w, z * (1.0 + w))
def lambert_w0_prime_2(z):
    return lambert_w0_prime(z)
def lambert_w0_prime_3(z):
    return lambert_w0_prime_2(z)
def lambert_wm1_prime(z):
    if z == 0.0 or z == -0.36787944117144233:
        return -_raise_overflow_error('lambert_wm1_prime', None, z)
    w = lambert_wm1(z)
    return _div(w, z * (1.0 + w))
def lambert_wm1_prime_2(z):
    return lambert_wm1_prime(z)

# names of other modules; imported last because the modules refer to each other
from ..special_functions.detail.lambert_w_lookup_table import halves, sqrtwm1s, wm1es, wm1zs
from ..tools.rational import evaluate_polynomial_5, evaluate_polynomial_6, evaluate_polynomial_8, evaluate_rational, evaluate_rational_2, evaluate_rational_3, evaluate_rational_4, evaluate_rational_5
