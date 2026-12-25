"""hypergeometric_pFq_checked_series

Copyright 2018 John Maddock

Translated from boost/math/special_functions/detail/hypergeometric_pFq_checked_series.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *

def set_crossover_locations(aj, bj, z, crossover_locations):
    N_terms = 0
    if len(aj) == 1 and len(bj) == 1:
        a = aj[0]
        b = bj[0]
        sq = 4.0 * a * z + b * b - 2.0 * b * z + z * z
        if sq >= 0.0:
            t = (-_sqrt(sq) - b + z)/2.0
            if t >= 0.0:
                crossover_locations[0][crossover_locations[1] + N_terms] = itrunc_2(t) & 0xffffffff
                N_terms += 1
            t = (_sqrt(sq) - b + z)/2.0
            if t >= 0.0:
                crossover_locations[0][crossover_locations[1] + N_terms] = itrunc_2(t) & 0xffffffff
                N_terms += 1
        sq = -4.0 * a * z + b * b + 2.0 * b * z + z * z
        if sq >= 0.0:
            t2 = (-_sqrt(sq) - b - z)/2.0
            if t2 >= 0.0:
                crossover_locations[0][crossover_locations[1] + N_terms] = itrunc_2(t2) & 0xffffffff
                N_terms += 1
            t2 = (_sqrt(sq) - b - z)/2.0
            if t2 >= 0.0:
                crossover_locations[0][crossover_locations[1] + N_terms] = itrunc_2(t2) & 0xffffffff
                N_terms += 1
        _sort(crossover_locations, _padd(crossover_locations, N_terms), _less)
        if N_terms in (0, 1):
            pass
        elif N_terms == 2:
            crossover_locations[0][crossover_locations[1]] = crossover_locations[0][crossover_locations[1] + 1]
            N_terms = (N_terms - 1) & 0xffffffff
        elif N_terms == 3:
            crossover_locations[0][crossover_locations[1] + 1] = crossover_locations[0][crossover_locations[1] + 2]
            N_terms = (N_terms - 1) & 0xffffffff
        elif N_terms == 4:
            crossover_locations[0][crossover_locations[1]] = crossover_locations[0][crossover_locations[1] + 1]
            crossover_locations[0][crossover_locations[1] + 1] = crossover_locations[0][crossover_locations[1] + 3]
            N_terms = (N_terms - 2) & 0xffffffff
    else:
        n = 0
        bi = (bj, 0)
        while bi[1] != (bj, len(bj))[1]:
            crossover_locations[0][crossover_locations[1] + n] = (0 if bi[0][bi[1]] >= 0.0 else itrunc_2(-bi[0][bi[1]]) + 1) & 0xffffffff
            bi = (bi[0], bi[1] + 1)
            n += 1
        _sort(crossover_locations, _padd(crossover_locations, len(bj)), _less)
        N_terms = len(bj) & 0xffffffff
    return N_terms
def set_crossover_locations_2(aj, bj, z, crossover_locations):
    N_terms = 0
    if len(aj) == 1 and len(bj) == 1:
        a = aj[0]
        b = bj[0]
        sq = 4.0 * a * z + b * b - 2.0 * b * z + z * z
        if sq >= 0.0:
            t = (-_sqrt(sq) - b + z)/2.0
            if t >= 0.0:
                crossover_locations[0][crossover_locations[1] + N_terms] = itrunc_2(t) & 0xffffffff
                N_terms += 1
            t = (_sqrt(sq) - b + z)/2.0
            if t >= 0.0:
                crossover_locations[0][crossover_locations[1] + N_terms] = itrunc_2(t) & 0xffffffff
                N_terms += 1
        sq = -4.0 * a * z + b * b + 2.0 * b * z + z * z
        if sq >= 0.0:
            t2 = (-_sqrt(sq) - b - z)/2.0
            if t2 >= 0.0:
                crossover_locations[0][crossover_locations[1] + N_terms] = itrunc_2(t2) & 0xffffffff
                N_terms += 1
            t2 = (_sqrt(sq) - b - z)/2.0
            if t2 >= 0.0:
                crossover_locations[0][crossover_locations[1] + N_terms] = itrunc_2(t2) & 0xffffffff
                N_terms += 1
        _sort(crossover_locations, _padd(crossover_locations, N_terms), _less)
        if N_terms in (0, 1):
            pass
        elif N_terms == 2:
            crossover_locations[0][crossover_locations[1]] = crossover_locations[0][crossover_locations[1] + 1]
            N_terms = (N_terms - 1) & 0xffffffff
        elif N_terms == 3:
            crossover_locations[0][crossover_locations[1] + 1] = crossover_locations[0][crossover_locations[1] + 2]
            N_terms = (N_terms - 1) & 0xffffffff
        elif N_terms == 4:
            crossover_locations[0][crossover_locations[1]] = crossover_locations[0][crossover_locations[1] + 1]
            crossover_locations[0][crossover_locations[1] + 1] = crossover_locations[0][crossover_locations[1] + 3]
            N_terms = (N_terms - 2) & 0xffffffff
    else:
        n = 0
        bi = (bj, 0)
        while not _peq(bi, (bj, len(bj))):
            crossover_locations[0][crossover_locations[1] + n] = (0 if bi[0][bi[1]] >= 0.0 else itrunc_2(-bi[0][bi[1]]) + 1) & 0xffffffff
            bi = (bi[0], bi[1] + 1)
            n += 1
        _sort(crossover_locations, _padd(crossover_locations, len(bj)), _less)
        N_terms = len(bj) & 0xffffffff
    return N_terms
def hypergeometric_pFq_checked_series_impl(aj, bj, z, termination, log_scale):
    result = 1.0
    abs_result = 1.0
    term = 1.0
    term0 = 0.0
    tol = 2.220446049250313e-16
    k = 0
    upper_limit = _sqrt(1.7976931348623157e+308)
    diff = 0.0
    if _div(1.7976931348623157e+308, abs(z)) < upper_limit:
        upper_limit = _div(1.7976931348623157e+308, abs(z))
    pa = (aj, 0)
    while pa[1] != (aj, len(aj))[1]:
        if _div(1.7976931348623157e+308, abs(pa[0][pa[1]])) < upper_limit:
            upper_limit = _div(1.7976931348623157e+308, abs(pa[0][pa[1]]))
        pa = (pa[0], pa[1] + 1)
    lower_limit = _div(1.0, upper_limit)
    log_scaling_factor = lltrunc(log_max_value()) - 2
    scaling_factor = _exp(float(log_scaling_factor))
    term_m1 = 0.0
    local_scaling = 0
    have_no_correct_bits = False
    if len(aj) == 1 and len(bj) == 0:
        if abs(z) > 1.0:
            if z > 0.0 and _floor(aj[0]) != aj[0]:
                r = _raise_domain_error('boost::math::hypergeometric_pFq', 'Got p == 1 and q == 0 and |z| > 1, result is imaginary', z)
                return [r, r]
            r2 = hypergeometric_pFq_checked_series_impl(aj, bj, _div(1.0, z), termination, log_scale)
            mul = _pow(-z, -aj[0])
            r2[0] *= mul
            r2[1] *= mul
            return r2
    if len(aj) > len(bj):
        if len(aj) == len(bj) + 1:
            if abs(z) > 1.0:
                r3 = _raise_domain_error('boost::math::hypergeometric_pFq', 'Got p == q+1 and |z| > 1, series does not converge', z)
                return [r3, r3]
            if abs(z) == 1.0:
                s = 0.0
                i = (bj, 0)
                while i[1] != (bj, len(bj))[1]:
                    s += i[0][i[1]]
                    i = (i[0], i[1] + 1)
                i2 = (aj, 0)
                while i2[1] != (aj, len(aj))[1]:
                    s -= i2[0][i2[1]]
                    i2 = (i2[0], i2[1] + 1)
                if z == 1.0 and s <= 0.0:
                    r4 = _raise_domain_error('boost::math::hypergeometric_pFq', 'Got p == q+1 and |z| == 1, in a situation where the series does not converge', z)
                    return [r4, r4]
                if z == -1.0 and s <= -1.0:
                    r5 = _raise_domain_error('boost::math::hypergeometric_pFq', 'Got p == q+1 and |z| == 1, in a situation where the series does not converge', z)
                    return [r5, r5]
        else:
            r6 = _raise_domain_error('boost::math::hypergeometric_pFq', 'Got p > q+1, series does not converge', z)
            return [r6, r6]
    while not termination(k):
        ai = (aj, 0)
        while ai[1] != (aj, len(aj))[1]:
            term *= ai[0][ai[1]] + float(k)
            ai = (ai[0], ai[1] + 1)
        if term == 0.0:
            return [result, abs_result]
        bi = (bj, 0)
        while bi[1] != (bj, len(bj))[1]:
            if bi[0][bi[1]] + float(k) == 0.0:
                result = _raise_domain_error('boost::math::hypergeometric_pFq<%1%>', 'One of the b values was the negative integer %1%', bi[0][bi[1]])
                return [result, result]
            term = _div(term, bi[0][bi[1]] + float(k))
            bi = (bi[0], bi[1] + 1)
        term *= z
        k += 1
        term = _div(term, float(k))
        result += term
        abs_result += abs(term)
        if abs(abs_result) >= upper_limit:
            abs_result = _div(abs_result, scaling_factor)
            result = _div(result, scaling_factor)
            term = _div(term, scaling_factor)
            log_scale[0][log_scale[1]] += log_scaling_factor
            local_scaling += log_scaling_factor
        if abs(result * tol) > abs(term) and abs(term0) > abs(term):
            break
        if abs_result * tol > abs(result):
            if have_no_correct_bits:
                result = _raise_evaluation_error('boost::math::hypergeometric_pFq<%1%>', 'Cancellation is so severe that no bits in the result are correct, last result was %1%', result * _exp(float(log_scale[0][log_scale[1]])))
                return [result, result]
            have_no_correct_bits = True
        else:
            have_no_correct_bits = False
        term0 = term
    if len(bj) > 5:
        result = _raise_domain_error('boost::math::hypergeometric_pFq<%1%>(Seq, Seq, %1%)', 'The number of b terms must be less than the value of BOOST_MATH_PFQ_MAX_B_TERMS (5), but got %1%.', float(len(bj)))
        return [result, result]
    crossover_locations = [0]*5
    N_crossovers = set_crossover_locations(aj, bj, z, (crossover_locations, 0))
    terminate = False
    for n in range(N_crossovers):
        if k < crossover_locations[n]:
            ai2 = (aj, 0)
            while ai2[1] != (aj, len(aj))[1]:
                if (ai2[0][ai2[1]] < 0.0 and _floor(ai2[0][ai2[1]]) == ai2[0][ai2[1]]) and ai2[0][ai2[1]] > float(crossover_locations[n]):
                    return [result, abs_result]
                ai2 = (ai2[0], ai2[1] + 1)
            loop_result = 0.0
            loop_abs_result = 0.0
            loop_scale = 0
            loop_error_scale = 0.0
            s2 = crossover_locations[n]
            backstop = k
            s1 = 1
            s2_2 = 1
            term = 0.0
            ai3 = (aj, 0)
            while ai3[1] != (aj, len(aj))[1]:
                if (_floor(ai3[0][ai3[1]]) == ai3[0][ai3[1]] and ai3[0][ai3[1]] < 0.0) and -ai3[0][ai3[1]] <= float(s2):
                    terminate = True
                    break
                ls = [1]
                p = log_pochhammer(ai3[0][ai3[1]], s2, (ls, 0))
                s1 *= ls[0]
                term += p
                loop_error_scale = max(p, loop_error_scale)
                ai3 = (ai3[0], ai3[1] + 1)
            if terminate:
                break
            bi2 = (bj, 0)
            while bi2[1] != (bj, len(bj))[1]:
                ls2 = [1]
                p2 = log_pochhammer(bi2[0][bi2[1]], s2, (ls2, 0))
                s2_2 *= ls2[0]
                term -= p2
                loop_error_scale = max(p2, loop_error_scale)
                bi2 = (bi2[0], bi2[1] + 1)
            p3 = lgamma_4(float(s2 + 1))
            term -= p3
            loop_error_scale = max(p3, loop_error_scale)
            p3 = float(s2) * _log(abs(z))
            term += p3
            loop_error_scale = max(p3, loop_error_scale)
            loop_error_scale *= 2.220446049250313e-16
            loop_error_scale = abs(expm1(loop_error_scale))
            loop_error_scale = loop_error_scale/2.220446049250313e-16
            if z < 0.0:
                s1 *= -1 if (s2 & 1) != 0 else 1
            if term <= log_min_value():
                scale = lltrunc(_floor(term - log_min_value()) - 2.0)
                term -= float(scale)
                loop_scale += scale
            if term > 10.0:
                scale2 = lltrunc(_floor(term))
                term -= float(scale2)
                loop_scale += scale2
            term = float(s1 * s2_2) * _exp(term)
            k = s2
            term0 = term
            saved_loop_scale = loop_scale
            terms_are_growing = True
            trivial_small_series_check = False
            while True:
                loop_result += term
                loop_abs_result += abs(term)
                if abs(loop_result) >= upper_limit:
                    loop_result = _div(loop_result, scaling_factor)
                    loop_abs_result = _div(loop_abs_result, scaling_factor)
                    term = _div(term, scaling_factor)
                    loop_scale += log_scaling_factor
                elif abs(loop_result) < lower_limit and abs(loop_result) * scaling_factor < upper_limit:
                    loop_result *= scaling_factor
                    loop_abs_result *= scaling_factor
                    term *= scaling_factor
                    loop_scale -= log_scaling_factor
                term_m1 = term
                ai4 = (aj, 0)
                while ai4[1] != (aj, len(aj))[1]:
                    term *= ai4[0][ai4[1]] + float(k)
                    ai4 = (ai4[0], ai4[1] + 1)
                if term == 0.0:
                    return [result, abs_result]
                bi3 = (bj, 0)
                while bi3[1] != (bj, len(bj))[1]:
                    if bi3[0][bi3[1]] + float(k) == 0.0:
                        result = _raise_domain_error('boost::math::hypergeometric_pFq<%1%>', 'One of the b values was the negative integer %1%', bi3[0][bi3[1]])
                        return [result, result]
                    term = _div(term, bi3[0][bi3[1]] + float(k))
                    bi3 = (bi3[0], bi3[1] + 1)
                term *= _div(z, float(k + 1))
                k += 1
                diff = abs(_div(term, loop_result))
                terms_are_growing = abs(term) > abs(term_m1)
                if not trivial_small_series_check and not terms_are_growing:
                    trivial_small_series_check = True
                    d = 0.0
                    if loop_scale > local_scaling:
                        rescale = local_scaling - loop_scale
                        if float(rescale) < log_min_value():
                            d = 1.0
                        else:
                            d = abs(_div(term, result * _exp(float(rescale))))
                    else:
                        rescale2 = loop_scale - local_scaling
                        if float(rescale2) < log_min_value():
                            d = 0.0
                        else:
                            d = abs(_div(term * _exp(float(rescale2)), result))
                    if d < 2.220446049250313e-16:
                        break
                if not (not termination((k - s2) & 0xffffffffffffffff) and (diff > 2.220446049250313e-16 or terms_are_growing)): break
            next_backstop = k
            loop_abs_result += loop_error_scale * abs(loop_result)
            if loop_scale > local_scaling:
                rescale3 = local_scaling - loop_scale
                local_scaling = loop_scale
                log_scale[0][log_scale[1]] -= rescale3
                ex = _exp(float(rescale3))
                result *= ex
                abs_result *= ex
                result += loop_result
                abs_result += loop_abs_result
            elif local_scaling > loop_scale:
                rescale4 = loop_scale - local_scaling
                ex2 = _exp(float(rescale4))
                loop_result *= ex2
                loop_abs_result *= ex2
                result += loop_result
                abs_result += loop_abs_result
            else:
                result += loop_result
                abs_result += loop_abs_result
            k = s2
            term = term0
            loop_result = 0.0
            loop_abs_result = 0.0
            loop_scale = saved_loop_scale
            trivial_small_series_check = False
            while True:
                k = (k - 1) & 0xffffffffffffffff
                if k == backstop:
                    break
                term_m1 = term
                ai5 = (aj, 0)
                while ai5[1] != (aj, len(aj))[1]:
                    term = _div(term, ai5[0][ai5[1]] + float(k))
                    ai5 = (ai5[0], ai5[1] + 1)
                bi4 = (bj, 0)
                while bi4[1] != (bj, len(bj))[1]:
                    if bi4[0][bi4[1]] + float(k) == 0.0:
                        result = _raise_domain_error('boost::math::hypergeometric_pFq<%1%>', 'One of the b values was the negative integer %1%', bi4[0][bi4[1]])
                        return [result, result]
                    term *= bi4[0][bi4[1]] + float(k)
                    bi4 = (bi4[0], bi4[1] + 1)
                term *= _div(float(k + 1), z)
                loop_result += term
                loop_abs_result += abs(term)
                if not trivial_small_series_check and abs(term) < abs(term_m1):
                    trivial_small_series_check = True
                    d2 = 0.0
                    if loop_scale > local_scaling:
                        rescale5 = local_scaling - loop_scale
                        if float(rescale5) < log_min_value():
                            d2 = 1.0
                        else:
                            d2 = abs(_div(term, result * _exp(float(rescale5))))
                    else:
                        rescale6 = loop_scale - local_scaling
                        if float(rescale6) < log_min_value():
                            d2 = 0.0
                        else:
                            d2 = abs(_div(term * _exp(float(rescale6)), result))
                    if d2 < 2.220446049250313e-16:
                        break
                if abs(loop_result) >= upper_limit:
                    loop_result = _div(loop_result, scaling_factor)
                    loop_abs_result = _div(loop_abs_result, scaling_factor)
                    term = _div(term, scaling_factor)
                    loop_scale += log_scaling_factor
                if abs(loop_result) < lower_limit:
                    loop_result *= scaling_factor
                    loop_abs_result *= scaling_factor
                    term *= scaling_factor
                    loop_scale -= log_scaling_factor
                diff = abs(_div(term, loop_result))
                if not (not termination((s2 - k) & 0xffffffffffffffff) and (diff > 2.220446049250313e-16 or abs(term) > abs(term_m1))): break
            loop_abs_result += loop_error_scale * abs(loop_result)
            if loop_scale > local_scaling:
                rescale7 = local_scaling - loop_scale
                local_scaling = loop_scale
                log_scale[0][log_scale[1]] -= rescale7
                ex3 = _exp(float(rescale7))
                result *= ex3
                abs_result *= ex3
                result += loop_result
                abs_result += loop_abs_result
            elif local_scaling > loop_scale:
                rescale8 = loop_scale - local_scaling
                ex4 = _exp(float(rescale8))
                loop_result *= ex4
                loop_abs_result *= ex4
                result += loop_result
                abs_result += loop_abs_result
            else:
                result += loop_result
                abs_result += loop_abs_result
            k = next_backstop
    return [result, abs_result]
def hypergeometric_pFq_checked_series_impl_2(aj, bj, z, termination, log_scale):
    result = 1.0
    abs_result = 1.0
    term = 1.0
    term0 = 0.0
    tol = 2.220446049250313e-16
    k = 0
    upper_limit = _sqrt(1.7976931348623157e+308)
    diff = 0.0
    if _div(1.7976931348623157e+308, abs(z)) < upper_limit:
        upper_limit = _div(1.7976931348623157e+308, abs(z))
    pa = (aj, 0)
    while not _peq(pa, (aj, len(aj))):
        if _div(1.7976931348623157e+308, abs(pa[0][pa[1]])) < upper_limit:
            upper_limit = _div(1.7976931348623157e+308, abs(pa[0][pa[1]]))
        pa = (pa[0], pa[1] + 1)
    lower_limit = _div(1.0, upper_limit)
    log_scaling_factor = lltrunc(log_max_value()) - 2
    scaling_factor = _exp(float(log_scaling_factor))
    term_m1 = 0.0
    local_scaling = 0
    have_no_correct_bits = False
    if len(aj) == 1 and len(bj) == 0:
        if abs(z) > 1.0:
            if z > 0.0 and _floor(aj[0]) != aj[0]:
                r = _raise_domain_error('boost::math::hypergeometric_pFq', 'Got p == 1 and q == 0 and |z| > 1, result is imaginary', z)
                return [r, r]
            r2 = hypergeometric_pFq_checked_series_impl_2(aj, bj, _div(1.0, z), termination, log_scale)
            mul = _pow(-z, -aj[0])
            r2[0] *= mul
            r2[1] *= mul
            return r2
    if len(aj) > len(bj):
        if len(aj) == len(bj) + 1:
            if abs(z) > 1.0:
                r3 = _raise_domain_error('boost::math::hypergeometric_pFq', 'Got p == q+1 and |z| > 1, series does not converge', z)
                return [r3, r3]
            if abs(z) == 1.0:
                s = 0.0
                i = (bj, 0)
                while not _peq(i, (bj, len(bj))):
                    s += i[0][i[1]]
                    i = (i[0], i[1] + 1)
                i2 = (aj, 0)
                while not _peq(i2, (aj, len(aj))):
                    s -= i2[0][i2[1]]
                    i2 = (i2[0], i2[1] + 1)
                if z == 1.0 and s <= 0.0:
                    r4 = _raise_domain_error('boost::math::hypergeometric_pFq', 'Got p == q+1 and |z| == 1, in a situation where the series does not converge', z)
                    return [r4, r4]
                if z == -1.0 and s <= -1.0:
                    r5 = _raise_domain_error('boost::math::hypergeometric_pFq', 'Got p == q+1 and |z| == 1, in a situation where the series does not converge', z)
                    return [r5, r5]
        else:
            r6 = _raise_domain_error('boost::math::hypergeometric_pFq', 'Got p > q+1, series does not converge', z)
            return [r6, r6]
    while not termination(k):
        ai = (aj, 0)
        while not _peq(ai, (aj, len(aj))):
            term *= ai[0][ai[1]] + float(k)
            ai = (ai[0], ai[1] + 1)
        if term == 0.0:
            return [result, abs_result]
        bi = (bj, 0)
        while not _peq(bi, (bj, len(bj))):
            if bi[0][bi[1]] + float(k) == 0.0:
                result = _raise_domain_error('boost::math::hypergeometric_pFq<%1%>', 'One of the b values was the negative integer %1%', bi[0][bi[1]])
                return [result, result]
            term = _div(term, bi[0][bi[1]] + float(k))
            bi = (bi[0], bi[1] + 1)
        term *= z
        k += 1
        term = _div(term, float(k))
        result += term
        abs_result += abs(term)
        if abs(abs_result) >= upper_limit:
            abs_result = _div(abs_result, scaling_factor)
            result = _div(result, scaling_factor)
            term = _div(term, scaling_factor)
            log_scale[0][log_scale[1]] += log_scaling_factor
            local_scaling += log_scaling_factor
        if abs(result * tol) > abs(term) and abs(term0) > abs(term):
            break
        if abs_result * tol > abs(result):
            if have_no_correct_bits:
                result = _raise_evaluation_error('boost::math::hypergeometric_pFq<%1%>', 'Cancellation is so severe that no bits in the result are correct, last result was %1%', result * _exp(float(log_scale[0][log_scale[1]])))
                return [result, result]
            have_no_correct_bits = True
        else:
            have_no_correct_bits = False
        term0 = term
    if len(bj) > 5:
        result = _raise_domain_error('boost::math::hypergeometric_pFq<%1%>(Seq, Seq, %1%)', 'The number of b terms must be less than the value of BOOST_MATH_PFQ_MAX_B_TERMS (5), but got %1%.', float(len(bj)))
        return [result, result]
    crossover_locations = [0]*5
    N_crossovers = set_crossover_locations_2(aj, bj, z, (crossover_locations, 0))
    terminate = False
    for n in range(N_crossovers):
        if k < crossover_locations[n]:
            ai2 = (aj, 0)
            while not _peq(ai2, (aj, len(aj))):
                if (ai2[0][ai2[1]] < 0.0 and _floor(ai2[0][ai2[1]]) == ai2[0][ai2[1]]) and ai2[0][ai2[1]] > float(crossover_locations[n]):
                    return [result, abs_result]
                ai2 = (ai2[0], ai2[1] + 1)
            loop_result = 0.0
            loop_abs_result = 0.0
            loop_scale = 0
            loop_error_scale = 0.0
            s2 = crossover_locations[n]
            backstop = k
            s1 = 1
            s2_2 = 1
            term = 0.0
            ai3 = (aj, 0)
            while not _peq(ai3, (aj, len(aj))):
                if (_floor(ai3[0][ai3[1]]) == ai3[0][ai3[1]] and ai3[0][ai3[1]] < 0.0) and -ai3[0][ai3[1]] <= float(s2):
                    terminate = True
                    break
                ls = [1]
                p = log_pochhammer(ai3[0][ai3[1]], s2, (ls, 0))
                s1 *= ls[0]
                term += p
                loop_error_scale = max(p, loop_error_scale)
                ai3 = (ai3[0], ai3[1] + 1)
            if terminate:
                break
            bi2 = (bj, 0)
            while not _peq(bi2, (bj, len(bj))):
                ls2 = [1]
                p2 = log_pochhammer(bi2[0][bi2[1]], s2, (ls2, 0))
                s2_2 *= ls2[0]
                term -= p2
                loop_error_scale = max(p2, loop_error_scale)
                bi2 = (bi2[0], bi2[1] + 1)
            p3 = lgamma_4(float(s2 + 1))
            term -= p3
            loop_error_scale = max(p3, loop_error_scale)
            p3 = float(s2) * _log(abs(z))
            term += p3
            loop_error_scale = max(p3, loop_error_scale)
            loop_error_scale *= 2.220446049250313e-16
            loop_error_scale = abs(expm1(loop_error_scale))
            loop_error_scale = loop_error_scale/2.220446049250313e-16
            if z < 0.0:
                s1 *= -1 if (s2 & 1) != 0 else 1
            if term <= log_min_value():
                scale = lltrunc(_floor(term - log_min_value()) - 2.0)
                term -= float(scale)
                loop_scale += scale
            if term > 10.0:
                scale2 = lltrunc(_floor(term))
                term -= float(scale2)
                loop_scale += scale2
            term = float(s1 * s2_2) * _exp(term)
            k = s2
            term0 = term
            saved_loop_scale = loop_scale
            terms_are_growing = True
            trivial_small_series_check = False
            while True:
                loop_result += term
                loop_abs_result += abs(term)
                if abs(loop_result) >= upper_limit:
                    loop_result = _div(loop_result, scaling_factor)
                    loop_abs_result = _div(loop_abs_result, scaling_factor)
                    term = _div(term, scaling_factor)
                    loop_scale += log_scaling_factor
                elif abs(loop_result) < lower_limit and abs(loop_result) * scaling_factor < upper_limit:
                    loop_result *= scaling_factor
                    loop_abs_result *= scaling_factor
                    term *= scaling_factor
                    loop_scale -= log_scaling_factor
                term_m1 = term
                ai4 = (aj, 0)
                while not _peq(ai4, (aj, len(aj))):
                    term *= ai4[0][ai4[1]] + float(k)
                    ai4 = (ai4[0], ai4[1] + 1)
                if term == 0.0:
                    return [result, abs_result]
                bi3 = (bj, 0)
                while not _peq(bi3, (bj, len(bj))):
                    if bi3[0][bi3[1]] + float(k) == 0.0:
                        result = _raise_domain_error('boost::math::hypergeometric_pFq<%1%>', 'One of the b values was the negative integer %1%', bi3[0][bi3[1]])
                        return [result, result]
                    term = _div(term, bi3[0][bi3[1]] + float(k))
                    bi3 = (bi3[0], bi3[1] + 1)
                term *= _div(z, float(k + 1))
                k += 1
                diff = abs(_div(term, loop_result))
                terms_are_growing = abs(term) > abs(term_m1)
                if not trivial_small_series_check and not terms_are_growing:
                    trivial_small_series_check = True
                    d = 0.0
                    if loop_scale > local_scaling:
                        rescale = local_scaling - loop_scale
                        if float(rescale) < log_min_value():
                            d = 1.0
                        else:
                            d = abs(_div(term, result * _exp(float(rescale))))
                    else:
                        rescale2 = loop_scale - local_scaling
                        if float(rescale2) < log_min_value():
                            d = 0.0
                        else:
                            d = abs(_div(term * _exp(float(rescale2)), result))
                    if d < 2.220446049250313e-16:
                        break
                if not (not termination((k - s2) & 0xffffffffffffffff) and (diff > 2.220446049250313e-16 or terms_are_growing)): break
            next_backstop = k
            loop_abs_result += loop_error_scale * abs(loop_result)
            if loop_scale > local_scaling:
                rescale3 = local_scaling - loop_scale
                local_scaling = loop_scale
                log_scale[0][log_scale[1]] -= rescale3
                ex = _exp(float(rescale3))
                result *= ex
                abs_result *= ex
                result += loop_result
                abs_result += loop_abs_result
            elif local_scaling > loop_scale:
                rescale4 = loop_scale - local_scaling
                ex2 = _exp(float(rescale4))
                loop_result *= ex2
                loop_abs_result *= ex2
                result += loop_result
                abs_result += loop_abs_result
            else:
                result += loop_result
                abs_result += loop_abs_result
            k = s2
            term = term0
            loop_result = 0.0
            loop_abs_result = 0.0
            loop_scale = saved_loop_scale
            trivial_small_series_check = False
            while True:
                k = (k - 1) & 0xffffffffffffffff
                if k == backstop:
                    break
                term_m1 = term
                ai5 = (aj, 0)
                while not _peq(ai5, (aj, len(aj))):
                    term = _div(term, ai5[0][ai5[1]] + float(k))
                    ai5 = (ai5[0], ai5[1] + 1)
                bi4 = (bj, 0)
                while not _peq(bi4, (bj, len(bj))):
                    if bi4[0][bi4[1]] + float(k) == 0.0:
                        result = _raise_domain_error('boost::math::hypergeometric_pFq<%1%>', 'One of the b values was the negative integer %1%', bi4[0][bi4[1]])
                        return [result, result]
                    term *= bi4[0][bi4[1]] + float(k)
                    bi4 = (bi4[0], bi4[1] + 1)
                term *= _div(float(k + 1), z)
                loop_result += term
                loop_abs_result += abs(term)
                if not trivial_small_series_check and abs(term) < abs(term_m1):
                    trivial_small_series_check = True
                    d2 = 0.0
                    if loop_scale > local_scaling:
                        rescale5 = local_scaling - loop_scale
                        if float(rescale5) < log_min_value():
                            d2 = 1.0
                        else:
                            d2 = abs(_div(term, result * _exp(float(rescale5))))
                    else:
                        rescale6 = loop_scale - local_scaling
                        if float(rescale6) < log_min_value():
                            d2 = 0.0
                        else:
                            d2 = abs(_div(term * _exp(float(rescale6)), result))
                    if d2 < 2.220446049250313e-16:
                        break
                if abs(loop_result) >= upper_limit:
                    loop_result = _div(loop_result, scaling_factor)
                    loop_abs_result = _div(loop_abs_result, scaling_factor)
                    term = _div(term, scaling_factor)
                    loop_scale += log_scaling_factor
                if abs(loop_result) < lower_limit:
                    loop_result *= scaling_factor
                    loop_abs_result *= scaling_factor
                    term *= scaling_factor
                    loop_scale -= log_scaling_factor
                diff = abs(_div(term, loop_result))
                if not (not termination((s2 - k) & 0xffffffffffffffff) and (diff > 2.220446049250313e-16 or abs(term) > abs(term_m1))): break
            loop_abs_result += loop_error_scale * abs(loop_result)
            if loop_scale > local_scaling:
                rescale7 = local_scaling - loop_scale
                local_scaling = loop_scale
                log_scale[0][log_scale[1]] -= rescale7
                ex3 = _exp(float(rescale7))
                result *= ex3
                abs_result *= ex3
                result += loop_result
                abs_result += loop_abs_result
            elif local_scaling > loop_scale:
                rescale8 = loop_scale - local_scaling
                ex4 = _exp(float(rescale8))
                loop_result *= ex4
                loop_abs_result *= ex4
                result += loop_result
                abs_result += loop_abs_result
            else:
                result += loop_result
                abs_result += loop_abs_result
            k = next_backstop
    return [result, abs_result]
class iteration_terminator():
    def __init__(self, i):
        self.m = i
    def __call__(self, v):
        return v >= self.m
def hypergeometric_pFq_checked_series_impl_3(aj, bj, z, log_scale):
    term = iteration_terminator(1000000)
    result = hypergeometric_pFq_checked_series_impl_2(aj, bj, z, term, log_scale)
    if result[1] * _sqrt(2.220446049250313e-16) > abs(result[0]):
        return _raise_evaluation_error('boost::math::hypergeometric_pFq<%1%>', 'Cancellation is so severe that fewer than half the bits in the result are correct, last result was %1%', result[0] * _exp(float(log_scale[0][log_scale[1]])))
    return result[0]
def hypergeometric_1F1_checked_series_impl(a, b, z, log_scale):
    aj = [a]
    bj = [b]
    return hypergeometric_pFq_checked_series_impl_3(aj, bj, z, log_scale)

# names of other modules; imported last because the modules refer to each other
from ...special_functions.detail.hypergeometric_series import log_pochhammer
from ...special_functions.expm1 import expm1
from ...special_functions.gamma import lgamma_4
from ...special_functions.trunc import itrunc_2, lltrunc
from ...tools.precision import log_max_value, log_min_value
