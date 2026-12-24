"""Translated from sum/levin_utrunc.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 Gerard Jungman, Brian Gough
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _fdiv, _i32, _inf

def gsl_sum_levin_utrunc_accel(array, array_size, w, sum_accel, abserr_trunc):
    return gsl_sum_levin_utrunc_minmax(array, array_size, 0, array_size - 1 & 18446744073709551615, w, sum_accel, abserr_trunc)

def gsl_sum_levin_utrunc_minmax(array, array_size, min_terms, max_terms, w, sum_accel, abserr_trunc):
    array_b, array_o = array or _N
    if array_size == 0:
        sum_accel[0][sum_accel[1]] = 0.0
        abserr_trunc[0][abserr_trunc[1]] = 0.0
        w.sum_plain = 0.0
        w.terms_used = 0
        return 0
    elif array_size == 1:
        sum_accel[0][sum_accel[1]] = array_b[array_o]
        abserr_trunc[0][abserr_trunc[1]] = _inf
        w.sum_plain = array_b[array_o]
        w.terms_used = 1
        return 0
    else:
        SMALL = 0.01
        nmax = (max_terms if max_terms > array_size else array_size) - 1 & 18446744073709551615
        trunc_n = 0.0
        trunc_nm1 = 0.0
        actual_trunc_n = 0.0
        actual_trunc_nm1 = 0.0
        result_n = [0.0]
        result_nm1 = 0.0
        better = 0
        before = 0
        converging = 0
        least_trunc = 1.7976931348623157e+308
        for n in range(min_terms):
            t = array_b[array_o + n]
            result_nm1 = result_n[0]
            gsl_sum_levin_utrunc_step(t, n, w, (result_n, 0))
        else:
            n = max(0, min_terms)
        result_least_trunc = result_n[0]
        while n <= nmax:
            t = array_b[array_o + n]
            result_nm1 = result_n[0]
            gsl_sum_levin_utrunc_step(t, n, w, (result_n, 0))
            actual_trunc_nm1 = actual_trunc_n
            actual_trunc_n = abs(result_n[0] - result_nm1)
            trunc_nm1 = trunc_n
            trunc_n = 0.5 * (actual_trunc_n + actual_trunc_nm1)
            better = 1 if trunc_n < trunc_nm1 or trunc_n < SMALL * abs(result_n[0]) else 0
            converging = 1 if converging or (better and before) else 0
            before = better
            if converging:
                if trunc_n < least_trunc:
                    least_trunc = trunc_n
                    result_least_trunc = result_n[0]
                if abs(trunc_n / result_n[0] if result_n[0] else _fdiv(trunc_n, result_n[0])) < 2.220446049250313e-15:
                    break
            n += 1
        if converging:
            sum_accel[0][sum_accel[1]] = result_least_trunc
            abserr_trunc[0][abserr_trunc[1]] = least_trunc
            w.terms_used = n
            return 0
        else:
            sum_accel[0][sum_accel[1]] = result_n[0]
            abserr_trunc[0][abserr_trunc[1]] = trunc_n
            w.terms_used = n
            return 0

def gsl_sum_levin_utrunc_step(term, n, w, sum_accel):
    if term == 0.0:
        return 12
    elif n == 0:
        sum_accel[0][sum_accel[1]] = term
        w.sum_plain = term
        w.q_den[0][w.q_den[1]] = 1.0 / term if term else _fdiv(1.0, term)
        w.q_num[0][w.q_num[1]] = 1.0
        return 0
    else:
        factor = 1.0
        ratio = _fdiv(float(n), n + 1.0)
        w.sum_plain += term
        w.q_den[0][w.q_den[1] + n] = _fdiv(1.0, term * (n + 1.0) * (n + 1.0))
        w.q_num[0][w.q_num[1] + n] = w.sum_plain * w.q_den[0][w.q_den[1] + n]
        for j in range(_i32(n - 1), 0 - 1, -1):
            c = _fdiv(factor * (j + 1), n + 1)
            factor *= ratio
            w.q_den[0][w.q_den[1] + j] = w.q_den[0][w.q_den[1] + (j + 1)] - c * w.q_den[0][w.q_den[1] + j]
            w.q_num[0][w.q_num[1] + j] = w.q_num[0][w.q_num[1] + (j + 1)] - c * w.q_num[0][w.q_num[1] + j]
        sum_accel[0][sum_accel[1]] = _fdiv(w.q_num[0][w.q_num[1]], w.q_den[0][w.q_den[1]])
        return 0
