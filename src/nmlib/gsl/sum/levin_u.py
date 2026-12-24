"""Translated from sum/levin_u.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007, 2009 Gerard Jungman, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _fdiv, _i32, _sqrt

def gsl_sum_levin_u_accel(array, array_size, w, sum_accel, abserr):
    return gsl_sum_levin_u_minmax(array, array_size, 0, array_size - 1 & 18446744073709551615, w, sum_accel, abserr)

def gsl_sum_levin_u_minmax(array, array_size, min_terms, max_terms, w, sum_accel, abserr):
    array_b, array_o = array or _N
    size = array_size
    while size > 0 and array_b[array_o + (size - 1)] == 0.0:
        size = size - 1 & 18446744073709551615
    if size == 0:
        sum_accel[0][sum_accel[1]] = 0.0
        abserr[0][abserr[1]] = 0.0
        w.sum_plain = 0.0
        w.terms_used = 0
        return 0
    elif size == 1:
        sum_accel[0][sum_accel[1]] = array_b[array_o]
        abserr[0][abserr[1]] = 0.0
        w.sum_plain = array_b[array_o]
        w.terms_used = 1
        return 0
    else:
        SMALL = 0.01
        nmax = (max_terms if max_terms > array_size else array_size) - 1 & 18446744073709551615
        noise_n = 0.0
        noise_nm1 = 0.0
        trunc_n = 0.0
        trunc_nm1 = 0.0
        actual_trunc_n = 0.0
        actual_trunc_nm1 = 0.0
        result_n = [0.0]
        result_nm1 = 0.0
        variance = 0.0
        better = 0
        before = 0
        converging = 0
        least_trunc = 1.7976931348623157e+308
        least_trunc_noise = 1.7976931348623157e+308
        for n in range(min_terms):
            t = array_b[array_o + n]
            result_nm1 = result_n[0]
            gsl_sum_levin_u_step(t, n, nmax, w, (result_n, 0))
        else:
            n = max(0, min_terms)
        least_trunc_result = result_n[0]
        variance = 0.0
        for i in range(n):
            dn = w.dsum[0][w.dsum[1] + i] * 2.220446049250313e-16 * array_b[array_o + i]
            variance += dn * dn
        noise_n = _sqrt(variance)
        while n <= nmax:
            t = array_b[array_o + n]
            result_nm1 = result_n[0]
            gsl_sum_levin_u_step(t, n, nmax, w, (result_n, 0))
            actual_trunc_nm1 = actual_trunc_n
            actual_trunc_n = abs(result_n[0] - result_nm1)
            trunc_nm1 = trunc_n
            trunc_n = 0.5 * (actual_trunc_n + actual_trunc_nm1)
            noise_nm1 = noise_n
            variance = 0.0
            for i in range(n + 1):
                dn = w.dsum[0][w.dsum[1] + i] * 2.220446049250313e-16 * array_b[array_o + i]
                variance += dn * dn
            noise_n = _sqrt(variance)
            better = 1 if trunc_n < trunc_nm1 or trunc_n < SMALL * abs(result_n[0]) else 0
            converging = 1 if converging or (better and before) else 0
            before = better
            if converging:
                if trunc_n < least_trunc:
                    least_trunc_result = result_n[0]
                    least_trunc = trunc_n
                    least_trunc_noise = noise_n
                if noise_n > trunc_n / 3.0:
                    break
                if trunc_n < 2.220446049250313e-15 * abs(result_n[0]):
                    break
            n += 1
        if converging:
            sum_accel[0][sum_accel[1]] = least_trunc_result
            abserr[0][abserr[1]] = least_trunc if least_trunc > least_trunc_noise else least_trunc_noise
            w.terms_used = n
            return 0
        else:
            sum_accel[0][sum_accel[1]] = result_n[0]
            abserr[0][abserr[1]] = trunc_n if trunc_n > noise_n else noise_n
            w.terms_used = n
            return 0

def gsl_sum_levin_u_step(term, n, nmax, w, sum_accel):
    if n == 0:
        sum_accel[0][sum_accel[1]] = term
        w.sum_plain = term
        w.q_den[0][w.q_den[1]] = 1.0 / term if term else _fdiv(1.0, term)
        w.q_num[0][w.q_num[1]] = 1.0
        w.dq_den[0][w.dq_den[1] + (0 * (nmax + 1) + 0)] = _fdiv(-1.0, term * term)
        w.dq_num[0][w.dq_num[1] + (0 * (nmax + 1) + 0)] = 0.0
        w.dsum[0][w.dsum[1]] = 1.0
        return 0
    else:
        factor = 1.0
        ratio = _fdiv(float(n), n + 1.0)
        w.sum_plain += term
        w.q_den[0][w.q_den[1] + n] = _fdiv(1.0, term * (n + 1.0) * (n + 1.0))
        w.q_num[0][w.q_num[1] + n] = w.sum_plain * w.q_den[0][w.q_den[1] + n]
        for i in range(n):
            w.dq_den[0][w.dq_den[1] + (i * (nmax + 1) + n)] = 0.0
            w.dq_num[0][w.dq_num[1] + (i * (nmax + 1) + n)] = w.q_den[0][w.q_den[1] + n]
        w.dq_den[0][w.dq_den[1] + (n * (nmax + 1) + n)] = -w.q_den[0][w.q_den[1] + n] / term if term else _fdiv(-w.q_den[0][w.q_den[1] + n], term)
        w.dq_num[0][w.dq_num[1] + (n * (nmax + 1) + n)] = w.q_den[0][w.q_den[1] + n] + w.sum_plain * w.dq_den[0][w.dq_den[1] + (n * (nmax + 1) + n)]
        for j in range(_i32(n - 1), 0 - 1, -1):
            c = _fdiv(factor * (j + 1), n + 1)
            factor *= ratio
            w.q_den[0][w.q_den[1] + j] = w.q_den[0][w.q_den[1] + (j + 1)] - c * w.q_den[0][w.q_den[1] + j]
            w.q_num[0][w.q_num[1] + j] = w.q_num[0][w.q_num[1] + (j + 1)] - c * w.q_num[0][w.q_num[1] + j]
            for i in range(n):
                w.dq_den[0][w.dq_den[1] + (i * (nmax + 1) + j)] = w.dq_den[0][w.dq_den[1] + (i * (nmax + 1) + (j + 1))] - c * w.dq_den[0][w.dq_den[1] + (i * (nmax + 1) + j)]
                w.dq_num[0][w.dq_num[1] + (i * (nmax + 1) + j)] = w.dq_num[0][w.dq_num[1] + (i * (nmax + 1) + (j + 1))] - c * w.dq_num[0][w.dq_num[1] + (i * (nmax + 1) + j)]
            w.dq_den[0][w.dq_den[1] + (n * (nmax + 1) + j)] = w.dq_den[0][w.dq_den[1] + (n * (nmax + 1) + (j + 1))]
            w.dq_num[0][w.dq_num[1] + (n * (nmax + 1) + j)] = w.dq_num[0][w.dq_num[1] + (n * (nmax + 1) + (j + 1))]
        result = _fdiv(w.q_num[0][w.q_num[1]], w.q_den[0][w.q_den[1]])
        sum_accel[0][sum_accel[1]] = result
        for i in range(n + 1):
            w.dsum[0][w.dsum[1] + i] = _fdiv(w.dq_num[0][w.dq_num[1] + (i * (nmax + 1) + 0)] - result * w.dq_den[0][w.dq_den[1] + (i * (nmax + 1) + 0)], w.q_den[0][w.q_den[1]])
        return 0
