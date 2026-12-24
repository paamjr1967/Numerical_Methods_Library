"""Translated from statistics/Qn.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _fdiv, _i64, _idiv, _nan

def gsl_stats_Qn0_from_sorted_data(sorted_data, stride, n, work, work_int):
    sorted_data_b, sorted_data_o = sorted_data or _N
    work_b, work_o = work or _N
    work_int_b, work_int_o = work_int or _N
    ni = n
    a_srt = (work_b, work_o + n)
    a_cand = (work_b, work_o + 2 * n)
    left = (work_int_b, work_int_o)
    left_b, left_o = left or _N
    right = (work_int_b, work_int_o + n)
    right_b, right_o = right or _N
    p = (work_int_b, work_int_o + 2 * n)
    p_b, p_o = p or _N
    q = (work_int_b, work_int_o + 3 * n)
    q_b, q_o = q or _N
    weight = (work_int_b, work_int_o + 4 * n)
    weight_b, weight_o = weight or _N
    trial = 0.0
    found = 0
    if n < 2:
        return 0.0
    h = n // 2 + 1
    k = _idiv(h * (h - 1), 2)
    for i in range(ni):
        left_b[left_o + i] = ni - i + 1
        right_b[right_o + i] = ni if i <= h else ni - (i - h)
    nl = (n * (n + 1) & 18446744073709551615) // 2
    nr = _i64(n * n)
    knew = k + nl
    while not found and nr - nl > ni:
        j = 0
        for i in range(1, ni):
            if left_b[left_o + i] <= right_b[right_o + i]:
                weight_b[weight_o + j] = right_b[right_o + i] - left_b[left_o + i] + 1
                jh = left_b[left_o + i] + _idiv(weight_b[weight_o + j], 2)
                work_b[work_o + j] = sorted_data_b[sorted_data_o + i * stride] - sorted_data_b[sorted_data_o + (ni - jh) * stride]
                j += 1
        trial = Qn_whimed(work, weight, j, a_cand, a_srt, p)
        j = 0
        for i in range(ni - 1, 0 - 1, -1):
            while j < ni and sorted_data_b[sorted_data_o + i * stride] - sorted_data_b[sorted_data_o + (ni - j - 1) * stride] < trial:
                j += 1
            p_b[p_o + i] = j
        j = ni + 1
        for i in range(ni):
            while sorted_data_b[sorted_data_o + i * stride] - sorted_data_b[sorted_data_o + (ni - j + 1) * stride] > trial:
                j -= 1
            q_b[q_o + i] = j
        sump = 0
        sumq = 0
        for i in range(ni):
            sump += p_b[p_o + i]
            sumq += q_b[q_o + i] - 1
        if knew <= sump:
            for i in range(ni):
                right_b[right_o + i] = p_b[p_o + i]
            nr = sump
        elif knew > sumq:
            for i in range(ni):
                left_b[left_o + i] = q_b[q_o + i]
            nl = sumq
        else:
            found = 1
    if found:
        return trial
    else:
        j = 0
        for i in range(1, ni):
            jj = left_b[left_o + i]
            while jj <= right_b[right_o + i]:
                work_b[work_o + j] = sorted_data_b[sorted_data_o + i * stride] - sorted_data_b[sorted_data_o + (ni - jj) * stride]
                j += 1
                jj += 1
        knew -= nl + 1
        gsl_sort(work, 1, j)
        return work_b[work_o + knew]

def gsl_stats_Qn_from_sorted_data(sorted_data, stride, n, work, work_int):
    scale = 2.21914
    dn = 1.0
    if n == 0:
        return _nan
    Qn0 = gsl_stats_Qn0_from_sorted_data(sorted_data, stride, n, work, work_int)
    if n <= 12:
        if n == 2:
            dn = 0.399356
        elif n == 3:
            dn = 0.99365
        elif n == 4:
            dn = 0.51321
        elif n == 5:
            dn = 0.84401
        elif n == 6:
            dn = 0.6122
        elif n == 7:
            dn = 0.85877
        elif n == 8:
            dn = 0.66993
        elif n == 9:
            dn = 0.87344
        elif n == 10:
            dn = 0.72014
        elif n == 11:
            dn = 0.88906
        elif n == 12:
            dn = 0.75743
    else:
        if n % 2 == 1:
            dn = 1.60188 + ((-2.1284 - (5.172 / n if n else _fdiv(5.172, n))) / n if n else _fdiv(-2.1284 - (5.172 / n if n else _fdiv(5.172, n)), n))
        else:
            dn = 3.67561 + ((1.9654 + ((6.987 - (77.0 / n if n else _fdiv(77.0, n))) / n if n else _fdiv(6.987 - (77.0 / n if n else _fdiv(77.0, n)), n))) / n if n else _fdiv(1.9654 + ((6.987 - (77.0 / n if n else _fdiv(77.0, n))) / n if n else _fdiv(6.987 - (77.0 / n if n else _fdiv(77.0, n)), n)), n))
        dn = _fdiv(1.0, _fdiv(dn, float(n)) + 1.0)
    Qn = scale * dn * Qn0
    return Qn

def Qn_whimed(a, w, n, a_cand, a_srt, w_cand):
    a_b, a_o = a or _N
    w_b, w_o = w or _N
    a_cand_b, a_cand_o = a_cand or _N
    a_srt_b, a_srt_o = a_srt or _N
    w_cand_b, w_cand_o = w_cand or _N
    w_tot = 0
    for i in range(n):
        w_tot += w_b[w_o + i]
    wrest = 0
    while True:
        for i in range(n):
            a_srt_b[a_srt_o + i] = a_b[a_o + i]
        n2 = _idiv(n, 2)
        gsl_sort(a_srt, 1, n)
        trial = a_srt_b[a_srt_o + n2]
        wleft = 0
        wmid = 0
        wright = 0
        for i in range(n):
            if a_b[a_o + i] < trial:
                wleft += w_b[w_o + i]
            elif a_b[a_o + i] > trial:
                wright += w_b[w_o + i]
            else:
                wmid += w_b[w_o + i]
        kcand = 0
        if 2 * (wrest + wleft) > w_tot:
            for i in range(n):
                if a_b[a_o + i] < trial:
                    a_cand_b[a_cand_o + kcand] = a_b[a_o + i]
                    w_cand_b[w_cand_o + kcand] = w_b[w_o + i]
                    kcand += 1
        elif 2 * (wrest + wleft + wmid) <= w_tot:
            for i in range(n):
                if a_b[a_o + i] > trial:
                    a_cand_b[a_cand_o + kcand] = a_b[a_o + i]
                    w_cand_b[w_cand_o + kcand] = w_b[w_o + i]
                    kcand += 1
            wrest += wleft + wmid
        else:
            return trial
        n = kcand
        for i in range(n):
            a_b[a_o + i] = a_cand_b[a_cand_o + i]
            w_b[w_o + i] = w_cand_b[w_cand_o + i]

def gsl_stats_int_Qn0_from_sorted_data(sorted_data, stride, n, work, work_int):
    sorted_data_b, sorted_data_o = sorted_data or _N
    work_b, work_o = work or _N
    work_int_b, work_int_o = work_int or _N
    ni = n
    a_srt = (work_b, work_o + n)
    a_cand = (work_b, work_o + 2 * n)
    left = (work_int_b, work_int_o)
    left_b, left_o = left or _N
    right = (work_int_b, work_int_o + n)
    right_b, right_o = right or _N
    p = (work_int_b, work_int_o + 2 * n)
    p_b, p_o = p or _N
    q = (work_int_b, work_int_o + 3 * n)
    q_b, q_o = q or _N
    weight = (work_int_b, work_int_o + 4 * n)
    weight_b, weight_o = weight or _N
    trial = 0
    found = 0
    if n < 2:
        return 0
    h = n // 2 + 1
    k = _idiv(h * (h - 1), 2)
    for i in range(ni):
        left_b[left_o + i] = ni - i + 1
        right_b[right_o + i] = ni if i <= h else ni - (i - h)
    nl = (n * (n + 1) & 18446744073709551615) // 2
    nr = _i64(n * n)
    knew = k + nl
    while not found and nr - nl > ni:
        j = 0
        for i in range(1, ni):
            if left_b[left_o + i] <= right_b[right_o + i]:
                weight_b[weight_o + j] = right_b[right_o + i] - left_b[left_o + i] + 1
                jh = left_b[left_o + i] + _idiv(weight_b[weight_o + j], 2)
                work_b[work_o + j] = sorted_data_b[sorted_data_o + i * stride] - sorted_data_b[sorted_data_o + (ni - jh) * stride]
                j += 1
        trial = Qn_int_whimed(work, weight, j, a_cand, a_srt, p)
        j = 0
        for i in range(ni - 1, 0 - 1, -1):
            while j < ni and float(sorted_data_b[sorted_data_o + i * stride] - sorted_data_b[sorted_data_o + (ni - j - 1) * stride]) < trial:
                j += 1
            p_b[p_o + i] = j
        j = ni + 1
        for i in range(ni):
            while float(sorted_data_b[sorted_data_o + i * stride] - sorted_data_b[sorted_data_o + (ni - j + 1) * stride]) > trial:
                j -= 1
            q_b[q_o + i] = j
        sump = 0
        sumq = 0
        for i in range(ni):
            sump += p_b[p_o + i]
            sumq += q_b[q_o + i] - 1
        if knew <= sump:
            for i in range(ni):
                right_b[right_o + i] = p_b[p_o + i]
            nr = sump
        elif knew > sumq:
            for i in range(ni):
                left_b[left_o + i] = q_b[q_o + i]
            nl = sumq
        else:
            found = 1
    if found:
        return trial
    else:
        j = 0
        for i in range(1, ni):
            jj = left_b[left_o + i]
            while jj <= right_b[right_o + i]:
                work_b[work_o + j] = sorted_data_b[sorted_data_o + i * stride] - sorted_data_b[sorted_data_o + (ni - jj) * stride]
                j += 1
                jj += 1
        knew -= nl + 1
        gsl_sort_int(work, 1, j)
        return work_b[work_o + knew]

def gsl_stats_int_Qn_from_sorted_data(sorted_data, stride, n, work, work_int):
    scale = 2.21914
    dn = 1.0
    if n == 0:
        return _nan
    Qn0 = float(gsl_stats_int_Qn0_from_sorted_data(sorted_data, stride, n, work, work_int))
    if n <= 12:
        if n == 2:
            dn = 0.399356
        elif n == 3:
            dn = 0.99365
        elif n == 4:
            dn = 0.51321
        elif n == 5:
            dn = 0.84401
        elif n == 6:
            dn = 0.6122
        elif n == 7:
            dn = 0.85877
        elif n == 8:
            dn = 0.66993
        elif n == 9:
            dn = 0.87344
        elif n == 10:
            dn = 0.72014
        elif n == 11:
            dn = 0.88906
        elif n == 12:
            dn = 0.75743
    else:
        if n % 2 == 1:
            dn = 1.60188 + ((-2.1284 - (5.172 / n if n else _fdiv(5.172, n))) / n if n else _fdiv(-2.1284 - (5.172 / n if n else _fdiv(5.172, n)), n))
        else:
            dn = 3.67561 + ((1.9654 + ((6.987 - (77.0 / n if n else _fdiv(77.0, n))) / n if n else _fdiv(6.987 - (77.0 / n if n else _fdiv(77.0, n)), n))) / n if n else _fdiv(1.9654 + ((6.987 - (77.0 / n if n else _fdiv(77.0, n))) / n if n else _fdiv(6.987 - (77.0 / n if n else _fdiv(77.0, n)), n)), n))
        dn = _fdiv(1.0, _fdiv(dn, float(n)) + 1.0)
    Qn = scale * dn * Qn0
    return Qn

def Qn_int_whimed(a, w, n, a_cand, a_srt, w_cand):
    a_b, a_o = a or _N
    w_b, w_o = w or _N
    a_cand_b, a_cand_o = a_cand or _N
    a_srt_b, a_srt_o = a_srt or _N
    w_cand_b, w_cand_o = w_cand or _N
    w_tot = 0
    for i in range(n):
        w_tot += w_b[w_o + i]
    wrest = 0
    while True:
        for i in range(n):
            a_srt_b[a_srt_o + i] = a_b[a_o + i]
        n2 = _idiv(n, 2)
        gsl_sort_int(a_srt, 1, n)
        trial = a_srt_b[a_srt_o + n2]
        wleft = 0
        wmid = 0
        wright = 0
        for i in range(n):
            if a_b[a_o + i] < trial:
                wleft += w_b[w_o + i]
            elif a_b[a_o + i] > trial:
                wright += w_b[w_o + i]
            else:
                wmid += w_b[w_o + i]
        kcand = 0
        if 2 * (wrest + wleft) > w_tot:
            for i in range(n):
                if a_b[a_o + i] < trial:
                    a_cand_b[a_cand_o + kcand] = a_b[a_o + i]
                    w_cand_b[w_cand_o + kcand] = w_b[w_o + i]
                    kcand += 1
        elif 2 * (wrest + wleft + wmid) <= w_tot:
            for i in range(n):
                if a_b[a_o + i] > trial:
                    a_cand_b[a_cand_o + kcand] = a_b[a_o + i]
                    w_cand_b[w_cand_o + kcand] = w_b[w_o + i]
                    kcand += 1
            wrest += wleft + wmid
        else:
            return trial
        n = kcand
        for i in range(n):
            a_b[a_o + i] = a_cand_b[a_cand_o + i]
            w_b[w_o + i] = w_cand_b[w_cand_o + i]
from ..sort.sortvec import gsl_sort, gsl_sort_int
