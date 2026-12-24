"""Translated from statistics/Sn.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _fdiv, _i32, _idiv, _imod, _int, _nan

def gsl_stats_Sn0_from_sorted_data(sorted_data, stride, n, work):
    sorted_data_b, sorted_data_o = sorted_data or _N
    work_b, work_o = work or _N
    np1_2 = (n + 1) // 2
    if n == 0:
        return 0.0
    work_b[work_o] = sorted_data_b[sorted_data_o + n // 2 * stride] - sorted_data_b[sorted_data_o]
    for i in range(2, np1_2 + 1):
        nA = i - 1
        nB = _i32(n - i)
        diff = nB - nA
        leftB = 1
        leftA = leftB
        rightB = nB
        rightA = rightB
        Amin = _idiv(diff, 2) + 1
        Amax = _idiv(diff, 2) + nA
        while leftA < rightA:
            length = rightA - leftA + 1
            even = 1 - _imod(length, 2)
            half = _idiv(length - 1, 2)
            tryA = leftA + half
            tryB = leftB + half
            if tryA < Amin:
                rightB = tryB
                leftA = tryA + even
            elif tryA > Amax:
                rightA = tryA
                leftB = tryB + even
            else:
                medA = sorted_data_b[sorted_data_o + (i - 1) * stride] - sorted_data_b[sorted_data_o + (i - tryA + Amin - 2) * stride]
                medB = sorted_data_b[sorted_data_o + (tryB + i - 1) * stride] - sorted_data_b[sorted_data_o + (i - 1) * stride]
                if medA >= medB:
                    rightA = tryA
                    leftB = tryB + even
                else:
                    rightB = tryB
                    leftA = tryA + even
        if leftA > Amax:
            work_b[work_o + (i - 1)] = sorted_data_b[sorted_data_o + (leftB + i - 1) * stride] - sorted_data_b[sorted_data_o + (i - 1) * stride]
        else:
            medA = sorted_data_b[sorted_data_o + (i - 1) * stride] - sorted_data_b[sorted_data_o + (i - leftA + Amin - 2) * stride]
            medB = sorted_data_b[sorted_data_o + (leftB + i - 1) * stride] - sorted_data_b[sorted_data_o + (i - 1) * stride]
            work_b[work_o + (i - 1)] = medA if medA < medB else medB
    for i in range(np1_2 + 1, n - 1 + 1):
        nA = _i32(n - i)
        nB = i - 1
        diff = nB - nA
        leftB = 1
        leftA = leftB
        rightB = nB
        rightA = rightB
        Amin = _idiv(diff, 2) + 1
        Amax = _idiv(diff, 2) + nA
        while leftA < rightA:
            length = rightA - leftA + 1
            even = 1 - _imod(length, 2)
            half = _idiv(length - 1, 2)
            tryA = leftA + half
            tryB = leftB + half
            if tryA < Amin:
                rightB = tryB
                leftA = tryA + even
            elif tryA > Amax:
                rightA = tryA
                leftB = tryB + even
            else:
                medA = sorted_data_b[sorted_data_o + (i + tryA - Amin) * stride] - sorted_data_b[sorted_data_o + (i - 1) * stride]
                medB = sorted_data_b[sorted_data_o + (i - 1) * stride] - sorted_data_b[sorted_data_o + (i - tryB - 1) * stride]
                if medA >= medB:
                    rightA = tryA
                    leftB = tryB + even
                else:
                    rightB = tryB
                    leftA = tryA + even
        if leftA > Amax:
            work_b[work_o + (i - 1)] = sorted_data_b[sorted_data_o + (i - 1) * stride] - sorted_data_b[sorted_data_o + (i - leftB - 1) * stride]
        else:
            medA = sorted_data_b[sorted_data_o + (i + leftA - Amin) * stride] - sorted_data_b[sorted_data_o + (i - 1) * stride]
            medB = sorted_data_b[sorted_data_o + (i - 1) * stride] - sorted_data_b[sorted_data_o + (i - leftB - 1) * stride]
            work_b[work_o + (i - 1)] = medA if medA < medB else medB
    work_b[work_o + (n - 1)] = sorted_data_b[sorted_data_o + (n - 1) * stride] - sorted_data_b[sorted_data_o + (np1_2 - 1) * stride]
    gsl_sort(work, 1, n)
    return work_b[work_o + (np1_2 - 1)]

def gsl_stats_Sn_from_sorted_data(sorted_data, stride, n, work):
    scale = 1.1926
    cn = 1.0
    if n == 0:
        return _nan
    Sn0 = gsl_stats_Sn0_from_sorted_data(sorted_data, stride, n, work)
    if n <= 9:
        if n == 2:
            cn = 0.743
        elif n == 3:
            cn = 1.851
        elif n == 4:
            cn = 0.954
        elif n == 5:
            cn = 1.351
        elif n == 6:
            cn = 0.993
        elif n == 7:
            cn = 1.198
        elif n == 8:
            cn = 1.005
        elif n == 9:
            cn = 1.131
    elif n % 2 == 1:
        cn = _fdiv(float(n), n - 0.9)
    Sn = scale * cn * Sn0
    return Sn

def gsl_stats_int_Sn0_from_sorted_data(sorted_data, stride, n, work):
    sorted_data_b, sorted_data_o = sorted_data or _N
    work_b, work_o = work or _N
    np1_2 = (n + 1) // 2
    if n == 0:
        return 0
    work_b[work_o] = sorted_data_b[sorted_data_o + n // 2 * stride] - sorted_data_b[sorted_data_o]
    for i in range(2, np1_2 + 1):
        nA = i - 1
        nB = _i32(n - i)
        diff = nB - nA
        leftB = 1
        leftA = leftB
        rightB = nB
        rightA = rightB
        Amin = _idiv(diff, 2) + 1
        Amax = _idiv(diff, 2) + nA
        while leftA < rightA:
            length = rightA - leftA + 1
            even = 1 - _imod(length, 2)
            half = _idiv(length - 1, 2)
            tryA = leftA + half
            tryB = leftB + half
            if tryA < Amin:
                rightB = tryB
                leftA = tryA + even
            elif tryA > Amax:
                rightA = tryA
                leftB = tryB + even
            else:
                medA = float(sorted_data_b[sorted_data_o + (i - 1) * stride] - sorted_data_b[sorted_data_o + (i - tryA + Amin - 2) * stride])
                medB = float(sorted_data_b[sorted_data_o + (tryB + i - 1) * stride] - sorted_data_b[sorted_data_o + (i - 1) * stride])
                if medA >= medB:
                    rightA = tryA
                    leftB = tryB + even
                else:
                    rightB = tryB
                    leftA = tryA + even
        if leftA > Amax:
            work_b[work_o + (i - 1)] = sorted_data_b[sorted_data_o + (leftB + i - 1) * stride] - sorted_data_b[sorted_data_o + (i - 1) * stride]
        else:
            medA = float(sorted_data_b[sorted_data_o + (i - 1) * stride] - sorted_data_b[sorted_data_o + (i - leftA + Amin - 2) * stride])
            medB = float(sorted_data_b[sorted_data_o + (leftB + i - 1) * stride] - sorted_data_b[sorted_data_o + (i - 1) * stride])
            work_b[work_o + (i - 1)] = _int(medA if medA < medB else medB)
    for i in range(np1_2 + 1, n - 1 + 1):
        nA = _i32(n - i)
        nB = i - 1
        diff = nB - nA
        leftB = 1
        leftA = leftB
        rightB = nB
        rightA = rightB
        Amin = _idiv(diff, 2) + 1
        Amax = _idiv(diff, 2) + nA
        while leftA < rightA:
            length = rightA - leftA + 1
            even = 1 - _imod(length, 2)
            half = _idiv(length - 1, 2)
            tryA = leftA + half
            tryB = leftB + half
            if tryA < Amin:
                rightB = tryB
                leftA = tryA + even
            elif tryA > Amax:
                rightA = tryA
                leftB = tryB + even
            else:
                medA = float(sorted_data_b[sorted_data_o + (i + tryA - Amin) * stride] - sorted_data_b[sorted_data_o + (i - 1) * stride])
                medB = float(sorted_data_b[sorted_data_o + (i - 1) * stride] - sorted_data_b[sorted_data_o + (i - tryB - 1) * stride])
                if medA >= medB:
                    rightA = tryA
                    leftB = tryB + even
                else:
                    rightB = tryB
                    leftA = tryA + even
        if leftA > Amax:
            work_b[work_o + (i - 1)] = sorted_data_b[sorted_data_o + (i - 1) * stride] - sorted_data_b[sorted_data_o + (i - leftB - 1) * stride]
        else:
            medA = float(sorted_data_b[sorted_data_o + (i + leftA - Amin) * stride] - sorted_data_b[sorted_data_o + (i - 1) * stride])
            medB = float(sorted_data_b[sorted_data_o + (i - 1) * stride] - sorted_data_b[sorted_data_o + (i - leftB - 1) * stride])
            work_b[work_o + (i - 1)] = _int(medA if medA < medB else medB)
    work_b[work_o + (n - 1)] = sorted_data_b[sorted_data_o + (n - 1) * stride] - sorted_data_b[sorted_data_o + (np1_2 - 1) * stride]
    gsl_sort_int(work, 1, n)
    return work_b[work_o + (np1_2 - 1)]

def gsl_stats_int_Sn_from_sorted_data(sorted_data, stride, n, work):
    scale = 1.1926
    cn = 1.0
    if n == 0:
        return _nan
    Sn0 = float(gsl_stats_int_Sn0_from_sorted_data(sorted_data, stride, n, work))
    if n <= 9:
        if n == 2:
            cn = 0.743
        elif n == 3:
            cn = 1.851
        elif n == 4:
            cn = 0.954
        elif n == 5:
            cn = 1.351
        elif n == 6:
            cn = 0.993
        elif n == 7:
            cn = 1.198
        elif n == 8:
            cn = 1.005
        elif n == 9:
            cn = 1.131
    elif n % 2 == 1:
        cn = _fdiv(float(n), n - 0.9)
    Sn = scale * cn * Sn0
    return Sn
from ..sort.sortvec import gsl_sort, gsl_sort_int
