"""Translated from specfunc/alf_P.c of the GNU Scientific Library 2.9.
Copyright (C) 2009-2026 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _fdiv, _setb, _sqrt

def alf_header(array, nlm, lmax, mmax):
    hdr = (array[0], array[1] + nlm)
    hdr_b, hdr_o = hdr or _N
    if (hdr_b[hdr_o] == 1196640321.0 and hdr_b[hdr_o + 1] == float(lmax)) and hdr_b[hdr_o + 2] == float(mmax):
        return hdr
    return None

def alf_scale_state(e, f1, f2, tz, tn):
    if e < -1000:
        f1[0][f1[1]] = gsl_ldexp(1.0, -1000)
        f2[0][f2[1]] = gsl_ldexp(1.0, e + 1000)
    elif e > 1000:
        f1[0][f1[1]] = gsl_ldexp(1.0, 1000)
        f2[0][f2[1]] = gsl_ldexp(1.0, e - 1000)
    else:
        f1[0][f1[1]] = gsl_ldexp(1.0, e)
        f2[0][f2[1]] = 1.0
    tz[0][tz[1]] = gsl_ldexp(1.0, -1022 - e)
    tn[0][tn[1]] = gsl_ldexp(1.0, -1000 - e)

def alf_P_column(lmax, m, x, pmm, e, cm, al, ptr):
    ptr_b, ptr_o = ptr or _N
    if e == 0:
        ptr_b[ptr_o + m] = pmm
        if m == lmax:
            return
        prev = pmm
        cur = cm * x * pmm
        ptr_b[ptr_o + (m + 1)] = cur
        l = m + 1
    else:
        f1 = [0.0]
        f2 = [0.0]
        tz = [0.0]
        tn = [0.0]
        alf_scale_state(e, (f1, 0), (f2, 0), (tz, 0), (tn, 0))
        ptr_b[ptr_o + m] = 0.0 if abs(pmm) < tz[0] else pmm * f1[0] * f2[0]
        if m == lmax:
            return
        prev = pmm
        cur = cm * x * pmm
        l = m + 1
        while abs(prev) < tn[0] or abs(cur) < tn[0]:
            ptr_b[ptr_o + l] = 0.0 if abs(cur) < tz[0] else cur * f1[0] * f2[0]
            if l + 2 > lmax:
                if l < lmax:
                    next = al[0][al[1]] * x * cur + al[0][al[1] + 1] * prev
                    ptr_b[ptr_o + (l + 1)] = 0.0 if abs(next) < tz[0] else next * f1[0] * f2[0]
                return
            prev = al[0][al[1]] * x * cur + al[0][al[1] + 1] * prev
            cur = al[0][al[1] + 2] * x * prev + al[0][al[1] + 3] * cur
            ptr_b[ptr_o + (l + 1)] = 0.0 if abs(prev) < tz[0] else prev * f1[0] * f2[0]
            al = (al[0], al[1] + 4)
            l = l + 2
            if abs(cur) > 4.149515568880993e+180:
                prev *= 2.409919865102884e-181
                cur *= 2.409919865102884e-181
                e += 600
                alf_scale_state(e, (f1, 0), (f2, 0), (tz, 0), (tn, 0))
        prev = prev * f1[0] * f2[0]
        cur = cur * f1[0] * f2[0]
        ptr_b[ptr_o + l] = cur
    l += 1
    while l < lmax:
        prev = al[0][al[1]] * x * cur + al[0][al[1] + 1] * prev
        cur = al[0][al[1] + 2] * x * prev + al[0][al[1] + 3] * cur
        ptr_b[ptr_o + l] = prev
        ptr_b[ptr_o + (l + 1)] = cur
        al = (al[0], al[1] + 4)
        l = l + 2
    if l == lmax:
        ptr_b[ptr_o + l] = al[0][al[1]] * x * cur + al[0][al[1] + 1] * prev

def alf_dx_column(lmax, m, x, pmm, dpmm, d2pmm, e, cm, al, ptr, dptr, d2ptr):
    ptr_b, ptr_o = ptr or _N
    dptr_b, dptr_o = dptr or _N
    d2ptr_b, d2ptr_o = d2ptr or _N
    prev = pmm
    dprev = dpmm
    d2prev = d2pmm
    f1 = [1.0]
    f2 = [1.0]
    tz = [0.0]
    tn = [0.0]
    if e != 0:
        alf_scale_state(e, (f1, 0), (f2, 0), (tz, 0), (tn, 0))
    ptr_b[ptr_o + m] = pmm if e == 0 else 0.0 if abs(pmm) < tz[0] else pmm * f1[0] * f2[0]
    dptr_b[dptr_o + m] = dpmm if e == 0 else 0.0 if abs(dpmm) < tz[0] else dpmm * f1[0] * f2[0]
    if d2ptr is not None:
        d2ptr_b[d2ptr_o + m] = d2pmm if e == 0 else 0.0 if abs(d2pmm) < tz[0] else d2pmm * f1[0] * f2[0]
    if m == lmax:
        return
    cur = cm * x * prev
    dcur = cm * (prev + x * dprev)
    d2cur = cm * (2.0 * dprev + x * d2prev)
    l = m + 1
    if e == 0:
        ptr_b[ptr_o + l] = cur
        dptr_b[dptr_o + l] = dcur
        if d2ptr is not None:
            d2ptr_b[d2ptr_o + l] = d2cur
    else:
        while abs(prev) < tn[0] or abs(cur) < tn[0]:
            ptr_b[ptr_o + l] = 0.0 if abs(cur) < tz[0] else cur * f1[0] * f2[0]
            dptr_b[dptr_o + l] = 0.0 if abs(dcur) < tz[0] else dcur * f1[0] * f2[0]
            if d2ptr is not None:
                d2ptr_b[d2ptr_o + l] = 0.0 if abs(d2cur) < tz[0] else d2cur * f1[0] * f2[0]
            if l + 2 > lmax:
                if l < lmax:
                    next = al[0][al[1]] * x * cur + al[0][al[1] + 1] * prev
                    dnext = al[0][al[1]] * (x * dcur + cur) + al[0][al[1] + 1] * dprev
                    d2next = al[0][al[1]] * (x * d2cur + 2.0 * dcur) + al[0][al[1] + 1] * d2prev
                    ptr_b[ptr_o + (l + 1)] = 0.0 if abs(next) < tz[0] else next * f1[0] * f2[0]
                    dptr_b[dptr_o + (l + 1)] = 0.0 if abs(dnext) < tz[0] else dnext * f1[0] * f2[0]
                    if d2ptr is not None:
                        d2ptr_b[d2ptr_o + (l + 1)] = 0.0 if abs(d2next) < tz[0] else d2next * f1[0] * f2[0]
                return
            prev = al[0][al[1]] * x * cur + al[0][al[1] + 1] * prev
            dprev = al[0][al[1]] * (x * dcur + cur) + al[0][al[1] + 1] * dprev
            d2prev = al[0][al[1]] * (x * d2cur + 2.0 * dcur) + al[0][al[1] + 1] * d2prev
            cur = al[0][al[1] + 2] * x * prev + al[0][al[1] + 3] * cur
            dcur = al[0][al[1] + 2] * (x * dprev + prev) + al[0][al[1] + 3] * dcur
            d2cur = al[0][al[1] + 2] * (x * d2prev + 2.0 * dprev) + al[0][al[1] + 3] * d2cur
            ptr_b[ptr_o + (l + 1)] = 0.0 if abs(prev) < tz[0] else prev * f1[0] * f2[0]
            dptr_b[dptr_o + (l + 1)] = 0.0 if abs(dprev) < tz[0] else dprev * f1[0] * f2[0]
            if d2ptr is not None:
                d2ptr_b[d2ptr_o + (l + 1)] = 0.0 if abs(d2prev) < tz[0] else d2prev * f1[0] * f2[0]
            al = (al[0], al[1] + 4)
            l = l + 2
            if abs(cur) > 4.149515568880993e+180:
                prev *= 2.409919865102884e-181
                cur *= 2.409919865102884e-181
                dprev *= 2.409919865102884e-181
                dcur *= 2.409919865102884e-181
                d2prev *= 2.409919865102884e-181
                d2cur *= 2.409919865102884e-181
                e += 600
                alf_scale_state(e, (f1, 0), (f2, 0), (tz, 0), (tn, 0))
        prev = prev * f1[0] * f2[0]
        cur = cur * f1[0] * f2[0]
        dprev = dprev * f1[0] * f2[0]
        dcur = dcur * f1[0] * f2[0]
        d2prev = d2prev * f1[0] * f2[0]
        d2cur = d2cur * f1[0] * f2[0]
        ptr_b[ptr_o + l] = cur
        dptr_b[dptr_o + l] = dcur
        if d2ptr is not None:
            d2ptr_b[d2ptr_o + l] = d2cur
    if d2ptr is not None:
        l += 1
        while l < lmax:
            prev = al[0][al[1]] * x * cur + al[0][al[1] + 1] * prev
            dprev = al[0][al[1]] * (x * dcur + cur) + al[0][al[1] + 1] * dprev
            d2prev = al[0][al[1]] * (x * d2cur + 2.0 * dcur) + al[0][al[1] + 1] * d2prev
            cur = al[0][al[1] + 2] * x * prev + al[0][al[1] + 3] * cur
            dcur = al[0][al[1] + 2] * (x * dprev + prev) + al[0][al[1] + 3] * dcur
            d2cur = al[0][al[1] + 2] * (x * d2prev + 2.0 * dprev) + al[0][al[1] + 3] * d2cur
            ptr_b[ptr_o + l] = prev
            ptr_b[ptr_o + (l + 1)] = cur
            dptr_b[dptr_o + l] = dprev
            dptr_b[dptr_o + (l + 1)] = dcur
            d2ptr_b[d2ptr_o + l] = d2prev
            d2ptr_b[d2ptr_o + (l + 1)] = d2cur
            al = (al[0], al[1] + 4)
            l = l + 2
        if l == lmax:
            ptr_b[ptr_o + l] = al[0][al[1]] * x * cur + al[0][al[1] + 1] * prev
            dptr_b[dptr_o + l] = al[0][al[1]] * (x * dcur + cur) + al[0][al[1] + 1] * dprev
            d2ptr_b[d2ptr_o + l] = al[0][al[1]] * (x * d2cur + 2.0 * dcur) + al[0][al[1] + 1] * d2prev
    else:
        l += 1
        while l < lmax:
            prev = al[0][al[1]] * x * cur + al[0][al[1] + 1] * prev
            dprev = al[0][al[1]] * (x * dcur + cur) + al[0][al[1] + 1] * dprev
            cur = al[0][al[1] + 2] * x * prev + al[0][al[1] + 3] * cur
            dcur = al[0][al[1] + 2] * (x * dprev + prev) + al[0][al[1] + 3] * dcur
            ptr_b[ptr_o + l] = prev
            ptr_b[ptr_o + (l + 1)] = cur
            dptr_b[dptr_o + l] = dprev
            dptr_b[dptr_o + (l + 1)] = dcur
            al = (al[0], al[1] + 4)
            l = l + 2
        if l == lmax:
            ptr_b[ptr_o + l] = al[0][al[1]] * x * cur + al[0][al[1] + 1] * prev
            dptr_b[dptr_o + l] = al[0][al[1]] * (x * dcur + cur) + al[0][al[1] + 1] * dprev

def alf_vsh_column(lmax, m, x, usq, pmm, dpmm, e, cm, al, ptr, dptr):
    ptr_b, ptr_o = ptr or _N
    dptr_b, dptr_o = dptr or _N
    prev = pmm
    dprev = dpmm
    if e == 0:
        ptr_b[ptr_o + m] = pmm
        dptr_b[dptr_o + m] = dpmm
        if m == lmax:
            return
        cur = cm * x * prev
        dcur = cm * (-usq * prev + x * dprev)
        l = m + 1
        ptr_b[ptr_o + l] = cur
        dptr_b[dptr_o + l] = dcur
    else:
        f1 = [0.0]
        f2 = [0.0]
        tz = [0.0]
        tn = [0.0]
        alf_scale_state(e, (f1, 0), (f2, 0), (tz, 0), (tn, 0))
        ptr_b[ptr_o + m] = 0.0 if abs(pmm) < tz[0] else pmm * f1[0] * f2[0]
        dptr_b[dptr_o + m] = 0.0 if abs(dpmm) < tz[0] else dpmm * f1[0] * f2[0]
        if m == lmax:
            return
        cur = cm * x * prev
        dcur = cm * (-usq * prev + x * dprev)
        l = m + 1
        while abs(prev) < tn[0] or abs(cur) < tn[0]:
            ptr_b[ptr_o + l] = 0.0 if abs(cur) < tz[0] else cur * f1[0] * f2[0]
            dptr_b[dptr_o + l] = 0.0 if abs(dcur) < tz[0] else dcur * f1[0] * f2[0]
            if l + 2 > lmax:
                if l < lmax:
                    next = al[0][al[1]] * x * cur + al[0][al[1] + 1] * prev
                    dnext = al[0][al[1]] * (x * dcur - usq * cur) + al[0][al[1] + 1] * dprev
                    ptr_b[ptr_o + (l + 1)] = 0.0 if abs(next) < tz[0] else next * f1[0] * f2[0]
                    dptr_b[dptr_o + (l + 1)] = 0.0 if abs(dnext) < tz[0] else dnext * f1[0] * f2[0]
                return
            prev = al[0][al[1]] * x * cur + al[0][al[1] + 1] * prev
            dprev = al[0][al[1]] * (x * dcur - usq * cur) + al[0][al[1] + 1] * dprev
            cur = al[0][al[1] + 2] * x * prev + al[0][al[1] + 3] * cur
            dcur = al[0][al[1] + 2] * (x * dprev - usq * prev) + al[0][al[1] + 3] * dcur
            ptr_b[ptr_o + (l + 1)] = 0.0 if abs(prev) < tz[0] else prev * f1[0] * f2[0]
            dptr_b[dptr_o + (l + 1)] = 0.0 if abs(dprev) < tz[0] else dprev * f1[0] * f2[0]
            al = (al[0], al[1] + 4)
            l = l + 2
            if abs(cur) > 4.149515568880993e+180:
                prev *= 2.409919865102884e-181
                cur *= 2.409919865102884e-181
                dprev *= 2.409919865102884e-181
                dcur *= 2.409919865102884e-181
                e += 600
                alf_scale_state(e, (f1, 0), (f2, 0), (tz, 0), (tn, 0))
        prev = prev * f1[0] * f2[0]
        cur = cur * f1[0] * f2[0]
        dprev = dprev * f1[0] * f2[0]
        dcur = dcur * f1[0] * f2[0]
        ptr_b[ptr_o + l] = cur
        dptr_b[dptr_o + l] = dcur
    l += 1
    while l < lmax:
        prev = al[0][al[1]] * x * cur + al[0][al[1] + 1] * prev
        dprev = al[0][al[1]] * (x * dcur - usq * cur) + al[0][al[1] + 1] * dprev
        cur = al[0][al[1] + 2] * x * prev + al[0][al[1] + 3] * cur
        dcur = al[0][al[1] + 2] * (x * dprev - usq * prev) + al[0][al[1] + 3] * dcur
        ptr_b[ptr_o + l] = prev
        ptr_b[ptr_o + (l + 1)] = cur
        dptr_b[dptr_o + l] = dprev
        dptr_b[dptr_o + (l + 1)] = dcur
        al = (al[0], al[1] + 4)
        l = l + 2
    if l == lmax:
        ptr_b[ptr_o + l] = al[0][al[1]] * x * cur + al[0][al[1] + 1] * prev
        dptr_b[dptr_o + l] = al[0][al[1]] * (x * dcur - usq * cur) + al[0][al[1] + 1] * dprev

def alf_vsh2_column(lmax, m, x, u, pmm, dpmm, d2pmm, e, cm, al, ptr, dptr, d2ptr):
    ptr_b, ptr_o = ptr or _N
    dptr_b, dptr_o = dptr or _N
    d2ptr_b, d2ptr_o = d2ptr or _N
    usq = u * u
    xu = x * u
    u2 = 2.0 * u
    prev = pmm
    dprev = dpmm
    d2prev = d2pmm
    if e == 0:
        ptr_b[ptr_o + m] = pmm
        dptr_b[dptr_o + m] = dpmm
        d2ptr_b[d2ptr_o + m] = d2pmm
        if m == lmax:
            return
        cur = cm * x * prev
        dcur = cm * (x * dprev - usq * prev)
        d2cur = cm * (x * d2prev - u2 * dprev - xu * prev)
        l = m + 1
        ptr_b[ptr_o + l] = cur
        dptr_b[dptr_o + l] = dcur
        d2ptr_b[d2ptr_o + l] = d2cur
    else:
        f1 = [0.0]
        f2 = [0.0]
        tz = [0.0]
        tn = [0.0]
        alf_scale_state(e, (f1, 0), (f2, 0), (tz, 0), (tn, 0))
        ptr_b[ptr_o + m] = 0.0 if abs(pmm) < tz[0] else pmm * f1[0] * f2[0]
        dptr_b[dptr_o + m] = 0.0 if abs(dpmm) < tz[0] else dpmm * f1[0] * f2[0]
        d2ptr_b[d2ptr_o + m] = 0.0 if abs(d2pmm) < tz[0] else d2pmm * f1[0] * f2[0]
        if m == lmax:
            return
        cur = cm * x * prev
        dcur = cm * (x * dprev - usq * prev)
        d2cur = cm * (x * d2prev - u2 * dprev - xu * prev)
        l = m + 1
        while abs(prev) < tn[0] or abs(cur) < tn[0]:
            ptr_b[ptr_o + l] = 0.0 if abs(cur) < tz[0] else cur * f1[0] * f2[0]
            dptr_b[dptr_o + l] = 0.0 if abs(dcur) < tz[0] else dcur * f1[0] * f2[0]
            d2ptr_b[d2ptr_o + l] = 0.0 if abs(d2cur) < tz[0] else d2cur * f1[0] * f2[0]
            if l + 2 > lmax:
                if l < lmax:
                    next = al[0][al[1]] * x * cur + al[0][al[1] + 1] * prev
                    dnext = al[0][al[1]] * (x * dcur - usq * cur) + al[0][al[1] + 1] * dprev
                    d2next = al[0][al[1]] * (x * d2cur - u2 * dcur - xu * cur) + al[0][al[1] + 1] * d2prev
                    ptr_b[ptr_o + (l + 1)] = 0.0 if abs(next) < tz[0] else next * f1[0] * f2[0]
                    dptr_b[dptr_o + (l + 1)] = 0.0 if abs(dnext) < tz[0] else dnext * f1[0] * f2[0]
                    d2ptr_b[d2ptr_o + (l + 1)] = 0.0 if abs(d2next) < tz[0] else d2next * f1[0] * f2[0]
                return
            prev = al[0][al[1]] * x * cur + al[0][al[1] + 1] * prev
            dprev = al[0][al[1]] * (x * dcur - usq * cur) + al[0][al[1] + 1] * dprev
            d2prev = al[0][al[1]] * (x * d2cur - u2 * dcur - xu * cur) + al[0][al[1] + 1] * d2prev
            cur = al[0][al[1] + 2] * x * prev + al[0][al[1] + 3] * cur
            dcur = al[0][al[1] + 2] * (x * dprev - usq * prev) + al[0][al[1] + 3] * dcur
            d2cur = al[0][al[1] + 2] * (x * d2prev - u2 * dprev - xu * prev) + al[0][al[1] + 3] * d2cur
            ptr_b[ptr_o + (l + 1)] = 0.0 if abs(prev) < tz[0] else prev * f1[0] * f2[0]
            dptr_b[dptr_o + (l + 1)] = 0.0 if abs(dprev) < tz[0] else dprev * f1[0] * f2[0]
            d2ptr_b[d2ptr_o + (l + 1)] = 0.0 if abs(d2prev) < tz[0] else d2prev * f1[0] * f2[0]
            al = (al[0], al[1] + 4)
            l = l + 2
            if abs(cur) > 4.149515568880993e+180:
                prev *= 2.409919865102884e-181
                cur *= 2.409919865102884e-181
                dprev *= 2.409919865102884e-181
                dcur *= 2.409919865102884e-181
                d2prev *= 2.409919865102884e-181
                d2cur *= 2.409919865102884e-181
                e += 600
                alf_scale_state(e, (f1, 0), (f2, 0), (tz, 0), (tn, 0))
        prev = prev * f1[0] * f2[0]
        cur = cur * f1[0] * f2[0]
        dprev = dprev * f1[0] * f2[0]
        dcur = dcur * f1[0] * f2[0]
        d2prev = d2prev * f1[0] * f2[0]
        d2cur = d2cur * f1[0] * f2[0]
        ptr_b[ptr_o + l] = cur
        dptr_b[dptr_o + l] = dcur
        d2ptr_b[d2ptr_o + l] = d2cur
    l += 1
    while l < lmax:
        prev = al[0][al[1]] * x * cur + al[0][al[1] + 1] * prev
        dprev = al[0][al[1]] * (x * dcur - usq * cur) + al[0][al[1] + 1] * dprev
        d2prev = al[0][al[1]] * (x * d2cur - u2 * dcur - xu * cur) + al[0][al[1] + 1] * d2prev
        cur = al[0][al[1] + 2] * x * prev + al[0][al[1] + 3] * cur
        dcur = al[0][al[1] + 2] * (x * dprev - usq * prev) + al[0][al[1] + 3] * dcur
        d2cur = al[0][al[1] + 2] * (x * d2prev - u2 * dprev - xu * prev) + al[0][al[1] + 3] * d2cur
        ptr_b[ptr_o + l] = prev
        ptr_b[ptr_o + (l + 1)] = cur
        dptr_b[dptr_o + l] = dprev
        dptr_b[dptr_o + (l + 1)] = dcur
        d2ptr_b[d2ptr_o + l] = d2prev
        d2ptr_b[d2ptr_o + (l + 1)] = d2cur
        al = (al[0], al[1] + 4)
        l = l + 2
    if l == lmax:
        ptr_b[ptr_o + l] = al[0][al[1]] * x * cur + al[0][al[1] + 1] * prev
        dptr_b[dptr_o + l] = al[0][al[1]] * (x * dcur - usq * cur) + al[0][al[1] + 1] * dprev
        d2ptr_b[d2ptr_o + l] = al[0][al[1]] * (x * d2cur - u2 * dcur - xu * cur) + al[0][al[1] + 1] * d2prev

def gsl_sf_alf_precompute(norm, lmax, mmax, flags, output_array):
    if mmax > lmax:
        gsl_error('mmax must be <= lmax', 1)
        return 1
    else:
        csfac = -1.0 if flags & 1 else 1.0
        nlm = gsl_sf_alf_nlm(lmax, mmax)
        hdr = (output_array[0], output_array[1] + nlm)
        hdr_b, hdr_o = hdr or _N
        alm = (hdr_b, hdr_o + 8)
        alm_b, alm_o = alm or _N
        cl = (alm_b, alm_o + 2 * nlm)
        cl_b, cl_o = cl or _N
        dl = (cl_b, cl_o + lmax + 1)
        dl_b, dl_o = dl or _N
        el = (dl_b, dl_o + lmax + 1)
        el_b, el_o = el or _N
        flm = (el_b, el_o + lmax + 1)
        flm_b, flm_o = flm or _N
        for k in range(8):
            hdr_b[hdr_o + k] = 0.0
        else:
            k = max(0, 8)
        hdr_b[hdr_o] = 1196640321.0
        hdr_b[hdr_o + 1] = float(lmax)
        hdr_b[hdr_o + 2] = float(mmax)
        hdr_b[hdr_o + 3] = float(norm)
        hdr_b[hdr_o + 4] = float(flags)
        hdr_b[hdr_o + 5] = csfac
        alm_b[alm_o] = _setb(alm_b, alm_o + 1, 0.0)
        dl_b[dl_o] = 0.0
        el_b[el_o] = 0.0
        if norm == 0:
            family = 0
            real = 1
            p00 = 1.0
        elif norm == 5:
            family = 0
            real = 0
            p00 = 1.0
        elif norm == 3:
            family = 1
            real = 1
            p00 = 1.0
        elif norm == 6:
            family = 1
            real = 0
            p00 = 1.0
        elif norm == 7:
            family = 1
            real = 1
            p00 = 0.28209479177387814
        elif norm == 1:
            family = 1
            real = 0
            p00 = 0.28209479177387814
        elif norm == 2:
            family = 1
            real = 0
            p00 = 0.7071067811865476
        elif norm == 4:
            family = 2
            real = 0
            p00 = 1.0
        else:
            gsl_error('unknown normalization', 1)
            return 1
        hdr_b[hdr_o + 6] = p00
        cl_b[cl_o] = 1.7320508075688772 if family == 1 else 1.0
        if lmax == 0:
            return 0
        if family == 0:
            cl_b[cl_o + 1] = 1.7320508075688772
            dl_b[dl_o + 1] = csfac * (1.0 if real else 0.7071067811865476)
        elif family == 1:
            cl_b[cl_o + 1] = 2.23606797749979
            dl_b[dl_o + 1] = csfac * (1.7320508075688772 if real else 1.224744871391589)
        else:
            cl_b[cl_o + 1] = 3.0
            dl_b[dl_o + 1] = csfac
        for l in range(2, lmax + 1):
            if family == 0:
                cl_b[cl_o + l] = _sqrt(2.0 * l + 1.0)
                dl_b[dl_o + l] = csfac * _sqrt(1.0 - (0.5 / l if l else _fdiv(0.5, l)))
            elif family == 1:
                cl_b[cl_o + l] = _sqrt(2.0 * l + 3.0)
                dl_b[dl_o + l] = csfac * _sqrt(1.0 + (0.5 / l if l else _fdiv(0.5, l)))
            else:
                cl_b[cl_o + l] = 2.0 * l + 1.0
                dl_b[dl_o + l] = csfac * (2.0 * l - 1.0)
        for l in range(1, lmax + 1):
            if family == 2:
                el_b[el_o + l] = 1.0
            elif real:
                el_b[el_o + l] = 1.0 if l == 1 else _sqrt(0.5 * l * (l + 1.0))
            else:
                el_b[el_o + l] = 1.4142135623730951 if l == 1 else _sqrt(l * (l + 1.0))
        k = 2
        for m in range(mmax + 1):
            if m > 0:
                k = k + 2
            for l in range(m + 2, lmax + 1):
                if family == 0 and m == 0:
                    alm_b[alm_o + 2 * k] = 2.0 - _fdiv(1.0, float(l))
                    alm_b[alm_o + (2 * k + 1)] = -(1.0 - _fdiv(1.0, float(l)))
                elif family == 0:
                    alm_b[alm_o + 2 * k] = _fdiv(_fdiv(2.0 * l - 1.0, _sqrt(float(l + m))), _sqrt(float(l - m & 18446744073709551615)))
                    alm_b[alm_o + (2 * k + 1)] = -_fdiv(_sqrt(float(l + m - 1 & 18446744073709551615)), _sqrt(float(l + m))) * _fdiv(_sqrt(float(l - m - 1 & 18446744073709551615)), _sqrt(float(l - m & 18446744073709551615)))
                elif family == 1:
                    alm_b[alm_o + 2 * k] = _fdiv(_sqrt(2.0 * l + 1.0), _sqrt(float(l + m))) * _fdiv(_sqrt(2.0 * l - 1.0), _sqrt(float(l - m & 18446744073709551615)))
                    alm_b[alm_o + (2 * k + 1)] = -_fdiv(_sqrt(l + m - 1.0), _sqrt(float(l + m))) * _fdiv(_sqrt((l - m & 18446744073709551615) - 1.0), _sqrt(float(l - m & 18446744073709551615))) * _fdiv(_sqrt(2.0 * l + 1.0), _sqrt(2.0 * l - 3.0))
                else:
                    alm_b[alm_o + 2 * k] = _fdiv(2.0 * l - 1.0, float(l - m & 18446744073709551615))
                    alm_b[alm_o + (2 * k + 1)] = _fdiv(-(l + m - 1.0), float(l - m & 18446744073709551615))
                k += 1
        k = lmax + 1
        for m in range(1, mmax + 1):
            flm_fac = 1.4142135623730951 if real and m == 1 else 1.0
            for l in range(m, lmax + 1):
                if family == 2:
                    flm_b[flm_o + 2 * k] = 0.5 * (l + m) * ((l - m & 18446744073709551615) + 1.0)
                    flm_b[flm_o + (2 * k + 1)] = 0.5
                else:
                    flm_b[flm_o + 2 * k] = 0.5 * flm_fac * _sqrt((l + m) * ((l - m & 18446744073709551615) + 1.0))
                    flm_b[flm_o + (2 * k + 1)] = 0.5 * _sqrt((l + m + 1.0) * (l - m & 18446744073709551615))
                k += 1
        return 0

def gsl_sf_alf_array_size(lmax, mmax):
    nlm = gsl_sf_alf_nlm(lmax, mmax)
    size = 5 * nlm + 3 * (lmax + 1) + 8
    return size

def gsl_sf_alf_array(lmax, mmax, x, result_array):
    result_array_b, result_array_o = result_array or _N
    if mmax > lmax:
        gsl_error('mmax must be <= lmax', 1)
        return 1
    elif not (x >= -1.0 and x <= 1.0):
        gsl_error('x is outside [-1,1]', 1)
        return 1
    else:
        nlm = gsl_sf_alf_nlm(lmax, mmax)
        hdr = alf_header(result_array, nlm, lmax, mmax)
        hdr_b, hdr_o = hdr or _N
        alm = (result_array_b, result_array_o + (nlm + 8))
        alm_b, alm_o = alm or _N
        cl = (alm_b, alm_o + 2 * nlm)
        cl_b, cl_o = cl or _N
        dl = (cl_b, cl_o + lmax + 1)
        dl_b, dl_o = dl or _N
        u = _sqrt((1.0 - x) * (1.0 + x))
        Lp2 = lmax + 2
        pexp = 0
        if hdr is None:
            gsl_error('result_array not initialized by gsl_sf_alf_precompute() for this lmax, mmax', 4)
            return 4
        plm = hdr_b[hdr_o + 6]
        result_array_b[result_array_o] = plm
        if lmax == 0:
            return 0
        plmp1 = cl_b[cl_o] * x * plm
        result_array_b[result_array_o + 1] = plmp1
        l = 2
        al = (alm_b, alm_o + 4)
        while l < lmax:
            plm = al[0][al[1]] * x * plmp1 + al[0][al[1] + 1] * plm
            plmp1 = al[0][al[1] + 2] * x * plm + al[0][al[1] + 3] * plmp1
            result_array_b[result_array_o + l] = plm
            result_array_b[result_array_o + (l + 1)] = plmp1
            l = l + 2
            al = (al[0], al[1] + 4)
        if l == lmax:
            result_array_b[result_array_o + l] = al[0][al[1]] * x * plmp1 + al[0][al[1] + 1] * plm
        if mmax == 0:
            return 0
        pmm = hdr_b[hdr_o + 6]
        idxmm = 0
        for m in range(1, mmax + 1):
            idxmm = idxmm + (Lp2 - m) & 18446744073709551615
            pmm *= dl_b[dl_o + m] * u
            if abs(pmm) < 1.0261342003245941e-289 and pmm != 0.0:
                e = [0]
                pmm = gsl_frexp(pmm, (e, 0))
                pexp += e[0]
            alf_P_column(lmax, m, x, pmm, pexp, cl_b[cl_o + m], (alm_b, alm_o + 2 * (idxmm + 2)), (result_array_b, result_array_o + idxmm + -m))
        return 0

def gsl_sf_alf_deriv_array(lmax, mmax, x, result_array, result_deriv_array):
    result_array_b, result_array_o = result_array or _N
    result_deriv_array_b, result_deriv_array_o = result_deriv_array or _N
    if mmax > lmax:
        gsl_error('mmax must be <= lmax', 1)
        return 1
    elif not (x >= -1.0 and x <= 1.0):
        gsl_error('x is outside [-1,1]', 1)
        return 1
    elif x == -1.0 or x == 1.0:
        gsl_error('x cannot equal endpoints', 1)
        return 1
    else:
        nlm = gsl_sf_alf_nlm(lmax, mmax)
        hdr = alf_header(result_array, nlm, lmax, mmax)
        hdr_b, hdr_o = hdr or _N
        alm = (result_array_b, result_array_o + (nlm + 8))
        alm_b, alm_o = alm or _N
        cl = (alm_b, alm_o + 2 * nlm)
        cl_b, cl_o = cl or _N
        dl = (cl_b, cl_o + lmax + 1)
        dl_b, dl_o = dl or _N
        u = _sqrt((1.0 - x) * (1.0 + x))
        ratio = x / u if u else _fdiv(x, u)
        Lp2 = lmax + 2
        pexp = 0
        if hdr is None:
            gsl_error('result_array not initialized by gsl_sf_alf_precompute() for this lmax, mmax', 4)
            return 4
        plm = hdr_b[hdr_o + 6]
        dplm = 0.0
        result_array_b[result_array_o] = plm
        result_deriv_array_b[result_deriv_array_o] = dplm
        if lmax == 0:
            return 0
        plmp1 = cl_b[cl_o] * x * plm
        dplmp1 = cl_b[cl_o] * plm
        result_array_b[result_array_o + 1] = plmp1
        result_deriv_array_b[result_deriv_array_o + 1] = dplmp1
        k = 2
        al = (alm_b, alm_o + (k << 1))
        l = 2
        while l < lmax:
            plm = al[0][al[1]] * x * plmp1 + al[0][al[1] + 1] * plm
            dplm = al[0][al[1]] * (x * dplmp1 + plmp1) + al[0][al[1] + 1] * dplm
            plmp1 = al[0][al[1] + 2] * x * plm + al[0][al[1] + 3] * plmp1
            dplmp1 = al[0][al[1] + 2] * (x * dplm + plm) + al[0][al[1] + 3] * dplmp1
            result_array_b[result_array_o + k] = plm
            result_array_b[result_array_o + (k + 1)] = plmp1
            result_deriv_array_b[result_deriv_array_o + k] = dplm
            result_deriv_array_b[result_deriv_array_o + (k + 1)] = dplmp1
            k = k + 2
            al = (al[0], al[1] + 4)
            l = l + 2
        if l == lmax:
            result_array_b[result_array_o + k] = al[0][al[1]] * x * plmp1 + al[0][al[1] + 1] * plm
            result_deriv_array_b[result_deriv_array_o + k] = al[0][al[1]] * (x * dplmp1 + plmp1) + al[0][al[1] + 1] * dplm
        if mmax == 0:
            return 0
        pmm = hdr_b[hdr_o + 6]
        dpmm = 0.0
        idxmm = 0
        for m in range(1, mmax + 1):
            idxmm = idxmm + (Lp2 - m) & 18446744073709551615
            dpmm = dl_b[dl_o + m] * (-ratio * pmm + u * dpmm)
            pmm *= dl_b[dl_o + m] * u
            if abs(pmm) < 1.0261342003245941e-289 and pmm != 0.0:
                e = [0]
                pmm = gsl_frexp(pmm, (e, 0))
                dpmm = gsl_ldexp(dpmm, -e[0])
                pexp += e[0]
            alf_dx_column(lmax, m, x, pmm, dpmm, 0.0, pexp, cl_b[cl_o + m], (alm_b, alm_o + 2 * (idxmm + 2)), (result_array_b, result_array_o + idxmm + -m), (result_deriv_array_b, result_deriv_array_o + idxmm + -m), None)
        return 0

def gsl_sf_alf_deriv2_array(lmax, mmax, x, result_array, result_deriv_array, result_deriv2_array):
    result_array_b, result_array_o = result_array or _N
    result_deriv_array_b, result_deriv_array_o = result_deriv_array or _N
    result_deriv2_array_b, result_deriv2_array_o = result_deriv2_array or _N
    if mmax > lmax:
        gsl_error('mmax must be <= lmax', 1)
        return 1
    elif not (x >= -1.0 and x <= 1.0):
        gsl_error('x is outside [-1,1]', 1)
        return 1
    elif x == -1.0 or x == 1.0:
        gsl_error('x cannot equal endpoints', 1)
        return 1
    else:
        nlm = gsl_sf_alf_nlm(lmax, mmax)
        hdr = alf_header(result_array, nlm, lmax, mmax)
        hdr_b, hdr_o = hdr or _N
        alm = (result_array_b, result_array_o + (nlm + 8))
        alm_b, alm_o = alm or _N
        cl = (alm_b, alm_o + 2 * nlm)
        cl_b, cl_o = cl or _N
        dl = (cl_b, cl_o + lmax + 1)
        dl_b, dl_o = dl or _N
        u = _sqrt((1.0 - x) * (1.0 + x))
        ratio = x / u if u else _fdiv(x, u)
        uinv3 = ((1.0 / u if u else _fdiv(1.0, u)) / u if u else _fdiv(1.0 / u if u else _fdiv(1.0, u), u)) / u if u else _fdiv((1.0 / u if u else _fdiv(1.0, u)) / u if u else _fdiv(1.0 / u if u else _fdiv(1.0, u), u), u)
        Lp2 = lmax + 2
        pexp = 0
        if hdr is None:
            gsl_error('result_array not initialized by gsl_sf_alf_precompute() for this lmax, mmax', 4)
            return 4
        plm = hdr_b[hdr_o + 6]
        dplm = 0.0
        d2plm = 0.0
        result_array_b[result_array_o] = plm
        result_deriv_array_b[result_deriv_array_o] = dplm
        result_deriv2_array_b[result_deriv2_array_o] = d2plm
        if lmax == 0:
            return 0
        plmp1 = cl_b[cl_o] * x * plm
        dplmp1 = cl_b[cl_o] * plm
        d2plmp1 = 0.0
        result_array_b[result_array_o + 1] = plmp1
        result_deriv_array_b[result_deriv_array_o + 1] = dplmp1
        result_deriv2_array_b[result_deriv2_array_o + 1] = d2plmp1
        k = 2
        al = (alm_b, alm_o + (k << 1))
        l = 2
        while l < lmax:
            plm = al[0][al[1]] * x * plmp1 + al[0][al[1] + 1] * plm
            dplm = al[0][al[1]] * (x * dplmp1 + plmp1) + al[0][al[1] + 1] * dplm
            d2plm = al[0][al[1]] * (x * d2plmp1 + 2.0 * dplmp1) + al[0][al[1] + 1] * d2plm
            plmp1 = al[0][al[1] + 2] * x * plm + al[0][al[1] + 3] * plmp1
            dplmp1 = al[0][al[1] + 2] * (x * dplm + plm) + al[0][al[1] + 3] * dplmp1
            d2plmp1 = al[0][al[1] + 2] * (x * d2plm + 2.0 * dplm) + al[0][al[1] + 3] * d2plmp1
            result_array_b[result_array_o + k] = plm
            result_array_b[result_array_o + (k + 1)] = plmp1
            result_deriv_array_b[result_deriv_array_o + k] = dplm
            result_deriv_array_b[result_deriv_array_o + (k + 1)] = dplmp1
            result_deriv2_array_b[result_deriv2_array_o + k] = d2plm
            result_deriv2_array_b[result_deriv2_array_o + (k + 1)] = d2plmp1
            k = k + 2
            al = (al[0], al[1] + 4)
            l = l + 2
        if l == lmax:
            result_array_b[result_array_o + k] = al[0][al[1]] * x * plmp1 + al[0][al[1] + 1] * plm
            result_deriv_array_b[result_deriv_array_o + k] = al[0][al[1]] * (x * dplmp1 + plmp1) + al[0][al[1] + 1] * dplm
            result_deriv2_array_b[result_deriv2_array_o + k] = al[0][al[1]] * (x * d2plmp1 + 2.0 * dplmp1) + al[0][al[1] + 1] * d2plm
        if mmax == 0:
            return 0
        pmm = hdr_b[hdr_o + 6]
        dpmm = 0.0
        d2pmm = 0.0
        idxmm = 0
        for m in range(1, mmax + 1):
            idxmm = idxmm + (Lp2 - m) & 18446744073709551615
            d2pmm = dl_b[dl_o + m] * (-uinv3 * pmm - 2.0 * ratio * dpmm + u * d2pmm)
            dpmm = dl_b[dl_o + m] * (-ratio * pmm + u * dpmm)
            pmm *= dl_b[dl_o + m] * u
            if abs(pmm) < 1.0261342003245941e-289 and pmm != 0.0:
                e = [0]
                pmm = gsl_frexp(pmm, (e, 0))
                dpmm = gsl_ldexp(dpmm, -e[0])
                d2pmm = gsl_ldexp(d2pmm, -e[0])
                pexp += e[0]
            alf_dx_column(lmax, m, x, pmm, dpmm, d2pmm, pexp, cl_b[cl_o + m], (alm_b, alm_o + 2 * (idxmm + 2)), (result_array_b, result_array_o + idxmm + -m), (result_deriv_array_b, result_deriv_array_o + idxmm + -m), (result_deriv2_array_b, result_deriv2_array_o + idxmm + -m))
        return 0

def gsl_sf_alf_vsh_array(lmax, mmax, x, result_array, result_deriv_array):
    result_array_b, result_array_o = result_array or _N
    result_deriv_array_b, result_deriv_array_o = result_deriv_array or _N
    if mmax > lmax:
        gsl_error('mmax must be <= lmax', 1)
        return 1
    elif not (x >= -1.0 and x <= 1.0):
        gsl_error('x is outside [-1,1]', 1)
        return 1
    else:
        nlm = gsl_sf_alf_nlm(lmax, mmax)
        hdr = alf_header(result_array, nlm, lmax, mmax)
        hdr_b, hdr_o = hdr or _N
        alm = (result_array_b, result_array_o + (nlm + 8))
        alm_b, alm_o = alm or _N
        cl = (alm_b, alm_o + 2 * nlm)
        cl_b, cl_o = cl or _N
        dl = (cl_b, cl_o + lmax + 1)
        dl_b, dl_o = dl or _N
        u = _sqrt((1.0 - x) * (1.0 + x))
        usq = u * u
        Lp1 = lmax + 1
        pexp = 0
        if hdr is None:
            gsl_error('result_array not initialized by gsl_sf_alf_precompute() for this lmax, mmax', 4)
            return 4
        plm = hdr_b[hdr_o + 6]
        dplm = 0.0
        result_array_b[result_array_o] = plm
        result_deriv_array_b[result_deriv_array_o] = dplm
        if lmax == 0:
            return 0
        plmp1 = cl_b[cl_o] * x * plm
        dplmp1 = -u * cl_b[cl_o] * plm
        result_array_b[result_array_o + 1] = plmp1
        result_deriv_array_b[result_deriv_array_o + 1] = dplmp1
        l = 2
        al = (alm_b, alm_o + 4)
        while l < lmax:
            plm = al[0][al[1]] * x * plmp1 + al[0][al[1] + 1] * plm
            dplm = al[0][al[1]] * (x * dplmp1 - u * plmp1) + al[0][al[1] + 1] * dplm
            plmp1 = al[0][al[1] + 2] * x * plm + al[0][al[1] + 3] * plmp1
            dplmp1 = al[0][al[1] + 2] * (x * dplm - u * plm) + al[0][al[1] + 3] * dplmp1
            result_array_b[result_array_o + l] = plm
            result_array_b[result_array_o + (l + 1)] = plmp1
            result_deriv_array_b[result_deriv_array_o + l] = dplm
            result_deriv_array_b[result_deriv_array_o + (l + 1)] = dplmp1
            l = l + 2
            al = (al[0], al[1] + 4)
        if l == lmax:
            result_array_b[result_array_o + l] = al[0][al[1]] * x * plmp1 + al[0][al[1] + 1] * plm
            result_deriv_array_b[result_deriv_array_o + l] = al[0][al[1]] * (x * dplmp1 - u * plmp1) + al[0][al[1] + 1] * dplm
        if mmax == 0:
            return 0
        pmm = dl_b[dl_o + 1] * hdr_b[hdr_o + 6]
        dpmm = dl_b[dl_o + 1] * x * hdr_b[hdr_o + 6]
        idxmm = Lp1
        for m in range(1, mmax + 1):
            if m > 1:
                idxmm = idxmm + (Lp1 - m + 1) & 18446744073709551615
                dpmm = dl_b[dl_o + m] * u * (x * pmm + dpmm)
                pmm *= dl_b[dl_o + m] * u
                if abs(pmm) < 1.0261342003245941e-289 and pmm != 0.0:
                    e = [0]
                    pmm = gsl_frexp(pmm, (e, 0))
                    dpmm = gsl_ldexp(dpmm, -e[0])
                    pexp += e[0]
            alf_vsh_column(lmax, m, x, usq, pmm, dpmm, pexp, cl_b[cl_o + m], (alm_b, alm_o + 2 * (idxmm + 2)), (result_array_b, result_array_o + idxmm + -m), (result_deriv_array_b, result_deriv_array_o + idxmm + -m))
        return 0

def gsl_sf_alf_vsh2_array(lmax, mmax, x, result_array, result_deriv_array, result_deriv2_array):
    result_array_b, result_array_o = result_array or _N
    result_deriv_array_b, result_deriv_array_o = result_deriv_array or _N
    result_deriv2_array_b, result_deriv2_array_o = result_deriv2_array or _N
    if mmax > lmax:
        gsl_error('mmax must be <= lmax', 1)
        return 1
    elif not (x >= -1.0 and x <= 1.0):
        gsl_error('x is outside [-1,1]', 1)
        return 1
    else:
        nlm = gsl_sf_alf_nlm(lmax, mmax)
        hdr = alf_header(result_array, nlm, lmax, mmax)
        hdr_b, hdr_o = hdr or _N
        alm = (result_array_b, result_array_o + (nlm + 8))
        alm_b, alm_o = alm or _N
        cl = (alm_b, alm_o + 2 * nlm)
        cl_b, cl_o = cl or _N
        dl = (cl_b, cl_o + lmax + 1)
        dl_b, dl_o = dl or _N
        u = _sqrt((1.0 - x) * (1.0 + x))
        Lp1 = lmax + 1
        pexp = 0
        if hdr is None:
            gsl_error('result_array not initialized by gsl_sf_alf_precompute() for this lmax, mmax', 4)
            return 4
        plm = hdr_b[hdr_o + 6]
        dplm = 0.0
        d2plm = 0.0
        result_array_b[result_array_o] = plm
        result_deriv_array_b[result_deriv_array_o] = dplm
        result_deriv2_array_b[result_deriv2_array_o] = d2plm
        if lmax == 0:
            return 0
        plmp1 = cl_b[cl_o] * x * plm
        dplmp1 = -u * cl_b[cl_o] * plm
        d2plmp1 = -x * cl_b[cl_o] * plm
        result_array_b[result_array_o + 1] = plmp1
        result_deriv_array_b[result_deriv_array_o + 1] = dplmp1
        result_deriv2_array_b[result_deriv2_array_o + 1] = d2plmp1
        l = 2
        al = (alm_b, alm_o + 4)
        while l < lmax:
            plm = al[0][al[1]] * x * plmp1 + al[0][al[1] + 1] * plm
            dplm = al[0][al[1]] * (x * dplmp1 - u * plmp1) + al[0][al[1] + 1] * dplm
            d2plm = al[0][al[1]] * (x * d2plmp1 - 2.0 * u * dplmp1 - x * plmp1) + al[0][al[1] + 1] * d2plm
            plmp1 = al[0][al[1] + 2] * x * plm + al[0][al[1] + 3] * plmp1
            dplmp1 = al[0][al[1] + 2] * (x * dplm - u * plm) + al[0][al[1] + 3] * dplmp1
            d2plmp1 = al[0][al[1] + 2] * (x * d2plm - 2.0 * u * dplm - x * plm) + al[0][al[1] + 3] * d2plmp1
            result_array_b[result_array_o + l] = plm
            result_array_b[result_array_o + (l + 1)] = plmp1
            result_deriv_array_b[result_deriv_array_o + l] = dplm
            result_deriv_array_b[result_deriv_array_o + (l + 1)] = dplmp1
            result_deriv2_array_b[result_deriv2_array_o + l] = d2plm
            result_deriv2_array_b[result_deriv2_array_o + (l + 1)] = d2plmp1
            l = l + 2
            al = (al[0], al[1] + 4)
        if l == lmax:
            result_array_b[result_array_o + l] = al[0][al[1]] * x * plmp1 + al[0][al[1] + 1] * plm
            result_deriv_array_b[result_deriv_array_o + l] = al[0][al[1]] * (x * dplmp1 - u * plmp1) + al[0][al[1] + 1] * dplm
            result_deriv2_array_b[result_deriv2_array_o + l] = al[0][al[1]] * (x * d2plmp1 - 2.0 * u * dplmp1 - x * plmp1) + al[0][al[1] + 1] * d2plm
        if mmax == 0:
            return 0
        pmm = dl_b[dl_o + 1] * hdr_b[hdr_o + 6]
        dpmm = dl_b[dl_o + 1] * x * hdr_b[hdr_o + 6]
        d2pmm = -dl_b[dl_o + 1] * u * hdr_b[hdr_o + 6]
        idxmm = Lp1
        for m in range(1, mmax + 1):
            if m > 1:
                idxmm = idxmm + (Lp1 - m + 1) & 18446744073709551615
                pmm_prev = pmm
                d2pmm = dl_b[dl_o + m] * (-u * u * pmm_prev + 2.0 * x * dpmm + u * d2pmm)
                dpmm = dl_b[dl_o + m] * u * (x * pmm_prev + dpmm)
                pmm *= dl_b[dl_o + m] * u
                if abs(pmm) < 1.0261342003245941e-289 and pmm != 0.0:
                    e = [0]
                    pmm = gsl_frexp(pmm, (e, 0))
                    dpmm = gsl_ldexp(dpmm, -e[0])
                    d2pmm = gsl_ldexp(d2pmm, -e[0])
                    pexp += e[0]
            alf_vsh2_column(lmax, m, x, u, pmm, dpmm, d2pmm, pexp, cl_b[cl_o + m], (alm_b, alm_o + 2 * (idxmm + 2)), (result_array_b, result_array_o + idxmm + -m), (result_deriv_array_b, result_deriv_array_o + idxmm + -m), (result_deriv2_array_b, result_deriv2_array_o + idxmm + -m))
        return 0

def gsl_sf_alf_theta_derivk_array(lmax, Plm, input_array, output_array):
    input_array_b, input_array_o = input_array or _N
    output_array_b, output_array_o = output_array or _N
    if lmax == 0:
        output_array_b[output_array_o] = 0.0
        return 0
    else:
        mmax = lmax
        nlm = gsl_sf_alf_nlm(lmax, mmax)
        hdr = alf_header(Plm, nlm, lmax, mmax)
        alm = (Plm[0], Plm[1] + (nlm + 8))
        cl = (alm[0], alm[1] + 2 * nlm)
        dl = (cl[0], cl[1] + lmax + 1)
        el = (dl[0], dl[1] + lmax + 1)
        el_b, el_o = el or _N
        flm = (el_b, el_o + lmax + 1)
        flm_b, flm_o = flm or _N
        if hdr is None:
            gsl_error('Plm not initialized by gsl_sf_alf_precompute() with lmax = mmax', 4)
            return 4
        csfac = hdr[0][hdr[1] + 5]
        output_array_b[output_array_o] = 0.0
        for l in range(1, lmax + 1):
            output_array_b[output_array_o + l] = -csfac * el_b[el_o + l] * input_array_b[input_array_o + (lmax + l)]
        p = lmax + 1
        for m in range(1, (mmax - 1 & 18446744073709551615) + 1):
            for l in range(m, lmax + 1):
                q = p + m - lmax - 1 & 18446744073709551615
                t = p + lmax - m & 18446744073709551615
                output_array_b[output_array_o + p] = csfac * (flm_b[flm_o + 2 * p] * input_array_b[input_array_o + q] - flm_b[flm_o + (2 * p + 1)] * input_array_b[input_array_o + t])
                p += 1
        p = lmax + 1
        for l in range(1, lmax + 1):
            q = p + l - 1 - lmax & 18446744073709551615
            output_array_b[output_array_o + p] = csfac * flm_b[flm_o + 2 * p] * input_array_b[input_array_o + q]
            p = p + (lmax + 1 - l) & 18446744073709551615
        return 0
from .._err import gsl_error
from ..sys.ldfrexp import gsl_frexp, gsl_ldexp
from ..specfunc.inline import gsl_sf_alf_nlm
