"""Translated from rstat/rstat.c of the GNU Scientific Library 2.9.
Copyright (C) 2015, 2026 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _Field, _N, _ainc, _binc, _cpy, _fdiv, _int, _nan, _pow, _sqrt
from .._types import gsl_rstat_workspace

def kll_uniform(state):
    mask = 4294967295
    state[0][state[1]] = state[0][state[1]] + 1831565813 & 18446744073709551615 & mask
    z = state[0][state[1]]
    z = (z ^ z >> 15) * (z | 1) & 18446744073709551615 & mask
    z = (z ^ z + ((z ^ z >> 7) * (z | 61) & 18446744073709551615 & mask) & 18446744073709551615 & mask) & mask
    z = (z ^ z >> 14) & mask
    return float(z) / 4294967296.0

def kll_capacity(k, cap):
    cap_b, cap_o = cap or _N
    nmax = 0
    for d in range(64):
        cd = _int(k * _pow(0.6666666666666666, float(d)) + 0.5)
        cap_b[cap_o + d] = cd if cd > 2 else 2
        nmax += cap_b[cap_o + d]
    return nmax

def kll_compact_level(cap, lev, nlevels, budget, h):
    cap_b, cap_o = cap or _N
    lev_b, lev_o = lev or _N
    H = nlevels[0][nlevels[1]]
    for i in range(H - 1 & 18446744073709551615):
        if lev_b[lev_o + (i + 1)] - lev_b[lev_o + i] & 18446744073709551615 >= cap_b[cap_o + (H - 1 - i)]:
            break
    else:
        i = max(0, H - 1 & 18446744073709551615)
    if i == H - 1 & 18446744073709551615:
        if H == 64:
            gsl_error('maximum number of levels exceeded', 11)
            return 11
        lev_b[lev_o + (H + 1)] = lev_b[lev_o + H]
        budget[0][budget[1]] += cap_b[cap_o + H]
        nlevels[0][nlevels[1]] = H + 1
    h[0][h[1]] = i
    return 0

def kll_grow_levels(H, cap, lev, nlevels, budget):
    cap_b, cap_o = cap or _N
    lev_b, lev_o = lev or _N
    while nlevels[0][nlevels[1]] < H:
        n = nlevels[0][nlevels[1]]
        if n == 64:
            gsl_error('maximum number of levels exceeded', 11)
            return 11
        lev_b[lev_o + (n + 1)] = lev_b[lev_o + n]
        budget[0][budget[1]] += cap_b[cap_o + n]
        nlevels[0][nlevels[1]] = n + 1
    return 0

def kll_level_weights(lw):
    lw_b, lw_o = lw or _N
    lw_b[lw_o] = 1.0
    for h in range(1, 64):
        lw_b[lw_o + h] = 2.0 * lw_b[lw_o + (h - 1)]

def kll_largest_level(lev, nlevels):
    lev_b, lev_o = lev or _N
    L = 0
    for h in range(1, nlevels):
        if lev_b[lev_o + (h + 1)] - lev_b[lev_o + h] & 18446744073709551615 > lev_b[lev_o + (L + 1)] - lev_b[lev_o + L] & 18446744073709551615:
            L = h
    return L

def kll_extremes(buf, lev, nlevels, xmin, xmax):
    buf_b, buf_o = buf or _N
    lev_b, lev_o = lev or _N
    found = 0
    for h in range(nlevels):
        if lev_b[lev_o + h] == lev_b[lev_o + (h + 1)]:
            continue
        if not found or buf_b[buf_o + lev_b[lev_o + h]] < xmin[0][xmin[1]]:
            xmin[0][xmin[1]] = buf_b[buf_o + lev_b[lev_o + h]]
        if not found or buf_b[buf_o + (lev_b[lev_o + (h + 1)] - 1)] > xmax[0][xmax[1]]:
            xmax[0][xmax[1]] = buf_b[buf_o + (lev_b[lev_o + (h + 1)] - 1)]
        found = 1

def kll_bound(buf, a, b, x, upper):
    buf_b, buf_o = buf or _N
    while a < b:
        mid = a + (b - a & 18446744073709551615) // 2
        if buf_b[buf_o + mid] < x or (upper and buf_b[buf_o + mid] == x):
            a = mid + 1
        else:
            b = mid
    return a

def kll_cumw(buf_w, lw, lev, h, i):
    lev_b, lev_o = lev or _N
    if i == lev_b[lev_o + h]:
        return 0.0
    elif buf_w is not None:
        return buf_w[0][buf_w[1] + (i - 1)]
    else:
        return float(i - lev_b[lev_o + h] & 18446744073709551615) * lw[0][lw[1] + h]

def kll_rank(x, buf, buf_w, lw, lev, nlevels):
    lev_b, lev_o = lev or _N
    r = 0.0
    for h in range(nlevels):
        r += kll_cumw(buf_w, lw, lev, h, kll_bound(buf, lev_b[lev_o + h], lev_b[lev_o + (h + 1)], x, 1))
    return r

def kll_select(t, buf, buf_w, lev, nlevels, lo, hi):
    buf_b, buf_o = buf or _N
    lev_b, lev_o = lev or _N
    L = kll_largest_level(lev, nlevels)
    pos = [0] * 64
    lw = [0.0] * 64
    cum = 0.0
    x = 0.0
    found_lo = 0
    a = lev_b[lev_o + L]
    b = lev_b[lev_o + (L + 1)]
    kll_level_weights((lw, 0))
    while a < b:
        mid = a + (b - a & 18446744073709551615) // 2
        if kll_rank(buf_b[buf_o + mid], buf, buf_w, (lw, 0), lev, nlevels) < t:
            a = mid + 1
        else:
            b = mid
    for h in range(nlevels):
        pos[h] = kll_bound(buf, lev_b[lev_o + h], lev_b[lev_o + (h + 1)], buf_b[buf_o + (a - 1)], 1) if a > lev_b[lev_o + L] else lev_b[lev_o + h]
        cum += kll_cumw(buf_w, (lw, 0), lev, h, pos[h])
    while True:
        best = nlevels
        for h in range(nlevels):
            if pos[h] < lev_b[lev_o + (h + 1)] and (best == nlevels or buf_b[buf_o + pos[h]] < buf_b[buf_o + pos[best]]):
                best = h
        if best == nlevels:
            break
        x = buf_b[buf_o + pos[best]]
        cum += kll_cumw(buf_w, (lw, 0), lev, best, pos[best] + 1) - kll_cumw(buf_w, (lw, 0), lev, best, pos[best])
        pos[best] += 1
        if not found_lo and cum >= t:
            lo[0][lo[1]] = x
            found_lo = 1
        if cum > t:
            hi[0][hi[1]] = x
            return
    if not found_lo:
        lo[0][lo[1]] = x
    hi[0][hi[1]] = x

def kll_dev_bounds(m, d, buf, lev, split, h, l, r):
    buf_b, buf_o = buf or _N
    lev_b, lev_o = lev or _N
    split_b, split_o = split or _N
    a = lev_b[lev_o + h]
    b = split_b[split_o + h]
    while a < b:
        mid = a + (b - a & 18446744073709551615) // 2
        if m - buf_b[buf_o + mid] <= d:
            b = mid
        else:
            a = mid + 1
    l[0][l[1]] = a
    a = split_b[split_o + h]
    b = lev_b[lev_o + (h + 1)]
    while a < b:
        mid = a + (b - a & 18446744073709551615) // 2
        if buf_b[buf_o + mid] - m > d:
            b = mid
        else:
            a = mid + 1
    r[0][r[1]] = a

def kll_dev_rank(m, d, buf, buf_w, lw, lev, split, nlevels):
    r = 0.0
    l = [0]
    u = [0]
    for h in range(nlevels):
        kll_dev_bounds(m, d, buf, lev, split, h, (l, 0), (u, 0))
        r += kll_cumw(buf_w, lw, lev, h, u[0]) - kll_cumw(buf_w, lw, lev, h, l[0])
    return r

def kll_mad_select(m, t, buf, buf_w, lev, nlevels, lo, hi):
    buf_b, buf_o = buf or _N
    lev_b, lev_o = lev or _N
    L = kll_largest_level(lev, nlevels)
    split = [0] * 64
    left = [0] * 64
    right = [0] * 64
    lw = [0.0] * 64
    cum = 0.0
    d = 0.0
    dstar = 0.0
    found_d = 0
    found_lo = 0
    kll_level_weights((lw, 0))
    for h in range(nlevels):
        split[h] = kll_bound(buf, lev_b[lev_o + h], lev_b[lev_o + (h + 1)], m, 0)
    a = lev_b[lev_o + L]
    b = split[L]
    while a < b:
        mid = a + (b - a & 18446744073709551615) // 2
        if kll_dev_rank(m, m - buf_b[buf_o + mid], buf, buf_w, (lw, 0), lev, (split, 0), nlevels) < t:
            b = mid
        else:
            a = mid + 1
    if a < split[L]:
        dstar = m - buf_b[buf_o + a]
        found_d = 1
    a = split[L]
    b = lev_b[lev_o + (L + 1)]
    while a < b:
        mid = a + (b - a & 18446744073709551615) // 2
        if kll_dev_rank(m, buf_b[buf_o + mid] - m, buf, buf_w, (lw, 0), lev, (split, 0), nlevels) < t:
            a = mid + 1
        else:
            b = mid
    if a > split[L] and (not found_d or buf_b[buf_o + (a - 1)] - m > dstar):
        dstar = buf_b[buf_o + (a - 1)] - m
        found_d = 1
    for h in range(nlevels):
        if found_d:
            kll_dev_bounds(m, dstar, buf, lev, (split, 0), h, (left, h), (right, h))
            cum += kll_cumw(buf_w, (lw, 0), lev, h, right[h]) - kll_cumw(buf_w, (lw, 0), lev, h, left[h])
        else:
            left[h] = split[h]
            right[h] = split[h]
    while True:
        bl = nlevels
        br = nlevels
        for h in range(nlevels):
            if left[h] > lev_b[lev_o + h] and (bl == nlevels or buf_b[buf_o + (left[h] - 1)] > buf_b[buf_o + (left[bl] - 1)]):
                bl = h
            if right[h] < lev_b[lev_o + (h + 1)] and (br == nlevels or buf_b[buf_o + right[h]] < buf_b[buf_o + right[br]]):
                br = h
        if bl == nlevels and br == nlevels:
            break
        if bl != nlevels and (br == nlevels or m - buf_b[buf_o + (left[bl] - 1)] <= buf_b[buf_o + right[br]] - m):
            i = _binc(left, bl, -1, 0) & 18446744073709551615
            d = m - buf_b[buf_o + i]
            cum += kll_cumw(buf_w, (lw, 0), lev, bl, i + 1) - kll_cumw(buf_w, (lw, 0), lev, bl, i)
        else:
            i = _binc(right, br, 1, 1)
            d = buf_b[buf_o + i] - m
            cum += kll_cumw(buf_w, (lw, 0), lev, br, i + 1) - kll_cumw(buf_w, (lw, 0), lev, br, i)
        if not found_lo and cum >= t:
            lo[0][lo[1]] = d
            found_lo = 1
        if cum > t:
            hi[0][hi[1]] = d
            return
    if not found_lo:
        lo[0][lo[1]] = d
    hi[0][hi[1]] = d

def gsl_rstat_alloc():
    return gsl_rstat_alloc2(200)

def gsl_rstat_alloc2(k):
    if k < 8:
        gsl_error('k must be at least 8', 4)
        return None
    w = gsl_rstat_workspace()
    if w is None:
        gsl_error('failed to allocate space for workspace', 8)
        return None
    w.cap = ([0] * 64, 0)
    w.lev = ([0] * 65, 0)
    if w.cap is None or w.lev is None:
        gsl_rstat_free(w)
        gsl_error('failed to allocate space for levels', 8)
        return None
    w.k = k
    w.nmax = kll_capacity(k, w.cap)
    w.buf = ([0.0] * w.nmax, 0)
    if w.buf is None:
        gsl_rstat_free(w)
        gsl_error('failed to allocate space for quantile data', 8)
        return None
    gsl_rstat_reset(w)
    return w

def gsl_rstat_free(w):
    pass

def gsl_rstat_n(w):
    return w.n

def gsl_rstat_add(x, w):
    delta = x - w.mean
    if w.n == 0:
        w.min_ = x
        w.max_ = x
    else:
        if x < w.min_:
            w.min_ = x
        if x > w.max_:
            w.max_ = x
    n = float(_ainc(w, 'n', 1, 0))
    delta_n = delta / n if n else _fdiv(delta, n)
    delta_nsq = delta_n * delta_n
    term1 = delta * delta_n * (n - 1.0)
    w.mean += delta_n
    w.M4 += term1 * delta_nsq * (n * n - 3.0 * n + 3.0) + 6.0 * delta_nsq * w.M2 - 4.0 * delta_n * w.M3
    w.M3 += term1 * delta_n * (n - 2.0) - 3.0 * delta_n * w.M2
    w.M2 += term1
    if not gsl_isnan(x):
        return rstat_insert(x, 0, w)
    return 0

def gsl_rstat_merge(src, dest):
    if src is dest:
        gsl_error('src and dest must be different workspaces', 4)
        return 4
    elif src.k != dest.k:
        gsl_error('src and dest must have the same accuracy parameter k', 19)
        return 19
    elif src.n == 0:
        return 0
    else:
        rstat_merge_moments(src, dest)
        for h in range(src.nlevels - 1, -1, -1):
            i = src.lev[0][src.lev[1] + h]
            while i < src.lev[0][src.lev[1] + (h + 1)]:
                status = rstat_insert(src.buf[0][src.buf[1] + i], h, dest)
                if status:
                    return status
                i += 1
        return 0

def gsl_rstat_min(w):
    return w.min_

def gsl_rstat_max(w):
    return w.max_

def gsl_rstat_mean(w):
    return w.mean

def gsl_rstat_variance(w):
    if w.n > 1:
        n = float(w.n)
        return _fdiv(w.M2, n - 1.0)
    else:
        return 0.0

def gsl_rstat_sd(w):
    var = gsl_rstat_variance(w)
    return _sqrt(var)

def gsl_rstat_rms(w):
    rms = 0.0
    if w.n > 0:
        mean = gsl_rstat_mean(w)
        sigma = gsl_rstat_sd(w)
        n = float(w.n)
        a = _sqrt((n - 1.0) / n if n else _fdiv(n - 1.0, n))
        rms = gsl_hypot(mean, a * sigma)
    return rms

def gsl_rstat_norm(w):
    rms = gsl_rstat_rms(w)
    norm = _sqrt(float(w.n)) * rms
    return norm

def gsl_rstat_sd_mean(w):
    if w.n > 0:
        sd = gsl_rstat_sd(w)
        return _fdiv(sd, _sqrt(float(w.n)))
    else:
        return 0.0

def gsl_rstat_median(w):
    if w.lev[0][w.lev[1]] == w.nmax:
        return 0.0
    else:
        lo = [0.0]
        hi = [0.0]
        kll_select(0.5 * rstat_count(w), w.buf, None, w.lev, w.nlevels, (lo, 0), (hi, 0))
        return (lo[0] + hi[0]) / 2.0

def gsl_rstat_quantile(p, w):
    if p < 0.0 or p > 1.0:
        gsl_error('p must be in [0,1]', 1)
        return _nan
    if w.lev[0][w.lev[1]] == w.nmax:
        return 0.0
    else:
        n = rstat_count(w)
        index = p * (n - 1 & 18446744073709551615)
        lhs = _int(index)
        delta = index - lhs
        xmin = [0.0]
        xmax = [0.0]
        x1 = [0.0]
        x2 = [0.0]
        kll_extremes(w.buf, w.lev, w.nlevels, (xmin, 0), (xmax, 0))
        if lhs >= n - 1 & 18446744073709551615:
            return w.max_ if w.max_ > xmax[0] else xmax[0]
        kll_select(lhs + 1.0, w.buf, None, w.lev, w.nlevels, (x1, 0), (x2, 0))
        if lhs == 0:
            x1[0] = w.min_ if w.min_ < xmin[0] else xmin[0]
        if lhs + 1 == n - 1 & 18446744073709551615:
            x2[0] = w.max_ if w.max_ > xmax[0] else xmax[0]
        return (1.0 - delta) * x1[0] + delta * x2[0]

def gsl_rstat_mad0(w):
    if w.lev[0][w.lev[1]] == w.nmax:
        return 0.0
    else:
        t = 0.5 * rstat_count(w)
        lo = [0.0]
        hi = [0.0]
        kll_select(t, w.buf, None, w.lev, w.nlevels, (lo, 0), (hi, 0))
        kll_mad_select((lo[0] + hi[0]) / 2.0, t, w.buf, None, w.lev, w.nlevels, (lo, 0), (hi, 0))
        return (lo[0] + hi[0]) / 2.0

def gsl_rstat_mad(w):
    return 1.482602218505602 * gsl_rstat_mad0(w)

def gsl_rstat_cdf(x, w):
    if w.lev[0][w.lev[1]] == w.nmax:
        return 0.0
    elif gsl_isnan(x):
        return _nan
    else:
        lw = [0.0] * 64
        kll_level_weights((lw, 0))
        return _fdiv(kll_rank(x, w.buf, None, (lw, 0), w.lev, w.nlevels), float(rstat_count(w)))

def gsl_rstat_skew(w):
    if w.n > 0:
        n = float(w.n)
        fac = _pow(n - 1.0, 1.5) / n if n else _fdiv(_pow(n - 1.0, 1.5), n)
        return _fdiv(fac * w.M3, _pow(w.M2, 1.5))
    else:
        return 0.0

def gsl_rstat_kurtosis(w):
    if w.n > 0:
        n = float(w.n)
        fac = ((n - 1.0) / n if n else _fdiv(n - 1.0, n)) * (n - 1.0)
        return _fdiv(fac * w.M4, w.M2 * w.M2) - 3.0
    else:
        return 0.0

def gsl_rstat_reset(w):
    w.min_ = 0.0
    w.max_ = 0.0
    w.mean = 0.0
    w.M2 = 0.0
    w.M3 = 0.0
    w.M4 = 0.0
    w.n = 0
    w.nlevels = 1
    w.lev[0][w.lev[1]] = w.nmax
    w.lev[0][w.lev[1] + 1] = w.nmax
    w.budget = w.cap[0][w.cap[1]]
    w.rng = 625341585
    return 0

def rstat_insert(x, h, w):
    status = kll_grow_levels(h + 1, w.cap, w.lev, (_Field(w, 'nlevels'), 0), (_Field(w, 'budget'), 0))
    if status:
        return status
    if w.nmax - w.lev[0][w.lev[1]] & 18446744073709551615 >= w.budget:
        status = rstat_compress(w)
        if status:
            return status
    p = kll_bound(w.buf, w.lev[0][w.lev[1] + h], w.lev[0][w.lev[1] + (h + 1)], x, 1)
    _cpy((w.buf[0], w.buf[1] + w.lev[0][w.lev[1]] + -1), (w.buf[0], w.buf[1] + w.lev[0][w.lev[1]]), p - w.lev[0][w.lev[1]] & 18446744073709551615)
    w.buf[0][w.buf[1] + (p - 1)] = x
    for i in range(h + 1):
        w.lev[0][w.lev[1] + i] = w.lev[0][w.lev[1] + i] - 1 & 18446744073709551615
    return 0

def rstat_merge_moments(src, dest):
    if dest.n == 0:
        dest.min_ = src.min_
        dest.max_ = src.max_
        dest.mean = src.mean
        dest.M2 = src.M2
        dest.M3 = src.M3
        dest.M4 = src.M4
    else:
        na = float(dest.n)
        nb = float(src.n)
        n = na + nb
        d = src.mean - dest.mean
        d2 = d * d
        dest.M4 += src.M4 + _fdiv(na * nb * (na * na - na * nb + nb * nb) * d2 * d2, n * n * n) + _fdiv(6.0 * d2 * (na * na * src.M2 + nb * nb * dest.M2), n * n) + (4.0 * d * (na * src.M3 - nb * dest.M3) / n if n else _fdiv(4.0 * d * (na * src.M3 - nb * dest.M3), n))
        dest.M3 += src.M3 + _fdiv(na * nb * (na - nb) * d2 * d, n * n) + (3.0 * d * (na * src.M2 - nb * dest.M2) / n if n else _fdiv(3.0 * d * (na * src.M2 - nb * dest.M2), n))
        dest.M2 += src.M2 + (na * nb * d2 / n if n else _fdiv(na * nb * d2, n))
        dest.mean += nb * d / n if n else _fdiv(nb * d, n)
        if src.min_ < dest.min_:
            dest.min_ = src.min_
        if src.max_ > dest.max_:
            dest.max_ = src.max_
    dest.n += src.n

def rstat_compress(w):
    lev = w.lev
    lev_b, lev_o = lev or _N
    buf = w.buf
    buf_b, buf_o = buf or _N
    h = [0]
    status = kll_compact_level(w.cap, lev, (_Field(w, 'nlevels'), 0), (_Field(w, 'budget'), 0), (h, 0))
    if status:
        return status
    a = lev_b[lev_o + h[0]]
    b = lev_b[lev_o + (h[0] + 1)]
    e = lev_b[lev_o + (h[0] + 2)]
    s = b - a & 18446744073709551615
    a1 = a + (s & 1)
    half = (s - (s & 1) & 18446744073709551615) // 2
    r = (0 if kll_uniform((_Field(w, 'rng'), 0)) < 0.5 else 1) & 18446744073709551615
    for i in range(half):
        buf_b[buf_o + (a1 + i)] = buf_b[buf_o + (a1 + r + 2 * i)]
    ia = a1
    ib = b
    out = a1 + half
    while ia < a1 + half and ib < e:
        if buf_b[buf_o + ib] < buf_b[buf_o + ia]:
            buf_b[buf_o + ((out := (out + 1)) - 1)] = buf_b[buf_o + ((ib := (ib + 1)) - 1)]
        else:
            buf_b[buf_o + ((out := (out + 1)) - 1)] = buf_b[buf_o + ((ia := (ia + 1)) - 1)]
    while ia < a1 + half:
        buf_b[buf_o + ((out := (out + 1)) - 1)] = buf_b[buf_o + ((ia := (ia + 1)) - 1)]
    _cpy((buf_b, buf_o + lev_b[lev_o] + half), (buf_b, buf_o + lev_b[lev_o]), a1 - lev_b[lev_o] & 18446744073709551615)
    i = 0
    while i <= h[0]:
        lev_b[lev_o + i] += half
        i += 1
    lev_b[lev_o + (h[0] + 1)] = a1 + half
    return 0

def rstat_count(w):
    count = 0
    for h in range(w.nlevels):
        count = count + ((w.lev[0][w.lev[1] + (h + 1)] - w.lev[0][w.lev[1] + h] & 18446744073709551615) << h) & 18446744073709551615
    return count
from .._err import gsl_error
from ..sys.hypot import gsl_hypot
from ..sys.infnan import gsl_isnan
