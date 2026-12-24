"""Translated from rstat/wrstat.c of the GNU Scientific Library 2.9.
Copyright (C) 2026 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _Field, _N, _binc, _cpy, _fdiv, _int, _nan, _pow, _sqrt
from .._types import gsl_wrstat_workspace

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

def gsl_wrstat_alloc():
    return gsl_wrstat_alloc2(200)

def gsl_wrstat_alloc2(k):
    if k < 8:
        gsl_error('k must be at least 8', 4)
        return None
    w = gsl_wrstat_workspace()
    if w is None:
        gsl_error('failed to allocate space for workspace', 8)
        return None
    w.cap = ([0] * 64, 0)
    w.lev = ([0] * 65, 0)
    if w.cap is None or w.lev is None:
        gsl_wrstat_free(w)
        gsl_error('failed to allocate space for levels', 8)
        return None
    w.k = k
    w.nmax = kll_capacity(k, w.cap)
    w.buf_x = ([0.0] * w.nmax, 0)
    w.buf_w = ([0.0] * w.nmax, 0)
    if w.buf_x is None or w.buf_w is None:
        gsl_wrstat_free(w)
        gsl_error('failed to allocate space for quantile data', 8)
        return None
    gsl_wrstat_reset(w)
    return w

def gsl_wrstat_free(w):
    pass

def gsl_wrstat_n(w):
    return w.n

def gsl_wrstat_add(wt, x, w):
    if wt < 0.0:
        gsl_error('weight must be >= 0', 1)
        return 1
    else:
        delta = x - w.wmean
        if w.n == 0:
            w.min_ = x
            w.max_ = x
        else:
            if x < w.min_:
                w.min_ = x
            if x > w.max_:
                w.max_ = x
        if wt > 0.0:
            prevW = w.W
            w.W += wt
            w.W2 += wt * wt
            ratio = wt / w.W if w.W else _fdiv(wt, w.W)
            ratio_a = prevW / w.W if w.W else _fdiv(prevW, w.W)
            delta2 = delta * delta
            w.M4 += prevW * ratio * (ratio_a * ratio_a - ratio_a * ratio + ratio * ratio) * delta2 * delta2 + 6.0 * ratio * ratio * delta2 * w.M2 - 4.0 * ratio * delta * w.M3
            w.M3 += prevW * ratio * (ratio_a - ratio) * delta2 * delta - 3.0 * ratio * delta * w.M2
            w.wmean += delta * ratio
            w.M2 += prevW * ratio * delta2
        w.n += 1
        if (wt > 0.0 and gsl_finite(wt)) and (not gsl_isnan(x)):
            return wrstat_insert(wt, x, 0, w)
        return 0

def gsl_wrstat_merge(src, dest):
    if src is dest:
        gsl_error('src and dest must be different workspaces', 4)
        return 4
    elif src.k != dest.k:
        gsl_error('src and dest must have the same accuracy parameter k', 19)
        return 19
    elif src.n == 0:
        return 0
    else:
        wrstat_merge_moments(src, dest)
        for h in range(src.nlevels - 1, -1, -1):
            i = src.lev[0][src.lev[1] + h]
            while i < src.lev[0][src.lev[1] + (h + 1)]:
                wt = src.buf_w[0][src.buf_w[1] + i] - src.buf_w[0][src.buf_w[1] + (i - 1)] if i > src.lev[0][src.lev[1] + h] else src.buf_w[0][src.buf_w[1] + i]
                status = wrstat_insert(wt, src.buf_x[0][src.buf_x[1] + i], h, dest)
                if status:
                    return status
                i += 1
        return 0

def gsl_wrstat_min(w):
    return w.min_

def gsl_wrstat_max(w):
    return w.max_

def gsl_wrstat_mean(w):
    return w.wmean

def gsl_wrstat_variance(w):
    denom = w.W * w.W - w.W2
    if w.n > 1 and denom > 0.0:
        return w.W * w.M2 / denom if denom else _fdiv(w.W * w.M2, denom)
    else:
        return 0.0

def gsl_wrstat_sd(w):
    var = gsl_wrstat_variance(w)
    return _sqrt(var)

def gsl_wrstat_rms(w):
    rms = 0.0
    if w.W > 0.0:
        wmean = gsl_wrstat_mean(w)
        rms = gsl_hypot(wmean, _sqrt(w.M2 / w.W if w.W else _fdiv(w.M2, w.W)))
    return rms

def gsl_wrstat_norm(w):
    return _sqrt(w.W) * gsl_wrstat_rms(w)

def gsl_wrstat_neff(w):
    if w.W2 > 0.0:
        return w.W * w.W / w.W2 if w.W2 else _fdiv(w.W * w.W, w.W2)
    else:
        return 0.0

def gsl_wrstat_sd_mean(w):
    if w.W > 0.0:
        return gsl_wrstat_sd(w) * _sqrt(w.W2) / w.W if w.W else _fdiv(gsl_wrstat_sd(w) * _sqrt(w.W2), w.W)
    else:
        return 0.0

def gsl_wrstat_skew(w):
    if w.W > 0.0:
        var = gsl_wrstat_variance(w)
        return _fdiv(w.M3 / w.W if w.W else _fdiv(w.M3, w.W), _pow(var, 1.5))
    else:
        return 0.0

def gsl_wrstat_kurtosis(w):
    if w.W > 0.0:
        var = gsl_wrstat_variance(w)
        return _fdiv(w.M4 / w.W if w.W else _fdiv(w.M4, w.W), var * var) - 3.0
    else:
        return 0.0

def gsl_wrstat_cdf(x, w):
    if w.lev[0][w.lev[1]] == w.nmax:
        return 0.0
    elif gsl_isnan(x):
        return _nan
    else:
        lw = [0.0] * 64
        xmin = [0.0]
        xmax = [0.0]
        kll_extremes(w.buf_x, w.lev, w.nlevels, (xmin, 0), (xmax, 0))
        if x >= xmax[0]:
            return 1.0
        kll_level_weights((lw, 0))
        return _fdiv(kll_rank(x, w.buf_x, w.buf_w, (lw, 0), w.lev, w.nlevels), wrstat_total_weight(w))

def gsl_wrstat_quantile(p, w):
    if p < 0.0 or p > 1.0:
        gsl_error('p must be in [0,1]', 1)
        return _nan
    if w.lev[0][w.lev[1]] == w.nmax:
        return 0.0
    else:
        W = wrstat_total_weight(w)
        lo = [0.0]
        hi = [0.0]
        if p == 0.0 or p == 1.0:
            kll_extremes(w.buf_x, w.lev, w.nlevels, (lo, 0), (hi, 0))
            return lo[0] if p == 0.0 else hi[0]
        kll_select(p * W, w.buf_x, w.buf_w, w.lev, w.nlevels, (lo, 0), (hi, 0))
        return (lo[0] + hi[0]) / 2.0

def gsl_wrstat_median(w):
    return gsl_wrstat_quantile(0.5, w)

def gsl_wrstat_mad0(w):
    if w.lev[0][w.lev[1]] == w.nmax:
        return 0.0
    else:
        t = 0.5 * wrstat_total_weight(w)
        lo = [0.0]
        hi = [0.0]
        kll_select(t, w.buf_x, w.buf_w, w.lev, w.nlevels, (lo, 0), (hi, 0))
        kll_mad_select((lo[0] + hi[0]) / 2.0, t, w.buf_x, w.buf_w, w.lev, w.nlevels, (lo, 0), (hi, 0))
        return (lo[0] + hi[0]) / 2.0

def gsl_wrstat_mad(w):
    return 1.482602218505602 * gsl_wrstat_mad0(w)

def gsl_wrstat_reset(w):
    w.W = 0.0
    w.W2 = 0.0
    w.min_ = 0.0
    w.max_ = 0.0
    w.wmean = 0.0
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

def wrstat_insert(wt, x, h, w):
    bx = w.buf_x
    bw = w.buf_w
    bw_b, bw_o = bw or _N
    status = kll_grow_levels(h + 1, w.cap, w.lev, (_Field(w, 'nlevels'), 0), (_Field(w, 'budget'), 0))
    if status:
        return status
    if w.nmax - w.lev[0][w.lev[1]] & 18446744073709551615 >= w.budget:
        status = wrstat_compress(w)
        if status:
            return status
    a = w.lev[0][w.lev[1]]
    p = kll_bound(bx, w.lev[0][w.lev[1] + h], w.lev[0][w.lev[1] + (h + 1)], x, 1)
    cprev = bw_b[bw_o + (p - 1)] if p > w.lev[0][w.lev[1] + h] else 0.0
    _cpy((bx[0], bx[1] + a + -1), (bx[0], bx[1] + a), p - a & 18446744073709551615)
    _cpy((bw_b, bw_o + a + -1), (bw_b, bw_o + a), p - a & 18446744073709551615)
    bx[0][bx[1] + (p - 1)] = x
    bw_b[bw_o + (p - 1)] = cprev + wt
    i = p
    while i < w.lev[0][w.lev[1] + (h + 1)]:
        bw_b[bw_o + i] += wt
        i += 1
    for i in range(h + 1):
        w.lev[0][w.lev[1] + i] = w.lev[0][w.lev[1] + i] - 1 & 18446744073709551615
    return 0

def wrstat_merge_moments(src, dest):
    if dest.n == 0:
        dest.min_ = src.min_
        dest.max_ = src.max_
    else:
        if src.min_ < dest.min_:
            dest.min_ = src.min_
        if src.max_ > dest.max_:
            dest.max_ = src.max_
    if dest.W == 0.0:
        dest.wmean = src.wmean
        dest.M2 = src.M2
        dest.M3 = src.M3
        dest.M4 = src.M4
    elif src.W > 0.0:
        wa = dest.W
        wb = src.W
        W = wa + wb
        d = src.wmean - dest.wmean
        d2 = d * d
        dest.M4 += src.M4 + _fdiv(wa * wb * (wa * wa - wa * wb + wb * wb) * d2 * d2, W * W * W) + _fdiv(6.0 * d2 * (wa * wa * src.M2 + wb * wb * dest.M2), W * W) + (4.0 * d * (wa * src.M3 - wb * dest.M3) / W if W else _fdiv(4.0 * d * (wa * src.M3 - wb * dest.M3), W))
        dest.M3 += src.M3 + _fdiv(wa * wb * (wa - wb) * d2 * d, W * W) + (3.0 * d * (wa * src.M2 - wb * dest.M2) / W if W else _fdiv(3.0 * d * (wa * src.M2 - wb * dest.M2), W))
        dest.M2 += src.M2 + (wa * wb * d2 / W if W else _fdiv(wa * wb * d2, W))
        dest.wmean += wb * d / W if W else _fdiv(wb * d, W)
    dest.W += src.W
    dest.W2 += src.W2
    dest.n += src.n

def wrstat_compress(w):
    lev = w.lev
    lev_b, lev_o = lev or _N
    bx = w.buf_x
    bx_b, bx_o = bx or _N
    bw = w.buf_w
    bw_b, bw_o = bw or _N
    h = [0]
    status = kll_compact_level(w.cap, lev, (_Field(w, 'nlevels'), 0), (_Field(w, 'budget'), 0), (h, 0))
    if status:
        return status
    wrstat_to_raw(w, h[0])
    wrstat_to_raw(w, h[0] + 1)
    a = lev_b[lev_o + h[0]]
    b = lev_b[lev_o + (h[0] + 1)]
    e = lev_b[lev_o + (h[0] + 2)]
    s = b - a & 18446744073709551615
    a1 = a + (s & 1)
    s1 = b - a1 & 18446744073709551615
    m = s1 // 2
    u = kll_uniform((_Field(w, 'rng'), 0))
    Wlevel = 0.0
    half = 0
    for i in range(a1, b):
        Wlevel += bw_b[bw_o + i]
    else:
        i = max(a1, b)
    U = Wlevel / m if m else _fdiv(Wlevel, m)
    i = 0
    cum = bw_b[bw_o + a1]
    last = s1
    for j in range(m):
        pos = (j + u) * U
        while pos >= cum and i < s1 - 1 & 18446744073709551615:
            cum += bw_b[bw_o + (a1 + (i := (i + 1)))]
        if i == last:
            bw_b[bw_o + (a1 + half - 1)] += U
        else:
            bx_b[bx_o + (a1 + half)] = bx_b[bx_o + (a1 + i)]
            bw_b[bw_o + (a1 + half)] = U
            half += 1
            last = i
    ia = a1
    ib = b
    out = b - half & 18446744073709551615
    while ia < a1 + half and ib < e:
        if bx_b[bx_o + ib] < bx_b[bx_o + ia]:
            bx_b[bx_o + out] = bx_b[bx_o + ib]
            bw_b[bw_o + ((out := (out + 1)) - 1)] = bw_b[bw_o + ((ib := (ib + 1)) - 1)]
        else:
            bx_b[bx_o + out] = bx_b[bx_o + ia]
            bw_b[bw_o + ((out := (out + 1)) - 1)] = bw_b[bw_o + ((ia := (ia + 1)) - 1)]
    while ia < a1 + half:
        bx_b[bx_o + out] = bx_b[bx_o + ia]
        bw_b[bw_o + ((out := (out + 1)) - 1)] = bw_b[bw_o + ((ia := (ia + 1)) - 1)]
    shift = s1 - half & 18446744073709551615
    _cpy((bx_b, bx_o + lev_b[lev_o] + shift), (bx_b, bx_o + lev_b[lev_o]), a1 - lev_b[lev_o] & 18446744073709551615)
    _cpy((bw_b, bw_o + lev_b[lev_o] + shift), (bw_b, bw_o + lev_b[lev_o]), a1 - lev_b[lev_o] & 18446744073709551615)
    i = 0
    while i <= h[0]:
        lev_b[lev_o + i] += shift
        i += 1
    lev_b[lev_o + (h[0] + 1)] = b - half & 18446744073709551615
    wrstat_to_cum(w, h[0] + 1)
    return 0

def wrstat_total_weight(w):
    W = 0.0
    for h in range(w.nlevels):
        if w.lev[0][w.lev[1] + (h + 1)] > w.lev[0][w.lev[1] + h]:
            W += w.buf_w[0][w.buf_w[1] + (w.lev[0][w.lev[1] + (h + 1)] - 1)]
    return W

def wrstat_to_raw(w, h):
    i = w.lev[0][w.lev[1] + (h + 1)]
    while i > w.lev[0][w.lev[1] + h] + 1:
        w.buf_w[0][w.buf_w[1] + (i - 1)] -= w.buf_w[0][w.buf_w[1] + (i - 2)]
        i = i - 1 & 18446744073709551615

def wrstat_to_cum(w, h):
    i = w.lev[0][w.lev[1] + h] + 1
    while i < w.lev[0][w.lev[1] + (h + 1)]:
        w.buf_w[0][w.buf_w[1] + i] += w.buf_w[0][w.buf_w[1] + (i - 1)]
        i += 1
from .._err import gsl_error
from ..sys.infnan import gsl_finite, gsl_isnan
from ..sys.hypot import gsl_hypot
